/* cp9_env.c -- CP9 max-sum envelope: the p7-band input for cmalign's
 * CP9-envelope band builder (--p7band --p7cp9env).
 *
 * A best-path (max-sum, i.e. Viterbi) Forward and Backward over the CP9
 * HMM that the banded CP9 Forward/Backward will use (cm->cp9, or the
 * truncated Lcp9/Rcp9/Tcp9 for the pass), with its local-end (EL)
 * states. For each row i (residue i, row 0 = before the first residue)
 * the through-score of column k is the best score of a complete parse
 * that passes through node k's M, I, D or EL state at row i. Row i of
 * the envelope is every column whose through-score is within <delta>
 * (milli-bits) of the row's best. Every complete parse passes through
 * each row, so each row's best is the Viterbi score, and the envelope
 * contains the Viterbi parse at every row.
 *
 * The CP9 scores are integer milli-bits (INTSCALE 1000) and max-sum is
 * exact in integers, so the envelope does not depend on summation order
 * or on the implementation (scalar or SIMD).
 *
 * The recursions are those of the float CP9 Forward/Backward row
 * functions in cp9_dp.c (cp9_FwdRow(), cp9_BckRow() etc.; alignment mode,
 * no scanning), with max in place of log-sum. Unlike cp9_ViterbiBackward(),
 * EL_M's self loop reads the next row's cell and M_M's EL entry precedes
 * the emission, as in cp9_BckRow() since brief 26_0821-218, so that
 * Forward and Backward score the same parses.
 *
 * Memory: the Forward rows are stored (16 bytes per cell) when they fit
 * the caller's limit; otherwise every sqrt(L)-th row is stored and each
 * block of rows is recomputed from its checkpoint during the Backward
 * pass. Both give the same envelope.
 *
 * Contents:
 *   1. The envelope.
 *   2. Unit tests.
 *
 * Brief 26_0821-219 (prototype: brief 26_0821-206's B206_CP9ENV).
 */
#include <esl_config.h>
#include <p7_config.h>
#include "config.h"

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include "easel.h"
#include "esl_alphabet.h"
#include "esl_random.h"
#include "esl_sq.h"

#include "hmmer.h"

#include "infernal.h"

#define CP9ENV_NEG (-INFTY)  /* impossible; every stored cell is >= this */
#define CP9TSC(s,k) (tsc[(k) * cp9O_NTRANS + (s)])

/* Transition scores of one CP9, rearranged as one array per transition
 * over k = 0..M, and the rows of the max-sum matrices. */
typedef struct {
  int  M;
  int *tMM, *tIM, *tDM, *tBM;   /* into M_k+1 (tBM: B -> M_k)  */
  int *tMI, *tII, *tDI;         /* into I_k                    */
  int *tMD, *tID, *tDD;         /* into D_k+1                  */
  int *tME, *tMEL;              /* M_k -> E, M_k -> EL_k       */
  int *mem;
} CP9ENV_TSC;

typedef struct {
  int *m, *i, *d, *el;
} CP9ENV_ROW;

static inline int cl(int x)             { return (x > CP9ENV_NEG) ? x : CP9ENV_NEG; }
static inline int max2(int a, int b)    { return (a > b) ? a : b; }
static inline int max3(int a, int b, int c) { return max2(max2(a, b), c); }

static void
envtsc_destroy(CP9ENV_TSC *T)
{
  if(T == NULL) return;
  if(T->mem) free(T->mem);
  free(T);
}

static CP9ENV_TSC *
envtsc_create(CP9_t *cp9)
{
  int         status;
  CP9ENV_TSC *T = NULL;
  int         M = cp9->M;
  int         k;
  int const  *tsc = cp9->otsc;

  ESL_ALLOC(T, sizeof(CP9ENV_TSC));
  T->M   = M;
  T->mem = NULL;
  ESL_ALLOC(T->mem, sizeof(int) * 12 * (M+1));
  T->tMM = T->mem;            T->tIM = T->mem +  1*(M+1); T->tDM  = T->mem +  2*(M+1); T->tBM = T->mem +  3*(M+1);
  T->tMI = T->mem + 4*(M+1);  T->tII = T->mem +  5*(M+1); T->tDI  = T->mem +  6*(M+1);
  T->tMD = T->mem + 7*(M+1);  T->tID = T->mem +  8*(M+1); T->tDD  = T->mem +  9*(M+1);
  T->tME = T->mem + 10*(M+1); T->tMEL= T->mem + 11*(M+1);
  for(k = 0; k <= M; k++) {
    T->tMM[k] = CP9TSC(cp9O_MM, k); T->tIM[k] = CP9TSC(cp9O_IM, k); T->tDM[k]  = CP9TSC(cp9O_DM, k); T->tBM[k] = CP9TSC(cp9O_BM, k);
    T->tMI[k] = CP9TSC(cp9O_MI, k); T->tII[k] = CP9TSC(cp9O_II, k); T->tDI[k]  = CP9TSC(cp9O_DI, k);
    T->tMD[k] = CP9TSC(cp9O_MD, k); T->tID[k] = CP9TSC(cp9O_ID, k); T->tDD[k]  = CP9TSC(cp9O_DD, k);
    T->tME[k] = CP9TSC(cp9O_ME, k); T->tMEL[k]= CP9TSC(cp9O_MEL, k);
  }
  return T;

 ERROR:
  envtsc_destroy(T);
  return NULL;
}

/* rows of 4 int arrays [0..M], stride <W> ints per array */
static void
env_row_set(CP9ENV_ROW *r, int *base, int W)
{
  r->m = base; r->i = base + W; r->d = base + 2*W; r->el = base + 3*W;
}

static void
env_row_copy(CP9ENV_ROW *dst, const CP9ENV_ROW *src, int M)
{
  memcpy(dst->m,  src->m,  sizeof(int) * (M+1));
  memcpy(dst->i,  src->i,  sizeof(int) * (M+1));
  memcpy(dst->d,  src->d,  sizeof(int) * (M+1));
  memcpy(dst->el, src->el, sizeof(int) * (M+1));
}

/*****************************************************************
 * 1. The envelope.
 *****************************************************************/

/* Forward row 0: only B (M_0) and the delete states. */
static void
env_fwd_row0(CP9_t *cp9, const CP9ENV_TSC *T, CP9ENV_ROW *cur)
{
  int M = cp9->M;
  int k;

  cur->m[0] = 0; cur->i[0] = cur->d[0] = cur->el[0] = CP9ENV_NEG;
  for(k = 1; k <= M; k++) {
    cur->m[k] = cur->i[k] = cur->el[k] = CP9ENV_NEG;
    cur->d[k] = cl(max3(cur->m[k-1] + T->tMD[k-1], cur->i[k-1] + T->tID[k-1], cur->d[k-1] + T->tDD[k-1]));
  }
}

/* Forward row for residue <x> from <prv>. Returns the row's end score
 * (parses ending with this residue). As cp9_FwdRow(), with the delete
 * and EL states filled after the whole match/insert row, which reads
 * the same cells. */
static int
env_fwd_row(CP9_t *cp9, const CP9ENV_TSC *T, ESL_DSQ x, const CP9ENV_ROW *prv, CP9ENV_ROW *cur)
{
  int const *msc = cp9->msc[x];
  int const *isc = cp9->isc[x];
  int  M  = cp9->M;
  int  el = (cp9->flags & CPLAN9_EL) ? TRUE : FALSE;
  int  k, c, sc, endsc;

  cur->m[0] = cur->d[0] = cur->el[0] = CP9ENV_NEG;
  cur->i[0] = cl(cl(max3(prv->m[0] + T->tMI[0], prv->i[0] + T->tII[0], prv->d[0] + T->tDI[0])) + isc[0]);
  for(k = 1; k <= M; k++) {
    sc = max2(max3(prv->m[k-1] + T->tMM[k-1], prv->i[k-1] + T->tIM[k-1], prv->d[k-1] + T->tDM[k-1]),
              prv->m[0] + T->tBM[k]);
    for(c = 0; c < cp9->el_from_ct[k]; c++) sc = max2(sc, prv->el[cp9->el_from_idx[k][c]]);
    cur->m[k] = cl(cl(sc) + msc[k]);
    cur->i[k] = cl(cl(max3(prv->m[k] + T->tMI[k], prv->i[k] + T->tII[k], prv->d[k] + T->tDI[k])) + isc[k]);
  }
  for(k = 1; k <= M; k++)
    cur->d[k] = cl(max3(cur->m[k-1] + T->tMD[k-1], cur->i[k-1] + T->tID[k-1], cur->d[k-1] + T->tDD[k-1]));
  for(k = 1; k <= M; k++)
    cur->el[k] = (el && cp9->has_el[k]) ? cl(max2(cur->m[k] + T->tMEL[k], prv->el[k] + cp9->el_selfsc)) : CP9ENV_NEG;

  endsc = CP9ENV_NEG;
  for(k = 1; k <= M; k++) endsc = max2(endsc, cur->m[k] + T->tME[k]);
  endsc = max3(endsc, cur->d[M] + T->tDM[M], cur->i[M] + T->tIM[M]);
  for(c = 0; c < cp9->el_from_ct[M+1]; c++) endsc = max2(endsc, cur->el[cp9->el_from_idx[M+1][c]]);
  return cl(endsc);
}

/* Backward row for the final residue <x>; every parse ends here (cp9_BckRowL()). */
static void
env_bck_rowL(CP9_t *cp9, const CP9ENV_TSC *T, ESL_DSQ x, CP9ENV_ROW *cur)
{
  int const *msc = cp9->msc[x];
  int const *isc = cp9->isc[x];
  int  M  = cp9->M;
  int  el = (cp9->flags & CPLAN9_EL) ? TRUE : FALSE;
  int  k, c, sc;

  for(k = 0; k <= M; k++) cur->el[k] = CP9ENV_NEG;
  if(el) for(c = 0; c < cp9->el_from_ct[M+1]; c++) cur->el[cp9->el_from_idx[M+1][c]] = 0;

  cur->m[M] = cl(cl(max2(cur->el[M] + T->tMEL[M], T->tME[M])) + msc[M]);
  cur->i[M] = cl(cl(T->tIM[M]) + isc[M]);
  cur->d[M] = cl(T->tDM[M]);
  for(k = M-1; k >= 1; k--) {
    sc = max2(T->tME[k], cur->d[k+1] + T->tMD[k]);
    if(el) sc = max2(sc, cur->el[k] + T->tMEL[k]);
    cur->m[k] = cl(cl(sc) + msc[k]);
    cur->i[k] = cl(cl(cur->d[k+1] + T->tID[k]) + isc[k]);
    cur->d[k] = cl(cur->d[k+1] + T->tDD[k]);
  }
  cur->m[0] = cl(cur->d[1] + T->tMD[0]);
  cur->i[0] = cl(cl(cur->d[1] + T->tID[0]) + isc[0]);
  cur->d[0] = cur->el[0] = CP9ENV_NEG;
}

/* Backward row for residue <x> (not the last) from the next row <prv>
 * (cp9_BckRow(), alignment mode). The EL cells read only <prv>, so they
 * are filled first; then the delete states right to left; then match and
 * insert. */
static void
env_bck_row(CP9_t *cp9, const CP9ENV_TSC *T, ESL_DSQ x, const CP9ENV_ROW *prv, CP9ENV_ROW *cur)
{
  int const *msc = cp9->msc[x];
  int const *isc = cp9->isc[x];
  int  M  = cp9->M;
  int  el = (cp9->flags & CPLAN9_EL) ? TRUE : FALSE;
  int  k, c, sc;

  for(k = 0; k <= M; k++) cur->el[k] = CP9ENV_NEG;
  if(el) {
    for(k = M; k >= 1; k--) {
      for(c = 0; c < cp9->el_from_ct[k]; c++) /* EL_k' -> M_k */
        cur->el[cp9->el_from_idx[k][c]] = max2(cur->el[cp9->el_from_idx[k][c]], prv->m[k]);
      if(cp9->has_el[k])                      /* EL_k -> EL_k, emitting the next residue */
        cur->el[k] = max2(cur->el[k], cl(prv->el[k] + cp9->el_selfsc));
    }
  }

  cur->d[M] = cl(prv->i[M] + T->tDI[M]);
  for(k = M-1; k >= 1; k--)
    cur->d[k] = cl(max3(prv->m[k+1] + T->tDM[k], prv->i[k] + T->tDI[k], cur->d[k+1] + T->tDD[k]));
  cur->d[0] = CP9ENV_NEG;

  sc = prv->i[M] + T->tMI[M];
  if(el && cp9->has_el[M]) sc = max2(sc, cur->el[M] + T->tMEL[M]);
  cur->m[M] = cl(cl(sc) + msc[M]);
  cur->i[M] = cl(cl(prv->i[M] + T->tII[M]) + isc[M]);
  for(k = M-1; k >= 1; k--) {
    sc = max3(prv->m[k+1] + T->tMM[k], prv->i[k] + T->tMI[k], cur->d[k+1] + T->tMD[k]);
    if(el && cp9->has_el[k]) sc = max2(sc, cur->el[k] + T->tMEL[k]);
    cur->m[k] = cl(cl(sc) + msc[k]);
    cur->i[k] = cl(cl(max3(prv->m[k+1] + T->tIM[k], prv->i[k] + T->tII[k], cur->d[k+1] + T->tID[k])) + isc[k]);
  }
  cur->i[0] = cl(cl(max3(prv->m[1] + T->tIM[0], prv->i[0] + T->tII[0], cur->d[1] + T->tID[0])) + isc[0]);

  sc = CP9ENV_NEG;
  for(k = M; k >= 1; k--) sc = max2(sc, prv->m[k] + T->tBM[k]);
  sc = max3(sc, prv->i[0] + T->tMI[0], cur->d[1] + T->tMD[0]);
  cur->m[0] = cl(sc);
}

/* Backward row 0 (cp9_BckRow0(), alignment mode): B and the delete states. */
static void
env_bck_row0(CP9_t *cp9, const CP9ENV_TSC *T, const CP9ENV_ROW *prv, CP9ENV_ROW *cur)
{
  int M = cp9->M;
  int k, sc;

  for(k = 0; k <= M; k++) cur->m[k] = cur->i[k] = cur->el[k] = CP9ENV_NEG;
  cur->d[M] = cl(prv->i[M] + T->tDI[M]);
  for(k = M-1; k >= 1; k--)
    cur->d[k] = cl(max3(prv->m[k+1] + T->tDM[k], prv->i[k] + T->tDI[k], cur->d[k+1] + T->tDD[k]));
  cur->d[0] = CP9ENV_NEG;
  sc = CP9ENV_NEG;
  for(k = M; k >= 1; k--) sc = max2(sc, prv->m[k] + T->tBM[k]);
  sc = max3(sc, prv->i[0] + T->tMI[0], cur->d[1] + T->tMD[0]);
  cur->m[0] = cl(sc);
}

/* One envelope row from the Forward and Backward cells of row <i>: the
 * columns whose best through-score (over M_k, I_k, D_k, EL_k) is within
 * <delta> of the row's best. Row 0 always starts at column 0 (B). Returns
 * eslEINCONCEIVABLE if no cell of the row is possible. */
static int
env_through_row(CP9_t *cp9, ESL_DSQ *dsq, int i, int delta, const CP9ENV_ROW *F, const CP9ENV_ROW *B,
                int *thr, int *ret_lo, int *ret_hi, int *ret_best, int *ret_rmax)
{
  const int IMP = CP9ENV_NEG / 2;
  int  M = cp9->M;
  int  x = (i > 0) ? dsq[i] : 0;
  int  rmax = CP9ENV_NEG, best = -1, lo = -1, hi = -1;
  int  k, t;

  for(k = 0; k <= M; k++) {
    t = CP9ENV_NEG;
    if(i == 0) { if(k == 0 && F->m[0] > IMP && B->m[0] > IMP) t = F->m[0] + B->m[0]; }  /* B */
    else {
      if(k > 0 && F->m[k] > IMP && B->m[k] > IMP) t = F->m[k] + B->m[k] - cp9->msc[x][k];  /* both include the emission */
      if(F->i[k] > IMP && B->i[k] > IMP) t = max2(t, F->i[k] + B->i[k] - cp9->isc[x][k]);
    }
    if(k > 0) {
      if(F->d[k]  > IMP && B->d[k]  > IMP) t = max2(t, F->d[k]  + B->d[k]);
      if(F->el[k] > IMP && B->el[k] > IMP) t = max2(t, F->el[k] + B->el[k]);
    }
    thr[k] = t;
    if(t > rmax) { rmax = t; best = k; }
  }
  if(rmax <= IMP) return eslEINCONCEIVABLE;
  for(k = 0; k <= M; k++) if(thr[k] > IMP && thr[k] >= rmax - delta) { if(lo < 0) lo = k; hi = k; }
  if(i == 0) lo = 0; /* row 0 must hold B */
  *ret_lo = lo; *ret_hi = hi; *ret_best = best; *ret_rmax = rmax;
  return eslOK;
}

/* Function:  cp9_EnvelopeMbNeeded()
 * Incept:    EPN, Thu Nov 26 2026 (w/Claude)
 *
 * Purpose:   Return the Mb (10^6 bytes) that cp9_Seq2Envelope() allocates
 *            for its matrices for a target of length <L> and a CP9 of <M>
 *            nodes: with all Forward rows stored (<do_ckpt> FALSE) or
 *            with sqrt(L) checkpoints (<do_ckpt> TRUE).
 */
double
cp9_EnvelopeMbNeeded(int L, int M, int do_ckpt)
{
  double  rowb = 4. * sizeof(int) * (double) (M+1);
  int     R    = (int) ceil(sqrt((double) (L+1)));
  double  nrow = do_ckpt ? (double) ((L / R) + 1 + R + 2) : (double) (L + 1 + 2);
  return (nrow * rowb + (double) sizeof(int) * (14. * (M+1) + 3. * (L+1))) / 1000000.;
}

/* Function:  cp9_Seq2Envelope()
 * Incept:    EPN, Thu Nov 26 2026 (w/Claude)
 *
 * Purpose:   Calculate the max-sum envelope of target <dsq> (1..L) for
 *            CP9 <cp9>, with margin <delta> milli-bits (see the top of
 *            this file). Returns per row i = 0..L the first and last
 *            column in the envelope, <ret_kmin>[i] and <ret_kmax>[i], the
 *            column with the best through-score, <ret_i2k>[i], and the
 *            number of envelope cells, <ret_ncells>: the p7-band arrays
 *            that cp9_IterateSeq2BandsP7B() takes.
 *
 *            The Forward rows are all stored if that needs <= <mx_Mb>
 *            Mb, or if <force_ckpt> is 0; otherwise (or if <force_ckpt>
 *            is 1) they are checkpointed. <force_ckpt> -1 chooses by
 *            size. The envelope is the same either way.
 *
 *            Optional: <ret_Mb> gets the Mb allocated, <ret_vsc> the
 *            Viterbi score (milli-bits), and <ret_dev> the largest
 *            difference between a row's best through-score and the
 *            Viterbi score (0 unless the recursions disagree).
 *
 * Returns:   eslOK on success; the caller frees the three arrays.
 *            eslEINCONCEIVABLE if a row has no possible cell (no parse).
 *            eslEMEM on allocation failure.
 */
int
cp9_Seq2Envelope(CP9_t *cp9, char *errbuf, ESL_DSQ *dsq, int L, int delta, float mx_Mb, int force_ckpt,
                 int **ret_i2k, int **ret_kmin, int **ret_kmax, int *ret_ncells,
                 float *ret_Mb, int *ret_vsc, int *ret_dev)
{
  int         status;
  int         M      = cp9->M;
  int         W      = M+1;                          /* ints per state array of a row */
  int         R      = (int) ceil(sqrt((double) (L+1)));
  int         do_ckpt;
  int         ncp, b, r, s, e;
  int        *fmem = NULL, *cpmem = NULL, *bmem = NULL, *thr = NULL;
  int        *i2k = NULL, *kmin = NULL, *kmax = NULL;
  CP9ENV_TSC *T = NULL;
  CP9ENV_ROW  f0, f1, b0, b1, frow;
  CP9ENV_ROW *fp, *fc, *bp, *bc, *tmp;
  int         vsc = CP9ENV_NEG, dev = 0, ncells = 0;
  int         lo, hi, best, rmax;

  if(L < 1) ESL_FAIL(eslEINCOMPAT, errbuf, "cp9_Seq2Envelope(): target length %d < 1", L);
  if(force_ckpt == -1) do_ckpt = (cp9_EnvelopeMbNeeded(L, M, FALSE) > mx_Mb) ? TRUE : FALSE;
  else                 do_ckpt = force_ckpt ? TRUE : FALSE;
  if(R < 1) R = 1;
  ncp = L / R + 1;   /* checkpoint rows 0, R, 2R, ... */

  if((T = envtsc_create(cp9)) == NULL) ESL_XFAIL(eslEMEM, errbuf, "cp9_Seq2Envelope(): out of memory");
  ESL_ALLOC(thr,  sizeof(int) * (M+1));
  ESL_ALLOC(i2k,  sizeof(int) * (L+1));
  ESL_ALLOC(kmin, sizeof(int) * (L+1));
  ESL_ALLOC(kmax, sizeof(int) * (L+1));
  ESL_ALLOC(bmem, sizeof(int) * 4 * W * 2);
  env_row_set(&b0, bmem, W);
  env_row_set(&b1, bmem + 4*W, W);

  if(! do_ckpt) {
    /* all Forward rows stored: row r at fmem + r*4W */
    ESL_ALLOC(fmem, sizeof(int) * 4 * (int64_t) W * (L+1));
    env_row_set(&f0, fmem, W);
    env_fwd_row0(cp9, T, &f0);
    for(r = 1; r <= L; r++) {
      env_row_set(&f0, fmem + (int64_t) (r-1) * 4 * W, W);
      env_row_set(&f1, fmem + (int64_t) r     * 4 * W, W);
      vsc = env_fwd_row(cp9, T, dsq[r], &f0, &f1);
    }
    bp = &b0; bc = &b1;
    for(r = L; r >= 0; r--) {
      if     (r == L) env_bck_rowL(cp9, T, dsq[L], bc);
      else if(r > 0)  env_bck_row (cp9, T, dsq[r], bp, bc);
      else            env_bck_row0(cp9, T, bp, bc);
      env_row_set(&frow, fmem + (int64_t) r * 4 * W, W);
      if((status = env_through_row(cp9, dsq, r, delta, &frow, bc, thr, &lo, &hi, &best, &rmax)) != eslOK)
        ESL_XFAIL(status, errbuf, "cp9_Seq2Envelope(): no possible cell in row %d", r);
      kmin[r] = lo; kmax[r] = hi; i2k[r] = best; ncells += hi - lo + 1;
      if(r > 0 && abs(rmax - vsc) > dev) dev = abs(rmax - vsc);
      tmp = bp; bp = bc; bc = tmp;
    }
  }
  else {
    /* checkpoints: row b*R at cpmem + b*4W; a block of R rows at fmem */
    ESL_ALLOC(cpmem, sizeof(int) * 4 * (int64_t) W * ncp);
    ESL_ALLOC(fmem,  sizeof(int) * 4 * (int64_t) W * (R + 1));
    env_row_set(&f0, fmem, W);
    env_row_set(&f1, fmem + 4*W, W);
    fp = &f0; fc = &f1;
    env_fwd_row0(cp9, T, fp);
    env_row_set(&frow, cpmem, W); env_row_copy(&frow, fp, M);
    for(r = 1; r <= L; r++) {
      vsc = env_fwd_row(cp9, T, dsq[r], fp, fc);
      if(r % R == 0) { env_row_set(&frow, cpmem + (int64_t) (r/R) * 4 * W, W); env_row_copy(&frow, fc, M); }
      tmp = fp; fp = fc; fc = tmp;
    }
    bp = &b0; bc = &b1;
    for(b = ncp-1; b >= 0; b--) {
      s = b * R;
      e = ESL_MIN(s + R - 1, L);
      /* recompute Forward rows s..e into block slots 0..e-s */
      env_row_set(&frow, cpmem + (int64_t) b * 4 * W, W);
      env_row_set(&f0, fmem, W);
      env_row_copy(&f0, &frow, M);
      for(r = s+1; r <= e; r++) {
        env_row_set(&f0, fmem + (int64_t) (r-1-s) * 4 * W, W);
        env_row_set(&f1, fmem + (int64_t) (r-s)   * 4 * W, W);
        env_fwd_row(cp9, T, dsq[r], &f0, &f1);
      }
      for(r = e; r >= s; r--) {
        if     (r == L) env_bck_rowL(cp9, T, dsq[L], bc);
        else if(r > 0)  env_bck_row (cp9, T, dsq[r], bp, bc);
        else            env_bck_row0(cp9, T, bp, bc);
        env_row_set(&frow, fmem + (int64_t) (r-s) * 4 * W, W);
        if((status = env_through_row(cp9, dsq, r, delta, &frow, bc, thr, &lo, &hi, &best, &rmax)) != eslOK)
          ESL_XFAIL(status, errbuf, "cp9_Seq2Envelope(): no possible cell in row %d", r);
        kmin[r] = lo; kmax[r] = hi; i2k[r] = best; ncells += hi - lo + 1;
        if(r > 0 && abs(rmax - vsc) > dev) dev = abs(rmax - vsc);
        tmp = bp; bp = bc; bc = tmp;
      }
    }
  }

  if(ret_Mb  != NULL) *ret_Mb  = (float) cp9_EnvelopeMbNeeded(L, M, do_ckpt);
  if(ret_vsc != NULL) *ret_vsc = vsc;
  if(ret_dev != NULL) *ret_dev = dev;
  *ret_i2k = i2k; *ret_kmin = kmin; *ret_kmax = kmax; *ret_ncells = ncells;
  free(fmem); if(cpmem) free(cpmem); free(bmem); free(thr);
  envtsc_destroy(T);
  return eslOK;

 ERROR:
  if(fmem)  free(fmem);
  if(cpmem) free(cpmem);
  if(bmem)  free(bmem);
  if(thr)   free(thr);
  if(i2k)   free(i2k);
  if(kmin)  free(kmin);
  if(kmax)  free(kmax);
  envtsc_destroy(T);
  *ret_i2k = *ret_kmin = *ret_kmax = NULL; *ret_ncells = 0;
  if(status == eslEMEM) ESL_FAIL(eslEMEM, errbuf, "cp9_Seq2Envelope(): out of memory");
  return status;
}

/*****************************************************************
 * 2. Unit tests.
 *   make cp9_env_utest; ./cp9_env_utest <cmfile>
 *****************************************************************/
#ifdef CM_CP9_ENV_TESTDRIVE

#include "esl_getopts.h"

/* A target for the tests: a sequence emitted by the CM, cut to a random
 * fragment for the truncated CP9s, or (one in four) an i.i.d. random
 * sequence. */
static ESL_DSQ *
sample_target(ESL_RANDOMNESS *rng, CM_t *cm, int do_frag, int *ret_L)
{
  ESL_DSQ     *dsq = NULL, *sub = NULL;
  Parsetree_t *tr  = NULL;
  ESL_SQ      *sq  = NULL;
  int          L, a, b, x;

  if(esl_rnd_Roll(rng, 4) == 0) {
    L   = 1 + esl_rnd_Roll(rng, 2 * cm->clen);
    dsq = malloc(sizeof(ESL_DSQ) * (L+2));
    dsq[0] = dsq[L+1] = eslDSQ_SENTINEL;
    for(x = 1; x <= L; x++) dsq[x] = esl_rnd_Roll(rng, cm->abc->K);
    *ret_L = L;
    return dsq;
  }
  if(EmitParsetree(cm, NULL, rng, "utest", TRUE, &tr, &sq, NULL) != eslOK) esl_fatal("EmitParsetree() failed");
  FreeParsetree(tr);
  L   = sq->n;
  if(L < 1) { esl_sq_Destroy(sq); return sample_target(rng, cm, do_frag, ret_L); }
  dsq = malloc(sizeof(ESL_DSQ) * (L+2));
  memcpy(dsq, sq->dsq, sizeof(ESL_DSQ) * (L+2));
  esl_sq_Destroy(sq);
  if(do_frag && L > 2) {
    a = 1 + esl_rnd_Roll(rng, L);
    b = 1 + esl_rnd_Roll(rng, L);
    if(a > b) { x = a; a = b; b = x; }
    sub = malloc(sizeof(ESL_DSQ) * (b-a+3));
    sub[0] = sub[b-a+2] = eslDSQ_SENTINEL;
    memcpy(sub+1, dsq+a, sizeof(ESL_DSQ) * (b-a+1));
    free(dsq);
    dsq = sub; L = b-a+1;
  }
  for(x = 1; x <= L; x++) if(dsq[x] >= cm->abc->K) dsq[x] = esl_rnd_Roll(rng, cm->abc->K); /* no degeneracies */
  *ret_L = L;
  return dsq;
}

/* (1) every row's best through-score equals the Viterbi score of
 * cp9_Viterbi() (exact, milli-bits); (2) the envelope holds the Viterbi
 * parse (CP9ViterbiTrace()) at every row; (3) stored and checkpointed
 * Forward rows give the same envelope; (4) with delta 0 every row holds
 * only Viterbi-score cells, and a huge delta gives every possible column. */
static void
utest_viterbi(ESL_RANDOMNESS *rng, CM_t *cm, CP9_t *cp9, char *cp9name, int do_frag, int N, int be_verbose)
{
  char        errbuf[eslERRBUFSIZE];
  int         delta = 20000;
  int         n, L, i, t, k, row;
  int        *i2k, *kmin, *kmax, *i2k2, *kmin2, *kmax2;
  int         nc, nc2, vsc, dev, vsc2, dev2;
  int        *psc = NULL;
  float       fsc;
  CP9_MX     *mx  = NULL;
  CP9trace_t *tr  = NULL;
  ESL_DSQ    *dsq;
  int         nrows = 0, ntr = 0;

  for(n = 0; n < N; n++) {
    dsq = sample_target(rng, cm, do_frag, &L);
    if(cp9_Seq2Envelope(cp9, errbuf, dsq, L, delta, 0., 0, &i2k,  &kmin,  &kmax,  &nc,  NULL, &vsc,  &dev)  != eslOK) esl_fatal("%s: %s", cp9name, errbuf);
    if(cp9_Seq2Envelope(cp9, errbuf, dsq, L, delta, 0., 1, &i2k2, &kmin2, &kmax2, &nc2, NULL, &vsc2, &dev2) != eslOK) esl_fatal("%s: %s", cp9name, errbuf);
    if(vsc != vsc2 || dev != dev2 || nc != nc2) esl_fatal("%s: stored vs checkpointed Forward differ (L=%d)", cp9name, L);
    for(i = 0; i <= L; i++)
      if(kmin[i] != kmin2[i] || kmax[i] != kmax2[i] || i2k[i] != i2k2[i]) esl_fatal("%s: stored vs checkpointed envelope differ at row %d (L=%d)", cp9name, i, L);
    if(dev != 0) esl_fatal("%s: a row's best through-score is %d milli-bits from the Viterbi score (L=%d)", cp9name, dev, L);

    /* the Viterbi score and parse */
    mx = CreateCP9Matrix(1, cp9->M);
    if(cp9_Viterbi(cp9, errbuf, mx, dsq, 1, L, FALSE, TRUE, FALSE, &psc, NULL, &tr, &fsc) != eslOK) esl_fatal("%s: %s", cp9name, errbuf);
    if(psc[L] != vsc) esl_fatal("%s: envelope Viterbi score %d != cp9_Viterbi() %d (L=%d)", cp9name, vsc, psc[L], L);
    row = 0;
    for(t = 0; t < tr->tlen; t++) {
      if(tr->pos[t] > 0) row = tr->pos[t];
      if(tr->statetype[t] == CSTE) continue;
      k = tr->nodeidx[t];
      if(k < kmin[row] || k > kmax[row])
        esl_fatal("%s: Viterbi parse state %d node %d at row %d is outside the envelope [%d..%d] (L=%d)",
                  cp9name, tr->statetype[t], k, row, kmin[row], kmax[row], L);
      ntr++;
    }
    nrows += L+1;
    CP9FreeTrace(tr); tr = NULL;
    free(psc); psc = NULL;
    FreeCP9Matrix(mx);

    free(i2k2); free(kmin2); free(kmax2);
    /* delta 0: a subset of delta 20 bits, and each row's i2k inside */
    if(cp9_Seq2Envelope(cp9, errbuf, dsq, L, 0, 0., 0, &i2k2, &kmin2, &kmax2, &nc2, NULL, NULL, NULL) != eslOK) esl_fatal("%s: %s", cp9name, errbuf);
    for(i = 0; i <= L; i++)
      if(kmin2[i] < kmin[i] || kmax2[i] > kmax[i] || i2k2[i] < kmin2[i] || i2k2[i] > kmax2[i] || i2k2[i] != i2k[i])
        esl_fatal("%s: delta 0 envelope not inside delta %d at row %d", cp9name, delta, i);
    free(i2k2); free(kmin2); free(kmax2);
    free(i2k); free(kmin); free(kmax);
    free(dsq);
  }
  if(be_verbose) printf("utest_viterbi %-5s frag=%d: %d targets, %d rows, %d parse states inside, stored = checkpointed\n", cp9name, do_frag, N, nrows, ntr);
}

/* The envelope from cp9_Viterbi() and cp9_ViterbiBackward() full
 * matrices (brief 26_0821-206's prototype), as an independent reference.
 * cp9_ViterbiBackward() lacks EL_M's self loop and adds M_M's EL entry
 * after the emission, so the comparison is skipped for a CP9 with an
 * EL_M state. */
static void
utest_reference(ESL_RANDOMNESS *rng, CM_t *cm, CP9_t *cp9, char *cp9name, int do_frag, int N, int be_verbose)
{
  char     errbuf[eslERRBUFSIZE];
  const int IMP = -INFTY / 2;
  int      delta = 20000;
  int      n, L, i, k, x, lo, hi, best, nc;
  int     *i2k, *kmin, *kmax;
  int64_t  t, rmax, f, b;
  float    sc;
  CP9_MX  *fmx, *bmx;
  ESL_DSQ *dsq;

  if((cp9->flags & CPLAN9_EL) && cp9->has_el[cp9->M]) {
    if(be_verbose) printf("utest_reference %-5s: skipped (EL_M)\n", cp9name);
    return;
  }
  for(n = 0; n < N; n++) {
    dsq = sample_target(rng, cm, do_frag, &L);
    if(cp9_Seq2Envelope(cp9, errbuf, dsq, L, delta, 1e9, -1, &i2k, &kmin, &kmax, &nc, NULL, NULL, NULL) != eslOK) esl_fatal("%s: %s", cp9name, errbuf);
    fmx = CreateCP9Matrix(1, cp9->M);
    bmx = CreateCP9Matrix(1, cp9->M);
    if(cp9_Viterbi        (cp9, errbuf, fmx, dsq, 1, L, FALSE, TRUE, FALSE, NULL, NULL, NULL, &sc) != eslOK) esl_fatal("%s", errbuf);
    if(cp9_ViterbiBackward(cp9, errbuf, bmx, dsq, 1, L, FALSE, TRUE, FALSE, NULL, NULL, NULL, &sc) != eslOK) esl_fatal("%s", errbuf);
    for(i = 0; i <= L; i++) {
      int thr[cp9->M+1];
      x = (i > 0) ? dsq[i] : 0;
      rmax = IMP; best = lo = hi = -1;
      for(k = 0; k <= cp9->M; k++) {
        t = IMP;
        f = fmx->mmx[i][k]; b = bmx->mmx[i][k];
        if(f > IMP && b > IMP) {
          if(i == 0)     { if(k == 0) t = f + b; }
          else if(k > 0) t = f + b - cp9->msc[x][k];
        }
        if(i > 0) { f = fmx->imx[i][k]; b = bmx->imx[i][k]; if(f > IMP && b > IMP && f + b - cp9->isc[x][k] > t) t = f + b - cp9->isc[x][k]; }
        if(k > 0) {
          f = fmx->dmx[i][k];  b = bmx->dmx[i][k];  if(f > IMP && b > IMP && f + b > t) t = f + b;
          f = fmx->elmx[i][k]; b = bmx->elmx[i][k]; if(f > IMP && b > IMP && f + b > t) t = f + b;
        }
        thr[k] = (int) t;
        if(t > rmax) { rmax = t; best = k; }
      }
      for(k = 0; k <= cp9->M; k++) if(thr[k] > IMP && thr[k] >= rmax - delta) { if(lo < 0) lo = k; hi = k; }
      if(i == 0) lo = 0;
      if(lo != kmin[i] || hi != kmax[i] || best != i2k[i])
        esl_fatal("%s: envelope row %d [%d..%d] best %d, reference [%d..%d] best %d (L=%d)", cp9name, i, kmin[i], kmax[i], i2k[i], lo, hi, best, L);
    }
    FreeCP9Matrix(fmx); FreeCP9Matrix(bmx);
    free(i2k); free(kmin); free(kmax); free(dsq);
  }
  if(be_verbose) printf("utest_reference %-5s frag=%d: %d targets identical to the full-matrix reference\n", cp9name, do_frag, N);
}

static ESL_OPTIONS options[] = {
  /* name           type      default  env  range toggles reqs incomp  help                       docgroup*/
  { "-h",        eslARG_NONE,    FALSE, NULL, NULL,  NULL,  NULL, NULL, "show brief help and exit",             0 },
  { "--version", eslARG_NONE,    FALSE, NULL, NULL,  NULL,  NULL, NULL, "show version info and exit",           0 },
  { "-s",        eslARG_INT,       "0", NULL, NULL,  NULL,  NULL, NULL, "set random number seed to <n>",        0 },
  { "-N",        eslARG_INT,      "20", NULL, NULL,  NULL,  NULL, NULL, "number of targets per test",           0 },
  { "-v",        eslARG_NONE,    FALSE, NULL, NULL,  NULL,  NULL, NULL, "be verbose",                           0 },
  {  0, 0, 0, 0, 0, 0, 0, 0, 0, 0 },
};
static char usage[]  = "[-options] <cmfile>";
static char banner[] = "unit test driver for the CP9 max-sum envelope (cp9_env.c)";

int
main(int argc, char **argv)
{
  ESL_GETOPTS    *go   = cm_CreateDefaultApp("cp9_env_utest", options, 1, argc, argv, banner, usage);
  ESL_RANDOMNESS *rng  = esl_randomness_Create(esl_opt_GetInteger(go, "-s"));
  int             N    = esl_opt_GetInteger(go, "-N");
  int             v    = esl_opt_GetBoolean(go, "-v");
  ESL_ALPHABET   *abc  = NULL;
  CM_FILE        *cmfp = NULL;
  CM_t           *cm   = NULL;
  char            errbuf[eslERRBUFSIZE];

  if(cm_file_Open(esl_opt_GetArg(go, 1), NULL, FALSE, &cmfp, errbuf) != eslOK) esl_fatal("failed to open CM file: %s", errbuf);
  if(cm_file_Read(cmfp, TRUE, &abc, &cm) != eslOK) esl_fatal("failed to read CM: %s", cmfp->errbuf);
  cm_file_Close(cmfp);
  /* cmalign's default configuration: local, with CP9 local ends, truncated */
  cm->config_opts |= CM_CONFIG_LOCAL | CM_CONFIG_HMMLOCAL | CM_CONFIG_HMMEL | CM_CONFIG_TRUNC;
  if(cm_Configure(cm, errbuf, -1) != eslOK) esl_fatal("cm_Configure failed: %s", errbuf);
  if(v) printf("%s: M %d, EL %s, EL_M %s\n", cm->name, cm->cp9->M, (cm->cp9->flags & CPLAN9_EL) ? "on" : "off",
               cm->cp9->has_el[cm->cp9->M] ? "yes" : "no");

  utest_viterbi  (rng, cm, cm->cp9,  "cp9",  FALSE, N, v);
  utest_viterbi  (rng, cm, cm->Tcp9, "Tcp9", TRUE,  N, v);
  utest_viterbi  (rng, cm, cm->Lcp9, "Lcp9", TRUE,  N, v);
  utest_viterbi  (rng, cm, cm->Rcp9, "Rcp9", TRUE,  N, v);
  utest_reference(rng, cm, cm->cp9,  "cp9",  FALSE, N, v);
  utest_reference(rng, cm, cm->Tcp9, "Tcp9", TRUE,  N, v);

  FreeCM(cm);
  esl_alphabet_Destroy(abc);
  esl_randomness_Destroy(rng);
  esl_getopts_Destroy(go);
  return 0;
}
#endif /*CM_CP9_ENV_TESTDRIVE*/
