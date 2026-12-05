/* cp9_dp_ckpt.c
 *
 * Checkpointed (memory-bounded), unbanded CP9 HMM Forward/Backward and
 * posterior HMM band calculation for CM alignment.
 *
 * This does the band calculation of cp9_Forward(), cp9_Backward(), the
 * posterior pass and cp9_Post2HMMBands() of hmmband.c (and the node
 * occupancies used by the start/end predictor), with the same float
 * arithmetic, in O(sqrt(L) * M) memory instead of the two (L+1) x (M+1)
 * matrices the full-matrix path holds. The HMM bands it produces are
 * identical to the full-matrix ones: every DP row is computed by the same
 * row function (cp9_FwdRow() etc., cp9_dp.c), every posterior by
 * cp9_PostRowMass() and cp9_PostRow(), and every posterior mass is
 * accumulated in the same direction and order.
 *
 * It handles alignment only: Forward and Backward are run in 'align
 * mode' (the parse must start at i0 and end at j0; do_scan = FALSE in
 * the full-matrix functions). Search does not use it.
 *
 * Scheme: the band on each HMM state is set by two cumulative posterior
 * mass sweeps, one from the left (minimum position, ascending i) and one
 * from the right (maximum position, descending i). Floating point
 * addition is not associative, so each sweep must see the posterior rows
 * in its own order. The DP rows 0..L are split into segments of R rows.
 * Then:
 *
 *   1. Backward, rows L..0, keeping two rows; save the last row of each
 *      segment, and the total score sc = B[0].M_0.
 *   2. Left sweep: for each segment left to right, recompute its Backward
 *      rows from its saved row; continue Forward (two rows) through the
 *      segment, saving its first row; combine each Forward row with the
 *      Backward row for the same position into posteriors, each row
 *      normalized by its own total mass, which is saved.
 *   3. Right sweep: for each segment right to left, recompute its Forward
 *      rows from its saved row; continue Backward (two rows) through the
 *      segment; combine, with the saved row masses.
 *
 * Five DP fills in all (Backward, Backward segments, Forward, Forward
 * segments, Backward) and two posterior passes. Memory is the saved rows
 * of both kinds plus one segment: (2 * nseg + R + 4) rows of 4 (M+1)
 * floats, smallest at R ~ sqrt(2(L+1)), plus L+1 row masses.
 *
 * The posterior masses do not depend on tau, only the thresholds they are
 * compared with do. So the sweeps compare each state's mass with several
 * thresholds at once, one for each tau the band tightening (tau
 * multiplication) might try, and one calculation serves every iteration
 * of the tightening loop.
 */

#include <esl_config.h>
#include <p7_config.h>
#include "config.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include "easel.h"
#include "esl_vectorops.h"

#include "hmmer.h"

#include "infernal.h"

static void
cp9ck_copy_row(CP9_FROW *dst, CP9_FROW *src, int M)
{
  memcpy(dst->m,  src->m,  sizeof(float) * (M+1));
  memcpy(dst->i,  src->i,  sizeof(float) * (M+1));
  memcpy(dst->d,  src->d,  sizeof(float) * (M+1));
  memcpy(dst->el, src->el, sizeof(float) * (M+1));
}

/* Backward row r (r = 0..L, residue i0+r-1) from row r+1, choosing the
 * right one of the three Backward row functions, as cp9_Backward()
 * does in alignment mode. */
static void
cp9ck_bck_any(CP9_t *cp9, const CP9_FSC *S, ESL_DSQ *dsq, int i0, int L, int r, CP9_FROW *prv, CP9_FROW *cur)
{
  if     (r == L) cp9_BckRowL(cp9, S, dsq[i0+r-1], cur);
  else if(r == 0) cp9_BckRow0(cp9, S, FALSE, prv, cur);
  else            cp9_BckRow (cp9, S, dsq[i0+r-1], FALSE, prv, cur);
}

/* Forward row r (r = 0..L, residue i0+r-1) from row r-1. */
static void
cp9ck_fwd_any(CP9_t *cp9, const CP9_FSC *S, ESL_DSQ *dsq, int i0, int r, CP9_FROW *prv, CP9_FROW *cur)
{
  if(r == 0) cp9_FwdRow0(cp9, S, cur);
  else       cp9_FwdRow (cp9, S, dsq[i0+r-1], FALSE, prv, cur);
}

/* Fold posterior <p> into cumulative mass <*mass> of one state and record,
 * at position <pos>, every threshold that the mass now exceeds for the
 * first time. <thr> is sorted ascending; <*ncross> is the number already
 * exceeded, and so the index of the smallest one not yet exceeded. Once
 * all are exceeded the mass is no longer needed. Since the thresholds are
 * ascending, a threshold above the smallest one not yet exceeded cannot
 * have been exceeded earlier, so each threshold is recorded at the first
 * position its own accumulated mass exceeds it, as in cp9_Post2HMMBands(). */
static inline void
cp9ck_fold(float p, int pos, double *mass, int *ncross, const double *thr, int nthr, int *pn, int stride)
{
  if(*ncross >= nthr) return;
  *mass += (double) p;
  while(*ncross < nthr && *mass > thr[*ncross]) { pn[(*ncross) * stride] = pos; (*ncross)++; }
}

/* Function:  cp9_CheckptBandsCreate()
 * Incept:    EPN, Mon Oct 12 2026 (w/Claude)
 *
 * Purpose:   Create a CP9_CKPTBANDS object for a CP9 HMM of <M> nodes and
 *            the <nthr> posterior mass thresholds (probabilities) in
 *            <thr> (any order, duplicates allowed). It will hold, for
 *            each distinct threshold, the minimum and maximum position of
 *            every HMM state's band.
 *
 * Returns:   the new object, or NULL on allocation failure.
 */
CP9_CKPTBANDS *
cp9_CheckptBandsCreate(int M, const double *thr, int nthr)
{
  int status;
  CP9_CKPTBANDS *cb = NULL;
  int a, b, n;
  double t;
  int64_t ncells;

  ESL_ALLOC(cb, sizeof(CP9_CKPTBANDS));
  cb->M        = M;
  cb->nthr     = 0;
  cb->thr      = NULL;
  cb->pn_min_m = cb->pn_max_m = NULL;
  cb->pn_min_i = cb->pn_max_i = NULL;
  cb->pn_min_d = cb->pn_max_d = NULL;
  cb->occ      = NULL;
  cb->sc       = 0.;

  /* sort ascending, remove duplicates */
  ESL_ALLOC(cb->thr, sizeof(double) * ESL_MAX(nthr, 1));
  for(a = 0; a < nthr; a++) cb->thr[a] = thr[a];
  for(a = 1; a < nthr; a++) {
    t = cb->thr[a];
    for(b = a-1; b >= 0 && cb->thr[b] > t; b--) cb->thr[b+1] = cb->thr[b];
    cb->thr[b+1] = t;
  }
  n = 0;
  for(a = 0; a < nthr; a++) if(n == 0 || cb->thr[a] != cb->thr[n-1]) cb->thr[n++] = cb->thr[a];
  cb->nthr = n;

  ncells = (int64_t) cb->nthr * (M+1);
  ESL_ALLOC(cb->pn_min_m, sizeof(int) * ESL_MAX(ncells, 1));
  ESL_ALLOC(cb->pn_max_m, sizeof(int) * ESL_MAX(ncells, 1));
  ESL_ALLOC(cb->pn_min_i, sizeof(int) * ESL_MAX(ncells, 1));
  ESL_ALLOC(cb->pn_max_i, sizeof(int) * ESL_MAX(ncells, 1));
  ESL_ALLOC(cb->pn_min_d, sizeof(int) * ESL_MAX(ncells, 1));
  ESL_ALLOC(cb->pn_max_d, sizeof(int) * ESL_MAX(ncells, 1));
  ESL_ALLOC(cb->occ,      sizeof(double) * (M+1));
  return cb;

 ERROR:
  cp9_CheckptBandsDestroy(cb);
  return NULL;
}

/* Function:  cp9_CheckptBandsDestroy()
 * Incept:    EPN, Mon Oct 12 2026 (w/Claude)
 */
void
cp9_CheckptBandsDestroy(CP9_CKPTBANDS *cb)
{
  if(cb == NULL) return;
  if(cb->thr)      free(cb->thr);
  if(cb->pn_min_m) free(cb->pn_min_m);
  if(cb->pn_max_m) free(cb->pn_max_m);
  if(cb->pn_min_i) free(cb->pn_min_i);
  if(cb->pn_max_i) free(cb->pn_max_i);
  if(cb->pn_min_d) free(cb->pn_min_d);
  if(cb->pn_max_d) free(cb->pn_max_d);
  if(cb->occ)      free(cb->occ);
  free(cb);
}

/* Function:  cp9_CheckptBandsThreshIdx()
 * Incept:    EPN, Mon Oct 12 2026 (w/Claude)
 *
 * Purpose:   Return the index in <cb> of threshold <thresh>, or -1 if
 *            <cb> was not created with it.
 */
int
cp9_CheckptBandsThreshIdx(CP9_CKPTBANDS *cb, double thresh)
{
  int t;
  for(t = 0; t < cb->nthr; t++) if(cb->thr[t] == thresh) return t;
  return -1;
}

/* segment length, in DP rows, for a sequence of length L */
static int
cp9ck_seglen(int L)
{
  int R = (int) ceil(sqrt(2. * (double) (L+1)));
  if(R < 1)   R = 1;
  if(R > L+1) R = L+1;
  return R;
}

/* Function:  cp9_CheckptBandsMbNeeded()
 * Incept:    EPN, Mon Oct 12 2026 (w/Claude)
 *
 * Purpose:   Return the number of Mb cp9_CheckptFB2HMMBands() needs for
 *            a target sequence of length <L>, a CP9 HMM of <M> nodes and
 *            <nthr> thresholds (the CP9_CKPTBANDS object included).
 */
float
cp9_CheckptBandsMbNeeded(int L, int M, int nthr)
{
  int    R    = cp9ck_seglen(L);
  int    nseg = (L+1 + R-1) / R;
  double nrow = 2. * nseg + R + 4.;
  double b    = 0.;

  b += nrow * 4. * (M+1) * sizeof(float);                 /* saved, segment and rolling DP rows */
  b += 6. * (double) ESL_MAX(nthr, 1) * (M+1) * sizeof(int) + (M+1) * sizeof(double); /* CP9_CKPTBANDS bands, occupancies */
  b += 3. * (M+1) * (sizeof(double) + sizeof(int));       /* masses and counts */
  b += 3. * (M+1) * sizeof(float);                        /* one row of posteriors */
  b += (L+1) * sizeof(double);                            /* row masses */
  b += (double) (cp9O_NTRANS + 2 * 32) * (M+1) * sizeof(float);  /* float scores (Kp <= 32) */
  return (float) (b / 1000000.);
}

/* Function:  cp9_CheckptFB2HMMBands()
 * Incept:    EPN, Mon Oct 12 2026 (w/Claude)
 *
 * Purpose:   Calculate the HMM bands that cp9_Forward(), cp9_Backward(),
 *            the posterior pass and cp9_Post2HMMBands() (hmmband.c)
 *            would calculate for an alignment of target subsequence
 *            <i0>..<j0> of <dsq> to <cp9>, for every threshold in <cb>,
 *            and the node occupancies of that posterior pass, in
 *            O(sqrt(L) * M) memory. See the comment at the top of this
 *            file.
 *
 *            For threshold index t and node k, on return
 *            cb->pn_min_m[t * (M+1) + k] is the minimum position of the
 *            match state band of node k, or -1 if the state's
 *            cumulative posterior mass from the left never exceeds
 *            cb->thr[t]; likewise for pn_max_* (from the right) and the
 *            insert (*_i) and delete (*_d) states. cb->occ[k] is the
 *            summed posterior of node k's match and delete states over
 *            positions i0-1..j0, and cb->sc is the Backward score
 *            (bits).
 *
 *            Unlike cp9_Post2HMMBands(), this does not reconcile the
 *            minimum and maximum of each band; the caller does that
 *            for the threshold it uses.
 *
 * Args:      cp9    - the CP9 HMM
 *            errbuf - for error messages
 *            dsq    - the digitized sequence
 *            i0, j0 - target subsequence, i0 <= j0
 *            cb     - created by cp9_CheckptBandsCreate() for cp9->M nodes; filled here
 *
 * Returns:   eslOK on success.
 *            eslEINCOMPAT on contract violation; eslEMEM on allocation
 *            failure; errbuf is filled.
 */
int
cp9_CheckptFB2HMMBands(CP9_t *cp9, char *errbuf, ESL_DSQ *dsq, int i0, int j0, CP9_CKPTBANDS *cb)
{
  int       status;
  int       M = cp9->M;
  int       L = j0-i0+1;
  int       R, nseg, nrows;
  int       s, a, b, r, k, i, pos0;
  double    Z;
  int       stride = M+1;
  int       nthr;
  const double *thr;
  CP9_FSC  *S     = NULL;
  float    *mem   = NULL;
  CP9_FROW *rows  = NULL;
  CP9_FROW *Fck, *Bck, *seg, *froll, *broll; /* views into rows[] */
  CP9_FROW *F, *B;
  double   *rowmass = NULL;  /* [0..L] each row's total posterior mass, relative to 2^Z */
  float    *pm = NULL, *pi = NULL, *pd = NULL; /* [0..M] one row of posteriors */
  double   *mass_m = NULL, *mass_i = NULL, *mass_d = NULL;
  int      *nc_m   = NULL, *nc_i   = NULL, *nc_d   = NULL;
  int64_t   n;

  if(cp9 == NULL)       ESL_FAIL(eslEINCOMPAT, errbuf, "cp9_CheckptFB2HMMBands(), cp9 is NULL");
  if(dsq == NULL)       ESL_FAIL(eslEINCOMPAT, errbuf, "cp9_CheckptFB2HMMBands(), dsq is NULL");
  if(cb == NULL)        ESL_FAIL(eslEINCOMPAT, errbuf, "cp9_CheckptFB2HMMBands(), cb is NULL");
  if(cb->M != M)        ESL_FAIL(eslEINCOMPAT, errbuf, "cp9_CheckptFB2HMMBands(), cb->M %d != cp9->M %d", cb->M, M);
  if(i0 < 1 || L < 1)   ESL_FAIL(eslEINCOMPAT, errbuf, "cp9_CheckptFB2HMMBands(), i0: %d j0: %d invalid", i0, j0);
  nthr = cb->nthr;
  thr  = cb->thr;

  if((S = cp9_FScCreate(cp9)) == NULL) goto ERROR;
  R     = cp9ck_seglen(L);
  nseg  = (L+1 + R-1) / R;
  nrows = 2*nseg + R + 4;
  ESL_ALLOC(rows, sizeof(CP9_FROW) * nrows);
  ESL_ALLOC(mem,  sizeof(float) * (int64_t) nrows * 4 * (M+1));
  for(r = 0; r < nrows; r++) {
    n = (int64_t) r * 4 * (M+1);
    rows[r].m  = mem + n;
    rows[r].i  = mem + n +   (M+1);
    rows[r].d  = mem + n + 2*(M+1);
    rows[r].el = mem + n + 3*(M+1);
  }
  Fck   = rows;             /* [0..nseg-1] Forward row a_s, the first row of segment s */
  Bck   = rows + nseg;      /* [0..nseg-1] Backward row b_s, the last row of segment s */
  seg   = rows + 2*nseg;    /* [0..R-1]    rows a_s..b_s of the segment being processed */
  froll = rows + 2*nseg + R;     /* [0..1] Forward rows, indexed by row parity */
  broll = rows + 2*nseg + R + 2; /* [0..1] Backward rows, indexed by row parity */

  ESL_ALLOC(rowmass, sizeof(double) * (L+1));
  ESL_ALLOC(pm,      sizeof(float)  * (M+1));
  ESL_ALLOC(pi,      sizeof(float)  * (M+1));
  ESL_ALLOC(pd,      sizeof(float)  * (M+1));
  ESL_ALLOC(mass_m,  sizeof(double) * (M+1));
  ESL_ALLOC(mass_i,  sizeof(double) * (M+1));
  ESL_ALLOC(mass_d,  sizeof(double) * (M+1));
  ESL_ALLOC(nc_m,    sizeof(int)    * (M+1));
  ESL_ALLOC(nc_i,    sizeof(int)    * (M+1));
  ESL_ALLOC(nc_d,    sizeof(int)    * (M+1));

  n = (int64_t) nthr * (M+1);
  for(r = 0; r < n; r++) {
    cb->pn_min_m[r] = cb->pn_max_m[r] = -1;
    cb->pn_min_i[r] = cb->pn_max_i[r] = -1;
    cb->pn_min_d[r] = cb->pn_max_d[r] = -1;
  }
  pos0 = ESL_MAX(i0-1, 0); /* position recorded for row 0 */

  /* 1. Backward, rows L..0, saving the last row of each segment. Row r
   *    is the last row of its segment if r == L or r % R == R-1. */
  for(r = L; r >= 0; r--) {
    cp9ck_bck_any(cp9, S, dsq, i0, L, r, &(broll[(r+1)%2]), &(broll[r%2]));
    if(r == L || (r % R) == R-1) cp9ck_copy_row(&(Bck[r / R]), &(broll[r%2]), M);
  }
  cb->sc = broll[0].m[0]; /* summed score of all parses, alignment mode */
  Z      = (double) cb->sc;

  /* 2. Left sweep: minimum position of each state's band, row masses and node occupancies. */
  esl_vec_DSet(mass_m, M+1, 0.);
  esl_vec_DSet(mass_i, M+1, 0.);
  esl_vec_DSet(mass_d, M+1, 0.);
  esl_vec_ISet(nc_m, M+1, 0);
  esl_vec_ISet(nc_i, M+1, 0);
  esl_vec_ISet(nc_d, M+1, 0);
  esl_vec_DSet(cb->occ, M+1, 0.);
  for(s = 0; s < nseg; s++) {
    a = s * R;
    b = ESL_MIN(L, a + R - 1);
    /* recompute this segment's Backward rows */
    cp9ck_copy_row(&(seg[b-a]), &(Bck[s]), M);
    for(r = b-1; r >= a; r--)
      cp9ck_bck_any(cp9, S, dsq, i0, L, r, &(seg[r+1-a]), &(seg[r-a]));
    for(r = a; r <= b; r++) {
      cp9ck_fwd_any(cp9, S, dsq, i0, r, &(froll[(r+1)%2]), &(froll[r%2]));
      if(r == a) cp9ck_copy_row(&(Fck[s]), &(froll[r%2]), M);
      F = &(froll[r%2]);
      B = &(seg[r-a]);
      if(r == 0) {
        /* boundary row, i = i0-1: only M_0 and the D states can be occupied */
        rowmass[0] = 1.;
        cp9_PostRow(cp9, S, TRUE, 0, F, B, Z, rowmass[0], pm, pi, pd);
        cp9ck_fold(pm[0], pos0, &(mass_m[0]), &(nc_m[0]), thr, nthr, &(cb->pn_min_m[0]), stride);
        for(k = 1; k <= M; k++) {
          cp9ck_fold(pd[k], pos0, &(mass_d[k]), &(nc_d[k]), thr, nthr, &(cb->pn_min_d[k]), stride);
          cb->occ[k] += (double) pd[k];
        }
      }
      else {
        i = i0 + r - 1;
        rowmass[r] = cp9_PostRowMass(cp9, S, dsq[i], &(froll[(r+1)%2]), F, B, Z);
        cp9_PostRow(cp9, S, FALSE, dsq[i], F, B, Z, rowmass[r], pm, pi, pd);
        cp9ck_fold(pm[0], i, &(mass_m[0]), &(nc_m[0]), thr, nthr, &(cb->pn_min_m[0]), stride);
        cp9ck_fold(pi[0], i, &(mass_i[0]), &(nc_i[0]), thr, nthr, &(cb->pn_min_i[0]), stride);
        for(k = 1; k <= M; k++) {
          cp9ck_fold(pm[k], i, &(mass_m[k]), &(nc_m[k]), thr, nthr, &(cb->pn_min_m[k]), stride);
          cp9ck_fold(pi[k], i, &(mass_i[k]), &(nc_i[k]), thr, nthr, &(cb->pn_min_i[k]), stride);
          cp9ck_fold(pd[k], i, &(mass_d[k]), &(nc_d[k]), thr, nthr, &(cb->pn_min_d[k]), stride);
          cb->occ[k] += (double) pm[k] + (double) pd[k];
        }
      }
    }
  }
  cb->occ[0] = 0.; /* unused: node 0 has no occupancy */

  /* 3. Right sweep: maximum position of each state's band. */
  esl_vec_DSet(mass_m, M+1, 0.);
  esl_vec_DSet(mass_i, M+1, 0.);
  esl_vec_DSet(mass_d, M+1, 0.);
  esl_vec_ISet(nc_m, M+1, 0);
  esl_vec_ISet(nc_i, M+1, 0);
  esl_vec_ISet(nc_d, M+1, 0);
  for(s = nseg-1; s >= 0; s--) {
    a = s * R;
    b = ESL_MIN(L, a + R - 1);
    /* recompute this segment's Forward rows */
    cp9ck_copy_row(&(seg[0]), &(Fck[s]), M);
    for(r = a+1; r <= b; r++)
      cp9ck_fwd_any(cp9, S, dsq, i0, r, &(seg[r-1-a]), &(seg[r-a]));
    for(r = b; r >= a; r--) {
      cp9ck_bck_any(cp9, S, dsq, i0, L, r, &(broll[(r+1)%2]), &(broll[r%2]));
      F = &(seg[r-a]);
      B = &(broll[r%2]);
      if(r > 0) {
        i = i0 + r - 1;
        cp9_PostRow(cp9, S, FALSE, dsq[i], F, B, Z, rowmass[r], pm, pi, pd);
        cp9ck_fold(pm[0], i, &(mass_m[0]), &(nc_m[0]), thr, nthr, &(cb->pn_max_m[0]), stride);
        cp9ck_fold(pi[0], i, &(mass_i[0]), &(nc_i[0]), thr, nthr, &(cb->pn_max_i[0]), stride);
        cp9ck_fold(0.,    i, &(mass_d[0]), &(nc_d[0]), thr, nthr, &(cb->pn_max_d[0]), stride); /* D_0 doesn't exist */
        for(k = 1; k <= M; k++) {
          cp9ck_fold(pm[k], i, &(mass_m[k]), &(nc_m[k]), thr, nthr, &(cb->pn_max_m[k]), stride);
          cp9ck_fold(pi[k], i, &(mass_i[k]), &(nc_i[k]), thr, nthr, &(cb->pn_max_i[k]), stride);
          cp9ck_fold(pd[k], i, &(mass_d[k]), &(nc_d[k]), thr, nthr, &(cb->pn_max_d[k]), stride);
        }
      }
      else {
        /* boundary row, i = i0-1 */
        cp9_PostRow(cp9, S, TRUE, 0, F, B, Z, rowmass[0], pm, pi, pd);
        cp9ck_fold(pm[0], pos0, &(mass_m[0]), &(nc_m[0]), thr, nthr, &(cb->pn_max_m[0]), stride);
        for(k = 1; k <= M; k++)
          cp9ck_fold(pd[k], pos0, &(mass_d[k]), &(nc_d[k]), thr, nthr, &(cb->pn_max_d[k]), stride);
      }
    }
  }

  cp9_FScDestroy(S);
  free(rowmass); free(pm); free(pi); free(pd);
  free(mass_m); free(mass_i); free(mass_d);
  free(nc_m);   free(nc_i);   free(nc_d);
  free(rows);
  free(mem);
  return eslOK;

 ERROR:
  cp9_FScDestroy(S);
  if(rowmass) free(rowmass);
  if(pm)      free(pm);
  if(pi)      free(pi);
  if(pd)      free(pd);
  if(mass_m)  free(mass_m);
  if(mass_i)  free(mass_i);
  if(mass_d)  free(mass_d);
  if(nc_m)    free(nc_m);
  if(nc_i)    free(nc_i);
  if(nc_d)    free(nc_d);
  if(rows)    free(rows);
  if(mem)     free(mem);
  ESL_FAIL(eslEMEM, errbuf, "cp9_CheckptFB2HMMBands(): out of memory");
}
