
/* hmmband.c
 * EPN 12.16.05 
 * 
 * Functions to support deriving bands for a constrained CM
 * parse of a target sequence using CM. Bands are derived
 * from CM plan 9 HMM (CP9 HMM) Forward/Backward parses of
 * the target.
 */

#include <esl_config.h>
#include <p7_config.h>
#include "config.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <float.h>
#include <limits.h>
#include <math.h>

#include "easel.h"
#include "esl_stack.h"
#include "esl_vectorops.h"

#include "hmmer.h"

#include "infernal.h"


static int          cp9_FB2Posteriors(CP9_t *cp9, char *errbuf, ESL_DSQ *dsq, int i0, int j0, CP9_FMX *fmx, CP9_FMX *bmx, CP9_FMX *pmx,
				      int did_fwd_scan, int did_bck_scan, CP9Bands_t *cp9b);
static int          cp9_Post2HMMBands        (CP9_t *hmm, char *errbuf, CP9_FMX *pmx, CP9Bands_t *cp9b, 
				              int i0, int j0, int M, double p_thresh, int did_fwd_scan, int did_bck_scan, int do_old_hmm2ij, int debug_level);
static int          cp9_Post2HMMBandsWithSums(CP9_t *hmm, char *errbuf, CP9_FMX *pmx, CP9Bands_t *cp9b, 
					      int i0, int j0, int M, double p_thresh, int do_old_hmm2ij, int debug_level);
static void         cp9_FillPostSums(CP9_FMX *post, CP9Bands_t *cp9, int i0, int j0);
static int          HMMBandsEnforceValidParse(CP9_t *cp9, CP9Bands_t *cp9b, CP9Map_t *cp9map, char *errbuf, int i0, int j0, int doing_search,  
					      int **ret_r_mn, int **ret_r_mx, int **ret_r_in,  int **ret_r_ix, int **ret_r_dn, int **ret_r_dx,
					      int **ret_r_nn_i, int **ret_r_nx_i, int **ret_r_nn_j, int **ret_r_nx_j);
static int          HMMBandsFixUnreachable(CP9Bands_t *cp9b, char *errbuf, int k, int r_prv_min, int r_prv_max, int r_insert_prv_min);
static int          HMMBandsFillGap(CP9Bands_t *cp9b, char *errbuf, int k, int min1, int max1, int min2, int max2, int prv_nd_r_mn, int prv_nd_r_dn);
static int          hmmbands2cmbands(CM_t *cm, char *errbuf, CP9_t *cp9, CP9Bands_t *cp9b,
				     int i0, int j0, int doing_search, int pass_idx, int debug_level);
static int          ckpt_prepare(CM_t *cm, char *errbuf, ESL_DSQ *dsq, int i0, int j0, int doing_search, int pass_idx,
				 int do_iterate, double maxtau, CP9_t **ret_cp9, CP9_CKPTBANDS **ret_cb);
static int          ckpt_bands2cmbands(CM_t *cm, char *errbuf, CP9_t *cp9, CP9_CKPTBANDS *cb, CP9Bands_t *cp9b,
				       int i0, int j0, int doing_search, int pass_idx, int debug_level);
#if eslDEBUGLEVEL >= 3
static int          CMBandsCheckValidParse(CM_t *cm, CP9Bands_t *cp9b, char *errbuf, int i0, int j0, int doing_search);
#endif

/* EPN 10.28.06
 * Function: AllocCP9Bands()
 * 
 * Purpose:  Allocate the arrays needed for creating i and j
 *           bands on a CM based on a CP9 parse. See infernal.h
 *           for description of this structure.
 *
 * Args:    
 * cm_M                - number of states in the CM
 * hmm_M               - number of nodes in the CP9 HMM for the CM
 * Returns: (void) 
 *
 */

CP9Bands_t *
AllocCP9Bands(int cm_M, int hmm_M)
{
  int status;
  CP9Bands_t  *cp9bands;

  ESL_ALLOC(cp9bands, sizeof(CP9Bands_t));

  cp9bands->cm_M  = cm_M;
  cp9bands->hmm_M = hmm_M;

  cp9bands->sp1 = cp9bands->sp2 = cp9bands->ep1 = cp9bands->ep2 = -1;
  cp9bands->thresh1          = DEFAULT_CP9BANDS_THRESH1;    /* 0.01 */
  cp9bands->thresh2          = DEFAULT_CP9BANDS_THRESH2;    /* 0.98 */
  cp9bands->aln_unscaled     = FALSE;
  cp9bands->Rmarg_imin = cp9bands->Lmarg_jmin = -1;
  cp9bands->Rmarg_imax = cp9bands->Lmarg_jmax = -2;
  cp9bands->hmm_sc     = -eslINFINITY;
  cp9bands->im_widened    = FALSE;
  cp9bands->endhull_retry = FALSE;

  ESL_ALLOC(cp9bands->Jvalid, sizeof(int) * (cm_M+1));
  ESL_ALLOC(cp9bands->Lvalid, sizeof(int) * (cm_M+1));
  ESL_ALLOC(cp9bands->Rvalid, sizeof(int) * (cm_M+1));
  ESL_ALLOC(cp9bands->Tvalid, sizeof(int) * (cm_M+1));
  esl_vec_ISet(cp9bands->Jvalid, cm_M+1, TRUE);
  esl_vec_ISet(cp9bands->Lvalid, cm_M+1, TRUE);
  esl_vec_ISet(cp9bands->Rvalid, cm_M+1, TRUE);
  esl_vec_ISet(cp9bands->Tvalid, cm_M, TRUE);
  cp9bands->Tvalid[cm_M] = FALSE;

  ESL_ALLOC(cp9bands->pn_min_m, sizeof(int) * (cp9bands->hmm_M+1));
  ESL_ALLOC(cp9bands->pn_max_m, sizeof(int) * (cp9bands->hmm_M+1));
  ESL_ALLOC(cp9bands->pn_min_i, sizeof(int) * (cp9bands->hmm_M+1));
  ESL_ALLOC(cp9bands->pn_max_i, sizeof(int) * (cp9bands->hmm_M+1));
  ESL_ALLOC(cp9bands->pn_min_d, sizeof(int) * (cp9bands->hmm_M+1));
  ESL_ALLOC(cp9bands->pn_max_d, sizeof(int) * (cp9bands->hmm_M+1));
  ESL_ALLOC(cp9bands->sum_pn_m, sizeof(double) * (cp9bands->hmm_M+1));
  ESL_ALLOC(cp9bands->sum_pn_i, sizeof(double) * (cp9bands->hmm_M+1));
  ESL_ALLOC(cp9bands->sum_pn_d, sizeof(double) * (cp9bands->hmm_M+1));
  ESL_ALLOC(cp9bands->occ,      sizeof(double) * (cp9bands->hmm_M+1));
  esl_vec_ISet(cp9bands->pn_min_m, cp9bands->hmm_M+1, 0);
  esl_vec_ISet(cp9bands->pn_max_m, cp9bands->hmm_M+1, 0);
  esl_vec_ISet(cp9bands->pn_min_i, cp9bands->hmm_M+1, 0);
  esl_vec_ISet(cp9bands->pn_max_i, cp9bands->hmm_M+1, 0);
  esl_vec_ISet(cp9bands->pn_min_d, cp9bands->hmm_M+1, 0);
  esl_vec_ISet(cp9bands->pn_max_d, cp9bands->hmm_M+1, 0);
  esl_vec_DSet(cp9bands->sum_pn_m, cp9bands->hmm_M+1, 0.);
  esl_vec_DSet(cp9bands->sum_pn_i, cp9bands->hmm_M+1, 0.);
  esl_vec_DSet(cp9bands->sum_pn_d, cp9bands->hmm_M+1, 0.);
  esl_vec_DSet(cp9bands->occ,      cp9bands->hmm_M+1, 0.);

  ESL_ALLOC(cp9bands->imin,       sizeof(int)   * cp9bands->cm_M);
  ESL_ALLOC(cp9bands->imax,       sizeof(int)   * cp9bands->cm_M);
  ESL_ALLOC(cp9bands->jmin,       sizeof(int)   * cp9bands->cm_M);
  ESL_ALLOC(cp9bands->jmax,       sizeof(int)   * cp9bands->cm_M);
  ESL_ALLOC(cp9bands->safe_hdmin, sizeof(int)   * cp9bands->cm_M);
  ESL_ALLOC(cp9bands->safe_hdmax, sizeof(int)   * cp9bands->cm_M);
  esl_vec_ISet(cp9bands->imin, cp9bands->cm_M, 0);
  esl_vec_ISet(cp9bands->imax, cp9bands->cm_M, 0);
  esl_vec_ISet(cp9bands->jmin, cp9bands->cm_M, 0);
  esl_vec_ISet(cp9bands->jmax, cp9bands->cm_M, 0);
  esl_vec_ISet(cp9bands->safe_hdmin, cp9bands->cm_M, 0);
  esl_vec_ISet(cp9bands->safe_hdmax, cp9bands->cm_M, 0);
  ESL_ALLOC(cp9bands->hdmin,      sizeof(int *) * cp9bands->cm_M);
  ESL_ALLOC(cp9bands->hdmax,      sizeof(int *) * cp9bands->cm_M);
  ESL_ALLOC(cp9bands->hd_dn,      sizeof(int)   * cp9bands->cm_M);
  esl_vec_ISet(cp9bands->hd_dn, cp9bands->cm_M, 0);  /* brief 26_0430-157: per-state d-band floor for hd_min()/hd_max() recompute */
  cp9bands->hdmin_mem = NULL;
  cp9bands->hdmax_mem = NULL;
  /* NOTE: cp9bands->hdmin and hdmax are 2D arrays, the ptrs are 
   * alloc'ed here, but the actually memory is alloc'ed by
   * hmmband.c:cp9_Seq2Bands() with a call to hmmband.c:cp9_GrowHDBands(). 
   */
  cp9bands->hd_needed  = 0;
  cp9bands->hd_alloced = 0;

  cp9bands->tau        = -1.; /* invalid, reset each time bands are calculated */
  return cp9bands;

 ERROR:
  cm_Fail("Memory allocation error.\n");
  return NULL; /* never reached */
}

/* Function: SizeofCP9Bands() 
 * Returns:  Size (Mb) of cp9b.
 */
float
SizeofCP9Bands(CP9Bands_t *cp9b)
{
  float bytes = 0.;

  bytes += sizeof(CP9Bands_t);

  /* following from AllocCP9Bands() */
  bytes += sizeof(int) * (cp9b->cm_M+1); /* Jvalid */
  bytes += sizeof(int) * (cp9b->cm_M+1); /* Lvalid */
  bytes += sizeof(int) * (cp9b->cm_M+1); /* Rvalid */
  bytes += sizeof(int) * (cp9b->cm_M+1); /* Tvalid */

  bytes += sizeof(int) * (cp9b->hmm_M+1); /* pn_min_m */
  bytes += sizeof(int) * (cp9b->hmm_M+1); /* pn_max_m */
  bytes += sizeof(int) * (cp9b->hmm_M+1); /* pn_min_i */
  bytes += sizeof(int) * (cp9b->hmm_M+1); /* pn_max_i */
  bytes += sizeof(int) * (cp9b->hmm_M+1); /* pn_min_d */
  bytes += sizeof(int) * (cp9b->hmm_M+1); /* pn_max_d */
  bytes += sizeof(double) * (cp9b->hmm_M+1); /* sum_pn_m */
  bytes += sizeof(double) * (cp9b->hmm_M+1); /* sum_pn_i */
  bytes += sizeof(double) * (cp9b->hmm_M+1); /* sum_pn_d */
  bytes += sizeof(double) * (cp9b->hmm_M+1); /* occ */

  bytes += sizeof(int) *  cp9b->cm_M; /* imin */
  bytes += sizeof(int) *  cp9b->cm_M; /* imax */
  bytes += sizeof(int) *  cp9b->cm_M; /* jmin */
  bytes += sizeof(int) *  cp9b->cm_M; /* jmax */
  bytes += sizeof(int) *  cp9b->cm_M; /* safe_hdmin */
  bytes += sizeof(int) *  cp9b->cm_M; /* safe_hdmax */
  bytes += sizeof(int *) *  cp9b->cm_M; /* hdmin */
  bytes += sizeof(int *) *  cp9b->cm_M; /* hdmax */
  bytes += sizeof(int) *  cp9b->cm_M; /* hd_dn (brief 26_0430-157) */

  bytes += sizeof(int) * cp9b->hd_alloced; /* hdmin (brief 26_0430-157: hd_alloced==0, no flat array) */
  bytes += sizeof(int) * cp9b->hd_alloced; /* hdmax (brief 26_0430-157: hd_alloced==0, no flat array) */

  return bytes / 1000000.;
}

/* Function: FreeCP9Bands() 
 * Returns: (void) 
 */
void 
FreeCP9Bands(CP9Bands_t *cp9bands)
{
  free(cp9bands->imin);
  free(cp9bands->imax);
  free(cp9bands->jmin);
  free(cp9bands->jmax);
  free(cp9bands->safe_hdmin);
  free(cp9bands->safe_hdmax);
  if(cp9bands->hdmin_mem != NULL)
    free(cp9bands->hdmin_mem); /* all v were malloc'ed as a block */
  if(cp9bands->hdmax_mem != NULL) 
    free(cp9bands->hdmax_mem); /* all v were malloc'ed as a block */
  free(cp9bands->hdmin);
  free(cp9bands->hdmax);
  free(cp9bands->hd_dn);

  free(cp9bands->pn_min_m);
  free(cp9bands->pn_max_m);
  free(cp9bands->pn_min_i);
  free(cp9bands->pn_max_i);
  free(cp9bands->pn_min_d);
  free(cp9bands->pn_max_d);
  free(cp9bands->sum_pn_m);
  free(cp9bands->sum_pn_i);
  free(cp9bands->sum_pn_d);
  free(cp9bands->occ);

  free(cp9bands->Jvalid);
  free(cp9bands->Lvalid);
  free(cp9bands->Rvalid);
  free(cp9bands->Tvalid);

  free(cp9bands);
}

/* Function: cp9_Seq2Bands
 * Date    : EPN, Mon Jan  8 07:23:34 2007
 *           EPN, Wed Oct 17 04:53:58 2007  [updated/optimized]
 *
 * Purpose:  Given a CM with precalc'ed CP9 HMM and CP9Map, a sequence and 
 *           a CP9Bands_t structure, calculate the HMM bands and store them
 *           in the CP9Bands_t structure.
 *           
 * Args:     cm           - the covariance model
 *           errbuf       - char buffer for reporting errors
 *           fmx          - float CP9 dp matrix for Forward()
 *           bmx          - float CP9 dp matrix for Backward()
 *           pmx          - float CP9 dp matrix to fill with posteriors, can == bmx
 *           dsq          - sequence in digitized form
 *           i0           - start of target subsequence (often 1, beginning of sq)
 *           j0           - end of target subsequence (often L, end of sq)
 *           cp9b         - PRE-ALLOCATED, the HMM bands for this sequence, filled here.
 *           doing_search - TRUE if we're going to use these HMM bands for search, not alignment
 *           pass_idx     - pipeline pass index, tells us which truncation modes to allow, if any
 *           debug_level  - verbosity level for debugging printf()s
 *
 * Return:  eslOK on success;
 * 
 */
int
cp9_Seq2Bands(CM_t *cm, char *errbuf, CP9_FMX *fmx, CP9_FMX *bmx, CP9_FMX *pmx, ESL_DSQ *dsq, int i0, int j0, CP9Bands_t *cp9b, int doing_search, int pass_idx, int debug_level)
{
  int    status;
  CP9_t *cp9 = NULL;
  int    do_fwd_scan, do_bck_scan;

  if((status = cp9_Seq2PosteriorMatrix(cm, errbuf, fmx, bmx, pmx, dsq, i0, j0, cp9b, doing_search, pass_idx,
				       &cp9, &do_fwd_scan, &do_bck_scan)) != eslOK) return status;
  if((status = cp9_Posteriors2Bands(cm, errbuf, cp9, pmx, cp9b, i0, j0,
				    doing_search, pass_idx, do_fwd_scan, do_bck_scan, debug_level)) != eslOK) return status;
  return eslOK;
}

/* Function: cp9_Seq2PosteriorMatrix()
 * Date:     EPN, 2026-04-22
 *
 * Purpose:  Phase 1 of the cp9 band derivation pipeline. Resolves the
 *           cp9 profile + scan flags from pass_idx, runs cp9_Forward()
 *           and cp9_Backward() to fill <fmx> and <bmx>, then the
 *           posterior pass (cp9_FB2Posteriors()): <pmx> gets the
 *           posterior probability of every state at every position,
 *           each row normalized by its own total mass, and cp9b->occ the
 *           node occupancies the start/end predictor uses. <pmx> may be
 *           <bmx>, which is then overwritten. Does NOT touch cm->tau /
 *           cp9b->thresh1,2, so cp9_IterateSeq2Bands() calls it once
 *           per sequence and reuses <pmx> and cp9b->occ across its
 *           tau/thresh ratchet iterations.
 *
 * Args:     cm              - the covariance model
 *           errbuf          - for error messages
 *           fmx, bmx        - float CP9 matrices, grown and filled here
 *           pmx             - float CP9 matrix for the posteriors, may be bmx
 *           dsq             - digitized target sequence
 *           i0, j0          - target subsequence bounds
 *           cp9b            - CP9 bands; occ and hmm_sc are set here
 *           doing_search    - TRUE if bands are for a search, not alignment
 *           pass_idx        - pipeline pass index (picks cp9 profile)
 *           ret_cp9         - RETURN: the cp9 profile used
 *           ret_do_fwd_scan - RETURN: TRUE if Forward ran in scan mode
 *           ret_do_bck_scan - RETURN: TRUE if Backward ran in scan mode
 *
 * Returns:  eslOK on success.
 */
int
cp9_Seq2PosteriorMatrix(CM_t *cm, char *errbuf, CP9_FMX *fmx, CP9_FMX *bmx, CP9_FMX *pmx, ESL_DSQ *dsq,
			int i0, int j0, CP9Bands_t *cp9b, int doing_search, int pass_idx,
			CP9_t **ret_cp9, int *ret_do_fwd_scan, int *ret_do_bck_scan)
{
  int    status;
  float  sc;
  int    do_fwd_scan, do_bck_scan;
  CP9_t *cp9 = NULL;

  /* Contract checks */
  if(cm->cp9map == NULL) ESL_FAIL(eslEINCOMPAT, errbuf, "cp9_Seq2PosteriorMatrix, but cm->cp9map is NULL.\n");
  if(dsq == NULL)        ESL_FAIL(eslEINCOMPAT, errbuf, "cp9_Seq2PosteriorMatrix, dsq is NULL.");
  if(i0 > j0)            ESL_FAIL(eslEINCOMPAT, errbuf, "cp9_Seq2PosteriorMatrix, i0: %d > j0: %d\n", i0, j0);
  if(cm->tau > 0.5)      ESL_FAIL(eslEINCOMPAT, errbuf, "cp9_Seq2PosteriorMatrix, cm->tau (%f) > 0.5, we can't deal.", cm->tau);

  /* Determine which cp9 HMM to use based on pass_idx */
  switch(pass_idx) {
  case PLI_PASS_5P_ONLY_FORCE:   cp9 = cm->Rcp9; break;
  case PLI_PASS_3P_ONLY_FORCE:   cp9 = cm->Lcp9; break;
  case PLI_PASS_5P_AND_3P_FORCE: cp9 = cm->Tcp9; break;
  case PLI_PASS_5P_AND_3P_ANY:   cp9 = cm->Tcp9; break;
  default:                       cp9 = cm->cp9;  break;
  }
  if(cp9 == NULL) ESL_FAIL(eslEINCOMPAT, errbuf, "cp9_Seq2PosteriorMatrix, relevant cp9 is NULL.\n");

  /* Scan-mode decision: for alignment, or for search with HMM banded
   * alignment bands, parses must start at i0 and end at j0; otherwise a
   * pass that does not force the first (final) residue to be emitted
   * lets parses begin (end) anywhere. */
  if((! doing_search) || (cm->search_opts & CM_SEARCH_HMMALNBANDS)) {
    do_fwd_scan = do_bck_scan = FALSE;
  }
  else {
    do_fwd_scan = cm_pli_PassEnforcesFirstRes(pass_idx) ? FALSE : TRUE;
    do_bck_scan = cm_pli_PassEnforcesFinalRes(pass_idx) ? FALSE : TRUE;
  }

  /* Run Forward and Backward */
  if((status = cp9_Forward(cp9, errbuf, fmx, dsq, i0, j0,
			   do_fwd_scan, (! doing_search), FALSE, NULL, NULL, &sc)) != eslOK) return status;
  if((status = cp9_Backward(cp9, errbuf, bmx, dsq, i0, j0,
			    do_bck_scan, (! doing_search), FALSE, NULL, NULL, &sc)) != eslOK) return status;

  if(cm->align_opts & CM_ALIGN_CHECKFB) {
    if((status = cp9_CheckFB(fmx, bmx, cp9, errbuf, sc, i0, j0, dsq)) != eslOK) return status;
    printf("Forward/Backward matrices checked.\n");
  }

  /* Posteriors and node occupancies, once per sequence */
  if((status = cp9_FB2Posteriors(cp9, errbuf, dsq, i0, j0, fmx, bmx, pmx, do_fwd_scan, do_bck_scan, cp9b)) != eslOK) return status;

  *ret_cp9         = cp9;
  *ret_do_fwd_scan = do_fwd_scan;
  *ret_do_bck_scan = do_bck_scan;
  return eslOK;
}

/* Function: cp9_Posteriors2Bands()
 * Date:     EPN, 2026-04-22
 *
 * Purpose:  Phase 2 of the cp9 band derivation pipeline. Given the
 *           posterior matrix <pmx> and node occupancies (cp9b->occ) from
 *           cp9_Seq2PosteriorMatrix(), derives HMM bands using cm->tau
 *           (via cp9_Post2HMMBands()), truncation candidate arrays using
 *           cp9b->thresh1,2 and the occupancies, and CM ij/d bands.
 *
 *           This phase IS tau/thresh-dependent; cp9_IterateSeq2Bands()
 *           calls it repeatedly to tighten bands without recalculating
 *           Forward, Backward or the posteriors. <pmx> is not modified.
 *
 * Args:     cm           - the covariance model
 *           errbuf       - for error messages
 *           cp9          - cp9 profile (returned by cp9_Seq2PosteriorMatrix)
 *           pmx          - posteriors from cp9_Seq2PosteriorMatrix(); read-only here
 *           cp9b         - pre-allocated, filled here
 *           i0, j0       - subsequence bounds
 *           doing_search - TRUE if bands are for a search
 *           pass_idx     - pipeline pass index
 *           do_fwd_scan  - returned by cp9_Seq2PosteriorMatrix
 *           do_bck_scan  - returned by cp9_Seq2PosteriorMatrix
 *           debug_level  - verbosity
 *
 * Returns:  eslOK on success.
 */
int
cp9_Posteriors2Bands(CM_t *cm, char *errbuf, CP9_t *cp9, CP9_FMX *pmx, CP9Bands_t *cp9b, int i0, int j0,
		     int doing_search, int pass_idx, int do_fwd_scan, int do_bck_scan, int debug_level)
{
  int status;
  int use_sums      = ((cm->align_opts & CM_ALIGN_SUMS)      || (cm->search_opts & CM_SEARCH_SUMS))      ? TRUE : FALSE;
  int do_old_hmm2ij = ((cm->align_opts & CM_ALIGN_HMM2IJOLD) || (cm->search_opts & CM_SEARCH_HMM2IJOLD)) ? TRUE : FALSE;

  /* Step: posteriors -> HMM bands (tau-dependent via 1-cm->tau). */
  if(use_sums) {
    if((status = cp9_Post2HMMBandsWithSums(cp9, errbuf, pmx, cp9b, i0, j0, cp9b->hmm_M,
					   (1.-cm->tau), do_old_hmm2ij, debug_level)) != eslOK) return status;
  }
  else {
    if((status = cp9_Post2HMMBands(cp9, errbuf, pmx, cp9b, i0, j0, cp9b->hmm_M,
				   (1.-cm->tau), do_fwd_scan, do_bck_scan, do_old_hmm2ij, debug_level)) != eslOK) return status;
  }
  return hmmbands2cmbands(cm, errbuf, cp9, cp9b, i0, j0, doing_search, pass_idx, debug_level);
}

/* hmmbands2cmbands()
 *
 * The part of cp9_Posteriors2Bands() after the HMM bands are set:
 * truncation candidates, dead-node widening, and the CM bands. Node
 * occupancies for the truncation candidates are in cp9b->occ (see
 * cp9_PredictStartAndEndPositions()).
 */
static int
hmmbands2cmbands(CM_t *cm, char *errbuf, CP9_t *cp9, CP9Bands_t *cp9b,
		 int i0, int j0, int doing_search, int pass_idx, int debug_level)
{
  int status;
  int do_old_hmm2ij = ((cm->align_opts & CM_ALIGN_HMM2IJOLD) || (cm->search_opts & CM_SEARCH_HMM2IJOLD)) ? TRUE : FALSE;
  int do_trunc      = cm_pli_PassAllowsTruncation(pass_idx);

  if(debug_level > 0) cp9_DebugPrintHMMBands(stdout, j0, cp9b, cm->tau, 1);

  /* Step: Marginal-alignment candidate states (thresh1/thresh2-dependent, only for truncation passes). */
  if(do_trunc) {
    cp9_PredictStartAndEndPositions(cp9b, i0, j0, doing_search);
    if((status = cp9_MarginalCandidatesFromStartEndPositions(cm, cp9b, pass_idx, errbuf)) != eslOK) return status;
  }
  else {
    esl_vec_ISet(cp9b->Jvalid, cm->M+1, TRUE);
    esl_vec_ISet(cp9b->Lvalid, cm->M+1, FALSE);
    esl_vec_ISet(cp9b->Rvalid, cm->M+1, FALSE);
    esl_vec_ISet(cp9b->Tvalid, cm->M+1, FALSE);

    /* brief 26_0821-078: port of the brief 26_0430-201 dead-node widening from
     * the checkpointed band-indexed p7 deriver to this, the default (classic)
     * CP9 posterior band deriver, for ALIGNMENT only.
     *
     * A "dead" HMM node k is one with literally zero posterior evidence at
     * every substate (pn_min_{m,i,d}[k] == -1). A contiguous run of them
     * collapses the CM's normal left-to-right MATL/MATR/MATP chain, because
     * each node's (i,j) band is a mandatory gateway for every downstream
     * node's reachability. cp9_HMM2ijBands()'s "final, brutal hack" (gated on
     * hmm_is_localized && cm_is_fully_localized) only ever widens CM node 1;
     * it does not, and structurally cannot, bridge a dead run. The result is
     * that the degenerate local-begin-then-EL escape parse at node 1 becomes
     * the ONLY valid parse, and a real, correctly-banded, far higher-scoring
     * parse elsewhere in the tree is silently discarded -- no error, no
     * warning, exit 0, a single-consensus-column alignment with a large
     * negative bit score. Truncated passes have an escape hatch built from
     * cp9_PredictStartAndEndPositions()'s Lmarg/Rmarg marginal candidates
     * (the do_trunc branch above); the non-truncated path has none, which is
     * why this widening is confined to this branch.
     *
     * Bound each dead node by its NEAREST VALID NEIGHBORS on either side, not
     * by the full i0..j0 span. brief 26_0430-201 measured that an unbounded
     * i0..j0 widening over-widens a trailing dead run and lets CYK extend the
     * alignment past the model's real, evidence-backed endpoint (the reported
     * model end position ran all the way out to the literal last consensus
     * column). Nearest-neighbor bounding keeps each widened node's admissible
     * (i,j) span consistent with where the model actually has evidence.
     *
     * Both sweeps and the widening run over k = 1..hmm_M and deliberately
     * EXCLUDE node 0. That is the one place this differs from the
     * checkpointed original, and it is required here: in this deriver
     * cp9_Post2HMMBands() sets pn_min_m[0] = pn_max_m[0] = i0-1 as a
     * NON-EMITTER sentinel for M_0 (and HMMBandsEnforceValidParse() requires
     * pn_min_m[0] == i0-1 for alignment). Seeding the left-to-right sweep at
     * k = 0 would therefore pick that sentinel up on the first iteration and
     * propagate i0-1 as the lower bound for a leading dead run -- yielding
     * imin[v] = i0-1 for real emitting states, which violates the documented
     * imin[v] >= i0 >= 1 requirement. Every affected sequence measured for
     * this change has its dead run starting at k = 1, so this is the common
     * case, not a corner. Excluding node 0 from the widening loop likewise
     * keeps that asserted sentinel from ever being overwritten.
     *
     * Gated on (! doing_search) so that no search path can be affected: every
     * search caller of this function (and of cp9_IterateSeq2Bands()) passes
     * doing_search = TRUE, and the alignment driver in cm_alndata.c passes
     * FALSE. Gated on CMH_LOCAL_BEGIN to match the brutal hack's own
     * local-configuration precondition; glocal alignment always has the full
     * parse geometrically available and needs no widening. */
    cp9b->im_widened = FALSE;
    if((! doing_search) && (cm->flags & CMH_LOCAL_BEGIN)) {
      int k;
      int hmm_M = cp9b->hmm_M;
      int *lb, *ub;
      int cur;
      lb = malloc(sizeof(int) * (hmm_M+1));
      ub = malloc(sizeof(int) * (hmm_M+1));
      if(lb == NULL || ub == NULL) { if(lb) free(lb); if(ub) free(ub); ESL_FAIL(eslEMEM, errbuf, "cp9_Posteriors2Bands(): out of memory allocating dead-node bound arrays"); }
      /* left-to-right: lb[k] = nearest valid pn_min_m at or left of k (k >= 1), else i0 */
      cur = i0;
      for(k = 1; k <= hmm_M; k++) {
        if(cp9b->pn_min_m[k] != -1) cur = cp9b->pn_min_m[k];
        lb[k] = cur;
      }
      /* right-to-left: ub[k] = nearest valid pn_max_m at or right of k (k >= 1), else j0 */
      cur = j0;
      for(k = hmm_M; k >= 1; k--) {
        if(cp9b->pn_max_m[k] != -1) cur = cp9b->pn_max_m[k];
        ub[k] = cur;
      }
      for(k = 1; k <= hmm_M; k++) {
        if(cp9b->pn_min_m[k] == -1 && cp9b->pn_min_i[k] == -1 && cp9b->pn_min_d[k] == -1) {
          cp9b->pn_min_m[k] = cp9b->pn_min_i[k] = cp9b->pn_min_d[k] = lb[k];
          cp9b->pn_max_m[k] = cp9b->pn_max_i[k] = cp9b->pn_max_d[k] = ub[k];
          /* the last node's insert maps to ROOT_IR; record that it got a band
           * with no posterior evidence so the --mxsize fallback can withdraw
           * it (cp9_EndHullRetryBands(), brief 26_0821-103) */
          if(k == hmm_M) cp9b->im_widened = TRUE;
        }
      }
      free(lb);
      free(ub);
    }
  }

  /* Step: HMM bands -> CM bands. */
  if(do_old_hmm2ij) {
    if((status = cp9_HMM2ijBands_OLD(cm, errbuf, cp9b, cm->cp9map, i0, j0, doing_search, debug_level)) != eslOK) return status;
  }
  else {
    if((status = cp9_HMM2ijBands(cm, errbuf, cp9, cp9b, cm->cp9map, i0, j0, doing_search, do_trunc, debug_level)) != eslOK) return status;
  }

  if((status = cp9_GrowHDBands(cp9b, errbuf)) != eslOK) return status;
  ij2d_bands(cm, cp9b, do_trunc, debug_level);

#if eslDEBUGLEVEL >= 1
  if((status = cp9_ValidateBands(cm, errbuf, cp9b, i0, j0, do_trunc)) != eslOK) return status;
  ESL_DPRINTF1(("#DEBUG: bands validated.\n"));
#endif
  if(debug_level > 0) debug_print_ij_bands(cm);
  if(debug_level > 0) PrintDPCellsSaved_jd(cm, cp9b, (j0-i0+1));

  return eslOK;
}

/* Function:  cp9_IterateSeq2Bands()
 * Incept:    EPN, Thu Mar  1 17:56:42 2012
 *
 * Purpose:   Increase cm->tau (tighten HMM bands) by multiplying it
 *            by TAU_MULTIPLIER (2.0) until required HMM banded matrix
 *            size is below <size_limit> Mb, or cm->tau is greater than
 *            <maxtau>.
 *
 *            If we're doing a truncated alignment (which we can figure
 *            out based on the value of <pass_idx>) then we also increase
 *            cp9b->thresh1 and decrease cp9b->thresh2 by a hard-coded
 *            value into the maximum/minimum is reached for them as 
 *            wel..
 *
 *            Since we can't determine the required size of a HB
 *            matrix unless we have filled a CP9Bands_t object
 *            (cm->cp9b), we need to recalculate bands each time tau,
 *            (and possibly thresh1 and thresh2) are modified and then
 *            check size of resulting matrix given the bands.
 *
 *            Upon returning cm->tau, cm->cp9b->tau, cm->cp9b->thresh1
 *            and cm->cp9b->thresh2 may have been changed.
 *
 *            For a truncated alignment sized with the banded EL estimate
 *            (cp9_[Checkpt]IterateSeq2BandsELBanded()), if the matrix
 *            is still too big when tau, thresh1 and thresh2 have all
 *            reached their limits, the tightening is repeated once from
 *            the starting values with cm->cp9b->aln_unscaled set, so the
 *            start/end predictor uses thresh2 as it is rather than
 *            rescaled (cp9_AlignThresh2Used()).
 *
 * Args       cm           - the CM
 *            errbuf       - for error messages
 *            dsq          - sequence we're aligning
 *            i0           - first position in dsq to align (usually 1)
 *            j0           - final position in dsq to align (usually sq->n)
 *            pass_idx     - pipeline pass index
 *            size_limit   - max allowed size of an HB mx, in Mb
 *            doing_search - TRUE if we're going to use these HMM bands for search, not alignment
 *            do_sample    - TRUE if bands will eventually be used for sampling a parsetree
 *            do_post      - TRUE if bands will eventually be used for posterior alignment
 *            do_iterate   - TRUE to attempt to iteratively tighten bands until matrix is small enough
 *            maxtau       - max value allowed for cm->tau
 *            xtau         - we multiply tau by this at each iteration (must be > 1.1)
 *            ret_Mb       - RETURN: required Mb for HB mx for cm->tau upon exit.
 *
 * Returns:   <eslOK> on success.
 *            <eslERANGE> if required matrix size is > <size_limit>,
 *            for cm->tau = maxtau.
 *            A different error code upon an error, errbuf is filled.
 */
static int
iterate_seq2bands_ex(CM_t *cm, char *errbuf, ESL_DSQ *dsq, int64_t i0, int64_t j0, int pass_idx, float size_limit, int doing_search, int do_sample, int do_post, int do_iterate, int do_checkpt, char ckpt_mode, double maxtau, int el_banded, int use_ckpt_cp9, float *ret_Mb)
{
  int     status;
  int     do_trunc = cm_pli_PassAllowsTruncation(pass_idx);
  /* sizes of matrices, note enforce hbmx_Mb < size_limit, not tot_Mb < size_limit */
  float   cp9mx_Mb = 0.; /* approximate size in Mb required for CP9 matrices */
  float   hbmx_Mb = 0.;  /* approximate size in Mb required for HMM banded matrix */
  float   tot_Mb;        /* cp9mx_Mb + hbmx_Mb */
  int     tau_at_limit     = FALSE;
  int     thresh1_at_limit = (do_trunc) ? FALSE : TRUE;
  int     thresh2_at_limit = (do_trunc) ? FALSE : TRUE;
  CP9_t  *cp9 = NULL;
  int     do_fwd_scan, do_bck_scan;
  CP9_CKPTBANDS *cb = NULL; /* if use_ckpt_cp9: HMM bands for every tau the loop below can try */
  int     niter = 0;       /* number of band derivations (1 = bands were not tightened) */
  float   hbmx_prev = 0.;  /* hbmx_Mb of the previous iteration */
  double  tau_prev  = cm->tau; /* cm->tau of the previous iteration */
  float   need_tau_before = 0.; /* hbmx_Mb just before the last increase of tau (0. if none) */
  float   need_tau_after  = 0.; /* hbmx_Mb just after  the last increase of tau */
  /* brief 26_0821-220: a second grid when the first is exhausted (see below) */
  int     do_grid2 = (el_banded && do_trunc && do_iterate && (! doing_search) && (! do_checkpt)) ? TRUE : FALSE;
  double  tau0     = cm->tau;
  float   thresh1_0 = cm->cp9b->thresh1;
  float   thresh2_0 = cm->cp9b->thresh2;

  cm->cp9b->aln_unscaled = FALSE;

  if(use_ckpt_cp9) {
    /* Checkpointed CP9 F/B, once: HMM bands for every tau this loop can try,
     * identical to the full-matrix ones, without the two L x M CP9 matrices
     * (cm->cp9_fmx and cm->cp9_fbmx are not used). */
    if((status = ckpt_prepare(cm, errbuf, dsq, i0, j0, doing_search, pass_idx, do_iterate, maxtau, &cp9, &cb)) != eslOK) goto ERROR;
  }
  else {
    /* Forward, Backward and the posteriors once per sequence (tau-independent);
     * the posteriors overwrite the Backward matrix and are reused by every
     * ratchet iteration below, which only re-derives the bands from them. */
    if((status = cp9_Seq2PosteriorMatrix(cm, errbuf, cm->cp9_fmx, cm->cp9_fbmx, cm->cp9_fbmx, dsq, i0, j0, cm->cp9b, doing_search, pass_idx,
					 &cp9, &do_fwd_scan, &do_bck_scan)) != eslOK) goto ERROR;
  }

  while(1) {
    if(use_ckpt_cp9) {
      if((status = ckpt_bands2cmbands(cm, errbuf, cp9, cb, cm->cp9b, i0, j0, doing_search, pass_idx, 0)) != eslOK) goto ERROR;
    }
    else {
      if((status = cp9_Posteriors2Bands(cm, errbuf, cp9, cm->cp9_fbmx, cm->cp9b, i0, j0,
					doing_search, pass_idx, do_fwd_scan, do_bck_scan, 0)) != eslOK) goto ERROR;
    }
    if(doing_search) {
      if(do_trunc) { if((status = cm_tr_hb_mx_SizeNeeded(cm, errbuf, cm->cp9b, j0-i0+1, NULL, NULL, NULL, NULL, &hbmx_Mb)) != eslOK) goto ERROR; }
      else         { if((status = cm_hb_mx_SizeNeeded   (cm, errbuf, cm->cp9b, j0-i0+1, NULL, &hbmx_Mb)) != eslOK) goto ERROR; }
    }
    else if(do_checkpt) {
      /* brief 26_0821-014: the caller has already established that the CHECKPOINTED
       * engine is the one that will run for this sequence, so ratchet against ITS
       * working set, not the full HMM-banded cube the checkpointed engine never
       * allocates.  Budget = ckptdpmb + emxmb, exactly the quantity the --mxsize
       * escalation ladder compares against mxsize for its tier (b)
       * (cm_alndata.c's tier selector); the CP9 F/B term is excluded there for the
       * same reason it is excluded from hbmx_Mb here.  Measured on a 3.4 Kb-consensus
       * rRNA CM, the full-cube figure overstates the checkpointed engine's real peak
       * by ~6x, which made a larger --mxsize buy looser bands -- i.e. made the
       * ALIGNMENT a function of a MEMORY flag. */
      float ck_dp = 0., ck_em = 0., ck_cp9 = 0., ck_tot = 0.;
      if(do_trunc) status = cm_CheckptTrAlignSizeNeededHB(cm, errbuf, j0-i0+1, ckpt_mode, NULL, NULL, &ck_dp, &ck_em, &ck_cp9, &ck_tot);
      else         status = cm_CheckptAlignSizeNeededHB  (cm, errbuf, j0-i0+1, NULL, NULL, &ck_dp, &ck_em, &ck_cp9, &ck_tot);
      if(status != eslOK) goto ERROR;
      cp9mx_Mb = ck_cp9;
      hbmx_Mb  = ck_dp + ck_em;
      tot_Mb   = ck_tot;
    }
    else {
      if(el_banded) {
        if(do_trunc) { status = cm_TrAlignSizeNeededHBELBanded(cm, errbuf, j0-i0+1, size_limit, do_sample, do_post, NULL, NULL, NULL, &cp9mx_Mb, &hbmx_Mb, &tot_Mb); }
        else         { status = cm_AlignSizeNeededHBELBanded  (cm, errbuf, j0-i0+1, size_limit, do_sample, do_post, NULL, NULL, NULL, &cp9mx_Mb, &hbmx_Mb, &tot_Mb); }
      }
      else {
        if(do_trunc) { status = cm_TrAlignSizeNeededHB(cm, errbuf, j0-i0+1, size_limit, do_sample, do_post, NULL, NULL, NULL, &cp9mx_Mb, &hbmx_Mb, &tot_Mb); }
        else         { status = cm_AlignSizeNeededHB  (cm, errbuf, j0-i0+1, size_limit, do_sample, do_post, NULL, NULL, NULL, &cp9mx_Mb, &hbmx_Mb, &tot_Mb); }
      }
      if(status != eslOK && status != eslERANGE) goto ERROR;
    }
    niter++;
    if(niter > 1 && cm->tau != tau_prev) { need_tau_before = hbmx_prev; need_tau_after = hbmx_Mb; }
    hbmx_prev = hbmx_Mb;
    tau_prev  = cm->tau;
    /*printf("cm->tau: %10.2g thresh1: %4.2f thresh2: %4.2f mxsize: %.2f\n", cm->tau, cm->cp9b->thresh1, cm->cp9b->thresh2, hbmx_Mb);*/
    /* check if we can stop iterating, 4 ways we can
     * case 1: matrix is now smaller than our limit.
     * case 2: do_iterate == FALSE
     * case 3: do_trunc == FALSE && tau has reached its limit
     * case 4: do_trunc == TRUE  && tau, thresh1 and thresh have all reached their limits
     */
    if(hbmx_Mb <  size_limit)                                 break;
    if(! do_iterate)                                          break;
    if(tau_at_limit && thresh1_at_limit && thresh2_at_limit) {
      /* brief 26_0821-220: the grid is exhausted. For alignment, the start/end
       * predictor rescales thresh2 (cp9_AlignThresh2(), brief 26_0821-218), so
       * the grid above moves the threshold it uses only from 0.999 to 0.9875,
       * where it once went to MIN_CP9BANDS_THRESH2 (0.75). On long targets
       * (rRNA genes in 2-5 Kb of genomic flank on each side) the truncated
       * start/end windows that threshold allows then keep the bands far over
       * the limit at maxtau: 48/100 such targets were refused at the default
       * --mxsize. Run the grid once more from the starting tau and
       * thresholds, with thresh2 used as it is (cp9b->aln_unscaled), i.e. the
       * pre-1.2 range 0.98 to 0.75. Only a sequence this function would
       * otherwise refuse reaches it. */
      if(do_grid2 && ! cm->cp9b->aln_unscaled) {
        cm->cp9b->aln_unscaled = TRUE;
        cm->tau           = tau0;
        cm->cp9b->thresh1 = thresh1_0;
        cm->cp9b->thresh2 = thresh2_0;
        tau_at_limit = thresh1_at_limit = thresh2_at_limit = FALSE;
        continue;
      }
      break;
    }
    if(! tau_at_limit) {
      cm->tau *= TAU_MULTIPLIER;
      if(cm->tau >= maxtau) { cm->tau = maxtau; tau_at_limit = TRUE; }
    }
    if(! thresh1_at_limit) {
      cm->cp9b->thresh1 += DELTA_CP9BANDS_THRESH1;
      if(cm->cp9b->thresh1 >= MAX_CP9BANDS_THRESH1) { cm->cp9b->thresh1 = MAX_CP9BANDS_THRESH1; thresh1_at_limit = TRUE; }
    }
    if(! thresh2_at_limit) {
      cm->cp9b->thresh2 -= DELTA_CP9BANDS_THRESH2;
      if(cm->cp9b->thresh2 <= MIN_CP9BANDS_THRESH2) { cm->cp9b->thresh2 = MIN_CP9BANDS_THRESH2; thresh2_at_limit = TRUE; }
    }
  }

  if(cb  != NULL) cp9_CheckptBandsDestroy(cb);


  if(ret_Mb != NULL) *ret_Mb = hbmx_Mb;
  if(hbmx_Mb > size_limit && el_banded && do_iterate && (! doing_search) && (! do_checkpt) && errbuf != NULL) {
    /* brief 26_0821-114: replace the estimator's generic "Use --mxsize, --maxtau or
     * --tau" with advice that is true for this sequence. The ratchet derives the same
     * sequence of bands whatever the limit and stops at the first that fit, so any
     * --mxsize above the final (tightest-band) need succeeds. Alternatives: --p7band
     * (p7-derived bands, and engine escalation instead of failure); from the default
     * local truncated mode only, --notrunc and -g (each cut the need by 25-50%, at
     * the starting and the tightest bands, on 8/8 SARS-CoV-2 genomes; adding the
     * other flag on top of either did not reliably cut it further); and a larger
     * --maxtau only if the last increase of tau still reduced the need. errbuf holds
     * 127 chars: optional alternatives are dropped from the end if needed. */
    char alt[80];
    int  rec_mxsize = (int) (floor(hbmx_Mb / 1024.) + 1.) * 1024;
    int  can_mode   = (do_trunc && (cm->flags & CMH_LOCAL_BEGIN)) ? TRUE : FALSE;
    int  can_tau    = (cm->maxtau < 0.5 && need_tau_before > 0. && need_tau_after < 0.99 * need_tau_before) ? TRUE : FALSE;
    int  nalt;
    for(nalt = 2; nalt >= 0; nalt--) {
      int use_mode = (nalt >= 1 && can_mode);
      int use_tau  = (nalt >= 2 || (nalt >= 1 && ! can_mode)) && can_tau;
      snprintf(alt, sizeof(alt), "--p7band%s%s", use_mode ? ", --notrunc, -g" : "", use_tau ? " or a larger --maxtau" : "");
      if(snprintf(NULL, 0, "DP mxes need %.0f Mb > %.0f Mb limit at tightest bands.\nUse --mxsize %d, or try %s.",
                  hbmx_Mb, size_limit, rec_mxsize, alt) < eslERRBUFSIZE) break;
    }
    ESL_FAIL(eslERANGE, errbuf, "DP mxes need %.0f Mb > %.0f Mb limit at tightest bands.\nUse --mxsize %d, or try %s.",
             hbmx_Mb, size_limit, rec_mxsize, alt);
  }
  if(hbmx_Mb > size_limit) {
    /* brief 26_0821-014: the checkpointed estimators take no size_limit and so leave
     * errbuf empty; supply the refusal message the full-cube estimators would have. */
    if(do_checkpt && errbuf != NULL && errbuf[0] == '\0')
      ESL_FAIL(eslERANGE, errbuf, "checkpointed %sDP mxes need %.1f Mb > %.1f Mb limit; increase --mxsize.",
               do_trunc ? "trc " : "", hbmx_Mb, size_limit);
    return eslERANGE;
  }
  return eslOK;

 ERROR:
  if(cb)  cp9_CheckptBandsDestroy(cb);
  if(ret_Mb != NULL) *ret_Mb = 0.;
  return status;
}

int
cp9_IterateSeq2Bands(CM_t *cm, char *errbuf, ESL_DSQ *dsq, int64_t i0, int64_t j0, int pass_idx, float size_limit, int doing_search, int do_sample, int do_post, int do_iterate, int do_checkpt, char ckpt_mode, double maxtau, float *ret_Mb)
{
  return iterate_seq2bands_ex(cm, errbuf, dsq, i0, j0, pass_idx, size_limit, doing_search, do_sample, do_post, do_iterate, do_checkpt, ckpt_mode, maxtau, FALSE, FALSE, ret_Mb);
}

/* Function:  cp9_IterateSeq2BandsELBanded()
 * Incept:    EPN, Fri Oct  9 2026 (w/Claude)
 *
 * Purpose:   Same as cp9_IterateSeq2Bands(), but for an alignment
 *            (<doing_search> FALSE, <do_checkpt> FALSE) the size compared
 *            to <size_limit> counts the HMM banded matrices' local end (EL)
 *            deck(s) banded, the way cm_[tr_]hb_mx_GrowTo() lays them out
 *            (cm_[Tr]AlignSizeNeededHBELBanded()), instead of as the full
 *            [0..L][0..j] triangle. The full-triangle count is almost all
 *            of the estimate for a long sequence (~12(L+1)(L+2) bytes in
 *            truncated mode) and does not depend on the bands, so with it
 *            every local alignment of a sequence longer than ~9.2 Kb
 *            tightened its bands to the limit and then failed at the
 *            default --mxsize.
 *
 *            Search keeps cp9_IterateSeq2Bands(): its bands, and so its
 *            output, must not change.
 */
int
cp9_IterateSeq2BandsELBanded(CM_t *cm, char *errbuf, ESL_DSQ *dsq, int64_t i0, int64_t j0, int pass_idx, float size_limit, int doing_search, int do_sample, int do_post, int do_iterate, int do_checkpt, char ckpt_mode, double maxtau, float *ret_Mb)
{
  return iterate_seq2bands_ex(cm, errbuf, dsq, i0, j0, pass_idx, size_limit, doing_search, do_sample, do_post, do_iterate, do_checkpt, ckpt_mode, maxtau, TRUE, FALSE, ret_Mb);
}

/* Function:  cp9_CheckptIterateSeq2BandsELBanded()
 * Incept:    EPN, Mon Oct 12 2026 (w/Claude)
 *
 * Purpose:   Same as cp9_IterateSeq2BandsELBanded(), with the same
 *            result (bands, and tau, thresh1 and thresh2 on return), but
 *            the CP9 HMM bands are calculated by the checkpointed CP9
 *            Forward/Backward (cp9_CheckptFB2HMMBands()) in O(sqrt(L) * M)
 *            memory, not from full L x M CP9 matrices, and once, for
 *            every tau the band tightening can try. The size of the
 *            checkpointed calculation is cp9_CheckptSeq2BandsMbNeeded().
 *            Alignment only; see cp9_CheckptBandsUsable().
 */
int
cp9_CheckptIterateSeq2BandsELBanded(CM_t *cm, char *errbuf, ESL_DSQ *dsq, int64_t i0, int64_t j0, int pass_idx, float size_limit, int doing_search, int do_sample, int do_post, int do_iterate, int do_checkpt, char ckpt_mode, double maxtau, float *ret_Mb)
{
  return iterate_seq2bands_ex(cm, errbuf, dsq, i0, j0, pass_idx, size_limit, doing_search, do_sample, do_post, do_iterate, do_checkpt, ckpt_mode, maxtau, TRUE, TRUE, ret_Mb);
}

/* Function:  cp9_CheckptSeq2Bands()
 * Incept:    EPN, Mon Oct 12 2026 (w/Claude)
 *
 * Purpose:   Same as cp9_Seq2Bands(), with the same resulting bands, but
 *            with the CP9 HMM bands calculated by the checkpointed CP9
 *            Forward/Backward (cp9_CheckptFB2HMMBands()), in
 *            O(sqrt(L) * M) memory instead of two full L x M CP9
 *            matrices. Alignment only; see cp9_CheckptBandsUsable().
 */
int
cp9_CheckptSeq2Bands(CM_t *cm, char *errbuf, ESL_DSQ *dsq, int i0, int j0, CP9Bands_t *cp9b, int doing_search, int pass_idx, int debug_level)
{
  int            status;
  CP9_t         *cp9 = NULL;
  CP9_CKPTBANDS *cb  = NULL;

  if((status = ckpt_prepare(cm, errbuf, dsq, i0, j0, doing_search, pass_idx, FALSE, cm->maxtau, &cp9, &cb)) != eslOK) return status;
  status = ckpt_bands2cmbands(cm, errbuf, cp9, cb, cp9b, i0, j0, doing_search, pass_idx, debug_level);
  cp9_CheckptBandsDestroy(cb);
  return status;
}

/* Function:  cp9_CheckptBandsUsable()
 * Incept:    EPN, Mon Oct 12 2026 (w/Claude)
 *
 * Purpose:   Return TRUE if the checkpointed CP9 band calculation can
 *            replace the full-matrix one for <cm>: for alignment
 *            (<doing_search> FALSE), with the default posterior band
 *            calculation (not posterior sums, not the old HMM to CM
 *            band mapping), and without the Forward/Backward check.
 */
int
cp9_CheckptBandsUsable(CM_t *cm, int doing_search)
{
  if(doing_search)                                                             return FALSE;
  if(cm->cp9map == NULL)                                                       return FALSE;
  if((cm->align_opts & CM_ALIGN_SUMS)      || (cm->search_opts & CM_SEARCH_SUMS))      return FALSE;
  if((cm->align_opts & CM_ALIGN_HMM2IJOLD) || (cm->search_opts & CM_SEARCH_HMM2IJOLD)) return FALSE;
  if(cm->align_opts & CM_ALIGN_CHECKFB)                                        return FALSE;
  return TRUE;
}

/* ckpt_tau2thresh()
 * The posterior mass threshold cp9_Post2HMMBands() uses for
 * cm->tau == <tau> (it is passed p_thresh = 1.-tau), computed the same way.
 */
static double
ckpt_tau2thresh(double tau)
{
  double p_thresh = (1.-tau);
  return ((1. - p_thresh)/2.);
}

/* ckpt_tau_grid()
 * The values of tau iterate_seq2bands_ex() can try, starting from
 * <tau0>: tau0 alone if ! <do_iterate>, else tau0 multiplied by
 * TAU_MULTIPLIER until it reaches <maxtau>, exactly as the loop there
 * changes cm->tau. <taus> must hold <max> values; returns the number
 * set (at most <max>).
 */
static int
ckpt_tau_grid(double tau0, int do_iterate, double maxtau, double *taus, int max)
{
  double tau = tau0;
  int    n   = 0;

  taus[n++] = tau;
  if(! do_iterate) return n;
  while(n < max) {
    tau *= TAU_MULTIPLIER;
    if(tau >= maxtau) { taus[n++] = maxtau; break; }
    taus[n++] = tau;
  }
  return n;
}
#define CKPT_MAXTAUS 128

/* Function:  cp9_CheckptSeq2BandsMbNeeded()
 * Incept:    EPN, Mon Oct 12 2026 (w/Claude)
 *
 * Purpose:   Return the Mb the checkpointed CP9 band calculation needs
 *            for a target of length <L>, starting from cm->tau, with
 *            band tightening if <do_iterate>.
 */
float
cp9_CheckptSeq2BandsMbNeeded(CM_t *cm, int L, int do_iterate, double maxtau)
{
  double taus[CKPT_MAXTAUS];
  int    ntau = ckpt_tau_grid(cm->tau, do_iterate, maxtau, taus, CKPT_MAXTAUS);
  return cp9_CheckptBandsMbNeeded(L, cm->cp9->M, ntau);
}

/* ckpt_prepare()
 * Checks, picks the CP9 HMM for <pass_idx> as cp9_Seq2PosteriorMatrix() does,
 * and runs the checkpointed CP9 band calculation for every tau
 * iterate_seq2bands_ex() can try from cm->tau. Caller frees *ret_cb.
 */
static int
ckpt_prepare(CM_t *cm, char *errbuf, ESL_DSQ *dsq, int i0, int j0, int doing_search, int pass_idx,
	     int do_iterate, double maxtau, CP9_t **ret_cp9, CP9_CKPTBANDS **ret_cb)
{
  int            status;
  CP9_t         *cp9 = NULL;
  CP9_CKPTBANDS *cb  = NULL;
  double         taus[CKPT_MAXTAUS];
  double         thr[CKPT_MAXTAUS];
  int            ntau, t;

  *ret_cb = NULL;
  if(cm->cp9map == NULL) ESL_FAIL(eslEINCOMPAT, errbuf, "checkpointed CP9 bands, but cm->cp9map is NULL.\n");
  if(dsq == NULL)        ESL_FAIL(eslEINCOMPAT, errbuf, "checkpointed CP9 bands, dsq is NULL.");
  if(i0 > j0)            ESL_FAIL(eslEINCOMPAT, errbuf, "checkpointed CP9 bands, i0: %d > j0: %d\n", i0, j0);
  if(cm->tau > 0.5)      ESL_FAIL(eslEINCOMPAT, errbuf, "checkpointed CP9 bands, cm->tau (%f) > 0.5, we can't deal.", cm->tau);
  if(! cp9_CheckptBandsUsable(cm, doing_search))
    ESL_FAIL(eslEINCOMPAT, errbuf, "checkpointed CP9 bands requested for search or an unsupported band option");

  switch(pass_idx) {
  case PLI_PASS_5P_ONLY_FORCE:   cp9 = cm->Rcp9; break;
  case PLI_PASS_3P_ONLY_FORCE:   cp9 = cm->Lcp9; break;
  case PLI_PASS_5P_AND_3P_FORCE: cp9 = cm->Tcp9; break;
  case PLI_PASS_5P_AND_3P_ANY:   cp9 = cm->Tcp9; break;
  default:                       cp9 = cm->cp9;  break;
  }
  if(cp9 == NULL) ESL_FAIL(eslEINCOMPAT, errbuf, "checkpointed CP9 bands, relevant cp9 is NULL.\n");

  ntau = ckpt_tau_grid(cm->tau, do_iterate, maxtau, taus, CKPT_MAXTAUS);
  for(t = 0; t < ntau; t++) thr[t] = ckpt_tau2thresh(taus[t]);
  if((cb = cp9_CheckptBandsCreate(cp9->M, thr, ntau)) == NULL) ESL_FAIL(eslEMEM, errbuf, "out of memory creating checkpointed CP9 bands");
  if((status = cp9_CheckptFB2HMMBands(cp9, errbuf, dsq, i0, j0, cb)) != eslOK) { cp9_CheckptBandsDestroy(cb); return status; }

  *ret_cp9 = cp9;
  *ret_cb  = cb;
  return eslOK;
}

/* ckpt_bands2cmbands()
 * cp9_Posteriors2Bands() for the current cm->tau, with the HMM bands
 * taken from <cb> (filled by cp9_CheckptFB2HMMBands()) instead of
 * calculated from a posterior matrix. Sets the HMM bands as
 * cp9_Post2HMMBands() does after its two posterior sweeps (a state's band
 * is unset if either end was never reached or they cross), then
 * continues exactly as cp9_Posteriors2Bands().
 */
static int
ckpt_bands2cmbands(CM_t *cm, char *errbuf, CP9_t *cp9, CP9_CKPTBANDS *cb, CP9Bands_t *cp9b,
		   int i0, int j0, int doing_search, int pass_idx, int debug_level)
{
  int M = cp9b->hmm_M;
  int t = cp9_CheckptBandsThreshIdx(cb, ckpt_tau2thresh(cm->tau));
  int hmm_is_localized = ((cp9->flags & CPLAN9_LOCAL_BEGIN) || (cp9->flags & CPLAN9_LOCAL_END) || (cp9->flags & CPLAN9_EL)) ? TRUE : FALSE;
  int k, mset, dset;
  int64_t x;

  if(t == -1)    ESL_FAIL(eslEINCONCEIVABLE, errbuf, "checkpointed CP9 bands not calculated for tau %g", cm->tau);
  if(cb->M != M) ESL_FAIL(eslEINCONCEIVABLE, errbuf, "checkpointed CP9 bands for M %d, cp9b for M %d", cb->M, M);
  cp9b->hmm_sc = (double) cb->sc; /* alignment mode only; see cp9_FB2Posteriors() */
  esl_vec_DCopy(cb->occ, M+1, cp9b->occ);

  for(k = 0; k <= M; k++) {
    x = (int64_t) t * (M+1) + k;
    cp9b->pn_min_m[k] = cb->pn_min_m[x];
    cp9b->pn_max_m[k] = cb->pn_max_m[x];
    cp9b->pn_min_i[k] = cb->pn_min_i[x];
    cp9b->pn_max_i[k] = cb->pn_max_i[x];
    cp9b->pn_min_d[k] = cb->pn_min_d[x];
    cp9b->pn_max_d[k] = cb->pn_max_d[x];
    /* as in cp9_Post2HMMBands(), ! do_old_hmm2ij (a -1 here is an unset min or max) */
    mset = dset = TRUE;
    if(cp9b->pn_min_m[k] == -1 || cp9b->pn_max_m[k] == -1 || (cp9b->pn_max_m[k] < cp9b->pn_min_m[k])) {
      cp9b->pn_min_m[k] = cp9b->pn_max_m[k] = -1;
      mset = FALSE;
    }
    if(cp9b->pn_min_i[k] == -1 || cp9b->pn_max_i[k] == -1 || (cp9b->pn_max_i[k] < cp9b->pn_min_i[k])) {
      cp9b->pn_min_i[k] = cp9b->pn_max_i[k] = -1;
    }
    if(cp9b->pn_min_d[k] == -1 || cp9b->pn_max_d[k] == -1 || (cp9b->pn_max_d[k] < cp9b->pn_min_d[k])) {
      cp9b->pn_min_d[k] = cp9b->pn_max_d[k] = -1;
      dset = FALSE;
    }
    if((! hmm_is_localized) && (mset == FALSE && dset == FALSE)) ESL_FAIL(eslEINCONCEIVABLE, errbuf, "node: %d match nor delete HMM state bands were set in non-localized, non-scanning HMM, lower tau (should be << 0.5).\n", k);
  }
  cp9b->pn_min_d[0] = -1; /* D_0 doesn't exist */
  cp9b->pn_max_d[0] = -1; /* D_0 doesn't exist */

  return hmmbands2cmbands(cm, errbuf, cp9, cp9b, i0, j0, doing_search, pass_idx, debug_level);
}

/* Function: cp9_FB2Posteriors()
 * Incept:   EPN, Thu Nov 26 2026 (w/Claude)
 *
 * Purpose:  Combine the float Forward and Backward matrices <fmx> and
 *           <bmx> of target subsequence <i0>..<j0> into the posterior
 *           matrix <pmx>, once per sequence: pmx->{m,i,d}mx[ip][k] is
 *           the posterior probability that match state k emitted
 *           position ip (insert: likewise; delete and M_0: that the
 *           state was visited when ip was the last emitted position).
 *           <pmx> may be <bmx>, which is then overwritten. Also set the
 *           node occupancies cp9b->occ[k] (summed match and delete
 *           posteriors of node k over all positions) and cp9b->hmm_sc.
 *
 *           Each row is normalized by its own total posterior mass
 *           (cp9_PostRowMass(), cp9_PostRow()), not by the one total
 *           score: in exact arithmetic every row's mass is the same, but
 *           the float Forward and Backward cells drift slowly along the
 *           sequence, and a single normalizer turns that drift into
 *           posteriors that are too high at one end of the model and too
 *           low at the other (brief 26_0821-208; brief 26_0821-209
 *           measured the per-row normalization as removing it).
 *
 *           In a scan (<did_fwd_scan> or <did_bck_scan>; search only)
 *           a parse need not emit every residue: row ip's mass also
 *           includes the parses that begin at or after ip (M_0 at a row
 *           >= ip) and those that end before ip (the Forward end score
 *           of a row < ip), so a residue's posteriors sum to the
 *           probability it is in the parse.
 *
 * Returns:  eslOK on success, eslEMEM on allocation failure.
 */
static int
cp9_FB2Posteriors(CP9_t *cp9, char *errbuf, ESL_DSQ *dsq, int i0, int j0, CP9_FMX *fmx, CP9_FMX *bmx, CP9_FMX *pmx,
		  int did_fwd_scan, int did_bck_scan, CP9Bands_t *cp9b)
{
  int       status;
  int       L     = j0-i0+1;
  int       M     = cp9->M;
  int       ip, k;
  double    Z;              /* reference total score (bits) */
  double    norm, sum, mx;
  double   *extra = NULL;   /* [1..L] scan only: row mass of parses that begin at or after, or end before, the row's residue */
  CP9_FSC  *S     = NULL;
  CP9_FROW  Fp, F, B;
  float    *pm, *pi, *pd;

  if(pmx != bmx) {
    if((status = GrowCP9FMatrix(pmx, errbuf, L, M, NULL, NULL, NULL, NULL, NULL, NULL, NULL)) != eslOK) return status;
  }
  if((S = cp9_FScCreate(cp9)) == NULL) goto ERROR;

  /* the summed score of all parses */
  if(did_fwd_scan) { /* parses can begin at any row: sum over the begin state of every row */
    mx = -eslINFINITY;
    for(ip = 0; ip <= L; ip++) mx = ESL_MAX(mx, (double) fmx->mmx[ip][0] + (double) bmx->mmx[ip][0]);
    sum = 0.;
    if(isfinite(mx)) for(ip = 0; ip <= L; ip++) sum += exp2((double) fmx->mmx[ip][0] + (double) bmx->mmx[ip][0] - mx);
    Z = (sum > 0.) ? mx + log2(sum) : -eslINFINITY;
  }
  else Z = (double) bmx->mmx[0][0];
  /* the summed score of all parses (alignment mode), for centering CM alignment DP scores (DispatchSqAlignment()) */
  cp9b->hmm_sc = (did_fwd_scan || did_bck_scan) ? -eslINFINITY : Z;

  if(did_fwd_scan || did_bck_scan) {
    ESL_ALLOC(extra, sizeof(double) * (L+1));
    sum = 0.;
    for(ip = L; ip >= 1; ip--) { /* parses that begin at row >= ip */
      sum += exp2(ESL_MAX((double) fmx->mmx[ip][0] + (double) bmx->mmx[ip][0] - Z, -1100.));
      extra[ip] = sum;
    }
    if(did_bck_scan) {
      sum = 0.;
      for(ip = 1; ip <= L; ip++) { /* parses that end at row < ip */
	sum += exp2(ESL_MAX((double) fmx->erow[ip-1] - Z, -1100.));
	extra[ip] += sum;
      }
    }
  }

  esl_vec_DSet(cp9b->occ, cp9b->hmm_M+1, 0.);
  for(ip = 0; ip <= L; ip++) {
    F.m = fmx->mmx[ip]; F.i = fmx->imx[ip]; F.d = fmx->dmx[ip]; F.el = fmx->elmx[ip];
    B.m = bmx->mmx[ip]; B.i = bmx->imx[ip]; B.d = bmx->dmx[ip]; B.el = bmx->elmx[ip];
    pm  = pmx->mmx[ip]; pi  = pmx->imx[ip]; pd  = pmx->dmx[ip];
    if(ip == 0) {
      norm = 1.;
      cp9_PostRow(cp9, S, TRUE, 0, &F, &B, Z, norm, pm, pi, pd);
      for(k = 1; k <= M; k++) cp9b->occ[k] += (double) pd[k];
    }
    else {
      Fp.m = fmx->mmx[ip-1]; Fp.i = fmx->imx[ip-1]; Fp.d = fmx->dmx[ip-1]; Fp.el = fmx->elmx[ip-1];
      norm = cp9_PostRowMass(cp9, S, dsq[i0+ip-1], &Fp, &F, &B, Z);
      if(extra != NULL) norm += extra[ip];
      cp9_PostRow(cp9, S, FALSE, dsq[i0+ip-1], &F, &B, Z, norm, pm, pi, pd); /* reads B's row ip before overwriting it if pmx == bmx */
      for(k = 1; k <= M; k++) cp9b->occ[k] += (double) pm[k] + (double) pd[k];
    }
  }
  cp9b->occ[0] = 0.; /* unused: node 0 has no occupancy */

  if(extra != NULL) free(extra);
  cp9_FScDestroy(S);
  return eslOK;

 ERROR:
  if(extra != NULL) free(extra);
  cp9_FScDestroy(S);
  ESL_FAIL(eslEMEM, errbuf, "cp9_FB2Posteriors(): out of memory");
}

/* Function: cp9_Post2HMMBands()
 * Date:     EPN, 04.03.06
 *           EPN, Mon Oct 15 18:20:42 2007 [updated/optimized]
 *
 * Purpose: Determine the band on all HMM states given a posterior
 *          matrix (cp9_FB2Posteriors()). Do this by summing the
 *          posterior probabilities that each state emitted/was visited
 *          at each posn, starting at the sequence ends, and creeping in,
 *          until the half the maximum allowable probability excluded is
 *          reached on each side.
 *
 * Args:
 *
 * CP9_t hmm        the HMM
 * errbuf           char buffer for error messages
 * CP9_FMX pmx:     posterior matrix, already calc'ed
 * CP9Bands_t cp9b  CP9 bands data structure
 * int i0           start of target subsequence (often 1, beginning of dsq)
 * int j0           end of target subsequence (often L, end of dsq)
 * int   M          number of nodes in HMM (num columns of pmx matrix)
 * double p_thresh  the probability mass we're requiring is within each band
 * int did_fwd_scan  TRUE if Forward was run in 'scan mode' (parses could start anywhere) 
 * int did_bck_scan  TRUE if Backward was run in 'scan mode' (parses could end anywhere) 
 * int do_old_hmm2ij TRUE if we'll use old cp9_HMM2ijBands_OLD() function downstream
 * int debug_level  [0..3] tells the function what level of debugging print
 *                  statements to print.
 * 
 * Returns: eslOK on success;
 */
static int
cp9_Post2HMMBands(CP9_t *hmm, char *errbuf, CP9_FMX *pmx, CP9Bands_t *cp9b, 
		  int i0, int j0, int M, double p_thresh, int did_fwd_scan, int did_bck_scan, int do_old_hmm2ij, int debug_level)
{
  int status;
  int k;                                  /* counter over nodes of the model */
  int L = j0-i0+1;                        /* length of sequence */
  double thresh = ((1. - p_thresh)/2.);   /* allowable prob mass excluded on each side */
  float  max;                             /* temporary max value */
  int pnmax = -1;                         /* position that gives max */

  /* *_m = match, *_i = insert, *_d = delete */
  int    *nset_m = NULL, *nset_i = NULL, *nset_d = NULL; /* [0..k..hmm->M], has minimum been set for this state? */
  int    *xset_m = NULL, *xset_i = NULL, *xset_d = NULL; /* [0..k..hmm->M], has maximum been set for this state? */
  double *mass_m = NULL, *mass_i = NULL, *mass_d = NULL; /* [0..k..hmm->M], summed posterior of pmx->mx[i][k] from 0..k or k..L */
  int i, ip;                              /* actual position and relative position in sequence, ip = i-i0+1 */
  int hmm_is_localized;                   /* TRUE if HMM has local begins, ends or ELs on */
  hmm_is_localized = ((hmm->flags & CPLAN9_LOCAL_BEGIN) || (hmm->flags & CPLAN9_LOCAL_END) || (hmm->flags & CPLAN9_EL)) ? TRUE : FALSE;

  /* allocations and initializations */
  ESL_ALLOC(nset_m, sizeof(int) * (M+1));
  ESL_ALLOC(nset_i, sizeof(int) * (M+1));
  ESL_ALLOC(nset_d, sizeof(int) * (M+1));
  ESL_ALLOC(xset_m, sizeof(int) * (M+1));
  ESL_ALLOC(xset_i, sizeof(int) * (M+1));
  ESL_ALLOC(xset_d, sizeof(int) * (M+1));
  ESL_ALLOC(mass_m, sizeof(double) * (M+1));
  ESL_ALLOC(mass_i, sizeof(double) * (M+1));
  ESL_ALLOC(mass_d, sizeof(double) * (M+1));  

  esl_vec_DSet(mass_m, M+1, 0.);
  esl_vec_DSet(mass_i, M+1, 0.);
  esl_vec_DSet(mass_d, M+1, 0.);
  esl_vec_ISet(nset_m, M+1, FALSE);
  esl_vec_ISet(nset_i, M+1, FALSE);
  esl_vec_ISet(nset_d, M+1, FALSE);
  esl_vec_ISet(xset_m, M+1, FALSE);
  esl_vec_ISet(xset_i, M+1, FALSE);
  esl_vec_ISet(xset_d, M+1, FALSE);

  /* note boundary conditions, ip = 0, i = i0-1: only M_0 and the D states can be occupied */
  if((mass_m[0] = pmx->mmx[0][0]) > thresh) { 
    cp9b->pn_min_m[0] = ESL_MAX(i0-1, 0);
    nset_m[0] = TRUE; 
  }
  for (k = 1; k <= M; k++) {
    if((mass_d[k] = pmx->dmx[0][k]) > thresh) { 
      cp9b->pn_min_d[k] = ESL_MAX(i0-1, 0);
      nset_d[k] = TRUE; 
    }
  }

  /* Find minimum position in band for each state (M,I,D) of each node (0..M) */
  for (ip = 1; ip <= L; ip++) /* ip is the relative position in the seq */
    {
      i = i0+ip-1;		/* e.g. i is actual index in dsq, runs from i0 to j0 */
      if(! nset_m[0]) { /* M_0 doesn't emit; in a scan a parse can begin here */
	if((mass_m[0] += pmx->mmx[ip][0]) > thresh) { 
	  cp9b->pn_min_m[0] = i;
	  nset_m[0] = TRUE; 
	}
      }
      if(! nset_i[0]) { 
	if((mass_i[0] += pmx->imx[ip][0]) > thresh) { 
	  cp9b->pn_min_i[0] = i;
	  nset_i[0] = TRUE; 
	}
      }
      for(k = 1; k <= M; k++)
	{
	  if(! nset_m[k]) { 
	    if((mass_m[k] += pmx->mmx[ip][k]) > thresh) { 
	      cp9b->pn_min_m[k] = i;
	      nset_m[k] = TRUE; 
	    }
	  }
	  if(! nset_i[k]) { 
	    if((mass_i[k] += pmx->imx[ip][k]) > thresh) { 
	      cp9b->pn_min_i[k] = i;
	      nset_i[k] = TRUE; 
	    }
	  }
	  if(! nset_d[k]) { 
	    if((mass_d[k] += pmx->dmx[ip][k]) > thresh) { 
	      cp9b->pn_min_d[k] = i;
	      nset_d[k] = TRUE; 
	    }
	  }
	}
    }	  
  esl_vec_DSet(mass_m, M+1, 0.);
  esl_vec_DSet(mass_i, M+1, 0.);
  esl_vec_DSet(mass_d, M+1, 0.);
  /* Find maximum position in band for each state (M,I,D) of each node (0..M)
   * by moving from L down to 1 */
  for (ip = L; ip >= 1; ip--) /* ip is the relative position in the seq */
    {
      i = i0+ip-1;		/* e.g. i is actual index in dsq, runs from i0 to j0 */
      for(k = 0; k <= M; k++)
	{
	  if(! xset_m[k]) { 
	    if((mass_m[k] += pmx->mmx[ip][k]) > thresh) { 
	      cp9b->pn_max_m[k] = i;
	      xset_m[k] = TRUE; 
	    }
	  }
	  if(! xset_i[k]) { 
	    if((mass_i[k] += pmx->imx[ip][k]) > thresh) { 
	      cp9b->pn_max_i[k] = i;
	      xset_i[k] = TRUE; 
	    }
	  }
	  if(! xset_d[k]) { 
	    if((mass_d[k] += pmx->dmx[ip][k]) > thresh) { 
	      cp9b->pn_max_d[k] = i;
	      xset_d[k] = TRUE; 
	    }
	  }
	}
    }	  
  /* note boundary conditions, ip = 0, i = i0-1 */
  if(! xset_m[0]) { 
    if((mass_m[0] += pmx->mmx[0][0]) > thresh) { 
      cp9b->pn_max_m[0] = ESL_MAX(i0-1, 0);
      xset_m[0] = TRUE; 
    }
  }
  for (k = 1; k <= M; k++) {
    if(!xset_d[k]) { 
      if((mass_d[k] += pmx->dmx[0][k]) > thresh) { 
	cp9b->pn_max_d[k] = ESL_MAX(i0-1, 0);
	xset_d[k] = TRUE; 
      }
    }
  }	 

  if(! do_old_hmm2ij) { 
    /* new way as of EPN, Sun Jan 27 08:48:34 2008 */
    /* Some states may not have had their min/max set. This occurs if the entire
     * state is outside the band (i.e. the summed probablity the state is entered for ANY i
     * is less than our threshold. Current strategy in this situation is to set the
     * pn_min_* and pn_max_* values as special flags, (-1) so the function that
     * uses them to derive i and j bands knows this is the case and handles it
     * accordingly.
     */
    int mset;
    int dset;
    for(k = 0; k <= M; k++)
      {
	mset = dset = TRUE;
	/* theoretically either nset_*[k] and xset_*[k] should be either both TRUE or both
	 * FALSE, but I'm slightly worried about rare precision issues, so we check if one 
	 * or the other is unset, and if so, we set both to argmax position */
	if(((! nset_m[k])) || (! xset_m[k]) || (cp9b->pn_max_m[k] < cp9b->pn_min_m[k])) { 
	  cp9b->pn_min_m[k] = cp9b->pn_max_m[k] = -1;
	  mset = FALSE;
	}
	if(((! nset_i[k])) || (! xset_i[k]) || (cp9b->pn_max_i[k] < cp9b->pn_min_i[k])) { 
	  cp9b->pn_min_i[k] = cp9b->pn_max_i[k] = -1;
	}
	if(((! nset_d[k])) || (! xset_d[k]) || (cp9b->pn_max_d[k] < cp9b->pn_min_d[k])) { 
	  cp9b->pn_min_d[k] = cp9b->pn_max_d[k] = -1;
	  dset = FALSE;
	}
	if((!hmm_is_localized && !did_fwd_scan && !did_bck_scan) && (mset == FALSE && dset == FALSE)) ESL_XFAIL(eslEINCONCEIVABLE, errbuf, "node: %d match nor delete HMM state bands were set in non-localized, non-scanning HMM, lower tau (should be << 0.5).\n", k);
      }
  }
  else { 
    /* old way, prior to Sun Jan 27 08:46:16 2008 */
    /* Some states may not have had their min/max set. This occurs if the entire
     * state is outside the band (i.e. the summed probablity the state is entered for ANY i
     * is less than our threshold. Current strategy in this situation is to set the
     * band to width 1 of the most likely position for that state.
     * 
     * Note: the off-by-one issue mentioned below is dealt with differently with the 
     * new code, when we're setting i and j CM bands using the HMM bands. 
     */
    for(k = 0; k <= M; k++)
      {
	/* comment *: off-by-one issue with non-emitters (includes all D states and M_0): 
	 * pn_min_d[k] = i, means posn i was last residue emitted
	 * prior to entering node k's delete state. However, for a CM,
	 * if a delete states sub-parsetree is bounded by i' and j', then
	 * positions i' and j' HAVE YET TO BE EMITTED.
	 * For M_0, so we don't have to check each node to see if k == 0, we
	 * do the off-by-one correction at the end of the function.
	 */
	if(k != 0) { 
	  if(cp9b->pn_min_d[k] != -1) cp9b->pn_min_d[k]++;
	  if(cp9b->pn_min_d[k] != -1) cp9b->pn_max_d[k]++;
	}
	if((! nset_m[k]) || (! xset_m[k])) { 
	  max = pmx->mmx[0][k];
	  for(ip = 1; ip <= L; ip++)
	    if(pmx->mmx[ip][k] > max) { pnmax = i0+ip-1; max = pmx->mmx[ip][k]; } /* i = i0+ip-1 */
	  cp9b->pn_min_m[k] = cp9b->pn_max_m[k] = pnmax;
	}
	if((! nset_i[k]) || (! xset_i[k])) { 
	  max = pmx->imx[0][k];
	  for(ip = 1; ip <= L; ip++)
	    if(pmx->imx[ip][k] > max) { pnmax = i0+ip-1; max = pmx->imx[ip][k]; } /* i = i0+ip-1 */
	  cp9b->pn_min_i[k] = cp9b->pn_max_i[k] = pnmax;
	}
	if((! nset_d[k]) || (! xset_d[k])) { 
	  max = pmx->dmx[0][k];
	  for(ip = 1; ip <= L; ip++)
	    if(pmx->dmx[ip][k] > max) { pnmax = i0+ip-1; max = pmx->dmx[ip][k]; } /* i = i0+ip-1 */
	  cp9b->pn_min_d[k] = cp9b->pn_max_d[k] = pnmax; 
	}
      }
    cp9b->pn_min_m[0]++; /* non emitter */
    cp9b->pn_max_m[0]++; /* non emitter */
  }

  cp9b->pn_min_d[0] = -1; /* D_0 doesn't exist */
  cp9b->pn_max_d[0] = -1; /* D_0 doesn't exist */

  if(debug_level > 0) cp9_DebugPrintHMMBands(stdout, j0, cp9b, (1.-p_thresh), 1);

  status = eslOK;
 ERROR:
  if(mass_m) free(mass_m);
  if(mass_i) free(mass_i);
  if(mass_d) free(mass_d);
  if(nset_m) free(nset_m);
  if(nset_i) free(nset_i);
  if(nset_d) free(nset_d);
  if(xset_m) free(xset_m);
  if(xset_i) free(xset_i);
  if(xset_d) free(xset_d);
  if(status == eslEMEM) ESL_FAIL(status, errbuf, "Memory allocation error.\n");
  return status;
}


/* Function: cp9_Post2HMMBandsWithSums()
 * Date:     EPN, Wed Oct 17 10:22:44 2007
 *
 * Purpose: Determine the band on all HMM states given a posterior
 *          matrix (cp9_FB2Posteriors()), as cp9_Post2HMMBands() does but
 *          with each state's threshold scaled by the state's summed
 *          posterior probability over all positions (--sums), which
 *          widens the bands.
 *
 * CP9_t hmm        the HMM
 * errbuf           char buffer for error messages
 * CP9_FMX pmx:     posterior matrix, already calc'ed
 * CP9Bands_t cp9b  CP9 bands data structure
 * int i0           start of target subsequence (often 1, beginning of dsq)
 * int j0           end of target subsequence (often L, end of dsq)
 * int   M          number of nodes in HMM (num columns of post matrix)
 * double p_thresh  the probability mass we're requiring is within each band
 * int do_old_hmm2ij TRUE if we'll use old cp9_HMM2ijBands_OLD() function downstream
 * int debug_level  [0..3] tells the function what level of debugging print
 *                  statements to print.
 *
 * Returns: eslOK on success;
 */
static int
cp9_Post2HMMBandsWithSums(CP9_t *hmm, char *errbuf, CP9_FMX *pmx, CP9Bands_t *cp9b, 
			  int i0, int j0, int M, double p_thresh, int do_old_hmm2ij, int debug_level)
{
  int status;
  int k;                                  /* counter over nodes of the model */
  int L = j0-i0+1;                        /* length of sequence */
  double thresh = ((1. - p_thresh)/2.);   /* allowable prob mass excluded on each side */

  /* *_m = match, *_i = insert, *_d = delete */
  int i, ip;                              /* actual position and relative position in sequence, ip = i-i0+1 */
  double *kthresh_m = NULL, *kthresh_i = NULL, *kthresh_d = NULL; /* [0..k..hmm->M], individual thresholds for each state */
  int    *nset_m = NULL, *nset_i = NULL, *nset_d = NULL;          /* [0..k..hmm->M], has minimum been set for this state? */
  int    *xset_m = NULL, *xset_i = NULL, *xset_d = NULL;          /* [0..k..hmm->M], has maximum been set for this state? */
  double *mass_m = NULL, *mass_i = NULL, *mass_d = NULL;          /* [0..k..hmm->M], summed posterior of pmx->mx[i][k] from 0..k or k..L */
  
  /* allocations and initializations */
  ESL_ALLOC(nset_m, sizeof(int) * (M+1));
  ESL_ALLOC(nset_i, sizeof(int) * (M+1));
  ESL_ALLOC(nset_d, sizeof(int) * (M+1));
  ESL_ALLOC(xset_m, sizeof(int) * (M+1));
  ESL_ALLOC(xset_i, sizeof(int) * (M+1));
  ESL_ALLOC(xset_d, sizeof(int) * (M+1));
  ESL_ALLOC(mass_m, sizeof(double) * (M+1));
  ESL_ALLOC(mass_i, sizeof(double) * (M+1));
  ESL_ALLOC(mass_d, sizeof(double) * (M+1));  
  ESL_ALLOC(kthresh_m, sizeof(double) * (M+1));
  ESL_ALLOC(kthresh_i, sizeof(double) * (M+1));
  ESL_ALLOC(kthresh_d, sizeof(double) * (M+1));  

  esl_vec_DSet(mass_m, M+1, 0.);
  esl_vec_DSet(mass_i, M+1, 0.);
  esl_vec_DSet(mass_d, M+1, 0.);
  esl_vec_ISet(nset_m, M+1, FALSE);
  esl_vec_ISet(nset_i, M+1, FALSE);
  esl_vec_ISet(nset_d, M+1, FALSE);
  esl_vec_ISet(xset_m, M+1, FALSE);
  esl_vec_ISet(xset_i, M+1, FALSE);
  esl_vec_ISet(xset_d, M+1, FALSE);

  /* fill the posterior sums in the cp9bands data structure */
  cp9_FillPostSums(pmx, cp9b, i0, j0);

  /* state dependent thresholds for the mass we need on each side (this is unique to 
   * the WithSums() function) */
  for(k = 0; k <= M; k++) {
    kthresh_m[k] = thresh * cp9b->sum_pn_m[k];
    kthresh_i[k] = thresh * cp9b->sum_pn_i[k];
    kthresh_d[k] = thresh * cp9b->sum_pn_d[k];
  }

  /* Find minimum position in band for each state (M,I,D) of each node (0..M) */
  for (ip = 0; ip <= L; ip++) /* ip is the relative position in the seq */
    {
      i = i0+ip-1;		/* e.g. i is actual index in dsq, runs from i0 to j0 */
      for(k = 0; k <= M; k++)
	{
	  if(! nset_m[k]) { 
	    if((mass_m[k] += pmx->mmx[ip][k]) > kthresh_m[k]) { 
	      cp9b->pn_min_m[k] = i;
	      nset_m[k] = TRUE; 
	    }
	  }
	  if(! nset_i[k]) { 
	    if((mass_i[k] += pmx->imx[ip][k]) > kthresh_i[k]) { 
	      cp9b->pn_min_i[k] = i;
	      nset_i[k] = TRUE; 
	    }
	  }
	  if(! nset_d[k]) { 
	    if((mass_d[k] += pmx->dmx[ip][k]) > kthresh_d[k]) { 
	      cp9b->pn_min_d[k] = i;
	      nset_d[k] = TRUE; 
	    }
	  }
	}
    }	  
  /* Find maximum position in band for each state (M,I,D) of each node (0..M)
   * by moving from L down to 0 */
  /* reset mass_* arrays */
  esl_vec_DSet(mass_m, M+1, 0.);
  esl_vec_DSet(mass_i, M+1, 0.);
  esl_vec_DSet(mass_d, M+1, 0.);
  for (ip = L; ip >= 0; ip--) /* ip is the relative position in the seq */
    {
      i = i0+ip-1;		/* e.g. i is actual index in dsq, runs from i0 to j0 */
      for(k = 0; k <= M; k++)
	{
	  if(! xset_m[k]) { 
	    if((mass_m[k] += pmx->mmx[ip][k]) > kthresh_m[k]) { 
	      cp9b->pn_max_m[k] = i;
	      xset_m[k] = TRUE; 
	    }
	  }
	  if(! xset_i[k]) { 
	    if((mass_i[k] += pmx->imx[ip][k]) > kthresh_i[k]) { 
	      cp9b->pn_max_i[k] = i;
	      xset_i[k] = TRUE; 
	    }
	  }
	  if(! xset_d[k]) { 
	    if((mass_d[k] += pmx->dmx[ip][k]) > kthresh_d[k]) { 
	      cp9b->pn_max_d[k] = i;
	      xset_d[k] = TRUE; 
	    }
	  }
	}
    }	  

  if(do_old_hmm2ij) { /* we have to correct for an off-by-one to be consistent with the 'old' way code */
    for(k = 1; k <= M; k++)
      {
	/* comment *: off-by-one issue with non-emitters (includes all D states and M_0): 
	 * pn_min_d[k] = i, means posn i was last residue emitted
	 * prior to entering node k's delete state. However, for a CM,
	 * if a delete states sub-parsetree is bounded by i' and j', then
	 * positions i' and j' HAVE YET TO BE EMITTED.
	 * For M_0, so we don't have to check each node to see if k == 0, we
	 * do the off-by-one correction at the end of the function.
	 */
	  if(cp9b->pn_min_d[k] != -1) cp9b->pn_min_d[k]++;
	  if(cp9b->pn_min_d[k] != -1) cp9b->pn_max_d[k]++;
      }
    cp9b->pn_min_m[0]++; /* non-emitter */
    cp9b->pn_max_m[0]++; /* non-emitter */
  }

  cp9b->pn_min_d[0] = -1; /* D_0 doesn't exist */
  cp9b->pn_max_d[0] = -1; /* D_0 doesn't exist */

  if(debug_level > 0) cp9_DebugPrintHMMBands(stdout, j0, cp9b, (1.-p_thresh), 1);

  status = eslOK;
 ERROR:
  if(mass_m)    free(mass_m);
  if(mass_i)    free(mass_i);
  if(mass_d)    free(mass_d);
  if(nset_m)    free(nset_m);
  if(nset_i)    free(nset_i);
  if(nset_d)    free(nset_d);
  if(xset_m)    free(xset_m);
  if(xset_i)    free(xset_i);
  if(xset_d)    free(xset_d);
  if(kthresh_m) free(kthresh_m);
  if(kthresh_i) free(kthresh_i);
  if(kthresh_d) free(kthresh_d);
  if(status == eslEMEM) ESL_FAIL(status, errbuf, "Memory allocation error.\n");
  return status;
}

/*****************************************************************************
 * EPN 03.23.06
 * Function: cp9_FillPostSums()
 * based on: ifill_post_sums_del() (deprecated) 11.23.05
 *
 * Purpose:  Given a posterior matrix post, where post->mmx[i][k]
 *           is the probability that match state k emitted position i
 *           of the sequence, sum the probabilities that each state
 *           emitted each position. Do this for inserts, matches, and
 *           and deletes.
 * 
 * arguments:
 * CP9_FMX *post    posterior matrix [0.1..N][0..M]
 * CP9Bands_t *cp9b - the cp9 bands data structure
 * int  i0          start of target subsequence (often 1, beginning of dsq)
 * int  j0          end of target subsequence (often L, end of dsq)
 *****************************************************************************/
static void
cp9_FillPostSums(CP9_FMX *post, CP9Bands_t *cp9b, int i0, int j0)
{
  int i;            /* counter over positions of the sequence */
  int k;            /* counter over nodes of the model */
  int L;	    /* subsequence length */
  int M;            /* consensus length of cp9 */
  M = cp9b->hmm_M;
  L  = j0-i0+1;		/* the length of the subsequence */
  
  /* step through each node, fill the post sum structures */
  for(k = 0; k <= M; k++)
    {
      cp9b->sum_pn_m[k] = 0.;
      cp9b->sum_pn_i[k] = 0.;
      cp9b->sum_pn_d[k] = 0.;
      for(i = 0; i <= L; i++) {
	cp9b->sum_pn_m[k] += post->mmx[i][k];
	cp9b->sum_pn_i[k] += post->imx[i][k];
	cp9b->sum_pn_d[k] += post->dmx[i][k];
      }
    }
}

/* Function: cp9_ValidateBands()
 * Incept:   EPN, Wed Nov 14 15:49:08 2007
 * Purpose:  Validate the info in CP9Bands_t data structure is internally
 *           consistent.
 *           
 * Args:     cm     the cm
 *           errbuf char buffer for error message
 *           cp9b   the CP9 bands object 
 *           i0     first residue we can possibly allow as valid j
 *           j0     final residue we can possibly allow as valid j
 *
 * Returns: eslOK, or, if error, other status code and filled errbuf
 */
int
cp9_ValidateBands(CM_t *cm, char *errbuf, CP9Bands_t *cp9b, int i0, int j0, int do_trunc)
{
  int v;            /* counter over states of the CM */
  int jp;           /* counter over valid j's, but offset. jp+jmin[v] = actual j */
  int sd;           /* minimum d allowed for a state, ex: MP_st = 2, ML_st = 1. etc. */
  int max_sdl_sdr;  /* maximum of StateLeftDelta, StateRightDelta for a state */
  int dn;           /* max_sdl_sdr if do_trunc, else sd */
  int64_t hd_needed; /* int64: cumulative band volume can exceed 2^31 at genome-scale truncated; must match cp9b->hd_needed (brief 26_0316-097 + 26_0430-147) */
  int j;


  if(cm->M    != cp9b->cm_M)  ESL_FAIL(eslEINVAL, errbuf, "cp9_ValidateBands(), cm->M != cp9b->cm_M\n");
  if(cm->clen != cp9b->hmm_M) ESL_FAIL(eslEINVAL, errbuf, "cp9_ValidateBands(), cm->clen != cp9b->hmm_M\n");
  
  hd_needed = 0; 
  for(v = 0; v < cp9b->cm_M; v++) {
    hd_needed += cp9b->jmax[v] - cp9b->jmin[v] + 1;
  }
  if(hd_needed != cp9b->hd_needed) ESL_FAIL(eslEINVAL, errbuf, "cp9_ValidateBands(), cp9b->hd_needed inconsistent.");

  for(v = 0; v < cm->M; v++) {
    assert((cp9b->imin[v] == -1 && cp9b->imax[v] == -2) || (cp9b->imin[v] >= 0 && cp9b->imax[v] >= 0)); 
    assert((cp9b->jmin[v] == -1 && cp9b->jmax[v] == -2) || (cp9b->jmin[v] >= 0 && cp9b->jmax[v] >= 0)); 
  }

  for(v = 0; v < cm->M; v++) {
    sd          = StateDelta(cm->sttype[v]);
    max_sdl_sdr = ESL_MAX(StateLeftDelta(cm->sttype[v]), StateRightDelta(cm->sttype[v]));
    dn          = do_trunc ? max_sdl_sdr : sd;
    /* if (do_trunc) d can be 1 for MP states, this is why we use dn
     * here.  Note: d can't be 0 for ML/IL in R mode, MR/IR in L
     * mode even though you might think it could be. We'll always do
     * a truncated begin with d=1 for L,R marginal alignments. */
    if(cm->sttype[v] == E_st) {
      for(jp = 0; jp <= (cp9b->jmax[v]-cp9b->jmin[v]); jp++) {
	if(hd_min(cp9b, v, jp) != 0) ESL_FAIL(eslEINVAL, errbuf, "cp9_ValidateBands(), cp9b->hdmin for E state is inconsistent.");
	if(hd_max(cp9b, v, jp) != 0) ESL_FAIL(eslEINVAL, errbuf, "cp9_ValidateBands(), cp9b->hdmin for E state is inconsistent.");
      }
    }
    else {
      if(cp9b->jmin[v] != -1) { 
	for(jp = 0; jp <= (cp9b->jmax[v]-cp9b->jmin[v]); jp++) {
	  j = jp+cp9b->jmin[v];
          if(hd_min(cp9b, v, jp) == -1) { 
            if(hd_max(cp9b, v, jp) != -2) { ESL_FAIL(eslEINVAL, errbuf, "cp9_ValidateBands(), cp9b->hdmin is -1 for state %d, j: %d, but hdmax is not -2 (it's %d).",  v, j, hd_max(cp9b, v, jp)); }
          }
          else { 
            if(hd_min(cp9b, v, jp) != ESL_MAX((j - cp9b->imax[v] + 1), dn)) ESL_FAIL(eslEINVAL, errbuf, "cp9_ValidateBands(), cp9b->hdmin %d (dn: %d) for state %d, j: %d imax[v]: %d is inconsistent.", hd_min(cp9b, v, jp), dn, v, j, cp9b->imax[v]);
            if(hd_max(cp9b, v, jp) != ESL_MAX((j - cp9b->imin[v] + 1), dn)) ESL_FAIL(eslEINVAL, errbuf, "cp9_ValidateBands(), cp9b->hdmax %d (dn: %d) for state %d, j: %d imin[v]: %d is inconsistent.", hd_max(cp9b, v, jp), dn, v, j, cp9b->imin[v]);
          }
        }
      }
    }
    /* get rid of StateIsDetached once old band construction method is deprecated */
    if(cp9b->imin[v] == -1 && !StateIsDetached(cm, v)) { /* ensure all unreachable states have 0 width bands */
      if(cp9b->imax[v] != -2) ESL_FAIL(eslEINVAL, errbuf, "cp9_ValidateBands(), v: %d imin[v] == -1, but imax[v] != -2 but rather %d\n", v, cp9b->imax[v]);
      if(cp9b->jmin[v] != -1) ESL_FAIL(eslEINVAL, errbuf, "cp9_ValidateBands(), v: %d imin[v] == -1, but jmin[v] != -1 but rather %d\n", v, cp9b->jmin[v]);
      if(cp9b->jmax[v] != -2) ESL_FAIL(eslEINVAL, errbuf, "cp9_ValidateBands(), v: %d imin[v] == -1, but jmax[v] != -2 but rather %d\n", v, cp9b->jmax[v]);
    }
    else if(!StateIsDetached(cm, v)){ 
      if(cp9b->imax[v] == -2) ESL_FAIL(eslEINVAL, errbuf, "cp9_ValidateBands(), v: %d imin[v] != -1, but imax[v] == -2!\n", v);
      if(cp9b->jmin[v] == -1) ESL_FAIL(eslEINVAL, errbuf, "cp9_ValidateBands(), v: %d imin[v] != -1, but jmin[v] == -1!\n", v);
      if(cp9b->jmax[v] == -2) ESL_FAIL(eslEINVAL, errbuf, "cp9_ValidateBands(), v: %d imin[v] != -1, but jmax[v] == -2!\n", v);
    }

    if(i0 == j0 && cm->sttype[v] == MP_st) { /* special case, MPs are impossible in this case */
      if(cp9b->imin[v] != -1) ESL_FAIL(eslEINVAL, errbuf, "cp9_ValidateBands(), exceedingly rare case, i0==j0==%d v: %d is MP but imin[v]: %d != -1\n", i0, v, cp9b->imin[v]);
      if(cp9b->imax[v] != -2) ESL_FAIL(eslEINVAL, errbuf, "cp9_ValidateBands(), exceedingly rare case, i0==j0==%d v: %d is MP but imax[v]: %d != -2\n", i0, v, cp9b->imax[v]);
      if(cp9b->jmin[v] != -1) ESL_FAIL(eslEINVAL, errbuf, "cp9_ValidateBands(), exceedingly rare case, i0==j0==%d v: %d is MP but jmin[v]: %d != -1\n", i0, v, cp9b->jmin[v]);
      if(cp9b->jmax[v] != -2) ESL_FAIL(eslEINVAL, errbuf, "cp9_ValidateBands(), exceedingly rare case, i0==j0==%d v: %d is MP but jmax[v]: %d != -2\n", i0, v, cp9b->jmax[v]);
    }
    else {
      if(cp9b->jmin[v] != -1) { 
	for(j = cp9b->jmin[v]; j <= cp9b->jmax[v]; j++) {
	  if(j < (i0-1)) ESL_FAIL(eslEINVAL, errbuf, "cp9_ValidateBands(), j: %d outside i0-1:%d..j0:%d is within v's j band: jmin[%d]: %d jmax[%d]: %d\n", j, i0-1, j0, v, cp9b->jmin[v], v, cp9b->jmax[v]);
	  if(j > j0)     ESL_FAIL(eslEINVAL, errbuf, "cp9_ValidateBands(), j: %d outside i0-1:%d..j0:%d is within v's j band: jmin[%d]: %d jmax[%d]: %d\n", j, i0-1, j0, v, cp9b->jmin[v], v, cp9b->jmax[v]);
          if(hd_min(cp9b, v, (j-cp9b->jmin[v])) == -1) { 
            if(hd_max(cp9b, v, (j-cp9b->jmin[v])) != -2) ESL_FAIL(eslEINVAL, errbuf, "cp9_ValidateBands(), v: %d j: %d hdmin[v][jp_v:%d] == -1, but hdmax[v][jp_v:%d] != -2 (it's %d)\n", v, j, (j-cp9b->jmin[v]), (j-cp9b->jmin[v]), hd_max(cp9b, v, (j-cp9b->jmin[v])));
          }
          else { 
            if(hd_min(cp9b, v, (j-cp9b->jmin[v])) < dn) ESL_FAIL(eslEINVAL, errbuf, "cp9_ValidateBands(), v: %d j: %d hdmin[v][jp_v:%d] : %d less than StateDelta for v: %d\n", v, j, (j-cp9b->jmin[v]), hd_min(cp9b, v, (j-cp9b->jmin[v])), dn);
            if(hd_max(cp9b, v, (j-cp9b->jmin[v])) < dn) ESL_FAIL(eslEINVAL, errbuf, "cp9_ValidateBands(), v: %d j: %d hdmax[v][jp_v:%d] : %d less than StateDelta for v: %d\n", v, j, (j-cp9b->jmin[v]), hd_max(cp9b, v, (j-cp9b->jmin[v])), dn);
          }
        }
	if(cp9b->jmax[v] > cp9b->jmax[0]) ESL_FAIL(eslEINVAL, errbuf, "cp9_ValidateBands(), jmax[v:%d]:%d > jmax[0]:%d.", v, cp9b->jmax[v], cp9b->jmax[0]);
	if(cp9b->imin[v] < cp9b->imin[0]) ESL_FAIL(eslEINVAL, errbuf, "cp9_ValidateBands(), imin[v:%d]:%d < imin[0]:%d, i0:%d j0:%d jmin[v]:%d jmax[v]:%d jmin[0]:%d jmax[0]:%d imax[v]:%d", v, cp9b->imin[v], cp9b->imin[0], i0, j0, cp9b->jmin[v], cp9b->jmax[v], cp9b->jmin[0], cp9b->jmax[0], cp9b->imax[v]);
      }
    }
  }
  return eslOK;
}

/*
 * Function: cp9_GrowHDBands()
 * 
 * Incept:   EPN, Thu Oct 25 13:24:29 2007
 * Purpose:  Rearrange CP9 hdmin and hdmax pointers for a new sequence
 *           based on j bands (jmin and jmax). If the currently allocated
 *           size for hdmin, hdmax is not big enough, reallocate them.
 *
 * Args:
 * CP9Bands_t cp9b    the CP9 Bands object.
 * errbuf   char buffer for error messages
 *           
 * Returns: eslOK on success, eslEMEM if memory allocation error
 */
int
cp9_GrowHDBands(CP9Bands_t *cp9b, char *errbuf)
{
  int v;

  /* Brief 26_0430-157: the flat hdmin_mem/hdmax_mem cache (Sum_v (jmax[v]-jmin[v]+1)
   * ints each; 466 GB / 933 GB both at genome-scale truncated) is no longer
   * materialized. The d-bands are recomputed on demand by hd_min()/hd_max()
   * (infernal.h) from hd_dn[] (set by ij2d_bands()) plus imin/imax/jmin. This
   * function is retained only to report the size that WOULD be needed (used by
   * diagnostics) and to keep hd_alloced/hdmin[] in a consistent, harmless
   * state; it performs no large allocation. */
  cp9b->hd_needed = 0;
  for(v = 0; v < cp9b->cm_M; v++) {
    cp9b->hd_needed += cp9b->jmax[v] - cp9b->jmin[v] + 1;
    /* printf("hd needed v: %4d bw: %4d total: %" PRId64 "\n", v, cp9b->jmax[v] - cp9b->jmin[v] + 1, cp9b->hd_needed);  */
  }
  /* hdmin_mem/hdmax_mem stay NULL; the per-v hdmin[]/hdmax[] pointers are unused
   * by the recompute path. Leave them NULL so any stray flat-array read faults
   * loudly rather than silently reading freed memory. */
  for(v = 0; v < cp9b->cm_M; v++) {
    cp9b->hdmin[v] = NULL;
    cp9b->hdmax[v] = NULL;
  }
  cp9b->hd_alloced = 0;
  return eslOK;
}


/*****************************************************************************
 * EPN 11.03.05
 * Function: ij2d_bands()
 *
 * Purpose:  Determine the band for each cm state v on d (the band on the
 *           length of the subsequence emitted from the subtree rooted
 *           at state v). These are easily calculated given the bands on i
 *           and j.
 *
 *           Brief 26_0430-157: rather than materialize the flat hdmin[v][jp]/hdmax[v][jp]
 *           arrays (Sum_v (jmax[v]-jmin[v]+1) ints each; 466 GB at genome-scale
 *           truncated), this function now stores only the per-state d-band floor
 *           cp9b->hd_dn[v], from which hd_min()/hd_max() (infernal.h) recompute
 *           hdmin[v][jp]/hdmax[v][jp] on demand. hd_dn[v] is -1 for E_st states
 *           (sentinel: hdmin=hdmax=0) and otherwise dn = do_trunc ?
 *           max(StateLeftDelta,StateRightDelta) : StateDelta. The full per-jp
 *           formula (reproduced exactly by the accessors) is documented at the
 *           hd_min()/hd_max() definitions.
 *
 * arguments:
 *
 * CM_t *cm         the CM
 * CP9Bands_t *cp9b the CP9 bands object; reads imin/imax/jmin/jmax, writes hd_dn[]
 * int do_trunc     TRUE if we'll use these bands in a truncated version of CYK/Inside/Outside
 * int debug_level  [0..3] tells the function what level of debugging print
 *                  statements to print.
 *****************************************************************************/
void
ij2d_bands(CM_t *cm, CP9Bands_t *cp9b, int do_trunc, int debug_level)
{
  int v;            /* counter over states of the CM */
  int sd;           /* minimum d allowed for a state, ex: MP_st = 2, ML_st = 1. etc. */
  int max_sdl_sdr;  /* maximum of StateLeftDelta, StateRightDelta for a state */

  /* Brief 26_0430-157: instead of materializing the flat hdmin/hdmax arrays
   * (Sum_v (jmax[v]-jmin[v]+1) ints each; 466 GB at genome-scale truncated),
   * store only the per-state d-band floor hd_dn[v]. The hd_min()/hd_max()
   * accessors (infernal.h) recompute hdmin[v][jp]/hdmax[v][jp] on demand from
   * hd_dn[v] plus imin/imax/jmin, reproducing the old formula byte-for-byte.
   *
   * E_st states stored as -1 (sentinel: hdmin=hdmax=0 for all j). For all other
   * states dn = do_trunc ? max(StateLeftDelta,StateRightDelta) : StateDelta (>=0).
   * if (do_trunc) d can be 1 for MP states, this is why we use the max of the
   * left/right deltas. Note: d can't be 0 for ML/IL in R mode, MR/IR in L mode
   * even though you might think it could be. We'll always do a truncated begin
   * with d=1 for L,R marginal alignments. */
  for(v = 0; v < cm->M; v++) {
    if(cm->sttype[v] == E_st) {
      cp9b->hd_dn[v] = -1;
    }
    else {
      sd          = StateDelta(cm->sttype[v]);
      max_sdl_sdr = ESL_MAX(StateLeftDelta(cm->sttype[v]), StateRightDelta(cm->sttype[v]));
      cp9b->hd_dn[v] = do_trunc ? max_sdl_sdr : sd;
    }
  }
}

/* Function: cp9_HMM2ijBands()
 * Synopsis: Derive bands on i and j for all CM states given HMM bands.	
 * Incept:   EPN, Thu Feb  7 12:05:01 2008
 * 
 * Purpose:  Given HMM bands, determine the corresponding bands on the
 *           CM. Both for i: the left border of the subsequence emitted 
 *           from the subtree rooted at v, the band is imin[v]..imax[v]
 *           inclusive. And also for j: the right border of the subseq
 *           emitted from the subtree rooted at v, the band is 
 *           jmin[v]..jmax[v] inclusive. 
 *
 *           This is done by first enforcing that the HMM bands allow
 *           at least 1 possible HMM parse. A valid parse given the
 *           HMM bands is not guaranteed, although it's nearly always
 *           likely even for relatively high values of tau (the 
 *           probability mass allowed outside the band for each state,
 *           relatively high is 0.01). With very tight bands, for
 *           example from a tau of 0.49, the chance that all parses
 *           are impossible given the bands is much more likely (especially
 *           with non-homologous sequences). *If* the HMM bands exclude
 *           all possible HMM parses, they are expanded in a greedy,
 *           stupid way to allow at least 1 parse (we could be smarter,
 *           but this case only arises for impractical tau values, in
 *           fact I only implemented it to verify the rest of the HMM
 *           banding implementation is robust, and will always work
 *           for tau values up to 0.5).
 *
 *           Once we know an HMM parse is possible given the HMM bands,
 *           we also know if we impose those exact bands on the CM
 *           we will also have a valid CM parse, b/c there is a 1:1 
 *           mapping between HMM parses and CM parsetrees. So, we 
 *           impose the HMM bands onto the CM to get the i and j 
 *           bands using a stack and mapping 'explicit' bands,
 *           the i or j bands of CM states that map to an HMM
 *            state (for example the i band of MATL_ML states, 
 *            or the j bands of MATR_MR states). The other bands
 *           that are not explicitly set (ex: the j band of a 
 *           MATL_ML state and the i band of a MATR_MR state), are
 *           implicitly set based on the explicit ones. 
 *
 *           Note: This code is ugly, even more than usual for me.
 *           There's a plethora of special cases, which are maddening
 *           during development/debugging. The code starts out simple
 *           and balloons as you add code to handle the special cases.
 *           [EPN, Thu Feb  7 12:17:53 2008].
 *
 * Args:     <cm>     - the model
 *           <errbuf> - for returning error messages
 *           <cp9>    - the CP9 HMM used to determine the bands
 *           <cp9b>   - the bands data structure
 *           <cp9map> - map between the CM and HMM
 *           <i0>     - first position in the sequence we're considering
 *           <j0>     - final position in the sequence we're considering
 *           <doing_search> - TRUE if we're searching the target sequence, not aligning it,
 *                            relevant b/c iff we're aligning the parsetree *must* span i0..j0
 *           <do_trunc>     - TRUE if we're going to use these bands for truncated CYK/Inside/Outside
 *           <debug_level>  - verbosity level for debuggint printf() statements
 *
 * Returns:  <eslOK> on success.
 * 
 * Throws:   <eslEINCOMPAT> on contract violation
 *           <eslEMEM> on memory error
 */
int
cp9_HMM2ijBands(CM_t *cm, char *errbuf, CP9_t *cp9, CP9Bands_t *cp9b, CP9Map_t *cp9map, int i0, int j0, int doing_search, int do_trunc, int debug_level)
{

  int status;
  int v;

  /* ptrs to cp9b data, for convenience */
  int *imin;          /* imin[v] = first position in band on i for state v to be filled in this function. [1..M] */
  int *imax;          /* imax[v] = last position in band on i for state v to be filled in this function. [1..M] */
  int *jmin;          /* jmin[v] = first position in band on j for state v to be filled in this function. [1..M] */
  int *jmax;          /* jmax[v] = last position in band on j for state v to be filled in this function. [1..M] */
  
  int nd;                  /* counter over CM nodes. */
  int y;                   /* counters over children states */
  int hmm_M;               /* number of nodes in the HMM */
  ESL_STACK   *nd_pda;     /* used to traverse the CM from left to right in consensus positions, cpos = 0..clen */
  ESL_STACK   *lpos_pda;   /* used to store lpos for BIF nodes */
  int          on_right;   /* TRUE if we're on the right for current node during our CM traversal */
  int          w;          /* a state index */
  int          lpos, rpos; /* left/right border of subtree for current node */
  /*int          k;*/          /* counter of HMM nodes, for debugging print statements, currently not used */
  int hmm_is_localized;      /* TRUE if HMM has local begins, ends or ELs on */
  int cm_is_fully_localized; /* TRUE if CM has local begins and ends on */
  int *jmin_preL = NULL;     /* j-bands before the Lmarg widening, kept only during cp9_EndHullRetryBands() */

  /* r_* arrays, these are filled in HMMBandsEnforceValidParse(), they are the band on 'reachable'
   * residues for each HMM state as we move from left to right through the HMM. 
   * For example, r_mn[k] = 3, r_mx[k] = 5, means that for all possible HMM parses within the bands
   * in the cp9b pn_* arrays that reach the match state of node k, the residue emitted by that match 
   * must be either 3, 4, or 5.
   */
  int *r_mn;   /* [0..k..hmm_M] minimal residue position for which we can reach M_k (match state of node k) */
  int *r_mx;   /* [0..k..hmm_M] maximal residue position for which we can reach M_k */
  int *r_in;   /* [0..k..hmm_M] minimal residue position for which we can reach I_k (insert state of node k) */
  int *r_ix;   /* [0..k..hmm_M] maximal residue position for which we can reach I_k */
  int *r_dn;   /* [0..k..hmm_M] minimal residue position for which we can reach D_k (delete state of node k) */
  int *r_dx;   /* [0..k..hmm_M] maximal residue position for which we can reach D_k */
  int *r_nn_i; /* [0..k..hmm_M] minimal residue position for which we can reach node k (any of M_k, I_k, D_k) */
  int *r_nx_i; /* [0..k..hmm_M] maximal residue position for which we can reach node k (any of M_k, I_k, D_k) */
  int *r_nn_j; /* [0..k..hmm_M] minimal residue position for which we can reach node k (any of M_k, I_k, D_k) */
  int *r_nx_j; /* [0..k..hmm_M] maximal residue position for which we can reach node k (any of M_k, I_k, D_k) */
  /* r_nn_i and r_nx_i are used when setting i bands, and r_nn_j and r_nx_j are used when setting j bands .
   * the values can differ vecause of an off-by-one issue with the non-emitting (delete and M_0) states of the HMM:  
   * pn_min_d[k] = i, means posn i was last residue emitted prior to entering node k's delete state. However, for a CM,
   * if a delete states sub-parsetree is bounded by i' and j', this means positions i' and j' HAVE YET TO BE EMITTED.
   * For i states this means we have to add 1 to the delete band positions, but for j states we do not, the off-by-one
   * is taken care of because the HMM is moving left to right, while j positions move right to left (confusing as hell,
   * bad explanation, i know... write out an example, its the only way to get it). 
   */

  /* Contract checks */
  if (cp9b == NULL)                                                                   ESL_FAIL(eslEINCOMPAT, errbuf, "cp9_HMM2ijBands(), cp9b is NULL.\n");
  if(i0 < 1) ESL_FAIL(eslEINCOMPAT,  errbuf, "cp9_HMM2ijBands(), i0 < 1: %d\n", i0);
  if(j0 < 1) ESL_FAIL(eslEINCOMPAT,  errbuf, "cp9_HMM2ijBands(), j0 < 1: %d\n", j0);
  if(j0 < i0) ESL_FAIL(eslEINCOMPAT, errbuf, "cp9_HMM2ijBands(), i0 (%d) < j0 (%d)\n", i0, j0);
  hmm_is_localized      = ((cp9->flags & CPLAN9_LOCAL_BEGIN) || (cp9->flags & CPLAN9_LOCAL_END) || (cp9->flags & CPLAN9_EL)) ? TRUE : FALSE;
  cm_is_fully_localized = ((cm->flags & CMH_LOCAL_BEGIN) && (cm->flags & CMH_LOCAL_END)) ? TRUE : FALSE;

  /* ptrs to cp9b arrays, for convenience */
  imin     = cp9b->imin;
  imax     = cp9b->imax;
  jmin     = cp9b->jmin;
  jmax     = cp9b->jmax;
  hmm_M    = cp9b->hmm_M;
  /* Initialize all bands to -1 */
  esl_vec_ISet(imin, cm->M, -1);
  esl_vec_ISet(imax, cm->M, -2);
  esl_vec_ISet(jmin, cm->M, -1);
  esl_vec_ISet(jmax, cm->M, -2);

  /* Step 1: Check for valid HMM parse within the HMM bands, if there isn't one messily expand the bands so that there is one */
  if((status = HMMBandsEnforceValidParse(cp9, cp9b, cp9map, errbuf, i0, j0, doing_search,
					 &r_mn, &r_mx, &r_in, &r_ix, &r_dn, &r_dx, &r_nn_i, &r_nx_i, &r_nn_j, &r_nx_j)) != eslOK) return status;

  /* debugging printf block */
  /*
    for(k = 0; k <= cp9b->hmm_M;k ++) { 
    printf("k: %4d  %4d %4d  %4d %4d  %4d %4d  %4d %4d  %4d  %4d\n", k, r_mn[k], r_mx[k], r_in[k], r_ix[k], r_dn[k], r_dx[k], r_nn_i[k], r_nx_i[k], r_nn_j[k], r_nx_j[k]);
    }
    cp9_DebugPrintHMMBands(stdout, j0, cp9b, cm->tau, 1); 
  */

  /* Step 2: Traverse the CM from left to right in consensus position coordinates. Fill in the 
   *         i and j bands (imin, imax, jmin, jmax) for all states as we go. The CM is traversed
   *         using a stack, each node is visited twice (this is based on Sean's cleaner: 
   *         display.c::CreateEmitMap(). The first time a node <nd> is visited we're 'on the left'
   *         and then we push it back to the stack, and visit it again 'on the right' later. We
   *         are moving around the perimeter of the guide tree, stepping one position at a time
   *         in the consensus sequence coordinates, from left to right. We mainly set bands
   *         when we're 'on the right', with the exception of Left emitting states, which are
   *         set when we're on the HMM. All emitting states and delete states v have either 
   *         i, or j or both bands that can be set 'explicitly' based on the HMM bands for 
   *         the HMM state that maps to v. For example we can set the i bands for MATL_ML 
   *         states, and the j bands for MATR_MR states. All other bands (and both i 
   *         and j bands for S states, B states, E states) are set 'implicitly based on the
   *         explicit bands, and the r_* data structures we filled in HMMBandsEnforceValidParse().
   *         The goal was to make this function as clean and simple as possible, and although
   *         it doesn't look it, this is as good as I can get it. There are many special 
   *         cases that make an elegant implementation beyond me.
   */
  if(! doing_search) { 
    assert(r_mn[0] == (i0-1)); 
    if(!hmm_is_localized) assert(r_mx[hmm_M] == j0 || r_ix[hmm_M] == j0 || r_dx[hmm_M] == j0);
  }
  nd   = 0;
  lpos = 0;
  rpos = 0;

  if ((nd_pda    = esl_stack_ICreate())      == NULL)  goto ERROR;
  if ((lpos_pda  = esl_stack_ICreate())      == NULL)  goto ERROR;
  if ((status = esl_stack_IPush(nd_pda, 0))  != eslOK) goto ERROR;		/* 0 = left side. 1 would = right side. */
  if ((status = esl_stack_IPush(nd_pda, nd)) != eslOK) goto ERROR;
  while (esl_stack_IPop(nd_pda, &nd) != eslEOD)
    {
      esl_stack_IPop(nd_pda, &on_right);
      if (on_right) {
	switch(cm->ndtype[nd]) { /* this is a massive switch, we set i and j bands for almost all
				  * states here when we're on the right (sole exceptions are i bands for
				  * MATP_nd states (except MATP_IR), and MATL_nd states) */

	case BIF_nd: /* special case, set i bands based on left child, j bands based on right child */
	  v = cm->nodemap[nd];
	  w = cm->cfirst[v]; /* BEGL_S */
	  y = cm->cnum[v];   /* BEGR_S */

	  /* set v's i band based on left child w, and v's j band based on right child y */
	  imin[v] = (imin[w] != -1) ? imin[w] : imin[y]; /* if imin[w] == imin[y] == -1, then imin[v] will be set as -1 */
	  imax[v] = (imax[w] != -2) ? imax[w] : imax[y]; /* if imax[w] == imax[y] == -2, then imax[v] will be set as -2 */
	  jmin[v] = (jmin[y] != -1) ? jmin[y] : jmin[w]; /* if jmin[y] == jmin[w] == -1, then jmin[v] will be set as -1 */
	  jmax[v] = (jmax[y] != -2) ? jmax[y] : jmax[w]; /* if jmax[y] == jmax[w] == -2, then jmax[v] will be set as -2 */

	  if(! do_trunc) { 
	    /* check for possibility that either child is not reachable, will only possibly happen with local on */
	    if(imin[w] == -1 || jmin[w] == -1 || imin[y] == -1 || jmin[y] == -1 || 
	       imax[w] == -2 || imax[w] == -2 || jmax[y] == -2 || jmax[y] == -2) { 
	      /* either the left child, or right child is not reachable, make them both unreachable as well as the BIF state */
	      imin[v] = imin[w] = imin[y] = jmin[v] = jmin[w] = jmin[y] = -1;
	      imax[v] = imax[w] = imax[y] = jmax[v] = jmax[w] = jmax[y] = -2;
	      /* also make the BEGR_IL unreachable */
	      imin[y+1] = jmin[y+1] = -1; 
	      imax[y+1] = jmax[y+1] = -2; 
	    }
	  }
	  break;
	    
	case MATP_nd: 
	  lpos = cp9map->nd2lpos[nd];
	  rpos = cp9map->nd2rpos[nd];

	  v = cm->nodemap[nd]; /* v is MATP_MP */
	  jmin[v] = r_mn[rpos];
	  jmax[v] = r_mx[rpos];

	  v++; /* v is MATP_ML */
	  jmin[v] = r_dn[rpos];
	  jmax[v] = r_dx[rpos];

	  v++; /* v is MATP_MR */
	  jmin[v] = r_mn[rpos];
	  jmax[v] = r_mx[rpos];

	  v++; /* v is MATP_D */
	  jmin[v] = r_dn[rpos];
	  jmax[v] = r_dx[rpos];

	  v++; /* v is MATP_IL */
	  jmin[v] = r_nn_j[rpos-1];
	  jmax[v] = r_nx_j[rpos-1];

	  v++; /* v is MATP_IR */
	  jmin[v] = r_in[rpos-1];
	  jmax[v] = r_ix[rpos-1]; 
	  imin[v] = r_nn_i[lpos+1]; /* look at band on lpos *+1* b/c we enter MATP_IR AFTER the MATP_MP, MATP_MR, MATP_ML, or MATP_IL insert (if any) */
	  imax[v] = r_nx_i[lpos+1]; /* look at band on lpos *+1* b/c we enter MATP_IR AFTER the MATP_MP, MATP_MR, MATP_ML, or MATP_IL insert (if any) */
	  ESL_DASSERT1(((lpos+1) <= cm->clen)); /* note: we know lpos+1 <= cm->clen b/c we're in a MATP node, and the ccol the right half of the node maps to 
						 *       must be to the right of the ccol the left half of the node maps to */
	  if(imin[v] == 0) { cm_Fail("v: %d lpos: %d\n", v, lpos); }
	  break; /* case MATP_nd */

       	case MATL_nd: /* i bands were set when we were on the left, non-right emitter, set implicit j bands */
	  lpos = cp9map->nd2lpos[nd];

	  v = cm->nodemap[nd]; /* v is MATL_ML */
	  jmin[v] = r_nn_j[rpos];
	  jmax[v] = r_nx_j[rpos];

	  v++; /* v is MATL_D, the MATL_ML and MATL_IL concerns don't apply, D's don't emit */
	  jmin[v] = r_nn_j[rpos];
	  jmax[v] = r_nx_j[rpos];

	  v++; /* v is MATL_IL */
	  jmin[v] = r_nn_j[rpos];
	  jmax[v] = r_nx_j[rpos];
	  break;
	  
	case MATR_nd: /* set j bands explicitly from HMM bands, i bands implicitly */
	  rpos = cp9map->nd2rpos[nd];
	  v = cm->nodemap[nd]; /* v is MATR_MR */
	  jmin[v] = r_mn[rpos];
	  jmax[v] = r_mx[rpos];
	  imin[v] = r_nn_i[lpos];
	  imax[v] = r_nx_i[lpos];

	  v++; /* v is MATR_D */
	  jmin[v] = r_dn[rpos];
	  jmax[v] = r_dx[rpos];
	  imin[v] = r_nn_i[lpos];
	  imax[v] = r_nx_i[lpos];

	  v++; /* v is MATR_IR */
	  jmin[v] = r_in[rpos-1]; 
	  jmax[v] = r_ix[rpos-1];
	  imin[v] = r_nn_i[lpos];
	  imax[v] = r_nx_i[lpos];
	  break;
	  
	case BEGL_nd: 
	case BEGR_nd: /* set i and j bands implicitly, except for BEGR_IL, whose i bands are set explicitly based on HMM */
	  v = cm->nodemap[nd]; /* set i and j band for BEG{L,R}_S based on children */
	  imin[v] = jmin[v] = INT_MAX;
	  imax[v] = jmax[v] = INT_MIN;
	  for(y = cm->cfirst[v]; y < cm->cfirst[v]+cm->cnum[v]; y++) { 
	    /* if y is reachable, make sure we can get there from v */
	    if(imin[y] != -1) { 
	      imin[v] = ESL_MIN(imin[v], imin[y]);
	      imax[v] = ESL_MAX(imax[v], imax[y]);
	    }
	    if(jmin[y] != -1) { 
	      jmin[v] = ESL_MIN(jmin[v], jmin[y]);
	      jmax[v] = ESL_MAX(jmax[v], jmax[y]);
	    }
	  }
	  if(imin[v] == INT_MAX) { 
	    imin[v] = -1;
	    imax[v] = -2;
	  }
	  if(jmin[v] == INT_MAX) { 
	    jmin[v] = -1;
	    jmax[v] = -2;
	  }

	  /* set BEGR_IL's i and j band */
	  if(cm->ndtype[nd] == BEGR_nd) {
	    v++;
	    imin[v] = r_in[lpos-1]; /* BEGR_IL emits before lpos */
	    imax[v] = r_ix[lpos-1]; 
	    if(imin[v-1] != -1 && imin[v] != -1) { /* if BEGR_S and BEGR_IL is reachable */
	      imin[v-1] = ESL_MIN(imin[v-1], imin[v]); /* expand BEGR_S so it can reach BEGR_IL */
	      jmin[v] = (jmin[v-1] == -1) ? -1 : ESL_MAX(jmin[v-1], i0); /* can't get to a BEGR_IL without emitting at least i0 */
	      jmax[v] = jmax[v-1];
	    }
	    else { 
	      imin[v] = jmin[v] = -1;
	      imax[v] = jmax[v] = -2;
	    }
	    esl_stack_IPop(lpos_pda, &lpos); /* pop the remembered lpos from our sister BEGL_nd to use for parent BIF_nd and above */
	  }
	  else { /* BEGL_nd */
	    if ((status = esl_stack_IPush(lpos_pda, lpos)) != eslOK) goto ERROR;
	    lpos = rpos+1; /* next node we pop from stack will be our BEGR sister, on the right, switch lpos to rpos+1 */
	  }
	  break;
	
	case END_nd:
	  v = cm->nodemap[nd]; /* v is END_E */
	  imin[v] = r_nn_i[lpos];
	  imax[v] = (r_nx_i[lpos] == -2) ? r_nx_i[lpos] : ESL_MIN(r_nx_i[lpos]+1, j0+1); /* +1 is for StateDelta */
	  if(r_in[lpos] != -1) { /* we could come from an IR above us (tricky case) */
	    imin[v] = ESL_MIN(imin[v], ESL_MAX(r_in[lpos] - 1, i0));
	    imax[v] = ESL_MAX(imax[v], ESL_MAX(r_ix[lpos] - 1, i0));
	  }
	  rpos = lpos;
	  if(imin[v] != -1) { 
	    jmin[v] = imin[v]-1; /* E must emit d = 0 residues, so j ==i-1 */
	    jmax[v] = imax[v]-1; /* E must emit d = 0 residues, so j ==i-1 */
	  }
	  break;

	case ROOT_nd: /* ROOT is a special case, set i and j bands */
	  /* lpos == 1 and rpos == hmm_M */
	  assert(lpos == 1);
	  assert(rpos == hmm_M);
	  v = cm->nodemap[nd]; /* v is ROOT_S */
	  imin[v] = r_nn_i[1]; 
	  imax[v] = r_nx_i[1]; 
	  jmin[v] = r_nn_j[hmm_M]; 
	  jmax[v] = r_nx_j[hmm_M]; 

	  v++; /* v is ROOT_IL */
	  imin[v] = r_in[0]; /* ROOT_IL maps to HMM insert state of HMM node 0 */
	  imax[v] = r_ix[0]; /* ROOT_IL maps to HMM insert state of HMM node 0 */
	  /* ROOT_IL's j bands will be same as ROOT_S's, after ensuring state delta of 1 is respected */
	  jmin[v] = (r_nn_j[hmm_M] == -1) ? -1 : ESL_MAX(r_nn_j[hmm_M], i0); /* can't get to ROOT_IL without emitting at least i0 */
	  jmax[v] = r_nx_j[hmm_M];
	  if(r_in[hmm_M] != -1) { 
	    jmin[v] = ESL_MIN(jmin[v], r_in[hmm_M]);
	    jmax[v] = ESL_MIN(jmax[v], r_ix[hmm_M]);
	  }

	  v++; /* v is ROOT_IR */
	  if(r_in[hmm_M] != -1) { /* if r_in[hmm_M] == -1, this state is unreachable */
	    imin[v] = r_nn_i[1]; /* HMM state M_0 is silent */
	    imax[v] = r_nx_i[1]; /* HMM state M_0 is silent */
	    if(imin[v-1] != -1) { 
	      imin[v] = ESL_MIN(imin[v], imin[v-1]+1);
	      imax[v] = ESL_MAX(imax[v], imax[v-1]+1);
	    }
	    jmin[v] = r_in[hmm_M]; /* ROOT_IR maps to HMM insert state of HMM node hmm_M */
	    jmax[v] = r_ix[hmm_M]; /* ROOT_IR maps to HMM insert state of HMM node hmm_M */
	  }
	  break;
	} /* end of switch(cm->ndtype[nd]) */
      } /* end of if(on_right) */

      else { /* on left */
	/* set i bands for MATP_nd, MATL_nd only */
	switch(cm->ndtype[nd]) { 
	case MATP_nd: 
	  lpos = cp9map->nd2lpos[nd];
	  v = cm->nodemap[nd]; /* v is MATP_MP */
	  imin[v] = r_mn[lpos];
	  imax[v] = r_mx[lpos];
	  v++; /* v is MATP_ML */
	  imin[v] = r_mn[lpos];
	  imax[v] = r_mx[lpos];
	  v++; /* v is MATP_MR */
	  imin[v] = r_dn[lpos] == -1 ? -1 : r_dn[lpos]+1;
	  imax[v] = r_dx[lpos] == -2 ? -2 : r_dx[lpos]+1;
	  v++; /* v is MATP_D */
	  imin[v] = r_dn[lpos] == -1 ? -1 : r_dn[lpos]+1;
	  imax[v] = r_dx[lpos] == -2 ? -2 : r_dx[lpos]+1;
	  v++; /* v is MATP_IL */
	  imin[v] = r_in[lpos];
	  imax[v] = r_ix[lpos]; 
	  /* we deal with setting imin/imax for MATP_IR when we're on the right */
	  break;
	  
	case MATL_nd:
	  lpos = cp9map->nd2lpos[nd];
	  v = cm->nodemap[nd]; /* v is MATL_ML */
	  imin[v] = r_mn[lpos];
	  imax[v] = r_mx[lpos];
	  v++; /* v is MATL_D */
	  imin[v] = r_dn[lpos] == -1 ? -1 : r_dn[lpos]+1;
	  imax[v] = r_dx[lpos] == -2 ? -2 : r_dx[lpos]+1;
	  v++; /* v is MATL_IL */
	  imin[v] = r_in[lpos];
	  imax[v] = r_ix[lpos];
	  break;
	} /* end of switch(cm->ndtype[nd]) */
	
	if(cm->ndtype[nd] == BIF_nd) { 
	  /* push the BIF back on for its right side  */
	  if ((status = esl_stack_IPush(nd_pda, 1)) != eslOK) goto ERROR;
	  if ((status = esl_stack_IPush(nd_pda, nd)) != eslOK) goto ERROR;
	  /* push node index for right child */
	  if ((status = esl_stack_IPush(nd_pda, 0)) != eslOK) goto ERROR;
	  if ((status = esl_stack_IPush(nd_pda, cm->ndidx[cm->cnum[cm->nodemap[nd]]])) != eslOK) goto ERROR;   
	  /* push node index for left child */
	  if ((status = esl_stack_IPush(nd_pda, 0)) != eslOK) goto ERROR;
	  if ((status = esl_stack_IPush(nd_pda, cm->ndidx[cm->cfirst[cm->nodemap[nd]]])) != eslOK) goto ERROR; 
	}
	else { 
	  /* push the node back on for right side */
	  if ((status = esl_stack_IPush(nd_pda, 1)) != eslOK) goto ERROR;
	  if ((status = esl_stack_IPush(nd_pda, nd)) != eslOK) goto ERROR;
	  /* push child node on */
	  if (cm->ndtype[nd] != END_nd) {
	    if ((status = esl_stack_IPush(nd_pda, 0)) != eslOK) goto ERROR;
	    if ((status = esl_stack_IPush(nd_pda, nd+1)) != eslOK) goto ERROR;
	  }
	}
      }
    }

  /* If we're allowing truncated alignments, do a final pass through all states, expanding bands to allow for 
   * L and/or R and/or T marginal alignments, as necessary, 
   * cp9b->{L,R}marg_{i,j}{min,max} were defined in cp9_PredictStartAndEndPositions(). 
   */
  /* For the --mxsize fallback (glocal truncated only; see
   * cp9_EndHullRetryBands()), keep each state's j-band from before the
   * Lmarg widening: the j-reachability pass below then lets ROOT_IR lower j
   * only within its own posterior-derived band. */
  if(do_trunc && (! doing_search) && cp9b->endhull_retry && (! (cm->flags & CMH_LOCAL_END))) {
    ESL_ALLOC(jmin_preL, sizeof(int) * cm->M);
    esl_vec_ICopy(jmin, cm->M, jmin_preL);
  }

  if(do_trunc) { 
    int Lmarg_jmin = cp9b->Lmarg_jmin;
    int Lmarg_jmax = cp9b->Lmarg_jmax;
    int Rmarg_imin = cp9b->Rmarg_imin;
    int Rmarg_imax = cp9b->Rmarg_imax;
    /* When aligning, the whole target i0..j0 is aligned, so every
     * R-mode state (5' end missing) has i = i0 and every L-mode state
     * (3' end missing) has j = j0. The marginal ranges come from the
     * HMM bands of only two nodes each (sp1/sp2 and ep1/ep2), and when
     * tau is raised to fit --mxsize those bands can exclude i0 (or j0).
     * That silently removes every 5'- (or 3'-) truncated parse, and
     * the alignment can collapse to the node-1 local end escape of the
     * "brutal hack" below, a one-column or empty alignment far below
     * the real score (GitHub issue #87). So make the ranges always
     * contain i0 and j0 when aligning.
     */
    if(! doing_search) { 
      Rmarg_imin = ESL_MIN(Rmarg_imin, i0);
      Rmarg_imax = ESL_MAX(Rmarg_imax, i0);
      Lmarg_jmin = ESL_MIN(Lmarg_jmin, j0);
      Lmarg_jmax = ESL_MAX(Lmarg_jmax, j0);
    }
    for(v = 0; v < cm->M; v++) { 
      if(cp9b->Lvalid[v] || cp9b->Tvalid[v]) { /* allow for left marginal alignment by expanding j band */
	jmin[v] = (jmin[v] == -1) ? Lmarg_jmin : ESL_MIN(jmin[v], Lmarg_jmin);
	jmax[v] = (jmax[v] == -2) ? Lmarg_jmax : ESL_MAX(jmax[v], Lmarg_jmax);
      }
      if(cp9b->Rvalid[v] || cp9b->Tvalid[v]) { /* allow for right marginal alignment by expanding i band */
	imin[v] = (imin[v] == -1) ? Rmarg_imin : ESL_MIN(imin[v], Rmarg_imin);
	imax[v] = (imax[v] == -2) ? Rmarg_imax : ESL_MAX(imax[v], Rmarg_imax);
      }
    }
  }

  if(! doing_search) { /* if we're aligning the full seq must be aligned at the root state */
    imin[0] = i0;                   /* first residue must be in subtree of ROOT_S */
    if(imin[1] != -1) imin[1] = i0; /* first residue must be in subtree of ROOT_IL, if it is used */
    jmax[0] = j0;                   /* final residue must be in subtree of ROOT_S */
    if(jmin[1] != -1) jmax[1] = j0; /* final residue must be in subtree of ROOT_IL if it is used */
    if(jmin[2] != -1) jmax[2] = j0; /* final residue must be in subtree of ROOT_IR if it is used */
  }

  /* Final pass through all states: 
   * 1. if any band value implies a state is unreachable, make it so by setting imin[v]=jmin[v]=-1, imax[v]=jmax[v]=-2;
   * 2. set detached inserts unreachable.
   * 3. if(!do_trunc) for left emitters enforce jmin/jmax allow at least 1 residue to be emitted
   * 4. if(!do_trunc) for MP states, enforce jmin/jmax allow at least 2 residues to be emitted
   */
  for(v = 0; v < cm->M; v++) { 
    ESL_DASSERT1(((imin[v] == -1 && imax[v] == -2) || (imin[v] >= 0 && imax[v] >= 0))); 
    ESL_DASSERT1(((jmin[v] == -1 && jmax[v] == -2) || (jmin[v] >= 0 && jmax[v] >= 0))); 
    if(imin[v] == -1 || jmin[v] == -1) { 
      imin[v] = jmin[v] = -1;
      imax[v] = jmax[v] = -2;
    }
    if(StateIsDetached(cm, v)) { 
      imin[v] = jmin[v] = -1;
      imax[v] = jmax[v] = -2;
    }
    if(! do_trunc) { 
      if(cm->sttype[v] == MP_st) { 
	if(jmax[v] == i0) { /* HMM tells us right half of MP state must emit first residue in the sequence, we know better, make state unreachable */
	  ESL_DASSERT1((jmin[v] == i0));
	  imin[v] = jmin[v] = -1; /* ignore hmm */
	  imax[v] = jmax[v] = -2; /* ignore hmm */
	}
	else if (jmin[v] == i0) { /* HMM tells us right half of MP state could possibly first residue (i0), but we know it can't (see comment above). */
	  jmin[v]++;              /* pad 1 onto what the hmm thought, make first emittable residue i0+1 */
	  /* leave jmax[v] alone, we konw it's not == i0, we checked for that case above */
	}
      }
      /* if a left emitter, enforce jmin/jmax require at least 1 residue is emitted */
      if((StateLeftDelta(cm->sttype[v]) == 1) && imin[v] != -1) { 
	if(jmax[v] == (i0-1)) { /* HMM bands implied state must be entered after emitting exactly 0 residues, we know better, make it unreachable */
	  ESL_DASSERT1((jmin[v] == (i0-1)));
	  imin[v] = jmin[v] = -1; /* ignore hmm */
	  imax[v] = jmax[v] = -2; /* ignore hmm */
	}
	else if (jmin[v] == (i0-1)) { 
	  jmin[v] = i0; /* pad 1 onto what the hmm thought */
	  /* leave jmax[v] alone, we know it's not == i0-1, we checked for that case above */
	}
      }
    }
  }

#if 0
  if(do_trunc) { 
    for(v = 0; v < cm->M; v++) { 
      printf("dotrunc: %d ijband v: %4d nd: %4d  %4s  %2s  i: %5d - %5d  j: %5d - %5d\n", do_trunc, v, cm->ndidx[v], 
	     Nodetype(cm->ndtype[cm->ndidx[v]]), 
	     Statetype(cm->sttype[v]),
	     imin[v], imax[v], jmin[v], jmax[v]);
    }
  }
#endif

  /* A final, brutal hack. If the hmm used to derive bands has local
   * begins, ends and ELs on, it's possible (but extremely rare
   * empirically, even with very high tau values (0.49!)) that no
   * valid CM parse exists within the i and j bands. To avoid this, if
   * the CM has local begins and ends on then we use a brutal hack
   * here to enable at least one valid parse from the ROOT_S to a
   * state from which the EL can be reached and able to emit all
   * residues.
   *
   * There's 2 relevant cases. 
   * 
   * Case 1: node 1 is a MATP, MATR, or MATL node (this is the easier case)
   * Case 2: node 1 is a BIF node 
   *
   * Case 1: node 1 is a MATP, MATR, or MATL node (this is the easier case)
   * A. assert CM local begins and ends are on (they should be if we're using a localized HMM to get bands).
   *    and we can do a local begin into and a local end out of node 1. This will be TRUE unless there
   *    are only 3 nodes in the CM (which is impossible, cmbuild won't build a 3 node CM - the reason is that
   *    such a CM would suck at local alignment b/c no local ends are possible (not to mention they're too small 
   *    to be useful, and that if node 1 == MATL the CM can only emit/align 1 residue in local mode b/c the 
   *    ROOT_IL, ROOT_IR are unreachable and the MATL_IL is detached!). 
   *
   * B. if we're doing alignment (full target must be accounted for): 
   *    v = cm->nodemap[nd]
   *    set imin[v] = ESL_MIN(imin[v], i0) 
   *        imax[v] = ESL_MAX(imax[v], i0)
   *        jmin[v] = ESL_MIN(jmin[v], j0) 
   *        jmax[v] = ESL_MAX(jmax[v], j0)
   *    else if we're doing search and v is unreachable, make it reachable by setting
   *        imin[v] = imin[0]; 
   *        imax[v] = imax[0]; 
   *        jmin[v] = jmin[0]; 
   *        jmax[v] = jmax[0]; 
   *    then we'll be able to emit some residues from v, (so we're guaranteed a valid parse.)
   *
   * Case 2: node 1 is a BIF node 
   * v = cm->nodemap[nd] (the BIF_B state)
   * if v is reachable and we're doing alignment, expand it's bands so that it can 
   * account for the full seq: 
   *    set imin[v] = ESL_MIN(imin[v], i0) 
   *        imax[v] = ESL_MAX(imax[v], i0)
   *        jmin[v] = ESL_MIN(jmin[v], j0) 
   *        jmax[v] = ESL_MAX(jmax[v], j0)
   * else if v is reachable and we're doing search, ensure that one contiguous chunk of
   * seq can be emitted by BIF's children (see code)
   *
   * if v is not reachable (if we're doing search or not), we enforce 1 valid parse, 
   * the BIF must emit the full target, residues i0..j0-1 from its' BEGL_S's EL state, and
   * residue j0 from it's BEGR_S EL state.
   */
  if(hmm_is_localized && cm_is_fully_localized) { 
    if(do_trunc) cp9b->Jvalid[0] = TRUE;
    if(imin[0] == -1) { /* ROOT_S is unreachable, uhh... */
      imin[0] = imax[0] = i0;
      jmin[0] = jmax[0] = j0;
    }
    if(cm->nodes == 3) ESL_FAIL(eslEINCONCEIVABLE, errbuf, "cp9_HMM2ijBands(), cm/hmm are locally configured, only 3 nodes in the CM, this is an illegal CM b/c local ENDs are impossible.");
    nd = 1; 
    if(i0 == j0) { 
      while((nd < cm->nodes) && (cm->ndtype[nd] == MATP_nd)) nd++; /* a local begin into a MATP_MP state can't happen when the target is 1 residue, it must emit 2 residues */
      if(cm->ndtype[nd] == END_nd) ESL_FAIL(eslEINCONCEIVABLE, errbuf, "cp9_HMM2ijBands(), CM has no MATL, MATR or BIF nodes, this shouldn't happen (cmbuild forbids it)!\n");
    }
    if(cm->ndtype[nd] == BIF_nd) {
      v = cm->nodemap[nd];
      w = cm->cfirst[v]; /* BEGL_S */
      y = cm->cnum[v];   /* BEGR_S */
      if(do_trunc) { 
	cp9b->Jvalid[v] = TRUE;
	cp9b->Jvalid[w] = TRUE;
	cp9b->Jvalid[y] = TRUE;
      }
      if(imin[v] != -1 && imin[w] != -1 && imin[y] != -1) { /* v and its children w and y are all reachable */
	if(!doing_search) { /* we need to be able to account for the full sequence */
	  imin[v] = ESL_MIN(imin[v], i0);
	  imax[v] = ESL_MAX(imax[v], i0);
	  jmin[v] = ESL_MIN(jmin[v], j0);
	  jmax[v] = ESL_MAX(jmax[v], j0);
	  imin[w] = imin[v];
	  imax[w] = imax[v];
	  jmax[w] = ESL_MAX(jmax[w], ESL_MIN(j0, imax[w]));
	  jmin[y] = jmin[v];
	  jmax[y] = jmax[v];
	  imin[y] = ESL_MIN(imin[y], ESL_MAX(i0, jmin[y]));
	  /* now ensure that imin[y] <= jmax[w]+1, so we can definitely emit the full seq */
	  imin[y] = ESL_MIN(imin[y], ESL_MAX(i0, jmax[w]+1));
	  imax[y] = ESL_MAX(imin[y], imax[y]);
	}
	else { /* doing search, we only need to be able to emit some range of residues from BEGL and BEGR's EL states */
	  imin[y] = ESL_MIN(imin[y], ESL_MAX(i0, jmax[w]+1));
	  imax[y] = ESL_MAX(imin[y], imax[y]);
	}
      } /* end of if(imin[v] != -1) */
      else { /* v, w or y are unreachable, make them reachable */
	if(! doing_search) { 
	  /* if we're doing alignment, we enforce that the full seq must be emittable 
	   * by BIF and it's children's (BEGL_S and BEGR_S) EL states */
	  imin[v] = i0;
	  imax[v] = i0;
	  jmin[v] = j0;
	  jmax[v] = j0;
	  imin[w] = i0; /* w will emit i0..j0-1 (which may be 0 residues if i0==j0) */
	  imax[w] = i0;
	  jmin[w] = j0-1;
	  jmax[w] = j0-1; 
	  imin[y] = j0; /* y will emit only j0 */
	  imax[y] = j0;
	  jmin[y] = j0;
	  jmax[y] = j0;
	}
	else { 
	  /* if we're doing search we enforce that the residues from imin[0]..jmax[0] are emittable 
	   * by BIF and it's children's (BEGL_S and BEGR_S) EL states */
	  imin[v] = imin[0];
	  imax[v] = imin[0];
	  jmin[v] = jmax[0];
	  jmax[v] = jmax[0];
	  imin[w] = imin[0]; /* w will emit imin[0]..jmax[0]-1 (which may be 0 residues if imin[0]==jmax[0]) */
	  imax[w] = imin[0];
	  jmin[w] = jmax[0]-1;
	  jmax[w] = jmax[0]-1; 
	  imin[y] = jmax[0]; /* y will emit only jmax[0] */
	  imax[y] = jmax[0]; /* y will emit only jmax[0] */
	  jmin[y] = jmax[0];
	  jmax[y] = jmax[0];
	}	  
      }
    } /* end of if(cm->ndtype[nd] == BIF_nd) */
    else { 
      /* node nd is a MATL, MATR or MATP */
      ESL_DASSERT1((cm->ndtype[nd] == MATL_nd || cm->ndtype[nd] == MATP_nd || cm->ndtype[nd] == MATR_nd));
      assert(cm->ndtype[nd] == MATL_nd || cm->ndtype[nd] == MATP_nd || cm->ndtype[nd] == MATR_nd);
      v = cm->nodemap[nd];
      if(do_trunc) cp9b->Jvalid[v] = TRUE;
      /* we can do a local begin into and local end out of v */
      ESL_DASSERT1((NOT_IMPOSSIBLE(cm->beginsc[v])));
      ESL_DASSERT1((NOT_IMPOSSIBLE(cm->endsc[v])));
      assert(NOT_IMPOSSIBLE(cm->beginsc[v]));
      assert(NOT_IMPOSSIBLE(cm->endsc[v]));
      if(!doing_search) { /* we need to be able to account for the full sequence */
	if(imin[v] == -1) { /* v is unreachable, make it reachable only for emitting the full seq */
	  imin[v] = imax[v] = i0;
	  jmin[v] = jmax[v] = j0;
	}
	else { /* v is reachable, expand it's band so it can emit the full seq */
	  imin[v] = ESL_MIN(imin[v], i0);
	  imax[v] = ESL_MAX(imax[v], i0);
	  jmin[v] = ESL_MIN(jmin[v], j0);
	  jmax[v] = ESL_MAX(jmax[v], j0);
	}
      }
      else { /* doing search, do not need to account for full target sequence, make it so we can reach v for some i and j (this will guarantee >= 1 valid parse) */
	if(imin[v] == -1) { /* v is unreachable */
	  imin[v] = imin[0];
	  imax[v] = imax[0];
	  jmin[v] = jmin[0];
	  jmax[v] = jmax[0];
	}
	else { /* v is reachable, make sure it's reachable from the ROOT_S state, expand the ROOT_S band */
	  imin[0] = ESL_MIN(imin[0], imin[v]);
	  imax[0] = ESL_MAX(imax[0], imax[v]);
	  jmin[0] = ESL_MIN(jmin[0], jmin[v]);
	  jmax[0] = ESL_MAX(jmax[0], jmax[v]);
	}
      }
    }
  }
  /* end of brutal hack */

  /* Alignment-mode top-down j reachability (brief 26_0821-103). When
   * aligning, ROOT_S spans exactly i0..j0, and every local or truncated
   * begin enters its state with j = j0 (alpha[v][L][L]), so the smallest j
   * at which state v can lie on a parse is bounded by its parents':
   *   jlo[v] >= min over parents p of (jlo[p] - StateRightDelta(p)),
   * and an IR state's self-loop can walk j down to its own band minimum.
   * (In L mode right emitters and IR states don't emit, which only makes
   * the true bound tighter, so this one stays conservative.) Cells with
   * j < jlo[v] cannot be on any parse rooted at (ROOT_S, j0); dropping them
   * changes no alignment. It matters for single-chain left-emitting models
   * (genome-scale VADR models), where every state shares the parse's end
   * j: there the marginal (Lmarg) window or the END band used to give all
   * states a j-band thousands wide when a target runs far past the model's
   * 3' end, even when ROOT_IR is unreachable and j0 is the only real end. */
  if(! doing_search) {
    int *jlo = NULL;
    int  p, lo;
    ESL_ALLOC(jlo, sizeof(int) * cm->M);
    for(v = 0; v < cm->M; v++) {
      if(jmin[v] == -1) { jlo[v] = INT_MAX; continue; }
      if(v == 0) { lo = j0; }
      else if(cm->stid[v] == BEGL_S) { lo = jmin[v]; } /* BEGL_S's j ranges over its BIF's i..j: no bound */
      else {
        lo = INT_MAX;
        /* a local or truncated begin enters v spanning the whole target: j = j0 */
        if((cm->flags & CMH_LOCAL_BEGIN) || do_trunc) lo = j0;
        for(p = cm->plast[v]; p > cm->plast[v] - cm->pnum[v]; p--) {
          if(p == v) continue;
          if(jlo[p] == INT_MAX) continue;
          lo = ESL_MIN(lo, jlo[p] - StateRightDelta(cm->sttype[p]));
        }
        if(lo == INT_MAX) lo = jmin[v];                       /* no reachable parent seen: leave untouched */
        if(cm->sttype[v] == IR_st) {                          /* self-loop walks j down */
          /* --mxsize fallback: in L mode an IR state is a pass-through (no
           * emission, no self-loop; cm_dpalign_trunc.c), so the Lmarg
           * widening of an IR band only feeds J/R-mode cells the posterior
           * gave no mass; let IR lower j only within its pre-Lmarg band. */
          if(jmin_preL != NULL) { if(jmin_preL[v] != -1) lo = ESL_MIN(lo, jmin_preL[v]); }
          else                  lo = ESL_MIN(lo, jmin[v]);
        }
      }
      jlo[v] = ESL_MAX(jmin[v], lo);
      if(jlo[v] > jmin[v]) {
        if(jlo[v] > jmax[v]) { /* unreachable */
          imin[v] = jmin[v] = -1;
          imax[v] = jmax[v] = -2;
          jlo[v]  = INT_MAX;
        }
        else {
          jmin[v] = jlo[v];
          if(cm->sttype[v] == E_st) { /* E emits d = 0: keep i = j+1 consistent */
            imin[v] = ESL_MAX(imin[v], jmin[v]+1);
            if(imin[v] > imax[v]) { imin[v] = jmin[v] = -1; imax[v] = jmax[v] = -2; jlo[v] = INT_MAX; }
          }
        }
      }
    }
    free(jlo);
  }
  if(jmin_preL != NULL) { free(jmin_preL); jmin_preL = NULL; }

#if eslDEBUGLEVEL >= 3
  /* check for valid CM parse, there should be one, unless do_trunc is true, then we may not... */
  if((status = CMBandsCheckValidParse(cm, cp9b, errbuf, i0, j0, doing_search)) != eslOK) { 
    if(do_trunc) { 
      printf("No valid parse found in cp9_HMM2ijBands()");
      /* but don't fail, and don't return !eslOK status */
    }
    else { 
      cm_Fail("in cp9_HMM2ijBands() no valid parse and do_trunc is 0");
    }
  }
#endif

  esl_stack_Destroy(nd_pda);
  esl_stack_Destroy(lpos_pda);
  free(r_mn);
  free(r_mx);
  free(r_dn);
  free(r_dx);
  free(r_in);
  free(r_ix);
  free(r_nn_i);
  free(r_nx_i);
  free(r_nn_j);
  free(r_nx_j);

  return eslOK;

 ERROR:
  ESL_FAIL(status, errbuf, "Memory allocation error.\n");
}

/* Function: cp9_EndHullRetryBands()
 * Incept:   EPN, Mon Oct  5 2026 (w/Claude)
 *
 * Purpose:  The --mxsize fallback (brief 26_0821-103) for the
 *           CP9->CM end-band hull. Called by the alignment driver only when
 *           no engine fits --mxsize with the bands in <cp9b>, i.e. only
 *           where the alignment would otherwise abort. Re-derives the CM
 *           bands from the HMM bands already in <cp9b>, withdrawing the
 *           ROOT_IR route that band widenings (not the posterior) created:
 *
 *           !do_trunc, local: if the dead-node widening gave the last
 *           node's insert (ROOT_IR's source) a band with no posterior
 *           evidence, unset it.
 *           do_trunc, glocal: let ROOT_IR lower j only within its pre-Lmarg
 *           (posterior) band (see cp9_HMM2ijBands()).
 *
 *           Not used in local truncated mode: there the CP9 puts a 3' flank
 *           in EL and cannot see the CM's R-mode ROOT_IR flank parse.
 *
 * Args:     cm          - the model
 *           errbuf      - for error messages
 *           cp9b        - bands, already derived for this target
 *           L           - target length
 *           pass_idx    - pipeline pass the bands were derived for (selects the
 *                         CP9 HMM and whether truncation is allowed)
 *           ret_changed - RETURN: TRUE if a fallback applied and bands were
 *                         re-derived; FALSE if none applies (bands untouched)
 *
 * Returns:  eslOK on success; error status from band derivation otherwise.
 */
int
cp9_EndHullRetryBands(CM_t *cm, char *errbuf, CP9Bands_t *cp9b, int L, int pass_idx, int *ret_changed)
{
  int status;
  int do_trunc = cm_pli_PassAllowsTruncation(pass_idx);
  CP9_t *cp9;
  int hmm_M = cp9b->hmm_M;
  int v, jp, njp, found;

  *ret_changed = FALSE;
  if(! do_trunc) {
    if(! (cm->flags & CMH_LOCAL_BEGIN) || ! cp9b->im_widened) return eslOK;
    cp9b->pn_min_i[hmm_M] = cp9b->pn_max_i[hmm_M] = -1;
    cp9b->im_widened = FALSE;
  }
  else {
    if(cm->flags & CMH_LOCAL_END) return eslOK;
  }

  switch(pass_idx) {
  case PLI_PASS_5P_ONLY_FORCE:   cp9 = cm->Rcp9; break;
  case PLI_PASS_3P_ONLY_FORCE:   cp9 = cm->Lcp9; break;
  case PLI_PASS_5P_AND_3P_FORCE: cp9 = cm->Tcp9; break;
  case PLI_PASS_5P_AND_3P_ANY:   cp9 = cm->Tcp9; break;
  default:                       cp9 = cm->cp9;  break;
  }

  cp9b->endhull_retry = TRUE;
  status = cp9_HMM2ijBands(cm, errbuf, cp9, cp9b, cm->cp9map, 1, L, FALSE, do_trunc, 0);
  cp9b->endhull_retry = FALSE;
  if(status != eslOK) return status;
  if((status = cp9_GrowHDBands(cp9b, errbuf)) != eslOK) return status;
  ij2d_bands(cm, cp9b, do_trunc, 0);

  /* same Jvalid veto as the band finishers apply in glocal truncated mode */
  if(do_trunc && (! (cm->flags & CMH_LOCAL_BEGIN))) {
    for(v = 0; v < cp9b->cm_M; v++) {
      if(! cp9b->Jvalid[v]) continue;
      njp = cp9b->jmax[v] - cp9b->jmin[v] + 1;
      found = FALSE;
      for(jp = 0; jp < njp; jp++) {
        if(hd_min(cp9b, v, jp) <= hd_max(cp9b, v, jp)) { found = TRUE; break; }
      }
      if(! found) cp9b->Jvalid[v] = FALSE;
    }
  }
  *ret_changed = TRUE;
  return eslOK;
}

/* Function: HMMBandsEnforceValidParse()
 * Incept:   EPN, Fri Feb  1 16:46:50 2008
 * 
 * Purpose:  Given bands on HMM states for a target sequence, 
 *           check for a valid HMM parse within those bands.
 *           If no valid parse exists, expand the bands such that
 *           one does exist, in a greedy manner. 
 *
 *           Bands are expanded using the HMMBandsFixUnreachable()
 *           function. These take a node that is unreachable
 *           and modify bands on current node and nearby nodes 
 *           to make it reachable. This is awful hack number 1.
 *           (see HMMBandsFixUnreachable() for details.
 *           Note: the technique used for expanding the bands was
 *           selected for it's relative simplicity. It does not
 *           expand the bands in any smart way that is aware of
 *           probability mass or score of the newly possible parses
 *           during the band expansion. You could try to do that,
 *           but it's not likely to be worth it, when the default
 *           bands before expansion do not allow a single parse, 
 *           the real solution is to lower tau, the tail loss parameter
 *           used during band calculation. This function is really
 *           only nec so the HMM banding technique is robust to 
 *           high values of tau, higher than any reasonable application
 *           should use.          
 *
 *           Awful hack #2 occurs when two different transitions to the
 *           same state imply reachable bands that have a 'gap' in the 
 *           middle. For example if node D_3 can reach node M_4 with
 *           i = 3 or 4, and node M_3 can reach node M_4 with i equal
 *           to 6 or 7. This means that node M_4 cannot be reached for
 *           i == 5, but this implementation is much easier if we can
 *           just set the reachable band for M_4 to 3..7. So, that's
 *           what we do, and we doctor the band of I_3 so that M_4 *can*
 *           be reached for i == 5. This is done in HMMBandsFillGap().
 *           See that function for details. This hack is only performed
 *           for models NOT in local mode. If we are in local mode,
 *           this 'gap' situation comes up much more often, but when 
 *           we're in local mode, we can use an EL state in the CM
 *           to basically always get a valid parse, so we're not
 *           so worried about enforcing a valid parse and we skip
 *           this hack.
 *
 * Args:     cp9          - the HMM the bands were derived from
 *           cp9b         - the CP9 bands object
 *           cp9map       - map from CM to cp9 
 *           errbuf       - for error messages
 *           i0           - first residue of sequence we're using bands for 
 *           j0           - final residue of sequence we're using bands for 
 *           doing_search - TRUE if we're going to use these HMM bands for search, not alignment
 *           ret_r_mn;    - RETURN: [0..k..hmm_M] minimal residue position for which we can reach M_k (match state of node k) 
 *           ret_r_mx;    - RETURN: [0..k..hmm_M] maximal residue position for which we can reach M_k (match state of node k) 
 *           ret_r_in;    - RETURN: [0..k..hmm_M] minimal residue position for which we can reach I_k (insert state of node k) 
 *           ret_r_ix;    - RETURN: [0..k..hmm_M] maximal residue position for which we can reach I_k (insert state of node k) 
 *           ret_r_dn;    - RETURN: [0..k..hmm_M] minimal residue position for which we can reach D_k (delete state of node k) 
 *           ret_r_dx;    - RETURN: [0..k..hmm_M] maximal residue position for which we can reach D_k (delete state of node k) 
 *           ret_r_nn_i;  - RETURN  [0..k..hmm_M] minimal residue position for which we can reach node k (any of M_k, I_k, D_k)
 *           ret_r_nx_j;  - RETURN  [0..k..hmm_M] minimal residue position for which we can reach node k (any of M_k, I_k, D_k)
 *           ret_r_nn_j;  - RETURN  [0..k..hmm_M] minimal residue position for which we can reach node k (any of M_k, I_k, D_k)
 *                          (see notes in cp9_HMM2ijBands() to see diff between ret_r_n{n,x}_i and ret_r_n{n,x}_j
 *
 * Returns:  eslOK on success
 *           eslEINCONCEIVABLE if we can't expand the bands to make a valid parse (shouldn't happen)
 *           eslEMEM if a memory allocation error occurs
 */
int
HMMBandsEnforceValidParse(CP9_t *cp9, CP9Bands_t *cp9b, CP9Map_t *cp9map, char *errbuf, int i0, int j0, int doing_search,
			  int **ret_r_mn, int **ret_r_mx, int **ret_r_in,  int **ret_r_ix, int **ret_r_dn, int **ret_r_dx,
			  int **ret_r_nn_i, int **ret_r_nx_i, int **ret_r_nn_j, int **ret_r_nx_j)
{
  int status;
  /* r_* arrays, these are the bands on 'reachable' residues for each HMM state as we move 
   * from left to right through the HMM. 
   * For example, r_mn[k] = 3, r_mx[k] = 5, means that for all possible HMM parses within the bands
   * in the cp9b pn_* arrays that reach the match state of node k, the residue emitted by that match 
   * must be either 3, 4, or 5.
   */
  int *r_mn;   /* [0..k..hmm_M] minimal residue position for which we can reach M_k (match state of node k) */
  int *r_mx;   /* [0..k..hmm_M] maximal residue position for which we can reach M_k */
  int *r_in;   /* [0..k..hmm_M] minimal residue position for which we can reach I_k (insert state of node k) */
  int *r_ix;   /* [0..k..hmm_M] maximal residue position for which we can reach I_k */
  int *r_dn;   /* [0..k..hmm_M] minimal residue position for which we can reach D_k (delete state of node k) */
  int *r_dx;   /* [0..k..hmm_M] maximal residue position for which we can reach D_k */
  int r_begn;  /*  minimal first residue position for which we can exit the BEGIN state */
  int r_begx;  /*  minimal first residue position for which we can exit the BEGIN state */
  int r_endn;  /*  minimal final residue position for which we can reach the END state */
  int r_endx;  /*  maximal final residue position for which we can reach the END state */
  int *r_nn_i; /* [0..k..hmm_M] minimal residue position for which we can reach node k (any of M_k, I_k, D_k) */
  int *r_nx_i; /* [0..k..hmm_M] maximal residue position for which we can reach node k (any of M_k, I_k, D_k) */
  int *r_nn_j; /* [0..k..hmm_M] minimal residue position for which we can reach node k (any of M_k, I_k, D_k) */
  int *r_nx_j; /* [0..k..hmm_M] maximal residue position for which we can reach node k (any of M_k, I_k, D_k) */
  /* r_nn_i and r_nx_i are used when setting i bands, and r_nn_j and r_nx_j are used when setting j bands .
   * The values can differ because of an off-by-one issue with the non-emitting (delete and M_0) states of the HMM:  
   * pn_min_d[k] = i, means posn i was last residue emitted prior to entering node k's delete state. However, for a CM,
   * if a delete states sub-parsetree is bounded by i' and j', this means positions i' and j' HAVE YET TO BE EMITTED.
   * For i states this means we have to add 1 to the delete band positions, but for j states we do not, the off-by-one
   * is taken care of because the HMM is moving left to right, while j positions move right to left (confusing as hell,
   * bad explanation, i know... write out an example, it's the only way to get it). 
   */
  int *r_nn_hmm;   /* [0..k..hmm_M] min reachable position i in HMM node k from the HMM's perspective */
  int *r_nx_hmm;   /* [0..k..hmm_M] max reachable position i in HMM node k from the HMM's perspective  */
  int *was_unr;    /* [0..k..hmm_M] TRUE if node k was unreachable, then we expanded bands, now it should be reachable */
  int *filled_gap; /* [0..k..hmm_M] TRUE if we filled a gap in the reachable bands for node k */
  int  just_filled_gap; /* TRUE if we filled a gap for the current node */
  int  hmm_M = cp9b->hmm_M; /* number of nodes in the model */
  int  k, kp;      /* node counters */
  int  n;          /* a temporary minimum residue position */
  int  x;          /* a temporary maximum residue position */
  int  c;          /* counter */
  int sd;          /* state delta, number of emissions for each state */
  int local_begins_ends_on; /* TRUE if HMM has local begins (M_0(B) -> M_k for k = 1..M and local ends (M_k -> E) for k = 1..M-1 */
  /*int j0_is_reachable = FALSE; */ /* TRUE if we can reach j0 for some node */
  /* ptrs to cp9b data, for convenience */
  int *pn_min_m;      /* pn_min_m[k] = first position in HMM band for match state of HMM node k */
  int *pn_max_m;      /* pn_max_m[k] = final position in HMM band for match state of HMM node k */
  int *pn_min_i;      /* pn_min_i[k] = first position in HMM band for insert state of HMM node k */
  int *pn_max_i;      /* pn_max_i[k] = final position in HMM band for insert state of HMM node k */
  int *pn_min_d;      /* pn_min_d[k] = first position in HMM band for delete state of HMM node k */
  int *pn_max_d;      /* pn_max_d[k] = final position in HMM band for delete state of HMM node k */

  if((cp9->flags & CPLAN9_LOCAL_BEGIN) && (! (cp9->flags & CPLAN9_LOCAL_END))) ESL_FAIL(eslEINCOMPAT, errbuf, "HMMBandsEnforceValidParse(), HMM has local begins ON but local ends OFF. Both must be on, or both must be off.");
  local_begins_ends_on = ((cp9->flags & CPLAN9_LOCAL_BEGIN) && (cp9->flags & CPLAN9_LOCAL_END)) ? TRUE : FALSE;
  
  pn_min_m = cp9b->pn_min_m;
  pn_max_m = cp9b->pn_max_m;
  pn_min_i = cp9b->pn_min_i;
  pn_max_i = cp9b->pn_max_i;
  pn_min_d = cp9b->pn_min_d;
  pn_max_d = cp9b->pn_max_d;

  /* For alignment, M_0's band must start at i0-1, the residue before
   * the first. This was an assert(); with asserts compiled out, bands
   * that broke it gave a silently wrong alignment (brief 26_0821-196).
   * Checked before the allocations below, so no cleanup is needed. */
  if(! doing_search && pn_min_m[0] != (i0-1))
    ESL_FAIL(eslEINCONCEIVABLE, errbuf, "invalid HMM bands (state 0 band starts at %d, not %d); a bug, please report it. --nonbanded avoids HMM bands", pn_min_m[0], i0-1);

  /* allocate and initialize */
  ESL_ALLOC(r_mn, sizeof(int) * (hmm_M+1));
  ESL_ALLOC(r_mx, sizeof(int) * (hmm_M+1));
  ESL_ALLOC(r_in, sizeof(int) * (hmm_M+1));
  ESL_ALLOC(r_ix, sizeof(int) * (hmm_M+1));
  ESL_ALLOC(r_dn, sizeof(int) * (hmm_M+1));
  ESL_ALLOC(r_dx, sizeof(int) * (hmm_M+1));
  ESL_ALLOC(r_nn_i, sizeof(int) * (hmm_M+1));
  ESL_ALLOC(r_nx_i, sizeof(int) * (hmm_M+1));
  ESL_ALLOC(r_nn_j, sizeof(int) * (hmm_M+1));
  ESL_ALLOC(r_nx_j, sizeof(int) * (hmm_M+1));
  ESL_ALLOC(r_nn_hmm, sizeof(int) * (hmm_M+1));
  ESL_ALLOC(r_nx_hmm, sizeof(int) * (hmm_M+1));

  for(k = 0; k <= hmm_M; k++) { 
    r_mn[k] = r_in[k] = r_dn[k] = r_nn_i[k] = r_nn_j[k] = r_nn_hmm[k] = INT_MAX;
    r_mx[k] = r_ix[k] = r_dx[k] = r_nx_i[k] = r_nx_j[k] = r_nx_hmm[k] = INT_MIN;
  }
  r_begn = INT_MAX;
  r_begx = INT_MIN;
  r_endn = INT_MAX;
  r_endx = INT_MIN;

  ESL_ALLOC(was_unr,    sizeof(int) * (hmm_M+1));
  ESL_ALLOC(filled_gap, sizeof(int) * (hmm_M+1));
  esl_vec_ISet(was_unr,    (hmm_M+1), FALSE);
  esl_vec_ISet(filled_gap, (hmm_M+1), FALSE);

  /* Note on comment nomenclature: 
   * M_k: match  state of node k
   * I_k: insert state of node k
   * D_k: detele state of node k
   */

  if(pn_min_m[0] != -1) { 
    r_mn[0] = pn_min_m[0]; /* initialize min reachable residue for M_0 as pn_min_m[0] */
    r_mx[0] = pn_max_m[0]; /* initialize min reachable residue for M_0 as pn_max_m[0] */
  }

  /* The main loop: for each node, for each state, determine which residues are reachable given
   * the reachable residues for the states in the previous node and current node.
   * The order is important: first we account for all transitions to the insert state of the same 
   * node, as the reachable band on the insert will affect later transitions. 
   * Then we do all transitions to the match of the next node, and finally to the delete of the
   * next node.
   */ 
  for(k = 0; k <= hmm_M; k++) { 
    if(pn_min_m[k] == -1) ESL_DASSERT1((pn_max_m[k] == -1));
    if(pn_min_i[k] == -1) ESL_DASSERT1((pn_max_i[k] == -1));
    if(pn_min_d[k] == -1) ESL_DASSERT1((pn_max_d[k] == -1));
    just_filled_gap = FALSE;

    /* transitions to insert of node k (I_k) */
    if(r_mn[k] <= r_mx[k]) { /* M_k is reachable */
      /* M_k->I_k transition */
      if(pn_min_i[k] != -1) { 
	n = r_mn[k]+1;
	x = r_mx[k]+1;
	if((ESL_MIN(x, pn_max_i[k]) - ESL_MAX(n, pn_min_i[k])) >= 0) { /* TRUE if n..x overlaps with pn_min_i[k]..pn_max_i[k] by at least 1 residue */
	  n = ESL_MAX(n, pn_min_i[k]); /* n can't be less than pn_min_i[k] */
	  n = ESL_MIN(n, pn_max_i[k]); /* n can't be more than pn_max_i[k] */
	  x = ESL_MIN(x, pn_max_i[k]); /* x can't be more than pn_max_i[k] */
	  /* no need to check if we need to fill a gap, not an issue for inserts which can self-transit and fill their own gaps */
	  r_in[k] = ESL_MIN(r_in[k], n);
	  r_ix[k] = ESL_MAX(r_ix[k], x);
	  ESL_DASSERT1((r_in[k] <= r_ix[k])); 
	}
      }
    }
    if(r_dn[k] <= r_dx[k]) { 
      /* D_k->I_k transition */
      if(pn_min_i[k] != -1) { 
	n = r_dn[k]+1;
	x = r_dx[k]+1;
	if((ESL_MIN(x, pn_max_i[k]) - ESL_MAX(n, pn_min_i[k])) >= 0) { /* TRUE if n..x overlaps with pn_min_i[k]..pn_max_i[k] by at least 1 residue */
	  n = ESL_MAX(n, pn_min_i[k]); /* n can't be less than pn_min_i[k] */
	  n = ESL_MIN(n, pn_max_i[k]); /* n can't be more than pn_max_i[k] */
	  x = ESL_MIN(x, pn_max_i[k]); /* x can't be more than pn_max_i[k] */
	  /* no need to check if we need to fill a gap, not an issue for inserts which can self-transit and fill their own gaps */
	  r_in[k] = ESL_MIN(r_in[k], n);
	  r_ix[k] = ESL_MAX(r_ix[k], x);
	  ESL_DASSERT1((r_in[k] <= r_ix[k]));
	}
      }
    }
    if(r_in[k] <= r_ix[k]) { 
      /* I_k -> I_k transition */
      ESL_DASSERT1((r_ix[k] <= pn_max_i[k]));
      /* I_k->I_k   transition (first b/c self transitions are possible) */
      if(pn_min_i[k] != -1) { /* special case, self emitter, if we can enter this INSERT state, for any valid residue, we can emit residues until we reach pn_max_i[k] */
	if(r_in[k] <= pn_max_i[k]) { /* we can reach this insert for i == r_in[k], then emit until pn_max_i[k] */
	  r_ix[k] = pn_max_i[k];
	}
	else { 
	  r_in[k] = INT_MAX;
	  r_ix[k] = INT_MIN;
	}
      }
    }
    /* done with transitions to I_k */

    /* transitions to match of node k+1 (M_k+1) */
    if(k < hmm_M) { /* state M_M+1 is special, it's the END state, we deal with that below */
      if(r_mn[k] <= r_mx[k]) {
	/* M_k->M_k+1 transition */
	if(pn_min_m[k+1] != -1) { 
	  n = r_mn[k]+1;
	  x = r_mx[k]+1;
	  if((ESL_MIN(x, pn_max_m[k+1]) - ESL_MAX(n, pn_min_m[k+1])) >= 0) { /* TRUE if n..x overlaps with pn_min_m[k+1]..pn_max_m[k+1] by at least 1 residue */
	    n = ESL_MAX(n, pn_min_m[k+1]); /* n can't be less than pn_min_m[k+1] */
	    n = ESL_MIN(n, pn_max_m[k+1]); /* n can't be more than pn_max_m[k+1] */
	    x = ESL_MIN(x, pn_max_m[k+1]); /* x can't be more than pn_max_m[k+1] */
	    if(r_mn[k+1] != INT_MAX) { 
	      if(!local_begins_ends_on && ESL_MIN(x, r_mx[k+1]) - ESL_MAX(n, r_mn[k+1]) < -1) { 
		/* there's a 'gap' of >= 1 residue between n..x and r_mn[k+1].._r_mx[k+1], fill the gap by expanding band of I_k */
		if((status = HMMBandsFillGap(cp9b, errbuf, k, n, x, r_mn[k+1], r_mx[k+1], r_mn[k-1], r_dn[k-1])) != eslOK) return status;
		just_filled_gap = TRUE;
	      }
	    }
	    r_mn[k+1] = ESL_MIN(r_mn[k+1], n);
	    r_mx[k+1] = ESL_MAX(r_mx[k+1], x);
	    ESL_DASSERT1((r_mn[k+1] <= r_mx[k+1]));
	  }
	}
      }
      /* D_k->M_k+1 transition */
      if(r_dn[k] <= r_dx[k]) { 
	if(pn_min_m[k+1] != -1) { 
	  n = r_dn[k]+1;
	  x = r_dx[k]+1;
	  if((ESL_MIN(x, pn_max_m[k+1]) - ESL_MAX(n, pn_min_m[k+1])) >= 0) { /* TRUE if n..x overlaps with pn_min_m[k+1]..pn_max_m[k+1] by at least 1 residue */
	    n = ESL_MAX(n, pn_min_m[k+1]); /* n can't be less than pn_min_m[k+1] */
	    n = ESL_MIN(n, pn_max_m[k+1]); /* n can't be more than pn_max_m[k+1] */
	    x = ESL_MIN(x, pn_max_m[k+1]); /* x can't be more than pn_max_m[k+1] */
	    if(r_mn[k+1] != INT_MAX) { 
	      if(!local_begins_ends_on && ESL_MIN(x, r_mx[k+1]) - ESL_MAX(n, r_mn[k+1]) < -1) { 
		/* there's a 'gap' of >= 1 residue between n..x and r_mn[k+1].._r_mx[k+1], fill the gap by expanding band of I_k */
		ESL_DASSERT1((k != 0));
		if((status = HMMBandsFillGap(cp9b, errbuf, k, n, x, r_mn[k+1], r_mx[k+1], r_mn[k-1], r_dn[k-1])) != eslOK) return status;
		just_filled_gap = TRUE;
	      }
	    }
	    r_mn[k+1] = ESL_MIN(r_mn[k+1], n);
	    r_mx[k+1] = ESL_MAX(r_mx[k+1], x);
	    ESL_DASSERT1((r_mn[k+1] <= r_mx[k+1]));
	  }
	}
      }
      /* I_k->M_k+1transition */
      if(r_in[k] <= r_ix[k]) { 
	if(pn_min_m[k+1] != -1) { 
	  n = r_in[k]+1;
	  x = r_ix[k]+1;
	  if((ESL_MIN(x, pn_max_m[k+1]) - ESL_MAX(n, pn_min_m[k+1])) >= 0) { /* TRUE if n..x overlaps with pn_min_m[k+1]..pn_max_m[k+1] by at least 1 residue */
	    n = ESL_MAX(n, pn_min_m[k+1]); /* n can't be less than pn_min_m[k+1] */
	    n = ESL_MIN(n, pn_max_m[k+1]); /* n can't be more than pn_max_m[k+1] */
	    x = ESL_MIN(x, pn_max_m[k+1]); /* x can't be more than pn_max_m[k+1] */
	    if(!local_begins_ends_on && ESL_MIN(x, r_mx[k+1]) - ESL_MAX(n, r_mn[k+1]) < -1) { 
	      /* there's a 'gap' of >= 1 residue between n..x and r_mn[k+1].._r_mx[k+1], fill the gap by expanding band of I_k */
	      ESL_DASSERT1((k != 0));
	      if((status = HMMBandsFillGap(cp9b, errbuf, k, n, x, r_mn[k+1], r_mx[k+1], r_mn[k-1], r_dn[k-1])) != eslOK) return status;
	      just_filled_gap = TRUE;
	    }
	    r_mn[k+1] = ESL_MIN(r_mn[k+1], n);
	    r_mx[k+1] = ESL_MAX(r_mx[k+1], x);
	    ESL_DASSERT1((r_mn[k+1] <= r_mx[k+1]));
	  }
	}
      }
      /* EL_kp->M_k+1 transition, we could have come from 1 or more EL states */
      if(cp9->flags & CPLAN9_EL) { 
	if(pn_min_m[k+1] != -1) { 
	  for(c = 0; c < cp9->el_from_ct[k+1]; c++) { /* el_from_ct[k+1] holds # ELs that can go to k+1 */
	    kp = cp9->el_from_idx[k+1][c];
	    if(r_mn[kp] <= r_mx[kp]) { 
	      n = r_mn[kp]; /* EL's can emit 0 or more residues */
	      x = j0;       /* EL's can emit 0 or more residues */
	      if((ESL_MIN(x, pn_max_m[k+1]) - ESL_MAX(n, pn_min_m[k+1])) >= 0) { /* TRUE if n..x overlaps with pn_min_m[k+1]..pn_max_m[k+1] by at least 1 residue */
		n = ESL_MAX(n, pn_min_m[k+1]); /* n can't be less than pn_min_m[k+1] */
		n = ESL_MIN(n, pn_max_m[k+1]); /* n can't be more than pn_max_m[k+1] */
		x = ESL_MIN(x, pn_max_m[k+1]); /* x can't be more than pn_max_m[k+1] */
		if(r_mn[k+1] != INT_MAX) { 
		  if(!local_begins_ends_on && ESL_MIN(x, r_mx[k+1]) - ESL_MAX(n, r_mn[k+1]) < -1) { 
		    /* there's a 'gap' of >= 1 residue between n..x and r_mn[k+1].._r_mx[k+1], fill the gap by expanding band of I_k */
		    ESL_DASSERT1((k != 0));
		    if((status = HMMBandsFillGap(cp9b, errbuf, k, n, x, r_mn[k+1], r_mx[k+1], r_mn[k-1], r_dn[k-1])) != eslOK) return status;
		    just_filled_gap = TRUE;
		  }
		}
		r_mn[k+1] = ESL_MIN(r_mn[k+1], n);
		r_mx[k+1] = ESL_MAX(r_mx[k+1], x);
		ESL_DASSERT1((r_mn[k+1] <= r_mx[k+1]));
	      }
	    }
	  }
	}
      }
      /* Begin ->M_k+1 transition, if local begins are on, we could go B->M_k+1, this is always true if M_k+1 is reachbale and (doing_search),
       * if we're doing alignment this is true only if the first residue is within the band on M_k+1 
       */
      if(local_begins_ends_on) { 
	if(pn_min_m[k+1] != -1) { 
	  if(doing_search) { 
	    n = pn_min_m[k+1]; 
	    x = pn_max_m[k+1]; 
	    r_mn[k+1] = ESL_MIN(r_mn[k+1], n);
	    r_mx[k+1] = ESL_MAX(r_mx[k+1], x);
	  }
	  else { /* doing alignment, we can only do a local begin into M_k+1 if the first residue is within it's band */
	    if(pn_min_m[k+1] == r_mn[0]+1) { 
	      r_mn[k+1] = ESL_MIN(r_mn[k+1], r_mn[0]+1); 
	      r_mx[k+1] = ESL_MAX(r_mx[k+1], r_mn[0]+1); /* not a typo, r_mx[0] == r_mn[0] (it's the begin state) */
	    }
	  }
	}
      }
    } /* end of if(k < hmm_M) */
    /* transitions to END state */
    if(k == hmm_M || local_begins_ends_on) { /* handle transitions from M_k to END */
      if(r_mn[k] <= r_mx[k] && cp9->esc[k] != -INFTY) { /* if M_k is reachable and we're allowed to transit to E */
	/* M_k->E transition */
	n = r_mn[k];
	x = r_mx[k];
	/* note: we don't have to worry about filling gaps here (that is if gap of >= 1 residue between [n..x] and [r_endn..r_endx]
	 *       because end state is last state we care about, if we can reach it for residue in n..x or r_endn..r_endx, set band to 
	 *       include all those residues (min(n, r_end_n)..max(x, r_endx)) is harmless, a CM parse WILL exist for some residue in that range
	 *       and the CM will be able to find it */
	r_endn = ESL_MIN(r_endn, n);
	r_endx = ESL_MAX(r_endx, x);
	/*////printf("0 r_endn,x: %d..%d (k: %d) \n", r_endn, r_endx, k);*/
	ESL_DASSERT1((r_endn <= r_endx));
      }
    }
    if(k == hmm_M) { /* if we're at the last node, we could also get to END from D_k, or I_k */
      if(r_dn[k] <= r_dx[k] && cp9->tsc[CTDM][k] != -INFTY) { /* if D_k is reachable and we're allowed to transit to E */
	/* D_M->E transition */
	n = r_dn[k];
	x = r_dx[k];
	/* note: we don't have to worry about filling gaps here (see more verbose comment above for M_k->E transition) */
	r_endn = ESL_MIN(r_endn, n);
	r_endx = ESL_MAX(r_endx, x);
	/*////printf("1 r_endn,x: %d..%d\n", r_endn, r_endx);*/
	ESL_DASSERT1((r_endn <= r_endx));
      }
      if(r_in[k] <= r_ix[k] && cp9->tsc[CTIM][k] != -INFTY) { /* if I_k is reachable and we're allowed to transit to E */
	/* I_M->E transition */
	n = r_in[k];
	x = r_in[k];
	/* note: we don't have to worry about filling gaps here (see more verbose comment above for M_k->E transition) */
	r_endn = ESL_MIN(r_endn, n);
	r_endx = ESL_MAX(r_endx, x);
	/*////printf("2 r_endn,x: %d..%d\n", r_endn, r_endx);*/
	ESL_DASSERT1((r_endn <= r_endx));
      }
      /* finally, deal with the possibility that we go to E from an EL state */
      if(cp9->flags & CMH_LOCAL_END) { 
	for(c = 0; c < cp9->el_from_ct[k+1]; c++) { /* el_from_ct[k+1] holds # ELs that can go to k+1 */
	  kp = cp9->el_from_idx[k+1][c];
	  if(r_mn[kp] <= r_mx[kp]) { 
	    n = r_mn[kp]; /* EL's can emit 0 or more residues */
	    x = j0; 
	    r_endn = ESL_MIN(r_endn, n);
	    r_endx = ESL_MAX(r_endx, x);
	    /*////printf("3 c: %d..%d r_endn: %d\n", c, r_endn, r_endx);*/
	    ESL_DASSERT1((r_endn <= r_endx));
	  }
	}
      }
    } /* end of if k == hmm_M, done with transitions to match of node k+1 */

    /* transitions to delete of node k+1 (D_k+1)*/
    if(k < hmm_M) { 
      /* M_k -> D_k+1 transition */
      if(r_mn[k] <= r_mx[k]) { 
	if(pn_min_d[k+1] != -1) { 
	  n = r_mn[k];
	  x = r_mx[k];
	  if((ESL_MIN(x, pn_max_d[k+1]) - ESL_MAX(n, pn_min_d[k+1])) >= 0) { /* TRUE if n..x overlaps with pn_min_d[k+1]..pn_max_d[k+1] by at least 1 residue */
	    n = ESL_MAX(n, pn_min_d[k+1]); /* n can't be less than pn_min_d[k+1] */
	    n = ESL_MIN(n, pn_max_d[k+1]); /* n can't be more than pn_max_d[k+1] */
	    x = ESL_MIN(x, pn_max_d[k+1]); /* x can't be more than pn_max_d[k+1] */
	    if(r_dn[k+1] != INT_MAX) { 
	      if(!local_begins_ends_on && ESL_MIN(x, r_dx[k+1]) - ESL_MAX(n, r_dn[k+1]) < -1) { 
		/* there's a 'gap' of >= 1 residue between n..x and r_dn[k+1].._r_dx[k+1], fill the gap by expanding band of I_k */
		ESL_DASSERT1((k != 0));
		if((status = HMMBandsFillGap(cp9b, errbuf, k, n, x, r_dn[k+1], r_dx[k+1], r_mn[k-1], r_dn[k-1])) != eslOK) return status;
		just_filled_gap = TRUE;
	      }
	    }
	    r_dn[k+1] = ESL_MIN(r_dn[k+1], n);
	    r_dx[k+1] = ESL_MAX(r_dx[k+1], x);
	    ESL_DASSERT1((r_dn[k+1] <= r_dx[k+1]));
	  }
	}
      }
      /* I_k -> D_k+1 transition */
      if(r_in[k] <= r_ix[k]) { 
	/* I_k->D_k+1 transition */
	if(pn_min_d[k+1] != -1) { 
	  n = r_in[k];
	  x = r_ix[k];
	  if((ESL_MIN(x, pn_max_d[k+1]) - ESL_MAX(n, pn_min_d[k+1])) >= 0) { /* TRUE if n..x overlaps with pn_min_d[k+1]..pn_max_d[k+1] by at least 1 residue */
	    n = ESL_MAX(n, pn_min_d[k+1]); /* n can't be less than pn_min_d[k+1] */
	    n = ESL_MIN(n, pn_max_d[k+1]); /* n can't be more than pn_max_d[k+1] */
	    x = ESL_MIN(x, pn_max_d[k+1]); /* x can't be more than pn_max_d[k+1] */
	    if(r_dn[k+1] != INT_MAX) { 
	      if(!local_begins_ends_on && ESL_MIN(x, r_dx[k+1]) - ESL_MAX(n, r_dn[k+1]) < -1) { 
		/* there's a 'gap' of >= 1 residue between n..x and r_dn[k+1].._r_dx[k+1], fill the gap by expanding band of I_k */
		ESL_DASSERT1((k != 0));
		if((status = HMMBandsFillGap(cp9b, errbuf, k, n, x, r_dn[k+1], r_dx[k+1], r_mn[k-1], r_dn[k-1])) != eslOK) return status;
		just_filled_gap = TRUE;
	      }
	    }
	    r_dn[k+1] = ESL_MIN(r_dn[k+1], n);
	    r_dx[k+1] = ESL_MAX(r_dx[k+1], x);
	    ESL_DASSERT1((r_dn[k+1] <= r_dx[k+1]));
	  }
	}
      }
      /* D_k -> D_k+1 */
      if(r_dn[k] <= r_dx[k]) { 
	if(pn_min_d[k+1] != -1) { 
	  n = r_dn[k];
	  x = r_dx[k];
	  if((ESL_MIN(x, pn_max_d[k+1]) - ESL_MAX(n, pn_min_d[k+1])) >= 0) { /* TRUE if n..x overlaps with pn_min_d[k+1]..pn_max_d[k+1] by at least 1 residue */
	    n = ESL_MAX(n, pn_min_d[k+1]); /* n can't be less than pn_min_d[k+1] */
	    n = ESL_MIN(n, pn_max_d[k+1]); /* n can't be more than pn_max_d[k+1] */
	    x = ESL_MIN(x, pn_max_d[k+1]); /* x can't be more than pn_max_d[k+1] */
	    if(r_dn[k+1] != INT_MAX) { 
	      if(!local_begins_ends_on && ESL_MIN(x, r_dx[k+1]) - ESL_MAX(n, r_dn[k+1]) < -1) { /* FALSE if n..x overlaps with r_mn[k+1].._r_mx[k+1] by at least 1 residue, if FAILs we have to pick to either NOT change r_mn, r_mx, or change them to n and x */
		ESL_DASSERT1((k != 0));
		if((status = HMMBandsFillGap(cp9b, errbuf, k, n, x, r_dn[k+1], r_dx[k+1], r_mn[k-1], r_dn[k-1])) != eslOK) return status;
		just_filled_gap = TRUE;
	      }
	    }
	    r_dn[k+1] = ESL_MIN(r_dn[k+1], n);
	    r_dx[k+1] = ESL_MAX(r_dx[k+1], x);
	    ESL_DASSERT1((r_dn[k+1] <= r_dx[k+1]));
	  }
	}
      }
    }

    /* update the reachable-by-node bands, which residues can we reach this node for?
     * inside the following if's we don't have to check if r_*n[k], r_*x[k] == INT_MAX or
     * INT_MIN, b/c we only enter the ifs if r_*n[k] <= r_*x[k] 
     */
    if(r_mn[k] <= r_mx[k]) { /* M_k is reachable for i = r_mn[k]..r_mx[k] */
      r_nn_hmm[k] = ESL_MIN(r_nn_hmm[k], r_mn[k]);
      r_nx_hmm[k] = ESL_MAX(r_nx_hmm[k], r_mx[k]);

      sd = 1;
      if(k != hmm_M) { 
	r_nn_i[k+1] = ESL_MIN(r_nn_i[k+1], r_mn[k]+sd);
	r_nx_i[k+1] = ESL_MAX(r_nx_i[k+1], r_mx[k]+sd);
      }
      if(k != 0) { 
	r_nn_j[k-1] = ESL_MIN(r_nn_j[k-1], r_mn[k]-sd);
	r_nx_j[k-1] = ESL_MAX(r_nx_j[k-1], r_mx[k]-sd);
      }
      if((local_begins_ends_on && k > 0) || k == hmm_M) { /* we can go to end from M_k with i from r_mn[k]..r_mx[k] */
	if(doing_search) { 
	  r_nn_j[k] = ESL_MIN(r_nn_j[k], r_mn[k]);
	  r_nx_j[k] = ESL_MAX(r_nx_j[k], r_mx[k]);
	}
	else { /* have to emit j0 from last match state visited */
	  if(r_mx[k] == j0) { 
	    r_nn_j[k] = ESL_MIN(r_nn_j[k], j0);
	    r_nx_j[k] = ESL_MAX(r_nx_j[k], j0);
	  }
	}
      }
      if((local_begins_ends_on && k > 0) || k == 1) { /* we can go from begin to M_k with i to r_mn[k]..r_mx[k] */
	if(doing_search) { 
	  r_nn_i[k] = ESL_MIN(r_nn_i[k], r_mn[k]); 
	  r_nx_i[k] = ESL_MAX(r_nx_i[k], r_mx[k]);
	  /* superfluous */
	  r_begn = ESL_MIN(r_begn, r_mn[k]);
	  r_begx = ESL_MAX(r_begx, r_mx[k]);
	}
	else { /* have to emit i0 from first match state entered */
	  if(r_mn[k] == i0) { 
	    r_nn_i[k] = ESL_MIN(r_nn_i[k], i0);
	    r_nx_i[k] = ESL_MAX(r_nx_i[k], i0);
	  }
	}
      }
    }
    if(r_in[k] <= r_ix[k]) { /* I_k is reachable for i = r_in[k]..r_ix[k] */
      r_nn_hmm[k] = ESL_MIN(r_nn_hmm[k], r_in[k]);
      r_nx_hmm[k] = ESL_MAX(r_nx_hmm[k], r_ix[k]);

      sd = 1;
      if(k != hmm_M) { 
	r_nn_i[k+1] = ESL_MIN(r_nn_i[k+1], r_in[k]+sd);
	r_nx_i[k+1] = ESL_MAX(r_nx_i[k+1], r_ix[k]+sd);
      }
      r_nn_j[k] = ESL_MIN(r_nn_j[k], r_in[k]-sd);
      r_nx_j[k] = ESL_MAX(r_nx_j[k], r_ix[k]-sd);

      /* superfluous */
      if(k == 0) { 
	r_begn = ESL_MIN(r_begn, r_in[k]);
	r_begx = ESL_MAX(r_begx, r_ix[k]);
      }
    }
    if(r_dn[k] <= r_dx[k]) { /* D_k is reachable for i = r_dn[k]..r_dx[k] */
      r_nn_hmm[k] = ESL_MIN(r_nn_hmm[k], r_dn[k]);
      r_nx_hmm[k] = ESL_MAX(r_nx_hmm[k], r_dx[k]);

      sd = 0;
      if(k != hmm_M) { 
	r_nn_i[k+1] = ESL_MIN(r_nn_i[k+1], r_dn[k]+1); /* off-by-one */
	r_nx_i[k+1] = ESL_MAX(r_nx_i[k+1], r_dx[k]+1); /* off-by-one */
      }
      if(k != 0) { 
	r_nn_j[k-1] = ESL_MIN(r_nn_j[k-1], r_dn[k]);
	r_nx_j[k-1] = ESL_MAX(r_nx_j[k-1], r_dx[k]);
      }
      if(k == 1) { 
	r_begn = ESL_MIN(r_begn, r_dn[k]+1);
	r_begx = ESL_MAX(r_begx, r_dx[k]+1);
      }
    }
    /* is the node reachable? (it doesn't matter if we're in local mode) */
    if((!local_begins_ends_on) && (r_mn[k] > r_mx[k]) && (r_dn[k] > r_dx[k])) { 
      assert(k != 0);
      ESL_DASSERT1((just_filled_gap == FALSE));
      ESL_DPRINTF1(("#DEBUG: ! HMM node %d is unreachable hmm!\n", k)); 
      if(was_unr[k]) ESL_FAIL(eslEINCONCEIVABLE, errbuf, "HMMBandsEnforceValidParse() node k %d was determined unreachable in second pass! Shouldn't happen (coding error).\n", k);
      was_unr[k] = TRUE;
      /* expand the bands so k becomes reachable, using a greedy technique */
      if((status = HMMBandsFixUnreachable(cp9b, errbuf, k, r_nn_hmm[k-1], r_nx_hmm[k-1], r_in[k-1])) != eslOK) return status;
      /* to ensure we can now reach node k, we simply decrement k by 2, then
       * we'll reenter the loop above for k=k-1, and check if k is reachable with
       * new band on I_k-1. This is unnecessary if the code is right, used here just
       * to check.
       */
      k -= 2;
    }
    else if(just_filled_gap == TRUE) { 
      ESL_DPRINTF1(("#DEBUG: ! HMM node %d filled a gap!\n", k));
      if(filled_gap[k] == TRUE) ESL_FAIL(eslEINCONCEIVABLE, errbuf, "HMMBandsEnforceValidParse() node k %d needed a gap filled in second pass! Shouldn't happen (coding error).\n", k);
      filled_gap[k] = TRUE;
      /* to ensure we can now reach node k, we simply decrement k by 2, then
       * we'll reenter the loop above for k=k, and check if k is reachable with
       * new band on I_k. This is unnecessary if the code is right, used here just
       * to check.
       */
      k -= 1;
    }
    /*else if(r_nx_hmm[k] == j0) j0_is_reachable = TRUE;*/
  }
  /* final check, if we're doing alignment, the first residue i0, must be first emitted
   * residue, and the final residue, j0 must be final emittable residue. Enforce it.
   */
  if(! doing_search) { 
    r_begn = i0;
    r_begx = i0;
    r_endn = j0;
    r_endx = j0;
  }

  /* A hack! set r_nn_j[hmm_M] to rend_n and r_nx_j[hmm_M] to rend_x, b/c we 
   * only use r_nn_j[hmm_M] and r_nx_j[hmm_M] to set j bands on states of non-right
   * emitting CM nodes (non-MATR MATP nodes) and we need the ones above all non
   * emitters (where rpos == hmm_M) to have the j bands equal to the band on the
   * HMM END state. This is a hack b/c there should be a band on the E state itself,
   * which should map to right half of ROOT_S, but I didn't implement it that way.
   */
  r_nn_i[1]     = ESL_MIN(r_nn_i[1], r_begn);
  r_nx_i[1]     = ESL_MAX(r_nx_i[1], r_begx);
  r_nn_j[hmm_M] = ESL_MIN(r_nn_j[hmm_M], r_endn);
  r_nx_j[hmm_M] = ESL_MAX(r_nx_j[hmm_M], r_endx);

  for(k = 0; k <= hmm_M; k++) { 
    if(r_mn[k]  == INT_MAX) r_mn[k] = -1;
    if(r_mx[k]  == INT_MIN) r_mx[k] = -2;
    if(r_in[k]  == INT_MAX) r_in[k] = -1;
    if(r_ix[k]  == INT_MIN) r_ix[k] = -2;
    if(r_dn[k]  == INT_MAX) r_dn[k] = -1;
    if(r_dx[k]  == INT_MIN) r_dx[k] = -2;

    if(!local_begins_ends_on) { 
      ESL_DASSERT1((r_nn_i[k]  != INT_MAX || k == 0));
      ESL_DASSERT1((r_nx_i[k]  != INT_MIN || k == 0));
      ESL_DASSERT1((r_nn_j[k]  != INT_MAX));
      ESL_DASSERT1((r_nx_j[k]  != INT_MIN));
    }
    else { 
      if(r_nn_i[k]  == INT_MAX) r_nn_i[k] = -1;
      if(r_nx_i[k]  == INT_MIN) r_nx_i[k] = -2;
      if(r_nn_j[k]  == INT_MAX) r_nn_j[k] = -1;
      if(r_nx_j[k]  == INT_MIN) r_nx_j[k] = -2;
    }
  }
  

  *ret_r_mn = r_mn;
  *ret_r_mx = r_mx;
  *ret_r_in = r_in;
  *ret_r_ix = r_ix;
  *ret_r_dn = r_dn;
  *ret_r_dx = r_dx;
  *ret_r_nn_i = r_nn_i;
  *ret_r_nx_i = r_nx_i;
  *ret_r_nn_j = r_nn_j;
  *ret_r_nx_j = r_nx_j;
  free(was_unr);
  free(filled_gap);
  free(r_nn_hmm);
  free(r_nx_hmm);

  return eslOK;

 ERROR:
  ESL_FAIL(status, errbuf, "HMMBandsEnforceValidParse(): memory allocation error.");
  return eslOK; /* neverreached */
}

/* Function: HMMBandsFixUnreachable()
 * Incept:   EPN, Fri Feb  1 17:12:55 2008
 * 
 * Purpose:  Expand the HMM bands such that a parse becomes
 *           possible up through node <k>. We know that a parse
 *           is possible up through node <k-1>, the reachable 
 *           range of residues for all possible parses up to 
 *           node <k-1> is from <r_prv_min> to <r_prv_max>.
 *
 *           Note: The technique used for expanding the bands was
 *           selected for it's *relative* simplicity. It does not
 *           expand the bands in any smart way that is aware of
 *           probability mass or score of the newly possible parses
 *           during the band expansion. You could try to do that,
 *           but I don't think it's worth it. This function is only
 *           entered if the default bands (prior to expansion) 
 *           do not allow a single parse, in which case the bands are
 *           too tight, and the smart solution is to lower tau, 
 *           the tail loss parameter. In other words this function is
 *           only very rarely used for reasonable values of tau
 *           ('reasonable' determined from empirical expts, and 
 *             enforced by getopts). This function is necessary
 *           for the HMM banding technique to be robust though, 
 *           otherwise it's possible that the HMM bands make all
 *           parses impossible, which is bad, because that means
 *           all CM parses are impossible too.
 *
 *           There are two possible scenarios for why node k
 *           is unreachable, each with a different solution
 *           this function determines which scenario node k is 
 *           in and then fixes it. The scenarios are described
 *           in comments in the code below.a
 *
 * Args:     cp9b      - the CP9 bands object
 *           errbuf    - for error messages
 *           k         - the node we want to make reachable
 *           r_prv_min - minimal possible residue index accounted for in any parse up to and including node k-1
 *           r_prv_max - maximal possible residue index accounted for in any parse up to and including node k-1
 *           r_insert_prv_min - minimal possible residue index accounted for in any parse up to and state I_k-1 
 *
 * Returns:  eslOK on success
 *           eslEMEM if a memory allocation error occurs
 */
int
HMMBandsFixUnreachable(CP9Bands_t *cp9b, char *errbuf, int k, int r_prv_min, int r_prv_max, int r_insert_prv_min)
{

  int kp;    /* k prime, a node counter */
  int nxt_m; /* minimal possible residue index we must account for before entering M_k */
  int nxt_d; /* minimal possible residue index we must account for before entering D_k */
  int nxt_n; /* minimal possible residue index we must account for before entering either M_k or D_k */

  ESL_DASSERT1((k != 0));
  ESL_DASSERT1((r_prv_min !=  INT_MAX));
  ESL_DASSERT1((r_prv_max != INT_MIN));
  ESL_DASSERT1((r_prv_min <= r_prv_max));

  /* scenario 1: there's a 'hole' of at least 1 residue between the residue posns that can be reached
   *             for node k-1 (these are r_prv_min..r_prv_max) and by node k's match or delete state.
   *             our solution is to allow the I_k-1 (node k-1 insert state) to emit the residues in 
   *             the 'hole', then we know we can reach either node k's match or delete.
   */
  /* check if we're in scenario 1 */

  /* initialize, if neither nxt_m nor nxt_d doesn't change, we know we're not in scenario 1 */
  nxt_m = -1; 
  nxt_d = -1;
  if(cp9b->pn_min_m[k] != -1 && cp9b->pn_max_m[k] != -1) { 
    ESL_DASSERT1((cp9b->pn_max_m[k] >= cp9b->pn_min_m[k]));
    if(cp9b->pn_max_m[k]-1 > r_prv_min) { /* if we go from I_k-1 to M_k, we have to emit 1 residue from M_k, that's
				     * why we have cp9b->pn_max_m[k]-1 (i.e. the -1 is for the StateDelta) */
      nxt_m = ESL_MAX(cp9b->pn_min_m[k]-1, r_prv_min); /* we could get from node k-1 to node k's match state by using I_k-1 to fill the 'hole' */
    }
  }
  if(cp9b->pn_min_d[k] != -1 && cp9b->pn_max_d[k] != -1) { 
    ESL_DASSERT1((cp9b->pn_max_d[k] >= cp9b->pn_min_d[k]));
    if(cp9b->pn_max_d[k] > r_prv_min) { /* if we go from I_k-1 to D_k, we don't emit from D_k so there's no -1 as above with M_k */
      nxt_d = ESL_MAX(cp9b->pn_min_d[k], r_prv_min);/* we could get from node k-1 to node k's delete state by using I_k-1 to fill the 'hole' */
    }
  }
  if(nxt_m != -1 || nxt_d != -1) { 
    /* we're in scenario 1, there's a 'hole' of missing residues we have to account for before entering node k,
     * determine the easier route, to M_k or D_k?  (pick route with less required I_k-1 emissions)  */
    if      (nxt_m == -1) nxt_n = nxt_d;
    else if (nxt_d == -1) nxt_n = nxt_m;
    else                  nxt_n = ESL_MIN(nxt_m, nxt_d);
    
    /* now doctor I_k-1's bands so that: 
     * (a) I_k-1 is reachable from at least one of M_k-1, D_k-1
     * (b) I_k-1 can transit to M_k or D_k 
     */
    if(cp9b->pn_min_i[k-1] != -1) cp9b->pn_min_i[k-1] = ESL_MIN(cp9b->pn_min_i[k-1], r_prv_min+1);
    else                          cp9b->pn_min_i[k-1] = r_prv_min+1;  
    if(cp9b->pn_max_i[k-1] != -1) cp9b->pn_max_i[k-1] = ESL_MAX(cp9b->pn_max_i[k-1], nxt_n);
    else                          cp9b->pn_max_i[k-1] = nxt_n;
    ESL_DASSERT1((cp9b->pn_max_i[k-1] >= cp9b->pn_min_i[k-1]));
    ESL_DPRINTF1(("#DEBUG: scenario 1 reset k from %d to %d\n", k+2, k));
  }
  else { 
    /* scenario 2: the opposite of scenario 1. All possible parses that reach node k-1 have already emitted too many
     *             residues to reach node k. In other words, the maximal residue in the HMM band on node k's match 
     *             and delete states has been already been emitted by all possible parses that end at node k-1. 
     *             We have to use the delete states of nodes k...kp, where kp is the leftmost node that we can reach
     *             M_kp and emit residue i==r_prv_min+1 or visit D_kp with i == r_prv_min.
     */
    kp = k;
    while(kp <= cp9b->hmm_M && ((cp9b->pn_max_m[kp] < (r_prv_min+1)) && (cp9b->pn_max_d[kp] < (r_prv_min)))) { /* note cp9b->pn_max_{m,d}[kp] may be == -1, that's okay */
      cp9b->pn_min_d[kp] = cp9b->pn_max_d[kp] = r_prv_min; /* enforce this delete state is used */
      kp++;
    }
    ESL_DPRINTF1(("#DEBUG: scenario 2 reset k from %d to %d (kp: %d r_prv_min: %d (+1=%d for match))\n", k, k-2, kp, r_prv_min, r_prv_min+1));
  }
  return eslOK;
}

/* Function: HMMBandsFillGap()
 * Incept:   EPN, Fri Feb  1 17:12:55 2008
 * 
 * Purpose:  In HMMBandsEnforceValidParse() it's possible (but rare) that two
 *           different transitions to the same state imply reachable bands that have
 *           a 'gap' in the middle. For example if node D_3 can reach node M_4 with
 *           i = 3 or 4, and node M_3 can reach node M_4 with i equal to 6 or 7. 
 *           This means that node M_4 cannot be reached for
 *           i == 5, but the HMMBandsEnforceValidParse() implementation is
 *           much easier if we can just set the reachable band for M_4 to 
 *           3..7. So, that's what we do, and we doctor the band of I_3 so 
 *           that M_4 *can* be reached for i == 5. This band doctoring is
 *           done in this function.
 *
 * Args:     cp9b - the CP9 bands object
 *           errbuf - for error messages
 *           k    - the node we want to make reachable
 *           min1 - min in the reachable band for first of the two relevant transitions
 *           max1 - max in the reachable band for first of the two relevant transitions
 *           min2 - min in the reachable band for second of the two relevant transitions
 *           max2 - max in the reachable band for second of the two relevant transitions
 *           prv_nd_r_mn - min residue posn in reachable band of M_k-1, -1 if M_k-1 is unreachable
 *           prv_nd_r_dn - min residue posn in reachable band of D_k-1, -1 if D_k-1 is unreachable
 *
 * Returns:  eslOK on success
 */
int
HMMBandsFillGap(CP9Bands_t *cp9b, char *errbuf, int k, int min1, int max1, int min2, int max2, int prv_nd_r_mn, int prv_nd_r_dn)
{
  int right_min;             /* min2/max2 if min1 <= min2, else min1/max1 */
  int in, ix;                /* min/max residue for I_k, calc'ed here */

  ESL_DASSERT1((k != 0));
  ESL_DASSERT1((max1 >= min1));
  ESL_DASSERT1((max2 >= min2));
	       
  if (min1 <= min2) { right_min = min2; }
  else              { right_min = min1; }

#if (eslDEBUGLEVEL >= 1)
  int left_max;              /* min1/max1 if min1 <= min2, else min2/max2 */
  if (min1 <= min2) { left_max = max1; }
  else              { left_max = max2; }
  assert(right_min - left_max > 1); 
#endif

  /* determine in and ix */
  in = INT_MAX;
  if(prv_nd_r_mn != INT_MAX) in = ESL_MIN(in, prv_nd_r_mn+1);
  if(prv_nd_r_dn != INT_MAX) in = ESL_MIN(in, prv_nd_r_dn);
  ESL_DASSERT1((in != INT_MAX));
  assert(in != INT_MAX);
  ix = right_min-1;

  /* doctor I_k's bands so that it:
   * (a) I_k is reachable from at M_k or D_k (whichever has leftmost reachable band)
   * (b) I_k can transit to M_k+1 or D_k+1   (whichever has rightmost reachable band)
   */
  if(cp9b->pn_min_i[k] != -1) cp9b->pn_min_i[k] = ESL_MIN(cp9b->pn_min_i[k], in);
  else                        cp9b->pn_min_i[k] = in;
  if(cp9b->pn_max_i[k] != -1) cp9b->pn_max_i[k] = ESL_MAX(cp9b->pn_max_i[k], ix);
  else                        cp9b->pn_max_i[k] = ix;
  assert(cp9b->pn_min_i[k] <= cp9b->pn_max_i[k]);
  ESL_DASSERT1((cp9b->pn_min_i[k] <= cp9b->pn_max_i[k]));

  return eslOK;
}

#if eslDEBUGLEVEL >= 3
/* Function: CMBandsCheckValidParse()
 * Incept:   EPN, Tue Feb  5 07:59:48 2008
 * 
 * Purpose:  Given bands on CM states for a target sequence, 
 *           check for a valid CM parse within those bands.
 *           Return eslFAIL if there is no valid parse.
 *
 * Args:     cm     - the model
 *           cp9b   - the CP9 bands object
 *           errbuf - for error messages
 *           i0     - first residue we're concerned with in target sequence
 *           j0     - final residue we're concerned with in target sequence
 *           doing_search - TRUE if we're searching, and a local hit is okay,
 *                          if FALSE, the full sequence i0..j0 must be in the subtree of ROOT_S 
 *
 * Returns:  eslOK on success
 *           eslEINCOMPAT if contract is violated
 *           eslFAIL if no valid parse exists within the i and j bands 
 *           eslEMEM if a memory allocation error occurs
 */
int
CMBandsCheckValidParse(CM_t *cm, CP9Bands_t *cp9b, char *errbuf, int i0, int j0, int doing_search) 
{
  int status;                 /* easel status code */
  int v, w, y;                /* state indices */
  int nd;                     /* nd counter */
  int sd, sdl, sdr;           /* state deltas, number of residues emitted by current state, total, to the left, and to the right */
  int *imin, *imax;           /* [0..v..M-1] i band for state v, min/max i position allowed for state v */
  int *jmin, *jmax;           /* [0..v..M-1] j band for state v, min/max j position allowed for state v */
  int child_imin, child_imax; /* imin, imax for child of current state, after accouting for emissions (state deltas) */
  int child_jmin, child_jmax; /* jmin, jmax for child of current state, after accouting for emissions (state deltas) */
  int *v_is_r;                /* [0..v..M-1] TRUE if state v is reachable for at least one i,j pair */
  int *nd_is_r;               /* [0..nd..cm->nodes-1] TRUE if any state (incl. insert) in node nd is reachable for at least one i,j pair */
  int *r_imin, *r_imax;       /* [0..v..M-1] reachable i bands, for which i positions can we reach state v */
  int *r_jmin, *r_jmax;       /* [0..v..M-1] reachable j bands, for which j positions can we reach state v */
  int *nd_r_imin, *nd_r_imax; /* [0..nd..M-1] reachable i bands, for which i positions can we reach at least 1 state (incl. insert) in nd */
  int *nd_r_jmin, *nd_r_jmax; /* [0..nd..M-1] reachable j bands, for which j positions can we reach at least 1 state (incl. insert) in nd */
  int y_nd, w_nd;             /* node index */
  int cm_is_localized;        /* TRUE if local begins and ends are on, if we can reach a state v with a non-impossible endsc[v], we can finish the parse for any i,j reachable for v */

  /*printf("TEMP in CMBandsCheckValidParse() i0: %d j0: %d\n", i0, j0);*/

  if((cm->flags & CMH_LOCAL_BEGIN) && (! (cm->flags & CMH_LOCAL_END))) ESL_FAIL(eslEINCOMPAT, errbuf, "CMBandsCheckValidParse(), cm flag CMH_LOCAL_BEGIN is up and cm flag CMH_LOCAL_END is down. This is unexpected, we can't deal.");
  if((! (cm->flags & CMH_LOCAL_BEGIN)) && ((cm->flags & CMH_LOCAL_END))) ESL_FAIL(eslEINCOMPAT, errbuf, "CMBandsCheckValidParse(), cm flag CMH_LOCAL_BEGIN is down and cm flag CMH_LOCAL_END is up. This is unexpected, we can't deal.");

  cm_is_localized = ((cm->flags & CMH_LOCAL_BEGIN) && (cm->flags & CMH_LOCAL_END)) ? TRUE : FALSE;

  /* pointers to cp9b arrays, for convenience */
  imin     = cp9b->imin;
  imax     = cp9b->imax;
  jmin     = cp9b->jmin;
  jmax     = cp9b->jmax;

  /* allocate and initialize */
  ESL_ALLOC(v_is_r,    sizeof(int) * cm->M);
  ESL_ALLOC(r_imin,    sizeof(int) * cm->M);
  ESL_ALLOC(r_imax,    sizeof(int) * cm->M);
  ESL_ALLOC(r_jmin,    sizeof(int) * cm->M);
  ESL_ALLOC(r_jmax,    sizeof(int) * cm->M);
  ESL_ALLOC(nd_is_r,   sizeof(int) * cm->nodes);
  ESL_ALLOC(nd_r_imin, sizeof(int) * cm->nodes);
  ESL_ALLOC(nd_r_imax, sizeof(int) * cm->nodes);
  ESL_ALLOC(nd_r_jmin, sizeof(int) * cm->nodes);
  ESL_ALLOC(nd_r_jmax, sizeof(int) * cm->nodes);

  esl_vec_ISet(v_is_r, cm->M, FALSE);
  esl_vec_ISet(nd_is_r, cm->nodes, FALSE);

  for (v = 0; v < cm->M; v++) { 
    r_imin[v] = INT_MAX;
    r_imax[v] = INT_MIN;
    r_jmin[v] = INT_MAX;
    r_jmax[v] = INT_MIN;
  }
  for (nd = 0; nd < cm->nodes; nd++) { 
    nd_r_imin[nd] = INT_MAX;
    nd_r_imax[nd] = INT_MIN;
    nd_r_jmin[nd] = INT_MAX;
    nd_r_jmax[nd] = INT_MIN;
  }

  nd_is_r[0] = TRUE;
  v_is_r[0]  = TRUE;
  r_imin[0] = nd_r_imin[0] = imin[0];
  r_imax[0] = nd_r_imax[0] = imax[0];
  r_jmin[0] = nd_r_jmin[0] = jmin[0];
  r_jmax[0] = nd_r_jmax[0] = jmax[0];
  
  if(! doing_search) { /* we're aligning the full sequence from i0..j0, that means imin[0] must == i0 and jmax[0] must == j0, if not we can't align the full seq */
    if(imin[0] != i0) ESL_FAIL(eslFAIL, errbuf, "CMBandsCheckValidParse(), doing_search is FALSE, but imin[0] == %d, it should be i0 (%d)\n", imin[0], i0);
    if(jmax[0] != j0) ESL_FAIL(eslFAIL, errbuf, "CMBandsCheckValidParse(), doing_search is FALSE, but jmax[0] == %d, it should be j0 (%d)\n", jmax[0], j0);
  }

  /* deal with local begins, if they're active, we can jump into any local begin state with:
   * i within imin[0]..imax[0] and j within jmin[0]..jmax[0], as long as i,j are within
   * imin[v]..imax[v] and jmin[v]..jmax[v].
   */
  if(cm->flags & CMH_LOCAL_BEGIN) { 
    for(v = 0; v < cm->M; v++) { 
      if(NOT_IMPOSSIBLE(cm->beginsc[v])) { 
	if(imin[v] != -1 && jmin[v] != -1) {
	  if(((ESL_MIN(imax[v], imax[0]) - ESL_MAX(imin[v], imin[0])) >= 0) && /* TRUE if imin[v]..imax[v] overlaps with imin[0]..imax[0] by at least 1 residue */
	     ((ESL_MIN(jmax[v], jmax[0]) - ESL_MAX(jmin[v], jmin[0])) >= 0)) {  /* TRUE if jmin[v]..jmax[v] overlaps with jmin[0]..jmax[0] by at least 1 residue */
	    r_imin[v] = ESL_MAX(imin[v], imin[0]);
	    r_imax[v] = ESL_MIN(imax[v], imax[0]);
	    r_jmin[v] = ESL_MAX(jmin[v], jmin[0]);
	    r_jmax[v] = ESL_MIN(jmax[v], jmax[0]);
	    v_is_r[v]  = TRUE;
	    nd_is_r[cm->ndidx[v]] = TRUE;
	  }
	}
	ESL_DASSERT1(((cm->stid[v] == MATP_MP) || (cm->stid[v] == MATR_MR) || (cm->stid[v] == MATL_ML) || (cm->stid[v] == BIF_B)));
	assert((cm->stid[v] == MATP_MP) || (cm->stid[v] == MATR_MR) || (cm->stid[v] == MATL_ML) || (cm->stid[v] == BIF_B));
      }
    }
  }

  /* The main loop: step through the CM, node by node, state by state, 
   * for reachable-states v, determine which i,j residues are reachable for each child state of v 
   */
  for (nd = 0; nd < cm->nodes; nd++) { 
    for (v = cm->nodemap[nd]; v < (cm->nodemap[nd] + TotalStatesInNode(cm->ndtype[nd])); v++) { 
      if(! StateIsDetached(cm, v)) {
	if(cm->sttype[v] == E_st) { 
	  if((r_imin[v] <= r_imax[v] && r_jmin[v] <= r_jmax[v]) && ((r_imax[v] - r_jmin[v] - 1) >= 0)) { 
	    /* END state v is reachable for some i, j such that j-i+1 = d = 0 (which is required for E states) */
	    v_is_r[v] = TRUE;
	    nd_is_r[nd] = TRUE;
	  }
	}	      
	else if (cm->sttype[v] == B_st) { 
	  /* same loop as if v != B_st, (the else case below) but we know sdl = sdr = 0, and we have two children BEGL_S and BEGR_S */
	  if((r_imin[v] <= r_imax[v] && r_jmin[v] <= r_jmax[v]) && ((r_jmax[v] - r_imin[v] + 1) >= sd)) { 
	    /* v is reachable for some i, j */
	    v_is_r[v] = TRUE; 
	    nd_is_r[nd] = TRUE;
	    w = cm->cfirst[v]; /* BEGL_S */
	    y = cm->cnum[v];   /* BEGR_S */
	    
	    /* only way to get to a BEGL_S is through it's BIF parent, even with local begins (no local begin in BEGL_S) */
	    r_imin[w] = ESL_MAX(imin[w], imin[v]);
	    r_imax[w] = ESL_MIN(imax[w], imax[v]);
	    r_jmin[w] = jmin[w];
	    r_jmax[w] = jmax[w];
	    w_nd = cm->ndidx[w];
	    nd_r_imin[w_nd] = r_imin[w];
	    nd_r_imax[w_nd] = r_imax[w];
	    nd_r_jmin[w_nd] = r_jmin[w];
	    nd_r_jmax[w_nd] = r_jmax[w];
	    
	    /* only way to get to a BEGR_S is through it's BIF parent, even with local begins (no local begin in BEGR_S) */
	    r_imin[y] = imin[y];
	    r_imax[y] = imax[y];
	    r_jmin[y] = ESL_MAX(jmin[y], jmin[v]);
	    r_jmax[y] = ESL_MIN(jmax[y], jmax[v]);
	    y_nd = cm->ndidx[y];
	    nd_r_imin[y_nd] = r_imin[y];
	    nd_r_imax[y_nd] = r_imax[y];
	    nd_r_jmin[y_nd] = r_jmin[y];
	    nd_r_jmax[y_nd] = r_jmax[y];
	  }
	}
	else { /* state is not a B_st nor an E_st */
	  sdl = StateLeftDelta(cm->sttype[v]);
	  sdr = StateRightDelta(cm->sttype[v]);
	  sd  = sdl + sdr;

	  if((r_imin[v] <= r_imax[v] && r_jmin[v] <= r_jmax[v]) && ((r_jmax[v] - r_imin[v] + 1) >= sd)) { 
	    /* v is reachable for some i, j */
	    ///if(NOT_IMPOSSIBLE(cm->endsc[v])) { 

	    v_is_r[v] = TRUE; 
	    nd_is_r[nd] = TRUE;
	    child_imin = r_imin[v] + sdl;
	    child_imax = r_imax[v] + sdl;
	    child_jmin = r_jmin[v] - sdr;
	    child_jmax = r_jmax[v] - sdr;
	    if(cm->sttype[v] == IL_st) child_imax = ESL_MAX(child_imax, (imax[v]+1));
	    if(cm->sttype[v] == IR_st) child_jmin = ESL_MIN(child_jmin, (jmin[v]-1));
	    ///printf("\nv: %4d %4s %2s (%4d %4d    %4d %4d)\n", v, Nodetype(cm->ndtype[cm->ndidx[v]]), Statetype(cm->sttype[v]), r_imin[v], r_imax[v], r_jmin[v], r_jmax[v]);
	    for(y = cm->cfirst[v]; y < (cm->cfirst[v] + cm->cnum[v]); y++) { 
	      if(imin[y] != -1) { 
		r_imin[y] = ESL_MIN(r_imin[y], ESL_MAX(imin[y], child_imin));
		r_imax[y] = ESL_MAX(r_imax[y], ESL_MIN(imax[y], child_imax));
		r_jmin[y] = ESL_MIN(r_jmin[y], ESL_MAX(jmin[y], child_jmin));
		r_jmax[y] = ESL_MAX(r_jmax[y], ESL_MIN(jmax[y], child_jmax));
		
		if((r_imin[y] <= r_imax[y] && r_jmin[y] <= r_jmax[y]) && ((r_jmax[y] - r_imin[y] + 1) >= StateDelta(cm->sttype[y]))) { 
		  ///printf("y: %4d %4s %2s (%4d %4d    %4d %4d)\n", y, Nodetype(cm->ndtype[cm->ndidx[y]]), Statetype(cm->sttype[y]), r_imin[y], r_imax[y], r_jmin[y], r_jmax[y]);
		  y_nd = cm->ndidx[y];
		  nd_r_imin[y_nd] = ESL_MIN(nd_r_imin[y_nd], r_imin[y]);
		  nd_r_imax[y_nd] = ESL_MAX(nd_r_imax[y_nd], r_imax[y]);
		  nd_r_jmin[y_nd] = ESL_MIN(nd_r_jmin[y_nd], r_jmin[y]);
		  nd_r_jmax[y_nd] = ESL_MAX(nd_r_jmax[y_nd], r_jmax[y]);
		}
		else { 
		  r_imin[y] =  INT_MAX;
		  r_imax[y] = INT_MIN;
		  r_jmin[y] =  INT_MAX;
		  r_jmax[y] = INT_MIN;
		}
	      }
	    }
	  }
	} /* end of else that's entered if v != E_st nor B_st */
      } /* end of if(!StateIsDetached) */	
	/*////if(v_is_r[v]) printf("ck v  %4s %2s %4d R %d (%11d %11d  %11d %11d) (HMM nd: %4d %4d)\n", Nodetype(cm->ndtype[nd]), Statetype(cm->sttype[v]), v, v_is_r[v], r_imin[v], r_imax[v], r_jmin[v], r_jmax[v], cm->cp9map->cs2hn[v][0], cm->cp9map->cs2hn[v][1]);*/
    } /* end of for (v) loop */
   
    /*////printf("ck nd %4s    %4d R %d (%11d %11d  %11d %11d)\n\n", Nodetype(cm->ndtype[nd]), nd, nd_is_r[nd], nd_r_imin[nd], nd_r_imax[nd], nd_r_jmin[nd], nd_r_jmax[nd]); */
  }
  /* now we know what states are reachable for what i and j,  check if a valid parse exists */
  if(! cm_is_localized) { /* local begins/ends are off, all nodes must be reachable to get a valid parse */
    for(nd = 0; nd < cm->nodes; nd++) { 
      if(nd_is_r[nd] == FALSE) ESL_FAIL(eslFAIL, errbuf, "CMBandsCheckValidParse(), CM is not locally configured and node %d (%4s) is unreachable\n", nd, Nodetype(cm->ndtype[nd]));
      if(cm->ndtype[nd] == BIF_nd) { 
	v = cm->nodemap[nd];
	w = cm->cfirst[v]; /* BEGL_S */
	y = cm->cnum[v];   /* BEGR_S */
	if(r_jmax[w] < (r_imin[y]-1)) { 
	  ESL_FAIL(eslFAIL, errbuf, "CMBandsCheckValidParse(), CM not local, BEGL_S w:%d nd:%d & BEGR_S y:%d nd:%d bands don't touch, res %d..%d unemittable!\n", w, w_nd, y, y_nd, r_jmax[w]+1, r_imin[y]-1);
	}	     
      }
    }
  }
  else if(doing_search && cm_is_localized) { /* we're doing a local search, we have a valid parse if any state from which a local end is possible is reachable */
    v = 0;
    while(v < cm->M && !(v_is_r[v] && NOT_IMPOSSIBLE(cm->endsc[v]))) v++; /* increment v until we come to a state that is reachable and can go to EL, or we run out of states */
    if(v == cm->M && i0 != j0) ESL_FAIL(eslFAIL, errbuf, "CMBandsCheckValidParse(), doing_search=TRUE, CM is local, i0 != j0, but no CM state is reachable from which an EL is possible.\n");
  }

  free(v_is_r);
  free(r_imin);
  free(r_imax);
  free(r_jmin);
  free(r_jmax);
  free(nd_is_r);
  free(nd_r_imin);
  free(nd_r_imax);
  free(nd_r_jmin);
  free(nd_r_jmax);
  return eslOK;
  
 ERROR:
  ESL_FAIL(status, errbuf, "CMBandsCheckValidParse(), memory allocation error.");
  return status; /* NEVER REACHED */
}
#endif
  
/**************************************************************************
 * cp9_HMM2ijBands_OLD() and helper functions.
 * This was how bands were calculated up until revision 2318 (02.07.2008)
 *
 */ 
/* helper functions for cp9_HMM2ijBands_OLD() */
static void hmm2ij_prestate_step0_initialize(int n, int *nss_max_imin, int *nss_min_jmax, int i0, int j0);
static void hmm2ij_prestate_step1_set_node_inserts(int n, int *nis_imin, int *nis_imax, 
						   int *nis_jmin, int *nis_jmax,
						   int *nss_imin, int *nss_imax, 
						   int *nss_jmin, int *nss_jmax,
						   int *pn_min_i, int *pn_max_i, 
						   CP9Map_t *cp9map);
static void hmm2ij_prestate_step2_determine_safe(int n, 	
						 int nss_max_imin_np1, int nss_min_jmax_np1,
						 int nis_imin_n, 
						 int nis_jmax_n,
						 int *safe_imax, int *safe_jmin);
static void hmm2ij_prestate_step3_preset_node_splits(int n, int *nis_imin, int *nis_imax, 
						     int *nis_jmin, int *nis_jmax,
						     int *nss_imin, int *nss_imax, 
						     int *nss_jmin, int *nss_jmax,
						     int *pn_min_m, int *pn_max_m, 
						     int *pn_min_d, int *pn_max_d, 
						     CP9Map_t *cp9map);
static void hmm2ij_split_state_step1_set_state_bands(int v, int n, 
						     int tmp_imin, int tmp_imax, 
						     int tmp_jmin, int tmp_jmax,
						     int *imin, int *imax, int *jmin, int *jmax,
						     int *nss_imin, int *nss_imax,
						     int *nss_jmin, int *nss_jmax);
static void hmm2ij_insert_state_step1_set_state_bands(int v, 
						      int tmp_imin, int tmp_imax, 
						      int tmp_jmin, int tmp_jmax,
						      int *imin, int *imax, int *jmin, int *jmax);
static void hmm2ij_state_step2_enforce_safe_trans(CM_t *cm, int v, int n, int *imax, int *jmin,
						  int *nss_imax, int *nss_jmin, 
						  int safe_imax, int safe_jmin);
static void hmm2ij_state_step3_enforce_state_delta(CM_t *cm, int v, int *jmin, int *jmax);
static void hmm2ij_state_step4_update_safe_holders(int v, int n, int imin_v, int jmax_v, int *nss_max_imin, 
						   int *nss_min_jmax);
static void hmm2ij_state_step5_non_emitter_d0_hack(int v, int imax_v, int *jmin);

/*****************************************************************************
 * Functions to go from HMM bands to i and j bands on a CM 
 * cp9_HMM2ijBands_OLD()
 */
/*
 * Function: cp9_HMM2ijBands_OLD()
 *           EPN 12.21.05
 * 
 * Purpose:  Determine the band for each cm state v on i (the band on the 
 *           starting index in the subsequence emitted from the subtree rooted
 *           at state v), and on j (the band on the ending index in the
 *           subsequence emitted from the subtree rooted at state v). 
 * 
 *           Some i and d bands are calculated from HMM bands on match and insert 
 *           and delete states from each node of the HMM that maps to a left emitting
 *           node of the CM (including MATP nodes). The HMM bands were
 *           calculated previously from the posterior matrices for mmx,
 *           imx and dmx from a CP9 HMM.
 * 
 *           Some j bands are calculated from HMM bands on match and insert and
 *           delete states from each node of the HMM that maps to a right emitting
 *           node of the CM (including MATP nodes). 
 * 
 *           i and j bands that cannot be directly determined from the
 *           HMM bands are inferred based on the constraints imposed
 *           on them by the i and j bands that CAN be determined from
 *           the HMM bands.
 *             
 *           Our strategy is to set i and j bands for each state v
 *           such that at least one state y (y \in C_v (y is reachable
 *           from v)) can be reached from v while staying within the i
 *           and j bands for v and y.  This constraint is enforced by
 *           determining the min and max i and j bands across all
 *           states y (into safe* data structures) for a given v, and
 *           then enforcing that at least one cell in the i and j
 *           bands of v can transit to at least one cell in a band for
 *           a y state after accounting for the direction specific
 *           StateDelta() values for v.
 *           
 *           This function needs to be called only once, it determines
 *           bands for ALL states. Its unclear the best way to handle
 *           any states that don't have an explicit mapping to an HMM
 *           state that we have a band on (i.e. all delete states, and
 *           ROOT_IR, ROOT_IL, BEGR_IL, BIF_B, and start states).
 *           (11.02.05) I take a simple approach, and set the bands on i
 *           for such states to the same as those for states in a close
 *           proximity. (see code for exact definitions)
 * 
 *           This function uses HMM derived bands on delete states. 
 *
 * arguments:
 *
 * CM_t *cm         the CM, must have valid cp9b (CP9 bands object)
 * errbuf           char buffer for error messages
 * CP9Bands_t *cp9b the CP9 bands object, usually cm->cp9b
 * CP9Map_t *cp9map map from CM to CP9 HMM and vice versa
 * int i0           start of target subsequence (often 1, beginning of dsq)
 * int j0           end of target subsequence (often L, end of dsq)
 * int doing_search TRUE if the bands will be used for a scanning CYK/Inside
 * int debug_level  [0..3] tells the function what level of debugging print
 *                  statements to print.
 *
 * Returns: eslOK on success;
 */
int
cp9_HMM2ijBands_OLD(CM_t *cm, char *errbuf, CP9Bands_t *cp9b, CP9Map_t *cp9map, int i0, int j0, int doing_search, int debug_level)
{
  int v;              /* counter over states of the CM */

  int status;
  int safe_imax; 
  int safe_jmin; 

  int tmp_imin;
  int tmp_imax;
  int tmp_jmin;
  int tmp_jmax;

  /* ptrs to cp9b data, for convenience */
  int *pn_min_m;      /* pn_min_m[k] = first position in HMM band for match state of HMM node k */
  int *pn_max_m;      /* pn_max_m[k] = last position in HMM band for match state of HMM node k */
  int *pn_min_i;      /* pn_min_i[k] = first position in HMM band for insert state of HMM node k */
  int *pn_max_i;      /* pn_max_i[k] = last position in HMM band for insert state of HMM node k */
  int *pn_min_d;      /* pn_min_d[k] = first position in HMM band for delete state of HMM node k */
  int *pn_max_d;      /* pn_max_d[k] = last position in HMM band for delete state of HMM node k */
  int *imin;          /* imin[v] = first position in band on i for state v to be filled in this function. [1..M] */
  int *imax;          /* imax[v] = last position in band on i for state v to be filled in this function. [1..M] */
  int *jmin;          /* jmin[v] = first position in band on j for state v to be filled in this function. [1..M] */
  int *jmax;          /* jmax[v] = last position in band on j for state v to be filled in this function. [1..M] */
  
  int *nss_imin;      /* nss_imin[n] = imin of each split set state in node n*/
  int *nss_imax;      /* nss_imax[n] = imax of each split set state in node n*/
  int *nss_jmin;      /* nss_jmin[n] = jmin of each split set state in node n*/
  int *nss_jmax;      /* nss_jmax[n] = jmax of each split set state in node n*/

  int *nis_imin;      /* nss_imin[n] = imin of each insert set state in node n*/
  int *nis_imax;      /* nss_imax[n] = imax of each insert set state in node n*/
  int *nis_jmin;      /* nss_jmin[n] = jmin of each insert set state in node n*/
  int *nis_jmax;      /* nss_jmax[n] = jmax of each insert set state in node n*/

  int *nss_max_imin;  /* nss_max_imin[n] = max imin over split set states in node n*/
  int *nss_min_jmax;  /* nss_min_jmax[n] = min jmax over split set states in node n*/

  int n;            /* counter over CM nodes. */
  int y, yoffset;   /* counters over children states */

  /* Contract checks */
  if (cp9b == NULL)                                                                   ESL_FAIL(eslEINCOMPAT, errbuf, "cp9_HMM2ijBands_OLD(), cp9b is NULL.\n");
  if(i0 < 1) ESL_FAIL(eslEINCOMPAT, errbuf, "cp9_HMM2ijBands_OLD(), i0 < 1: %d\n", i0);
  if(j0 < 1) ESL_FAIL(eslEINCOMPAT, errbuf, "cp9_HMM2ijBands_OLD(), j0 < 1: %d\n", j0);
  if(j0 < i0) ESL_FAIL(eslEINCOMPAT, errbuf, "cp9_HMM2ijBands_OLD(), i0 (%d) < j0 (%d)\n", i0, j0);

  /* set pointers to cp9b data
   * note: these arrays used to be allocated here, but that was wasteful, now it's allocated
   * once per model (instead of once per sequence) in AllocCP9Bands()  
   */

  pn_min_m = cp9b->pn_min_m;
  pn_max_m = cp9b->pn_max_m;
  pn_min_i = cp9b->pn_min_i;
  pn_max_i = cp9b->pn_max_i;
  pn_min_d = cp9b->pn_min_d;
  pn_max_d = cp9b->pn_max_d;
  imin     = cp9b->imin;
  imax     = cp9b->imax;
  jmin     = cp9b->jmin;
  jmax     = cp9b->jmax;

  ESL_ALLOC(nss_imin, sizeof(int) * cm->nodes);
  ESL_ALLOC(nss_imax, sizeof(int) * cm->nodes);
  ESL_ALLOC(nss_jmin, sizeof(int) * cm->nodes);
  ESL_ALLOC(nss_jmax, sizeof(int) * cm->nodes);

  ESL_ALLOC(nis_imin, sizeof(int) * cm->nodes);
  ESL_ALLOC(nis_imax, sizeof(int) * cm->nodes);
  ESL_ALLOC(nis_jmin, sizeof(int) * cm->nodes);
  ESL_ALLOC(nis_jmax, sizeof(int) * cm->nodes);

  ESL_ALLOC(nss_max_imin, sizeof(int) * cm->nodes);
  ESL_ALLOC(nss_min_jmax, sizeof(int) * cm->nodes);

  esl_vec_ISet(nss_imin, cm->nodes, -1);
  esl_vec_ISet(nss_imax, cm->nodes, -1);
  esl_vec_ISet(nss_jmin, cm->nodes, -1);
  esl_vec_ISet(nss_jmax, cm->nodes, -1);

  esl_vec_ISet(nis_imin, cm->nodes, -1);
  esl_vec_ISet(nis_imax, cm->nodes, -1);
  esl_vec_ISet(nis_jmin, cm->nodes, -1);
  esl_vec_ISet(nis_jmax, cm->nodes, -1);

  esl_vec_ISet(nss_max_imin, cm->nodes, -1);
  esl_vec_ISet(nss_min_jmax, cm->nodes, -1);

  /* Initialize all bands to -1. */
  esl_vec_ISet(imin, cm->M, -1);
  esl_vec_ISet(imax, cm->M, -1);
  esl_vec_ISet(jmin, cm->M, -1);
  esl_vec_ISet(jmax, cm->M, -1);

  /* We go node by node, bottom up, and fill in the bands on each
   * state for each node. Keeping track of the node split set min and max i's 
   * and j's, as well as the node insert set's
   * also because they influence all nodes above (until a BEGL or BEGR at least).
   */

  /* For match nodes (MATP, MATL, MATR):
   * First calc the split set node mins and maxes, then impose these
   * on each state v in the split set of the node, requiring that any valid
   * d resulting from the i and j bands on state v
   * is least dv = StateDelta(v).
   * This is done by ensuring that jmin[v] >= dv & jmax[v] >= dv.
   * (We don't have to worry about i as we check again when we create
   *  the d bands from the i and j bands in ij2d_bands()).
   * We really only have to enforce the StateDelta issue here so we 
   * don't run into d band on j that is 0 cells in ij2d_bands(). 
   * Alternatively, we could ignore the StateDelta() issue here, and
   * allow ij2d_bands() to modify j bands when it enforces the StateDelta()
   * issue.
   */

   for(n = (cm->nodes-1); n >= 0; n--) {
     switch (cm->ndtype[n]) { 
     case END_nd:
       /* Special case, we need to know the bands on the states
	* in the node ABOVE this one. Node above MUST be MATP, MATL
	* or MATR. For END states, the band on i = the band on j,
	* this is because d must be 0, so i must be (j+1), so its pointless
	* to allow an i value that (j+1) is not allowed to be or vice versa.
	* If the node above is MATL, we use the HMM band that maps
	* to the ML state - these correspond to bands on i. If its a MATR, 
	* we use the HMM band that maps to the MR state - these correspond
	* to bands on j. If its a MATP, we get fancy (see below).
	*/
       v = cm->nodemap[n];
       if(cm->ndtype[n-1] == MATL_nd) {
	 /* tricky. we keep the n_*m** structures ignorant of the fact that we're in
	  * an end state, i.e. we don't force a d=0 (j-i+1=0). This way when
	  * the node immediately above the end (the MATL) looks at it when its determining
	  * the correct bands on i, it doesn't get screwed up (as it would if j < i).
	  */
	 
	 /*minimum of delete and match states of node above*/
	 nss_imin[n] = (pn_min_m[cp9map->nd2lpos[n-1]] <= (pn_min_d[cp9map->nd2lpos[n-1]])) ? 
	   pn_min_m[cp9map->nd2lpos[n-1]] : (pn_min_d[cp9map->nd2lpos[n-1]]);
	 /*for the max, we must allow possibility of inserts and deletes.*/
	 nss_imax[n] = (pn_max_m[cp9map->nd2lpos[n-1]] >= pn_max_i[cp9map->nd2lpos[n-1]]) ? 
	   pn_max_m[cp9map->nd2lpos[n-1]] : pn_max_i[cp9map->nd2lpos[n-1]];
	 /* deletes max bands may always be less than match max bands...(not sure)*/
	 if(nss_imax[n] < (pn_max_d[cp9map->nd2lpos[n-1]]))
	   nss_imax[n] = (pn_max_d[cp9map->nd2lpos[n-1]]);
	 
	 nss_jmin[n] = nss_imin[n];
	 nss_jmax[n] = nss_imax[n];
	 
	 imin[v] = nss_imin[n];
	 imax[v] = nss_imax[n] + 1; /* we add 1 because we have to figure in the emission
				     * of the MATL_ML (or final MATL_IL), which would increase
				     * i by 1 potentially relative to the imax of that state.
				     */
	 jmin[v] = imin[v] - 1; /* d must be 0 for end states. */
	 jmax[v] = imax[v] - 1; /* d must be 0 for end states. */
	 
	 nss_max_imin[n] = imin[v];
	 nss_min_jmax[n] = jmax[v];
       }
       else if(cm->ndtype[n-1] == MATR_nd) {
	 /* tricky. we keep the nss_*m** structures ignorant of the fact that we're in
	  * an end state, i.e. we don't force a d=0 (j-i+1=0). This way when
	  * the node immediately above the end (the MATR) looks at it when its determining
	  * the correct bands on i, it doesn't get screwed up (as it would if j < i).
	  */
	 
	 /*minimum of delete and match states of node above */
	 nss_jmin[n] = (pn_min_m[cp9map->nd2rpos[n-1]] <= pn_min_d[cp9map->nd2rpos[n-1]]) ? 
	   pn_min_m[cp9map->nd2rpos[n-1]] : pn_min_d[cp9map->nd2rpos[n-1]];
	 /*for the max, we must allow possibility of inserts.*/
	 nss_jmax[n] = (pn_max_m[cp9map->nd2rpos[n-1]] >= pn_max_i[cp9map->nd2rpos[n-1]]) ? 
	   pn_max_m[cp9map->nd2rpos[n-1]] : pn_max_i[cp9map->nd2rpos[n-1]];
	 /* deletes max bands may always be less than match max bands...(not sure)*/
	 if(nss_jmax[n] < pn_max_d[cp9map->nd2rpos[n-1]])
	   nss_jmax[n] = pn_max_d[cp9map->nd2rpos[n-1]];
	 nss_imin[n] = nss_jmin[n];
	 nss_imax[n] = nss_jmax[n];
	 
	 jmin[v] = nss_jmin[v] - 1; /* we subtract 1 because of we have to figure 
				     * in the emission of the MATR_MR (or final MATR_IR), which would 
				     * decrease j by 1 potentially relative to jmin of that state.
				     */
	 jmax[v] = nss_jmax[n];
	 imin[v] = jmin[v] + 1; /*d (j-i+1) must be 0 for end states*/
	 imax[v] = jmax[v] + 1; /*d (j-i+1) must be 0 for end states*/
	 
	 nss_max_imin[n] = imin[v];
	 nss_min_jmax[n] = jmax[v];
       }
       else if(cm->ndtype[n-1] == MATP_nd) { 
	 /* Very rare case, only if the last bp in a stem is the last left consensus
	  * column (respecting gap_thresh) in that alignment. Does happen though, 
	  * (at least in RFAM 6.1) because the training counts for transition priors
	  * had counts for MATP_* state -> END_nd transition sets.
	  */
	 
	 /* tricky. we keep the nss_*m** structures ignorant of the fact that we're in
	  * an end state, i.e. we don't force a d=0 (j-i+1=0). This way when
	  * the node immediately above the end (the MATP) looks at it when its determining
	  * the correct bands on j, it doesn't get screwed up (as it would if j < i).
	  */
	 /*minimum of delete and match states of node above*/
	 nss_imin[n] = (pn_min_m[cp9map->nd2lpos[n-1]] <= (pn_min_d[cp9map->nd2lpos[n-1]])) ? 
	   pn_min_m[cp9map->nd2lpos[n-1]] : (pn_min_d[cp9map->nd2lpos[n-1]]);
	 /*for the max, we must allow possibility of inserts and deletes.*/
	 nss_imax[n] = (pn_max_m[cp9map->nd2lpos[n-1]] >= pn_max_i[cp9map->nd2lpos[n-1]]) ? 
	   pn_max_m[cp9map->nd2lpos[n-1]] : pn_max_i[cp9map->nd2lpos[n-1]];
	 /* deletes max bands may always be less than match max bands...(not sure)*/
	 if(nss_imax[n] < (pn_max_d[cp9map->nd2lpos[n-1]]))
	   nss_imax[n] = (pn_max_d[cp9map->nd2lpos[n-1]]);
	 
	 /*minimum of delete and match states of node above*/
	 nss_jmin[n] = (pn_min_m[cp9map->nd2rpos[n-1]] <= pn_min_d[cp9map->nd2rpos[n-1]]) ? 
	   pn_min_m[cp9map->nd2rpos[n-1]] : pn_min_d[cp9map->nd2rpos[n-1]];
	 /*for the max, we must allow possibility of inserts.*/
	 nss_jmax[n] = (pn_max_m[cp9map->nd2rpos[n-1]] >= pn_max_i[cp9map->nd2rpos[n-1]]) ? 
	   pn_max_m[cp9map->nd2rpos[n-1]] : pn_max_i[cp9map->nd2rpos[n-1]];
	 /* deletes max bands may always be less than match max bands...(not sure)*/
	 if(nss_jmax[n] < pn_max_d[cp9map->nd2rpos[n-1]])
	   nss_jmax[n] = pn_max_d[cp9map->nd2rpos[n-1]];
	 
	 /* unique situation. end's d must be 0, so we are constrained on what 
	  * i can be relative to j, and j can be relative to i, but what we want
	  * are the constraints on what i can be, and j can be. 
	  * because d=0 => j-i+1 = 0. then imin should equal = jmin + 1 and imax = jmax + 1.
	  * so we really just want to know a min over i and j, and a max over i and j.
	  * below we take min of imin and jmin (should always be imin i think) as the min, 
	  * and max of imax and jmax (should always be jmax i think) after accounting for 
	  * the possibility that a single base was just emitted left and/or right.
	  */
	 imax[v] = ((nss_imax[n] + 1) > nss_jmax[n]) ? 
	   (nss_imax[n] + 1) : nss_jmax[n];
	 imin[v] = ((nss_imin[n]) < (nss_jmin[n] - 1)) ? 
	   (nss_imin[n]) : (nss_jmin[n] - 1);
	 /* we can't have an i < i0 */
	 imin[v] = ESL_MAX(imin[v], i0);
	 imax[v] = ESL_MAX(imax[v], i0);
	 jmin[v] = imin[v] - 1; /* d must be 0 for end states. */
	 jmax[v] = imax[v] - 1; /* d must be 0 for end states. */

	 nss_max_imin[n] = imin[v];
	 nss_min_jmax[n] = jmax[v];
       }
       break;

	case MATP_nd:
	  hmm2ij_prestate_step0_initialize(n, nss_max_imin, nss_min_jmax, i0, j0);
	  hmm2ij_prestate_step1_set_node_inserts(n, nis_imin, nis_imax, nis_jmin, nis_jmax,
						 nss_imin, nss_imax, nss_jmin, nss_jmax,
						 pn_min_i, pn_max_i, cp9map);

	  hmm2ij_prestate_step2_determine_safe(n, nss_max_imin[n+1], nss_min_jmax[n+1],
					       nis_imin[n], nis_jmax[n],
					       &safe_imax, &safe_jmin);
	  hmm2ij_prestate_step3_preset_node_splits(n, nis_imin, nis_imax, nis_jmin, nis_jmax,
						   nss_imin, nss_imax, nss_jmin, nss_jmax,
						   pn_min_m, pn_max_m, pn_min_d, pn_max_d,
						   cp9map);
	  /* 6 states MATP_MP, MATP_ML, MATP_MR, MATP_D, MATP_IL, MATP_IR */
	  v = cm->nodemap[n]; /* MATP_MP */
	  /* Determine implied v bands using hmm for mapped 'direction(s)' and 
	   * next node's bands for non-mapped direction(s).
	   */
	  tmp_imin = pn_min_m[cp9map->nd2lpos[n]]; 
	  tmp_imax = pn_max_m[cp9map->nd2lpos[n]];
	  tmp_jmin = pn_min_m[cp9map->nd2rpos[n]];
	  tmp_jmax = pn_max_m[cp9map->nd2rpos[n]];
	  hmm2ij_split_state_step1_set_state_bands(v, n, tmp_imin, tmp_imax, tmp_jmin,
						   tmp_jmax, imin, imax, jmin, jmax,
						   nss_imin, nss_imax, nss_jmin, nss_jmax);
	  hmm2ij_state_step2_enforce_safe_trans(cm, v, n, imax, jmin, nss_imax, nss_jmin, safe_imax, 
	  					safe_jmin);
	  hmm2ij_state_step3_enforce_state_delta(cm, v, jmin, jmax);
	  hmm2ij_state_step4_update_safe_holders(v, n, imin[v], jmax[v], nss_max_imin, nss_min_jmax);

	  v++; /*MATP_ML*/
	  /* Determine implied v bands using hmm for mapped 'direction(s)' and 
	   * next node's bands for non-mapped direction(s).
	   */
	  tmp_imin = pn_min_m[cp9map->nd2lpos[n]]; 
	  tmp_imax = pn_max_m[cp9map->nd2lpos[n]];
	  /* 12.19.05 - trying to deal with the right delete off-by-one
	   * inverted relative to left delete issue.
	   */
	  tmp_jmin = (pn_min_d[cp9map->nd2rpos[n]] < nss_jmin[n+1]) ?
	    pn_min_d[cp9map->nd2rpos[n]] : nss_jmin[n+1];
	  tmp_jmax = (pn_max_d[cp9map->nd2rpos[n]] > nss_jmax[n+1]) ? 
	    pn_max_d[cp9map->nd2rpos[n]] : nss_jmax[n+1]; 

	  hmm2ij_split_state_step1_set_state_bands(v, n, tmp_imin, tmp_imax, tmp_jmin,
						   tmp_jmax, imin, imax, jmin, jmax,
						   nss_imin, nss_imax, nss_jmin, nss_jmax);
	  hmm2ij_state_step2_enforce_safe_trans(cm, v, n, imax, jmin, nss_imax, nss_jmin, safe_imax, 
	  					safe_jmin);
	  hmm2ij_state_step3_enforce_state_delta(cm, v, jmin, jmax);
	  hmm2ij_state_step4_update_safe_holders(v, n, imin[v], jmax[v], nss_max_imin, nss_min_jmax);
	  
	  v++; /*MATP_MR*/
	  /* this D-left state gets the delete band from the HMM node
	   * that maps to the left side.
	   */
	  tmp_imin = pn_min_d[cp9map->nd2lpos[n]]; 
	  tmp_imax = pn_max_d[cp9map->nd2lpos[n]];
	  tmp_jmin = pn_min_m[cp9map->nd2rpos[n]];
	  tmp_jmax = pn_max_m[cp9map->nd2rpos[n]];
	  hmm2ij_split_state_step1_set_state_bands(v, n, tmp_imin, tmp_imax, tmp_jmin,
						   tmp_jmax, imin, imax, jmin, jmax,
						   nss_imin, nss_imax, nss_jmin, nss_jmax);
	  hmm2ij_state_step2_enforce_safe_trans(cm, v, n, imax, jmin, nss_imax, nss_jmin, safe_imax, 
	  					safe_jmin);
	  hmm2ij_state_step3_enforce_state_delta(cm, v, jmin, jmax);
	  hmm2ij_state_step4_update_safe_holders(v, n, imin[v], jmax[v], nss_max_imin, nss_min_jmax);
	  
	  v++; /*MATP_D*/
	  tmp_imin = pn_min_d[cp9map->nd2lpos[n]]; 
	  tmp_imax = pn_max_d[cp9map->nd2lpos[n]];
	  /* 12.19.05 - trying to deal with the right delete off-by-one
	   * inverted relative to left delete issue.
	   */
	  tmp_jmin = (pn_min_d[cp9map->nd2rpos[n]] < nss_jmin[n+1]) ?
	    pn_min_d[cp9map->nd2rpos[n]] : nss_jmin[n+1];
	  tmp_jmax = (pn_max_d[cp9map->nd2rpos[n]] > nss_jmax[n+1]) ? 
	    pn_max_d[cp9map->nd2rpos[n]] : nss_jmax[n+1]; 
	  hmm2ij_split_state_step1_set_state_bands(v, n, tmp_imin, tmp_imax, tmp_jmin,
						   tmp_jmax, imin, imax, jmin, jmax,
						   nss_imin, nss_imax, nss_jmin, nss_jmax);
	  hmm2ij_state_step2_enforce_safe_trans(cm, v, n, imax, jmin, nss_imax, nss_jmin, safe_imax, 
	  					safe_jmin);
	  hmm2ij_state_step3_enforce_state_delta(cm, v, jmin, jmax);
	  hmm2ij_state_step4_update_safe_holders(v, n, imin[v], jmax[v], nss_max_imin, nss_min_jmax);
	  hmm2ij_state_step5_non_emitter_d0_hack(v, imax[v], jmin);
	  
	  v++; /*MATP_IL*/
	  /* This state maps to the insert state of HMM node cp9map->cs2hn[v][0]*/
	  tmp_imin = pn_min_i[cp9map->cs2hn[v][0]]; /* insert states can only map to 1 HMM node */
	  tmp_imax = pn_max_i[cp9map->cs2hn[v][0]]; /* insert states can only map to 1 HMM node */
	  tmp_jmin = nss_jmin[n];
	  tmp_jmax = nss_jmax[n];
	  hmm2ij_insert_state_step1_set_state_bands(v, tmp_imin, tmp_imax, tmp_jmin,
						    tmp_jmax, imin, imax, jmin, jmax);
	  /* Enforce safe transitions, this makes sure that at least one state
	   * y \in C_v is reachable from v. And further (special case for inserts)
	   * make sure that we don't consider v as a possible y.  IF we did, we might
	   * be faced with a situation where v could only transit to itself, and then
	   * we'd be in the same situation, but we may no longer be able to transit ANYWHERE
	   * including to itself.
	   */
	  hmm2ij_state_step2_enforce_safe_trans(cm, v, n, imax, jmin, nss_imax, nss_jmin, (nss_max_imin[n+1]), nss_min_jmax[n+1]);
	  hmm2ij_state_step3_enforce_state_delta(cm, v, jmin, jmax);
	  
	  v++; /*MATP_IR*/
	  /* skip detached inserts */
	  if(cp9map->cs2hn[v][0] == -1)
	    continue;
	  /* Special case, one of only two situations (other is ROOT_IR)
	   * we could have come where v is an insert, and a possible
	   * state x that we came from is an insert, but x != y (x can be the MATP_IL).
	   * So we have to determine imin and imax carefully.
	   */
	  tmp_imin = (nss_imin[n] < imin[v-1]) ? 
	    nss_imin[n] : imin[v-1];
	  tmp_imax = (nss_imax[n] > imax[v-1]) ? 
	    nss_imax[n] : imax[v-1];
	  /* This state maps to the insert state of HMM node cp9map->cs2hn[v][0]*/
	  tmp_jmin = pn_min_i[cp9map->cs2hn[v][0]]; 
	  tmp_jmax = pn_max_i[cp9map->cs2hn[v][0]];
	  hmm2ij_insert_state_step1_set_state_bands(v, tmp_imin, tmp_imax, tmp_jmin,
						    tmp_jmax, imin, imax, jmin, jmax);
	  /* Enforce safe transitions, this makes sure that at least one state
	   * y \in C_v is reachable from v. And further (special case for inserts)
	   * make sure that we don't consider v as a possible y.  IF we did, we might
	   * be faced with a situation where v could only transit to itself, and then
	   * we'd be in the same situation, but we may no longer be able to transit ANYWHERE
	   * including to itself.
	   */
	  hmm2ij_state_step2_enforce_safe_trans(cm, v, n, imax, jmin, nss_imax, nss_jmin, (nss_max_imin[n+1]), nss_min_jmax[n+1]);
	  hmm2ij_state_step3_enforce_state_delta(cm, v, jmin, jmax);
	  break;

	case MATL_nd:
	  hmm2ij_prestate_step0_initialize(n, nss_max_imin, nss_min_jmax, i0, j0);
	  hmm2ij_prestate_step1_set_node_inserts(n, nis_imin, nis_imax, nis_jmin, nis_jmax,
						 nss_imin, nss_imax, nss_jmin, nss_jmax,
						 pn_min_i, pn_max_i, cp9map);

	  hmm2ij_prestate_step2_determine_safe(n, nss_max_imin[n+1], nss_min_jmax[n+1],
					       nis_imin[n], nis_jmax[n],
					       &safe_imax, &safe_jmin);
	  hmm2ij_prestate_step3_preset_node_splits(n, nis_imin, nis_imax, nis_jmin, nis_jmax,
						   nss_imin, nss_imax, nss_jmin, nss_jmax,
						   pn_min_m, pn_max_m, pn_min_d, pn_max_d,
						   cp9map);

	  /* 3 states MATL_ML, MATL_D, MATL_IL */
	  v = cm->nodemap[n]; /* MATL_ML */
	  tmp_imin = pn_min_m[cp9map->nd2lpos[n]]; 
	  tmp_imax = pn_max_m[cp9map->nd2lpos[n]];
	  tmp_jmin = nss_jmin[n+1];
	  tmp_jmax = nss_jmax[n+1];
	  hmm2ij_split_state_step1_set_state_bands(v, n, tmp_imin, tmp_imax, tmp_jmin,
						   tmp_jmax, imin, imax, jmin, jmax,
						   nss_imin, nss_imax, nss_jmin, nss_jmax);
	  hmm2ij_state_step2_enforce_safe_trans(cm, v, n, imax, jmin, nss_imax, nss_jmin, safe_imax, 
	  					safe_jmin);
	  hmm2ij_state_step3_enforce_state_delta(cm, v, jmin, jmax);
	  hmm2ij_state_step4_update_safe_holders(v, n, imin[v], jmax[v], nss_max_imin, nss_min_jmax);

	  v++; /*MATL_D*/
	  /* this D-left state gets the delete band from the HMM node
	   * that maps to the left side.
	   */
	  tmp_imin = pn_min_d[cp9map->nd2lpos[n]]; 
	  tmp_imax = pn_max_d[cp9map->nd2lpos[n]];
	  tmp_jmin = nss_jmin[n+1];
	  tmp_jmax = nss_jmax[n+1];
	  hmm2ij_split_state_step1_set_state_bands(v, n, tmp_imin, tmp_imax, tmp_jmin,
						   tmp_jmax, imin, imax, jmin, jmax,
						   nss_imin, nss_imax, nss_jmin, nss_jmax);
	  hmm2ij_state_step2_enforce_safe_trans(cm, v, n, imax, jmin, nss_imax, nss_jmin, safe_imax, 
	  					safe_jmin);
	  hmm2ij_state_step3_enforce_state_delta(cm, v, jmin, jmax);
	  hmm2ij_state_step4_update_safe_holders(v, n, imin[v], jmax[v], nss_max_imin, nss_min_jmax);
	  hmm2ij_state_step5_non_emitter_d0_hack(v, imax[v], jmin);

	  v++; /*MATL_IL*/
	  /* skip detached inserts */
	  if(cp9map->cs2hn[v][0] == -1)
	    continue;
	  /* This state maps to the insert state of HMM node cp9map->cs2hn[v][0]*/
	  tmp_imin = pn_min_i[cp9map->cs2hn[v][0]];
	  tmp_imax = pn_max_i[cp9map->cs2hn[v][0]];
	  tmp_jmin = nss_jmin[n];
	  tmp_jmax = nss_jmax[n];

	  hmm2ij_insert_state_step1_set_state_bands(v, tmp_imin, tmp_imax, tmp_jmin,
						    tmp_jmax, imin, imax, jmin, jmax);
	  /* Enforce safe transitions, this makes sure that at least one state
	   * y \in C_v is reachable from v. And further (special case for inserts)
	   * make sure that we don't consider v as a possible y.  IF we did, we might
	   * be faced with a situation where v could only transit to itself, and then
	   * we'd be in the same situation, but we may no longer be able to transit ANYWHERE
	   * including to itself.
	   */
	  hmm2ij_state_step2_enforce_safe_trans(cm, v, n, imax, jmin, nss_imax, nss_jmin, (nss_max_imin[n+1]), nss_min_jmax[n+1]);
	  hmm2ij_state_step3_enforce_state_delta(cm, v, jmin, jmax);
	  break;

	case MATR_nd:
	  hmm2ij_prestate_step0_initialize(n, nss_max_imin, nss_min_jmax, i0, j0);
	  hmm2ij_prestate_step1_set_node_inserts(n, nis_imin, nis_imax, nis_jmin, nis_jmax,
						 nss_imin, nss_imax, nss_jmin, nss_jmax,
						 pn_min_i, pn_max_i, cp9map);

	  hmm2ij_prestate_step2_determine_safe(n, nss_max_imin[n+1], nss_min_jmax[n+1],
					       nis_imin[n], nis_jmax[n],
					       &safe_imax, &safe_jmin);
	  hmm2ij_prestate_step3_preset_node_splits(n, nis_imin, nis_imax, nis_jmin, nis_jmax,
						   nss_imin, nss_imax, nss_jmin, nss_jmax,
						   pn_min_m, pn_max_m, pn_min_d, pn_max_d,
						   cp9map);

	  /* 3 states MATR_MR, MATR_D, MATR_IR */
	  v = cm->nodemap[n]; /* MATR_MR */
	  tmp_imin = nss_imin[n+1];
	  tmp_imax = nss_imax[n+1];
	  tmp_jmin = pn_min_m[cp9map->nd2rpos[n]]; 
	  tmp_jmax = pn_max_m[cp9map->nd2rpos[n]];
	  hmm2ij_split_state_step1_set_state_bands(v, n, tmp_imin, tmp_imax, tmp_jmin,
						   tmp_jmax, imin, imax, jmin, jmax,
						   nss_imin, nss_imax, nss_jmin, nss_jmax);
	  hmm2ij_state_step2_enforce_safe_trans(cm, v, n, imax, jmin, nss_imax, nss_jmin, safe_imax, 
	  					safe_jmin);
	  hmm2ij_state_step3_enforce_state_delta(cm, v, jmin, jmax);
	  hmm2ij_state_step4_update_safe_holders(v, n, imin[v], jmax[v], nss_max_imin, nss_min_jmax);
	  
	  v++; /*MATR_D*/
	  /* this D-left state gets the delete band from the HMM node
	   * that maps to the left side.
	   */
	  tmp_imin = nss_imin[n+1];
	  tmp_imax = nss_imax[n+1];
	  /* 12.19.05 - trying to deal with the right delete off-by-one
	   * inverted relative to left delete issue.
	   */
	  tmp_jmin = (pn_min_d[cp9map->nd2rpos[n]] < nss_jmin[n+1]) ?
	    pn_min_d[cp9map->nd2rpos[n]] : nss_jmin[n+1];
	  tmp_jmax = (pn_max_d[cp9map->nd2rpos[n]] > nss_jmax[n+1]) ? 
	    pn_max_d[cp9map->nd2rpos[n]] : nss_jmax[n+1]; 
	  hmm2ij_split_state_step1_set_state_bands(v, n, tmp_imin, tmp_imax, tmp_jmin,
						   tmp_jmax, imin, imax, jmin, jmax,
						   nss_imin, nss_imax, nss_jmin, nss_jmax);
	  hmm2ij_state_step2_enforce_safe_trans(cm, v, n, imax, jmin, nss_imax, nss_jmin, safe_imax, 
	  					safe_jmin);
	  hmm2ij_state_step3_enforce_state_delta(cm, v, jmin, jmax);
	  hmm2ij_state_step4_update_safe_holders(v, n, imin[v], jmax[v], nss_max_imin, nss_min_jmax);
	  hmm2ij_state_step5_non_emitter_d0_hack(v, imax[v], jmin);

	  v++; /*MATR_IR*/
	  /* skip detached inserts */
	  if(cp9map->cs2hn[v][0] == -1)
	    continue;
	  tmp_imin = nss_imin[n];
	  tmp_imax = nss_imax[n];
	  /* This state maps to the insert state of HMM node cshn_map[v]*/
	  tmp_jmin = pn_min_i[cp9map->cs2hn[v][0]];
	  tmp_jmax = pn_max_i[cp9map->cs2hn[v][0]];
	  hmm2ij_insert_state_step1_set_state_bands(v, tmp_imin, tmp_imax, tmp_jmin,
						    tmp_jmax, imin, imax, jmin, jmax);
	  /* Enforce safe transitions, this makes sure that at least one state
	   * y \in C_v is reachable from v. And further (special case for inserts)
	   * make sure that we don't consider v as a possible y.  IF we did, we might
	   * be faced with a situation where v could only transit to itself, and then
	   * we'd be in the same situation, but we may no longer be able to transit ANYWHERE
	   * including to itself.
	   */
	  hmm2ij_state_step2_enforce_safe_trans(cm, v, n, imax, jmin, nss_imax, nss_jmin, (nss_max_imin[n+1]), nss_min_jmax[n+1]);
	  hmm2ij_state_step3_enforce_state_delta(cm, v, jmin, jmax);
	  break;

	case ROOT_nd:
	  hmm2ij_prestate_step0_initialize(n, nss_max_imin, nss_min_jmax, i0, j0);
	  hmm2ij_prestate_step1_set_node_inserts(n, nis_imin, nis_imax, nis_jmin, nis_jmax,
						 nss_imin, nss_imax, nss_jmin, nss_jmax,
						 pn_min_i, pn_max_i, cp9map);

	  hmm2ij_prestate_step2_determine_safe(n, nss_max_imin[n+1], nss_min_jmax[n+1],
					       nis_imin[n], nis_jmax[n],
					       &safe_imax, &safe_jmin);
	  hmm2ij_prestate_step3_preset_node_splits(n, nis_imin, nis_imax, nis_jmin, nis_jmax,
						   nss_imin, nss_imax, nss_jmin, nss_jmax,
						   pn_min_m, pn_max_m, pn_min_d, pn_max_d,
						   cp9map);
	  /* 3 states, ROOT_S, ROOT_IL, and ROOT_IR*/
	  v = cm->nodemap[n]; /* ROOT_S SPECIAL CASE */
	  if(doing_search) { /* we're doing search, ROOT_S doesn't necessarily emit full sequence */
	    tmp_imin = nss_imin[n+1];
	    tmp_imax = nss_imax[n+1];
	    tmp_jmin = nss_jmin[n+1];
	    tmp_jmax = nss_jmax[n+1];
	  }
	  else { /* we're doing alignment, enforce ROOT_S emits full sequence */
	    /* for now, enforce ROOT_S emits full sequence at end of the function, we'll relax this if doing_search==TRUE */
	    tmp_imin = i0;
	    tmp_imax = i0;
	    tmp_jmin = j0;
	    tmp_jmax = j0;
	  }
	  hmm2ij_split_state_step1_set_state_bands(v, n, tmp_imin, tmp_imax, tmp_jmin,
						   tmp_jmax, imin, imax, jmin, jmax,
						   nss_imin, nss_imax, nss_jmin, nss_jmax);
	  hmm2ij_state_step2_enforce_safe_trans(cm, v, n, imax, jmin, nss_imax, nss_jmin, safe_imax, 
	  					safe_jmin);
	  hmm2ij_state_step3_enforce_state_delta(cm, v, jmin, jmax);
	  hmm2ij_state_step4_update_safe_holders(v, n, imin[v], jmax[v], nss_max_imin, nss_min_jmax);
	  
	  v++; /*ROOT_IL SPECIAL CASE*/
	  /* This state maps to the insert state of HMM node cp9map->cs2hn[v][0], which is HMM node 0*/
	  if(doing_search)
	  tmp_imin =  pn_min_i[cp9map->cs2hn[v][0]]; /* should this be imin[0]? */
	  else
	    tmp_imin =  i0; /* Have to be able to transit here from ROOT_S */
	  tmp_imax = nss_imax[n+1];
	  if(doing_search) {
	    tmp_jmin = nss_jmin[n+1];
	    tmp_jmax = nss_jmax[n+1];
	  }
	  else {
	    tmp_jmin = j0; /* we never emit to the right in this state */
	    tmp_jmax = j0; /* we never emit to the right in this state */
	  }
	  hmm2ij_insert_state_step1_set_state_bands(v, tmp_imin, tmp_imax, tmp_jmin,
						    tmp_jmax, imin, imax, jmin, jmax);
	  /* Enforce safe transitions, this makes sure that at least one state
	   * y \in C_v is reachable from v. And further (special case for inserts)
	   * make sure that we don't consider v as a possible y.  IF we did, we might
	   * be faced with a situation where v could only transit to itself, and then
	   * we'd be in the same situation, but we may no longer be able to transit ANYWHERE
	   * including to itself.
	   */
	  hmm2ij_state_step2_enforce_safe_trans(cm, v, n, imax, jmin, nss_imax, nss_jmin, (nss_max_imin[n+1]), nss_min_jmax[n+1]);
	  hmm2ij_state_step3_enforce_state_delta(cm, v, jmin, jmax);

	  v++; /*ROOT_IR SPECIAL CASE analagous to ROOT_IL*/
	  if(doing_search)
	    tmp_imin = nss_imin[n+1]; /* same tmp_imin as ROOT_S */
	  else
	    tmp_imin = i0; /* we never emit to the left in this state */
	  tmp_imax = nss_imax[n+1]; 
	  tmp_jmin = nss_jmin[n+1];
	  tmp_jmax = j0; /* Have to be able to transit here from ROOT_S */
	  hmm2ij_insert_state_step1_set_state_bands(v, tmp_imin, tmp_imax, tmp_jmin,
						    tmp_jmax, imin, imax, jmin, jmax);
	  /* Enforce safe transitions, this makes sure that at least one state
	   * y \in C_v is reachable from v. And further (special case for inserts)
	   * make sure that we don't consider v as a possible y.  IF we did, we might
	   * be faced with a situation where v could only transit to itself, and then
	   * we'd be in the same situation, but we may no longer be able to transit ANYWHERE
	   * including to itself.
	   */
	  hmm2ij_state_step2_enforce_safe_trans(cm, v, n, imax, jmin, nss_imax, nss_jmin, (nss_max_imin[n+1]), nss_min_jmax[n+1]);
	  hmm2ij_state_step3_enforce_state_delta(cm, v, jmin, jmax);
	  break;
	  
	case BEGL_nd:
	  hmm2ij_prestate_step0_initialize(n, nss_max_imin, nss_min_jmax, i0, j0);
	  hmm2ij_prestate_step1_set_node_inserts(n, nis_imin, nis_imax, nis_jmin, nis_jmax,
						 nss_imin, nss_imax, nss_jmin, nss_jmax,
						 pn_min_i, pn_max_i, cp9map);

	  hmm2ij_prestate_step2_determine_safe(n, nss_max_imin[n+1], nss_min_jmax[n+1],
					       nis_imin[n], nis_jmax[n],
					       &safe_imax, &safe_jmin);
	  hmm2ij_prestate_step3_preset_node_splits(n, nis_imin, nis_imax, nis_jmin, nis_jmax,
						   nss_imin, nss_imax, nss_jmin, nss_jmax,
						   pn_min_m, pn_max_m, pn_min_d, pn_max_d,
						   cp9map);
	  /* 1 state BEGL_S */
	  v = cm->nodemap[n];
	  /* The next node MUST be a match node (MATP 
	   * specifically due to model building
	   * algorithm) or a BIF node. We derive imin, imax,
	   * jmin and jmax from that node.
	   */
	  /* Use the next nodes split set band, which
	   * will be wider of match and delete states bands
	   * for split set states in next node. 
	   */
	  tmp_imin = nss_imin[n+1];
	  tmp_imax = nss_imax[n+1];
	  tmp_jmin = nss_jmin[n+1];
	  tmp_jmax = nss_jmax[n+1];
	  hmm2ij_split_state_step1_set_state_bands(v, n, tmp_imin, tmp_imax, tmp_jmin,
						   tmp_jmax, imin, imax, jmin, jmax,
						   nss_imin, nss_imax, nss_jmin, nss_jmax);
	  hmm2ij_state_step2_enforce_safe_trans(cm, v, n, imax, jmin, nss_imax, nss_jmin, safe_imax, 
	  					safe_jmin);
	  hmm2ij_state_step3_enforce_state_delta(cm, v, jmin, jmax);
	  hmm2ij_state_step4_update_safe_holders(v, n, imin[v], jmax[v], nss_max_imin, nss_min_jmax);
	  hmm2ij_state_step5_non_emitter_d0_hack(v, imax[v], jmin);
	  break;

	case BEGR_nd:
	  hmm2ij_prestate_step0_initialize(n, nss_max_imin, nss_min_jmax, i0, j0);
	  hmm2ij_prestate_step1_set_node_inserts(n, nis_imin, nis_imax, nis_jmin, nis_jmax,
						 nss_imin, nss_imax, nss_jmin, nss_jmax,
						 pn_min_i, pn_max_i, cp9map);

	  hmm2ij_prestate_step2_determine_safe(n, nss_max_imin[n+1], nss_min_jmax[n+1],
					       nis_imin[n], nis_jmax[n],
					       &safe_imax, &safe_jmin);
	  hmm2ij_prestate_step3_preset_node_splits(n, nis_imin, nis_imax, nis_jmin, nis_jmax,
						   nss_imin, nss_imax, nss_jmin, nss_jmax,
						   pn_min_m, pn_max_m, pn_min_d, pn_max_d,
						   cp9map);
	  /* 2 states BEGR_S and BEGR_IL */
	  v = cm->nodemap[n]; /*BEGR_S*/	  
	  /* Use either the next nodes split set band, which
	   * will be wider of match and delete states bands
	   * for split set states in next node OR
	   * the band on the insert state that maps to the
	   * BEGR_IL, erring on the safe side (wider band).
	   */
	  tmp_imin = nss_imin[n+1];
	  tmp_imax = nss_imax[n+1];
	  if(pn_min_i[cp9map->cs2hn[v+1][0]] < tmp_imin)
	    tmp_imin = pn_min_i[cp9map->cs2hn[v+1][0]];
	  if(pn_max_i[cp9map->cs2hn[v+1][0]] > tmp_imax)
	    tmp_imax = pn_max_i[cp9map->cs2hn[v+1][0]];
	  tmp_jmin = nss_jmin[n+1];
	  tmp_jmax = nss_jmax[n+1];
	  hmm2ij_split_state_step1_set_state_bands(v, n, tmp_imin, tmp_imax, tmp_jmin,
						   tmp_jmax, imin, imax, jmin, jmax,
						   nss_imin, nss_imax, nss_jmin, nss_jmax);
	  hmm2ij_state_step2_enforce_safe_trans(cm, v, n, imax, jmin, nss_imax, nss_jmin, safe_imax, 
	  					safe_jmin);
	  hmm2ij_state_step3_enforce_state_delta(cm, v, jmin, jmax);
	  hmm2ij_state_step4_update_safe_holders(v, n, imin[v], jmax[v], nss_max_imin, nss_min_jmax);
	  hmm2ij_state_step5_non_emitter_d0_hack(v, imax[v], jmin);

	  v++; /*BEGR_IL*/
	  /* This state maps to the insert state of HMM node cp9map->cs2hn[v][0]*/
	  tmp_imin = pn_min_i[cp9map->cs2hn[v][0]];
	  tmp_imax = pn_max_i[cp9map->cs2hn[v][0]];
	  tmp_jmin = nss_jmin[n+1];
	  tmp_jmax = nss_jmax[n+1];
	  hmm2ij_insert_state_step1_set_state_bands(v, tmp_imin, tmp_imax, tmp_jmin,
						    tmp_jmax, imin, imax, jmin, jmax);
	  /* Enforce safe transitions, this makes sure that at least one state
	   * y \in C_v is reachable from v. And further (special case for inserts)
	   * make sure that we don't consider v as a possible y.  IF we did, we might
	   * be faced with a situation where v could only transit to itself, and then
	   * we'd be in the same situation, but we may no longer be able to transit ANYWHERE
	   * including to itself.
	   */
	  hmm2ij_state_step2_enforce_safe_trans(cm, v, n, imax, jmin, nss_imax, nss_jmin, (nss_max_imin[n+1]), nss_min_jmax[n+1]);
	  hmm2ij_state_step3_enforce_state_delta(cm, v, jmin, jmax);
	  break;

	case BIF_nd:
	  hmm2ij_prestate_step0_initialize(n, nss_max_imin, nss_min_jmax, i0, j0);

	  /* 1 state BIF_B */
	  v = cm->nodemap[n]; /*BIF_B*/
	  /* The only two connected states are BEGL_S and BEGR_S.
	   * We can derive our imin, imax, jmin, and jmax from 
	   * those two states.
	   * cm->cfirst[v] is the state index of the left child.
	   * cm->cnum[v] is the state index of the right child.
	   */
	  nis_imin[n] = imin[cm->cfirst[v]];
	  nis_imax[n] = imax[cm->cfirst[v]];
	  nis_jmin[n] = jmin[cm->cnum[v]];
	  nis_jmax[n] = jmax[cm->cnum[v]];

	  nss_imin[n] = imin[cm->cfirst[v]];
	  nss_imax[n] = imax[cm->cfirst[v]];
	  nss_jmin[n] = jmin[cm->cnum[v]];
	  nss_jmax[n] = jmax[cm->cnum[v]];

	  hmm2ij_prestate_step2_determine_safe(n, nss_max_imin[n+1], nss_min_jmax[n+1],
					       nis_imin[n], nis_jmax[n],
					       &safe_imax, &safe_jmin);
	  tmp_imin = imin[cm->cfirst[v]];
	  tmp_imax = imax[cm->cfirst[v]];
	  tmp_jmin = jmin[cm->cnum[v]];
	  tmp_jmax = jmax[cm->cnum[v]];
	  hmm2ij_split_state_step1_set_state_bands(v, n, tmp_imin, tmp_imax, tmp_jmin,
						   tmp_jmax, imin, imax, jmin, jmax,
						   nss_imin, nss_imax, nss_jmin, nss_jmax);
	  hmm2ij_state_step2_enforce_safe_trans(cm, v, n, imax, jmin, nss_imax, nss_jmin, safe_imax, 
	  					safe_jmin);
	  hmm2ij_state_step3_enforce_state_delta(cm, v, jmin, jmax);
	  hmm2ij_state_step4_update_safe_holders(v, n, imin[v], jmax[v], nss_max_imin, nss_min_jmax);
	  hmm2ij_state_step5_non_emitter_d0_hack(v, imax[v], jmin);
	  break;
	}
    }

   /* Tie up some loose ends: 
    * 1. Ensure that all valid i are >= i0 and all valid j are <= j0
    * 2. Ensure all bands have bandwidth >= 0 (see code) 
    * 3. Set detached inserts states to imin=imax=jmin=jmax=i0 to avoid 
    *    problems in downstream functions. These states WILL NEVER BE ENTERED 
    * 4. Do a quick check to make sure we've assigned the bands
    *    on i and j for all states to positive values (none were
    *    left as -1 EXCEPT for end states which should have i bands left as -1).
    * 5. Ensure imin[0] <= imin[v] for all v and jmax[0] >= jmax[v] for all v.
    * 6. If doing_search==TRUE, rewrite the bands on the 
    *    ROOT_S state so they allow any possible transition to a child
    *    that the child's bands would allow.
    */

   /* 1. Ensure that all valid i are >= i0 and all valid j are <= j0 */
   for(v = 0; v < cm->M; v++) {
     imin[v] = ESL_MAX(imin[v], i0); /* imin[v] can't be less than i0 */
     imax[v] = ESL_MAX(imax[v], i0); /* imax[v] can't be less than i0 */
     
     imin[v] = ESL_MIN(imin[v], j0); /* imin[v] can't be more than j0 */
     imax[v] = ESL_MIN(imax[v], j0); /* imax[v] can't be more than j0 */
     
     imax[v] = ESL_MIN(imax[v], j0); /* imax[v] can't be more than j0 */
     
     jmin[v] = ESL_MIN(jmin[v], j0); /* jmin[v] can't be more than j0 */
     jmax[v] = ESL_MIN(jmax[v], j0); /* jmax[v] can't be more than j0 */
     
     jmin[v] = ESL_MAX(jmin[v], i0); /* jmin[v] can't be less than i0 */
     jmax[v] = ESL_MAX(jmax[v], i0); /* jmax[v] can't be less than i0 */
     
     /* 2. Ensure all bands have bandwidth >= 0 
      * Ensure: jmax[v] - jmin[v] + 1 >= 0 
      *         imax[v] - imin[v] + 1 >= 0 
      * jmax[v] - jmin[v] + 1 == 0 means there are no valid j's for state v,
      * so state v is not allowed to be in the parse, we allow this (maybe we shouldn't)
      */
     imax[v] = ESL_MAX(imax[v], imin[v]-1);
     jmin[v] = ESL_MIN(jmin[v], jmax[v]+1);
     
     /* 3. Set detached inserts states to imin=imax=jmin=jmax=i0 to avoid 
      *    problems in downstream functions. These states WILL NEVER BE ENTERED 
      */
     if(cm->sttype[v+1] == E_st) imin[v] = imax[v] = jmin[v] = jmax[v] = i0;
     
     /* 4. Do a quick check to make sure we've assigned the bands
      *    on i and j for all states to positive values (none were
      *    left as -1 EXCEPT for end states which should have i bands left as -1).
      */
     ESL_DASSERT1((! ((cm->sttype[v] != E_st) && (imin[v] == -1))));
     ESL_DASSERT1((! ((cm->sttype[v] != E_st) && (imax[v] == -1))));
     ESL_DASSERT1((! ((cm->sttype[v] != E_st) && (jmin[v] == -1))));
     ESL_DASSERT1((! ((cm->sttype[v] != E_st) && (jmax[v] == -1))));

     /* 5. Ensure imin[0] <= imin[v] for all v and jmax[0] >= jmax[v] for all v. */
     imin[0] = ESL_MIN(imin[0], imin[v]);
     jmax[0] = ESL_MAX(jmax[0], jmax[v]);
   }
   
   /* 6. If doing_search==TRUE, rewrite the bands on the 
    *    ROOT_S state so they allow any possible transition to a child
    *    that the child's bands would allow.
    */
   if(doing_search) { 
     /* First look at children of 0 (these probs will be 0. if local begins on, but it doesn't matter for our purposes here) */
     for (yoffset = 0; yoffset < cm->cnum[0]; yoffset++) {
       y = cm->cnum[0] + yoffset;
       imin[0] = ESL_MIN(imin[0], imin[y]);
       imax[0] = ESL_MAX(imax[0], imax[y]);
       jmin[0] = ESL_MIN(jmin[0], jmin[y]);
       jmax[0] = ESL_MAX(jmax[0], jmax[y]);
     }
     /* now for possible local begins */
     if(cm->flags & CMH_LOCAL_BEGIN) {
       for (y = 1; y < cm->M; y++) {
	 if(NOT_IMPOSSIBLE(cm->beginsc[y])) { 
	   imin[0] = ESL_MIN(imin[0], imin[y]);
	   imax[0] = ESL_MAX(imax[0], imax[y]);
	   jmin[0] = ESL_MIN(jmin[0], jmin[y]);
	   jmax[0] = ESL_MAX(jmax[0], jmax[y]);
	 }
       }
     }
   }
  /* Final, exceedingly rare, special case */
  if(i0 == j0) { /* special case that breaks DP recursion for MP states
		  * b/c target seq is length 1, and all MPs are impossible,
		  * yet above code just forced jmin[v] <= j0 and jmax[v] <= j0,
		  * which says that MPs are possible.
		  */
    for(v = 0; v < cm->M; v++) {
      if(cm->sttype[v] == MP_st) { 
	jmin[v] = j0+1;
	jmax[v] = j0;
	/* now 'for (j = jmin[v]; j <= jmax[v]; j++)' { loops will never be entered, b/c jmin[v] == 2, jmax[v] == 1 */
      }
    }
  }
    
#if 0
  /* OLD CODE EPN, Fri Dec 21 09:14:32 2007 */
   /* Tie up some loose ends: 
    * 1. Set detached inserts states to imin=imax=jmin=jmax=i0 to avoid 
    *    problems in downstream functions. These states WILL NEVER BE ENTERED 
    * 2. Do a quick check to make sure we've assigned the bands
    *    on i and j for all states to positive values (none were
    *    left as -1 EXCEPT for end states which should have i bands left as -1).
    * 3. Ensure that all *max[v] and *min[v] values are <= L, values greater
    *    than this don't make sense.
    */

  for(v = 0; v < cm->M; v++) {
    /* set bands for detached inserts */
    if(cm->sttype[v+1] == E_st) imin[v] = imax[v] = jmin[v] = jmax[v] = i0;

    /* Ensure: for all i imin[v]..i..imax[v]
     *             i0 <= i <= j0+1
     *         for all j jmin[v]..j..jmax[v]
     *             i0 <= j <= j0
     * Note: i can be j0+1 to allow delete states to be entered with 
     * d = 0, after the entire seq has been emitted.
     */
    imin[v] = ESL_MAX(imin[v], i0);
    imin[v] = ESL_MIN(imin[v], j0+1);
    imax[v] = ESL_MAX(imax[v], i0);
    imax[v] = ESL_MIN(imax[v], j0+1);
    jmin[v] = ESL_MAX(jmin[v], i0);
    jmin[v] = ESL_MIN(jmin[v], j0);
    jmax[v] = ESL_MAX(jmax[v], i0);
    jmax[v] = ESL_MIN(jmax[v], j0);

    /* Ensure: for all v imin[v] >= imin[0],
     *                   jmax[v] <= jmax[0].
     */
    imin[v] = ESL_MAX(imin[v], imin[0]);
    imax[v] = ESL_MAX(imax[v], imin[0]);
    jmax[v] = ESL_MIN(jmax[v], jmax[0]);
    jmin[v] = ESL_MIN(jmin[v], jmax[0]);

    /* Ensure: jmax[v] - jmin[v] + 1 >= 0 
     *         imax[v] - imin[v] + 1 >= 0 
     * jmax[v] - jmin[v] + 1 == 0 means there are no valid j's for state v,
     * so state v is not allowed to be in the parse, we allow this (maybe we shouldn't)
     */
    imin[v] = ESL_MIN(imin[v], imax[v]+1);
    jmin[v] = ESL_MIN(jmin[v], jmax[v]+1);

    ESL_DASSERT1((! ((cm->sttype[v] != E_st) && (imin[v] == -1))));
    ESL_DASSERT1((! ((cm->sttype[v] != E_st) && (imax[v] == -1))));
    ESL_DASSERT1((! ((cm->sttype[v] != E_st) && (jmin[v] == -1))));
    ESL_DASSERT1((! ((cm->sttype[v] != E_st) && (jmax[v] == -1))));
  }
#endif

  /* debug_print_ij_bands(cm); */

  free(nss_imin);
  free(nss_imax);
  free(nss_jmin);
  free(nss_jmax);
  free(nis_imin);
  free(nis_imax);
  free(nis_jmin);
  free(nis_jmax); 
  free(nss_max_imin);
  free(nss_min_jmax);
  return eslOK;

 ERROR:
  ESL_FAIL(status, errbuf, "Memory allocation error.\n");
}

/**************************************************************************
 * Helper functions for *_cp9_HMM2ijBands_OLD() 
 *  hmm2ij_prestate_step0_initialize()
 *  hmm2ij_prestate_step1_set_node_inserts()
 *  hmm2ij_prestate_step2_determine_safe()
 *  hmm2ij_prestate_step3_preset_node_splits()
 *  hmm2ij_split_state_step1_set_state_bands()
 *  hmm2ij_insert_state_step1_set_state_bands()
 *  hmm2ij_state_step2_enforce_safe_trans()
 *  hmm2ij_state_step5_non_emitter_d0_hack()
 */

/*****************************************************************************
 * EPN 12.21.05
 * Function: hmm2ij_prestate_step0_initialize
 *
 * Purpose:  cp9_HMM2ijBands_OLD*() function helper function. 
 * 
 *****************************************************************************/
void 
hmm2ij_prestate_step0_initialize(int n, int *nss_max_imin, int *nss_min_jmax, int i0, int j0)
{
  nss_max_imin[n] = i0-1;
  nss_min_jmax[n] = j0;
}

/*****************************************************************************
 * EPN 12.21.05
 * Function: hmm2ij_prestate_step1_set_node_inserts
 *
 * Purpose:  cp9_HMM2ijBands_OLD*() function helper function. 
 * 
 *****************************************************************************/
void 
hmm2ij_prestate_step1_set_node_inserts(int n, int *nis_imin, int *nis_imax, 
				       int *nis_jmin, int *nis_jmax,
				       int *nss_imin, int *nss_imax, 
				       int *nss_jmin, int *nss_jmax,
				       int *pn_min_i, int *pn_max_i, 
				       CP9Map_t *cp9map)

{
  if(cp9map->nd2lpos[n] != -1)
    {  
      nis_imin[n] = pn_min_i[cp9map->nd2lpos[n]];
      nis_imax[n] = pn_max_i[cp9map->nd2lpos[n]];
    }
  else
    {
      nis_imin[n] = nss_imin[n+1];
      nis_imax[n] = nss_imax[n+1];
    }
  if(cp9map->nd2rpos[n] != -1)
    {  
      nis_jmin[n] = pn_min_i[cp9map->nd2rpos[n]];
      nis_jmax[n] = pn_max_i[cp9map->nd2rpos[n]];
    }
  else
    {
      nis_jmin[n] = nss_jmin[n+1];
      nis_jmax[n] = nss_jmax[n+1];
    }
}
/*****************************************************************************
 * EPN 12.21.05
 * Function: hmm2ij_prestate_step1_set_node_inserts
 *
 * Purpose:  cp9_HMM2ijBands_OLD*() function helper function. 
 * 
 *****************************************************************************/
void 
hmm2ij_prestate_step2_determine_safe(int n, 	
				     int nss_max_imin_np1, int nss_min_jmax_np1,
				     int nis_imin_n, 
				     int nis_jmax_n,
				     int *safe_imax, int *safe_jmin)
{
  *safe_imax = (nss_max_imin_np1 < nis_imin_n) ? 
    nss_max_imin_np1 : nis_imin_n;
  *safe_jmin = (nss_min_jmax_np1 > nis_jmax_n) ? 
    nss_min_jmax_np1 : nis_jmax_n;
}
/*****************************************************************************
 * EPN 12.21.05
 * Function: hmm2ij_prestate_step1_set_node_inserts
 *
 * Purpose:  cp9_HMM2ijBands_OLD*() function helper function. 
 * 
 *****************************************************************************/
void 
hmm2ij_prestate_step3_preset_node_splits(int n, int *nis_imin, int *nis_imax, 
					 int *nis_jmin, int *nis_jmax,
					 int *nss_imin, int *nss_imax, 
					 int *nss_jmin, int *nss_jmax,
					 int *pn_min_m, int *pn_max_m, 
					 int *pn_min_d, int *pn_max_d, 
					 CP9Map_t *cp9map)
{
  if(cp9map->nd2lpos[n] != -1)
    {  
      nss_imin[n] = (pn_min_m[cp9map->nd2lpos[n]] < (pn_min_d[cp9map->nd2lpos[n]])) ?
	pn_min_m[cp9map->nd2lpos[n]] : (pn_min_d[cp9map->nd2lpos[n]]);
      nss_imax[n] = (pn_max_m[cp9map->nd2lpos[n]] > (pn_max_d[cp9map->nd2lpos[n]])) ?
	pn_max_m[cp9map->nd2lpos[n]] : (pn_max_d[cp9map->nd2lpos[n]]);
    }
  else
    {
      nss_imin[n] = nss_imin[n+1];
      nss_imax[n] = nss_imax[n+1];
    }
  if(cp9map->nd2rpos[n] != -1)
    {  
      nss_jmin[n] = (pn_min_m[cp9map->nd2rpos[n]] < pn_min_d[cp9map->nd2rpos[n]]) ?
	pn_min_m[cp9map->nd2rpos[n]] : pn_min_d[cp9map->nd2rpos[n]];
      nss_jmax[n] = (pn_max_m[cp9map->nd2rpos[n]] > pn_max_d[cp9map->nd2rpos[n]]) ?
	pn_max_m[cp9map->nd2rpos[n]] : pn_max_d[cp9map->nd2rpos[n]];
    }
  else
    {
      nss_jmin[n] = nss_jmin[n+1];
      nss_jmax[n] = nss_jmax[n+1];
    }
}

/*****************************************************************************
 * EPN 12.21.05
 * Function: hmm2ij_split_state_step1_set_state_bands
 *
 * Purpose:  cp9_HMM2ijBands_OLD*() function helper function. 
 * 
 *****************************************************************************/
void 
hmm2ij_split_state_step1_set_state_bands(int v, int n, 
					 int tmp_imin, int tmp_imax, 
					 int tmp_jmin, int tmp_jmax,
					 int *imin, int *imax, int *jmin, int *jmax,
					 int *nss_imin, int *nss_imax,
					 int *nss_jmin, int *nss_jmax)
{
  imin[v] = tmp_imin;
  imax[v] = tmp_imax;
  jmin[v] = tmp_jmin;
  jmax[v] = tmp_jmax;
  if(imin[v] < nss_imin[n])
    nss_imin[n] = imin[v];
  if(imax[v] > nss_imax[n])
    nss_imax[n] = imax[v];
  if(jmin[v] < nss_jmin[n])
    nss_jmin[n] = jmin[v];
  if(jmax[v] > nss_jmax[n])
    nss_jmax[n] = jmax[v];

}
/*****************************************************************************
 * EPN 12.21.05
 * Function: hmm2ij_prestate_step1_set_node_inserts
 *
 * Purpose:  cp9_HMM2ijBands_OLD*() function helper function. 
 * 
 *****************************************************************************/
void hmm2ij_insert_state_step1_set_state_bands(int v,
					       int tmp_imin, int tmp_imax, 
					       int tmp_jmin, int tmp_jmax,
					       int *imin, int *imax, int *jmin, int *jmax)
{
  imin[v] = tmp_imin;
  imax[v] = tmp_imax;
  jmin[v] = tmp_jmin;
  jmax[v] = tmp_jmax;
}
/*****************************************************************************
 * EPN 12.21.05
 * Function: hmm2ij_state_step2_enforce_safe_trans
 *
 * Purpose:  cp9_HMM2ijBands_OLD*() function helper function. 
 * 
 *****************************************************************************/
void 
hmm2ij_state_step2_enforce_safe_trans(CM_t *cm, int v, int n, int *imax, int *jmin,
				      int *nss_imax, int *nss_jmin, 
				      int safe_imax, int safe_jmin)
{
  int dv_l;
  int dv_r;
  if((cm->sttype[v] == ML_st) ||
     (cm->sttype[v] == IL_st) ||
     (cm->sttype[v] == MP_st))     
    dv_l = 1;
  else
    dv_l = 0;
  if((cm->sttype[v] == MR_st) ||
     (cm->sttype[v] == IR_st) ||
     (cm->sttype[v] == MP_st))     
    dv_r = 1;
  else
    dv_r = 0;
  if(imax[v] < safe_imax - dv_l)
    {
      imax[v] = safe_imax - dv_l;
      if(imax[v] > nss_imax[n]) 
	nss_imax[n] = imax[v];
    }
  if(jmin[v] > safe_jmin + dv_r)
    {
      jmin[v] = safe_jmin + dv_r;
      if(jmin[v] < nss_jmin[n])
	nss_jmin[n] = jmin[v];
    }
}

/*****************************************************************************
 * EPN 12.21.05
 * Function: hmm2ij_state_step3_enforce_state_delta
 *
 * Purpose:  cp9_HMM2ijBands_OLD*() function helper function. 
 * 
 *****************************************************************************/
void 
hmm2ij_state_step3_enforce_state_delta(CM_t *cm, int v, int *jmin, int *jmax)
{
  int dv_l;
  int dv_r;
  if((cm->sttype[v] == ML_st) ||
     (cm->sttype[v] == IL_st) ||
     (cm->sttype[v] == MP_st))     
    dv_l = 1;
  else
    dv_l = 0;
  if((cm->sttype[v] == MR_st) ||
     (cm->sttype[v] == IR_st) ||
     (cm->sttype[v] == MP_st))     
    dv_r = 1;
  else
    dv_r = 0;
  if(jmin[v] < (dv_l + dv_r))
     jmin[v] = dv_l + dv_r;
  if(jmax[v] < (dv_l + dv_r))
    jmax[v] = dv_l + dv_r;
}
/*****************************************************************************
 * EPN 12.21.05
 * Function: hmm2ij_state_step4_update_safe_holders
 *
 * Purpose:  cp9_HMM2ijBands_OLD*() function helper function. 
 * 
 *****************************************************************************/
void
hmm2ij_state_step4_update_safe_holders(int v, int n, int imin_v, int jmax_v, int *nss_max_imin, 
				       int *nss_min_jmax)
{
  if(imin_v > nss_max_imin[n])
    nss_max_imin[n] = imin_v;
  if(jmax_v < nss_min_jmax[n])
    nss_min_jmax[n] = jmax_v;
}

/*****************************************************************************
 * EPN 12.21.05
 * Function: hmm2ij_state_step5_non_emitter_d0_hack
 *
 * Purpose:  cp9_HMM2ijBands_OLD*() function helper function. 
 * 
 *****************************************************************************/
void
hmm2ij_state_step5_non_emitter_d0_hack(int v, int imax_v, int *jmin)
{
  /* allow for possibility that d=0 for delete states*/
  if(jmin[v] <= imax_v && jmin[v] > 0)
    jmin[v]--;
  /* if imax = L, allow possibility for 
  if(imax[v] == Limax_v && jmin[v] > 0)
  jmin[v]--;*/
}

/* Function: cp9_ShiftCMBands()
 *
 * Description: Given a CM with a valid cm->cp9b CP9 bands object 
 *              calculated for a sequence in coordinates 1..i..j..L,
 *              subtract a fixed offset (i-1) from all CM positions
 *              in cp9b (cp9b->imin, cp9b->imax, cp9b->jmin, cp9b->jmax)
 *              so the bands will now pertain to the same hit if
 *              its coordinates were shifted to 1..j-i+1. This is used
 *              prior to alignment of a pre-defined hit from i..j
 *              using bands calculated when i..j was within its larger
 *              context of 1..i..j..L. During alignment hits always
 *              start at position 1. 
 *
 *              Because only positions i..j are possible in the subsequent
 *              alignment, bands that allow residues before i or after
 *              j are tightened to only include within i..j. This will
 *              make states that were possible to reach only with residues
 *              before i or after j now impossible to reach.
 *
 *              Once all i and j bands are updated, ij2d_bands()
 *              is used to update the d bands. 
 *
 *              NOTE: after calling this function cp9b will fail
 *              a cp9_ValidateBands() function call.
 *
 * Args:        CM - the CM, with a valid cm->cp9b CP9Bands_t object
 *              i  - first position of hit, this is the offset
 *              j  - final position of hit, used only to determine hit length
 * Returns: (void) 
 */
void 
cp9_ShiftCMBands(CM_t *cm, int i, int j, int do_trunc)
{
  int v;
  int ip = i-1;
  int Lp = j-i+1;
  int sd, sdl, sdr;
  int min_i, max_i, min_j, max_j;

#if eslDEBUGLEVEL >= 1   
  printf("#DEBUG: cp9_ShiftCMBands(), i: %d j: %d Lp: %d\n", i, j, Lp);
#endif

  for(v = 0; v < cm->M; v++) { 
    sd  = StateDelta(cm->sttype[v]);
    sdl = StateLeftDelta(cm->sttype[v]);
    sdr = StateRightDelta(cm->sttype[v]);
    if(cm->cp9b->imin[v] > 0) { /* state is currently possible to reach */
      min_i = 1;
      max_i = do_trunc ? Lp+1-ESL_MAX(sdl, sdr) : Lp+1-sd;
      /* careful! if do_trunc, d can be 1 for MP states, so i can be
       * at most Lp. Note: d can't be 0 for ML/IL in R mode, MR/IR in
       * L mode even though you might think it could be. We'll always
       * do a truncated begin with d=1 for L,R marginal alignments. 
       *
       * If ! do_trunc, then d must be at least sd for all states, hence 
       * the max i of Lp+1-sd. 
       *
       * This is bug i37, one of the two bugs in 1.1rc2, which previously
       * had this as 'max_i = Lp'.
       */

      min_j = do_trunc ? ESL_MAX(sdl, sdr) : sd; 
      max_j = ESL_MAX(Lp, min_j);
      /* if (do_trunc) d can be 1 for MP states, this is why we use
       * ESL_MAX() call for min_j above.  Note: d can't be 0 for ML/IL
       * in R mode, MR/IR in L mode even though you might think it
       * could be. We'll always do a truncated begin with d=1 for L,R
       * marginal alignments. */

      cm->cp9b->imin[v] = ESL_MAX(cm->cp9b->imin[v] - ip, min_i); 
      cm->cp9b->imax[v] = ESL_MIN(cm->cp9b->imax[v] - ip, max_i);

      cm->cp9b->jmin[v] = ESL_MAX(cm->cp9b->jmin[v] - ip, min_j); 
      cm->cp9b->jmax[v] = ESL_MIN(cm->cp9b->jmax[v] - ip, max_j);

      if(cm->cp9b->imax[v] <  min_i || cm->cp9b->jmax[v] < min_j || 
	 cm->cp9b->imin[v] >  max_i || cm->cp9b->jmin[v] > max_j) { 
	/* this state is now impossible to reach */
	cm->cp9b->imin[v] = cm->cp9b->jmin[v] = -1;
	cm->cp9b->imax[v] = cm->cp9b->jmax[v] = -2;
      }
    }	
  }
  ij2d_bands(cm, cm->cp9b, do_trunc, 0);
  /* Note that this will not update hdmin bands that are no longer within jmin..jmax, that's okay */

  return;
}

/* Function: cp9_CloneBands()
 *
 * Description: Clone a CP9Bands_t *cp9b object and return it.
 *
 * Args:    cp9b - the CP9Bands_t object to clone
 *
 * Returns: the clone CP9Bands_t object.
 */
CP9Bands_t *
cp9_CloneBands(CP9Bands_t *src_cp9b, char *errbuf) 
{
  int status;
  CP9Bands_t *dest_cp9b = NULL;
  dest_cp9b = AllocCP9Bands(src_cp9b->cm_M, src_cp9b->hmm_M);

  esl_vec_ICopy(src_cp9b->pn_min_m,  src_cp9b->hmm_M+1, dest_cp9b->pn_min_m);
  esl_vec_ICopy(src_cp9b->pn_max_m,  src_cp9b->hmm_M+1, dest_cp9b->pn_max_m);
  esl_vec_ICopy(src_cp9b->pn_min_i,  src_cp9b->hmm_M+1, dest_cp9b->pn_min_i);
  esl_vec_ICopy(src_cp9b->pn_max_i,  src_cp9b->hmm_M+1, dest_cp9b->pn_max_i);
  esl_vec_ICopy(src_cp9b->pn_min_d,  src_cp9b->hmm_M+1, dest_cp9b->pn_min_d);
  esl_vec_ICopy(src_cp9b->pn_max_d,  src_cp9b->hmm_M+1, dest_cp9b->pn_max_d);
  esl_vec_DCopy(src_cp9b->sum_pn_m, src_cp9b->hmm_M+1, dest_cp9b->sum_pn_m);
  esl_vec_DCopy(src_cp9b->sum_pn_i, src_cp9b->hmm_M+1, dest_cp9b->sum_pn_i);
  esl_vec_DCopy(src_cp9b->sum_pn_d, src_cp9b->hmm_M+1, dest_cp9b->sum_pn_d);
  esl_vec_DCopy(src_cp9b->occ,      src_cp9b->hmm_M+1, dest_cp9b->occ);

  dest_cp9b->sp1 = src_cp9b->sp1;
  dest_cp9b->ep1 = src_cp9b->ep1;
  dest_cp9b->sp2 = src_cp9b->sp2;
  dest_cp9b->ep2 = src_cp9b->ep2;

  dest_cp9b->thresh1 = src_cp9b->thresh1;
  dest_cp9b->thresh2 = src_cp9b->thresh2;
  dest_cp9b->aln_unscaled = src_cp9b->aln_unscaled;
  dest_cp9b->hmm_sc  = src_cp9b->hmm_sc;

  dest_cp9b->Rmarg_imin = src_cp9b->Rmarg_imin;
  dest_cp9b->Rmarg_imax = src_cp9b->Rmarg_imax;
  dest_cp9b->Lmarg_jmin = src_cp9b->Lmarg_jmin;
  dest_cp9b->Lmarg_jmax = src_cp9b->Lmarg_jmax;
  dest_cp9b->im_widened    = src_cp9b->im_widened;
  dest_cp9b->endhull_retry = src_cp9b->endhull_retry;

  esl_vec_ICopy(src_cp9b->Jvalid, (src_cp9b->cm_M+1), dest_cp9b->Jvalid);
  esl_vec_ICopy(src_cp9b->Lvalid, (src_cp9b->cm_M+1), dest_cp9b->Lvalid);
  esl_vec_ICopy(src_cp9b->Rvalid, (src_cp9b->cm_M+1), dest_cp9b->Rvalid);
  esl_vec_ICopy(src_cp9b->Tvalid, (src_cp9b->cm_M+1), dest_cp9b->Tvalid);

  esl_vec_ICopy(src_cp9b->imin, src_cp9b->cm_M, dest_cp9b->imin);
  esl_vec_ICopy(src_cp9b->imax, src_cp9b->cm_M, dest_cp9b->imax);
  esl_vec_ICopy(src_cp9b->jmin, src_cp9b->cm_M, dest_cp9b->jmin);
  esl_vec_ICopy(src_cp9b->jmax, src_cp9b->cm_M, dest_cp9b->jmax);

  /* Brief 26_0430-157: d-bands are recomputed on demand from hd_dn[] (no flat
   * hdmin_mem/hdmax_mem to copy). Clone hd_dn[] plus the size bookkeeping. */
  esl_vec_ICopy(src_cp9b->hd_dn, src_cp9b->cm_M, dest_cp9b->hd_dn);
  dest_cp9b->hd_needed  = src_cp9b->hd_needed;
  dest_cp9b->hd_alloced = src_cp9b->hd_alloced;

  esl_vec_ICopy(src_cp9b->safe_hdmin, src_cp9b->cm_M, dest_cp9b->safe_hdmin);
  esl_vec_ICopy(src_cp9b->safe_hdmax, src_cp9b->cm_M, dest_cp9b->safe_hdmax);

  dest_cp9b->tau = src_cp9b->tau;

  return dest_cp9b;

 ERROR: 
  if(dest_cp9b != NULL) FreeCP9Bands(dest_cp9b);
  return NULL;
}

/* Function:  cp9_AlignThresh1()
 * Incept:    EPN, Thu Nov 26 2026 (w/Claude)
 *
 * Purpose:   Return the threshold the start/end predictors compare node
 *            occupancies with for sp1 and ep1 ('maybe used' nodes) when
 *            aligning, for cp9b->thresh1 == <t1>: <t1> scaled by
 *            CP9BANDS_ALN_THRESH1 / DEFAULT_CP9BANDS_THRESH1, so the
 *            default thresh1 gives CP9BANDS_ALN_THRESH1 and each band
 *            tightening step (thresh1 += DELTA_CP9BANDS_THRESH1) moves it
 *            in proportion. Search compares with <t1> itself.
 */
double
cp9_AlignThresh1(double t1)
{
  return t1 * (CP9BANDS_ALN_THRESH1 / DEFAULT_CP9BANDS_THRESH1);
}

/* Function:  cp9_AlignThresh2()
 * Incept:    EPN, Thu Nov 26 2026 (w/Claude)
 *
 * Purpose:   Return the threshold the start/end predictors compare node
 *            occupancies with for sp2 and ep2 ('likely used' nodes) when
 *            aligning, for cp9b->thresh2 == <t2>: the margin 1 - <t2> is
 *            scaled by (1 - CP9BANDS_ALN_THRESH2) / (1 -
 *            DEFAULT_CP9BANDS_THRESH2), so the default thresh2 gives
 *            CP9BANDS_ALN_THRESH2 and each band tightening step (thresh2
 *            -= DELTA_CP9BANDS_THRESH2, to MIN_CP9BANDS_THRESH2) moves it
 *            in proportion: with 0.999, by 0.0005 per step down to
 *            0.9875 (brief 26_0821-218; tuned with this scaling). Search
 *            compares with <t2> itself.
 */
double
cp9_AlignThresh2(double t2)
{
  return 1. - (1. - t2) * ((1. - CP9BANDS_ALN_THRESH2) / (1. - DEFAULT_CP9BANDS_THRESH2));
}

/* Function:  cp9_AlignThresh2Used()
 * Incept:    EPN, Fri Nov 27 2026 (w/Claude)
 *
 * Purpose:   Return the thresh2 the start/end predictor compares node
 *            occupancies with when aligning with the bands in <cp9b>:
 *            cp9_AlignThresh2(cp9b->thresh2), or cp9b->thresh2 itself if
 *            the band tightening's second grid set cp9b->aln_unscaled
 *            (see iterate_seq2bands_ex()).
 */
double
cp9_AlignThresh2Used(const CP9Bands_t *cp9b)
{
  return (cp9b->aln_unscaled) ? cp9b->thresh2 : cp9_AlignThresh2(cp9b->thresh2);
}

/* Function: cp9_PredictStartAndEndPositions()
 * Date:     EPN, Tue Sep  6 11:43:18 2011
 *
 * Purpose: Given a CP9Bands_t object with valid pn_{min,max}{m,i,d}
 *          bands and node occupancies (cp9b->occ, set with the
 *          posteriors), determine the first and final HMM nodes that
 *          have a probability of being occupied that exceeds
 *          <cp9b->thresh1> and <cp9b->thresh2> (for alignment, as
 *          rescaled by cp9_AlignThresh1() and cp9_AlignThresh2()).
 *          Store these four values in:
 *          <cp9b->sp1>: minimum position that might be used       (p > cp9b->thresh1, typically 0.01)
 *          <cp9b->sp2>: minimum position that will likely be used (p > cp9b->thresh2, typically 0.98)
 *          <cp9b->ep1>: maximum position that might be used       (p > cp9b->thresh1, typically 0.01)
 *          <cp9b->ep2>: maximum position that will likely be used (p > cp9b->thresh2, typically 0.98)
 *       
 *          If no HMM node has an occupancy probability that exceeds
 *          <cp9b->thresh2> then sp2 and ep2 are set as out-of-bounds
 *          values M+1 and 0 respectively. 
 *
 *          If no HMM node has an occupancy probability that exceeds
 *          <cp9b->thresh1> then sp1 and ep1 are set as out-of-bounds
 *          values M+1 and 0 respectively, though this should be 
 *          very rare. 
 *    
 *          Using out-of-bounds values means we can't get any
 *          information about where the alignment starts and ends from
 *          the HMM. This has the effect that in a downstream call to
 *          cp9_MarginalCandidatesFromStartEndPositions() all marginal
 *          modes will be possible for all states and the eventual
 *          alignment will essentially mimic a non-banded one.
 *              
 *          Also determine the CM bands on i and j that 
 *          will be used to allow for marginal alignments,
 *          store these in <cp9b->{L,R}marg{i,j}_{min,max}.
 *            
 * CP9Bands_t cp9b: the cp9 bands
 * int i0           start of target subsequence (often 1, beginning of dsq)
 * int j0           end of target subsequence (often L, end of dsq)
 * int doing_search TRUE if the bands are for search (thresholds used as is)
 *
 * Returns: void
 *
 * xref: ELN2 notebook, p.146-147; ~nawrockie/notebook/11_0816_inf_banded_trcyk/00LOG 
 */
void
cp9_PredictStartAndEndPositions(CP9Bands_t *cp9b, int i0, int j0, int doing_search)
{
  int    k;                               /* counter over nodes of the model */
  double pocc;                            /* occupancy probability */
  double thresh1 = (doing_search) ? cp9b->thresh1 : cp9_AlignThresh1(cp9b->thresh1);
  double thresh2 = (doing_search) ? cp9b->thresh2 : cp9_AlignThresh2Used(cp9b);

  /* Calculate minimum start positions: */
  k = 1;
  cp9b->sp1 = cp9b->sp2 = -1;
  while(k <= cp9b->hmm_M && (cp9b->sp1 == -1 || cp9b->sp2 == -1)) { 
    if(cp9b->pn_min_m[k] == -1 && cp9b->pn_min_i[k] == -1 && cp9b->pn_min_d[k] == -1) { 
      /*printf("k: %4d pocc IRRELEVANT (k unreachable, skipping)\n", k);*/
      k++;
      /* M, I, D states in node k are unreachable (no posterior cells had more than 
       * cm->tau probability mass), k won't be our sp1 or sp2 */
    }
    else { 
      pocc = cp9b->occ[k];
      if((cp9b->sp1 == -1) && (pocc > thresh1)) cp9b->sp1 = k;
      if((cp9b->sp2 == -1) && (pocc > thresh2)) cp9b->sp2 = k;
      k++;
    }
  }
  if(k == cp9b->hmm_M+1) { 
    if(cp9b->sp1 == -1) { cp9b->sp1 = cp9b->hmm_M+1; } /* no node k has occupancy > thresh1, set as out-of-bounds value M+1 */
    if(cp9b->sp2 == -1) { cp9b->sp2 = cp9b->hmm_M+1; } /* no node k has occupancy > thresh2,  set as out-of-bounds value M+1 */
  }
  
  /* Calculate maximum end positions: */
  if((cp9b->sp1 == cp9b->hmm_M+1) && 
     (cp9b->sp2 == cp9b->hmm_M+1)) { 
    /* we already know that there's no nodes that satisfy either thresh1 or thresh2, we can save time here */
    cp9b->ep1 = 0;
    cp9b->ep2 = 0;
  }
  else { 
    cp9b->ep1 = cp9b->ep2 = -1;
    k = cp9b->hmm_M;
    while(k >= 1 && (cp9b->ep1 == -1 || cp9b->ep2 == -1)) { 
      if(cp9b->pn_min_m[k] == -1 && cp9b->pn_min_i[k] == -1 && cp9b->pn_min_d[k] == -1) { 
	/*printf("k: %4d pocc IRRELEVANT (k unreachable, skipping)\n", k);*/
	k--;
	/* M, I, D states in node k are unreachable (no posterior cells had more than 
	 * cm->tau probability mass), k won't be our ep1 or ep2 */
      }
      else { 
	pocc = cp9b->occ[k];
	if((cp9b->ep1 == -1) && (pocc > thresh1)) cp9b->ep1 = k;
	if((cp9b->ep2 == -1) && (pocc > thresh2)) cp9b->ep2 = k;
	k--;
      }
    }
    if(k == 0) { 
      if(cp9b->ep1 == -1) { cp9b->ep1 = 0; } /* no node k has occupancy > thresh1, set as out-of-bounds value 0 */
      if(cp9b->ep2 == -1) { cp9b->ep2 = 0; } /* no node k has occupancy > thresh2, set as out-of-bounds value 0 */
    }
  }

  /* determine cp9b->{R,L}marg_{i,j}{min,max}, the i and j bands that will be used to allow for marginal left (Lmarg_j{min,max}
   * and marginal right (Rmarg_i{min,max} alignment. */
   /* set cp9b->Rmarg_imin */
  if(cp9b->sp1 == cp9b->hmm_M+1) { cp9b->Rmarg_imin = i0; }
  else { 
    cp9b->Rmarg_imin = INT_MAX;
    if(cp9b->sp1 != (cp9b->hmm_M+1) && cp9b->pn_min_m[cp9b->sp1] >= 0) cp9b->Rmarg_imin = ESL_MIN(cp9b->Rmarg_imin, cp9b->pn_min_m[cp9b->sp1]);
    if(cp9b->sp1 != (cp9b->hmm_M+1) && cp9b->pn_min_i[cp9b->sp1] >= 0) cp9b->Rmarg_imin = ESL_MIN(cp9b->Rmarg_imin, cp9b->pn_min_i[cp9b->sp1]);
    if(cp9b->sp1 != (cp9b->hmm_M+1) && cp9b->pn_min_d[cp9b->sp1] >= 0) cp9b->Rmarg_imin = ESL_MIN(cp9b->Rmarg_imin, cp9b->pn_min_d[cp9b->sp1]);
    if(cp9b->sp2 != (cp9b->hmm_M+1) && cp9b->pn_min_m[cp9b->sp2] >= 0) cp9b->Rmarg_imin = ESL_MIN(cp9b->Rmarg_imin, cp9b->pn_min_m[cp9b->sp2]);
    if(cp9b->sp2 != (cp9b->hmm_M+1) && cp9b->pn_min_i[cp9b->sp2] >= 0) cp9b->Rmarg_imin = ESL_MIN(cp9b->Rmarg_imin, cp9b->pn_min_i[cp9b->sp2]);
    if(cp9b->sp2 != (cp9b->hmm_M+1) && cp9b->pn_min_d[cp9b->sp2] >= 0) cp9b->Rmarg_imin = ESL_MIN(cp9b->Rmarg_imin, cp9b->pn_min_d[cp9b->sp2]);
    if(cp9b->Rmarg_imin == INT_MAX || cp9b->sp1 == (cp9b->hmm_M+1) || cp9b->sp2 == (cp9b->hmm_M+1)) cp9b->Rmarg_imin = i0;
    cp9b->Rmarg_imin = ESL_MAX(i0,   cp9b->Rmarg_imin); /* i can't be less than i0 */
    cp9b->Rmarg_imin = ESL_MIN(j0+1, cp9b->Rmarg_imin); /* i can't be more than j0+1 */
  }
  
  /* set cp9b->Rmarg_imax */
  if(cp9b->sp1 == cp9b->hmm_M+1) { cp9b->Rmarg_imax = j0; }
  else { 
    cp9b->Rmarg_imax = INT_MIN;
    if(cp9b->sp1 != (cp9b->hmm_M+1) && cp9b->pn_max_m[cp9b->sp1] >= 0) cp9b->Rmarg_imax = ESL_MAX(cp9b->Rmarg_imax, cp9b->pn_max_m[cp9b->sp1]);
    if(cp9b->sp1 != (cp9b->hmm_M+1) && cp9b->pn_max_i[cp9b->sp1] >= 0) cp9b->Rmarg_imax = ESL_MAX(cp9b->Rmarg_imax, cp9b->pn_max_i[cp9b->sp1]);
    if(cp9b->sp1 != (cp9b->hmm_M+1) && cp9b->pn_max_d[cp9b->sp1] >= 0) cp9b->Rmarg_imax = ESL_MAX(cp9b->Rmarg_imax, cp9b->pn_max_d[cp9b->sp1]);
    if(cp9b->sp2 != (cp9b->hmm_M+1) && cp9b->pn_max_m[cp9b->sp2] >= 0) cp9b->Rmarg_imax = ESL_MAX(cp9b->Rmarg_imax, cp9b->pn_max_m[cp9b->sp2]);
    if(cp9b->sp2 != (cp9b->hmm_M+1) && cp9b->pn_max_i[cp9b->sp2] >= 0) cp9b->Rmarg_imax = ESL_MAX(cp9b->Rmarg_imax, cp9b->pn_max_i[cp9b->sp2]);
    if(cp9b->sp2 != (cp9b->hmm_M+1) && cp9b->pn_max_d[cp9b->sp2] >= 0) cp9b->Rmarg_imax = ESL_MAX(cp9b->Rmarg_imax, cp9b->pn_max_d[cp9b->sp2]);
    if(cp9b->Rmarg_imax == INT_MIN || cp9b->sp1 == (cp9b->hmm_M+1) || cp9b->sp2 == (cp9b->hmm_M+1)) cp9b->Rmarg_imax = j0+1;
    cp9b->Rmarg_imax = ESL_MAX(i0,   cp9b->Rmarg_imax); /* i can't be less than i0 */
    cp9b->Rmarg_imax = ESL_MIN(j0+1, cp9b->Rmarg_imax); /* i can't be more than j0+1 */
  }

  /* set cp9b->Lmarg_jmin */
  if(cp9b->ep1 == 0) { cp9b->Lmarg_jmin = i0-1; }
  else { 
    cp9b->Lmarg_jmin = INT_MAX;
    if(cp9b->ep1 != 0 && cp9b->pn_min_m[cp9b->ep1] >= 0) cp9b->Lmarg_jmin = ESL_MIN(cp9b->Lmarg_jmin, cp9b->pn_min_m[cp9b->ep1]);
    if(cp9b->ep1 != 0 && cp9b->pn_min_i[cp9b->ep1] >= 0) cp9b->Lmarg_jmin = ESL_MIN(cp9b->Lmarg_jmin, cp9b->pn_min_i[cp9b->ep1]);
    if(cp9b->ep1 != 0 && cp9b->pn_min_d[cp9b->ep1] >= 0) cp9b->Lmarg_jmin = ESL_MIN(cp9b->Lmarg_jmin, cp9b->pn_min_d[cp9b->ep1]-1); /* off-by-one with deletes in HMM vs CM */
    if(cp9b->ep2 != 0 && cp9b->pn_min_m[cp9b->ep2] >= 0) cp9b->Lmarg_jmin = ESL_MIN(cp9b->Lmarg_jmin, cp9b->pn_min_m[cp9b->ep2]);
    if(cp9b->ep2 != 0 && cp9b->pn_min_i[cp9b->ep2] >= 0) cp9b->Lmarg_jmin = ESL_MIN(cp9b->Lmarg_jmin, cp9b->pn_min_i[cp9b->ep2]);
    if(cp9b->ep2 != 0 && cp9b->pn_min_d[cp9b->ep2] >= 0) cp9b->Lmarg_jmin = ESL_MIN(cp9b->Lmarg_jmin, cp9b->pn_min_d[cp9b->ep2]-1); /* off-by-one with deletes in HMM vs CM */
    if(cp9b->Lmarg_jmin == INT_MAX || cp9b->ep1 == 0 || cp9b->ep2 == 0) cp9b->Lmarg_jmin = i0-1;
    cp9b->Lmarg_jmin = ESL_MAX(i0-1, cp9b->Lmarg_jmin); /* j can't be less than i0-1 */
    cp9b->Lmarg_jmin = ESL_MIN(j0,   cp9b->Lmarg_jmin); /* j can't be more than j0 */
  }
  
  /* set cp9b->Lmarg_jmax */
  if(cp9b->ep1 == 0) { cp9b->Lmarg_jmax = j0; }
  else { 
    cp9b->Lmarg_jmax = INT_MIN;
    if(cp9b->ep1 != 0 && cp9b->pn_max_m[cp9b->ep1] >= 0) cp9b->Lmarg_jmax = ESL_MAX(cp9b->Lmarg_jmax, cp9b->pn_max_m[cp9b->ep1]);
    if(cp9b->ep1 != 0 && cp9b->pn_max_i[cp9b->ep1] >= 0) cp9b->Lmarg_jmax = ESL_MAX(cp9b->Lmarg_jmax, cp9b->pn_max_i[cp9b->ep1]);
    if(cp9b->ep1 != 0 && cp9b->pn_max_d[cp9b->ep1] >= 0) cp9b->Lmarg_jmax = ESL_MAX(cp9b->Lmarg_jmax, cp9b->pn_max_d[cp9b->ep1]-1); /* off-by-one with deletes in HMM vs CM */
    if(cp9b->ep2 != 0 && cp9b->pn_max_m[cp9b->ep2] >= 0) cp9b->Lmarg_jmax = ESL_MAX(cp9b->Lmarg_jmax, cp9b->pn_max_m[cp9b->ep2]);
    if(cp9b->ep2 != 0 && cp9b->pn_max_i[cp9b->ep2] >= 0) cp9b->Lmarg_jmax = ESL_MAX(cp9b->Lmarg_jmax, cp9b->pn_max_i[cp9b->ep2]);
    if(cp9b->ep2 != 0 && cp9b->pn_max_d[cp9b->ep2] >= 0) cp9b->Lmarg_jmax = ESL_MAX(cp9b->Lmarg_jmax, cp9b->pn_max_d[cp9b->ep2]-1); /* off-by-one with deletes in HMM vs CM */
    if(cp9b->Lmarg_jmax == INT_MIN || cp9b->ep1 == 0 || cp9b->ep2 == 0) cp9b->Lmarg_jmax = j0;
    cp9b->Lmarg_jmax = ESL_MAX(i0-1, cp9b->Lmarg_jmax); /* j can't be less than i0-1 */
    cp9b->Lmarg_jmax = ESL_MIN(j0,   cp9b->Lmarg_jmax); /* j can't be more than j0 */
  }

#if eslDEBUGLEVEL >= 1   
  printf("Returning from cp9_PredictStartAndEndPositions():\n\t");
    printf("sp1: %4d\n\t", cp9b->sp1);
    printf("sp2: %4d\n\t", cp9b->sp2);
    printf("ep2: %4d\n\t", cp9b->ep2);
    printf("ep1: %4d\n\t", cp9b->ep1);
    printf("Ljn: %4d\n\t", cp9b->Lmarg_jmin);
    printf("Ljx: %4d\n\t", cp9b->Lmarg_jmax);
    printf("Rin: %4d\n\t", cp9b->Rmarg_imin);
    printf("Rix: %4d\n\n", cp9b->Rmarg_imax);
#endif

  return;
}


/* Function: cp9_MarginalCandidatesFromStartEndPositions()
 * Date:     EPN, Tue Sep  6 14:50:16 2011
 *
 * Purpose: Given a CP9Bands_t object with valid sp1, sp2, ep1, and
 *          ep2 values from cp9_PredictStartAndEndPositions(),
 *          determine for each CM state v, whether a joint (J), left
 *          marginal (L) right marginal (R), or terminal marginal
 *          alignment that includes v should be allowed. For any
 *          disallowed type of alignment we will be able to skip the
 *          corresponding calculations in a trCYK/trInside/trOutside
 *          DP recursion.  And we won't have to allocate memory for
 *          that state in the corresponding (J,L,R,T) DP matrix.
 *
 *          We can determine from passed-in <pass_idx>, which type of
 *          marginal alignments will be allowed. If L alignments
 *          are not allowed, Lvalid[] will be FALSE for all v. 
 *          Likewise for R alignments and Rvalid[] and T alignments
 *          and Tvalid[].
 *
 * Args:      cm       - the model
 *            cp9b     - the cp9 bands
 *            pass_idx - the pipeline pass index we're on, dictates 
 *                       which modes of marginal alns to allow
 *            errbuf   - for error messages
 *
 * Returns: eslOK on success; eslEINVAL if pass_idx is invalid (errbuf filled).
 *
 * xref: ELN2 notebook, p.146-147; ~nawrockie/notebook/11_0816_inf_banded_trcyk/00LOG 
 */
int
cp9_MarginalCandidatesFromStartEndPositions(CM_t *cm, CP9Bands_t *cp9b, int pass_idx, char *errbuf)
{
  int status;
  int v;
  int nd;
  int lpos = 1;
  int rpos = cm->clen;
  int allow_L, allow_R, allow_T; /* will we allow L, R, and T alignments? */

  if((status = cm_TrFillFromPassIdx(pass_idx, &allow_L, &allow_R, &allow_T)) != eslOK) ESL_FAIL(status, errbuf, "cp9_MarginalCandidatesFromStartEndPositions(), unexpected pass idx: %d", pass_idx);

  for(v = 0; v < cp9b->cm_M; v++) { 
    nd = cm->ndidx[v];
    /* Careful, emitmap is off-by-one for our purposes for lpos if v is not MATP_MP or MATL_ML, and rpos if v is not MATP_MP or MATR_MR */
    lpos = (cm->ndtype[nd] == MATP_nd || cm->ndtype[nd] == MATL_nd) ? cm->emap->lpos[nd] : cm->emap->lpos[nd]+1;
    rpos = (cm->ndtype[nd] == MATP_nd || cm->ndtype[nd] == MATR_nd) ? cm->emap->rpos[nd] : cm->emap->rpos[nd]-1;

    /* below: 'possibly' means probability > cp9b->thresh1 (typically 0.01) */
    /*        'probably' means probability > cp9b->thresh2 (typically 0.98) */

    /* Jvalid if both lpos and rpos are possibly used */
    cp9b->Jvalid[v] = ((lpos >= cp9b->sp1) && (rpos <= cp9b->ep1)) ? TRUE : FALSE;

    /* Lvalid if lpos is possibly used and rpos is possibly not used */
    cp9b->Lvalid[v] = (allow_L && (lpos >= cp9b->sp1 && lpos <= cp9b->ep1) && (rpos > cp9b->ep2)) ? TRUE : FALSE;

    /* Rvalid if rpos is possibly used and lpos is possibly not used */
    cp9b->Rvalid[v] = (allow_R && (rpos <= cp9b->ep1 && rpos >= cp9b->sp1) && (lpos < cp9b->sp2)) ? TRUE : FALSE;

    if(cm->sttype[v] == B_st) { 
      /* Tvalid if lpos and rpos are possibly not used */
      cp9b->Tvalid[v] = (allow_T && (lpos < cp9b->sp2) && (rpos > cp9b->ep2)) ? TRUE : FALSE;
    }
    else { 
      cp9b->Tvalid[v] = FALSE;
    }
#if eslDEBUGLEVEL >= 3
    printf("#DEBUG: v: %4d [%4d..%4d] %4s %2s %d%d%d%d\n", v, lpos, rpos, Nodetype(cm->ndtype[cm->ndidx[v]]), Statetype(cm->sttype[v]), 
	   cp9b->Jvalid[v], cp9b->Lvalid[v], cp9b->Rvalid[v], cp9b->Tvalid[v]);
#endif
  }

  /* The ROOT_S state is special, all hits are rooted there, if we can do a 
   * truncated {J,L,R,T} begin into v, we need to set do_{J,L,R,T}[0] to TRUE. 
   */
  for(v = 0; v < cp9b->cm_M; v++) {
    switch(cm->sttype[v]) { 
    case B_st:
      if(cp9b->Jvalid[v]) cp9b->Jvalid[0] = TRUE;
      if(cp9b->Lvalid[v]) cp9b->Lvalid[0] = TRUE;
      if(cp9b->Rvalid[v]) cp9b->Rvalid[0] = TRUE;
      if(cp9b->Tvalid[v]) cp9b->Tvalid[0] = TRUE;
      break;
    case MP_st:
      if(cp9b->Jvalid[v]) cp9b->Jvalid[0] = TRUE;
      if(cp9b->Lvalid[v]) cp9b->Lvalid[0] = TRUE;
      if(cp9b->Rvalid[v]) cp9b->Rvalid[0] = TRUE;
      break;
    case ML_st:
    case IL_st:
      if(cp9b->Jvalid[v]) cp9b->Jvalid[0] = TRUE;
      if(cp9b->Lvalid[v]) cp9b->Lvalid[0] = TRUE;
      break;
    case MR_st:
    case IR_st:
      if(cp9b->Jvalid[v]) cp9b->Jvalid[0] = TRUE;
      if(cp9b->Rvalid[v]) cp9b->Rvalid[0] = TRUE;
      break;
    }
    if(cp9b->Jvalid[0] && 
       cp9b->Lvalid[0] && 
       cp9b->Rvalid[0] && 
       cp9b->Tvalid[0]) { 
      v = cp9b->cm_M; 
    }
  }

  /* The EL state is special, if local ends are on, make J, L and R
   * modes all valid. (We could only make those modes valid for
   * which there's a local end possible (e.g. make cm->M invalid for
   * R if R is not valid for any states), but empirically this is 
   * rare, so I've opted to always allow all types to avoid allowing
   * the possibility that we turn {J,L,R}valid[cm->M] on and off 
   * as we process seqs, thus avoiding all the possible complications
   * of doing that.
   */
  if(cm->flags & CMH_LOCAL_END) { 
    cp9b->Jvalid[cm->M] = TRUE;
    cp9b->Lvalid[cm->M] = TRUE;
    cp9b->Rvalid[cm->M] = TRUE;
  }

  return eslOK;
}



/****************************************************************************
 * Debugging print functions
 *
 * cp9_DebugPrintHMMBands()
 * PrintDPCellsSaved_jd()
 *
 * Currently not compiled (#if 0'ed out) but saved for ref: 
 * ijBandedTraceInfoDump()
 * debug_print_ij_bands()
 * debug_print_parsetree_and_ij_bands()
 *		     
 */
#if 0 
static void         ijBandedTraceInfoDump(CM_t *cm, Parsetree_t *tr, int *imin, int *imax, 
					  int *jmin, int *jmax, int debug_level);
static void         debug_print_parsetree_and_ij_bands(FILE *fp, Parsetree_t *tr, CM_t *cm, ESL_DSQ *dsq, CP9Bands_t *cp9b);
static void         cp9_RelaxRootBandsForSearch(CM_t *cm, int i0, int j0, int *imin, int *imax, int *jmin, int *jmax);
#endif

/* EPN 12.18.05
 * cp9_DebugPrintHMMBands()
 * based loosely on: cmbuild.c's
 * Function: model_trace_info_dump
 *
 * Purpose:  Print out the bands derived from the posteriors for the
 *           insert and match states of each HMM node.
 * 
 * Args:    
 * FILE *ofp      - filehandle to print to (can by STDOUT)
 * int L          - length of sequence
 * CP9Bands_t     - the CP9 bands data structure
 * double hmm_bandp - fraction of probability mass allowed outside each band.
 * int debug_level  [0..3] tells the function what level of debugging print
 *                  statements to print.
 * Returns: (void) 
 */

void
cp9_DebugPrintHMMBands(FILE *ofp, int L, CP9Bands_t *cp9b, double hmm_bandp, int debug_level)
{
  int M;
  int k;
  int cells_in_bands_m; /* number of cells within all the bands for match states*/
  int cells_in_bands_i; /* number of cells within all the bands for insert states*/
  int cells_in_bands_d; /* number of cells within all the bands for delete states*/
  int cells_in_bands_all; /* number of cells within all the bands for match and insert states*/
  int bw;               /* band width of current band */

  M = cp9b->hmm_M;
  cells_in_bands_m = cells_in_bands_i = cells_in_bands_d = cells_in_bands_all = 0;

  /* first print the bands on the match states */
  fprintf(ofp, "***********************************************************\n");
  if(debug_level > 0)
    fprintf(ofp, "printing hmm bands\n");
  fprintf(ofp, "hmm_bandp: %f\n", hmm_bandp);
  if(debug_level > 0)
    {    
      fprintf(ofp, "\n");
      fprintf(ofp, "match states\n");
    }
  for(k = 0; k <= cp9b->hmm_M; k++)
    {
      bw = (cp9b->pn_min_m[k] == -1) ? 0 : cp9b->pn_max_m[k] - cp9b->pn_min_m[k] + 1;
      if(debug_level > 0 || debug_level == -1)
	fprintf(ofp, "M node: %3d | min %3d | max %3d | w %3d \n", k, cp9b->pn_min_m[k], cp9b->pn_max_m[k], bw);
      cells_in_bands_m += bw;
    }
  if(debug_level > 0)
    fprintf(ofp, "\n");
  if(debug_level > 0)
    fprintf(ofp, "insert states\n");
  for(k = 0; k <= cp9b->hmm_M; k++)
    {
      bw = (cp9b->pn_min_i[k] == -1) ? 0 : cp9b->pn_max_i[k] - cp9b->pn_min_i[k] + 1;
      if(debug_level > 0 || debug_level == -1)
	fprintf(ofp, "I node: %3d | min %3d | max %3d | w %3d\n", k, cp9b->pn_min_i[k], cp9b->pn_max_i[k], bw);
      cells_in_bands_i += bw;
    }
  if(debug_level > 0)
    fprintf(ofp, "\n");
  if(debug_level > 0)
    fprintf(ofp, "delete states\n");
  for(k = 1; k <= cp9b->hmm_M; k++)
    {
      bw = (cp9b->pn_min_d[k] == -1) ? 0 : cp9b->pn_max_d[k] - cp9b->pn_min_d[k] + 1;
      if(debug_level > 0 || debug_level == -1)
	fprintf(ofp, "D node: %3d | min %3d | max %3d | w %3d\n", k, cp9b->pn_min_d[k], cp9b->pn_max_d[k], bw);
      cells_in_bands_d += bw;
    }
  if(debug_level > 0)
    {
      fprintf(ofp, "\n");
      printf("cells_in_bands_m : %d\n", cells_in_bands_m);
      printf("cells_in_bands_i : %d\n", cells_in_bands_i);
      printf("cells_in_bands_d : %d\n", cells_in_bands_d);
    }

  cells_in_bands_all = cells_in_bands_m + cells_in_bands_i + cells_in_bands_d;
  printf("fraction match excluded  : %f\n", (1 - ((float) cells_in_bands_m / (M * L))));
  printf("fraction insert excluded : %f\n", (1 - ((float) cells_in_bands_i / ((M-1) * L))));
  printf("fraction delete excluded : %f\n", (1 - ((float) cells_in_bands_d / ((M-1) * L))));
  printf("fraction total excluded  : %f\n", (1 - ((float) (cells_in_bands_all) / (((M-1) * L) + ((M-1) * L) + (M *L)))));
  fprintf(ofp, "***********************************************************\n");
	 
}

/* Function: PrintDPCellsSaved_jd()
 * Prints out an estimate of the speed up due to j and d bands */
void
PrintDPCellsSaved_jd(CM_t *cm, CP9Bands_t *cp9b, int W)
{
  /* brief 26_0821-192: d-bands come from hd_min()/hd_max(); cp9b->hdmin/hdmax
   * are no longer allocated (brief 26_0430-157) */
  int *jmin = cp9b->jmin;
  int *jmax = cp9b->jmax;
  int v;
  int j;
  int max;
  int64_t after, before;

  printf("Printing DP cells saved using j and d bands:\n");
  before = after = 0;
  for (v = 0; v < cm->M; v++) 
    {
      for(j = 0; j <= W; j++)
	if (cm->sttype[v] != E_st) 
	  before += j + 1;
      for(j = jmin[v]; j <= jmax[v]; j++)
	if (cm->sttype[v] != E_st) 
	  {
	    max = (j < hd_max(cp9b, v, j-jmin[v])) ? j : hd_max(cp9b, v, j-jmin[v]);
	    after += max - hd_min(cp9b, v, j-jmin[v]) + 1;
	  }
    }
  printf("Before:  something like %" PRId64 "\n", before);
  printf("After:   something like %" PRId64 "\n", after);
  printf("Speedup: maybe %.2f fold\n\n", (double) before / (double) after);
}

/* Function: debug_print_ij_bands
 *
 * Purpose:  Print out i and j bands for all states v.
 * 
 */
void
debug_print_ij_bands(CM_t *cm)
{
  int v;
  printf("%5s  %-7s    %5s  %5s    %5s  %5s  %4s\n", "v",     "type",    "imin",  "imax",  "jmin",  "jmax", "JLRT");
  printf("%5s  %-7s    %5s  %5s    %5s  %5s  %4s\n", "-----", "-------", "-----", "-----", "-----", "-----", "----");
  for(v = 0; v < cm->M; v++)
    printf("%5d  %-7s    %5d  %5d    %5d  %5d  %d%d%d%d\n", v, CMStateid(cm->stid[v]), cm->cp9b->imin[v], cm->cp9b->imax[v], cm->cp9b->jmin[v], cm->cp9b->jmax[v], 
	   cm->cp9b->Jvalid[v], cm->cp9b->Lvalid[v], cm->cp9b->Rvalid[v], cm->cp9b->Tvalid[v]);
  return;
}


#if 0
/* EPN 11.03.05
 * Function: ijBandedTraceInfoDump()
 *
 * Purpose:  Experimental HMMERNAL function used in development.
 *           This function determines how close the
 *           trace was to the bands for i and j at each state in the trace,
 *           and prints out that information in differing levels
 *           of verbosity depending on an input parameter 
 *           (debug_level).
 * 
 * Args:    cm       - the CM (useful for determining which states are E states)
 *          tr       - the parsetree (trace)
 *          imin     - minimum i bound for each state v; [0..v..M-1]
 *          imax     - maximum i bound for each state v; [0..v..M-1]
 *          jmin     - minimum j bound for each state v; [0..v..M-1]
 *          jmax     - maximum j bound for each state v; [0..v..M-1]
 *          debug_level - level of verbosity
 * Returns: (void) 
 */

void
ijBandedTraceInfoDump(CM_t *cm, Parsetree_t *tr, int *imin, int *imax, 
		      int *jmin, int *jmax, int debug_level)
{
  int v, i, j, d, tpos;
  int imindiff;            /* i - imin[v] */
  int imaxdiff;            /* imax[v] - i */
  int jmindiff;            /* j - jmin[v] */
  int jmaxdiff;            /* jmax[v] - j */
  int imin_out;
  int imax_out;
  int jmin_out;
  int jmax_out;

  imin_out = 0;
  imax_out = 0;
  jmin_out = 0;
  jmax_out = 0;

  debug_level = 2;

  for (tpos = 0; tpos < tr->n; tpos++)
    {
      v  = tr->state[tpos];
      i = tr->emitl[tpos];
      j = tr->emitr[tpos];
      d = j-i+1;
      imindiff = i-imin[v];
      imaxdiff = imax[v]-i;
      jmindiff = j-jmin[v];
      jmaxdiff = jmax[v]-j;
      if(cm->sttype[v] != E_st)
	{
	  if(imindiff < 0)
	    imin_out++;
	  if(imaxdiff < 0)
	    imax_out++;
	  if(jmindiff < 0)
	    jmin_out++;
	  if(jmaxdiff < 0)
	    jmax_out++;
	  
	  if(debug_level > 1 || ((imindiff < 0) || (imaxdiff < 0) || (jmindiff < 0) || (jmaxdiff < 0)))
	    {
	      printf("v: %4d %-4s %-2s | d: %4d | i: %4d | in: %4d | ix: %4d | %3d | %3d |\n", v, Nodetype(cm->ndtype[cm->ndidx[v]]), Statetype(cm->sttype[v]), d, i, imin[v], imax[v], imindiff, imaxdiff);
	      printf("                          | j: %4d | jn: %4d | jx: %4d | %3d | %3d |\n", j, jmin[v], jmax[v], jmindiff, jmaxdiff);

	    }
	}
      else if(cm->sttype[v] == E_st)
	{
	  if(debug_level > 1)
	    {
	      printf("v: %4d %-4s %-2s | d: %4d | i: %4d | in: %4d | ix: %4d | %3d | %3d |\n", v, Nodetype(cm->ndtype[cm->ndidx[v]]), Statetype(cm->sttype[v]), d, i, imin[v], imax[v], imindiff, imaxdiff);
	      printf("                          | j: %4d | jn: %4d | jx: %4d | %3d | %3d |\n", j, jmin[v], jmax[v], jmindiff, jmaxdiff);
	    }
	}
    }
  printf("\nimin out: %d\n", imin_out);
  printf("imax out: %d\n", imax_out);
  printf("jmin out: %d\n", jmin_out);
  printf("jmax out: %d\n", jmax_out);
  
  if((imin_out + imax_out + jmin_out + jmax_out) > 0)
    {
      printf("ERROR, some of the i and j bands are going to prevent optimal alignment. Sorry.\n");
    }

  return;
}


/* Function: debug_print_parsetree_and_ij_bands()
 * Date:     EPN, Sun Jan 27 16:38:14 2008
 *
 * Purpose:  Print a parsetree a la ParseTreeDump() but supplement it
 *           with details on where the parsetree violates i and j bands
 *           (if at all) from a cp9bands data structure.
 *
 * Args:    fp    - FILE to write output to.
 *          tr    - parsetree to examine.
 *          cm    - model that was aligned to dsq to generate the parsetree
 *          dsq   - digitized sequence that was aligned to cm to generate the parsetree
 *          gamma - cumulative subsequence length probability distributions
 *                  used to generate the bands; from BandDistribution(); [0..v..M-1][0..W]
 *          W     - maximum window length W (gamma distributions range up to this)        
 *          cp9b  - CP9 bands object with i and j bands
 *
 * Returns:  (void)
 */
void
debug_print_parsetree_and_ij_bands(FILE *fp, Parsetree_t *tr, CM_t *cm, ESL_DSQ *dsq, CP9Bands_t *cp9b)
{
  int   x;
  char  syml, symr;
  float tsc;
  float esc;
  int   v,y;
  char  mode;

  /* Contract check */
  if(dsq == NULL)  cm_Fail("In debug_print_parsetree_and_ij_bands(), dsq is NULL");

  fprintf(fp, "%5s %6s %6s %7s %5s %5s %5s %5s %5s   %5s %5s %5s    %5s %5s %5s\n",
	  " idx ", "emitl", "emitr", "state", " nxtl", " nxtr", " prv ", " tsc ", " esc ", 
	  " imin", " imax", "idiff", "jmin", "jmax", "jdiff");
  fprintf(fp, "%5s %6s %6s %7s %5s %5s %5s %5s %5s   %5s %5s %5s    %5s %5s %5s\n",
	  "-----", "------", "------", "-------", "-----","-----", "-----","-----", "-----",
	  "-----", "-----", "-----", "-----", "-----", "-----");
  for (x = 0; x < tr->n; x++)
    {
      v = tr->state[x];
      mode = tr->mode[x];

      /* Set syml, symr: one char representation of what we emit, or ' '.
       * Set esc:        emission score, or 0.
       * Only P, L, R states have emissions.
       */
      syml = symr = ' ';
      esc = 0.;
      if (cm->sttype[v] == MP_st) {
	if (mode == TRMODE_J || mode == TRMODE_L) syml = cm->abc->sym[dsq[tr->emitl[x]]]; 
	if (mode == TRMODE_J || mode == TRMODE_R) symr = cm->abc->sym[dsq[tr->emitr[x]]];
	if      (mode == TRMODE_J) esc = DegeneratePairScore(cm->abc, cm->esc[v], dsq[tr->emitl[x]], dsq[tr->emitr[x]]);
        else if (mode == TRMODE_L) esc = cm->lmesc[v][dsq[tr->emitl[x]]];
        else if (mode == TRMODE_R) esc = cm->rmesc[v][dsq[tr->emitr[x]]];
      } else if ( (cm->sttype[v] == IL_st || cm->sttype[v] == ML_st) && (mode == TRMODE_J || mode == TRMODE_L) ) {
	syml = cm->abc->sym[dsq[tr->emitl[x]]];
	esc  = esl_abc_FAvgScore(cm->abc, dsq[tr->emitl[x]], cm->esc[v]);
      } else if ( (cm->sttype[v] == IR_st || cm->sttype[v] == MR_st) && (mode == TRMODE_J || mode == TRMODE_R) ) {
	symr = cm->abc->sym[dsq[tr->emitr[x]]];
	esc  = esl_abc_FAvgScore(cm->abc, dsq[tr->emitr[x]], cm->esc[v]);
      }

      /* Set tsc: transition score, or 0.
       * B, E, and the special EL state (M, local end) have no transitions.
       */
      tsc = 0.;
      if (v != cm->M && cm->sttype[v] != B_st && cm->sttype[v] != E_st) {
	y = tr->state[tr->nxtl[x]];

        if (tr->nxtl[x] == -1)
          ;
	else if (v == 0 && (cm->flags & CMH_LOCAL_BEGIN))
	  tsc = cm->beginsc[y];
	else if (y == cm->M) /* CMH_LOCAL_END is presumably set, else this wouldn't happen */
	  tsc = cm->endsc[v] + (cm->el_selfsc * (tr->emitr[x] - tr->emitl[x] + 1 - StateDelta(cm->sttype[v])));
	else 		/* y - cm->first[v] gives us the offset in the transition vector */
	  tsc = cm->tsc[v][y - cm->cfirst[v]];
      }

      /* Print the info line for this state
       */
      fprintf(fp, "%5d %5d%c %5d%c %5d%-2s %5d %5d %5d %5.2f %5.2f ",
	      x, tr->emitl[x], syml, tr->emitr[x], symr, tr->state[x], 
	      Statetype(cm->sttype[v]), tr->nxtl[x], tr->nxtr[x], tr->prv[x], tsc, esc);
      if(tr->emitl[x] < cp9b->imin[tr->state[x]]) { 
	fprintf(fp, "%5d %5d %5d   ", 
		cp9b->imin[tr->state[x]], cp9b->imax[tr->state[x]], (tr->emitl[x] - cp9b->imin[tr->state[x]]));
      }
      else if(tr->emitl[x] > cp9b->imax[tr->state[x]]) { 
	fprintf(fp, "%5d %5d %5d   ", 
		cp9b->imin[tr->state[x]], cp9b->imax[tr->state[x]], (tr->emitl[x] - cp9b->imax[tr->state[x]]));
      }
      else { 
	fprintf(fp, "%5d %5d %5s   ", 
		cp9b->imin[tr->state[x]], cp9b->imax[tr->state[x]], "");
      }
      if(tr->emitr[x] < cp9b->jmin[tr->state[x]]) { 
	fprintf(fp, "%5d %5d %5d\n", 
		cp9b->jmin[tr->state[x]], cp9b->jmax[tr->state[x]], (tr->emitr[x] - cp9b->jmin[tr->state[x]]));
      }
      else if(tr->emitr[x] > cp9b->jmax[tr->state[x]]) { 
	fprintf(fp, "%5d %5d %5d\n", 
		cp9b->jmin[tr->state[x]], cp9b->jmax[tr->state[x]], (tr->emitr[x] - cp9b->jmax[tr->state[x]]));
      }
      else { 
	fprintf(fp, "%5d %5d %5s\n", 
		cp9b->jmin[tr->state[x]], cp9b->jmax[tr->state[x]], "");
      }
    }

  fprintf(fp, "%5s %6s %6s %7s %5s %5s %5s %5s %5s %5s %5s %5s %5s    %5s %5s %5s\n",
	  "-----", "------", "------", "-------", "-----","-----", "-----","-----", "-----",
	  "-----", "-----", "-----", "-----", "-----", "-----", "-----");

  fflush(fp);
} 

/*********************************************************************
 * Function: cp9_RelaxRootBandsForSearch()
 * 
 * Purpose:  In cp9_HMM2ijBands_OLD(), ROOT_S (state 0) sets imin[0]=imax[0]=i0,
 *           and jmin[0]=jmax[0]=j0, which is important for alignment,
 *           but during search enforces that the optimal alignment start
 *           at i0 and end at j0, but when searching we want to relax this
 *           requirement in case a higher scoring parse has different endpoints.
 *           See code for details.
 *
 * Args:
 * cm               the cm
 * i0               first position of seq
 * j0               last position of seq
 * int *imin        imin[v] = first position in band on i for state v
 * int *imax        imax[v] = last position in band on i for state v
 * int *jmin        jmin[v] = first position in band on j for state v
 * int *jmax        jmax[v] = last position in band on j for state v
 */
void
cp9_RelaxRootBandsForSearch(CM_t *cm, int i0, int j0, int *imin, int *imax, int *jmin, int *jmax)
{
  int y, yoffset;

  if(i0 == j0) return; /* this is a special vanishingly rare case, we've set otherwise illegal jmin, jmax values for MP states
			* b/c all MPs are impossible for a length 1 seq, do nothing in this case.
			*/
  /* look at all children y of ROOT_S (v == 0) and set:
   * imin[0] = min_y imin[y];
   * imax[0] = max_y imax[y];
   * jmin[0] = min_y jmin[y];
   * jmax[0] = max_y jmax[y];
   */
  /* First look at children of 0 (these probs will be 0. if local begins on, but it doesn't matter for our purposes here) */
  for (yoffset = 0; yoffset < cm->cnum[0]; yoffset++) {
    y = cm->cnum[0] + yoffset;
    imin[0] = ESL_MIN(imin[0], imin[y]);
    imax[0] = ESL_MAX(imax[0], imax[y]);
    jmin[0] = ESL_MIN(jmin[0], jmin[y]);
    jmax[0] = ESL_MAX(jmax[0], jmax[y]);
  }
  /* now for possible local begins */
  if(cm->flags & CMH_LOCAL_BEGIN) {
    for (y = 1; y < cm->M; y++) {
      if(NOT_IMPOSSIBLE(cm->beginsc[y])) { 
	imin[0] = ESL_MIN(imin[0], imin[y]);
	imax[0] = ESL_MAX(imax[0], imax[y]);
	jmin[0] = ESL_MIN(jmin[0], jmin[y]);
	jmax[0] = ESL_MAX(jmax[0], jmax[y]);
      }
    }
  }
}

#endif


/*****************************************************************
 * Unit tests
 *****************************************************************/
#ifdef CM_HMMBAND_TESTDRIVE

#include "esl_getopts.h"
#include "esl_random.h"

/* Function:  utest_ICP9PostSc()
 * Incept:    EPN, Wed Oct 28 2026 (w/Claude)
 *
 * Purpose:   Test ICP9PostSc(), the int CP9 posterior exponent
 *            f + b - esc - sc that the band builders threshold.
 *            (1) An off-path cell of a long model (f = b = -INFTY, sc
 *            large) leaves int range; it must clamp to the floor
 *            instead of wrapping to a large positive value (which
 *            ESL_MAX(.., -INFTY) would keep and the band builder would
 *            add to posterior mass).
 *            (2) Wherever the int expression does not overflow, the
 *            result must equal it exactly (floored at -INFTY or not),
 *            so bands are unchanged below the overflow.
 */
static void
utest_ICP9PostSc(ESL_RANDOMNESS *r, int N)
{
  char    msg[] = "ICP9PostSc() unit test failed";
  int     sc[]  = { 1200000000, 1159829327, INT_MAX - INFTY, 600000000 };
  int     a, n;
  int     f, b, esc, s;
  int64_t x;

  /* (1) f = b = -INFTY with a large total score: -2 INFTY - sc < INT_MIN */
  for(a = 0; a < 4; a++) {
    x = -2 * (int64_t) INFTY - sc[a];
    if(x >= INT_MIN) continue; /* in range, covered by (2) */
    if(ICP9PostSc(-INFTY, -INFTY, 0, sc[a], -INFTY)  != -INFTY)  esl_fatal("%s: sc %d, floor -INFTY", msg, sc[a]);
    if(ICP9PostSc(-INFTY, -INFTY, 0, sc[a], INT_MIN) != INT_MIN) esl_fatal("%s: sc %d, floor INT_MIN", msg, sc[a]);
  }
  /* brief 26_0821-148's fit, min exponent = -INFTY - sc - 586 M: a 1M-node genome model */
  if(ICP9PostSc(-INFTY, -586000000, 0, 1067000000, -INFTY) != -INFTY) esl_fatal("%s: 1M-node fit", msg);
  /* a cell with a negative emission score must not wrap upward either */
  if(ICP9PostSc(-INFTY, -INFTY, -INFTY, 2000000000, -INFTY) != -INFTY) esl_fatal("%s: negative esc", msg);
  /* the positive side saturates at INT_MAX */
  if(ICP9PostSc(INT_MAX, INT_MAX, 0, 0, -INFTY) != INT_MAX) esl_fatal("%s: INT_MAX", msg);

  /* (2) random in-range cells: identical to the int expression */
  for(n = 0; n < N; n++) {
    f   = -INFTY + (int) esl_rnd_Roll(r, INFTY + 1000000);
    b   = -INFTY + (int) esl_rnd_Roll(r, INFTY + 1000000);
    esc = (int) esl_rnd_Roll(r, 20000) - 10000;
    s   = (int) esl_rnd_Roll(r, 100000000);
    x   = (int64_t) f + b;                if(x < INT_MIN || x > INT_MAX) continue;
    x   = x - esc;                        if(x < INT_MIN || x > INT_MAX) continue;
    x   = x - s;                          if(x < INT_MIN || x > INT_MAX) continue;
    if(ICP9PostSc(f, b, esc, s, INT_MIN) != f + b - esc - s)                  esl_fatal("%s: in-range raw (%d %d %d %d)",     msg, f, b, esc, s);
    if(ICP9PostSc(f, b, esc, s, -INFTY)  != ESL_MAX(f + b - esc - s, -INFTY)) esl_fatal("%s: in-range floored (%d %d %d %d)", msg, f, b, esc, s);
  }
}

/* Exact reference for the float CP9 Forward/Backward of cp9_dp.c: the
 * same recursions (cp9_FwdRow0() ... cp9_BckRow0()), in double with an
 * exact log2-sum, on full matrices. Alignment or scan mode. */
typedef struct {
  int     L, M;
  double *fm, *fi, *fd, *fe, *ferow;
  double *bm, *bi, *bd, *be;
  double  fsc, bsc;   /* summed score of all parses: Forward, Backward */
} hbref_t;

#define HR(a,r,k)  ((a)[(int64_t)(r) * (M+1) + (k)])

static double
hbref_ls(double a, double b)
{
  if(a == -eslINFINITY) return b;
  if(b == -eslINFINITY) return a;
  return (a > b) ? a + log1p(exp2(b-a)) * M_LOG2E : b + log1p(exp2(a-b)) * M_LOG2E;
}
static double hbref_sc(int x) { return (x <= -INFTY) ? -eslINFINITY : (double) x / INTSCALE; }

static void
hbref_Destroy(hbref_t *R)
{
  if(R == NULL) return;
  free(R->fm); free(R->fi); free(R->fd); free(R->fe); free(R->ferow);
  free(R->bm); free(R->bi); free(R->bd); free(R->be);
  free(R);
}

static hbref_t *
hbref_Create(CP9_t *cp9, ESL_DSQ *dsq, int L, int do_fwd_scan, int do_bck_scan)
{
  hbref_t *R = malloc(sizeof(hbref_t));
  int      M = cp9->M;
  int64_t  n = (int64_t) (L+1) * (M+1);
  int      r, k, c, x;
  int      has_el = (cp9->flags & CPLAN9_EL) ? TRUE : FALSE;
  double   sc, endsc, sum;
#define TS(s,k)  hbref_sc(cp9->otsc[(k) * cp9O_NTRANS + (s)])
#define MS(x,k)  (((k) == 0) ? -eslINFINITY : hbref_sc(cp9->msc[(x)][(k)]))
#define IS(x,k)  hbref_sc(cp9->isc[(x)][(k)])
  double   els = hbref_sc(cp9->el_selfsc);

  R->L = L; R->M = M;
  R->fm = malloc(sizeof(double) * n); R->fi = malloc(sizeof(double) * n); R->fd = malloc(sizeof(double) * n); R->fe = malloc(sizeof(double) * n);
  R->bm = malloc(sizeof(double) * n); R->bi = malloc(sizeof(double) * n); R->bd = malloc(sizeof(double) * n); R->be = malloc(sizeof(double) * n);
  R->ferow = malloc(sizeof(double) * (L+1));

  /* Forward */
  HR(R->fm,0,0) = 0.; HR(R->fi,0,0) = HR(R->fd,0,0) = HR(R->fe,0,0) = -eslINFINITY;
  for(k = 1; k <= M; k++) {
    HR(R->fm,0,k) = HR(R->fi,0,k) = HR(R->fe,0,k) = -eslINFINITY;
    HR(R->fd,0,k) = hbref_ls(hbref_ls(HR(R->fm,0,k-1) + TS(cp9O_MD,k-1), HR(R->fi,0,k-1) + TS(cp9O_ID,k-1)), HR(R->fd,0,k-1) + TS(cp9O_DD,k-1));
  }
  R->ferow[0] = HR(R->fd,0,M) + TS(cp9O_DM,M);
  for(r = 1; r <= L; r++) {
    x = dsq[r];
    HR(R->fm,r,0) = do_fwd_scan ? 0. : -eslINFINITY;
    HR(R->fd,r,0) = HR(R->fe,r,0) = -eslINFINITY;
    HR(R->fi,r,0) = hbref_ls(hbref_ls(HR(R->fm,r-1,0) + TS(cp9O_MI,0), HR(R->fi,r-1,0) + TS(cp9O_II,0)), HR(R->fd,r-1,0) + TS(cp9O_DI,0)) + IS(x,0);
    endsc = -eslINFINITY;
    for(k = 1; k <= M; k++) {
      sc = hbref_ls(hbref_ls(HR(R->fm,r-1,k-1) + TS(cp9O_MM,k-1), HR(R->fi,r-1,k-1) + TS(cp9O_IM,k-1)),
                    hbref_ls(HR(R->fd,r-1,k-1) + TS(cp9O_DM,k-1), HR(R->fm,r-1,0)   + TS(cp9O_BM,k)));
      for(c = 0; c < cp9->el_from_ct[k]; c++) sc = hbref_ls(sc, HR(R->fe,r-1,cp9->el_from_idx[k][c]));
      HR(R->fm,r,k) = sc + MS(x,k);
      endsc = hbref_ls(endsc, HR(R->fm,r,k) + TS(cp9O_ME,k));
      HR(R->fi,r,k) = hbref_ls(hbref_ls(HR(R->fm,r-1,k) + TS(cp9O_MI,k), HR(R->fi,r-1,k) + TS(cp9O_II,k)), HR(R->fd,r-1,k) + TS(cp9O_DI,k)) + IS(x,k);
      HR(R->fd,r,k) = hbref_ls(hbref_ls(HR(R->fm,r,k-1) + TS(cp9O_MD,k-1), HR(R->fi,r,k-1) + TS(cp9O_ID,k-1)), HR(R->fd,r,k-1) + TS(cp9O_DD,k-1));
      HR(R->fe,r,k) = (has_el && cp9->has_el[k]) ? hbref_ls(HR(R->fm,r,k) + TS(cp9O_MEL,k), HR(R->fe,r-1,k) + els) : -eslINFINITY;
    }
    endsc = hbref_ls(hbref_ls(endsc, HR(R->fd,r,M) + TS(cp9O_DM,M)), HR(R->fi,r,M) + TS(cp9O_IM,M));
    for(c = 0; c < cp9->el_from_ct[M+1]; c++) endsc = hbref_ls(endsc, HR(R->fe,r,cp9->el_from_idx[M+1][c]));
    R->ferow[r] = endsc;
  }

  /* Backward */
  for(r = L; r >= 0; r--) {
    x = (r >= 1) ? dsq[r] : 0;
    for(k = 0; k <= M; k++) HR(R->be,r,k) = -eslINFINITY;
    if(r == L) {
      if(has_el) for(c = 0; c < cp9->el_from_ct[M+1]; c++) HR(R->be,r,cp9->el_from_idx[M+1][c]) = 0.;
      HR(R->bm,r,M) = hbref_ls(HR(R->be,r,M) + TS(cp9O_MEL,M), TS(cp9O_ME,M)) + MS(x,M);
      HR(R->bi,r,M) = TS(cp9O_IM,M) + IS(x,M);
      HR(R->bd,r,M) = TS(cp9O_DM,M);
      for(k = M-1; k >= 1; k--) {
        sc = hbref_ls(TS(cp9O_ME,k), HR(R->bd,r,k+1) + TS(cp9O_MD,k));
        if(has_el) sc = hbref_ls(sc, HR(R->be,r,k) + TS(cp9O_MEL,k));
        HR(R->bm,r,k) = sc + MS(x,k);
        HR(R->bi,r,k) = HR(R->bd,r,k+1) + TS(cp9O_ID,k) + IS(x,k);
        HR(R->bd,r,k) = HR(R->bd,r,k+1) + TS(cp9O_DD,k);
      }
      HR(R->bm,r,0) = HR(R->bd,r,1) + TS(cp9O_MD,0);
      HR(R->bi,r,0) = HR(R->bd,r,1) + TS(cp9O_ID,0) + IS(x,0);
      HR(R->bd,r,0) = -eslINFINITY;
    }
    else if(r >= 1) {
      if(has_el && cp9->has_el[M]) HR(R->be,r,M) = HR(R->be,r+1,M) + els;
      if(has_el) for(c = 0; c < cp9->el_from_ct[M]; c++) HR(R->be,r,cp9->el_from_idx[M][c]) = hbref_ls(HR(R->be,r,cp9->el_from_idx[M][c]), HR(R->bm,r+1,M));
      if(has_el && do_bck_scan) for(c = 0; c < cp9->el_from_ct[M+1]; c++) HR(R->be,r,cp9->el_from_idx[M+1][c]) = hbref_ls(HR(R->be,r,cp9->el_from_idx[M+1][c]), 0.);
      sc = HR(R->bi,r+1,M) + TS(cp9O_MI,M);
      if(has_el && cp9->has_el[M]) sc = hbref_ls(sc, HR(R->be,r,M) + TS(cp9O_MEL,M));
      if(do_bck_scan) sc = hbref_ls(sc, TS(cp9O_ME,M));
      HR(R->bm,r,M) = sc + MS(x,M);
      sc = HR(R->bi,r+1,M) + TS(cp9O_II,M);
      if(do_bck_scan) sc = hbref_ls(sc, TS(cp9O_IM,M));
      HR(R->bi,r,M) = sc + IS(x,M);
      sc = HR(R->bi,r+1,M) + TS(cp9O_DI,M);
      if(do_bck_scan) sc = hbref_ls(sc, TS(cp9O_DM,M));
      HR(R->bd,r,M) = sc;
      for(k = M-1; k >= 1; k--) {
        if(has_el) for(c = 0; c < cp9->el_from_ct[k]; c++) HR(R->be,r,cp9->el_from_idx[k][c]) = hbref_ls(HR(R->be,r,cp9->el_from_idx[k][c]), HR(R->bm,r+1,k));
        if(has_el && cp9->has_el[k]) HR(R->be,r,k) = hbref_ls(HR(R->be,r,k), HR(R->be,r+1,k) + els);
        sc = hbref_ls(hbref_ls(HR(R->bm,r+1,k+1) + TS(cp9O_MM,k), HR(R->bi,r+1,k) + TS(cp9O_MI,k)), HR(R->bd,r,k+1) + TS(cp9O_MD,k));
        if(has_el && cp9->has_el[k]) sc = hbref_ls(sc, HR(R->be,r,k) + TS(cp9O_MEL,k));
        if(do_bck_scan) sc = hbref_ls(sc, TS(cp9O_ME,k));
        HR(R->bm,r,k) = sc + MS(x,k);
        HR(R->bi,r,k) = hbref_ls(hbref_ls(HR(R->bm,r+1,k+1) + TS(cp9O_IM,k), HR(R->bi,r+1,k) + TS(cp9O_II,k)), HR(R->bd,r,k+1) + TS(cp9O_ID,k)) + IS(x,k);
        HR(R->bd,r,k) = hbref_ls(hbref_ls(HR(R->bm,r+1,k+1) + TS(cp9O_DM,k), HR(R->bi,r+1,k) + TS(cp9O_DI,k)), HR(R->bd,r,k+1) + TS(cp9O_DD,k));
      }
      HR(R->bi,r,0) = hbref_ls(hbref_ls(HR(R->bm,r+1,1) + TS(cp9O_IM,0), HR(R->bi,r+1,0) + TS(cp9O_II,0)), HR(R->bd,r,1) + TS(cp9O_ID,0)) + IS(x,0);
      HR(R->bd,r,0) = -eslINFINITY;
      sc = -eslINFINITY;
      for(k = M; k >= 1; k--) sc = hbref_ls(sc, HR(R->bm,r+1,k) + TS(cp9O_BM,k));
      sc = hbref_ls(sc, HR(R->bi,r+1,0) + TS(cp9O_MI,0));
      HR(R->bm,r,0) = hbref_ls(sc, HR(R->bd,r,1) + TS(cp9O_MD,0));
    }
    else { /* r == 0 */
      HR(R->bm,r,M) = HR(R->bi,r,M) = -eslINFINITY;
      HR(R->bd,r,M) = HR(R->bi,r+1,M) + TS(cp9O_DI,M);
      if(do_bck_scan) HR(R->bd,r,M) = hbref_ls(HR(R->bd,r,M), TS(cp9O_DM,M));
      for(k = M-1; k >= 1; k--) {
        HR(R->bm,r,k) = HR(R->bi,r,k) = -eslINFINITY;
        HR(R->bd,r,k) = hbref_ls(hbref_ls(HR(R->bm,r+1,k+1) + TS(cp9O_DM,k), HR(R->bi,r+1,k) + TS(cp9O_DI,k)), HR(R->bd,r,k+1) + TS(cp9O_DD,k));
      }
      HR(R->bi,r,0) = HR(R->bd,r,0) = -eslINFINITY;
      sc = -eslINFINITY;
      for(k = M; k >= 1; k--) sc = hbref_ls(sc, HR(R->bm,r+1,k) + TS(cp9O_BM,k));
      sc = hbref_ls(sc, HR(R->bi,r+1,0) + TS(cp9O_MI,0));
      HR(R->bm,r,0) = hbref_ls(sc, HR(R->bd,r,1) + TS(cp9O_MD,0));
    }
  }

  /* totals: Forward over the end positions (scan) or row L; Backward over the begin positions (scan) or row 0 */
  if(do_bck_scan) { sc = -eslINFINITY; for(r = 0; r <= L; r++) sc = hbref_ls(sc, R->ferow[r]); R->fsc = sc; }
  else R->fsc = R->ferow[L];
  if(do_fwd_scan) { sum = -eslINFINITY; for(r = 0; r <= L; r++) sum = hbref_ls(sum, HR(R->fm,r,0) + HR(R->bm,r,0)); R->bsc = sum; }
  else R->bsc = HR(R->bm,0,0);
#undef TS
#undef MS
#undef IS
  return R;
}

/* exact posteriors of one row (global normalizer R->bsc) and node occupancies */
static void
hbref_Occ(CP9_t *cp9, ESL_DSQ *dsq, hbref_t *R, double *occ)
{
  int M = R->M, L = R->L, r, k;
  double Z = R->bsc;
  for(k = 0; k <= M; k++) occ[k] = 0.;
  for(r = 0; r <= L; r++)
    for(k = 1; k <= M; k++) {
      if(r >= 1) occ[k] += exp2(HR(R->fm,r,k) + HR(R->bm,r,k) - hbref_sc(cp9->msc[dsq[r]][k]) - Z);
      occ[k] += exp2(HR(R->fd,r,k) + HR(R->bd,r,k) - Z);
    }
}

/* first/last node with occupancy > t, as cp9_PredictStartAndEndPositions() */
static void
hbref_spep(const double *occ, int M, double t, int *sp, int *ep)
{
  int k;
  *sp = M+1; *ep = 0;
  for(k = 1; k <= M; k++) if(occ[k] > t) { *sp = k; break; }
  for(k = M; k >= 1; k--) if(occ[k] > t) { *ep = k; break; }
}

/* a test sequence: a CM-emitted sequence, sometimes cut at either end
 * (truncation) and sometimes with random flanks */
static ESL_DSQ *
hb_sample_seq(ESL_RANDOMNESS *rng, CM_t *cm, int *ret_L)
{
  char        errbuf[eslERRBUFSIZE];
  ESL_SQ     *sq = NULL;
  ESL_DSQ    *dsq;
  int         a, b, f5, f3, L, i;

  if(EmitParsetree(cm, errbuf, rng, "s", TRUE, NULL, &sq, NULL) != eslOK) esl_fatal("EmitParsetree failed: %s", errbuf);
  a  = 1; b = sq->n;
  if(sq->n > 10 && esl_rnd_Roll(rng, 2)) a = 1 + esl_rnd_Roll(rng, sq->n/3);
  if(sq->n > 10 && esl_rnd_Roll(rng, 2)) b = sq->n - esl_rnd_Roll(rng, sq->n/3);
  f5 = esl_rnd_Roll(rng, 2) ? esl_rnd_Roll(rng, 30) : 0;
  f3 = esl_rnd_Roll(rng, 2) ? esl_rnd_Roll(rng, 30) : 0;
  L  = f5 + (b-a+1) + f3;
  dsq = malloc(sizeof(ESL_DSQ) * (L+2));
  dsq[0] = dsq[L+1] = eslDSQ_SENTINEL;
  for(i = 1; i <= f5; i++)          dsq[i] = esl_rnd_Roll(rng, cm->abc->K);
  for(i = a; i <= b; i++)           dsq[f5 + i-a+1] = sq->dsq[i];
  for(i = f5+b-a+2; i <= L; i++)    dsq[i] = esl_rnd_Roll(rng, cm->abc->K);
  esl_sq_Destroy(sq);
  *ret_L = L;
  return dsq;
}

/* Function:  utest_cp9_float_fb()
 * Incept:    EPN, Thu Nov 26 2026 (w/Claude)
 *
 * Purpose:   Test the float CP9 Forward/Backward, posterior and band
 *            calculation (brief 26_0821-218) against the exact double
 *            reference, on <N> sampled sequences for <cp9> (cm->cp9 or
 *            a truncation CP9 cm->Tcp9 etc.), in alignment mode and,
 *            if <do_scan>, in scan (search) mode:
 *            (1) alignment mode: Forward and Backward totals within
 *                max(0.01, 5e-5 (L+M)) bits of the exact total (which
 *                has F == B to 1e-6, in scan mode too); FLogsum()'s
 *                table rounds each sum by up to 5e-4 bits, which
 *                accumulates along the sequence;
 *            (2) every posterior within 1e-3 of the exact one, each
 *                row's float emission posteriors plus the exact EL self
 *                loop and scan masses summing to 1 within 1e-3, every
 *                node occupancy <= 1 + 1e-3 and within 1e-3 of the exact
 *                one (the int calculation's occupancies reached 1.02;
 *                measured here, ~3e-4);
 *            (3) sp1/ep1 and sp2/ep2 at the alignment thresholds equal to
 *                the exact ones, except where an exact occupancy is
 *                within 1e-3 of the threshold (counted, not failed);
 *            (4) alignment mode: the checkpointed calculation gives the
 *                same occupancies, total and bands for 5 taus, bit for bit.
 */
static void
utest_cp9_float_fb(ESL_RANDOMNESS *rng, CM_t *cm, CP9_t *cp9, char *cp9name, int N, int do_scan, int be_verbose)
{
  char        errbuf[eslERRBUFSIZE], what[128];
  int         M = cp9->M;
  CP9_FMX    *fmx = CreateCP9FMatrix(1, M);
  CP9_FMX    *bmx = CreateCP9FMatrix(1, M);
  CP9Bands_t *cp9b  = AllocCP9Bands(cm->M, M);
  CP9Bands_t *cp9b2 = AllocCP9Bands(cm->M, M);
  double      taus[5] = { 1e-7, 2e-7, 1e-5, 1e-3, 0.1 };
  double      thr[5];
  double     *occx = malloc(sizeof(double) * (M+1));
  double      maxpd = 0., maxod = 0., maxrow = 0., maxtot = 0., maxocc = 0., outside;
  float       fsc, bsc;
  ESL_DSQ    *dsq;
  hbref_t    *R;
  CP9_CKPTBANDS *cb;
  int         n, L, r, k, t, mode, nmode = do_scan ? 2 : 1;
  int         sp_a, ep_a, sp_b, ep_b, nnear = 0;
  CP9_FSC    *S = cp9_FScCreate(cp9);
  double      th[2];

  th[0] = cp9_AlignThresh1(DEFAULT_CP9BANDS_THRESH1);
  th[1] = cp9_AlignThresh2(DEFAULT_CP9BANDS_THRESH2);
  for(t = 0; t < 5; t++) thr[t] = (1. - (1.-taus[t]))/2.;

  for(n = 0; n < N; n++) {
    dsq = hb_sample_seq(rng, cm, &L);
    for(mode = 0; mode < nmode; mode++) {
      int scan = (mode == 1);
      snprintf(what, 128, "utest_cp9_float_fb %s seq %d (L %d) %s", cp9name, n, L, scan ? "scan" : "align");
      R = hbref_Create(cp9, dsq, L, scan, scan);
      if(! isfinite(R->bsc)) esl_fatal("%s: reference has no parse", what);
      if(fabs(R->fsc - R->bsc) > 1e-6) esl_fatal("%s: reference F %.6f != B %.6f", what, R->fsc, R->bsc);

      /* (1) totals */
      if(cp9_Forward (cp9, errbuf, fmx, dsq, 1, L, scan, (! scan), FALSE, NULL, NULL, &fsc) != eslOK) esl_fatal("%s: %s", what, errbuf);
      if(cp9_Backward(cp9, errbuf, bmx, dsq, 1, L, scan, (! scan), FALSE, NULL, NULL, &bsc) != eslOK) esl_fatal("%s: %s", what, errbuf);
      if(! scan) {
        double tol_tot = ESL_MAX(0.01, 5e-5 * (double) (L + M));
        maxtot = ESL_MAX(maxtot, ESL_MAX(fabs(fsc - R->fsc), fabs(bsc - R->bsc)));
        if(fabs(fsc - R->fsc) > tol_tot || fabs(bsc - R->bsc) > tol_tot)
          esl_fatal("%s: float F %.4f B %.4f, exact %.4f (tolerance %.3g)", what, fsc, bsc, R->bsc, tol_tot);
      }

      /* (2) posteriors (overwriting bmx) and occupancies */
      if(cp9_FB2Posteriors(cp9, errbuf, dsq, 1, L, fmx, bmx, bmx, scan, scan, cp9b) != eslOK) esl_fatal("%s: %s", what, errbuf);
      hbref_Occ(cp9, dsq, R, occx);
      for(r = 0; r <= L; r++) {
        double rowsum = 0.;
        for(k = 0; k <= M; k++) {
          double pm = (k >= 1 && r >= 1) ? exp2(HR(R->fm,r,k) + HR(R->bm,r,k) - hbref_sc(cp9->msc[dsq[r]][k]) - R->bsc) : 0.;
          double pi = (r >= 1)           ? exp2(HR(R->fi,r,k) + HR(R->bi,r,k) - hbref_sc(cp9->isc[dsq[r]][k]) - R->bsc) : 0.;
          double pd = (k >= 1)           ? exp2(HR(R->fd,r,k) + HR(R->bd,r,k) - R->bsc) : 0.;
          if(k == 0) pm = exp2(HR(R->fm,r,0) + HR(R->bm,r,0) - R->bsc);
          maxpd = ESL_MAX(maxpd, fabs(pm - bmx->mmx[r][k]));
          maxpd = ESL_MAX(maxpd, fabs(pi - bmx->imx[r][k]));
          maxpd = ESL_MAX(maxpd, fabs(pd - bmx->dmx[r][k]));
          if(r >= 1) rowsum += (double) bmx->imx[r][k] + ((k >= 1) ? (double) bmx->mmx[r][k] : 0.);
        }
        if(r >= 1) {
          /* EL self loop and, in a scan, outside-the-parse mass: from the reference */
          outside = 0.;
          for(k = 1; k <= M; k++) if((cp9->flags & CPLAN9_EL) && cp9->has_el[k])
            outside += exp2(HR(R->fe,r-1,k) + hbref_sc(cp9->el_selfsc) + HR(R->be,r,k) - R->bsc);
          if(scan) {
            int s;
            for(s = r; s <= L; s++) outside += exp2(HR(R->fm,s,0) + HR(R->bm,s,0) - R->bsc);
            for(s = 0; s <  r; s++) outside += exp2(R->ferow[s] - R->bsc);
          }
          maxrow = ESL_MAX(maxrow, fabs(rowsum + outside - 1.));
        }
      }
      for(k = 1; k <= M; k++) {
        maxocc = ESL_MAX(maxocc, cp9b->occ[k]);
        maxod  = ESL_MAX(maxod, fabs(cp9b->occ[k] - occx[k]));
        if(cp9b->occ[k] > 1. + 1e-3) esl_fatal("%s: node %d occupancy %.8f > 1", what, k, cp9b->occ[k]);
      }
      if(maxpd  > 1e-3) esl_fatal("%s: posterior differs from exact by %.3g", what, maxpd);
      if(maxod  > 1e-3) esl_fatal("%s: occupancy differs from exact by %.3g", what, maxod);
      if(maxrow > 1e-3) esl_fatal("%s: a row's posteriors sum to 1 +/- %.3g", what, maxrow);

      /* (3) start/end at the alignment thresholds */
      for(t = 0; t < 2; t++) {
        int near = FALSE;
        for(k = 1; k <= M; k++) if(fabs(occx[k] - th[t]) < 1e-3) near = TRUE;
        hbref_spep(cp9b->occ, M, th[t], &sp_a, &ep_a);
        hbref_spep(occx,      M, th[t], &sp_b, &ep_b);
        if(near) { if(sp_a != sp_b || ep_a != ep_b) nnear++; }
        else if(sp_a != sp_b || ep_a != ep_b)
          esl_fatal("%s: threshold %.4f: start/end %d/%d, exact %d/%d", what, th[t], sp_a, ep_a, sp_b, ep_b);
      }

      /* (4) dense = checkpointed (alignment) */
      if(! scan) {
        int o;
        if((cb = cp9_CheckptBandsCreate(M, thr, 5)) == NULL) esl_fatal("%s: out of memory", what);
        if(cp9_CheckptFB2HMMBands(cp9, errbuf, dsq, 1, L, cb) != eslOK) esl_fatal("%s: %s", what, errbuf);
        if(cb->sc != bsc) esl_fatal("%s: checkpointed total %.6f != %.6f", what, cb->sc, bsc);
        for(k = 1; k <= M; k++) if(cb->occ[k] != cp9b->occ[k]) esl_fatal("%s: checkpointed occupancy of node %d %.10g != %.10g", what, k, cb->occ[k], cp9b->occ[k]);
        for(t = 0; t < 5; t++) {
          o = cp9_CheckptBandsThreshIdx(cb, thr[t]);
          if(cp9_Post2HMMBands(cp9, errbuf, bmx, cp9b2, 1, L, M, 1.-taus[t], FALSE, FALSE, FALSE, 0) != eslOK) esl_fatal("%s: %s", what, errbuf);
          for(k = 0; k <= M; k++) {
            int64_t x = (int64_t) o * (M+1) + k;
            int mn = cb->pn_min_m[x], mx = cb->pn_max_m[x];
            if(mn == -1 || mx == -1 || mx < mn) mn = mx = -1;
            if(mn != cp9b2->pn_min_m[k] || mx != cp9b2->pn_max_m[k])
              esl_fatal("%s: tau %g node %d: checkpointed match band %d..%d, dense %d..%d", what, taus[t], k, mn, mx, cp9b2->pn_min_m[k], cp9b2->pn_max_m[k]);
            mn = cb->pn_min_i[x]; mx = cb->pn_max_i[x];
            if(mn == -1 || mx == -1 || mx < mn) mn = mx = -1;
            if(mn != cp9b2->pn_min_i[k] || mx != cp9b2->pn_max_i[k])
              esl_fatal("%s: tau %g node %d: checkpointed insert band %d..%d, dense %d..%d", what, taus[t], k, mn, mx, cp9b2->pn_min_i[k], cp9b2->pn_max_i[k]);
            if(k >= 1) {
              mn = cb->pn_min_d[x]; mx = cb->pn_max_d[x];
              if(mn == -1 || mx == -1 || mx < mn) mn = mx = -1;
              if(mn != cp9b2->pn_min_d[k] || mx != cp9b2->pn_max_d[k])
                esl_fatal("%s: tau %g node %d: checkpointed delete band %d..%d, dense %d..%d", what, taus[t], k, mn, mx, cp9b2->pn_min_d[k], cp9b2->pn_max_d[k]);
            }
          }
        }
        cp9_CheckptBandsDestroy(cb);
      }
      hbref_Destroy(R);
    }
    free(dsq);
  }
  if(be_verbose) printf("utest_cp9_float_fb: %s: %d seqs%s; max |total - exact| %.3g bits, max |posterior - exact| %.3g, max |row sum - 1| %.3g, max |occupancy - exact| %.3g, max occupancy %.8f, %d start/end differences at near-threshold occupancies\n",
                        cp9name, N, do_scan ? " (alignment and scan)" : "", maxtot, maxpd, maxrow, maxod, maxocc, nnear);
  cp9_FScDestroy(S);
  free(occx);
  FreeCP9Bands(cp9b);
  FreeCP9Bands(cp9b2);
  FreeCP9FMatrix(fmx);
  FreeCP9FMatrix(bmx);
}
#undef HR

static ESL_OPTIONS options[] = {
  /* name     type          default  env  range toggles reqs incomp  help                                docgroup*/
  { "-h",        eslARG_NONE, FALSE, NULL, NULL,  NULL,  NULL, NULL, "show brief help and exit",          0 },
  { "--version", eslARG_NONE, FALSE, NULL, NULL,  NULL,  NULL, NULL, "show version info and exit",        0 },
  { "-s",        eslARG_INT,    "0", NULL, NULL,  NULL,  NULL, NULL, "set random number seed to <n>",     0 },
  { "-N",        eslARG_INT, "1000000", NULL, "n>0", NULL, NULL, NULL, "number of random cells to test", 0 },
  { "-S",        eslARG_INT,   "20", NULL, "n>0", NULL,  NULL, NULL, "number of sequences for the CP9 F/B tests", 0 },
  { "-v",        eslARG_NONE, FALSE, NULL, NULL,  NULL,  NULL, NULL, "be verbose",                        0 },
  {  0, 0, 0, 0, 0, 0, 0, 0, 0, 0 },
};
static char usage[]  = "[-options] [<cmfile>]";
static char banner[] = "unit test driver for hmmband.c (CP9 posteriors and bands)";

/* grid_min_need(): walk the band tightening grid from tau0 and the default
 * thresholds, with cp9b->aln_unscaled = <unscaled>, on posteriors <pmx>
 * already calculated; return the smallest banded-EL truncated alignment
 * size over its steps. */
static float
grid_min_need(CM_t *cm, CP9_t *cp9, CP9_FMX *pmx, int L, int pass_idx, int do_fwd_scan, int do_bck_scan, double tau0, int unscaled)
{
  char  errbuf[eslERRBUFSIZE];
  float cp9mb, hbmb, totmb, minmb = eslINFINITY;
  int   t_lim = FALSE, t1_lim = FALSE, t2_lim = FALSE;

  cm->tau = tau0; cm->cp9b->thresh1 = DEFAULT_CP9BANDS_THRESH1; cm->cp9b->thresh2 = DEFAULT_CP9BANDS_THRESH2;
  cm->cp9b->aln_unscaled = unscaled;
  while(1) {
    if(cp9_Posteriors2Bands(cm, errbuf, cp9, pmx, cm->cp9b, 1, L, FALSE, pass_idx, do_fwd_scan, do_bck_scan, 0) != eslOK) esl_fatal("grid_min_need: %s", errbuf);
    cm_TrAlignSizeNeededHBELBanded(cm, errbuf, L, 1e9, FALSE, TRUE, NULL, NULL, NULL, &cp9mb, &hbmb, &totmb);
    minmb = ESL_MIN(minmb, hbmb);
    if(t_lim && t1_lim && t2_lim) break;
    if(! t_lim)  { cm->tau *= TAU_MULTIPLIER; if(cm->tau >= cm->maxtau) { cm->tau = cm->maxtau; t_lim = TRUE; } }
    if(! t1_lim) { cm->cp9b->thresh1 += DELTA_CP9BANDS_THRESH1; if(cm->cp9b->thresh1 >= MAX_CP9BANDS_THRESH1) { cm->cp9b->thresh1 = MAX_CP9BANDS_THRESH1; t1_lim = TRUE; } }
    if(! t2_lim) { cm->cp9b->thresh2 -= DELTA_CP9BANDS_THRESH2; if(cm->cp9b->thresh2 <= MIN_CP9BANDS_THRESH2) { cm->cp9b->thresh2 = MIN_CP9BANDS_THRESH2; t2_lim = TRUE; } }
  }
  cm->cp9b->aln_unscaled = FALSE;
  return minmb;
}

/* Function:  utest_second_grid()
 * Incept:    EPN, Fri Nov 27 2026 (w/Claude)
 *
 * Purpose:   Test the band tightening's second grid (brief 26_0821-220)
 *            in cp9_IterateSeq2BandsELBanded(), truncated alignment, on
 *            CM-emitted sequences in long random flanks. With g1 and g2
 *            the smallest size over the steps of the first grid (scaled
 *            thresh2) and of the second (thresh2 as it is), each
 *            calculated here step by step:
 *            (1) a limit above g1 is met on the first grid
 *                (cp9b->aln_unscaled FALSE on return), and so is a
 *                limit above any size;
 *            (2) if g2 < g1, a limit between them is met on the second
 *                grid (aln_unscaled TRUE), below the limit;
 *            (3) a limit below both returns eslERANGE with both grids
 *                exhausted (tau at maxtau, thresholds at their limits);
 *            (4) the full-triangle ratchet (cp9_IterateSeq2Bands(), as
 *                search and the p7 hand-off use) never sets aln_unscaled.
 *            Case (2) must occur at least once.
 */
static void
utest_second_grid(ESL_RANDOMNESS *rng, CM_t *cm, int N, int be_verbose)
{
  char     errbuf[eslERRBUFSIZE], what[128];
  int      pass_idx = PLI_PASS_5P_AND_3P_ANY;
  double   tau0 = cm->tau;
  CP9_FMX *fmx  = CreateCP9FMatrix(1, cm->cp9->M);
  CP9_FMX *pmx  = CreateCP9FMatrix(1, cm->cp9->M);
  CP9_t   *cp9  = NULL;
  float    g1, g2, lim, mb;
  int      n, i, c, L, f5, f3, status, do_fwd_scan, do_bck_scan, ngrid2 = 0;
  ESL_SQ  *sq = NULL;
  ESL_DSQ *dsq;

  for(n = 0; n < N; n++) {
    if(EmitParsetree(cm, errbuf, rng, "s", TRUE, NULL, &sq, NULL) != eslOK) esl_fatal("EmitParsetree failed: %s", errbuf);
    f5  = cm->clen * (3 + esl_rnd_Roll(rng, 4));
    f3  = cm->clen * (3 + esl_rnd_Roll(rng, 4));
    L   = f5 + sq->n + f3;
    dsq = malloc(sizeof(ESL_DSQ) * (L+2));
    dsq[0] = dsq[L+1] = eslDSQ_SENTINEL;
    for(i = 1; i <= L; i++) dsq[i] = (i > f5 && i <= f5 + sq->n) ? sq->dsq[i-f5] : esl_rnd_Roll(rng, cm->abc->K);
    esl_sq_Destroy(sq); sq = NULL;

    if(cp9_Seq2PosteriorMatrix(cm, errbuf, fmx, pmx, pmx, dsq, 1, L, cm->cp9b, FALSE, pass_idx, &cp9, &do_fwd_scan, &do_bck_scan) != eslOK) esl_fatal("%s", errbuf);
    g1 = grid_min_need(cm, cp9, pmx, L, pass_idx, do_fwd_scan, do_bck_scan, tau0, FALSE);
    g2 = grid_min_need(cm, cp9, pmx, L, pass_idx, do_fwd_scan, do_bck_scan, tau0, TRUE);

    for(c = 0; c < 4; c++) {
      if     (c == 0) lim = 1e9;
      else if(c == 1) lim = g1 * 1.001 + 1e-6;
      else if(c == 2) { if(! (g2 < 0.99 * g1)) continue; lim = (g1 + g2) / 2.; ngrid2++; }
      else            lim = ESL_MIN(g1, g2) / 2.;
      snprintf(what, 128, "utest_second_grid seq %d (L %d) case %d, limit %.5f Mb (g1 %.5f, g2 %.5f)", n, L, c+1, lim, g1, g2);
      cm->tau = tau0; cm->cp9b->thresh1 = DEFAULT_CP9BANDS_THRESH1; cm->cp9b->thresh2 = DEFAULT_CP9BANDS_THRESH2;
      status = cp9_IterateSeq2BandsELBanded(cm, errbuf, dsq, 1, L, pass_idx, lim, FALSE, FALSE, TRUE, TRUE, FALSE, TRMODE_T, cm->maxtau, &mb);
      if(c < 3) {
        if(status != eslOK) esl_fatal("%s: status %d, %s", what, status, errbuf);
        if(! (mb < lim)) esl_fatal("%s: eslOK but %.5f Mb >= limit", what, mb);
        if(cm->cp9b->aln_unscaled != (c == 2)) esl_fatal("%s: aln_unscaled %d", what, cm->cp9b->aln_unscaled);
      }
      else {
        if(status != eslERANGE) esl_fatal("%s: status %d, expected eslERANGE", what, status);
        if(! cm->cp9b->aln_unscaled || cm->tau != cm->maxtau || cm->cp9b->thresh1 != MAX_CP9BANDS_THRESH1 || cm->cp9b->thresh2 != MIN_CP9BANDS_THRESH2)
          esl_fatal("%s: eslERANGE before both grids were exhausted", what);
      }
    }
    cm->tau = tau0; cm->cp9b->thresh1 = DEFAULT_CP9BANDS_THRESH1; cm->cp9b->thresh2 = DEFAULT_CP9BANDS_THRESH2;
    status = cp9_IterateSeq2Bands(cm, errbuf, dsq, 1, L, pass_idx, ESL_MIN(g1, g2) / 2., FALSE, FALSE, TRUE, TRUE, FALSE, TRMODE_T, cm->maxtau, &mb);
    if(status != eslOK && status != eslERANGE) esl_fatal("utest_second_grid seq %d (full triangle): %s", n, errbuf);
    if(cm->cp9b->aln_unscaled) esl_fatal("utest_second_grid seq %d: full-triangle ratchet set aln_unscaled", n);
    free(dsq);
  }
  cm->tau = tau0; cm->cp9b->thresh1 = DEFAULT_CP9BANDS_THRESH1; cm->cp9b->thresh2 = DEFAULT_CP9BANDS_THRESH2;
  cm->cp9b->aln_unscaled = FALSE;
  FreeCP9FMatrix(fmx);
  FreeCP9FMatrix(pmx);
  if(be_verbose) printf("utest_second_grid: %d sequences, %d with a limit met only on the second grid\n", N, ngrid2);
  if(ngrid2 == 0) esl_fatal("utest_second_grid: no sequence needed the second grid (%d sequences)", N);
}

int
main(int argc, char **argv)
{
  ESL_GETOPTS    *go = cm_CreateDefaultApp("hmmband_utest", options, -1, argc, argv, banner, usage);
  ESL_RANDOMNESS *r  = esl_randomness_Create(esl_opt_GetInteger(go, "-s"));
  int             S  = esl_opt_GetInteger(go, "-S");
  int             v  = esl_opt_GetBoolean(go, "-v");
  ESL_ALPHABET   *abc  = NULL;
  CM_FILE        *cmfp = NULL;
  CM_t           *cm   = NULL;
  char            errbuf[eslERRBUFSIZE];

  init_ilogsum();
  FLogsumInit();
  utest_ICP9PostSc(r, esl_opt_GetInteger(go, "-N"));

  if(esl_opt_ArgNumber(go) == 1) { /* CP9 Forward/Backward, posterior and band tests need a CM */
    if(cm_file_Open(esl_opt_GetArg(go, 1), NULL, FALSE, &cmfp, errbuf) != eslOK) esl_fatal("failed to open CM file: %s", errbuf);
    if(cm_file_Read(cmfp, TRUE, &abc, &cm) != eslOK) esl_fatal("failed to read CM: %s", cmfp->errbuf);
    cm_file_Close(cmfp);
    /* cmalign's default configuration: local, with CP9 local ends, truncated */
    cm->config_opts |= CM_CONFIG_LOCAL | CM_CONFIG_HMMLOCAL | CM_CONFIG_HMMEL | CM_CONFIG_TRUNC;
    if(cm_Configure(cm, errbuf, -1) != eslOK) esl_fatal("cm_Configure failed: %s", errbuf);
    if(v) printf("%s: M %d, EL flag %s, EL_M %s\n", cm->name, cm->cp9->M, (cm->cp9->flags & CPLAN9_EL) ? "on" : "off", cm->cp9->has_el[cm->cp9->M] ? "yes" : "no");
    utest_cp9_float_fb(r, cm, cm->cp9,  "cp9",  S, TRUE,  v);
    utest_cp9_float_fb(r, cm, cm->Tcp9, "Tcp9", S, FALSE, v);
    utest_second_grid(r, cm, ESL_MAX(2, S/4), v);
    FreeCM(cm);
    esl_alphabet_Destroy(abc);
  }
  else if(esl_opt_ArgNumber(go) != 0) esl_fatal("Incorrect number of command line arguments.\n%s", usage);

  esl_randomness_Destroy(r);
  esl_getopts_Destroy(go);
  return 0;
}
#endif /*CM_HMMBAND_TESTDRIVE*/
