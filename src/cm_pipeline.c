/* Infernal's accelerated seq/profile comparison pipeline.
 *  
 * Contents:
 *   1. CM_PIPELINE: allocation, initialization, destruction
 *   2. Pipeline API
 *   3. Non-API filter stage search functions.
 */
#include <esl_config.h>
#include <p7_config.h>
#include "config.h"

#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <limits.h>

#include "easel.h"
#include "esl_exponential.h"
#include "esl_getopts.h"
#include "esl_gumbel.h"
#include "esl_vectorops.h"

#include "hmmer.h"

#include "infernal.h"

/* Process-global record of the --nonull3 "no off-set stats, falling back
 * to default" condition (set in cm_pli_NewModel, reported to the stdout
 * report by cm_pli_ReportNoNull3Fallback()). Static so it dedups across
 * every CM, query sequence, pipeline, and worker thread to one line per
 * program run. 0: hasn't happened; 1: happened, not yet reported;
 * 2: reported. nonull3_fb_cmname is the first such CM's name. */
static int  nonull3_fb_state = 0;
static char nonull3_fb_cmname[CM_NONULL3_FB_NAMELEN];

static int  pli_p7_filter          (CM_PIPELINE *pli, P7_OPROFILE *om, P7_BG *bg, float *p7_evparam, P7_SCOREDATA *msvdata, const ESL_SQ *sq, int64_t **ret_ws, int64_t **ret_we, float **ret_wb, int **ret_wnmerged, int *ret_nwin);
static int  pli_p7_env_def         (CM_PIPELINE *pli, P7_OPROFILE *om, P7_BG *bg, float *p7_evparam, const ESL_SQ *sq, int64_t *ws, int64_t *we, int *wnmerged, int nwin, P7_HMM **opt_hmm, P7_PROFILE **opt_gm,
            P7_PROFILE **opt_Rgm, P7_PROFILE **opt_Lgm, P7_PROFILE **opt_Tgm, int64_t **ret_es, int64_t **ret_ee, float **ret_eb, P7_ALIDISPLAY ***ret_ead, int **ret_em, int *ret_nenv);
static int  pli_p7_split_window    (CM_PIPELINE *pli, int i, int pc_id, int *nwin, int64_t **ws, int64_t **we, int **wnmerged, int64_t **own_ws, int64_t **own_we, int **own_nm, int **own_pc, int *own_nalloc);
static int  pli_cyk_env_filter     (CM_PIPELINE *pli, off_t cm_offset, const ESL_SQ *sq, int64_t *p7es, int64_t *p7ee, float *p7eb, int *p7em, float *p7_evparam, int np7env, CM_t **opt_cm, int64_t **ret_es, int64_t **ret_ee, int *ret_nenv);
static int  pli_cyk_seq_filter     (CM_PIPELINE *pli, off_t cm_offset, const ESL_SQ *sq, CM_t **opt_cm, int64_t **ret_ws, int64_t **ret_we, int *ret_nwin);
static int  pli_final_stage        (CM_PIPELINE *pli, off_t cm_offset, const ESL_SQ *sq, int64_t *es, int64_t *ee, int nenv, CM_TOPHITS *hitlist, CM_t **opt_cm);
static int  pli_final_stage_hmmonly(CM_PIPELINE *pli, off_t cm_offset, P7_OPROFILE *om, P7_BG *bg, float *p7_evparam, const ESL_SQ *sq, int64_t *ws, int64_t *we, int nwin, CM_TOPHITS *hitlist, CM_t **opt_cm);
static int  pli_trm_F5_create_hits (CM_PIPELINE *pli, off_t cm_offset, P7_OPROFILE *om, const ESL_SQ *sq, float *p7_evparam, int64_t *es, int64_t *ee, float *eb, P7_ALIDISPLAY **ead, int nenv, int64_t start_offset, CM_TOPHITS *hitlist, CM_t **opt_cm);
static int  pli_dispatch_cm_search (CM_PIPELINE *pli, CM_t *cm, ESL_DSQ *dsq, int64_t start, int64_t stop, CM_TOPHITS *hitlist, float cutoff, float env_cutoff, int qdbidx, float *ret_sc, int64_t *opt_envi, int64_t *opt_envj);
static int  pli_align_hit          (CM_PIPELINE *pli, CM_t *cm, const ESL_SQ *sq, CM_HIT *hit);
static int  pli_scan_mode_read_cm  (CM_PIPELINE *pli, off_t cm_offset, float *p7_evparam, int p7_max_length, CM_t **ret_cm);

static int   pli_pass_statistics        (FILE *ofp, CM_PIPELINE *pli, CM_PLI_ACCT *A, int hg, int pass_idx);
static void  pli_passes_statistics      (FILE *ofp, CM_PIPELINE *pli, CM_PLI_ACCT *A, int hg, int do_passes, int do_sum);
static int   pli_hmmonly_pass_statistics(FILE *ofp, CM_PIPELINE *pli);
static int   pli_sum_statistics         (CM_PIPELINE *pli, CM_PLI_ACCT *A);
static void  pli_copy_subseq            (const ESL_SQ *src_sq, ESL_SQ *dest_sq, int64_t i, int64_t L);
static char *pli_describe_pass          (int pass_idx); 
static char *pli_describe_hits_for_pass (int pass_idx); 
static float pli_mxsize_limit_from_W    (int W);

static int   pli_check_one_or_zero_envelopes(int *nA);
static int   pli_get_pass_of_best_envelope(float **bAA, int *nA);
static int   pli_check_full_length_envelopes(int64_t **esAA, int64_t **eeAA, int *nA, int64_t L);
static int   pli_check_overlap_envelopes(int64_t **sAA, int64_t **eAA, int *nA, int best_pass_idx, int best_env_idx, int64_t start_offset, float min_fract, int *ret_val, char *errbuf);


/*****************************************************************
 * 1. The CM_PIPELINE object: allocation, initialization, destruction.
 *****************************************************************/

/* Function:  cm_pipeline_Create()
 * Synopsis:  Create a new accelerated comparison pipeline.
 * Incept:    EPN, Fri Sep 24 16:14:39 2010
 *            SRE, Fri Dec  5 10:11:31 2008 [Janelia] (p7_pipeline_Create())
 *
 * Purpose:   Given an application configuration structure <go>
 *            containing certain standardized options (described
 *            below), some initial guesses at the model size <M_hint>
 *            and sequence length <L_hint> that will be processed,
 *            and a <mode> that can be either <cm_SCAN_MODELS> or
 *            <cm_SEARCH_SEQS> depending on whether we're searching one sequence
 *            against a model database (cmscan mode) or one model
 *            against a sequence database (cmsearch mode); create new
 *            pipeline object.
 *
 *            In search mode, we would generally know the length of
 *            our query profile exactly, and would pass <cm->clen> as <M_hint>;
 *            in scan mode, we generally know the length of our query
 *            sequence exactly, and would pass <sq->n> as <L_hint>.
 *            Targets will come in various sizes as we read them,
 *            and the pipeline will resize any necessary objects as
 *            needed, so the other (unknown) length is only an
 *            initial allocation.
 *
 *            <Z> is passed as the database size, in residues, if
 *            known. If unknown, 0 should be passed as <Z>.
 *            
 *            The configuration <go> must include settings for the 
 *            following options:
 *            
 *            || option      ||            description                     || usually  ||
 *            | -g           |  configure CM for glocal alignment           |   FALSE   |
 *            | -Z           |  database size in Mb                         |    NULL   |
 *            | --acc        |  prefer accessions over names in output      |   FALSE   |
 *            | --noali      |  don't output alignments (smaller output)    |   FALSE   |
 *            | --verbose    |  verbose output mode                         |   FALSE   |
 *            | -E           |  report hits <= this E-value threshold       |    10.0   |
 *            | -T           |  report hits >= this bit score threshold     |    NULL   |
 *            | --incE       |  include hits <= this E-value threshold      |    0.01   |
 *            | --incT       |  include hits >= this bit score threshold    |    NULL   |
 *            | --cut_ga     |  model-specific thresholding using GA        |   FALSE   |
 *            | --cut_nc     |  model-specific thresholding using NC        |   FALSE   |
 *            | --cut_tc     |  model-specific thresholding using TC        |   FALSE   |
 *            | --notrunc    |  turn off truncated hit detection            |   FALSE   |
 *            | --anytrunc   |  allow full + trunc hits anywhere in the seq |   FALSE   |
 *            | --onlytrunc  |  allow only trunc hits anywhere in the seq   |   FALSE   |
 *            | --max        |  turn all heuristic filters off              |   FALSE   |
 *            | --nohmm      |  turn all HMM filters off                    |   FALSE   |
 *            | --mid        |  turn off MSV and Viterbi filters            |   FALSE   |
 *            | --default    |  default dbsize-dependent filtering strategy |    TRUE   |
 *            | --rfam       |  set filters to strict Rfam settings         |   FALSE   |
 *            | --FZ <x>     |  set filter thr as if dbsize were <x> Mb     |    NULL   |
 *            | --Fmid <x>   |  with --mid, set fwd filter thresholds to <x>|    NULL   |
 *            | --nonull3    |  turn off NULL3 correction                   |   FALSE   |
 *            | --mxsize <x> |  set max allowed HMM banded DP mx size to <x>|    128 Mb |
 *            | --cyk        |  set final search stage as CYK, not Inside   |   FALSE   |
 *            | --acyk       |  align hits with CYK, not optimal accuracy   |   FALSE   |
 *            | --wcx <x>    |  set cm->W as <x> * cm->clen                 |   FALSE   |
 *            | --toponly    |  only search top strand                      |   FALSE   |
 *            | --bottomonly |  only search bottom strand                   |   FALSE   |
 * *** all opts below this line are 'developer' options, only visible in cmsearch/cmscan via --devhelp 
 *            | --noF1       |  turn off MSV filter stage                   |   FALSE   |
 *            | --noF2       |  turn off Viterbi filter stage               |   FALSE   |
 *            | --noF3       |  turn off HMM local forward stage            |   FALSE   |
 *            | --noF4       |  turn off HMM glocal forward stage           |   FALSE   |
 *            | --noF6       |  turn off CYK filter stage                   |   FALSE   |
 *            | --doF1b      |  turn on  MSV composition bias filter        |   FALSE   |
 *            | --noF2b      |  turn off Viterbi composition bias filter    |   FALSE   |
 *            | --noF3b      |  turn off local forward bias filter          |   FALSE   |
 *            | --noF4b      |  turn off glocal forward bias filter         |   FALSE   |
 *            | --noF4bsplit |  don't rescore pieces of merged windows      |   FALSE   |
 *            |              |  that fail the glocal forward bias filter    |           |
 *            | --doF5b      |  turn on  per-envelope bias filter           |   TRUE    |
 * *** options for defining filter thresholds, usually NULL bc set in DB-size dependent manner
 *            | --F1         |  Stage 1  (MSV)         P value threshold    |    NULL   |
 *            | --F1b        |  Stage 1b (MSV bias)    P value threshold    |    NULL   |
 *            | --F2         |  Stage 2  (Vit)         P value threshold    |    NULL   |
 *            | --F2b        |  Stage 2b (Vit bias)    P value threshold    |    NULL   |
 *            | --F3         |  Stage 3  (lFwd)        P value threshold    |    NULL   |
 *            | --F3b        |  Stage 3b (lFwd bias)   P value threshold    |    NULL   |
 *            | --F4         |  Stage 4  (gFwd)        P value threshold    |    NULL   |
 *            | --F4b        |  Stage 4b (gFwd bias)   P value threshold    |    NULL   |
 *            | --F4bsplit   |  split merged windows failing 4b if F4 P <= x|    1e-3   |
 *            | --F5         |  Stage 5  (envdef)      P value threshold    |    NULL   |
 *            | --F5b        |  Stage 5b (envdef bias) P value threshold    |    NULL   |
 *            | --F6         |  Stage 6  (CYK)         P value threshold    |    NULL   |
 *            | --rt1        |  P7_DOMAINDEF rt1 parameter                  |    0.25   |
 *            | --rt2        |  P7_DOMAINDEF rt2 parameter                  |    0.10   |
 *            | --rt3        |  P7_DOMAINDEF rt3 parameter                  |    0.20   |
 *            | --ns         |  number of domain/envelope tracebacks        |     200   |
 *            | --ftau       |  HMM band tail loss prob for CYK filter      |    1e-4   |
 *            | --fsums      |  use sums to get CYK filter HMM bands        |   FALSE   |
 *            | --fqdb       |  use QDBs not HMM bands in CYK filter        |   FALSE   |
 *            | --fbeta      |  beta for QDBs in CYK filter                 |    1e-7   |
 *            | --fnonbanded |  run CYK filter without bands                |   FALSE   |
 *            | --nocykenv   |  do not redefine envelopes using CYK         |   FALSE   |
 *            | --cykenvx    |  P-value multiplier for CYK envelope redefn  |    NULL   |
 *            | --tau        |  HMM band tail loss prob for final round     |    5e-6   |
 *            | --qdb        |  use QDBs not HMM bands in final round       |   FALSE   |
 *            | --sums       |  use sums to get final round HMM bands       |   FALSE   |
 *            | --beta       |  beta for QDBs in final round                |   1e-15   |
 *            | --nonbanded  |  run CYK filter without bands                |   FALSE   |
 *            | --timeF1     |  abort after F1b stage, for timing expts     |   FALSE   | 
 *            | --timeF2     |  abort after F2b stage, for timing expts     |   FALSE   | 
 *            | --timeF3     |  abort after F3b stage, for timing expts     |   FALSE   | 
 *            | --timeF4     |  abort after F4b stage, for timing expts     |   FALSE   | 
 *            | --timeF5     |  abort after F5b stage, for timing expts     |   FALSE   | 
 *            | --timeF6     |  abort after F6  stage, for timing expts     |   FALSE   | 
 *            | --hmmwindows |  terminate after F3 stage, output windows    |   FALSE   | 
 *            | --nogreedy   |  use optimal CM hit resolution, not greedy   |   FALSE   |
 *            | --cp9noel    |  turn off EL state in CP9 HMM                |   FALSE   |
 *            | --cp9gloc    |  configure CP9 HMM in glocal mode            |   FALSE   |
 *            | --null2      |  turn on null2 biased composition model      |   FALSE   |
 *            | --maxtau     |  max tau during band tightening              |    0.01   |
 *            | --seed       |  RNG seed (0=use arbitrary seed)             |     181   |
 *
 * Returns:   ptr to new <cm_PIPELINE> object on success. Caller frees this
 *            with <cm_pipeline_Destroy()>.
 *
 * Throws:    <NULL> on allocation failure.
 */
CM_PIPELINE *
cm_pipeline_Create(ESL_GETOPTS *go, ESL_ALPHABET *abc, int clen_hint, int L_hint, int64_t Z, enum cm_zsetby_e Z_setby, enum cm_pipemodes_e mode)
{
  CM_PIPELINE *pli  = NULL;
  int          seed = esl_opt_GetInteger(go, "--seed");
  int          status;
  double       Z_Mb; /* database size in Mb */
  int          pass_idx; /* counter over passes */

  ESL_ALLOC(pli, sizeof(CM_PIPELINE));

  /* allocate matrices */
  if ((pli->fwd  = p7_omx_Create(clen_hint, L_hint, L_hint)) == NULL) goto ERROR;
  if ((pli->bck  = p7_omx_Create(clen_hint, L_hint, L_hint)) == NULL) goto ERROR;
  if ((pli->oxf  = p7_omx_Create(clen_hint, 0,      L_hint)) == NULL) goto ERROR;
  if ((pli->oxb  = p7_omx_Create(clen_hint, 0,      L_hint)) == NULL) goto ERROR;     
  if ((pli->gfwd = p7_gmx_Create(clen_hint, L_hint))         == NULL) goto ERROR;
  if ((pli->gbck = p7_gmx_Create(clen_hint, L_hint))         == NULL) goto ERROR;
  if ((pli->gxf  = p7_gmx_Create(clen_hint, L_hint))         == NULL) goto ERROR;
  if ((pli->gxb  = p7_gmx_Create(clen_hint, L_hint))         == NULL) goto ERROR;
  pli->gxfb  = NULL;   /* allocated on first use when do_p7band=TRUE */
  pli->gxbb  = NULL;
  if ((pli->p7tr = p7_trace_Create())                         == NULL) goto ERROR;
  pli->phi   = NULL;   /* allocated on first use when do_p7band=TRUE */
  pli->phi_M = 0;
  pli->band_kmin = NULL;
  pli->band_kmax = NULL;
  pli->band_L    = 0;
  pli->p7bnd     = NULL;
  pli->p7_fwdsc          = 0.0f;
  pli->p7_fwdsc_unbanded = 0.0f;
  pli->p7_window_start = 0;
  pli->do_p7deltrigger    = FALSE;
  pli->f6_pvalA           = NULL;
  pli->f6_pvalA_n         = 0;
  pli->f6_deltaA          = NULL;
  pli->f6_deltaA_n        = 0;
  pli->p7env_delta_pre    = NULL;
  pli->p7env_bias         = NULL;
  pli->p7env_winoff       = NULL;
  pli->f7env_merged       = NULL;
  pli->f7env_merged_n     = 0;
  pli->cur_env_merged     = FALSE;
  pli->p7pn_nenv       = 0;
  pli->p7pn_nenv_alloc = 0;
  pli->p7pn_M          = 0;
  pli->p7pn_es         = NULL;
  pli->p7pn_ee         = NULL;
  pli->p7pn_pass       = NULL;
  pli->p7pn_min_m      = NULL;
  pli->p7pn_max_m      = NULL;
  pli->p7pn_min_i      = NULL;
  pli->p7pn_max_i      = NULL;
  pli->p7pn_min_d      = NULL;
  pli->p7pn_max_d      = NULL;
  pli->p7pn_pocc       = NULL;
  pli->stg_time_F1F3     = 0.0;
  pli->stg_time_gmsv     = 0.0;
  pli->stg_time_seq2bands = 0.0;
  pli->stg_time_F4       = 0.0;
  pli->stg_time_F5       = 0.0;
  pli->stg_time_F6       = 0.0;
  pli->stg_time_F6_cp9bands = 0.0;
  pli->stg_time_F6_cykdp    = 0.0;
  pli->stg_time_F7_cp9bands = 0.0;
  pli->stg_time_F7_dp       = 0.0;
  pli->stg_time_F7_aln      = 0.0;
  pli->last_dispatch_cp9bands = 0.0;
  pli->last_dispatch_dp       = 0.0;
  /* stage timing is reported only with --devdiag, so only time stages then */
  pli->stg_w = NULL;
  if (cm_StageVerbose() && (pli->stg_w = esl_stopwatch_Create()) == NULL) goto ERROR;
  pli->p7gm = NULL;
  pli->p7bg = NULL;

  /* Initializations */
  pli->mode         = mode;
  pli->abc          = abc;  
  pli->errbuf[0]    = '\0'; 
  pli->maxW         = 0;    /* model-dependent, invalid until cm_pli_NewModel() is called */
  pli->cmW          = 0;    /* model-dependent, invalid until cm_pli_NewModel() is called */
  pli->clen         = 0;    /* model-dependent, invalid until cm_pli_NewModel() is called */
  pli->cur_cm_idx   = -1;   /* model-dependent, invalid until cm_pli_NewModel() is called */
  pli->cur_clan_idx = -1;   /* model-dependent, invalid until cm_pli_NewModel() is called */
  pli->cur_seq_idx  = -1;   /* sequence-dependent, invalid until cm_pli_NewSeq() is called */
  pli->cur_pass_idx = -1;   /* pipeline-pass-dependent, updated in cm_Pipeline() */
  pli->cmfp         = NULL; /* set by caller only if we're a scan pipeline (i.e. set in cmscan) */

  /* Accounting, as we collect results */
  pli->nseqs           = 0;
  pli->nmodels         = 0;
  pli->nnodes          = 0;
  pli->nmodels_hmmonly = 0;
  pli->nnodes_hmmonly  = 0;
  pli->nmodels_hmmonly_glocal = 0;
  pli->nnodes_hmmonly_glocal  = 0;
  for(pass_idx = 0; pass_idx < NPLI_PASSES; pass_idx++) { 
    cm_pli_ZeroAccounting(&(pli->acct_cm[pass_idx]));
    cm_pli_ZeroAccounting(&(pli->acct_hg[pass_idx]));
  }
  pli->acct = pli->acct_cm;

  /* Normally, we reinitialize the RNG to the original seed every time we're
   * about to collect a stochastic trace ensemble. This eliminates run-to-run
   * variability. As a special case, if seed==0, we choose an arbitrary one-time 
   * seed: time() sets the seed, and we turn off the reinitialization.
   */
  pli->r                  =  esl_randomness_CreateFast(seed);
  pli->do_reseeding       = (seed == 0) ? FALSE : TRUE;
  pli->ddef               = p7_domaindef_Create(pli->r);
  pli->ddef->do_reseeding = pli->do_reseeding;

  /* Miscellaneous parameters */
  if(esl_opt_IsOn(go, "--mxsize")) { 
    pli->mxsize_limit = esl_opt_GetReal(go, "--mxsize");
    pli->mxsize_set   = TRUE;
  }
  else { 
    pli->mxsize_limit = 0.;
    pli->mxsize_set   = FALSE;
  }  
  pli->do_top             = esl_opt_GetBoolean(go, "--bottomonly") ? FALSE : TRUE;
  pli->do_bot             = esl_opt_GetBoolean(go, "--toponly")    ? FALSE : TRUE;
  pli->be_verbose         = esl_opt_GetBoolean(go, "--verbose")    ? TRUE  : FALSE;
  pli->show_accessions    = esl_opt_GetBoolean(go, "--acc")        ? TRUE  : FALSE;
  pli->show_alignments    = esl_opt_GetBoolean(go, "--noali")      ? FALSE : TRUE;
  pli->maxtau             = esl_opt_GetReal   (go, "--maxtau");
  pli->do_wcx             = esl_opt_IsUsed    (go, "--wcx")        ? TRUE  : FALSE;
  pli->wcx                = esl_opt_IsUsed    (go, "--wcx")        ? esl_opt_GetReal(go, "--wcx") : 0.;
  pli->do_one_cmpass      = esl_opt_GetBoolean(go, "--onepass")    ? TRUE  : FALSE;
  pli->do_one_cmpass_olap = esl_opt_GetBoolean(go, "--olonepass")  ? TRUE  : FALSE;
  pli->do_not_iterate     = esl_opt_GetBoolean(go, "--noiter")     ? TRUE  : FALSE;
  pli->do_time_F1         = esl_opt_GetBoolean(go, "--timeF1")     ? TRUE  : FALSE;
  pli->do_time_F2         = esl_opt_GetBoolean(go, "--timeF2")     ? TRUE  : FALSE;
  pli->do_time_F3         = esl_opt_GetBoolean(go, "--timeF3")     ? TRUE  : FALSE;
  pli->do_time_F4         = esl_opt_GetBoolean(go, "--timeF4")     ? TRUE  : FALSE;
  pli->do_time_F5         = esl_opt_GetBoolean(go, "--timeF5")     ? TRUE  : FALSE;
  pli->do_time_F6         = esl_opt_GetBoolean(go, "--timeF6")     ? TRUE  : FALSE;
  pli->do_trm_F3          = esl_opt_GetBoolean(go, "--hmmwindows") ? TRUE  : FALSE;
  /* --vitband is default-OFF in v1.2 (hub decision D4, brief 26_0316-035); it
   * was default-on earlier in development. It is now opt-in via --vitband.
   * --novitband is retained as a no-op (scripts in several sister projects
   * pass it as the 1.2 mitigation) and still wins should it ever coexist with
   * --vitband, though the two are declared mutually incompatible in the
   * cmsearch/cmscan option tables so that combination errors out first.
   * --p7post_cp9b is default-on but gated on do_vitband, so it follows
   * --vitband to FALSE by default for free (no point doing p7-posterior CP9
   * bands if vitband isn't producing p7 F/B matrices in the first place);
   * --nop7post_cp9b still disables it independently. */
  pli->do_msvband         = esl_opt_GetBoolean(go, "--msvband")  ? TRUE : FALSE;
  pli->do_vitband         = (! pli->do_msvband &&
			     esl_opt_GetBoolean(go, "--vitband") &&
			     ! esl_opt_GetBoolean(go, "--novitband"))      ? TRUE : FALSE;
  pli->vitband_local      = esl_opt_GetBoolean(go, "--vitblocal") ? TRUE : FALSE;
  pli->do_p7post_cp9b     = (pli->do_vitband &&
			     ! esl_opt_GetBoolean(go, "--nop7post_cp9b")) ? TRUE : FALSE;
  pli->do_p7deltrigger    = esl_opt_IsOn(go, "--p7deltrigger")    ? TRUE : FALSE;
  pli->do_pnmono          = esl_opt_GetBoolean(go, "--pnmono")        ? TRUE : FALSE;
  pli->do_pnmono_print    = esl_opt_GetBoolean(go, "--pnmono-print")  ? TRUE : FALSE;
  pli->p7band_pad         = esl_opt_IsOn(go, "--p7bpad")    ? esl_opt_GetInteger(go, "--p7bpad") : 3;
  pli->p7_cm_nodepad         = NULL; /* built lazily when CM is available */
  pli->p7_cm_nodepad_M       = 0;    /* 0 = pad vector not yet loaded; set to M on load, guards reload */
  pli->p7nodepad_file     = esl_opt_IsOn(go, "--p7nodepad-file") ? esl_opt_GetString(go, "--p7nodepad-file") : NULL;
  pli->p7nodepad_plus     = esl_opt_GetInteger(go, "--p7padplus");
  pli->p7vit_hopback      = esl_opt_GetInteger(go, "--p7vit-hopback");
  pli->p7vitend           = esl_opt_GetInteger(go, "--p7vitend");
  pli->do_cykbands        = (esl_opt_IsOn(go, "--cykbands"))   ? TRUE : FALSE;
  pli->do_cykbands_strict = (esl_opt_IsOn(go, "--cykbands-strict")) ? TRUE : FALSE;
  pli->cyk_bpad           = esl_opt_IsOn(go, "--cykbpad")     ? esl_opt_GetInteger(go, "--cykbpad") : 10;
  pli->cyk_envtree        = NULL;
  pli->cyk_envtree_es     = -1;
  pli->cyk_envtree_ee     = -1;
  pli->last_dispatch_tr   = NULL;
  pli->cyk_envtreeA       = NULL;
  pli->cyk_envtreeA_es    = NULL;
  pli->cyk_envtreeA_ee    = NULL;
  pli->cyk_envtreeA_n     = 0;
  pli->use_stored_cp9b    = FALSE;
  pli->cykbands_high_conf = FALSE;

  pli->p7post_thresh      = esl_opt_IsOn(go, "--p7pthr")    ? (float) esl_opt_GetReal(go, "--p7pthr") : 1e-5f;
  pli->p7post_tau         = esl_opt_IsOn(go, "--p7tau")     ? (float) esl_opt_GetReal(go, "--p7tau")  : -1.0f;
  pli->p7sc               = esl_opt_IsOn(go, "--p7sc")      ? (float) esl_opt_GetReal(go, "--p7sc")     : 0.0f;
  pli->p7len              = esl_opt_IsOn(go, "--p7len")     ? esl_opt_GetInteger(go, "--p7len")          : 0;
  pli->p7end              = esl_opt_IsOn(go, "--p7end")     ? esl_opt_GetInteger(go, "--p7end")          : 0;
  pli->p7mprob            = esl_opt_IsOn(go, "--p7mprob")   ? (float) esl_opt_GetReal(go, "--p7mprob")  : 0.0f;
  pli->p7mcprob           = esl_opt_IsOn(go, "--p7mcprob")  ? (float) esl_opt_GetReal(go, "--p7mcprob") : 0.0f;
  pli->p7iprob            = esl_opt_IsOn(go, "--p7iprob")   ? (float) esl_opt_GetReal(go, "--p7iprob")  : 1.0f;
  pli->p7ilprob           = esl_opt_IsOn(go, "--p7ilprob")  ? (float) esl_opt_GetReal(go, "--p7ilprob") : 1.0f;

  /* hard-coded miscellaneous parameters that were command-line
   * settable in past testing, and could be in future testing.
   */
  pli->smult           = 2.0;
  pli->wmult           = 1.0;
  pli->mlmult          = 0.1;
  pli->cmult           = 1.25; 
  /* NOTE: pli->cmult is tied to the minimum allowable value for --wcx
   * in cmsearch.c and cmscan.c (they're both 1.25). If you change
   * one, change both.
   */
  
  /* Configure reporting thresholds */
  pli->by_E            = TRUE;
  pli->E               = esl_opt_GetReal(go, "-E");
  pli->T               = 0.0;
  pli->use_bit_cutoffs = FALSE;
  if (esl_opt_IsOn(go, "-T")) { 
    pli->T    = esl_opt_GetReal(go, "-T"); 
    pli->by_E = FALSE;
  } 

  /* Configure inclusion thresholds */
  pli->inc_by_E           = TRUE;
  pli->incE               = esl_opt_GetReal(go, "--incE");
  pli->incT               = 0.0;
  if (esl_opt_IsOn(go, "--incT")) { 
    pli->incT     = esl_opt_GetReal(go, "--incT"); 
    pli->inc_by_E = FALSE;
  } 

  /* Configure for one of the model-specific thresholding options */
  if (esl_opt_GetBoolean(go, "--cut_ga")) {
    pli->T        = 0.0;
    pli->by_E     = FALSE;
    pli->incT     = 0.0;
    pli->inc_by_E = FALSE;
    pli->use_bit_cutoffs = CMH_GA;
  }
  if (esl_opt_GetBoolean(go, "--cut_nc")) { 
    pli->T        = 0.0;
    pli->by_E     = FALSE;
    pli->incT     = 0.0;
    pli->inc_by_E = FALSE;
    pli->use_bit_cutoffs = CMH_NC;
  }
  if (esl_opt_GetBoolean(go, "--cut_tc")) { 
    pli->T        = 0.0;
    pli->by_E     = FALSE;
    pli->incT     = 0.0;
    pli->inc_by_E = FALSE;
    pli->use_bit_cutoffs = CMH_TC;
  }

  /* Configure envelope definition parameters */
  pli->rt1            = esl_opt_GetReal(go, "--rt1");
  pli->rt2            = esl_opt_GetReal(go, "--rt2");
  pli->rt3            = esl_opt_GetReal(go, "--rt3");
  pli->ns             = esl_opt_GetInteger(go, "--ns");
  pli->ddef->rt1      = pli->rt1;
  pli->ddef->rt2      = pli->rt2;
  pli->ddef->rt3      = pli->rt3;
  pli->ddef->nsamples = pli->ns;

  /* configure truncation hit allowance parameters */
  if(esl_opt_GetBoolean(go, "--anytrunc")) { 
    pli->do_trunc_ends    = FALSE;
    pli->do_trunc_any     = TRUE;
    pli->do_trunc_int     = FALSE;
    pli->do_trunc_only    = FALSE;
    pli->do_trunc_5p_ends = FALSE;
    pli->do_trunc_3p_ends = FALSE;
  }
  else if(esl_opt_GetBoolean(go, "--inttrunc")) {
    pli->do_trunc_ends    = FALSE;
    pli->do_trunc_any     = FALSE;
    pli->do_trunc_int     = TRUE;
    pli->do_trunc_only    = FALSE;
    pli->do_trunc_5p_ends = FALSE;
    pli->do_trunc_3p_ends = FALSE;
  }
  else if(esl_opt_GetBoolean(go, "--onlytrunc")) {
    pli->do_trunc_ends    = FALSE;
    pli->do_trunc_any     = FALSE;
    pli->do_trunc_int     = FALSE;
    pli->do_trunc_only    = TRUE;
    pli->do_trunc_5p_ends = FALSE;
    pli->do_trunc_3p_ends = FALSE;
  }
  else if(esl_opt_GetBoolean(go, "--notrunc")) { 
    pli->do_trunc_ends    = FALSE;
    pli->do_trunc_any     = FALSE;
    pli->do_trunc_int     = FALSE;
    pli->do_trunc_only    = FALSE;
    pli->do_trunc_5p_ends = FALSE;
    pli->do_trunc_3p_ends = FALSE;
  }
  else if(esl_opt_GetBoolean(go, "--5trunc")) { 
    pli->do_trunc_ends    = FALSE;
    pli->do_trunc_any     = FALSE;
    pli->do_trunc_int     = FALSE;
    pli->do_trunc_only    = FALSE;
    pli->do_trunc_5p_ends = TRUE;
    pli->do_trunc_3p_ends = FALSE;
  }
  else if(esl_opt_GetBoolean(go, "--3trunc")) { 
    pli->do_trunc_ends    = FALSE;
    pli->do_trunc_any     = FALSE;
    pli->do_trunc_int     = FALSE;
    pli->do_trunc_only    = FALSE;
    pli->do_trunc_5p_ends = FALSE;
    pli->do_trunc_3p_ends = TRUE;
  }
  else { /* default */
    pli->do_trunc_ends    = TRUE;
    pli->do_trunc_any     = FALSE;
    pli->do_trunc_int     = FALSE;
    pli->do_trunc_only    = FALSE;
    pli->do_trunc_5p_ends = FALSE;
    pli->do_trunc_3p_ends = FALSE;
  }

  /* Set Z, the search space size. This is used for E-value
   * calculations and for setting filter thresholds by default
   * (i.e. if none of --max, --nohmm, --mid, --rfam are used) which is
   * why we do this here, before setting filter thresholds.  The
   * database size was passed in, if -Z <x> enabled, we overwrite the
   * passed in value with <x>.
   */
  if (esl_opt_IsOn(go, "-Z")) { 
      pli->Z_setby = CM_ZSETBY_OPTION;
      pli->Z       = (int64_t) (esl_opt_GetReal(go, "-Z") * 1000000.); 
  }
  else { 
    pli->Z       = Z;       /* Z is an input variable to this function */
    pli->Z_setby = Z_setby; /* so is Z_setby */
  }

  /********************************************************************************/
  /* Configure acceleration pipeline by setting filter on/off parameters
   * and filter thresholds. (Note: we set HMM only filter parameters later
   * independently of these.)
   *
   * Two steps:
   * 1. Set filter parameters based on which of the five filtering strategies 
   *    we're using.
   * 2. Overwrite any filter parameters set on the command-line.
   *
   * The five exclusive filtering strategies: 
   * 1. --max:     turn off all filters
   * 2. --nohmm:   turn off all HMM filters
   * 3. --mid:     turn off MSV/Viterbi HMM filters
   * 4. --rfam:    use all filters with strict thresholds (as if DB was size of RFAMSEQ)
   * 5. default:   use all filters with DB-size dependent thresholds
   *
   * strategy       F1?*  F2/F2b?  F3/F3b?  F4/F4b?    F5?**      F6?
   * --------    -------  -------  -------  -------  -------  -------  
   * --max           off      off      off      off      off      off
   * --nohmm         off      off      off      off      off       on
   * --mid           off      off       on       on       on       on
   * --rfam           on       on       on       on       on       on
   * default          on       on       on       on       on       on
   * 
   *   * By default, F1b is always off.
   *  ** By default, F5b is always off.
   *
   * First set defaults, then make nec changes if --max, --nohmm, --mid, --rfam
   */
  pli->do_max            = FALSE;
  pli->do_nohmm          = FALSE;
  pli->do_mid            = FALSE;
  pli->do_rfam           = FALSE;
  pli->do_hmmonly_cur    = FALSE;
  pli->do_hmmonly_glocal_cur = FALSE;
  pli->do_hmmonly_always = FALSE;
  pli->do_hmmonly_never  = FALSE;
  pli->do_msv            = TRUE;
  pli->do_msvbias        = FALSE;
  pli->do_vit            = TRUE;
  pli->do_vitbias        = TRUE;
  pli->do_fwd            = TRUE;
  pli->do_fwdbias        = TRUE;
  pli->do_gfwd           = TRUE;
  pli->do_gfwdbias       = TRUE;
  pli->do_f4bsplit       = TRUE;
  pli->F4bsplitP         = DEFAULT_F4BSPLIT_P;
  pli->do_edef           = TRUE;
  pli->do_edefbias       = FALSE;
  pli->do_fcyk           = TRUE;

  if(esl_opt_GetBoolean(go, "--max")) { 
    pli->do_max = TRUE;
    pli->do_msv     = pli->do_vit     = pli->do_fwd     = pli->do_gfwd     = pli->do_edef     = pli->do_fcyk    = FALSE; 
    pli->do_msvbias = pli->do_vitbias = pli->do_fwdbias = pli->do_gfwdbias = pli->do_edefbias = pli->do_fcykenv = FALSE;
    pli->F1  = pli->F2  = pli->F3  = pli->F4  = pli->F5  = pli->F6 = 1.0;
    pli->F1b = pli->F2b = pli->F3b = pli->F4b = pli->F5b = pli->F6 = 1.0;
    /* D&C truncated alignment is not robust, so we don't allow it */
    pli->do_trunc_ends    = FALSE;
    pli->do_trunc_any     = FALSE;
    pli->do_trunc_int     = FALSE;
    pli->do_trunc_only    = FALSE;
    pli->do_trunc_5p_ends = FALSE;
    pli->do_trunc_3p_ends = FALSE;
  }
  else if(esl_opt_GetBoolean(go, "--nohmm")) { 
    pli->do_nohmm  = TRUE;
    pli->do_msv     = pli->do_vit     = pli->do_fwd     = pli->do_gfwd     = pli->do_edef     = FALSE;
    pli->do_msvbias = pli->do_vitbias = pli->do_fwdbias = pli->do_gfwdbias = pli->do_edefbias = FALSE;
    pli->F1  = pli->F2  = pli->F3  = pli->F4  = pli->F5  = 1.0;
    pli->F1b = pli->F2b = pli->F3b = pli->F4b = pli->F5b = 1.0;
    pli->F6  = 0.0001; /* default F6, we'll change this below if --F6 was used */
    /* D&C truncated alignment is not robust, so we don't allow it */
    pli->do_trunc_ends    = FALSE;
    pli->do_trunc_any     = FALSE;
    pli->do_trunc_int     = FALSE;
    pli->do_trunc_only    = FALSE;
    pli->do_trunc_5p_ends = FALSE;
    pli->do_trunc_3p_ends = FALSE;
  }
  else if(esl_opt_GetBoolean(go, "--mid")) { 
    pli->do_mid  = TRUE;
    pli->do_msv     = pli->do_vit     = FALSE;
    pli->do_msvbias = pli->do_vitbias = FALSE;
    pli->F1  = pli->F2  = 1.0;
    pli->F1b = pli->F2b = 1.0;
    pli->F3  = pli->F3b = pli->F4 = pli->F4b = pli->F5 = pli->F5b = esl_opt_GetReal(go, "--Fmid");
    pli->F6  = 0.0001; /* default F6, we'll change this below if --F6 was used */
  }
  else if(esl_opt_GetBoolean(go, "--rfam")) { 
    pli->do_rfam = TRUE;
    pli->F1 = 0.06;
    pli->F2 = pli->F2b = 0.02;
    pli->F3 = pli->F3b = 0.0002;
    pli->F4 = pli->F4b = 0.0002;
    pli->F5 = pli->F5b = 0.0002;
    pli->F6 = 0.0001;
    /* these are the same as the defaults for a 20 Gb database or larger */
  }
  else { 
    /* None of --max, --nohmm, --mid, --rfam, --hmmonly enabled, use
     * default strategy, set filter thresholds dependent on Z, which
     * was set above. These default thresholds are hard-coded and were
     * determined by a systematic search over possible filter
     * threshold combinations.  xref:
     * ~nawrockie/notebook/11_0513_inf_dcmsearch_thresholds/00LOG
     */
    Z_Mb = esl_opt_IsOn(go, "--FZ") ? esl_opt_GetReal(go, "--FZ") : pli->Z / 1000000.;
    /* None of --max, --nohmm, --mid, --rfam enabled, use default
     * strategy, set filter thresholds dependent on Z, which was set
     * above. These default thresholds are hard-coded and were determined
     * by a systematic search over possible filter threshold combinations.
     * xref: ~nawrockie/notebook/12_0319_inf_finalize_filter_thresholds/00LOG
     */
    Z_Mb = esl_opt_IsUsed(go, "--FZ") ? esl_opt_GetReal(go, "--FZ") : pli->Z / 1000000.;

    /* turn off MSV bias filter and env def bias filter */
    pli->do_msvbias = pli->do_edefbias = FALSE;
    pli->F1b = pli->F5b = 1.0; /* these are irrelevant */

    /* set all other thresholds to db size defaults.
     * These are the 1.1.5 values. An April 2026 retune (6aef93c8) was
     * tuned with --vitband and node pads, neither of which is on by
     * default. In the default pipeline it gave a 1-7% lower MER on
     * rmark4h but was 1.2-3.1x slower per range, and it lost a
     * full-length tRNA hit in the tutorial genome (briefs 26_0821-131,
     * 26_0821-184). A retune for the 1.2 default pipeline (no --vitband,
     * no node pads, the CM's own ML HMM as the filter; hub row R14)
     * would change only the numbers below.
     */
    if(Z_Mb >= (20000. - eslSMALLX1)) { /* Z >= 20 Gb */
      pli->F1 = 0.06;
      pli->F2 = pli->F2b = 0.02;
      pli->F3 = pli->F3b = 0.0002;
      pli->F4 = pli->F4b = 0.0002;
      pli->F5 = pli->F5b = 0.0002;
      pli->F6 = 0.0001;
    }
    else if(Z_Mb >= (2000. - eslSMALLX1)) { /* 20 Gb > Z >= 2 Gb */
      pli->F1 = 0.15;
      pli->F2 = pli->F2b = 0.15;
      pli->F3 = pli->F3b = 0.0002;
      pli->F4 = pli->F4b = 0.0002;
      pli->F5 = pli->F5b = 0.0002;
      pli->F6 = 0.0001;
    }
    else if(Z_Mb >= (200. - eslSMALLX1)) { /* 2 Gb > Z >= 200 Mb */
      pli->F1 = 0.15;
      pli->F2 = pli->F2b = 0.15;
      pli->F3 = pli->F3b = 0.0008;
      pli->F4 = pli->F4b = 0.0008;
      pli->F5 = pli->F5b = 0.0008;
      pli->F6 = 0.0001;
    }
    else if(Z_Mb >= (20. - eslSMALLX1)) { /* 200 Mb  > Z >= 20 Mb */
      pli->F1 = pli->F1b = 0.35;
      pli->F2 = pli->F2b = 0.15;
      pli->F3 = pli->F3b = 0.003;
      pli->F4 = pli->F4b = 0.003;
      pli->F5 = pli->F5b = 0.003;
      pli->F6 = 0.0001;
    }
    else if(Z_Mb >= (2. - eslSMALLX1)) { /* 20 Mb  > Z >= 2 Mb */
      pli->F1 = 0.35;
      pli->do_vit = pli->do_vitbias = FALSE;
      pli->F2 = pli->F2b = 1.00; /* these are irrelevant */
      pli->F3 = pli->F3b = 0.005;
      pli->F4 = pli->F4b = 0.005;
      pli->F5 = pli->F5b = 0.005;
      pli->F6 = 0.0001;
    }
    else { /* 2 Mb  > Z */
      pli->F1 = 0.35;
      pli->do_vit = pli->do_vitbias = FALSE;
      pli->F2 = pli->F2b = 1.00; /* these are irrelevant */
      pli->F3 = pli->F3b = 0.02;
      pli->F4 = pli->F4b = 0.02;
      pli->F5 = pli->F5b = 0.02;
      pli->F6 = 0.0001;
    }
  } /* end of 'else' entered if none of --max, --nohmm, --mid, --rfam used */

  /* Filter on/off parameters and thresholds are now completely set
   * based on filtering strategy. Final step is to overwrite any that
   * the user set on the command-line. (Only expert users should be
   * doing this.) 
   * 
   * We have to be careful here to not turn on filters that our
   * strategy disallows. The definition of ESL_GETOPTS <go> should
   * enforce that incompatible options cause a failure (and thus will
   * never exist in <go>), but we do a second check here for some
   * combinations.
   */
  if((! pli->do_max) && (! pli->do_nohmm) && (! pli->do_mid)) { 
    if(esl_opt_IsOn(go, "--F1"))  { pli->do_msv      = TRUE; pli->F1  = ESL_MIN(1.0, esl_opt_GetReal(go, "--F1"));  }
    if(esl_opt_IsOn(go, "--F1b")) { pli->do_msvbias  = TRUE; pli->F1b = ESL_MIN(1.0, esl_opt_GetReal(go, "--F1b")); }
    if(esl_opt_IsOn(go, "--F2"))  { pli->do_vit      = TRUE; pli->F2  = ESL_MIN(1.0, esl_opt_GetReal(go, "--F2"));  }
    if(esl_opt_IsOn(go, "--F2b")) { pli->do_vitbias  = TRUE; pli->F2b = ESL_MIN(1.0, esl_opt_GetReal(go, "--F2b")); }
  }
  if((! pli->do_max) && (! pli->do_nohmm)) { 
    if(esl_opt_IsOn(go, "--F3"))  { pli->do_fwd        = TRUE; pli->F3  = ESL_MIN(1.0, esl_opt_GetReal(go, "--F3"));  }
    if(esl_opt_IsOn(go, "--F3b")) { pli->do_fwdbias    = TRUE; pli->F3b = ESL_MIN(1.0, esl_opt_GetReal(go, "--F3b")); }
    if(esl_opt_IsOn(go, "--F4"))  { pli->do_gfwd       = TRUE; pli->F4  = ESL_MIN(1.0, esl_opt_GetReal(go, "--F4"));  }
    if(esl_opt_IsOn(go, "--F4b")) { pli->do_gfwdbias   = TRUE; pli->F4b = ESL_MIN(1.0, esl_opt_GetReal(go, "--F4b")); }
    if(esl_opt_IsOn(go, "--F5"))  { pli->do_edef       = TRUE; pli->F5  = ESL_MIN(1.0, esl_opt_GetReal(go, "--F5"));  }
    if(esl_opt_IsOn(go, "--F5b")) { pli->do_edefbias   = TRUE; pli->F5b = ESL_MIN(1.0, esl_opt_GetReal(go, "--F5b")); }
  }
  if(! pli->do_max) { 
    if(esl_opt_IsOn(go, "--F6"))  { pli->do_fcyk     = TRUE; pli->F6  = ESL_MIN(1.0, esl_opt_GetReal(go, "--F6"));  }
  }

  if(esl_opt_GetBoolean(go, "--noF1"))     pli->do_msv  = FALSE; 
  if(esl_opt_GetBoolean(go, "--noF2"))     pli->do_vit  = FALSE; 
  if(esl_opt_GetBoolean(go, "--noF3"))     pli->do_fwd  = FALSE; 
  if(esl_opt_GetBoolean(go, "--noF4"))     pli->do_gfwd = FALSE; 
  if(esl_opt_GetBoolean(go, "--noF6"))     pli->do_fcyk = FALSE; 

  if((! pli->do_max) && (! pli->do_nohmm) && (! pli->do_mid)) { 
    if(esl_opt_GetBoolean(go, "--doF1b"))    pli->do_msvbias    = TRUE;
  }
  if(esl_opt_GetBoolean(go, "--noF2b"))    pli->do_vitbias  = FALSE;
  if(esl_opt_GetBoolean(go, "--noF3b"))    pli->do_fwdbias  = FALSE;
  if(esl_opt_GetBoolean(go, "--noF4b"))    pli->do_gfwdbias = FALSE;
  if(esl_opt_GetBoolean(go, "--noF4bsplit")) pli->do_f4bsplit = FALSE;
  if(esl_opt_IsOn(go, "--F4bsplit"))         pli->F4bsplitP   = esl_opt_GetReal(go, "--F4bsplit");
  if(esl_opt_GetBoolean(go, "--doF5b"))    pli->do_edefbias = TRUE;

  /* set HMM only thresholds and filter stage on/off parameters, these
   * will only be relevant in HMM only mode (for all models if
   * pli->do_hmmonly_always, or all models with 0 basepairs if
   * (!pli->no_hmmonly)).
   *
   * First set defaults, then change them if nec.
   */
  pli->do_hmmonly_always = (esl_opt_GetBoolean(go, "--hmmonly"))   ? TRUE : FALSE;
  pli->do_hmmonly_never  = (esl_opt_GetBoolean(go, "--nohmmonly") || 
			    esl_opt_GetBoolean(go, "--max")       || 
			    esl_opt_GetBoolean(go, "--nohmm")) ? TRUE : FALSE;
  /* pli->do_hmmonly_cur and pli->do_hmmonly_glocal_cur are set in cm_pli_NewModel(), stay FALSE until then */
  pli->do_max_hmmonly    = FALSE;
  pli->do_bias_hmmonly   = TRUE;
  pli->do_null2_hmmonly  = TRUE;
  pli->F1_hmmonly = ESL_MIN(1.0, esl_opt_GetReal(go, "--hmmF1"));
  pli->F2_hmmonly = ESL_MIN(1.0, esl_opt_GetReal(go, "--hmmF2"));
  pli->F3_hmmonly = ESL_MIN(1.0, esl_opt_GetReal(go, "--hmmF3"));
  /* F4 (glocal Forward) and F5 (glocal envelope definition) are only used
   * in glocal HMM-only mode (--hmmonly -g), where F5-surviving envelopes are
   * reported as hits. There is no F5 bias filter in that mode.
   */
  pli->F4_hmmonly  = 0.0002;
  pli->F4b_hmmonly = 0.0002;
  pli->F5_hmmonly  = 0.0002;
  if(esl_opt_GetBoolean(go, "--hmmmax")) { 
    pli->do_max_hmmonly  = TRUE;
    pli->do_bias_hmmonly = FALSE;
    pli->F1_hmmonly  = 0.3;
    pli->F2_hmmonly  = 1.0;
    pli->F3_hmmonly  = 1.0;
    pli->F4_hmmonly  = 1.0;
    pli->F4b_hmmonly = 1.0;
    pli->F5_hmmonly  = 1.0;
  }
  if(esl_opt_GetBoolean(go, "--hmmnonull2")) pli->do_null2_hmmonly = FALSE;
  if(esl_opt_GetBoolean(go, "--hmmnobias"))  pli->do_bias_hmmonly  = FALSE;

  /* Finished setting filter stage on/off parameters and thresholds */
  /********************************************************************************/


  /********************************************************************************/
  /* Configure options for the CM stages */
  pli->do_null2   = esl_opt_GetBoolean(go, "--null2")   ? TRUE  : FALSE;
  pli->do_null3   = esl_opt_GetBoolean(go, "--nonull3") ? FALSE : TRUE;

  pli->fcyk_cm_search_opts  = 0;
  pli->final_cm_search_opts = 0;
  pli->fcyk_beta  = esl_opt_GetReal(go, "--fbeta");
  pli->fcyk_tau   = esl_opt_GetReal(go, "--ftau");
  pli->do_fcykenv = esl_opt_GetBoolean(go, "--nocykenv") ? FALSE : TRUE;
  /* important to set F6env after F6 is set to final value */
  pli->F6env       = ESL_MIN(1.0, pli->F6 * (float) esl_opt_GetInteger(go, "--cykenvx")); 

  pli->final_beta = esl_opt_GetReal(go, "--beta");
  pli->final_tau  = esl_opt_GetReal(go, "--tau");

  /* There are 3 options for banding in CYK filter and final round.
   * Choice of the 3 varies depending on if pli->do_max, pli->do_nohmm
   * or neither.
   * 
   * if(do_max) {
   *   filter CYK is off. 
   *   final round: --qdb: use QDBs, else non-banded
   * }
   * else if(do_nohmm) {
   *   filter CYK : --fnonbanded: no bands, else use QDBs 
   *   final round: --nonbanded:  no bands, else use QDBs 
   * }
   * else {  normal case 
   *   filter CYK : --fnonbanded: no bands, --fqdb: use QDBs, else use HMM bands
   *   final round: --nonbanded:  no bands, --qdb:  use QDBs, else use HMM bands
   * }
   *
   * In all cases, if QDBs used for filter CYK beta is from --fbeta
   * <x>, final beta is from --beta <x>.  
   * 
   * In all cases, if HMM bands used for filter CYK tau is from --ftau
   * <x>, final tau is from --tau <x>.
   */

  /* CYK filter settings, only set these if do_fcyk 
   */
  if(pli->do_fcyk) { 
    if(pli->do_nohmm) { 
      /* special case: default behavior for fcyk is to do QDB, HMM banded is not allowed.
       */
      if(esl_opt_GetBoolean(go, "--fnonbanded"))       pli->fcyk_cm_search_opts  |= CM_SEARCH_NONBANDED;
      else                                             pli->fcyk_cm_search_opts  |= CM_SEARCH_QDB;
    }
    else { 
      if     (esl_opt_GetBoolean(go, "--fnonbanded"))  pli->fcyk_cm_search_opts  |= CM_SEARCH_NONBANDED;
      else if(esl_opt_GetBoolean(go, "--fqdb"))        pli->fcyk_cm_search_opts  |= CM_SEARCH_QDB;
      else                                             pli->fcyk_cm_search_opts  |= CM_SEARCH_HBANDED;
    }
    if(  esl_opt_GetBoolean(go, "--fsums"))            pli->fcyk_cm_search_opts  |= CM_SEARCH_SUMS;
    if(! esl_opt_GetBoolean(go, "--nonull3"))          pli->fcyk_cm_search_opts  |= CM_SEARCH_NULL3;
  }

  /* set up final round parameters, always set these (we always do the final CM round) */
  if(! esl_opt_GetBoolean(go, "--cyk"))                pli->final_cm_search_opts |= CM_SEARCH_INSIDE;
  if     (pli->do_max)   { /* special case, default behavior in final round is to do non-banded, HMM banded is not allowed */
    if(esl_opt_GetBoolean(go, "--qdb"))                pli->final_cm_search_opts |= CM_SEARCH_QDB;
    else                                               pli->final_cm_search_opts |= CM_SEARCH_NONBANDED;
  }
  else if(pli->do_nohmm) { /* special case, default behavior in final round is to do QDB, HMM banded is not allowed */
    if(esl_opt_GetBoolean(go, "--nonbanded"))          pli->final_cm_search_opts |= CM_SEARCH_NONBANDED;
    else                                               pli->final_cm_search_opts |= CM_SEARCH_QDB;
  }
  else { /* normal case, default is HMM banded */
    if     (esl_opt_GetBoolean(go, "--nonbanded"))     pli->final_cm_search_opts |= CM_SEARCH_NONBANDED;
    else if(esl_opt_GetBoolean(go, "--qdb"))           pli->final_cm_search_opts |= CM_SEARCH_QDB;
    else                                               pli->final_cm_search_opts |= CM_SEARCH_HBANDED;
  }
  if(esl_opt_GetBoolean(go, "--sums"))                 pli->final_cm_search_opts |= CM_SEARCH_SUMS;
  if(esl_opt_GetBoolean(go, "--nogreedy"))             pli->final_cm_search_opts |= CM_SEARCH_CMNOTGREEDY;

  /* Determine cm->config_opts and cm->align_opts we'll use to
   * configure CMs after reading within a SCAN pipeline. Search
   * options will change for the CYK filter and final stage, so
   * these are stored in fcyk_cm_search_opts and final_cm_search_opts
   * determined above.
  */
  pli->cm_config_opts = 0;
  pli->cm_align_opts = 0;
  /* should we configure CM/CP9 into local mode? */
  if(! esl_opt_GetBoolean(go, "-g")) { 
    pli->cm_config_opts |= CM_CONFIG_LOCAL;
    if(! esl_opt_GetBoolean(go, "--cp9gloc")) { 
      pli->cm_config_opts |= CM_CONFIG_HMMLOCAL;
      if(! esl_opt_GetBoolean(go, "--cp9noel")) { 
	pli->cm_config_opts |= CM_CONFIG_HMMEL; 
      }
    }
  }
  /* should we setup for truncated alignments? */
  if(pli->do_trunc_ends || pli->do_trunc_any || pli->do_trunc_int || pli->do_trunc_only || pli->do_trunc_5p_ends || pli->do_trunc_3p_ends) pli->cm_config_opts |= CM_CONFIG_TRUNC; 

  /* will we be requiring a CM_SCAN_MX? a CM_TR_SCAN_MX? */
  if(pli->do_max   ||                    /* max mode, no filters */
     pli->do_nohmm ||                    /* nohmm mode, no HMM filters */
     esl_opt_GetBoolean(go, "--fqdb") || /* user specified to use --fqdb, do it */
     esl_opt_GetBoolean(go, "--qdb")) {  /* user specified to use --qdb,  do it */
    pli->cm_config_opts |= CM_CONFIG_SCANMX;
    if(pli->do_trunc_ends || pli->do_trunc_any || pli->do_trunc_int || pli->do_trunc_only || pli->do_trunc_5p_ends || pli->do_trunc_3p_ends) pli->cm_config_opts |= CM_CONFIG_TRSCANMX;
  }
  /* will we be requiring non-banded alignment matrices? */
  if(pli->do_max ||                     /* max mode, no filters, hit alignment will be nonbanded */
     pli->do_nohmm ||                   /* nohmm mode, no HMM filters, hit alignment will be nonbanded */
     esl_opt_GetBoolean(go, "--qdb")) { /* using QDBs in final Inside stage, only safe way to go is nonbanded alignment */
    pli->cm_align_opts |= CM_ALIGN_SMALL;
    pli->cm_align_opts |= CM_ALIGN_CYK;
    if(pli->do_max) pli->cm_align_opts |= CM_ALIGN_NONBANDED;
    else            pli->cm_align_opts |= CM_ALIGN_QDB;       /* --nohmm, --qdb */
    /* D&C truncated alignment is not robust, so we don't allow it */
    pli->do_trunc_ends    = FALSE;
    pli->do_trunc_any     = FALSE;
    pli->do_trunc_int     = FALSE;
    pli->do_trunc_only    = FALSE;
    pli->do_trunc_5p_ends = FALSE;
    pli->do_trunc_3p_ends = FALSE;
  }
  else { 
    pli->cm_align_opts |= CM_ALIGN_HBANDED;
    pli->cm_align_opts |= CM_ALIGN_POST; 
    if(esl_opt_GetBoolean(go, "--acyk")) pli->cm_align_opts |= CM_ALIGN_CYK;
    else                                 pli->cm_align_opts |= CM_ALIGN_OPTACC;
  }

  /* Determine statistics modes for CM stages */
  pli->do_glocal_cm_always    = (esl_opt_GetBoolean(go, "-g")) ? TRUE : FALSE;
  pli->do_glocal_cm_cur       = pli->do_glocal_cm_always       ? TRUE : FALSE;
  pli->do_glocal_cm_sometimes = (esl_opt_IsOn(go, "--glist"))  ? TRUE : FALSE;

  pli->fcyk_cm_exp_mode       = pli->do_glocal_cm_always ? EXP_CM_GC : EXP_CM_LC;
  if(pli->final_cm_search_opts & CM_SEARCH_INSIDE) { 
    pli->final_cm_exp_mode  = pli->do_glocal_cm_always ? EXP_CM_GI : EXP_CM_LI;
  }
  else {
    pli->final_cm_exp_mode = pli->do_glocal_cm_always ? EXP_CM_GC : EXP_CM_LC;
  }
  /* finished setting up parameters for CM stages */
  /********************************************************************************/

  return pli;

 ERROR:
  cm_pipeline_Destroy(pli, NULL);
  return NULL;
}

/* Function:  cm_pipeline_Reuse()
 * Synopsis:  Reuse a pipeline for next target.
 * Incept:    EPN, Fri Sep 24 16:28:55 2010
 *            SRE, Fri Dec  5 10:31:36 2008 [Janelia] (p7_pipeline_Reuse())
 *
 * Purpose:   Reuse <pli> for next target sequence (search mode)
 *            or model (scan mode). 
 *            
 *            May eventually need to distinguish from reusing pipeline
 *            for next query, but we're not really focused on multiquery
 *            use of hmmscan/hmmsearch/phmmer for the moment.
 */
int
cm_pipeline_Reuse(CM_PIPELINE *pli)
{
  p7_omx_Reuse(pli->oxf);
  p7_omx_Reuse(pli->oxb);
  p7_omx_Reuse(pli->fwd);
  p7_omx_Reuse(pli->bck);
  p7_domaindef_Reuse(pli->ddef);
  /* TO DO, write scanmatrixreuse */
  return eslOK;
}


/* Function:  cm_pipeline_Destroy()
 * Synopsis:  Free a <CM_PIPELINE> object.
 * Incept:    EPN, Fri Sep 24 16:29:34 2010
 *            SRE, Fri Dec  5 10:30:23 2008 [Janelia] (p7_pipeline_Destroy())
 *
 * Purpose:   Free a <CM_PIPELINE> object. Requires a cm (sigh) to free the scan matrix.
 */
void
cm_pipeline_Destroy(CM_PIPELINE *pli, CM_t *cm)
{
  if (pli == NULL) return;
  
  p7_omx_Destroy(pli->oxf);
  p7_omx_Destroy(pli->oxb);
  p7_omx_Destroy(pli->fwd);
  p7_omx_Destroy(pli->bck);
  p7_gmx_Destroy(pli->gfwd);
  p7_gmx_Destroy(pli->gbck);
  p7_gmx_Destroy(pli->gxf);
  p7_gmx_Destroy(pli->gxb);
  if (pli->gxfb) cm_p7_gmxb_Destroy(pli->gxfb);
  if (pli->gxbb) cm_p7_gmxb_Destroy(pli->gxbb);
  if (pli->p7tr) p7_trace_Destroy(pli->p7tr);
  if (pli->phi)  { int k; for (k = 0; k <= pli->phi_M; k++) free(pli->phi[k]); free(pli->phi); }
  if (pli->band_kmin) free(pli->band_kmin);
  if (pli->band_kmax) free(pli->band_kmax);
  if (pli->p7bnd)     cm_p7_gbands_Destroy(pli->p7bnd);
  if (pli->p7pn_es)    free(pli->p7pn_es);
  if (pli->p7pn_ee)    free(pli->p7pn_ee);
  if (pli->p7pn_pass)  free(pli->p7pn_pass);
  if (pli->p7pn_min_m) free(pli->p7pn_min_m);
  if (pli->p7pn_max_m) free(pli->p7pn_max_m);
  if (pli->p7pn_min_i) free(pli->p7pn_min_i);
  if (pli->p7pn_max_i) free(pli->p7pn_max_i);
  if (pli->p7pn_min_d) free(pli->p7pn_min_d);
  if (pli->p7pn_max_d) free(pli->p7pn_max_d);
  if (pli->p7pn_pocc)  free(pli->p7pn_pocc);
  if (pli->p7_cm_nodepad)  free(pli->p7_cm_nodepad);
  if (pli->cyk_envtree) FreeParsetree(pli->cyk_envtree);
  if (pli->last_dispatch_tr) FreeParsetree(pli->last_dispatch_tr);
  if (pli->stg_w) esl_stopwatch_Destroy(pli->stg_w);
  if (pli->cyk_envtreeA) {
    int ii;
    for (ii = 0; ii < pli->cyk_envtreeA_n; ii++) if (pli->cyk_envtreeA[ii]) FreeParsetree(pli->cyk_envtreeA[ii]);
    free(pli->cyk_envtreeA);
  }
  if (pli->cyk_envtreeA_es) free(pli->cyk_envtreeA_es);
  if (pli->cyk_envtreeA_ee) free(pli->cyk_envtreeA_ee);
  if (pli->f6_pvalA)        free(pli->f6_pvalA);
  if (pli->f6_deltaA)       free(pli->f6_deltaA);
  if (pli->p7env_delta_pre) free(pli->p7env_delta_pre);
  if (pli->p7env_bias)      free(pli->p7env_bias);
  if (pli->p7env_winoff)    free(pli->p7env_winoff);
  if (pli->f7env_merged)    free(pli->f7env_merged);
  esl_randomness_Destroy(pli->r);
  p7_domaindef_Destroy(pli->ddef);
  free(pli);
}
/*---------------- end, CM_PIPELINE object ----------------------*/


/*****************************************************************
 * 2. Pipeline API.
 *****************************************************************/

/* Function:  cm_pli_TargetReportable
 * Synopsis:  Returns TRUE if target score meets reporting threshold.
 * Incept:    EPN, Fri Sep 24 16:34:37 2010
 *            SRE, Tue Dec  9 08:57:26 2008 [Janelia] (p7_pli_TargetReportable())
 *
 * Purpose:   Returns <TRUE> if the bit score <score> and/or 
 *            E-value <Eval> meets per-target reporting thresholds 
 *            for the processing pipeline.
 */
int
cm_pli_TargetReportable(CM_PIPELINE *pli, float score, double Eval)
{
  if      (  pli->by_E && Eval  <= pli->E) return TRUE;
  else if (! pli->by_E && score >= pli->T) return TRUE;
  return FALSE;
}

/* Function:  cm_pli_TargetIncludable()
 * Synopsis:  Returns TRUE if target score meets inclusion threshold.
 * Incept:    EPN, Fri Sep 24 16:32:43 2010
 *            SRE, Fri Jan 16 11:18:08 2009 [Janelia] (p7_pli_TargetIncludable())
 */
int
cm_pli_TargetIncludable(CM_PIPELINE *pli, float score, double Eval)
{
  if      (  pli->inc_by_E && Eval  <= pli->incE) return TRUE;
  else if (! pli->inc_by_E && score >= pli->incT) return TRUE;

  return FALSE;
}

/* Function:  cm_pli_ExpInfoA()
 * Synopsis:  Select the exponential-tail E-value parameter set for this search.
 *
 * Purpose:   Return the per-mode <ExpInfo_t> array the pipeline should use to
 *            compute E-values for CM <cm>, given the pipeline's null3 setting.
 *
 *            Default (null3 ON, <pli->do_null3> == TRUE): the on-set
 *            <cm->expA>. This is the historical, unchanged path -- byte-for-byte
 *            identical E-values to pre-store-both Infernal.
 *
 *            With <--nonull3> (<pli->do_null3> == FALSE) AND the CM's stored
 *            null3-OFF set has every mode this search needs
 *            (cm_pli_ExpModesNeeded()): the off-set <cm->expA_nonull3>.
 *            With <--nonull3> but no such off-set: fall back to the on-set
 *            <cm->expA> (cmsearch/cmscan report it in a one-line note -- see
 *            cm_pli_NewModel()). Either set may hold only some modes; the
 *            set returned is the one cm_pli_CheckExpModes() approved
 *            (brief 26_0821-223).
 *
 *            The returned array feeds *every* E-value site consistently
 *            (P-value, CYK-filter cutoffs, and the eZ/cur_eff_dbsize the
 *            caller multiplies in via UpdateExpsForDBSize), so lambda/mu and
 *            nrandhits/dbsize always come from the same set. See briefs
 *            053/069.
 */
ExpInfo_t **
cm_pli_ExpInfoA(const CM_PIPELINE *pli, const CM_t *cm)
{
  if (pli->do_null3 == FALSE && cm_pli_NoNull3SetUsable(pli, cm))
    return cm->expA_nonull3;
  return cm->expA;
}

/* Function:  cm_pli_ExpModesNeeded()
 * Incept:    EPN, Mon Dec  7 2026 (w/Claude)
 *
 * Purpose:   Return a bit mask (as cm_ExpModeMask()) of the CM
 *            E-value modes the pipeline <pli>, as set up for the
 *            current model, needs: the final stage's mode
 *            (<pli->final_cm_exp_mode>, for E-values and P-values),
 *            and the CYK filter's mode (<pli->fcyk_cm_exp_mode>, for
 *            its thresholds) if the CYK filter is on. HMM-only
 *            pipelines need none of them, and don't call this.
 *            (brief 26_0821-223)
 */
int
cm_pli_ExpModesNeeded(const CM_PIPELINE *pli)
{
  int need = (1 << pli->final_cm_exp_mode);
  if (pli->do_fcyk) need |= (1 << pli->fcyk_cm_exp_mode);
  return need;
}

/* Function:  cm_pli_NoNull3SetUsable()
 * Incept:    EPN, Mon Dec  7 2026 (w/Claude)
 *
 * Purpose:   Return TRUE if <cm>'s null3-OFF E-value set has every
 *            mode <pli> needs, FALSE if not (brief 26_0821-223).
 */
int
cm_pli_NoNull3SetUsable(const CM_PIPELINE *pli, const CM_t *cm)
{
  int need = cm_pli_ExpModesNeeded(pli);
  return ((cm_ExpModeMask(cm, CM_EVSET_NONULL3) & need) == need) ? TRUE : FALSE;
}

/* Function:  cm_pli_CheckExpModes()
 * Incept:    EPN, Mon Dec  7 2026 (w/Claude)
 *
 * Purpose:   Check that <cm> carries E-value parameters for every
 *            mode the pipeline <pli> needs (cm_pli_ExpModesNeeded()),
 *            in the set cm_pli_ExpInfoA() will use: under <--nonull3>
 *            the null3-OFF set if it has them all, else the default
 *            set. A CM may carry only some modes (brief 26_0821-223).
 *            See cm_pli_CheckExpModeMasks().
 *
 * Returns:   <eslOK> if so; <eslEINCOMPAT> if not, with a message in
 *            <pli->errbuf>.
 */
int
cm_pli_CheckExpModes(CM_PIPELINE *pli, const CM_t *cm)
{
  return cm_pli_CheckExpModeMasks(pli, cm->name, cm_ExpModeMask(cm, CM_EVSET_NULL3) | (cm_ExpModeMask(cm, CM_EVSET_NONULL3) << EXP_NMODES));
}

/* Function:  cm_pli_CheckExpModeMasks()
 * Incept:    EPN, Thu Dec 10 2026 (w/Claude)
 *
 * Purpose:   As cm_pli_CheckExpModes(), for CM <cmname> whose E-value
 *            mode masks are <cm_expmask> (bits 0..EXP_NMODES-1: the
 *            null3-on set; the next EXP_NMODES bits: the null3-off
 *            set; as stored for each model in a pressed .i1f file,
 *            see cm_p7_oprofile_ReadMSV()). cmscan calls it for each
 *            model right after cm_pli_NewModel() in MSV mode, so a
 *            model without the E-value parameters the search needs
 *            fails the run before any hits are reported, whatever the
 *            query, rather than when a query first reaches the
 *            model's CM stages (brief 26_0821-223). Models searched
 *            in HMM-only mode need none.
 *
 * Returns:   <eslOK> if the model has them; <eslEINCOMPAT> if not,
 *            with a message in <pli->errbuf> naming the first missing
 *            mode, or, for a model with no E-value parameters at all,
 *            the message cmsearch has always given.
 */
int
cm_pli_CheckExpModeMasks(CM_PIPELINE *pli, const char *cmname, int cm_expmask)
{
  int need = cm_pli_ExpModesNeeded(pli);
  int have = cm_expmask & EXP_MODES_ALL;
  int off  = (cm_expmask >> EXP_NMODES) & EXP_MODES_ALL;
  int m;

  if (pli->do_hmmonly_cur || pli->do_hmmonly_glocal_cur)  return eslOK;
  if (pli->do_null3 == FALSE && (off & need) == need)     return eslOK;
  if ((have & need) == need)                              return eslOK;
  if (have == 0 && (pli->do_null3 || off == 0))
    ESL_FAIL(eslEINCOMPAT, pli->errbuf, "no E-value parameters were read for CM: %s.\nYou may need to run cmcalibrate.", cmname);
  for (m = 0; m < EXP_NMODES; m++)
    if ((need & (1 << m)) && ! (have & (1 << m))) break;
  ESL_FAIL(eslEINCOMPAT, pli->errbuf, "CM %s has no %s E-value parameters (%s line).\nYou may need to run cmcalibrate.",
           cmname, cm_ExpModeName(m), cm_ExpModeTag(CM_EVSET_NULL3, m));
}

/* Function:  cm_pli_NewModel()
 * Synopsis:  Prepare pipeline for a new CM/HMM
 * Incept:    EPN, Fri Sep 24 16:35:35 2010
 *            SRE, Fri Dec  5 10:35:37 2008 [Janelia] (p7_pli_NewModel())
 *
 * Purpose:   Caller has a new model.
 *            Prepare the pipeline <pli> to receive this model as either 
 *            a query or a target.
 *
 *            The information of the model we may receive varies, as
 *            indicated by <modmode> and <pli->mode>. This is enforced 
 *            by a contract check upon entrance, failure causes immediate
 *            return of eslEINCOMPAT.
 *
 *      case  <pli->mode>     <modmode>         <cm>      <om> and <bg>
 *      ----  --------------  ---------------   --------  -------------
 *         1  CM_SEARCH_SEQS  CM_NEWMODEL_CM    non-null  non-null     
 *         2  CM_SCAN_SEQS    CM_NEWMODEL_MSV   NULL      non-null     
 *         3  CM_SCAN_SEQS    CM_NEWMODEL_CM    non-null  NULL         
 *
 *            <cm_clen>, <cm_W> and <cm_nbp> are always valid, but are only 
 *            necessary for case 2.
 *
 *            Note that if we're in SEARCH mode, <modmode> will 
 *            always be CM_NEWMODEL_CM. In SCAN mode, we may only
 *            call this function once with <modmode> == CM_NEWMODEL_MSV
 *            (case 2 above, this happens if no hit from the query
 *            sequence survives to the CM stage). Also, if we
 *            are in SCAN mode with modmode==CM_NEWMODEL_CM we must
 *            have entered this function previously for the same
 *            'model' with modmode==CM_NEWMODEL_MSV.
 *
 *            The pipeline may alter the null model in <bg> in a
 *            model-specific way (if we're using composition bias
 *            filter HMMs in the pipeline).
 *
 *            The value of <cm_W> passed in will not be changed. Upon
 *            exit >pli->cmW> will == <cm_W>. That is, we don't
 *            potentially set it based on the wcx mechanism within
 *            this function, the caller must have already done that if
 *            it should be done. (The wcx mechanism allows the user to
 *            specify W as a multiple (<x>) of the consensus length of
 *            the model via the --wcx option, controlled with
 *            pli->use_wcx and pli->wcx.)
 *
 *            If pli->do_hmmonly_cur and pli->by_E, we have to set 
 *            pli->T as the bit score corresponding to an E-value
 *            of pli->E. This requires <p7_evparam> and <p7_max_length>.
 *            (If we're in SEARCH mode, <p7_max_length> will likely
 *            be equal to om->max_length, but in SCAN mode om may
 *            be NULL).
 * 
 *            <cur_clan_idx> indicates the index of the clan for the
 *            model and will be transferred to any hits (CM_HIT) found
 *            with this model. It can be -1 if the model either does
 *            not belong to a clan or if we are not keeping track of
 *            clans (which is the usual case: clans are only used for
 *            certain options in cmscan).
 *
 *            <glocal_kh> is irrelevant (and can be NULL) unless 
 *            we're in case 2 and pli->do_glocal_cm_sometimes is
 *            TRUE. If so, we update pli parameters relevant to 
 *            the CM model configuration (local/global) depending
 *            on whether om->name is in <glocal_kh> (if it is,
 *            we set configuration to global, else we set it 
 *            to local). This allows us to use glocal mode for
 *            only those models who are keys in glocal_kh (the
 *            cmscan --glist option) which was implemented between
 *            v1.1rc1 and v1.1rc2 solely to handle the fact that
 *            some Rfam bit score thresholds correspond to glocal
 *            mode and others to local (i.e. it's a brutal hack).
 *
 * Returns:   <eslOK> on success.
 *
 *            <eslEINCOMPAT> in contract is not met.
 * 
 *            <eslEINVAL> if pipeline expects to be able to use a
 *            model's bit score thresholds, but this model does not
 *            have the appropriate ones set.
 */
int
cm_pli_NewModel(CM_PIPELINE *pli, int modmode, CM_t *cm, int cm_clen, int cm_W, int cm_nbp, P7_OPROFILE *om, P7_BG *bg, float *p7_evparam, int p7_max_length, int64_t cur_cm_idx, int cur_clan_idx, ESL_KEYHASH *glocal_kh)
{
  int status = eslOK;
  float T;

  /* check contract */
  if(pli->mode == CM_SEARCH_SEQS) { /* case 1 */
    if(modmode != CM_NEWMODEL_CM)              ESL_FAIL(eslEINCOMPAT, pli->errbuf, "cm_pli_NewModel(), contract violated, SEARCH mode and modmode is not CM_NEWMODEL_CM"); 
    if(cm == NULL)                             ESL_FAIL(eslEINCOMPAT, pli->errbuf, "cm_pli_NewModel(), contract violated, SEARCH mode and CM is NULL"); 
    if(cm->clen != cm_clen)                    ESL_FAIL(eslEINCOMPAT, pli->errbuf, "cm_pli_NewModel(), contract violated, cm->clen != cm_clen"); 
    if(cm->W    != cm_W)                       ESL_FAIL(eslEINCOMPAT, pli->errbuf, "cm_pli_NewModel(), contract violated, cm->W != cm_W"); 
    if(CMCountNodetype(cm, MATP_nd) != cm_nbp) ESL_FAIL(eslEINCOMPAT, pli->errbuf, "cm_pli_NewModel(), contract violated, cm->clen != cm_clen"); 
    if(om == NULL)                             ESL_FAIL(eslEINCOMPAT, pli->errbuf, "cm_pli_NewModel(), contract violated, SEARCH mode and om is NULL"); 
    if(bg == NULL)                             ESL_FAIL(eslEINCOMPAT, pli->errbuf, "cm_pli_NewModel(), contract violated, SEARCH mode and bg is NULL"); 
  }
  else if(pli->mode == CM_SCAN_MODELS) { 
    if(modmode == CM_NEWMODEL_MSV) { /* case 2 */
      if(cm != NULL) ESL_FAIL(eslEINCOMPAT, pli->errbuf, "cm_pli_NewModel(), contract violated, SCAN/MSV mode, and CM is non-NULL"); 
      if(om == NULL) ESL_FAIL(eslEINCOMPAT, pli->errbuf, "cm_pli_NewModel(), contract violated, SCAN/MSV mode, and om is NULL"); 
      if(bg == NULL) ESL_FAIL(eslEINCOMPAT, pli->errbuf, "cm_pli_NewModel(), contract violated, SCAN/MSV mode, and bg is NULL"); 
    }
    else if(modmode == CM_NEWMODEL_CM) { /* case 3 */
      if(cm == NULL)                             ESL_FAIL(eslEINCOMPAT, pli->errbuf, "cm_pli_NewModel(), contract violated, SCAN/CM mode, and CM is NULL"); 
      if(cm->clen != cm_clen)                    ESL_FAIL(eslEINCOMPAT, pli->errbuf, "cm_pli_NewModel(), contract violated, cm->clen != cm_clen");
      if(cm->W    != cm_W)                       ESL_FAIL(eslEINCOMPAT, pli->errbuf, "cm_pli_NewModel(), contract violated, cm->W != cm_W");
      if(CMCountNodetype(cm, MATP_nd) != cm_nbp) ESL_FAIL(eslEINCOMPAT, pli->errbuf, "cm_pli_NewModel(), contract violated, cm->clen != cm_clen"); 
      if(om != NULL)                             ESL_FAIL(eslEINCOMPAT, pli->errbuf, "cm_pli_NewModel(), contract violated, SCAN/CM mode, and om is non-NULL"); 
      if(bg != NULL)                             ESL_FAIL(eslEINCOMPAT, pli->errbuf, "cm_pli_NewModel(), contract violated, SCAN/CM mode, and bg is non-NULL"); 
    }
  }

  pli->cur_cm_idx   = cur_cm_idx;
  pli->cur_clan_idx = cur_clan_idx;

  /* Two sets (A and B) of value updates: 
   * case 1: we do both sets 
   * case 2: we do set A only
   * case 3: we do set B only
   */
  if(pli->mode == CM_SEARCH_SEQS || modmode == CM_NEWMODEL_MSV) { 
    /* set A updates: case 1 and 2 do these */

    /* set model configuration local/global if we're in SCAN mode and do_glocal_cm_sometimes is TRUE*/
    if(modmode == CM_NEWMODEL_MSV && pli->do_glocal_cm_sometimes) { 
      if(glocal_kh == NULL)        ESL_FAIL(eslEINCOMPAT, pli->errbuf, "cm_pli_NewModel(), contract violated, do_glocal_cm_sometimes is TRUE but glocal_kh is NULL");
      if(pli->do_glocal_cm_always) ESL_FAIL(eslEINCOMPAT, pli->errbuf, "cm_pli_NewModel(), contract violated, do_glocal_cm_sometimes and do_glocal_cm_always both TRUE");
      status = esl_keyhash_Lookup(glocal_kh, om->name, -1, NULL);
      if(status == eslOK) { /* om->name is in glocal_kh, use glocal CM stages for this model */
	pli->do_glocal_cm_cur  = TRUE;
	pli->fcyk_cm_exp_mode  = EXP_CM_GC;
	pli->final_cm_exp_mode = (pli->final_cm_search_opts & CM_SEARCH_INSIDE) ? EXP_CM_GI : EXP_CM_GC;
	pli->cm_config_opts &= ~CM_CONFIG_LOCAL;
	pli->cm_config_opts &= ~CM_CONFIG_HMMLOCAL;
	pli->cm_config_opts &= ~CM_CONFIG_HMMEL; 
      }
      else if (status == eslENOTFOUND) { /* om->name is not in glocal_kh, use local CM stages for this model */
	pli->do_glocal_cm_cur  = FALSE;
	pli->fcyk_cm_exp_mode  = EXP_CM_LC;
	pli->final_cm_exp_mode = (pli->final_cm_search_opts & CM_SEARCH_INSIDE) ? EXP_CM_LI : EXP_CM_LC;
	pli->cm_config_opts |= CM_CONFIG_LOCAL;
	pli->cm_config_opts |= CM_CONFIG_HMMLOCAL;
	pli->cm_config_opts |= CM_CONFIG_HMMEL; 
      }
      else { ESL_FAIL(status, pli->errbuf, "cm_pli_NewModel(), unexpected error looking up model %s\n", om->name); }
    }

    /* determine if we should use the special HMM only pipeline for this model,
     * if pli->do_hmmonly_never    == TRUE: we won't,
     * if pli->do_hmmonly_always   == TRUE: we will,
     * else we will only if model has 0 base pairs.
     * If we do, and the model is configured glocal (-g, or listed in --glist
     * <f>), use the glocal HMM-only pipeline (do_hmmonly_glocal_cur), else the
     * local one (do_hmmonly_cur). (brief 26_0824-075: before, -g always
     * forced the CM pipeline, even for 0 basepair models.)
     */
    pli->do_hmmonly_cur        = FALSE;
    pli->do_hmmonly_glocal_cur = FALSE;
    if((! pli->do_hmmonly_never) && (pli->do_hmmonly_always || cm_nbp == 0)) { 
      if(pli->do_glocal_cm_cur) pli->do_hmmonly_glocal_cur = TRUE;
      else                      pli->do_hmmonly_cur        = TRUE;
    }

    /* glocal HMM only mode uses the CM mode passes, so it gets its own
     * accounting (reported separately, as local HMM only mode is) */
    pli->acct = pli->do_hmmonly_glocal_cur ? pli->acct_hg : pli->acct_cm;
    if(pli->do_hmmonly_cur) { 
      pli->nmodels_hmmonly++;
      pli->nnodes_hmmonly += cm_clen;
    }
    else if(pli->do_hmmonly_glocal_cur) { 
      pli->nmodels_hmmonly_glocal++;
      pli->nnodes_hmmonly_glocal += cm_clen;
    }
    else { 
      pli->nmodels++;
      pli->nnodes += cm_clen;
    }

    if (pli->do_msvbias || pli->do_vitbias || pli->do_fwdbias || pli->do_gfwdbias || pli->do_edefbias) { 
      p7_bg_SetFilter(bg, om->M, om->compo);
    }
    /* copy some values for the model */
    pli->cmW  = cm_W;
    pli->clen = cm_clen;

    /* determine pli->maxW, this will be one more than the number of
     * residues that must overlap between adjacent windows on a single
     * sequence, this is MAX of cm->W and pli->cmult * cm->clen.
     * wmult is hardcoded as 1.0 and cmult as 1.25 in
     * cm_pipeline_Create(). (cmult is purposefully equal to the
     * minimum value for <x> from --wcx so that <x> is always obeyed.)
     */
    pli->maxW = ESL_MAX(pli->wmult * cm_W, pli->cmult * cm_clen);
  }
  if(pli->mode == CM_SEARCH_SEQS || modmode == CM_NEWMODEL_CM) { 
    /* set B updates: case 1 and 3 do these (they require a valid CM) */

    /* Update the current effective database size so it pertains to
     * the new model. Also, If we're using an E-value threshold
     * determine the bit score for this model that pertains to that
     * E-value.  We have to do this differently if we're in HMM-only
     * mode or not. If we're in HMM-only mode we probably don't even
     * have CM E-value parameters.
     */
    if(pli->do_hmmonly_cur) { 
      if(pli->by_E) { 
	pli->T = cm_p7_E2Score(pli->E, pli->Z, p7_max_length, p7_evparam[CM_p7_LFTAU], p7_evparam[CM_p7_LFLAMBDA]);
      }
    }
    else if(pli->do_hmmonly_glocal_cur) { 
      /* glocal HMM-only mode terminates after HMM envelope definition (Stage 5)
       * and doesn't use CM algorithms, so we don't need CM E-value parameters.
       * Hits on all passes get glocal Forward (GF) statistics, so convert
       * with those. Only do this if p7_evparam is valid (not NULL), which is
       * the case when we're in SEARCH mode or MSV mode, and in SCAN/CM mode
       * when the CM is read by pli_trm_F5_create_hits().
       */
      if(pli->by_E && p7_evparam != NULL) { 
	pli->T = cm_p7_E2Score(pli->E, pli->Z, p7_max_length, p7_evparam[CM_p7_GFMU], p7_evparam[CM_p7_GFLAMBDA]);
      }
    }
    else { /* ! do_hmmonly_cur && ! do_hmmonly_glocal_cur */
      /* Fallback: --nonull3 requested, but this CM carries no stored
       * null3-OFF E-value set with the modes this search needs, so we fall back to the default (null3-on) stats
       * via cm_pli_ExpInfoA(). That preserves today's behavior (no regression)
       * but the silent FP inflation for AT-rich/low-GC models survives -- so
       * say so, ONCE per run. Dedup is a process-global static (not a pli flag):
       * cmscan creates a fresh pipeline per query sequence, so a pli-level flag
       * would re-warn per query; cmscan also calls this per CM in the DB, which
       * would spam per-CM. The static dedups across all CMs, queries, and
       * worker threads to one line per invocation (a benign race between two
       * threads only changes which CM name is recorded). See brief 26_0422-053
       * addendum D. Recorded here, and printed in the stdout report by the
       * program via cm_pli_ReportNoNull3Fallback(), not to stderr
       * (brief 26_0821-135). */
      if((status = cm_pli_CheckExpModes(pli, cm)) != eslOK) return status;
      if(pli->do_null3 == FALSE && (! cm_pli_NoNull3SetUsable(pli, cm)) && nonull3_fb_state == 0) {
	snprintf(nonull3_fb_cmname, sizeof(nonull3_fb_cmname), "%s", cm->name);
	nonull3_fb_state = 1;
      }
      if((status = UpdateExpsForDBSize(cm, pli->errbuf, pli->Z)) != eslOK) return status;
      if(pli->by_E) {
	if((status = E2ScoreGivenExpInfo(cm_pli_ExpInfoA(pli, cm)[pli->final_cm_exp_mode], pli->errbuf, pli->E, &T)) != eslOK) ESL_FAIL(status, pli->errbuf, "problem determining min score for E-value %6g for model %s\n", pli->E, cm->name);
	pli->T = (double) T;
      }
    }

    /* if we're using Rfam GA, NC, or TC cutoffs, update them for this model */
    if (pli->use_bit_cutoffs) {
      if((status = cm_pli_NewModelThresholds(pli, cm)) != eslOK) return status;
    }
  }
  return eslOK;
}

/* Function:  cm_pli_ReportNoNull3Fallback()
 * Incept:    EPN, Tue Oct 20 2026 (w/Claude)
 *
 * Purpose:   If a --nonull3 search fell back to the default (null3-on)
 *            E-value statistics because a CM has no --nonull3 stats
 *            (see cm_pli_NewModel()), and that hasn't been reported yet
 *            in this run, print one '#' line saying so to <ofp> and
 *            mark it reported. Otherwise print nothing.
 *
 *            cmsearch and cmscan call this after a query's search and
 *            before its hit list, so the line lands in the stdout
 *            report between the query's header lines and its hit
 *            list: never inside a table, never after '# CPU time'.
 *            (brief 26_0821-135; previously a stderr warning.)
 *
 * Returns:   <eslOK>.
 */
int
cm_pli_ReportNoNull3Fallback(FILE *ofp)
{
  if(nonull3_fb_state == 1) {
    fprintf(ofp, "# WARNING: --nonull3, but CM %s has no --nonull3 E-value stats for this search's modes; using default (null3-on) stats (E-values may be inflated for low-GC/AT-rich models; to fix, run cmcalibrate --nonull3, adding --replace-cmcalibrate or --replace-fastcal if the CM has some; reported once per run)\n",
            nonull3_fb_cmname);
    nonull3_fb_state = 2;
  }
  return eslOK;
}

/* Function:  cm_pli_GetNoNull3Fallback()
 * Incept:    EPN, Tue Nov 10 2026 (w/Claude)
 *
 * Purpose:   Return TRUE if this process has recorded a --nonull3
 *            fallback to the default (null3-on) E-value statistics
 *            (see cm_pli_NewModel()), reported or not, else FALSE.
 *            If TRUE and <opt_cmname> is non-NULL, set <*opt_cmname>
 *            to the name of the first such CM (static storage; caller
 *            must not free it).
 *
 *            In MPI cmscan the workers read the CMs, not the master,
 *            so cm_pipeline_MPISend() sends this to the master, and
 *            cm_pipeline_MPIRecv() records it there with
 *            cm_pli_SetNoNull3Fallback() (brief 26_0821-191).
 *
 * Returns:   TRUE or FALSE.
 */
int
cm_pli_GetNoNull3Fallback(char **opt_cmname)
{
  if(nonull3_fb_state == 0) return FALSE;
  if(opt_cmname != NULL) *opt_cmname = nonull3_fb_cmname;
  return TRUE;
}

/* Function:  cm_pli_SetNoNull3Fallback()
 * Incept:    EPN, Tue Nov 10 2026 (w/Claude)
 *
 * Purpose:   Record a --nonull3 fallback for CM <cmname> that another
 *            process (an MPI worker) found, unless this process has
 *            already recorded one, so that cm_pli_ReportNoNull3Fallback()
 *            reports it once.
 *
 * Returns:   <eslOK>.
 */
int
cm_pli_SetNoNull3Fallback(const char *cmname)
{
  if(nonull3_fb_state == 0) {
    snprintf(nonull3_fb_cmname, sizeof(nonull3_fb_cmname), "%s", cmname);
    nonull3_fb_state = 1;
  }
  return eslOK;
}

/* Function:  cm_pli_NewModelThresholds()
 * Synopsis:  Set reporting and inclusion bit score thresholds on a new model.
 * Incept:    EPN, Wed Jun 15 14:40:46 2011
 *            SRE, Sat Oct 17 12:07:43 2009 [Janelia] (p7_pli_NewModelThresholds()
 *
 * Purpose:   Set the bit score thresholds on a new model, if we're 
 *            either using Rfam GA, TC, or NC cutoffs for reporting or
 *            inclusion, and/or if we already know the total 
 *            database size.
 *            
 *            In a "search" pipeline, this only needs to be done once
 *            per query model, so <cm_pli_NewModelThresholds()> gets 
 *            called by <cm_pli_NewModel()>.
 *            
 *            In a "scan" pipeline, this needs to be called for each
 *            target model.
 *
 * Returns:   <eslOK> on success. 
 *            
 *            <eslEINVAL> if pipeline expects to be able to use a
 *            model's bit score thresholds, but this model does not
 *            have the appropriate ones set.
 *
 * Xref:      Written to fix bug #h60 (p7_pli_NewModelThreshold())
 */
int
cm_pli_NewModelThresholds(CM_PIPELINE *pli, CM_t *cm)
{

  if (pli->use_bit_cutoffs) { 
    if(pli->use_bit_cutoffs == CMH_GA) {
      if (! (cm->flags & CMH_GA)) ESL_FAIL(eslEINVAL, pli->errbuf, "GA bit threshold unavailable for model %s\n", cm->name);
      pli->T = pli->incT = cm->ga;
    }
    else if(pli->use_bit_cutoffs == CMH_TC) {
      if (! (cm->flags & CMH_TC)) ESL_FAIL(eslEINVAL, pli->errbuf, "TC bit threshold unavailable for model %s\n", cm->name);
      pli->T = pli->incT = cm->tc;
    }
    else if(pli->use_bit_cutoffs == CMH_NC) {
      if (! (cm->flags & CMH_NC)) ESL_FAIL(eslEINVAL, pli->errbuf, "NC bit threshold unavailable for model %s\n", cm->name);
      pli->T = pli->incT = cm->nc;
    }
  }
  return eslOK;
}

/* Function:  cm_pli_NewSeq()
 * Synopsis:  Prepare pipeline for a new sequence (target or query)
 * Incept:    EPN, Fri Sep 24 16:39:52 2010
 *            SRE, Fri Dec  5 10:57:15 2008 [Janelia] (p7_pli_NewSeq())
 *
 * Purpose:   Caller has a new sequence <sq>. Prepare the pipeline <pli>
 *            to receive this model as either a query or a target. 
 * 
 *            This function differs from the analog in the P7 HMMER3
 *            pipeline in that we don't update the <nres> residue
 *            count here. In a CM pipeline, we keep pass-specific
 *            counts of residues, and those counts are updated in
 *            cm_Pipeline(). Also, we don't update pli->Z, which must
 *            be set at beginning of a search, in the P7 pipeline
 *            Z is updated as sequences are read, by default.
 *
 * Returns:   <eslOK> on success.
 */
 int
 cm_pli_NewSeq(CM_PIPELINE *pli, const ESL_SQ *sq, int64_t cur_seq_idx)
{
  /* Update cur_seq_idx, which is a unique identifier for the sequence, so 
   * we can reliably remove overlaps. This index is copied to all the 
   * hit objects for all hits found by the pipeline when searching this sequence. */
  pli->cur_seq_idx = cur_seq_idx;
  pli->p7pn_nenv   = 0; /* precomputed pn bands are per-sequence; reset for new sequence */

  return eslOK;
}

/* Function:  cm_pipeline_Merge()
 * Synopsis:  Merge pipeline statistics from <p2> with those in <p1>.
 * Incept:    EPN, Fri Sep 24 16:41:17 2010   
 *
 * Purpose:   Merge statistics from <p2> with those in <p1>. The 
 *            merged statistics will be saved in <p1>.
 *
 * Returns:   <eslOK> on success.
 * 
 *            <eslEINVAL> if pipeline expects to be able to use a
 *            model's bit score thresholds, but this model does not
 *            have the appropriate ones set.
 */
int
cm_pipeline_Merge(CM_PIPELINE *p1, CM_PIPELINE *p2)
{
  /* if we are searching a sequence database, we need to keep track of the
   * number of sequences and residues processed.
   */
  int p; /* counter over pipeline passes */
  int a; /* counter over accounting sets: 0 = CM mode (acct_cm), 1 = glocal HMM only mode (acct_hg) */
  CM_PLI_ACCT *A1, *A2;

  if (p1->mode == CM_SEARCH_SEQS)
    {
      p1->nseqs   += p2->nseqs;
    }
  else
    { /* SCAN mode */
      p1->nmodels         += p2->nmodels;
      p1->nnodes          += p2->nnodes;
      p1->nmodels_hmmonly += p2->nmodels_hmmonly;
      p1->nnodes_hmmonly  += p2->nnodes_hmmonly;
      p1->nmodels_hmmonly_glocal += p2->nmodels_hmmonly_glocal;
      p1->nnodes_hmmonly_glocal  += p2->nnodes_hmmonly_glocal;
      /* If target CM file was small, it's possible that <p1->nseqs>
       * is 0 and <p2->nseqs> is not, or vice versa. This happens if
       * we had so few CMs in our database that not all threads got to
       * actually do a search. To properly handle this case, we take
       * the max instead of adding.
       */
      p1->nseqs = ESL_MAX(p1->nseqs, p2->nseqs);
    }

  for(a = 0; a < 2; a++) { 
  A1 = (a == 0) ? p1->acct_cm : p1->acct_hg;
  A2 = (a == 0) ? p2->acct_cm : p2->acct_hg;
  for(p = 0; p < NPLI_PASSES; p++) A1[p].npli_top += A2[p].npli_top;
  for(p = 0; p < NPLI_PASSES; p++) A1[p].npli_bot += A2[p].npli_bot;
  for(p = 0; p < NPLI_PASSES; p++) A1[p].nres_top += A2[p].nres_top;
  for(p = 0; p < NPLI_PASSES; p++) A1[p].nres_bot += A2[p].nres_bot;

  for(p = 0; p < NPLI_PASSES; p++) { 
    A1[p].n_past_msv  += A2[p].n_past_msv;
    A1[p].n_past_vit  += A2[p].n_past_vit;
    A1[p].n_past_fwd  += A2[p].n_past_fwd;
    A1[p].n_past_gfwd += A2[p].n_past_gfwd;
    A1[p].n_past_edef += A2[p].n_past_edef;
    A1[p].n_past_cyk  += A2[p].n_past_cyk;
    A1[p].n_past_ins  += A2[p].n_past_ins;
    A1[p].n_output    += A2[p].n_output;

    A1[p].n_past_msvbias  += A2[p].n_past_msvbias;
    A1[p].n_past_vitbias  += A2[p].n_past_vitbias;
    A1[p].n_past_fwdbias  += A2[p].n_past_fwdbias;
    A1[p].n_past_gfwdbias += A2[p].n_past_gfwdbias;
    A1[p].n_past_edefbias += A2[p].n_past_edefbias;

    A1[p].pos_past_msv  += A2[p].pos_past_msv;
    A1[p].pos_past_vit  += A2[p].pos_past_vit;
    A1[p].pos_past_fwd  += A2[p].pos_past_fwd;
    A1[p].pos_past_gfwd += A2[p].pos_past_gfwd;
    A1[p].pos_past_edef += A2[p].pos_past_edef;
    A1[p].pos_past_cyk  += A2[p].pos_past_cyk;
    A1[p].pos_past_ins  += A2[p].pos_past_ins;
    A1[p].pos_output    += A2[p].pos_output;

    A1[p].pos_past_msvbias += A2[p].pos_past_msvbias;
    A1[p].pos_past_vitbias += A2[p].pos_past_vitbias;
    A1[p].pos_past_fwdbias += A2[p].pos_past_fwdbias;
    A1[p].pos_past_gfwdbias+= A2[p].pos_past_gfwdbias;
    A1[p].pos_past_edefbias += A2[p].pos_past_edefbias;

    A1[p].n_overflow_fcyk  += A2[p].n_overflow_fcyk;
    A1[p].n_f4bsplit       += A2[p].n_f4bsplit;
    A1[p].n_f4bsplit_pieces+= A2[p].n_f4bsplit_pieces;
    A1[p].n_overflow_final += A2[p].n_overflow_final;
    A1[p].n_aln_hb         += A2[p].n_aln_hb;
    A1[p].n_aln_dccyk      += A2[p].n_aln_dccyk;
  }
  } /* end of loop over accounting sets */

  /* merge stage timing accumulators */
  p1->stg_time_F1F3      += p2->stg_time_F1F3;
  p1->stg_time_gmsv      += p2->stg_time_gmsv;
  p1->stg_time_seq2bands += p2->stg_time_seq2bands;
  p1->stg_time_F4        += p2->stg_time_F4;
  p1->stg_time_F5        += p2->stg_time_F5;
  p1->stg_time_F6        += p2->stg_time_F6;
  p1->stg_time_F6_cp9bands += p2->stg_time_F6_cp9bands;
  p1->stg_time_F6_cykdp    += p2->stg_time_F6_cykdp;
  p1->stg_time_F7_cp9bands += p2->stg_time_F7_cp9bands;
  p1->stg_time_F7_dp       += p2->stg_time_F7_dp;
  p1->stg_time_F7_aln      += p2->stg_time_F7_aln;

  return eslOK;
}

/* Function:  cm_Pipeline()
 * Synopsis:  The accelerated seq/CM comparison pipeline.
 * Incept:    EPN, Fri Sep 24 16:42:21 2010
 *            TJW, Fri Feb 26 10:17:53 2018 [Janelia] (p7_Pipeline_Longtargets())
 *
 * Purpose:   Run the accelerated pipeline to compare p7 HMM <om> and
 *            covariance model <opt_cm> against sequence <sq>. This
 *            function calls other functions specific to each stage of
 *            the pipeline: pli_p7_filter(), pli_p7_env_def(),
 *            pli_cyk_env_filter(), pli_cyk_seq_filter(),
 *            pli_final_stage().
 *
 * Returns:   <eslOK> on success. If a significant hit is obtained,
 *            its information is added to the growing <hitlist>.
 *
 *            <eslEINVAL> if (in a scan pipeline) we're supposed to
 *            set GA/TC/NC bit score thresholds but the model doesn't
 *            have any OR if problem with start..stop order (stop > start)
 *            when comparing overlaps if pli->do_onepass_olap.
 *
 *            <eslERANGE> on numerical overflow errors in the
 *            optimized vector implementations; particularly in
 *            posterior decoding. I don't believe this is possible for
 *            multihit local models, but I'm set up to catch it
 *            anyway. We may emit a warning to the user, but cleanly
 *            skip the problematic sequence and continue.
 *
 *  
 * Throws:    <eslEMEM> on allocation failure.
 *
 * Xref:      J4/25.
 */
int
cm_Pipeline(CM_PIPELINE *pli, off_t cm_offset, P7_OPROFILE *om, P7_BG *bg, float *p7_evparam, P7_SCOREDATA *msvdata, ESL_SQ *sq, CM_TOPHITS *hitlist, int in_rc, P7_HMM **opt_hmm, P7_PROFILE **opt_gm, P7_PROFILE **opt_Rgm, P7_PROFILE **opt_Lgm, P7_PROFILE **opt_Tgm, CM_t **opt_cm)
{
  int             status;
  int             nwin = 0;       /* number of windows surviving MSV & Vit & lFwd, filled by pli_p7_filter() */
  int64_t        *ws = NULL;      /* [0..i..nwin-1] window start positions, filled by pli_p7_filter() */
  int64_t        *we = NULL;      /* [0..i..nwin-1] window end   positions, filled by pli_p7_filter() */
  float          *wb = NULL;      /* [0..i..nwin-1] window bit scores, filled by pli_p7_filter, relevant only if pli->do_trm_F3 is TRUE */
  int            *wnmerged = NULL; /* [0..i..nwin-1] # pre-merge windows collapsed into each window, filled by pli_p7_filter (issue #50) */
  int            *np7envA =NULL;  /* [0..p..NPLI_PASSES] number of envelopes surviving MSV & Vit & lFwd & gFwd & EnvDef, filled by pli_p7_env_def() */
  int64_t        **p7esAA = NULL; /* [0..p..NPLI_PASSES][0..i..np7env-1] window start positions, filled by pli_p7_env_def() */
  int64_t        **p7eeAA = NULL; /* [0..p..NPLI_PASSES][0..i..np7env-1] window end   positions, filled by pli_p7_env_def() */
  float          **p7ebAA = NULL; /* [0..p..NPLI_PASSES][0..i..np7env-1] window bit score, filled by pli_p7_env_def() */
  P7_ALIDISPLAY ***p7eadAAA = NULL; /* [0..p..NPLI_PASSES][0..i..np7env-1] envelope P7_ALIDISPLAYs, filled by pli_p7_env_def() */
  int            **p7emAA = NULL; /* [0..p..NPLI_PASSES][0..i..np7env-1] envelope came from a merged window? filled by pli_p7_env_def() (issue #50) */
  int             nenv = 0;       /* number of envelopes surviving CYK filter, filled by pli_cyk_env_filter() or pli_cyk_seq_filter() */
  int64_t        *es  = NULL;     /* [0..i..nenv-1] envelope start positions, filled by pli_cyk_env_filter() or pli_cyk_seq_filter() */
  int64_t        *ee  = NULL;     /* [0..i..nenv-1] envelope end   positions, filled by pli_cyk_env_filter() or pli_cyk_seq_filter() */
  int             i;              /* counter over envelopes */
  CM_HIT         *hit = NULL;     /* ptr to the current hit output data, only used if pli->do_trmF3 */

  /* variables necessary for re-searching sequence ends */
  ESL_SQ   *sq2search = NULL;  /* a pointer to the sequence to search on current pass */
  ESL_SQ   *term5sq   = NULL;  /* a copy of the 5'-most pli->maxW residues from sq */
  ESL_SQ   *term3sq   = NULL;  /* a copy of the 3'-most pli->maxW residues from sq */
  int       p;                 /* counter over passes */
  int       nwin_pass_std_any = -1;  /* number of windows that survived pass 1 (PLI_PASS_STD_ANY), -1 indicates we didn't run PLI_PASS_STD_ANY */
  int       do_pass_std_any;         /* should we do pass 2 (PLI_PASS_STD_ANY)          search the full sequence with CM pipeline? */
  int       do_pass_5p_only_force;   /* should we do pass 2 (PLI_PASS_5P_ONLY_FORCE)?   re-search the 5'-most pli->maxW residues */
  int       do_pass_3p_only_force;   /* should we do pass 3 (PLI_PASS_3P_ONLY_FORCE)?   re-search the 3'-most pli->maxW residues */
  int       do_pass_5p_and_3p_force; /* should we do pass 4 (PLI_PASS_5P_AND_3P_FORCE)? re-search the full sequence allowing 5' and 3' truncated hits? */
  int       do_pass_5p_and_3p_any;   /* should we do pass 5 (PLI_PASS_5P_AND_3P_ANY)?   re-search the full sequence allowing for all truncated hits? */
  int       do_pass_hmm_only_any;    /* should we do pass 6 (PLI_PASS_HMM_ONLY_ANY)     search the full sequence with HMM only pipeline? */
  int       have5term;         /* TRUE if sq contains the 5'-most pli->maxW residues of its source sequence */
  int       have3term;         /* TRUE if sq contains the 3'-most pli->maxW residues of its source sequence */
  int       h;                 /* counter over hits */
  int       prv_ntophits;      /* number of hits */
  int64_t   start_offset;      /* offset to add to start/stop coordinates of hits found in pass 3, in which we re-search the 3' terminus */

  /* variables necessary only if --onepass (pli->do_one_cmpass) or --olonepass (pli->do_one_cmpass_olap) */
  int       best_pass  = -1; /* best scoring pass in HMM stage, only used if pli->do_one_cmpass */
  int       pass_olap  = -1; /* set to '1' if pli->do_one_cmpass_olap and all envelopes pass the overlap test */

  if (sq->n == 0) return eslOK;    /* silently skip length 0 seqs; they'd cause us all sorts of weird problems */

  if ((! pli->do_edef) && (pli->do_one_cmpass || pli->do_one_cmpass_olap)) { 
    ESL_FAIL(eslEINVAL, pli->errbuf, "cm_Pipeline() entered with do_edef as FALSE but do_one_cmpass or do_one_cmpass_olap is TRUE, coding bug.");
  }

  /* Determine if we have the 5' and/or 3' termini. We can do this
   * because sq->L should always be valid. (Caller should enforce
   * this, but it takes some effort if caller is potentially reading
   * subsequences of large sequences. For example, cmsearch does an
   * initial readthrough of the entire target database file storing
   * the sequence lengths prior to doing any cm_Pipeline() calls (or
   * it uses sequence length info in an SSI index).
   */
  if(sq->start <= sq->end) { /* not in reverse complement (or 1 residue sequence, in revcomp) */
    have5term = (sq->start == 1)     ? TRUE : FALSE;
    have3term = (sq->end   == sq->L) ? TRUE : FALSE;
  }
  else { /* in reverse complement */
    have5term = (sq->start == sq->L) ? TRUE : FALSE;
    have3term = (sq->end   == 1)     ? TRUE : FALSE;
  }

#if eslDEBUGLEVEL >= 2
  printf("#DEBUG: \n#DEBUG: PIPELINE ENTRANCE %-15s %15s  (n: %6" PRId64 " start: %6" PRId64 " end: %6" PRId64 " C: %6" PRId64 " W: %6" PRId64 " L: %6" PRId64 " have5term: %d have3term: %d)\n",
	 sq->name, om->name, sq->n, sq->start, sq->end, sq->C, sq->W, sq->L, have5term, have3term);
#endif

  /* allocate *p7* variables, if nec */
  if(pli->do_edef) { 
    ESL_ALLOC(np7envA, sizeof(int)     * NPLI_PASSES); 
    ESL_ALLOC(p7esAA,  sizeof(int *)   * NPLI_PASSES); 
    ESL_ALLOC(p7eeAA,  sizeof(int *)   * NPLI_PASSES); 
    ESL_ALLOC(p7ebAA,  sizeof(float *) * NPLI_PASSES); 
    ESL_ALLOC(p7eadAAA, sizeof(P7_ALIDISPLAY **) * NPLI_PASSES);
    ESL_ALLOC(p7emAA,  sizeof(int *)   * NPLI_PASSES); /* issue #50 / brief 26_0316-034 */
    for(p = 0; p < NPLI_PASSES; p++) { 
      np7envA[p] = 0;
      p7esAA[p] = NULL;
      p7eeAA[p] = NULL;
      p7ebAA[p] = NULL;
      p7eadAAA[p] = NULL;
      p7emAA[p] = NULL;
    }
  }

  /* determine which passes we'll need to do for this sequence. The
   * 'do_' variables indicated which type of truncations are allowed
   * in each pass; e.g. do_pass_5p_only_force: only 5' truncations are
   * allowed in that pass - we do this pass if <do_trunc_ends> is TRUE
   * and have5term is TRUE.
   */
  /* Note: glocal HMM only mode (pli->do_hmmonly_glocal_cur) uses the same
   * passes as CM mode, so it is handled by the truncation cases below. */
  if(pli->do_hmmonly_cur) { /* HMM only mode, only PLI_PASS_HMM_ONLY_ANY is performed */
    do_pass_hmm_only_any = TRUE;
    do_pass_std_any = do_pass_5p_only_force = do_pass_3p_only_force = do_pass_5p_and_3p_force = do_pass_5p_and_3p_any = FALSE;
  }
  else if(pli->do_trunc_ends) { /* we allow std hits and truncated hits only at 5' or 3' end (default) */
    do_pass_std_any         = TRUE;
    do_pass_5p_only_force   = have5term ? TRUE : FALSE;
    do_pass_3p_only_force   = have3term ? TRUE : FALSE;
    do_pass_5p_and_3p_force = (have5term && have3term && sq->n <= pli->maxW) ? TRUE : FALSE;
    do_pass_5p_and_3p_any   = do_pass_hmm_only_any = FALSE;
  }
  else if(pli->do_trunc_5p_ends) { /* we allow truncated hits only at 5' end */
    do_pass_std_any        = TRUE;
    do_pass_5p_only_force  = have5term ? TRUE : FALSE;
    do_pass_3p_only_force  = do_pass_5p_and_3p_force = do_pass_5p_and_3p_any = do_pass_hmm_only_any = FALSE;
  }
  else if(pli->do_trunc_3p_ends) { /* we allow truncated hits only at 3' end */
    do_pass_std_any        = TRUE;
    do_pass_3p_only_force  = have3term ? TRUE : FALSE;
    do_pass_5p_only_force  = do_pass_5p_and_3p_force = do_pass_5p_and_3p_any = do_pass_hmm_only_any = FALSE;
  }
  else if(pli->do_trunc_any) { /* we allow std hits and truncated hits at 5' and/or 3' ends (like default) but also any internal truncated hit (PLI_PASS_5P_AND_3P_ANY) */
    do_pass_std_any       = TRUE;
    do_pass_5p_only_force   = have5term ? TRUE : FALSE;
    do_pass_3p_only_force   = have3term ? TRUE : FALSE;
    do_pass_5p_and_3p_force = (have5term && have3term && sq->n <= pli->maxW) ? TRUE : FALSE;
    do_pass_5p_and_3p_any = TRUE;
    do_pass_hmm_only_any = FALSE;
  }
  else if(pli->do_trunc_int) { /* we allow std hits and any internal truncated hit (PLI_PASS_5P_AND_3P_ANY) but not truncations at end (--anytrunc behavior from v1.1 to v1.1.4) */
    do_pass_std_any       = TRUE;
    do_pass_5p_and_3p_any = TRUE;
    do_pass_5p_only_force = do_pass_3p_only_force = do_pass_5p_and_3p_force = do_pass_hmm_only_any = FALSE;
  }
  else if(pli->do_trunc_only) { /* we do not allow std hits, and only allow internal truncated hits (PLI_PASS_5P_AND_3P_ANY) */
    do_pass_5p_and_3p_any = TRUE;
    do_pass_std_any = do_pass_5p_only_force = do_pass_3p_only_force = do_pass_5p_and_3p_force = do_pass_hmm_only_any = FALSE;
  }
  else { /* we're not allowing any truncated hits */
    do_pass_std_any       = TRUE;
    do_pass_5p_only_force = do_pass_3p_only_force = do_pass_5p_and_3p_force = do_pass_5p_and_3p_any = do_pass_hmm_only_any = FALSE;
  }

#if eslDEBUGLEVEL >= 1
  printf("#DEBUG: in cm_Pipeline() %s\n", sq->name);
  printf("#DEBUG: do_pass_std_any:         %d\n", do_pass_std_any);
  printf("#DEBUG: do_pass_5p_only_force:   %d\n", do_pass_5p_only_force);
  printf("#DEBUG: do_pass_3p_only_force:   %d\n", do_pass_3p_only_force);
  printf("#DEBUG: do_pass_5p_and_3p_force: %d\n", do_pass_5p_and_3p_force);
  printf("#DEBUG: do_pass_5p_and_3p_any:   %d\n", do_pass_5p_and_3p_any);
  printf("#DEBUG: do_pass_hmm_only_any:    %d\n", do_pass_hmm_only_any);
#endif

  /* p7 per-HMM-node band pads: prefer CM-embedded pads (1/e CM files, computed
   * by cmbuild). Fall back to --p7nodepad-file sidecar (developer override) if the
   * CM doesn't have embedded pads. In SCAN mode (cmscan), *opt_cm may be NULL at
   * this point (the CM is loaded lazily by pli_scan_mode_read_cm), so use om->M as
   * the model length source. Cached across cm_Pipeline() calls: reload only if M
   * differs from the model the pad was loaded for. */
  if (om != NULL && *opt_cm != NULL && ((*opt_cm)->flags & CMH_P7NODEPAD) && pli->p7_cm_nodepad_M != om->M) {
    int M = om->M;
    int k;
    if (pli->p7_cm_nodepad != NULL) { free(pli->p7_cm_nodepad); pli->p7_cm_nodepad = NULL; }
    ESL_ALLOC(pli->p7_cm_nodepad, sizeof(int) * (M + 1));
    memcpy(pli->p7_cm_nodepad, (*opt_cm)->p7_cm_nodepad, sizeof(int) * (M + 1));
    /* apply --p7padplus at load time to our own copy; CM's array stays unmodified */
    for (k = 0; k <= M; k++) pli->p7_cm_nodepad[k] += pli->p7nodepad_plus;
    pli->p7_cm_nodepad_M = M;
  }
  else if (pli->p7nodepad_file != NULL && om != NULL && pli->p7_cm_nodepad_M != om->M) {
    int   M = om->M;
    FILE *pf = fopen(pli->p7nodepad_file, "r");
    if(pf == NULL) ESL_FAIL(eslFAIL, pli->errbuf, "could not open --p7nodepad-file %s", pli->p7nodepad_file);
    if(pli->p7_cm_nodepad != NULL) { free(pli->p7_cm_nodepad); pli->p7_cm_nodepad = NULL; }
    ESL_ALLOC(pli->p7_cm_nodepad, sizeof(int) * (M + 1));
    int k_read, pad_read;
    int n_set = 0;
    char linebuf[256];
    while(fgets(linebuf, sizeof(linebuf), pf) != NULL) {
      if(linebuf[0] == '#') continue;
      if(sscanf(linebuf, "%d %d", &k_read, &pad_read) == 2) {
        if(k_read >= 0 && k_read <= M) {
          pli->p7_cm_nodepad[k_read] = pad_read + pli->p7nodepad_plus;
          n_set++;
        }
      }
    }
    fclose(pf);
    if(n_set < M) ESL_FAIL(eslEFORMAT, pli->errbuf, "--p7nodepad-file %s only set %d/%d nodes", pli->p7nodepad_file, n_set, M);
    pli->p7_cm_nodepad_M = M;
  }

  /* First loop over each pipeline pass:
   * A. Update pipeline accounting numbers
   * B. Complete all HMM-based calculations (we'll do CM calculations in second loop over passes)
   */
  for(p = PLI_PASS_STD_ANY; p < NPLI_PASSES; p++) { /* p will go from 1..6 */
    if(p == PLI_PASS_STD_ANY         && (! do_pass_std_any))         continue;
    if(p == PLI_PASS_5P_ONLY_FORCE   && (! do_pass_5p_only_force))   continue;
    if(p == PLI_PASS_3P_ONLY_FORCE   && (! do_pass_3p_only_force))   continue;
    if(p == PLI_PASS_5P_AND_3P_FORCE && (! do_pass_5p_and_3p_force)) continue;
    if(p == PLI_PASS_5P_AND_3P_ANY   && (! do_pass_5p_and_3p_any))   continue;
    if(p == PLI_PASS_HMM_ONLY_ANY    && (! do_pass_hmm_only_any))    continue;

    /* A. Update pipeline accounting numbers 
     * Update npli_{top,bot} run and nres_{top,bot} searched for this
     * pass. It's important to do this precisely here, in between the
     * 'continue's above, but prior to the one below that 'continue's
     * only because we know no windows pass local Fwd (F3).
     */
    if(in_rc) pli->acct[p].npli_bot++;
    else      pli->acct[p].npli_top++;
    if(p == PLI_PASS_STD_ANY || p == PLI_PASS_5P_AND_3P_ANY || p == PLI_PASS_HMM_ONLY_ANY) { 
      if(in_rc) pli->acct[p].nres_bot += sq->n;
      else      pli->acct[p].nres_top += sq->n;
    }
    else { 
      if(in_rc) pli->acct[p].nres_bot += ESL_MIN(pli->maxW, sq->n);
      else      pli->acct[p].nres_top += ESL_MIN(pli->maxW, sq->n);
    }
    
    /* if we know there's no windows that pass local Fwd (F3), our terminal (or full) seqs won't have any either, continue */
    if(p != PLI_PASS_STD_ANY && p != PLI_PASS_HMM_ONLY_ANY && nwin_pass_std_any == 0 && (! pli->do_max)) continue; 
    
    /* set sq2search and remember start_offset */
    start_offset = 0;
    if(p == PLI_PASS_STD_ANY || p == PLI_PASS_5P_AND_3P_FORCE || p == PLI_PASS_5P_AND_3P_ANY || p == PLI_PASS_HMM_ONLY_ANY || sq->n <= pli->maxW) { 
      sq2search = sq;
    }
    else if(p == PLI_PASS_5P_ONLY_FORCE) { /* research first (5') pli->maxW residues */
      term5sq = esl_sq_CreateDigital(bg->abc);
      pli_copy_subseq(sq, term5sq, 1, pli->maxW);
      sq2search = term5sq;
    }
    else if(p == PLI_PASS_3P_ONLY_FORCE) { /* research first (5') pli->maxW residues */
      term3sq = esl_sq_CreateDigital(bg->abc);
      pli_copy_subseq(sq, term3sq, sq->n - pli->maxW + 1, pli->maxW);
      sq2search = term3sq;
      start_offset = sq->n - pli->maxW;
    }
    pli->cur_pass_idx = p; /* pipeline stages will use this to modify pass-specific behavior as necessary */

    /* Execute the pipeline, either HMM only mode (relatively simple), or normal CM mode (more complex) */
    if(p == PLI_PASS_HMM_ONLY_ANY) { 
      /********************************************************************************************************/
      /* Execute the HMM-only filter pipeline:
       * A. pli_p7_filter():           MSV, Viterbi, local Forward filters 
       * B. pli_final_stage_hmmonly(): use H3 local domain definition to define HMM hits
       ********************************************************************************************************/
#if eslDEBUGLEVEL >= 2
      printf("#DEBUG:\n#DEBUG: HMM ONLY PIPELINE calling p7_filter() %s  %" PRId64 " residues (pass: %d)\n", sq2search->name, sq2search->n, p);
#endif
      if((status = pli_p7_filter(pli, om, bg, p7_evparam, msvdata, sq2search, &ws, &we, &wb, &wnmerged, &nwin)) != eslOK) return status;
      if(pli->do_time_F1 || pli->do_time_F2 || pli->do_time_F3) return status;
      prv_ntophits = hitlist->N;

      if(pli->do_trm_F3) { /* terminate after F3, and convert surviving windows to hits */
        for(h = 0; h < nwin; h++) { 
          /* create a hit from each window to be output at end of run, we do this (as opposed to 
           * just outputting info on windows *here*) so that we can use our machinery for removing
           * overlaps later before we output.
           */
          cm_tophits_CreateNextHit(hitlist, &hit);
          hit->start    = ws[h];
          hit->stop     = we[h];
          hit->root     = -1; /* irrelevant in HMM only hit */
          hit->mode     = TRMODE_J; /* irrelevant */
          hit->score    = wb[h];
          
          hit->cm_idx   = pli->cur_cm_idx;
          hit->clan_idx = pli->cur_clan_idx;
          hit->seq_idx  = pli->cur_seq_idx;
          hit->pass_idx = pli->cur_pass_idx;
          hit->pvalue   = 0.; /* irrelevant */
          hit->srcL     = sq->L; /* this may be -1, in which case it will be updated by caller (cmsearch or cmscan) when full length is known */
          
          hit->hmmonly    = TRUE;
          hit->glocal     = FALSE; /* all HMM hits are local */
          hit->bias       = 0.; /* irrelevant */
          hit->evalue     = 0.; /* irrelevant */
          hit->has_evalue = FALSE;
          hit->ad         = NULL;
          
          if (pli->mode == CM_SEARCH_SEQS) { 
            if (                       (status  = esl_strdup(sq->name, -1, &(hit->name)))  != eslOK) ESL_FAIL(eslEMEM, pli->errbuf, "allocation failure");
            if (sq->acc[0]  != '\0' && (status  = esl_strdup(sq->acc,  -1, &(hit->acc)))   != eslOK) ESL_FAIL(eslEMEM, pli->errbuf, "allocation failure");
            /* special for do_trm_F3: description gets overwritten as query name */
            if ((status  = esl_strdup(om->name, -1, &(hit->desc)))  != eslOK) ESL_FAIL(eslEMEM, pli->errbuf, "allocation failure");
          }
          else { /* SCAN mode */
            if ((status  = esl_strdup(om->name, -1, &(hit->name)))  != eslOK) ESL_FAIL(eslEMEM, pli->errbuf, "allocation failure");
            if ((status  = esl_strdup(om->acc,  -1, &(hit->acc)))   != eslOK) ESL_FAIL(eslEMEM, pli->errbuf, "allocation failure");
            /* special for do_trm_F3: description gets overwritten as query name */
            if ((status  = esl_strdup(sq->name, -1, &(hit->desc)))  != eslOK) ESL_FAIL(eslEMEM, pli->errbuf, "allocation failure");
          }
        }
      } /* end of 'if(pli->do_trm_F3)' */
      else { 
        if((status = pli_final_stage_hmmonly(pli, cm_offset, om, bg, p7_evparam, sq2search, ws, we, nwin, hitlist, opt_cm)) != eslOK) return status;
      }
    }
    else { /* normal case, p != PLI_PASS_HMM_ONLY_ANY */
      /* Use HMM to define envelopes, if nec.
       * If we skip this step (if pli->do_edef == FALSE) 
       * we will do it with the CM in the second loop over passes below.
       */
      if(pli->do_edef) { 
	/* Defining envelopes with p7 HMM: 
	 * A. pli_p7_filter():   SSV, Viterbi, local Forward filters 
	 * B. pli_p7_env_def():  glocal Forward, and glocal (usually) HMM envelope definition, then
	 */
#if eslDEBUGLEVEL >= 2
	printf("#DEBUG:\n#DEBUG: PIPELINE calling p7_filter() %s  %" PRId64 " residues (pass: %d)\n", sq2search->name, sq2search->n, p);
#endif
	if(pli->stg_w) esl_stopwatch_Start(pli->stg_w);
	if((status = pli_p7_filter(pli, om, bg, p7_evparam, msvdata, sq2search, &ws, &we, &wb, &wnmerged, &nwin)) != eslOK) return status;
	if(pli->stg_w) { esl_stopwatch_Stop(pli->stg_w); pli->stg_time_F1F3 += pli->stg_w->elapsed; }
	if(p == PLI_PASS_STD_ANY) nwin_pass_std_any = nwin;
	if(pli->do_time_F1 || pli->do_time_F2 || pli->do_time_F3) return status;
        
#if eslDEBUGLEVEL >= 2
        printf("#DEBUG:\n#DEBUG: PIPELINE calling p7_env_def() %s  %" PRId64 " residues (pass: %d)\n", sq2search->name, sq2search->n, p);
#endif

        if((status = pli_p7_env_def(pli, om, bg, p7_evparam, sq2search, ws, we, wnmerged, nwin, opt_hmm, opt_gm, opt_Rgm, opt_Lgm, opt_Tgm, &(p7esAA[p]), &(p7eeAA[p]), &(p7ebAA[p]), &(p7eadAAA[p]), &(p7emAA[p]), &(np7envA[p]))) != eslOK) return status;

        if(pli->do_hmmonly_glocal_cur) { /* glocal HMM only mode: F5 envelopes are the hits */
          if((status = pli_trm_F5_create_hits(pli, cm_offset, om, sq2search, p7_evparam, p7esAA[p], p7eeAA[p], p7ebAA[p], p7eadAAA[p], np7envA[p], start_offset, hitlist, opt_cm)) != eslOK) return status;
          if(p7esAA[p]   != NULL) { free(p7esAA[p]);    p7esAA[p]   = NULL; }
          if(p7emAA[p]   != NULL) { free(p7emAA[p]);    p7emAA[p]   = NULL; } /* issue #50 */
          if(p7eeAA[p]   != NULL) { free(p7eeAA[p]);    p7eeAA[p]   = NULL; }
          if(p7ebAA[p]   != NULL) { free(p7ebAA[p]);    p7ebAA[p]   = NULL; }
          if(p7eadAAA[p] != NULL) {
            for(i = 0; i < np7envA[p]; i++) {
              if(p7eadAAA[p][i] != NULL) p7_alidisplay_Destroy(p7eadAAA[p][i]);
            }
            free(p7eadAAA[p]);
            p7eadAAA[p] = NULL;
          }
          np7envA[p] = 0;
        }
      } /* end of if(pli->do_edef) */         
    } /* end of 'else' entered if p != PLI_PASS_HMM_ONLY_ANY */
    if(ws       != NULL) { free(ws);       ws       = NULL; }
    if(we       != NULL) { free(we);       we       = NULL; }
    if(wb       != NULL) { free(wb);       wb       = NULL; }
    if(wnmerged != NULL) { free(wnmerged); wnmerged = NULL; } /* issue #50 */
    nwin = 0;
  } /* end of 'for(p = PLI_PASS_STD_ANY; p <= PLI_NPASSES; p++)', first loop over pipeline passes */

  /* Two special cases: pli->do_one_cmpass and pli->do_one_cmpass_olap */
  if(pli->do_one_cmpass || pli->do_one_cmpass_olap) { 
    /* pli->do_one_cmpass: 
     * if following criteria are met, only perform CM stages below with best scoring pass: 
     * C1. all passes have 0 or 1 envelopes
     * C2. all envelopes encompass the full sequence
     * 
     * pli->do_one_cmpass_olap: 
     * if following criteria are met, only perform CM stages below with best scoring pass: 
     * C1. all passes have 0 or 1 envelopes
     * C3. all passes overlap by 50% or more with the 
     *     envelope from the pass that has the highest score
     */
    /* check for C1 first and find the best scoring envelope, 
     * we need to do this for either do_one_cmpass || do_one_cmpass_olap */
    best_pass = -1;
    if(pli_check_one_or_zero_envelopes(np7envA)) { 
      best_pass = pli_get_pass_of_best_envelope(p7ebAA, np7envA);
    }       
    if(best_pass != -1) { 
      /* C1 criteria met, go on */
      if(pli->do_one_cmpass) { 
        /* check for C2. all envelopes encompass the full sequence */
        if(! pli_check_full_length_envelopes(p7esAA, p7eeAA, np7envA, sq->L)) { 
          /* C2 violated, break; */
          best_pass  = -1;
        }
      }
      else if(pli->do_one_cmpass_olap) { 
        /* C3. all passes overlap by 50% or more with the 
         *     envelope from the pass that has the highest score
         */
        if((status = pli_check_overlap_envelopes(p7esAA, p7eeAA, np7envA, best_pass, 0, /*best_env_idx, we know it's 0 b/c only 1 hit)*/
                                                 ESL_MAX(0, sq->n - pli->maxW), /* start_offset to subtract if p == PLI_PASS_3P_ONLY_FORCE*/
                                                 0.5, /*min_fract for overlap*/
                                                 &pass_olap, pli->errbuf)) != eslOK) return status;
        if(! pass_olap) { 
          /* C3 violated, break; */
          best_pass  = -1;
        }
      }
    }
    /* when we get here, best_pass will be -1 if all criteria for 
     * pli->do_one_cmpass or pli->do_one_cmpass_olap were not met
     */
  }

  /* Second loop over each pipeline pass:
   * Complete all CM-based calculations.
   */
  if(pli->stg_w) esl_stopwatch_Start(pli->stg_w);
  /* Store p7 objects for use by pli_dispatch_cm_search() when --msvband or --vitband */
  if((pli->do_msvband || pli->do_vitband) && opt_gm != NULL) pli->p7gm = *opt_gm;
  if(pli->do_msvband || pli->do_vitband)                     pli->p7bg = bg;

  for(p = PLI_PASS_STD_ANY; p < NPLI_PASSES; p++) { /* p will go from 1..6 */
    if(pli->do_trm_F3 || pli->do_hmmonly_glocal_cur)                 continue;
    if(best_pass != -1               && p != best_pass)              continue; 
    if(p == PLI_PASS_STD_ANY         && (! do_pass_std_any))         continue;
    if(p == PLI_PASS_5P_ONLY_FORCE   && (! do_pass_5p_only_force))   continue;
    if(p == PLI_PASS_3P_ONLY_FORCE   && (! do_pass_3p_only_force))   continue;
    if(p == PLI_PASS_5P_AND_3P_FORCE && (! do_pass_5p_and_3p_force)) continue;
    if(p == PLI_PASS_5P_AND_3P_ANY   && (! do_pass_5p_and_3p_any))   continue;
    if(p == PLI_PASS_HMM_ONLY_ANY)                                   continue; /* we already handled this pass completely in the first loop over passes above */

    /* if we know there's no windows that pass local Fwd (F3), our terminal (or full) seqs won't have any either, continue */
    if(p != PLI_PASS_STD_ANY && p != PLI_PASS_HMM_ONLY_ANY && nwin_pass_std_any == 0 && (! pli->do_max)) continue; 

    /* set sq2search and remember start_offset as we did above in first loop over passes, but we don't have to create term5sq and term3sq again */
    start_offset = 0;
    if(p == PLI_PASS_STD_ANY || p == PLI_PASS_5P_AND_3P_FORCE || p == PLI_PASS_5P_AND_3P_ANY || p == PLI_PASS_HMM_ONLY_ANY || sq->n <= pli->maxW) { 
      sq2search = sq;
    }
    else if(p == PLI_PASS_5P_ONLY_FORCE) { /* research first (5') pli->maxW residues */
      sq2search = term5sq;
    }
    else if(p == PLI_PASS_3P_ONLY_FORCE) { /* research final (3') pli->maxW residues */
      sq2search = term3sq;
      start_offset = sq->n - pli->maxW;
    }
    pli->cur_pass_idx = p; /* pipeline stages will use this to modify pass-specific behavior as necessary */

    /* 3 ways to determine the envelopes to pass to the Final CM stage:
     * 1. Banded CYK on the envelopes defined by the p7 HMM in the pipeline pass above (if pli->do_edef == TRUE) 
     * 2. Using CYK to define envelopes on full sequences                              (if pli->do_edef == FALSE && pli->fcyk = TRUE)
     * 3. Each full seq is an envelope to be examined by the Final stage  (no filters,  if pli->do_edef == FALSE && pli->fcyk = FALSE) 
     */

    /* 1. Banded CYK on the envelopes defined by the p7 HMM in the pipeline pass above (if pli->do_edef == TRUE) */
    if(pli->do_edef) { 
      if(pli->do_fcyk) { 
#if eslDEBUGLEVEL >= 2
        printf("#DEBUG:\n#DEBUG: PIPELINE calling pli_cyk_env_filter() %s  %" PRId64 " residues (pass: %d)\n", sq2search->name, sq2search->n, p);
#endif
        if((status = pli_cyk_env_filter(pli, cm_offset, sq2search, p7esAA[p], p7eeAA[p], p7ebAA[p], p7emAA[p], p7_evparam, np7envA[p], opt_cm, &es, &ee, &nenv)) != eslOK) return status;
        if(pli->do_time_F4 || pli->do_time_F5) return status;
      }
      else { /* defined envelopes with HMM, but CYK filter is off: act as if all p7-defined envelopes survived CYK */
        ESL_ALLOC(es, sizeof(int64_t) * ESL_MAX(1, np7envA[p])); // avoid 0 malloc
        ESL_ALLOC(ee, sizeof(int64_t) * ESL_MAX(1, np7envA[p]));
        for(i = 0; i < np7envA[p]; i++) { es[i] = p7esAA[p][i]; ee[i] = p7eeAA[p][i]; } 
        nenv = np7envA[p];
        /* issue #50 (brief 26_0316-034): CYK filter off, so pli_cyk_env_filter()
         * never ran; carry the per-envelope merged-window flags across 1:1 here,
         * otherwise pli_final_stage() would read a stale array. */
        if(pli->f7env_merged) { free(pli->f7env_merged); pli->f7env_merged = NULL; pli->f7env_merged_n = 0; }
        if(nenv > 0 && p7emAA[p] != NULL) {
          ESL_ALLOC(pli->f7env_merged, sizeof(int) * nenv);
          for(i = 0; i < nenv; i++) pli->f7env_merged[i] = p7emAA[p][i];
          pli->f7env_merged_n = nenv;
        }
      }
    }
    /* 2. Using CYK to define envelopes on full sequences (if pli->do_edef == FALSE && pli->fcyk = TRUE) */
    else if((! pli->do_edef) && pli->do_fcyk) { 
      /* Defining envelopes with CYK */
#if eslDEBUGLEVEL >= 2
      printf("#DEBUG:\n#DEBUG: PIPELINE calling pli_cyk_seq_filter() %s  %" PRId64 " residues (pass: %d)\n", sq2search->name, sq2search->n, p);
#endif
      if((status = pli_cyk_seq_filter(pli, cm_offset, sq2search, opt_cm, &es, &ee, &nenv)) != eslOK) return status;
      /* issue #50 (brief 26_0316-034): no p7 envelopes here, so no merged-window
       * flags apply; clear any left over from a previous sequence/pass. */
      if(pli->f7env_merged) { free(pli->f7env_merged); pli->f7env_merged = NULL; pli->f7env_merged_n = 0; }
    }
    /* 3. Each full seq is an envelope to be examined by the Final stage  (no filters,  if pli->do_edef == FALSE && pli->fcyk = FALSE) */
    else { 
      ESL_ALLOC(es, sizeof(int64_t) * 1);
      ESL_ALLOC(ee, sizeof(int64_t) * 1);
      nenv = 1; es[0] = 1; ee[0] = sq2search->n;
      /* issue #50 (brief 26_0316-034): see comment above. */
      if(pli->f7env_merged) { free(pli->f7env_merged); pli->f7env_merged = NULL; pli->f7env_merged_n = 0; }
    }
    if(pli->do_time_F6) return status;
      
    /* Filters are finished. Final stage of pipeline (always run).
     */
#if eslDEBUGLEVEL >= 2
    printf("#DEBUG:\n#DEBUG: PIPELINE calling FinalStage() %s  %" PRId64 " residues model: %s (pass: %d) nhits: %" PRId64 "\n", sq2search->name, sq2search->n, om->name, p, hitlist->N);
#endif
    prv_ntophits = hitlist->N;
    if((status = pli_final_stage(pli, cm_offset, sq2search, es, ee, nenv, hitlist, opt_cm)) != eslOK) return status;
#if eslDEBUGLEVEL >= 2
    printf("#DEBUG\n#DEBUG: PIPELINE back from FinalStage() %s  %" PRId64 " residues model: %s (pass: %d) nhits: %" PRId64 "\n", sq2search->name, sq2search->n, om->name, p, hitlist->N);
#endif

    /* Stage 7: window-level F6+F7 re-run with --novitband --nop7post_cp9b for triggered windows.
     * Trigger: window-level gFwd delta (unbanded minus banded) > 0.5 nats AND at least one
     * surviving F6 envelope has f6_pval < 1e-8.
     * Re-run F6+F7 with do_vitband=FALSE, do_p7post_cp9b=FALSE (cp9_IterateSeq2Bands bands)
     * and append the resulting hits to the same hitlist.  The hitlist's overlap dedup in cmsearch
     * provides "take-best-of-two" automatically: if the re-run finds a better-scoring hit at the
     * same position, it will displace the original; if the original was fine, it survives. */
    if(pli->do_p7deltrigger && pli->do_edef && pli->do_fcyk && np7envA != NULL && np7envA[p] > 0) {
      float window_delta = pli->p7_fwdsc_unbanded - pli->p7_fwdsc;
      int   any_low_pval = FALSE;
      int   k;
      for(k = 0; k < pli->f6_pvalA_n; k++) {
        if(pli->f6_pvalA[k] < 1e-8f) { any_low_pval = TRUE; break; }
      }
      if(window_delta > 0.5f && any_low_pval) {
        int64_t *es_rerun = NULL;
        int64_t *ee_rerun = NULL;
        int      nenv_rerun = 0;
        /* Save flags */
        int saved_do_p7post_cp9b = pli->do_p7post_cp9b;
        int saved_do_vitband     = pli->do_vitband;
        /* Switch to unbanded / cp9_IterateSeq2Bands path (same as --novitband --nop7post_cp9b) */
        pli->do_p7post_cp9b = FALSE;
        pli->do_vitband     = FALSE;
        /* F6 re-run: same p7 envelopes, different CP9 bands */
        status = pli_cyk_env_filter(pli, cm_offset, sq2search, p7esAA[p], p7eeAA[p], p7ebAA[p], p7emAA[p], p7_evparam, np7envA[p], opt_cm, &es_rerun, &ee_rerun, &nenv_rerun);
        if(status == eslOK && nenv_rerun > 0) {
          /* F7 re-run: append hits to same hitlist; overlap dedup in cmsearch picks best per position */
          status = pli_final_stage(pli, cm_offset, sq2search, es_rerun, ee_rerun, nenv_rerun, hitlist, opt_cm);
        }
        /* Restore flags */
        pli->do_p7post_cp9b = saved_do_p7post_cp9b;
        pli->do_vitband     = saved_do_vitband;
        if(es_rerun != NULL) { free(es_rerun); es_rerun = NULL; }
        if(ee_rerun != NULL) { free(ee_rerun); ee_rerun = NULL; }
        if(status != eslOK) return status;
      }
    }

    /* if we're researching a 3' terminus, adjust the start/stop
     * positions so they are relative to the actual 5' start 
     */
    if(hitlist->N > prv_ntophits) { 
      if(start_offset != 0) { /* this will only be non-zero if we're in pass PLI_PASS_3P_ONLY_FORCE */
        for(h = prv_ntophits; h < hitlist->N; h++) { 
          hitlist->unsrt[h].start += start_offset;
          hitlist->unsrt[h].stop  += start_offset;
          if(hitlist->unsrt[h].ad != NULL) { 
            hitlist->unsrt[h].ad->sqfrom += start_offset;
            hitlist->unsrt[h].ad->sqto   += start_offset;
          }
        }
      }
    }
    if(es != NULL) { free(es); es   = NULL; }
    if(ee != NULL) { free(ee); ee   = NULL; }
    nenv = 0;
  } /* end of 'for(p = PLI_PASS_STD_ANY; p <= PLI_NPASSES; p++)', second loop over pipeline passes */
  if(pli->stg_w) { esl_stopwatch_Stop(pli->stg_w); pli->stg_time_F6 += pli->stg_w->elapsed; }

  for(p = 0; p < NPLI_PASSES; p++) {
    if(p7esAA && p7esAA[p]) free(p7esAA[p]);
    if(p7eeAA && p7eeAA[p]) free(p7eeAA[p]);
    if(p7ebAA && p7ebAA[p]) free(p7ebAA[p]);
    if(p7emAA && p7emAA[p]) free(p7emAA[p]); /* issue #50 */
    if(p7eadAAA && p7eadAAA[p]) {
      for(i = 0; i < np7envA[p]; i++) {
        if(p7eadAAA[p][i] != NULL) p7_alidisplay_Destroy(p7eadAAA[p][i]);
      }
      free(p7eadAAA[p]);
    }
  }
  if(np7envA != NULL) free(np7envA);
  if(p7esAA) free(p7esAA);
  if(p7eeAA) free(p7eeAA);
  if(p7ebAA) free(p7ebAA);
  if(p7eadAAA) free(p7eadAAA);
  if(p7emAA) free(p7emAA); /* issue #50 */
  
  if(term5sq != NULL) esl_sq_Destroy(term5sq);
  if(term3sq != NULL) esl_sq_Destroy(term3sq);

  return eslOK;

 ERROR: 
  ESL_FAIL(eslEMEM, pli->errbuf, "out of memory");
}

/* Function:  pli_trm_F5_create_hits()
 * Synopsis:  Glocal HMM only mode: convert F5 envelopes into hits.
 *
 * Purpose:   In glocal HMM only mode (--hmmonly -g), the pipeline
 *            terminates after HMM envelope definition (F5) and each
 *            surviving envelope becomes a hit. <eb[i]> is the
 *            envelope's bit score, including the truncation
 *            corrections of the pass's profile (Rgm/Lgm/Tgm), so it
 *            is on the scale of the glocal Forward (GF) statistics
 *            on every pass, as CM mode uses a single set of E-value
 *            statistics for all passes (brief 26_0824-075).
 */
static int
pli_trm_F5_create_hits(CM_PIPELINE *pli, off_t cm_offset, P7_OPROFILE *om, const ESL_SQ *sq, float *p7_evparam, int64_t *es, int64_t *ee, float *eb, P7_ALIDISPLAY **ead, int nenv, int64_t start_offset, CM_TOPHITS *hitlist, CM_t **opt_cm)
{
  int      status;
  int      i;
  CM_t    *cm = NULL;
  CM_HIT  *hit = NULL;
  double   pvalue;

  if(nenv == 0) return eslOK;

  if (pli->mode == CM_SCAN_MODELS) {
    if(opt_cm == NULL) ESL_FAIL(eslEINCOMPAT, pli->errbuf, "Entered pli_trm_F5_create_hits() with invalid CM pointer");
    if(*opt_cm == NULL) {
      if((status = pli_scan_mode_read_cm(pli, cm_offset, p7_evparam, om->max_length, opt_cm)) != eslOK) return status;
    }
    cm = *opt_cm;
  }
  else {
    if(opt_cm == NULL || *opt_cm == NULL) ESL_FAIL(eslEINCOMPAT, pli->errbuf, "Entered pli_trm_F5_create_hits() in search mode with invalid CM");
    cm = *opt_cm;
  }

  for(i = 0; i < nenv; i++) {
    pvalue = esl_exp_surv(eb[i], p7_evparam[CM_p7_GFMU], p7_evparam[CM_p7_GFLAMBDA]);

    cm_tophits_CreateNextHit(hitlist, &hit);
    hit->start    = es[i];
    hit->stop     = ee[i];
    hit->root     = -1;
    hit->mode     = TRMODE_J;
    hit->score    = eb[i];

    hit->cm_idx   = pli->cur_cm_idx;
    hit->clan_idx = pli->cur_clan_idx;
    hit->seq_idx  = pli->cur_seq_idx;
    hit->pass_idx = pli->cur_pass_idx;
    hit->pvalue   = pvalue;
    hit->srcL     = sq->L;

    hit->hmmonly    = TRUE;
    hit->glocal     = TRUE;
    hit->bias       = (pli->p7env_bias != NULL) ? pli->p7env_bias[i] : 0.; /* null2 correction, already subtracted from eb[i] */
    hit->evalue     = 0.;
    hit->has_evalue = FALSE;

    if(start_offset != 0) {
      hit->start += start_offset;
      hit->stop  += start_offset;
    }

    if (pli->mode == CM_SEARCH_SEQS) {
      if (                       (status  = esl_strdup(sq->name, -1, &(hit->name)))  != eslOK) ESL_FAIL(eslEMEM, pli->errbuf, "allocation failure");
      if (sq->acc[0]  != '\0' && (status  = esl_strdup(sq->acc,  -1, &(hit->acc)))   != eslOK) ESL_FAIL(eslEMEM, pli->errbuf, "allocation failure");
      if (sq->desc[0] != '\0' && (status  = esl_strdup(sq->desc, -1, &(hit->desc)))  != eslOK) ESL_FAIL(eslEMEM, pli->errbuf, "allocation failure");
    }
    else {
      if(cm == NULL) ESL_FAIL(eslEINCOMPAT, pli->errbuf, "Entered pli_trm_F5_create_hits() in scan mode with invalid CM");
      if ((status  = esl_strdup(cm->name, -1, &(hit->name)))  != eslOK) ESL_FAIL(eslEMEM, pli->errbuf, "allocation failure");
      if ((status  = esl_strdup(cm->acc,  -1, &(hit->acc)))   != eslOK) ESL_FAIL(eslEMEM, pli->errbuf, "allocation failure");
      if ((status  = esl_strdup(cm->desc, -1, &(hit->desc)))  != eslOK) ESL_FAIL(eslEMEM, pli->errbuf, "allocation failure");
    }

    if(ead != NULL && ead[i] != NULL) {
      /* ead[i]->sqfrom/sqto are still window-relative (1..wlen) here: cm_alidisplay_CreateFromP7()'s
       * GC-content loop indexes into <sq>, which is that same window, so they must NOT be offset
       * before this call. Afterward, correct hit->ad->sqfrom/sqto (window-relative -> sq2search-
       * relative -> full-sequence-relative, same two corrections as hit->start/stop above) and set
       * hit->start/stop from the alignment, like CM hits and local --hmmonly hits, instead of from
       * the envelope es[i]/ee[i] (brief 26_0824-076). */
      if((status = cm_alidisplay_CreateFromP7(cm, pli->errbuf, sq, hit->start, hit->score, 0.0, ead[i], om, TRUE, pli->cur_pass_idx, &(hit->ad))) != eslOK) return status;
      p7_alidisplay_Destroy(ead[i]);
      ead[i] = NULL;
      if(pli->p7env_winoff != NULL) { hit->ad->sqfrom += pli->p7env_winoff[i]; hit->ad->sqto += pli->p7env_winoff[i]; }
      if(start_offset != 0)         { hit->ad->sqfrom += start_offset;        hit->ad->sqto  += start_offset; }
      hit->start = hit->ad->sqfrom;
      hit->stop  = hit->ad->sqto;
    }
    else {
      hit->ad = NULL;
    }

    if (pli->use_bit_cutoffs) {
      if (cm_pli_TargetReportable(pli, hit->score, hit->evalue)) {
        hit->flags |= CM_HIT_IS_REPORTED;
        if (cm_pli_TargetIncludable(pli, hit->score, hit->evalue))
          hit->flags |= CM_HIT_IS_INCLUDED;
      }
    }
  }

  return eslOK;
}
  
/* pli_passes_statistics()
 * Print the statistics for one set of CM-pipeline passes: each pass (if
 * <do_passes> and pli->be_verbose), and/or the sum over passes (if
 * <do_sum>). <A> is pli->acct_cm (<hg> FALSE, the CM pipeline) or
 * pli->acct_hg (<hg> TRUE, the glocal HMM only pipeline, which uses the
 * same passes).
 */
static void
pli_passes_statistics(FILE *ofp, CM_PIPELINE *pli, CM_PLI_ACCT *A, int hg, int do_passes, int do_sum)
{
  if(do_passes && pli->be_verbose) { /* print stats out for each stage */
    if(! pli->do_trunc_only) { 
      pli_pass_statistics(ofp, pli, A, hg, PLI_PASS_STD_ANY); fprintf(ofp, "\n");
    }

    /* now an if/else for additional modes */
    if(pli->do_trunc_ends) { 
      pli_pass_statistics(ofp, pli, A, hg, PLI_PASS_5P_ONLY_FORCE);   fprintf(ofp, "\n");
      pli_pass_statistics(ofp, pli, A, hg, PLI_PASS_3P_ONLY_FORCE);   fprintf(ofp, "\n");
      pli_pass_statistics(ofp, pli, A, hg, PLI_PASS_5P_AND_3P_FORCE); fprintf(ofp, "\n");
    }
    else if(pli->do_trunc_any) { 
      pli_pass_statistics(ofp, pli, A, hg, PLI_PASS_5P_ONLY_FORCE);   fprintf(ofp, "\n");
      pli_pass_statistics(ofp, pli, A, hg, PLI_PASS_3P_ONLY_FORCE);   fprintf(ofp, "\n");
      pli_pass_statistics(ofp, pli, A, hg, PLI_PASS_5P_AND_3P_FORCE); fprintf(ofp, "\n");
      pli_pass_statistics(ofp, pli, A, hg, PLI_PASS_5P_AND_3P_ANY); fprintf(ofp, "\n");
    }
    else if(pli->do_trunc_5p_ends) { 
      pli_pass_statistics(ofp, pli, A, hg, PLI_PASS_5P_ONLY_FORCE);   fprintf(ofp, "\n");
    }
    else if(pli->do_trunc_3p_ends) { 
      pli_pass_statistics(ofp, pli, A, hg, PLI_PASS_3P_ONLY_FORCE); fprintf(ofp, "\n");
    }
    else if(pli->do_trunc_int || pli->do_trunc_only) { 
      pli_pass_statistics(ofp, pli, A, hg, PLI_PASS_5P_AND_3P_ANY); fprintf(ofp, "\n");
    }
  }
  if(do_sum) { 
    pli_sum_statistics(pli, A);
    pli_pass_statistics(ofp, pli, A, hg, PLI_PASS_CM_SUMMED); fprintf(ofp, "\n");
  }
}

/* Function:  cm_pli_Statistics()
 * Synopsis:  Final stats output for all passes of a pipeline.
 * Incept:    EPN, Thu Feb 16 15:19:35 2012
 *
 * Purpose:   Print a standardized report of the internal statistics of
 *            a finished processing pipeline <pli> to stream <ofp>.
 *            If pli->be_verbose, print statistics for each pass, 
 *            else only print statistics for the standard pass.
 *
 *            Actual work is done by repeated calls to 
 *            pli_pass_statistics().
 *            
 * Returns:   <eslOK> on success.
 */
int
cm_pli_Statistics(FILE *ofp, CM_PIPELINE *pli, ESL_STOPWATCH *w)
{
  int nblocks = 0; /* number of pipeline variants (CM, HMM only, glocal HMM only) used for at least one model */

  /* CM pipeline per-pass stats (if verbose), then the HMM only (local)
   * pipeline, then the CM pipeline summed over passes, for pipeline
   * variants used for at least one model */
  if(pli->nmodels > 0) { 
    pli_passes_statistics(ofp, pli, pli->acct_cm, FALSE, TRUE, FALSE);
  }
  if(pli->nmodels_hmmonly > 0) { 
    pli_hmmonly_pass_statistics(ofp, pli); fprintf(ofp, "\n");
    nblocks++;
  }
  if(pli->nmodels > 0) { 
    pli_passes_statistics(ofp, pli, pli->acct_cm, FALSE, FALSE, TRUE);
    nblocks++;
  }
  /* glocal HMM only pipeline (--hmmonly -g, or -g for models with zero
   * basepairs), if used for at least one model; reported separately,
   * like the local HMM only pipeline */
  if(pli->nmodels_hmmonly_glocal > 0) { 
    pli_passes_statistics(ofp, pli, pli->acct_hg, TRUE, TRUE, TRUE);
    nblocks++;
  }
  if(nblocks > 1) { 
    fprintf(ofp, "Total CM and HMM hits reported:                    %15d\n\n",
	    (int) ((pli->nmodels                > 0) ? pli->acct_cm[PLI_PASS_CM_SUMMED].n_output   : 0) + 
	    (int) ((pli->nmodels_hmmonly        > 0) ? pli->acct_cm[PLI_PASS_HMM_ONLY_ANY].n_output : 0) + 
	    (int) ((pli->nmodels_hmmonly_glocal > 0) ? pli->acct_hg[PLI_PASS_CM_SUMMED].n_output   : 0));
  }
  /* Stage timing breakdown: developer diagnostic, --devdiag only (brief 26_0821-174) */
  { double total_stg = pli->stg_time_F1F3 + pli->stg_time_seq2bands + pli->stg_time_F4 + pli->stg_time_F5 + pli->stg_time_F6;
    if (cm_StageVerbose() && total_stg > 0.001) { /* only print if we have meaningful timing data */
      fprintf(ofp, "# Stage timing breakdown:\n");
      fprintf(ofp, "#   F1-F3 (SSV/Vit/Fwd filters):  %8.2f sec  (%5.1f%%)\n", pli->stg_time_F1F3, 100.0 * pli->stg_time_F1F3 / total_stg);
      if (pli->stg_time_seq2bands > 0.0)
	fprintf(ofp, "#   Seq2Bands (MSV band deriv):   %8.2f sec  (%5.1f%%)\n", pli->stg_time_seq2bands, 100.0 * pli->stg_time_seq2bands / total_stg);
      fprintf(ofp, "#   F4 (glocal Forward):          %8.2f sec  (%5.1f%%)\n", pli->stg_time_F4, 100.0 * pli->stg_time_F4 / total_stg);
      fprintf(ofp, "#   F5 (envelope definition):     %8.2f sec  (%5.1f%%)\n", pli->stg_time_F5, 100.0 * pli->stg_time_F5 / total_stg);
      fprintf(ofp, "#   F6+ (CM stages):              %8.2f sec  (%5.1f%%)\n", pli->stg_time_F6, 100.0 * pli->stg_time_F6 / total_stg);
      if (pli->stg_time_F6 > 0.001) {
	fprintf(ofp, "#     F6 cp9_Seq2Bands:          %8.2f sec  (%5.1f%%)\n", pli->stg_time_F6_cp9bands, 100.0 * pli->stg_time_F6_cp9bands / total_stg);
	fprintf(ofp, "#     F6 CYK DP:                 %8.2f sec  (%5.1f%%)\n", pli->stg_time_F6_cykdp,    100.0 * pli->stg_time_F6_cykdp / total_stg);
	fprintf(ofp, "#     F7 cp9_Seq2Bands:          %8.2f sec  (%5.1f%%)\n", pli->stg_time_F7_cp9bands, 100.0 * pli->stg_time_F7_cp9bands / total_stg);
	fprintf(ofp, "#     F7 Inside/CYK DP:          %8.2f sec  (%5.1f%%)\n", pli->stg_time_F7_dp,       100.0 * pli->stg_time_F7_dp / total_stg);
	fprintf(ofp, "#     F7 alignment:              %8.2f sec  (%5.1f%%)\n", pli->stg_time_F7_aln,      100.0 * pli->stg_time_F7_aln / total_stg);
      }
      fprintf(ofp, "#   Total (timed stages):         %8.2f sec\n", total_stg);
    }
  }

  if(w != NULL) esl_stopwatch_Display(ofp, w, "# CPU time: ");

  return eslOK;
}

/* Function:  pli_pass_statistics()
 * Synopsis:  Final stats output for one pass of a pipeline.
 * Incept:    EPN, Fri Sep 24 16:48:06 2010 
 *            SRE, Tue Dec  9 10:19:45 2008 [Janelia] (p7_pli_Statistics())
 *
 * Purpose:   Print a standardized report of the internal statistics of
 *            a finished processing pipeline <pli> to stream <ofp>.
 *            
 * Returns:   <eslOK> on success.
 */
int
pli_pass_statistics(FILE *ofp, CM_PIPELINE *pli, CM_PLI_ACCT *A, int hg, int pass_idx)
{
  int64_t nwin_fcyk  = 0;      /* number of windows CYK filter evaluated */
  int64_t nwin_final = 0;      /* number of windows final stage evaluated */
  int64_t n_output_trunc;      /* number of truncated hits */
  int64_t pos_output_trunc;    /* number of residues in truncated hits */
  int64_t nres_searched = 0;   /* number of residues searched in this stage */
  int64_t nres_researched = 0; /* number of residues re-searched for truncated hits */

  CM_PLI_ACCT *pli_acct = &(A[pass_idx]);
  int     hlen, h;       /* header length, and counter for underlining it */
  /* <A> is pli->acct_cm (<hg> FALSE) or pli->acct_hg (<hg> TRUE). In glocal
   * HMM only mode (<hg>) the passes are the CM pipeline's but F1-F3 use the
   * HMM only settings, F4/F5 have their own thresholds, there is no F5 bias
   * filter, and no CM stages.
   */
  uint64_t nmodels   = hg ? pli->nmodels_hmmonly_glocal : pli->nmodels;
  uint64_t nnodes    = hg ? pli->nnodes_hmmonly_glocal  : pli->nnodes;
  char    *hg_reason = (! hg) ? "" : 
    (pli->do_hmmonly_always ? (pli->do_glocal_cm_always ? " (--hmmonly -g used)" : " (--hmmonly used, for --glist models)") :
                              (pli->do_glocal_cm_always ? " (run for model(s) with zero basepairs, -g used)" : " (run for --glist model(s) with zero basepairs)"));
  int    s_do_msv     = hg ? TRUE                    : pli->do_msv;
  int    s_do_msvbias = hg ? pli->do_bias_hmmonly    : pli->do_msvbias;
  int    s_do_vit     = hg ? (! pli->do_max_hmmonly) : pli->do_vit;
  int    s_do_vitbias = hg ? FALSE                   : pli->do_vitbias;
  int    s_do_fwd     = hg ? (! pli->do_max_hmmonly) : pli->do_fwd;
  int    s_do_fwdbias = hg ? FALSE                   : pli->do_fwdbias;
  int    s_do_gfwdbias= hg ? pli->do_bias_hmmonly    : pli->do_gfwdbias;
  int    s_do_edefbias= hg ? FALSE                   : pli->do_edefbias;
  int    s_do_fcyk    = hg ? FALSE                   : pli->do_fcyk;
  double s_F1         = hg ? pli->F1_hmmonly         : pli->F1;
  double s_F1b        = hg ? pli->F1_hmmonly         : pli->F1b;
  double s_F2         = hg ? pli->F2_hmmonly         : pli->F2;
  double s_F3         = hg ? pli->F3_hmmonly         : pli->F3;
  double s_F4         = hg ? pli->F4_hmmonly         : pli->F4;
  double s_F4b        = hg ? pli->F4b_hmmonly        : pli->F4b;
  double s_F5         = hg ? pli->F5_hmmonly         : pli->F5;

  /* first, determine number of residues searched, and num res re-searched for truncated hits */
  nres_searched = pli_acct->nres_top + pli_acct->nres_bot;
  switch(pass_idx) {
  case PLI_PASS_CM_SUMMED: 
    nres_researched = (pli_acct->nres_top + A->nres_bot) - (A[PLI_PASS_STD_ANY].nres_top + A[PLI_PASS_STD_ANY].nres_bot);
    break;
  case PLI_PASS_STD_ANY:
    nres_researched = 0;
    break;
  case PLI_PASS_5P_ONLY_FORCE:
  case PLI_PASS_3P_ONLY_FORCE:
  case PLI_PASS_5P_AND_3P_FORCE:
  case PLI_PASS_5P_AND_3P_ANY: 
    nres_researched = pli_acct->nres_top + pli_acct->nres_bot;
    break;
  default: 
    nres_researched = 0;
    break; 
  }

  if(pli->be_verbose) { 
    hlen = fprintf(ofp, "Internal %s pipeline statistics summary: %s%s\n", hg ? "glocal HMM-only" : "CM", pli_describe_pass(pass_idx), hg_reason);
  }
  else { 
    hlen = fprintf(ofp, "Internal %s pipeline statistics summary:%s\n", hg ? "glocal HMM-only" : "CM", hg_reason);
  }
  if(hg) { for(h = 0; h < hlen-1; h++) fputc('-', ofp); fputc('\n', ofp); } /* underline the whole header, as for local HMM only mode */
  else   fprintf(ofp, "----------------------------------------\n");
  if (pli->mode == CM_SEARCH_SEQS) {
    fprintf(ofp,   "Query model(s):                                    %15" PRId64 "  (%" PRId64 " consensus positions)\n",     
	    nmodels, nnodes);
    if(pass_idx == PLI_PASS_STD_ANY || pass_idx == PLI_PASS_CM_SUMMED) { 
      fprintf(ofp,   "Target sequences:                                  %15" PRId64 "  (%" PRId64 " residues searched)\n",  
	      pli->nseqs, nres_searched - nres_researched);
    }
    if(pass_idx != PLI_PASS_STD_ANY) { 
      if(pass_idx == PLI_PASS_5P_AND_3P_FORCE) { 
      /* special case, not all sequences get searched by this pass, 
       * since only seqs < maxW are searched in this pass (so no
       * sequence is chopped up into overlapping windows) npli
       * is equal to number of sequences searched (npli_top or
       * npli_bot).
       */
	fprintf(ofp,   "Target sequences re-searched for truncated hits:   %15" PRId64 "  (%" PRId64 " residues re-searched)\n",  
		(pli->do_trunc_ends) ? ESL_MAX(pli_acct->npli_top, pli_acct->npli_bot) : 0, 
		nres_researched);
      }
      else { 
        if(pli->do_trunc_only) { 
          fprintf(ofp,   "Target sequences searched for truncated hits:      %15" PRId64 "  (%" PRId64 " residues searched)\n",  
                  pli->nseqs, nres_researched);
        }
        else { 
          fprintf(ofp,   "Target sequences re-searched for truncated hits:   %15" PRId64 "  (%" PRId64 " residues re-searched)\n",  
                  (pli->do_trunc_ends || pli->do_trunc_any || pli->do_trunc_int || pli->do_trunc_5p_ends || pli->do_trunc_3p_ends) ? pli->nseqs : 0, 
                  nres_researched);
        }
      }
    }
  } else { /* SCAN mode */
    if(pass_idx == PLI_PASS_STD_ANY || pass_idx == PLI_PASS_CM_SUMMED) { 
      fprintf(ofp,   "Query sequence(s):                                 %15" PRId64 "  (%d residues searched)\n",  
	      pli->nseqs, (int) ((nres_searched - nres_researched) / nmodels));
    }
    if(pass_idx != PLI_PASS_STD_ANY) { 
      if(pass_idx == PLI_PASS_5P_AND_3P_FORCE) { 
      /* special case, not all sequences get searched by this pass, 
       * since only seqs < maxW are searched in this pass, if 
       * npli_top or npli_bot is greater than 0, then we searched
       * pli->nseqs (which is always 1) with at least 1 model
       * (we could also use pli->nres_researched > 0 as an 
       * indication of whether we searched with any models or not).
       */
	fprintf(ofp,   "Query sequences re-searched for truncated hits:    %15" PRId64 "  (%.1f residues re-searched, avg per model)\n",  
		(pli_acct->npli_top > 0 || pli_acct->npli_bot > 0) ? pli->nseqs : 0, 
		(pli_acct->npli_top > 0 || pli_acct->npli_bot > 0) ? (float) nres_researched / (float) (ESL_MAX(pli_acct->npli_top, pli_acct->npli_bot)) : 0.);
      }
      else { 
        if(pli->do_trunc_only) { 
          fprintf(ofp,   "Query sequences searched for truncated hits:      %15" PRId64 "  (%.1f residues searched, avg per model)\n", 
                  pli->nseqs, (float) nres_researched / (float) nmodels);
        }
        else { 
          fprintf(ofp,   "Query sequences re-searched for truncated hits:    %15" PRId64 "  (%.1f residues re-searched, avg per model)\n", 
                  (pli->do_trunc_ends || pli->do_trunc_any || pli->do_trunc_int || pli->do_trunc_5p_ends || pli->do_trunc_3p_ends) ? pli->nseqs : 0, 
                  (float) nres_researched / (float) nmodels);
        }
      }
    }
    if(pass_idx == PLI_PASS_5P_AND_3P_FORCE) { 
      /* special case, only print number of models with which
       * we actually searched. It won't necessarily be all models
       * because only models for which the sequence is < maxW will
       * be used. And don't print number of nodes - we don't 
       * keep track of that for this stage.
       */
      fprintf(ofp,   "Target model(s):                                   %15" PRId64 "\n", 
	      ESL_MAX(pli_acct->npli_top, pli_acct->npli_bot));
    }
    else { 
      fprintf(ofp,   "Target model(s):                                   %15" PRId64 "  (%" PRId64 " consensus positions)\n",     
	      nmodels, nnodes);
    }
  }

  if(s_do_msv) { 
    fprintf(ofp, "Windows   passing  local HMM SSV           filter: %15" PRId64 "  (%.4g); expected (%.4g)\n",
	    pli_acct->n_past_msv,
	    (nres_searched == 0) ? 0.0 : (double) pli_acct->pos_past_msv / nres_searched,
	    s_F1);
    nwin_fcyk = nwin_final = pli_acct->n_past_msv;
  }
  else { 
    fprintf(ofp, "Windows   passing  local HMM SSV           filter: %15s  (off)\n", "");
  }

  if(s_do_msvbias) { 
    fprintf(ofp, "Windows   passing  local HMM MSV      bias filter: %15" PRId64 "  (%.4g); expected (%.4g)\n",
	    pli_acct->n_past_msvbias,
	    (nres_searched == 0) ? 0.0 : (double) pli_acct->pos_past_msvbias / nres_searched,
	    s_F1b);
    nwin_fcyk = nwin_final = pli_acct->n_past_msvbias;
  }
  /* msv bias is off by default, so don't output anything if it's off */

  if(s_do_vit) { 
    fprintf(ofp, "Windows   passing  local HMM Viterbi       filter: %15" PRId64 "  (%.4g); expected (%.4g)\n",
	    pli_acct->n_past_vit,
	    (nres_searched == 0) ? 0.0 : (double) pli_acct->pos_past_vit / nres_searched,
	    s_F2);
    nwin_fcyk = nwin_final = pli_acct->n_past_vit;
  }
  else { 
    fprintf(ofp, "Windows   passing  local HMM Viterbi       filter: %15s  (off)\n", "");
  }

  if(s_do_vitbias) { 
    fprintf(ofp, "Windows   passing  local HMM Viterbi  bias filter: %15" PRId64 "  (%.4g); expected (%.4g)\n",
	    pli_acct->n_past_vitbias,
	    (nres_searched == 0) ? 0.0 : (double) pli_acct->pos_past_vitbias / nres_searched,
	    pli->F2b);
    nwin_fcyk = nwin_final = pli_acct->n_past_vitbias;
  }
  else { 
    fprintf(ofp, "Windows   passing  local HMM Viterbi  bias filter: %15s  (off)\n", "");
  }

  if(s_do_fwd) { 
    fprintf(ofp, "Windows   passing  local HMM Forward       filter: %15" PRId64 "  (%.4g); expected (%.4g)\n",
	    pli_acct->n_past_fwd,
	    (nres_searched == 0) ? 0.0 : (double) pli_acct->pos_past_fwd / nres_searched,
	    s_F3);
    nwin_fcyk = nwin_final = pli_acct->n_past_fwd;
  }
  else { 
    fprintf(ofp, "Windows   passing  local HMM Forward       filter: %15s  (off)\n", "");
  }

  if(s_do_fwdbias) { 
    fprintf(ofp, "Windows   passing  local HMM Forward  bias filter: %15" PRId64 "  (%.4g); expected (%.4g)\n",
	    pli_acct->n_past_fwdbias,
	    (nres_searched == 0) ? 0.0 : (double) pli_acct->pos_past_fwdbias / nres_searched,
	    pli->F3b);
    nwin_fcyk = nwin_final = pli_acct->n_past_fwdbias;
  }
  else { 
    fprintf(ofp, "Windows   passing  local HMM Forward  bias filter: %15s  (off)\n", "");
  }

  if(pli->do_gfwd) { 
    fprintf(ofp, "Windows   passing glocal HMM Forward       filter: %15" PRId64 "  (%.4g); expected (%.4g)\n",
	    pli_acct->n_past_gfwd,
	    (nres_searched == 0) ? 0.0 : (double) pli_acct->pos_past_gfwd / nres_searched,
	    s_F4);
    nwin_fcyk = nwin_final = pli_acct->n_past_gfwd;
  }
  else { 
    fprintf(ofp, "Windows   passing glocal HMM Forward       filter: %15s  (off)\n", "");
  }
  if(s_do_gfwdbias) { 
    fprintf(ofp, "Windows   passing glocal HMM Forward  bias filter: %15" PRId64 "  (%.4g); expected (%.4g)\n",
	    pli_acct->n_past_gfwdbias,
	    (nres_searched == 0) ? 0.0 : (double) pli_acct->pos_past_gfwdbias / nres_searched,
	    s_F4b);
    nwin_fcyk = nwin_final = pli_acct->n_past_gfwdbias;
  }
  else { 
    fprintf(ofp, "Windows   passing glocal HMM Forward  bias filter: %15s  (off)\n", "");
  }

  if(pli->do_edef) { 
    fprintf(ofp, "Envelopes passing glocal HMM envelope defn filter: %15" PRId64 "  (%.4g); expected (%.4g)\n",
	    pli_acct->n_past_edef,
	    (nres_searched == 0) ? 0.0 : (double) pli_acct->pos_past_edef / nres_searched,
	    s_F5);
    nwin_fcyk = nwin_final = pli_acct->n_past_edef;
  }
  else { 
    fprintf(ofp, "Envelopes passing glocal HMM envelope defn filter: %15s  (off)\n", "");
  }

  if(s_do_edefbias) { 
    fprintf(ofp, "Envelopes passing glocal HMM envelope bias filter: %15" PRId64 "  (%.4g); expected (%.4g)\n",
	    pli_acct->n_past_edefbias,
	    (nres_searched == 0) ? 0.0 : (double) pli_acct->pos_past_edefbias / nres_searched,
	    pli->F5b);
    nwin_fcyk = nwin_final = pli_acct->n_past_edefbias;
  }
  /* edef bias is off by default, so don't output anything if it's off */

  if(s_do_fcyk) { 
    fprintf(ofp, "Envelopes passing %6s CM  CYK           filter: %15" PRId64 "  (%.4g); expected (%.4g)\n",
	    (pli->do_glocal_cm_always || pli->do_glocal_cm_sometimes) ? ((pli->do_glocal_cm_always) ? "glocal" : "") : "local",
	    pli_acct->n_past_cyk,
	    (nres_searched == 0) ? 0.0 : (double) pli_acct->pos_past_cyk / nres_searched,
	    pli->F6);
    nwin_final = pli_acct->n_past_cyk;
  }
  else { 
    fprintf(ofp, "Envelopes passing %6s CM  CYK           filter: %15s  (off)\n", 
	    (pli->do_glocal_cm_always || pli->do_glocal_cm_sometimes) ? ((pli->do_glocal_cm_always) ? "glocal" : "") : "local",
	    "");
  }

  if(pass_idx == PLI_PASS_CM_SUMMED) { 
    if(pli->do_trunc_ends) { 
      n_output_trunc   = A[PLI_PASS_5P_ONLY_FORCE].n_output   + A[PLI_PASS_3P_ONLY_FORCE].n_output   + A[PLI_PASS_5P_AND_3P_FORCE].n_output;
      pos_output_trunc = A[PLI_PASS_5P_ONLY_FORCE].pos_output + A[PLI_PASS_3P_ONLY_FORCE].pos_output + A[PLI_PASS_5P_AND_3P_FORCE].pos_output;
    }
    else if(pli->do_trunc_any) { 
      n_output_trunc   = A[PLI_PASS_5P_ONLY_FORCE].n_output   + A[PLI_PASS_3P_ONLY_FORCE].n_output   + A[PLI_PASS_5P_AND_3P_FORCE].n_output    + A[PLI_PASS_5P_AND_3P_ANY].n_output;
      pos_output_trunc = A[PLI_PASS_5P_ONLY_FORCE].pos_output + A[PLI_PASS_3P_ONLY_FORCE].pos_output + A[PLI_PASS_5P_AND_3P_FORCE].pos_output  + A[PLI_PASS_5P_AND_3P_ANY].pos_output;
    }
    else if(pli->do_trunc_5p_ends) { 
      n_output_trunc   = A[PLI_PASS_5P_ONLY_FORCE].n_output;
      pos_output_trunc = A[PLI_PASS_5P_ONLY_FORCE].pos_output;
    }
    else if(pli->do_trunc_3p_ends) { 
      n_output_trunc   = A[PLI_PASS_3P_ONLY_FORCE].n_output;
      pos_output_trunc = A[PLI_PASS_3P_ONLY_FORCE].pos_output;
    }
    else if(pli->do_trunc_int || pli->do_trunc_only) { 
      n_output_trunc   = A[PLI_PASS_5P_AND_3P_ANY].n_output;
      pos_output_trunc = A[PLI_PASS_5P_AND_3P_ANY].pos_output;
    }
    else { /* no truncated hits were allowed */
      n_output_trunc   = 0;
      pos_output_trunc = 0;
    }
    fprintf(ofp, "Total %s hits reported:                           %s%15d  (%.4g); includes %d truncated hit(s)\n", hg ? "HMM" : "CM", hg ? "" : " ",
	    (int) pli_acct->n_output,
	    (nres_searched == 0) ? 0.0 : (double) (pli_acct->pos_output + pos_output_trunc) / nres_searched, 
	    (int) n_output_trunc);
  }
  else { 
    fprintf(ofp, "Total %37s        %15d  (%.4g)\n",
	    (pli->be_verbose) ? pli_describe_hits_for_pass(pass_idx) : "",
	    (int) pli_acct->n_output,
	    (nres_searched == 0) ? 0.0 : (double) pli_acct->pos_output / nres_searched);
  }


  if(pli->be_verbose) { 
     fprintf(ofp, "\n");
     fprintf(ofp, "Windows split after passing gFwd, failing its bias filter: %7" PRId64 "  (%" PRId64 " pieces)\n",
	     pli_acct->n_f4bsplit, pli_acct->n_f4bsplit_pieces);
     if(nwin_fcyk > 0) { 
       fprintf(ofp, "%-6s filter stage scan matrix overflows:         %15" PRId64 "  (%.4g)\n", 
	       "CYK", 
	       pli_acct->n_overflow_fcyk,
	       (double) pli_acct->n_overflow_fcyk / (double) nwin_fcyk);
     }
     else { 
       fprintf(ofp, "%-6s filter stage scan matrix overflows:         %15d  (%.4g)\n", 
	       "CYK", 
	       0, 0.);
     }
     if(nwin_final > 0) { 
       fprintf(ofp, "%-6s final  stage scan matrix overflows:         %15" PRId64 "  (%.4g)\n", 
	       (pli->final_cm_search_opts & CM_SEARCH_INSIDE) ? "Inside" : "CYK",
	       pli_acct->n_overflow_final,
	       (double) pli_acct->n_overflow_final / (double) nwin_final);
     }
     else { 
       fprintf(ofp, "%-6s final  stage scan matrix overflows:         %15d  (%.4g)\n", 
	       (pli->final_cm_search_opts & CM_SEARCH_INSIDE) ? "Inside" : "CYK",
	       0, 0.);
     }
  }

  return eslOK;
}

/* Function:  pli_hmmonly_pass_statistics()
 * Synopsis:  Final stats output for HMM only pass of a pipeline.
 * Incept:    EPN, Fri Sep 24 16:48:06 2010 
 *            SRE, Tue Dec  9 10:19:45 2008 [Janelia] (p7_pli_Statistics())
 *
 * Purpose:   Print a standardized report of the internal statistics of
 *            a finished processing pipeline <pli> for HMM only passes
 *            to stream <ofp>.
 *
 * Returns:   <eslOK> on success.
 */
int
pli_hmmonly_pass_statistics(FILE *ofp, CM_PIPELINE *pli)
{
  CM_PLI_ACCT *pli_acct = &(pli->acct_cm[PLI_PASS_HMM_ONLY_ANY]);
  int match_cm_spacing = (pli->nmodels > 0 || pli->nmodels_hmmonly_glocal > 0) ? TRUE : FALSE;
  int64_t nres_searched = pli_acct->nres_top + pli_acct->nres_bot;

  if(pli->do_hmmonly_always) { 
    fprintf(ofp, "Internal HMM-only pipeline statistics summary: (--hmmonly used)\n");
    fprintf(ofp, "---------------------------------------------------------------\n");
  }
  else { 
    fprintf(ofp, "Internal HMM-only pipeline statistics summary: (run for model(s) with zero basepairs)\n");
    fprintf(ofp, "--------------------------------------------------------------------------------------\n");
  }

  if (pli->mode == CM_SEARCH_SEQS) {
    fprintf(ofp,   "Query model(s):                            %s%15" PRId64 "  (%" PRId64 " consensus positions)\n",     
	    match_cm_spacing ? "       "  : "",
	    pli->nmodels_hmmonly, pli->nnodes_hmmonly);
    fprintf(ofp,   "Target sequences:                          %s%15" PRId64 "  (%" PRId64 " residues searched)\n",  
	    match_cm_spacing ? "        "  : "",
	    pli->nseqs, nres_searched);
  } else { /* SCAN MODE */
    fprintf(ofp,   "Query sequence(s):                         %s%15" PRId64 "  (%d residues searched)\n",  
	    match_cm_spacing ? "        "  : "",
	    pli->nseqs,   (int) (nres_searched / pli->nmodels_hmmonly));
    fprintf(ofp,   "Target model(s):                           %s%15" PRId64 "  (%" PRId64 " consensus positions)\n",     
	    match_cm_spacing ? "        "  : "",
	    pli->nmodels_hmmonly, pli->nnodes_hmmonly);
  }

  fprintf(ofp, "Windows %spassing %slocal HMM SSV      %sfilter: %15" PRId64 "  (%.4g); expected (%.4g)\n",
	  match_cm_spacing ? "  "     : "",
	  match_cm_spacing ? " "      : "",
	  match_cm_spacing ? "     "  : "",
	  pli_acct->n_past_msv,
	  (nres_searched == 0) ? 0.0 : (double) pli_acct->pos_past_msv / nres_searched,
	  pli->F1_hmmonly);

  if(pli->do_bias_hmmonly) { 
    fprintf(ofp, "Windows %spassing %slocal HMM MSV %sbias filter: %15" PRId64 "  (%.4g); expected (%.4g)\n",
	    match_cm_spacing ? "  "      : "",
	    match_cm_spacing ? " "       : "",
	    match_cm_spacing ? "     "   : "",
	    pli_acct->n_past_msvbias,
	    (nres_searched == 0) ? 0.0 : (double) pli_acct->pos_past_msvbias / nres_searched,
	    pli->F1_hmmonly);
  }
  else { /* msv bias is off by default, so don't output anything if it's off */
    fprintf(ofp, "Windows %spassing %slocal HMM MSV %sbias filter: %15s  (off)\n", 
	    match_cm_spacing ? "  "      : "",
	    match_cm_spacing ? " "       : "",
	    match_cm_spacing ? "     "   : "",
	    "");
  }

  if(! pli->do_max_hmmonly) { 
    fprintf(ofp, "Windows %spassing %slocal HMM Viterbi  %sfilter: %15" PRId64 "  (%.4g); expected (%.4g)\n",
	    match_cm_spacing ? "  "     : "",
	    match_cm_spacing ? " "      : "",
	    match_cm_spacing ? "     "  : "",
	    pli_acct->n_past_vit,
	    (nres_searched == 0) ? 0.0 : (double) pli_acct->pos_past_vit / nres_searched,
	    pli->F2_hmmonly);
  }
  else { 
    fprintf(ofp, "Windows %spassing %slocal HMM Viterbi  %sfilter: %15s  (off)\n", 
	    match_cm_spacing ? "  "     : "",
	    match_cm_spacing ? " "      : "",
	    match_cm_spacing ? "     "  : "",
	    "");
  }

  if(! pli->do_max_hmmonly) { 
    fprintf(ofp, "Windows %spassing %slocal HMM Forward  %sfilter: %15" PRId64 "  (%.4g); expected (%.4g)\n",
	    match_cm_spacing ? "  "     : "",
	    match_cm_spacing ? " "      : "",
	    match_cm_spacing ? "     "  : "",
	    pli_acct->n_past_fwd,
	    (nres_searched == 0) ? 0.0 : (double) pli_acct->pos_past_fwd / nres_searched,
	    pli->F3_hmmonly);
  }
  else { 
    fprintf(ofp, "Windows %spassing %slocal HMM Forward  %sfilter: %15s  (off)\n", 
	    match_cm_spacing ? "  "     : "",
	    match_cm_spacing ? " "      : "",
	    match_cm_spacing ? "     "  : "",
	    "");
  }

  fprintf(ofp, "Total HMM hits reported:                   %s%15d  (%.4g)\n",
	  match_cm_spacing ? "        "  : "",
	  (int) pli_acct->n_output,
	  (nres_searched == 0) ? 0.0 : (double) pli_acct->pos_output / nres_searched);

  return eslOK;
}

/* Function:  pli_sum_statistics()
 * Synopsis:  Sum up pipeline statistics for all CM passes of a pipeline.
 * Incept:    EPN, Thu Feb 23 11:00:39 2012
 *
 * Purpose:   Sum stats for all relevant passes in a pipeline
 *            and store them in pli->acct[PLI_PASS_CM_SUMMED].
 *
 * Returns:   <eslOK> on success.
 */
int
pli_sum_statistics(CM_PIPELINE *pli, CM_PLI_ACCT *A)
{
  int p; /* counter over passes */

  /* first zero out A[PLI_PASS_CM_SUMMED] */
  cm_pli_ZeroAccounting(&(A[PLI_PASS_CM_SUMMED]));

  /* now tally up counts for all passes we performed, we use
   * A[p].nres_top > 0 or A[p].nres_bot as indicator
   * pass was performed for at least one model.
   */
  for(p = 1; p < NPLI_PASSES; p++) { 
    if(p == PLI_PASS_HMM_ONLY_ANY) continue; /* skip HMM only stage */
    if(A[p].nres_top > 0 || A[p].nres_bot > 0) { 
      A[PLI_PASS_CM_SUMMED].npli_top          += A[p].npli_top;
      A[PLI_PASS_CM_SUMMED].npli_bot          += A[p].npli_bot;
      A[PLI_PASS_CM_SUMMED].nres_top          += A[p].nres_top;
      A[PLI_PASS_CM_SUMMED].nres_bot          += A[p].nres_bot;
      A[PLI_PASS_CM_SUMMED].n_past_msv        += A[p].n_past_msv;
      A[PLI_PASS_CM_SUMMED].n_past_vit        += A[p].n_past_vit;
      A[PLI_PASS_CM_SUMMED].n_past_fwd        += A[p].n_past_fwd;
      A[PLI_PASS_CM_SUMMED].n_past_gfwd       += A[p].n_past_gfwd;
      A[PLI_PASS_CM_SUMMED].n_past_edef       += A[p].n_past_edef;
      A[PLI_PASS_CM_SUMMED].n_past_cyk        += A[p].n_past_cyk;
      A[PLI_PASS_CM_SUMMED].n_past_ins        += A[p].n_past_ins;
      A[PLI_PASS_CM_SUMMED].n_output          += A[p].n_output;
      A[PLI_PASS_CM_SUMMED].n_past_msvbias    += A[p].n_past_msvbias;
      A[PLI_PASS_CM_SUMMED].n_past_vitbias    += A[p].n_past_vitbias;
      A[PLI_PASS_CM_SUMMED].n_past_fwdbias    += A[p].n_past_fwdbias;
      A[PLI_PASS_CM_SUMMED].n_past_gfwdbias   += A[p].n_past_gfwdbias;
      A[PLI_PASS_CM_SUMMED].n_past_edefbias   += A[p].n_past_edefbias;
      A[PLI_PASS_CM_SUMMED].pos_past_msv      += A[p].pos_past_msv;
      A[PLI_PASS_CM_SUMMED].pos_past_vit      += A[p].pos_past_vit;
      A[PLI_PASS_CM_SUMMED].pos_past_fwd      += A[p].pos_past_fwd;
      A[PLI_PASS_CM_SUMMED].pos_past_gfwd     += A[p].pos_past_gfwd;
      A[PLI_PASS_CM_SUMMED].pos_past_edef     += A[p].pos_past_edef;
      A[PLI_PASS_CM_SUMMED].pos_past_cyk      += A[p].pos_past_cyk;
      A[PLI_PASS_CM_SUMMED].pos_past_ins      += A[p].pos_past_ins;
      A[PLI_PASS_CM_SUMMED].pos_output        += A[p].pos_output;
      A[PLI_PASS_CM_SUMMED].pos_past_msvbias  += A[p].pos_past_msvbias;
      A[PLI_PASS_CM_SUMMED].pos_past_vitbias  += A[p].pos_past_vitbias;
      A[PLI_PASS_CM_SUMMED].pos_past_fwdbias  += A[p].pos_past_fwdbias;
      A[PLI_PASS_CM_SUMMED].pos_past_gfwdbias += A[p].pos_past_gfwdbias;
      A[PLI_PASS_CM_SUMMED].pos_past_edefbias += A[p].pos_past_edefbias;
      
      A[PLI_PASS_CM_SUMMED].n_overflow_fcyk   += A[p].n_overflow_fcyk;
      A[PLI_PASS_CM_SUMMED].n_f4bsplit        += A[p].n_f4bsplit;
      A[PLI_PASS_CM_SUMMED].n_f4bsplit_pieces += A[p].n_f4bsplit_pieces;
      A[PLI_PASS_CM_SUMMED].n_overflow_final  += A[p].n_overflow_final;
      A[PLI_PASS_CM_SUMMED].n_aln_hb          += A[p].n_aln_hb;
      A[PLI_PASS_CM_SUMMED].n_aln_dccyk       += A[p].n_aln_dccyk;
    }
  }
  return eslOK;
}

/* Function:  cm_pli_ZeroAccounting()
 * Synopsis:  Zero a set of pipeline accounting statistics.
 * Incept:    EPN, Mon Nov 28 18:40:00 2011
 *
 * Returns:   <eslOK> on success.
 */
int
cm_pli_ZeroAccounting(CM_PLI_ACCT *pli_acct)
{
  pli_acct->npli_top          = 0;
  pli_acct->npli_bot          = 0;
  pli_acct->nres_top          = 0;
  pli_acct->nres_bot          = 0;
  pli_acct->n_past_msv        = 0;
  pli_acct->n_past_vit        = 0;
  pli_acct->n_past_fwd        = 0;
  pli_acct->n_past_gfwd       = 0;
  pli_acct->n_past_edef       = 0;
  pli_acct->n_past_cyk        = 0;
  pli_acct->n_past_ins        = 0;
  pli_acct->n_output          = 0;
  pli_acct->n_past_msvbias    = 0;
  pli_acct->n_past_vitbias    = 0;
  pli_acct->n_past_fwdbias    = 0;
  pli_acct->n_past_gfwdbias   = 0;
  pli_acct->n_past_edefbias   = 0;
  pli_acct->pos_past_msv      = 0;
  pli_acct->pos_past_vit      = 0;
  pli_acct->pos_past_fwd      = 0;
  pli_acct->pos_past_gfwd     = 0;
  pli_acct->pos_past_edef     = 0;
  pli_acct->pos_past_cyk      = 0;
  pli_acct->pos_past_ins      = 0;      
  pli_acct->pos_output        = 0;
  pli_acct->pos_past_msvbias  = 0;
  pli_acct->pos_past_vitbias  = 0;
  pli_acct->pos_past_fwdbias  = 0;
  pli_acct->pos_past_gfwdbias = 0;
  pli_acct->pos_past_edefbias = 0;
  
  pli_acct->n_overflow_fcyk   = 0;
  pli_acct->n_f4bsplit        = 0;
  pli_acct->n_f4bsplit_pieces = 0;
  pli_acct->n_overflow_final  = 0;
  pli_acct->n_aln_hb          = 0;
  pli_acct->n_aln_dccyk       = 0;

  return eslOK;
}

/* Function:  cm_pli_PassEnforcesFirstRes()
 * Date:      EPN, Thu Feb 16 07:42:59 2012
 *
 * Purpose:   Return TRUE if the pipeline pass indicated by
 *            <pass_idx> forces the inclusion of i0 (first
 *            residue in the sequence) in any valid 
 *            parsetree/alignment. Else returns FALSE.
 * 
 * Args:      pass_idx - a pipeline pass index:
 *                       PLI_PASS_CM_SUMMED | PLI_PASS_STD_ANY | PLI_PASS_5P_ONLY_FORCE |
 *                       PLI_PASS_3P_ONLY_FORCE | PLI_PASS_5P_AND_3P_FORCE | PLI_PASS_HMM_ONLY_ANY
 *
 * Returns:   TRUE if i0 inclusion is forced, FALSE if not
 */
int
cm_pli_PassEnforcesFirstRes(int pass_idx) 
{
  switch (pass_idx) {
  case PLI_PASS_STD_ANY:         return FALSE; break;
  case PLI_PASS_5P_ONLY_FORCE:   return TRUE;  break;
  case PLI_PASS_3P_ONLY_FORCE:   return FALSE; break;
  case PLI_PASS_5P_AND_3P_FORCE: return TRUE;  break;
  case PLI_PASS_5P_AND_3P_ANY:   return FALSE; break;
  case PLI_PASS_HMM_ONLY_ANY:    return FALSE; break;
  default:                       return FALSE; break;
  }
  return FALSE;
}

/* Function:  cm_pli_PassEnforcesFinalRes()
 * Date:      EPN, Thu Feb 16 07:46:10 2012
 *
 * Purpose:   Return TRUE if the pipeline pass indicated by
 *            <pass_idx> forces the inclusion of j0 (final
 *            residue in the sequence) in any valid 
 *            parsetree/alignment. Else returns FALSE.
 * 
 * Args:      pass_idx - a pipeline pass index
 *                       PLI_PASS_CM_SUMMED | PLI_PASS_STD_ANY | PLI_PASS_5P_ONLY_FORCE |
 *                       PLI_PASS_3P_ONLY_FORCE | PLI_PASS_5P_AND_3P_FORCE | PLI_PASS_HMM_ONLY_ANY
 *
 * Returns:   TRUE if j0 inclusion is forced, FALSE if not
 */
int
cm_pli_PassEnforcesFinalRes(int pass_idx) 
{
  switch (pass_idx) {
  case PLI_PASS_STD_ANY:         return FALSE; break;
  case PLI_PASS_5P_ONLY_FORCE:   return FALSE; break;
  case PLI_PASS_3P_ONLY_FORCE:   return TRUE;  break;
  case PLI_PASS_5P_AND_3P_FORCE: return TRUE;  break;
  case PLI_PASS_5P_AND_3P_ANY:   return FALSE; break;
  case PLI_PASS_HMM_ONLY_ANY:    return FALSE; break;
  default:                       return FALSE; break;
  }
  return FALSE;
}

/* Function:  cm_pli_PassAllowsTruncation()
 * Date:      EPN, Wed Mar 14 13:53:30 2012
 *
 * Purpose:   Return TRUE if the pipeline pass indicated by <pass_idx>
 *            allows some type of truncated alignment, else return
 *            FALSE.  In other words, if we can safely call a standard
 *            (non-truncated) DP alignment/search function for this
 *            pass then return FALSE, else return TRUE.
 * 
 * Args:      pass_idx - a pipeline pass index
 *                       PLI_PASS_CM_SUMMED | PLI_PASS_STD_ANY | PLI_PASS_5P_ONLY_FORCE |
 *                       PLI_PASS_3P_ONLY_FORCE | PLI_PASS_5P_AND_3P_FORCE | PLI_PASS_HMM_ONLY_ANY
 *
 * Returns:   TRUE if j0 inclusion is forced, FALSE if not
 */
int
cm_pli_PassAllowsTruncation(int pass_idx) 
{
  switch (pass_idx) {
  case PLI_PASS_STD_ANY:         return FALSE; break;
  case PLI_PASS_5P_ONLY_FORCE:   return TRUE;  break;
  case PLI_PASS_3P_ONLY_FORCE:   return TRUE;  break;
  case PLI_PASS_5P_AND_3P_FORCE: return TRUE;  break;
  case PLI_PASS_5P_AND_3P_ANY:   return TRUE;  break;
  case PLI_PASS_HMM_ONLY_ANY:    return FALSE; break;
  default:                       return FALSE; break;
  }
  return FALSE;
}

/* Function:  cm_pli_AdjustNresForOverlaps()
 * Incept:    EPN, Wed Nov 19 09:20:17 2014
 *
 * Purpose:  Update <nres_top> or <nres_bot> values in a CM_PIPELINE 
 *           <pli> to account for overlapping windows from previous pipeline
 *           passes. Only certain passes are affected, all others can
 *           never search overlaps. If <in_rc> is TRUE we adjust <nres_bot>,
 *           else we adjust <nres_top>.
 *
 * Returns: void.
 */
void
cm_pli_AdjustNresForOverlaps(CM_PIPELINE *pli, int64_t noverlap, int in_rc)
{ 
  if(in_rc) { 
    if(! pli->do_hmmonly_cur)                                        pli->acct[PLI_PASS_STD_ANY].nres_bot       -= noverlap;
    else                                                             pli->acct[PLI_PASS_HMM_ONLY_ANY].nres_bot  -= noverlap;
    if(pli->do_trunc_any || pli->do_trunc_int || pli->do_trunc_only) pli->acct[PLI_PASS_5P_AND_3P_ANY].nres_bot -= noverlap;
  }
  else { 
    if(! pli->do_hmmonly_cur)                                        pli->acct[PLI_PASS_STD_ANY].nres_top       -= noverlap;
    else                                                             pli->acct[PLI_PASS_HMM_ONLY_ANY].nres_top  -= noverlap;
    if(pli->do_trunc_any || pli->do_trunc_int || pli->do_trunc_only) pli->acct[PLI_PASS_5P_AND_3P_ANY].nres_top -= noverlap;
  }
  return;
}

/*------------------- end, pipeline API -------------------------*/
 

/*****************************************************************
 * 3. Non-API filter stage search and other functions
 *****************************************************************/


/* Function:  pli_p7_filter() is below; pli_build_nodepad() was removed
 * (it handled --p7bppad, --p7bmisc, --p7bmidiff which are superseded
 * by --p7nodepad-file from p7bandsim).
 */

#if 0 /* pli_build_nodepad REMOVED — superseded by p7bandsim per-state pads */
/* Function:  pli_build_nodepad()
 * Incept:    EPN, Fri Apr  4 2026
 *
 * Purpose:   Build the per-node pad array pli->p7_cm_nodepad[0..M].
 *
 *            Three modes:
 *            1. --p7bppad: binary pair/singlet. MATP nodes get p7band_ppad,
 *               all others get p7band_pad.
 *            2. --p7bmisc: MI-scaled. For each node k,
 *               nodepad[k] = p7band_pad + (int)(scale * MI[k])
 *               MI is nonzero only at MATP_MP states.
 *            3. --p7bmidiff: MI diffusion. MI originates at MATP nodes and
 *               diffuses outward through the CM tree, decaying by
 *               p7band_midecay bits per singlet node. Traverses CM nodes
 *               from leaves to root (inside-out), accumulating diffused MI,
 *               then maps to HMM nodes.
 *
 *            Uses cm->cp9map to map HMM nodes to CM nodes/states.
 */
static int
pli_build_nodepad(CM_PIPELINE *pli, CM_t *cm)
{
  int    status;
  int    k, v, nd;
  int    M = cm->cp9map->hmm_M;
  float *mi = NULL;
  float *node_mi_left  = NULL;  /* diffused MI at left  position of each CM node */
  float *node_mi_right = NULL;  /* diffused MI at right position of each CM node */

  if(pli->p7_cm_nodepad != NULL) { free(pli->p7_cm_nodepad); pli->p7_cm_nodepad = NULL; }
  ESL_ALLOC(pli->p7_cm_nodepad, sizeof(int) * (M+1));

  if(pli->p7band_midiff > 0.) {
    /* MI diffusion mode.
     * Pass 1: compute per-state MI (nonzero only at MATP_MP states).
     * Pass 2: traverse CM nodes from leaves to root (nd = nodes-1 down to 0).
     *         At each node, set node_mi_left/right from:
     *           - the node's own MI (MATP nodes)
     *           - inherited MI from child, decayed by p7band_midecay per singlet
     *         Child MI flows upward: a MATP child's MI propagates to its parent,
     *         decaying through any MATL/MATR nodes in between.
     * Pass 3: map node_mi_left/right to HMM nodes via cp9map.
     */
    float scale = pli->p7band_midiff;
    float decay = pli->p7band_midecay;

    if((status = cm_MutualInformationPerNode(cm, &mi)) != eslOK) goto ERROR;
    ESL_ALLOC(node_mi_left,  sizeof(float) * cm->nodes);
    ESL_ALLOC(node_mi_right, sizeof(float) * cm->nodes);
    esl_vec_FSet(node_mi_left,  cm->nodes, 0.);
    esl_vec_FSet(node_mi_right, cm->nodes, 0.);

    /* Traverse inside-out (leaves to root).
     * For each node, we look at its child node(s) to inherit their
     * accumulated MI. CM nodes are ordered so children have higher indices
     * than parents, so traversing from nodes-1 down to 0 processes children
     * before parents.
     *
     * We track a "running MI" that flows from child to parent along the
     * left and right consensus position chains separately.
     * - At END_nd: running MI = 0 (leaf)
     * - At MATP_nd: running MI += MI of this pair (for both left and right)
     * - At MATL_nd: left running MI decays by <decay>, right passes through
     * - At MATR_nd: right running MI decays by <decay>, left passes through
     * - At BIF_nd: take max of left/right child running MI values
     * - At BEGL_nd/BEGR_nd: pass through
     * - At ROOT_nd: pass through (will be mapped to HMM node 0)
     *
     * Since the CM tree can branch (BIF nodes), we need to track running MI
     * per subtree. We use node_mi_left/right arrays: at each node, store
     * the diffused MI that should apply to that node's consensus positions.
     *
     * Simple approach: for the main (non-BIF) linear chain within each
     * subtree, propagate running_mi from high node indices to low:
     */
    float running_mi_left  = 0.;
    float running_mi_right = 0.;

    for(nd = cm->nodes - 1; nd >= 0; nd--) {
      switch(cm->ndtype[nd]) {
      case END_nd:
	running_mi_left  = 0.;
	running_mi_right = 0.;
	break;

      case MATP_nd:
	{ /* Get MI from the MATP_MP state (first state of this node) */
	  int mp_v = cm->nodemap[nd];
	  float this_mi = (mp_v >= 0 && mp_v < cm->M) ? mi[mp_v] : 0.;
	  running_mi_left  += this_mi;
	  running_mi_right += this_mi;
	  node_mi_left[nd]  = running_mi_left;
	  node_mi_right[nd] = running_mi_right;
	}
	break;

      case MATL_nd:
	running_mi_left = ESL_MAX(0., running_mi_left - decay);
	node_mi_left[nd]  = running_mi_left;
	node_mi_right[nd] = 0.; /* MATL has no right consensus position */
	break;

      case MATR_nd:
	running_mi_right = ESL_MAX(0., running_mi_right - decay);
	node_mi_left[nd]  = 0.; /* MATR has no left consensus position */
	node_mi_right[nd] = running_mi_right;
	break;

      case BIF_nd:
	/* BIF node splits into BEGL (left subtree) and BEGR (right subtree).
	 * The running MI from the child (which was the subtree just processed)
	 * is already in running_mi. For BIF, just pass it through.
	 * (In practice, BIF nodes don't have consensus positions.) */
	node_mi_left[nd]  = running_mi_left;
	node_mi_right[nd] = running_mi_right;
	break;

      case BEGL_nd:
      case BEGR_nd:
	/* Pass through — these bracket subtrees at BIF nodes */
	node_mi_left[nd]  = running_mi_left;
	node_mi_right[nd] = running_mi_right;
	break;

      case ROOT_nd:
	node_mi_left[nd]  = running_mi_left;
	node_mi_right[nd] = running_mi_right;
	break;

      default:
	node_mi_left[nd]  = 0.;
	node_mi_right[nd] = 0.;
	break;
      }
    }

    /* Map to HMM nodes. Each HMM node k maps to a CM node via pos2nd[k].
     * For MATP nodes, the left HMM position uses node_mi_left and the
     * right HMM position uses node_mi_right. nd2lpos[nd] and nd2rpos[nd]
     * give the consensus positions (= HMM node indices). */
    pli->p7_cm_nodepad[0] = pli->p7band_pad;
    for(k = 1; k <= M; k++) {
      nd = cm->cp9map->pos2nd[k];
      float k_mi = 0.;
      if(cm->ndtype[nd] == MATP_nd) {
	/* Is k the left or right position of this MATP? */
	if(cm->cp9map->nd2lpos[nd] == k)
	  k_mi = node_mi_left[nd];
	else if(cm->cp9map->nd2rpos[nd] == k)
	  k_mi = node_mi_right[nd];
      }
      else if(cm->ndtype[nd] == MATL_nd) {
	k_mi = node_mi_left[nd];
      }
      else if(cm->ndtype[nd] == MATR_nd) {
	k_mi = node_mi_right[nd];
      }
      pli->p7_cm_nodepad[k] = pli->p7band_pad + (int)(scale * k_mi);
    }

    free(mi);             mi = NULL;
    free(node_mi_left);   node_mi_left = NULL;
    free(node_mi_right);  node_mi_right = NULL;
  }
  else if(pli->p7band_miscale > 0.) {
    /* MI-scaled mode (no diffusion) */
    if((status = cm_MutualInformationPerNode(cm, &mi)) != eslOK) goto ERROR;

    pli->p7_cm_nodepad[0] = pli->p7band_pad;
    for(k = 1; k <= M; k++) {
      float node_mi_val = 0.;
      v = cm->cp9map->hns2cs[k][0][0];
      if(v >= 0 && v < cm->M && cm->stid[v] == MATP_MP) {
	node_mi_val = mi[v];
      }
      else {
	nd = cm->cp9map->pos2nd[k];
	if(cm->ndtype[nd] == MATP_nd) {
	  int mp_v = cm->nodemap[nd];
	  if(mp_v >= 0 && mp_v < cm->M) node_mi_val = mi[mp_v];
	}
      }
      pli->p7_cm_nodepad[k] = pli->p7band_pad + (int)(pli->p7band_miscale * node_mi_val);
    }
    free(mi); mi = NULL;
  }
  else {
    /* Binary pair/singlet mode (--p7bppad) */
    pli->p7_cm_nodepad[0] = pli->p7band_pad;
    for(k = 1; k <= M; k++) {
      nd = cm->cp9map->pos2nd[k];
      if(cm->ndtype[nd] == MATP_nd)
	pli->p7_cm_nodepad[k] = pli->p7band_ppad;
      else
	pli->p7_cm_nodepad[k] = pli->p7band_pad;
    }
  }
  return eslOK;

 ERROR:
  if(mi)             free(mi);
  if(node_mi_left)   free(node_mi_left);
  if(node_mi_right)  free(node_mi_right);
  return status;
}
#endif /* pli_build_nodepad REMOVED */


/* Function:  pli_p7_filter()
 * Synopsis:  The accelerated p7 comparison pipeline: MSV through Forward filter.
 * Incept:    EPN, Wed Nov 24 13:07:02 2010
 *            TJW, Fri Feb 26 10:17:53 2018 [Janelia] (p7_Pipeline_Longtargets())
 *
 * Purpose:   Run the accelerated pipeline to compare profile <om>
 *            against sequence <sq>. Some combination of the MSV,
 *            Viterbi and Forward algorithms are used, based on 
*             option flags set in <pli>. 
 *
 *            In a normal pipeline run, this function call is the
 *            first search function used and should be followed by a
 *            call to pli_p7_env_def().
 *
 * Returns:   <eslOK> on success. For the <ret_nwin> windows that
 *            survive all filters, the start and end positions of the
 *            windows are stored and returned in <ret_ws> and
 *            <ret_we> respectively.
 *
 *            <eslEINVAL> if (in a scan pipeline) we're supposed to
 *            set GA/TC/NC bit score thresholds but the model doesn't
 *            have any.
 *
 *            <eslERANGE> on numerical overflow errors in the
 *            optimized vector implementations; particularly in
 *            posterior decoding. I don't believe this is possible for
 *            multihit local models, but I'm set up to catch it
 *            anyway. We may emit a warning to the user, but cleanly
 *            skip the problematic sequence and continue.
 *
 * Throws:    <eslEMEM> on allocation failure.
 *
 * Xref:      J4/25.
 */
int
pli_p7_filter(CM_PIPELINE *pli, P7_OPROFILE *om, P7_BG *bg, float *p7_evparam, P7_SCOREDATA *msvdata, const ESL_SQ *sq, int64_t **ret_ws, int64_t **ret_we, float **ret_wb, int **ret_wnmerged, int *ret_nwin)
{
  int               status;
  float             mfsc, vfsc, fwdsc; /* filter scores          */
  float             filtersc;          /* HMM null filter score  */
  int               have_filtersc;     /* TRUE if filtersc has been calc'ed for current window */
  float             nullsc;            /* null model score */
  float             wsc;               /* the corrected bit score for a window */
  double            P;                 /* P-value of a hit */
  int               i, i2;             /* counters */
  int               wlen;              /* length of current window */
  void             *p;                 /* for ESL_RALLOC */
  int              *useme = NULL;      /* used when merging overlapping windows */
  int               overlap;           /* number of overlapping positions b/t 2 adjacent windows */
  int             **survAA = NULL;     /* [0..s..Np7_SURV-1][0..i..nwin-1] TRUE if window i survived stage s */
  int               nalloc;            /* currently allocated size for ws, we */
  int64_t          *ws = NULL;         /* [0..nwin-1] window start positions */
  int64_t          *we = NULL;         /* [0..nwin-1] window end   positions */
  double           *wp = NULL;         /* [0..nwin-1] window P-value   of furthest-reached filter alg, not valid until Vit (invalid for F1, F1b) */
  float            *wb = NULL;         /* [0..nwin-1] window bit score of furthest-reached filter alg, not valid until Vit (invalid for F1, F1b) */
  int               nwin;              /* number of windows */
  int64_t          *new_ws = NULL;     /* used when copying/modifying ws */
  int64_t          *new_we = NULL;     /* used when copying/modifying we */
  float            *new_wb = NULL;     /* used when copying/modifying wb */
  int              *new_nmerged = NULL;/* [0..nsurv_fwd-1] # of overlapping windows merged into each output window (issue #50) */
  int               nsurv_fwd;         /* number of windows that survive fwd filter */
  ESL_DSQ          *subdsq;            /* a ptr to the first position of a window */
  int               have_rest;         /* do we have the full <om> read in? */
  P7_HMM_WINDOWLIST wlist;             /* list of windows, structure taken by p7_MSVFilter_longtarget() */
  int               save_max_length = om->max_length;

  /* filter thresholds and on/off parameters, these will normally be set to
   * CM pipeline values unless pli->cur_pass_idx == PLI_PASS_HMM_ONLY_ANY
   * or we're in glocal HMM only mode (pli->do_hmmonly_glocal_cur, which uses
   * the CM pipeline passes), in which case they're set to HMM only pipeline
   * values.
   */
  int    use_hmmonly    = (pli->cur_pass_idx == PLI_PASS_HMM_ONLY_ANY || pli->do_hmmonly_glocal_cur) ? TRUE : FALSE;
  int    cur_do_msv     = use_hmmonly ? TRUE                    : pli->do_msv;
  int    cur_do_msvbias = use_hmmonly ? pli->do_bias_hmmonly    : pli->do_msvbias;
  int    cur_do_vit     = use_hmmonly ? (! pli->do_max_hmmonly) : pli->do_vit;
  int    cur_do_vitbias = use_hmmonly ? FALSE                   : pli->do_vitbias;
  int    cur_do_fwd     = use_hmmonly ? (! pli->do_max_hmmonly) : pli->do_fwd;
  int    cur_do_fwdbias = use_hmmonly ? FALSE                   : pli->do_fwdbias;
  double cur_F1         = use_hmmonly ? pli->F1_hmmonly         : pli->F1;
  double cur_F1b        = use_hmmonly ? pli->F1_hmmonly         : pli->F1b;
  double cur_F2         = use_hmmonly ? pli->F2_hmmonly         : pli->F2;
  double cur_F2b        = use_hmmonly ? 1.0                     : pli->F2b;
  double cur_F3         = use_hmmonly ? pli->F3_hmmonly         : pli->F3;
  double cur_F3b        = use_hmmonly ? 1.0                     : pli->F3b;

  if (sq->n == 0) return eslOK;    /* silently skip length 0 seqs; they'd cause us all sorts of weird problems */
  p7_omx_GrowTo(pli->oxf, om->M, 0, sq->n);    /* expand the one-row omx if needed */
  have_rest = (om->mode == p7_NO_MODE) ? FALSE : TRUE; /* we use om->mode as a flag to tell us whether we already have read the full <om> from disk or not */

  /* Set false target length. This is a conservative estimate of the length of window that'll
   * soon be passed on to later phases of the pipeline;  used to recover some bits of the score
   * that we would miss if we left length parameters set to the full target length */

  /* Set MSV length as pli->maxW/
   * Note: this differs from nhmmer, which uses om->max_length
   */
  p7_oprofile_ReconfigMSVLength(om, pli->maxW);
  om->max_length = pli->maxW;

#if eslDEBUGLEVEL >= 2
  printf("#DEBUG\n#DEBUG: PIPELINE pli_p7_filter() %s  %" PRId64 " residues\n", sq->name, sq->n);
#endif

  /* initializations */
  nsurv_fwd = 0;
  nwin = 0;

  /***************************************************/
  /* Filter 1: SSV, long target-variant, with p7 HMM */
  if(cur_do_msv) { 
    p7_hmmwindow_init(&wlist);
    status = p7_SSVFilter_longtarget(sq->dsq, sq->n, om, pli->oxf, msvdata, bg, cur_F1, &wlist);

    if(wlist.count > 0) { 
      /* In scan mode, if at least one window passes the MSV filter, read the rest of the profile */
      if (pli->mode == CM_SCAN_MODELS && (! have_rest)) {
	if (pli->cmfp) p7_oprofile_ReadRest(pli->cmfp->hfp, om);
	/* Note: we don't call cm_pli_NewModelThresholds() yet (as p7_pipeline() 
	 * does at this point), because we don't yet have the CM */
	have_rest = TRUE;
      }
      if(msvdata->prefix_lengths == NULL && msvdata->suffix_lengths == NULL) { 
	p7_hmm_ScoreDataComputeRest(om, msvdata);
	/* only call *ComputeRest() if we haven't already (we may have 
	 * already in a previous pipeline pass).
	 */
      }
      p7_pli_ExtendAndMergeWindows(om, msvdata, &wlist, 0.0);
    }
    ESL_ALLOC(ws, sizeof(int64_t) * ESL_MAX(1, wlist.count));  // avoid 0 malloc
    ESL_ALLOC(we, sizeof(int64_t) * ESL_MAX(1, wlist.count));
    nwin = wlist.count;
    for(i = 0; i < nwin; i++) { 
      ws[i] =         wlist.windows[i].n;
      we[i] = ws[i] + wlist.windows[i].length - 1;
    }
    /* split up windows > (2 * pli->cmW) into length 2W, with W-1
     * overlapping residues.
     */
    nalloc = nwin + 100;
    ESL_ALLOC(new_ws, sizeof(int64_t) * nalloc);
    ESL_ALLOC(new_we, sizeof(int64_t) * nalloc);
    for (i = 0, i2 = 0; i < nwin; i++, i2++) {
      wlen = we[i] - ws[i] + 1;
      if((i2+1) == nalloc) { 
	nalloc += 100;
	ESL_RALLOC(new_ws, p, sizeof(int64_t) * nalloc);
	ESL_RALLOC(new_we, p, sizeof(int64_t) * nalloc);
      }
      if(wlen > (2 * pli->cmW)) { 
	/* split this window */
	new_ws[i2]   = ws[i]; 
	new_we[i2]   = ESL_MIN((new_ws[i2] + (2 * pli->cmW) - 1), we[i]);
	while(new_we[i2] < we[i]) { 
	  i2++;
	  if((i2+1) == nalloc) { 
	    nalloc += 100;
	    ESL_RALLOC(new_ws, p, sizeof(int64_t) * nalloc);
	    ESL_RALLOC(new_we, p, sizeof(int64_t) * nalloc);
	  }
	  new_ws[i2]   = ESL_MIN(new_ws[i2-1] + pli->cmW, we[i]);
	  new_we[i2]   = ESL_MIN(new_we[i2-1] + pli->cmW, we[i]);
	}	    
      }
      else { /* do not split this window */
	new_ws[i2] = ws[i]; 
	new_we[i2] = we[i];
      }
    }
    free(wlist.windows);
    free(ws);
    free(we);
    ws = new_ws;
    we = new_we;
    nwin = i2;
  }
  else { /* do_msv is FALSE */
    nwin = 1; /* first window */
    if(sq->n > (2 * pli->maxW)) { 
      nwin += (int) (sq->n - (2 * pli->maxW)) / ((2 * pli->maxW) - (pli->maxW - 1));
      /*            (L     -  first window)/(number of unique residues per window) */
      if(((sq->n - (2 * pli->maxW)) % ((2 * pli->maxW) - (pli->maxW - 1))) > 0) { 
	nwin++; /* if the (int) cast in previous line removed any fraction of a window, we add it back here */
      }
    }
    ESL_ALLOC(ws,     sizeof(int64_t) * nwin);
    ESL_ALLOC(we,     sizeof(int64_t) * nwin);
    for(i = 0; i < nwin; i++) { 
      ws[i] = 1 + (i * (pli->maxW + 1));
      we[i] = ESL_MIN((ws[i] + (2*pli->maxW) - 1), sq->n);
      /*printf("window %5d/%5d  %10" PRId64 "..%10" PRId64 " (L=%10" PRId64 ")\n", i+1, nwin, ws[i], we[i], sq->n);*/
    }
  }     
  pli->acct[pli->cur_pass_idx].n_past_msv += nwin;
  
  /*********************************************/
  /* allocate and initialize survAA, which will keep track of number of windows surviving each stage */
  ESL_ALLOC(survAA, sizeof(int *) * Np7_SURV);
  for (i = 0; i < Np7_SURV; i++) { 
    ESL_ALLOC(survAA[i], sizeof(int) * ESL_MAX(1, nwin)); // avoid 0 mallocs
    esl_vec_ISet(survAA[i], nwin, FALSE);
  }
    
  ESL_ALLOC(wp, sizeof(double) * ESL_MAX(1, nwin));  // avoid 0 mallocs
  ESL_ALLOC(wb, sizeof(float)  * ESL_MAX(1, nwin));
  for (i = 0; i < nwin; i++) { wp[i] = 1.0;    }
  for (i = 0; i < nwin; i++) { wb[i] = -999.0; }

  for (i = 0; i < nwin; i++) {
    subdsq = sq->dsq + ws[i] - 1;
    have_filtersc = FALSE;
    wlen = we[i] - ws[i] + 1;

    p7_bg_SetLength(bg, wlen);
    p7_bg_NullOne  (bg, subdsq, wlen, &nullsc);

#if eslDEBUGLEVEL >= 2
    if(cur_do_msv) printf("#DEBUG: SURVIVOR window %5d [%10" PRId64 "..%10" PRId64 "] survived SSV       ? bits ? P\n", i, ws[i], we[i]);
#endif
    survAA[p7_SURV_F1][i] = TRUE;
    
    if (cur_do_msv && cur_do_msvbias) {
      /******************************************************************************/
      /* Filter 1B: Bias filter with p7 HMM 
       * Have to run msv again, to get the full score for the window.
       * (using the standard "per-sequence" msv filter this time). 
       */
      p7_oprofile_ReconfigMSVLength(om, wlen);
      p7_MSVFilter(subdsq, wlen, om, pli->oxf, &mfsc);
      p7_bg_FilterScore(bg, subdsq, wlen, &filtersc);
      have_filtersc = TRUE;
      
      wsc = (mfsc - filtersc) / eslCONST_LOG2;
      P   = esl_gumbel_surv(wsc,  p7_evparam[CM_p7_LMMU],  p7_evparam[CM_p7_LMLAMBDA]);
      wp[i] = P;

      if (P > cur_F1b) continue;

      /******************************************************************************/
    }

    pli->acct[pli->cur_pass_idx].n_past_msvbias++;
    survAA[p7_SURV_F1b][i] = TRUE;

#if eslDEBUGLEVEL >= 2
    if(cur_do_msv && cur_do_msvbias) printf("#DEBUG: SURVIVOR window %5d [%10" PRId64 "..%10" PRId64 "] survived MSV-Bias  ? bits  P ?\n", i, ws[i], we[i]);
#endif      
    if(pli->do_time_F1) return eslOK;
    
    /* In scan mode, we may get to this point and not yet have read the rest of 
     * the profile if the msvfilter is off, if so read the rest of the profile.
     */
    if (pli->mode == CM_SCAN_MODELS && (! have_rest)) {
      if (pli->cmfp) p7_oprofile_ReadRest(pli->cmfp->hfp, om);
      /* Note: we don't call cm_pli_NewModelThresholds() yet (as p7_pipeline() 
       * does at this point), because we don't yet have the CM */
      have_rest = TRUE;
    }
    if(cur_do_msv && cur_do_msvbias) { /* we already called p7_oprofile_ReconfigMSVLength() above */
      p7_oprofile_ReconfigRestLength(om, wlen);
    }
    else { /* we did not call p7_oprofile_ReconfigMSVLength() above */
      p7_oprofile_ReconfigLength(om, wlen);
    }

    if (cur_do_vit) { 
      /******************************************************************************/
      /* Filter 2: Viterbi with p7 HMM */
      /* Second level filter: ViterbiFilter(), multihit with <om> */
      p7_ViterbiFilter(subdsq, wlen, om, pli->oxf, &vfsc);
      wsc   = (vfsc - nullsc) / eslCONST_LOG2; 
      P     = esl_gumbel_surv(wsc,  p7_evparam[CM_p7_LVMU],  p7_evparam[CM_p7_LVLAMBDA]);
      wp[i] = P;
      wb[i] = wsc;
      if (P > cur_F2) continue;
    }
    pli->acct[pli->cur_pass_idx].n_past_vit++;
    survAA[p7_SURV_F2][i] = TRUE;

#if eslDEBUGLEVEL >= 2
    if (cur_do_vit) printf("#DEBUG: SURVIVOR window %5d [%10" PRId64 "..%10" PRId64 "] survived Vit       %6.2f bits  P %g\n", i, ws[i], we[i], wb[i], wp[i]);
#endif

    /********************************************/
    if (cur_do_vit && cur_do_vitbias) { 
      if(! have_filtersc) { 
	p7_bg_FilterScore(bg, subdsq, wlen, &filtersc);
      }
      have_filtersc = TRUE;
      wsc = (vfsc - filtersc) / eslCONST_LOG2;
      P = esl_gumbel_surv(wsc,  p7_evparam[CM_p7_LVMU],  p7_evparam[CM_p7_LVLAMBDA]);
      wp[i] = P;
      wb[i] = wsc;
      if (P > cur_F2b) continue;
      /******************************************************************************/
    }
    pli->acct[pli->cur_pass_idx].n_past_vitbias++;
    survAA[p7_SURV_F2b][i] = TRUE;

#if eslDEBUGLEVEL >= 2
    if (cur_do_vit && cur_do_vitbias) printf("#DEBUG: SURVIVOR window %5d [%10" PRId64 "..%10" PRId64 "] survived Vit-Bias  %6.2f bits  P %g\n", i, ws[i], we[i], wb[i], wp[i]);
#endif
    if(pli->do_time_F2) continue; 
    /********************************************/

    if(cur_do_fwd) { 
      /******************************************************************************/
      /* Filter 3: Forward with p7 HMM */
      /* Parse it with Forward and obtain its real Forward score. */
      p7_ForwardParser(subdsq, wlen, om, pli->oxf, &fwdsc);
      wsc = (fwdsc - nullsc) / eslCONST_LOG2; 
      P = esl_exp_surv(wsc,  p7_evparam[CM_p7_LFTAU],  p7_evparam[CM_p7_LFLAMBDA]);
      wp[i] = P;
      wb[i] = wsc;
      if (P > cur_F3) continue;
    }
    /******************************************************************************/
    pli->acct[pli->cur_pass_idx].n_past_fwd++;
    survAA[p7_SURV_F3][i] = TRUE;

#if eslDEBUGLEVEL >= 2 
    if(cur_do_fwd) printf("#DEBUG SURVIVOR window %5d [%10" PRId64 "..%10" PRId64 "] survived Fwd       %6.2f bits  P %g\n", i, ws[i], we[i], wb[i], wp[i]);
#endif

    if (cur_do_fwd && cur_do_fwdbias) { 
      if (! have_filtersc) { 
	p7_bg_FilterScore(bg, subdsq, wlen,     &filtersc);
      }
      have_filtersc = TRUE;
      wsc = (fwdsc - filtersc) / eslCONST_LOG2;
      P = esl_exp_surv(wsc,  p7_evparam[CM_p7_LFTAU],  p7_evparam[CM_p7_LFLAMBDA]);
      wp[i] = P;
      wb[i] = wsc;
      if (P > cur_F3b) continue;
      /******************************************************************************/
    }
    pli->acct[pli->cur_pass_idx].n_past_fwdbias++;
    nsurv_fwd++;
    survAA[p7_SURV_F3b][i] = TRUE;

#if eslDEBUGLEVEL >= 2 
    if(cur_do_fwd && cur_do_fwdbias) printf("#DEBUG SURVIVOR window %5d [%10" PRId64 "..%10" PRId64 "] survived Fwd-Bias  %6.2f bits  P %g\n", i, ws[i], we[i], wb[i], wp[i]);
#endif
  }

  /* Go back through all windows, and tally up total number of
   * residues that survived each stage, without double-counting
   * overlapping residues. Based on the way the windows were split, we
   * know that any overlapping residues must occur in adjacent windows
   * and we exploit that here.
   */
  for(i = 0; i < nwin; i++) {
    wlen = we[i] - ws[i] + 1;
    
    if(survAA[p7_SURV_F1][i])  pli->acct[pli->cur_pass_idx].pos_past_msv     += wlen; 
    if(survAA[p7_SURV_F1b][i]) pli->acct[pli->cur_pass_idx].pos_past_msvbias += wlen; 
    if(survAA[p7_SURV_F2][i])  pli->acct[pli->cur_pass_idx].pos_past_vit     += wlen; 
    if(survAA[p7_SURV_F2b][i]) pli->acct[pli->cur_pass_idx].pos_past_vitbias += wlen; 
    if(survAA[p7_SURV_F3][i])  pli->acct[pli->cur_pass_idx].pos_past_fwd     += wlen; 
    if(survAA[p7_SURV_F3b][i]) pli->acct[pli->cur_pass_idx].pos_past_fwdbias += wlen; 

    /* now subtract residues we've double counted */
    if(i > 0) { 
      overlap = we[i-1] - ws[i] + 1;
      if(overlap > 0) { 
	if(survAA[p7_SURV_F1][i]  && survAA[p7_SURV_F1][i-1])  pli->acct[pli->cur_pass_idx].pos_past_msv     -= overlap;
	if(survAA[p7_SURV_F1b][i] && survAA[p7_SURV_F1b][i-1]) pli->acct[pli->cur_pass_idx].pos_past_msvbias -= overlap;
	if(survAA[p7_SURV_F2][i]  && survAA[p7_SURV_F2][i-1])  pli->acct[pli->cur_pass_idx].pos_past_vit     -= overlap;
	if(survAA[p7_SURV_F2b][i] && survAA[p7_SURV_F2b][i-1]) pli->acct[pli->cur_pass_idx].pos_past_vitbias -= overlap;
	if(survAA[p7_SURV_F3][i]  && survAA[p7_SURV_F3][i-1])  pli->acct[pli->cur_pass_idx].pos_past_fwd     -= overlap;
	if(survAA[p7_SURV_F3b][i] && survAA[p7_SURV_F3b][i-1]) pli->acct[pli->cur_pass_idx].pos_past_fwdbias -= overlap;
      }
    }
  }
 
  /* Finally, create list of just those that survived fwd, and merge any overlapping windows together */
  if(nsurv_fwd > 0) { 
    ESL_ALLOC(new_ws, sizeof(int64_t) * nsurv_fwd);
    ESL_ALLOC(new_we, sizeof(int64_t) * nsurv_fwd);
    ESL_ALLOC(new_wb, sizeof(float) * nsurv_fwd);
    for (i = 0, i2 = 0; i < nwin; i++) { 
      if(survAA[p7_SURV_F3b][i]) { 
	new_ws[i2] = ws[i];
	new_we[i2] = we[i];
        new_wb[i2] = wb[i];
	i2++;
      }
    }
    /* we could have overlapping windows, merge those that do overlap */
    ESL_ALLOC(useme, sizeof(int) * nsurv_fwd);
    esl_vec_ISet(useme, nsurv_fwd, FALSE);
    /* issue #50: track, per surviving output window, how many overlapping
     * pre-merge windows were collapsed into it. A count >= 2 flags a window
     * that provably may contain >1 distinct hit; pli_p7_env_def() routes such
     * windows through the unbanded (multihit-capable) glocal envelope
     * definition, since the vitband/msvband banded multihit domaindef can miss
     * the weaker of two closely-spaced hits (see issue #50 / brief 26_0718-039). */
    ESL_ALLOC(new_nmerged, sizeof(int) * nsurv_fwd);
    i2 = 0;
    for(i = 0, i2 = 0; i < nsurv_fwd; i++) {
      useme[i] = TRUE;
      i2 = i+1;
      while((i2 < nsurv_fwd) && ((new_we[i]+1) >= (new_ws[i2]))) {
	useme[i2] = FALSE;
	new_we[i] = new_we[i2]; /* merged i with i2, rewrite end for i */
        new_wb[i] = ESL_MAX(new_wb[i], new_wb[i2]); /* keep higher score */
	i2++;
      }
      new_nmerged[i] = i2 - i; /* issue #50: # windows merged into output i (>=1) */
      i = i2-1;
    }
    i2 = 0;
    for(i = 0; i < nsurv_fwd; i++) {
      if(useme[i]) {
	new_ws[i2] = new_ws[i];
	new_we[i2] = new_we[i];
        new_wb[i2] = new_wb[i];
        new_nmerged[i2] = new_nmerged[i]; /* issue #50: compact in place alongside ws/we/wb */
	i2++;
      }
    }
    nsurv_fwd = i2;
    free(useme);
    free(ws); ws = NULL;
    free(we); we = NULL;
    free(wp); wp = NULL;
    free(wb); wb = NULL;
    ws = new_ws;
    we = new_we;
    wb = new_wb;
  } /* end of 'if(nsurv_fwd > 0)' */
  else { 
    if(ws != NULL) { free(ws); ws = NULL; }
    if(we != NULL) { free(we); we = NULL; }
    if(wp != NULL) { free(wp); wp = NULL; }
    if(wb != NULL) { free(wb); wb = NULL; }
  }

  if(survAA != NULL) { 
    for (i = 0; i < Np7_SURV; i++) free(survAA[i]);
    free(survAA);
  }

  om->max_length = save_max_length;

  *ret_ws   = ws;
  *ret_we   = we;
  *ret_wb   = wb;
  *ret_wnmerged = new_nmerged; /* issue #50: NULL if nsurv_fwd==0 (never allocated) */
  *ret_nwin = nsurv_fwd;

  return eslOK;

 ERROR:
  if(new_nmerged != NULL) free(new_nmerged);
  ESL_EXCEPTION(eslEMEM, "Error allocating memory for hit list in pipeline\n");

}

/* Function:  pli_p7_split_window()
 * Synopsis:  Insert overlapping pieces of a long window right after it.
 * Incept:    EPN, Fri Dec 11 2026 (w/Claude)
 *
 * Purpose:   Split window <i> (<*ws>[i]..<*we>[i]), which must be
 *            longer than 2W (W = pli->cmW), into pieces of length 2W
 *            that start W residues apart, the same way pli_p7_filter()
 *            splits long SSV windows, and insert the pieces into the
 *            window list immediately after window <i>. Each piece
 *            inherits the number of merged windows of window <i>, and
 *            is marked with <pc_id> (> 0) in <*own_pc>, which is 0 for
 *            windows that are not pieces. The final piece ends at
 *            <*we>[i].
 *
 *            pli_p7_env_def() calls this for a merged window that
 *            passes the glocal Forward filter (F4) with a P-value of
 *            at most pli->F4bsplitP but fails the glocal Forward
 *            composition bias filter (F4b). F4b's bias score is
 *            computed over the whole window, so a strong hit that was
 *            merged with long and/or composition-biased neighboring
 *            windows can be rejected even though it would pass F4b on
 *            its own. Its pieces are then scored with F4 and F4b like
 *            any other window.
 *
 *            The window list is owned by pli_p7_env_def()'s caller,
 *            so the first call copies it into <*own_ws>, <*own_we>
 *            and <*own_nm>, and creates <*own_pc> (all allocated here,
 *            <*own_nalloc> elements), and points <*ws>, <*we> and
 *            <*wnmerged> at the copies. Later calls grow the arrays as
 *            needed. The caller frees <*own_ws>, <*own_we>, <*own_nm>
 *            and <*own_pc>.
 *
 *            <*nwin> is updated to the new number of windows.
 *
 * Returns:   <eslOK> on success.
 *            <eslEMEM> on allocation failure, and <eslEINVAL> if
 *            window <i> is not longer than 2W; in both cases
 *            pli->errbuf is set.
 */
static int
pli_p7_split_window(CM_PIPELINE *pli, int i, int pc_id, int *nwin, int64_t **ws, int64_t **we, int **wnmerged, int64_t **own_ws, int64_t **own_we, int **own_nm, int **own_pc, int *own_nalloc)
{
  int      status;
  void    *p;                                    /* for ESL_RALLOC */
  int64_t  W    = (int64_t) pli->cmW;
  int64_t  wlen = (*we)[i] - (*ws)[i] + 1;
  int      n    = *nwin;
  int      np;                                   /* number of pieces */
  int      k;

  if(wlen <= 2*W) ESL_FAIL(eslEINVAL, pli->errbuf, "pli_p7_split_window(): window is not longer than 2W");
  np = 1 + (int) ((wlen - 2*W + W - 1) / W);     /* first piece, plus enough pieces starting W apart to reach the end */

  if(*own_ws == NULL) { 
    *own_nalloc = n + np + 16;
    ESL_ALLOC(*own_ws, sizeof(int64_t) * (*own_nalloc));
    ESL_ALLOC(*own_we, sizeof(int64_t) * (*own_nalloc));
    ESL_ALLOC(*own_nm, sizeof(int)     * (*own_nalloc));
    ESL_ALLOC(*own_pc, sizeof(int)     * (*own_nalloc));
    memcpy(*own_ws, *ws,       sizeof(int64_t) * n);
    memcpy(*own_we, *we,       sizeof(int64_t) * n);
    memcpy(*own_nm, *wnmerged, sizeof(int)     * n);
    esl_vec_ISet(*own_pc, n, 0);
  }
  else if(n + np > *own_nalloc) { 
    *own_nalloc = n + np + 16;
    ESL_RALLOC(*own_ws, p, sizeof(int64_t) * (*own_nalloc));
    ESL_RALLOC(*own_we, p, sizeof(int64_t) * (*own_nalloc));
    ESL_RALLOC(*own_nm, p, sizeof(int)     * (*own_nalloc));
    ESL_RALLOC(*own_pc, p, sizeof(int)     * (*own_nalloc));
  }
  *ws       = *own_ws;
  *we       = *own_we;
  *wnmerged = *own_nm;

  memmove((*ws)       + i + 1 + np, (*ws)       + i + 1, sizeof(int64_t) * (n - i - 1));
  memmove((*we)       + i + 1 + np, (*we)       + i + 1, sizeof(int64_t) * (n - i - 1));
  memmove((*wnmerged) + i + 1 + np, (*wnmerged) + i + 1, sizeof(int)     * (n - i - 1));
  memmove((*own_pc)   + i + 1 + np, (*own_pc)   + i + 1, sizeof(int)     * (n - i - 1));
  for(k = 0; k < np; k++) { 
    (*ws)[i+1+k]       = (*ws)[i] + (int64_t) k * W;
    (*we)[i+1+k]       = ESL_MIN((*ws)[i+1+k] + 2*W - 1, (*we)[i]);
    (*wnmerged)[i+1+k] = (*wnmerged)[i];
    (*own_pc)[i+1+k]   = pc_id;
  }
  pli->acct[pli->cur_pass_idx].n_f4bsplit++;
  pli->acct[pli->cur_pass_idx].n_f4bsplit_pieces += np;
  *nwin = n + np;
  return eslOK;

 ERROR:
  ESL_FAIL(eslEMEM, pli->errbuf, "pli_p7_split_window(): out of memory");
}

/* Function:  pli_p7_env_def()
 * Synopsis:  Envelope definition of hits surviving Forward, prior to passing to CYK.
 * Incept:    EPN, Wed Nov 24 13:18:54 2010
 *
 * Purpose:   For each window x, from <ws[x]>..<we[x]>, determine
 *            the envelope boundaries for any hits within it using 
 *            a p7 profile. 
 *
 *            In the SCAN pipeline we may enter this function with
 *            *opt_gm == NULL because we haven't yet read it from the
 *            HMM file. In that case, read it and return it in
 *            <*opt_gm>.  Otherwise, <*opt_gm> is valid upon entering.
 *
 *            If the P-value of any detected envelopes is sufficiently
 *            high (above pli->F5), we skip them (i.e. envelope defn
 *            acts as a filter too). Further, in glocal mode
 *            (<do_glocal>==TRUE) we skip any window for which the
 *            glocal Forward P-value is too high (above pli->F4).
 *
 *            In the standard pass, a window formed by merging two or
 *            more overlapping windows in pli_p7_filter() that is longer
 *            than 2W, passes the glocal Forward filter with P <=
 *            pli->F4bsplitP and fails the glocal Forward bias filter
 *            is not simply discarded: it is split into overlapping
 *            pieces of length 2W, which are scored like any other
 *            window (see pli_p7_split_window()). This is on unless
 *            pli->do_f4bsplit is FALSE (--noF4bsplit); pli->F4bsplitP
 *            is DEFAULT_F4BSPLIT_P unless set with --F4bsplit.
 *
 *            In a normal pipeline run, this function call should be
 *            just after a call to pli_p7_filter() and just
 *            before a call to pli_cyk_env_filter().
 *
 *            If pli->cur_pass_idx == PLI_PASS_HMM_ONLY_ANY, 
 *            <opt_esc> and <opt_ead> will be non-NULL and will be
 *            filled with HMM hit scores and P7_ALIDISPLAYS
 *            respectively, else they'll be NULL.

 * Returns:   <eslOK on success. For all <ret_nenv> envelopes not
 *            filtered out, return their envelope boundaries in
 *            <ret_es> and <ret_ee>.
 *
 * Throws:    <eslEMEM> on allocation failure.
 *            <eslENOTFOUND> if we need but don't have an HMM file to read
 *            <eslESYS> on failure of system call when reading HMM
 */
int
pli_p7_env_def(CM_PIPELINE *pli, P7_OPROFILE *om, P7_BG *bg, float *p7_evparam, const ESL_SQ *sq, int64_t *ws, int64_t *we, int *wnmerged, int nwin, 
         P7_HMM **opt_hmm, P7_PROFILE **opt_gm, P7_PROFILE **opt_Rgm, P7_PROFILE **opt_Lgm, P7_PROFILE **opt_Tgm, int64_t **ret_es, int64_t **ret_ee, float **ret_eb, P7_ALIDISPLAY ***ret_ead, int **ret_em, int *ret_nenv)
{
  int              status;                     
  double           P;                 /* P-value of a hit */
  int              d, i;              /* counters */
  void            *p;                 /* for ESL_RALLOC */
  int              env_len;           /* envelope length */
  float            env_sc;            /* envelope bit score, and null1 score */
  float            sc_for_pvalue;     /* score for window, used for calc'ing P value */
  float            env_edefbias;      /* null2 correction for envelope */
  float            env_sc_for_pvalue; /* corrected score for envelope, used for calc'ing P value */
  int64_t          wlen;              /* window length of current window */
  int64_t         *es  = NULL;        /* [0..nenv-1] envelope start positions */
  int64_t         *ee  = NULL;        /* [0..nenv-1] envelope end   positions */
  float           *eb  = NULL;        /* [0..nenv-1] envelope end   positions */
  P7_ALIDISPLAY  **ead = NULL;        /* [0..nenv-1] envelope P7_ALIDISPLAYs */
  int             *em  = NULL;        /* [0..nenv-1] envelope came from a merged window? (issue #50) */
  int              nenv;              /* number of surviving envelopes */
  int              nenv_alloc;        /* current size of es, ee */
  ESL_DSQ         *subdsq;            /* a ptr to the first position of a window */
  ESL_SQ          *seq = NULL;        /* a copy of a window */
  float            nullsc, filtersc, fwdsc, bcksc;
  P7_PROFILE      *gm  = NULL;        /* a ptr to *opt_gm, for convenience */
  int              do_local_envdef;   /* TRUE if we define envelopes with p7 in local mode, FALSE for glocal */

  /* variables related to forcing first and/or final residue within truncated hits */
  P7_PROFILE      *Rgm = NULL;        /* a ptr to *Ropt_gm, for convenience */
  P7_PROFILE      *Lgm = NULL;        /* a ptr to *Lopt_gm, for convenience */
  P7_PROFILE      *Tgm = NULL;        /* a ptr to *Topt_gm, for convenience */
  float            safe_lfwdsc;       /* a score <= local Forward score, determined via a correction to a Forward score with Rgm or Lgm */
  int              use_gm, use_Rgm, use_Lgm, use_Tgm; /* only one of these can be TRUE, should we use the standard profile for non
						       * truncated hits or the specially configured T, R, or L profiles because 
						       * we're defining envelopes for hits possibly truncated 5', 3' or both 5' and 3'? 
						       */
  float            Rgm_correction;    /* nat score correction for windows and envelopes defined with Rgm */
  float            Lgm_correction;    /* nat score correction for windows and envelopes defined with Lgm */
  ESL_STOPWATCH   *stg_watch = NULL;  /* per-stage timing */
  int              do_aln;            /* TRUE if glocal domain-def should build OA alidisplays */
  /* variables for splitting merged windows that pass F4 but fail F4b (pli_p7_split_window()) */
  int              do_f4bsplit;       /* TRUE to split such windows into pieces */
  double           P4 = 1.0;          /* glocal Forward (F4) P-value of the current window */
  int64_t         *own_ws = NULL;     /* our own copy of ws, allocated only if we split a window */
  int64_t         *own_we = NULL;     /* our own copy of we, ditto */
  int             *own_nm = NULL;     /* our own copy of wnmerged, ditto */
  int             *own_pc = NULL;     /* [0..nwin-1] 0, or > 0 for a piece: the split it came from, ditto */
  int              own_nalloc = 0;    /* allocated size of own_ws, own_we, own_nm, own_pc */
  int              npc_split = 0;     /* number of windows split so far, the piece id of the latest split */
  int              pc_last_id  = 0;   /* piece id of the last piece to pass F4b, 0 if none */
  int64_t          pc_last_end = 0;   /* end of the last piece to pass F4b */
  int              is_piece;          /* TRUE if window i is a piece of a split window */
  int64_t          pc_start;          /* first residue of a passing piece not already counted */
  /* variables for --msvband banded F4/F5 path */
  int             *i2k  = NULL;       /* MSV trace i->k mapping [0..L]         */
  int             *kmin = NULL;       /* band lower bound [0..L]                */
  int             *kmax = NULL;       /* band upper bound [0..L]                */
  int              ncells;            /* cells in banded matrix                 */
  CM_P7_GBANDS       *bnd  = NULL;       /* band boundaries for CM_P7_GMXB           */
  /* thresholds and statistics that differ in glocal HMM only mode (--hmmonly -g,
   * brief 26_0824-075): that mode has its own F4/F4b/F5 thresholds, no F5 bias
   * filter, uses null2 as local HMM only mode does, and uses glocal Forward (GF) statistics for the truncated passes
   * (Rgm/Lgm/Tgm) as well as the standard pass, because its hits are reported
   * with GF statistics on all passes. Other modes use local Forward (LF)
   * statistics for the truncated passes.
   */
  int              hmmonly_glocal  = pli->do_hmmonly_glocal_cur;
  /* glocal HMM only mode always uses the glocal Forward score (that's its
   * whole purpose) and --noF4 is incompatible with --hmmonly, so there is
   * no hmmonly-specific gate here; see brief 26_0822-031 / GitHub #84. */
  int              cur_do_gfwd     = hmmonly_glocal ? TRUE                 : pli->do_gfwd;
  double           cur_F4          = hmmonly_glocal ? pli->F4_hmmonly      : pli->F4;
  double           cur_F4b         = hmmonly_glocal ? pli->F4b_hmmonly     : pli->F4b;
  double           cur_F5          = hmmonly_glocal ? pli->F5_hmmonly      : pli->F5;
  int              cur_do_gfwdbias = hmmonly_glocal ? pli->do_bias_hmmonly : pli->do_gfwdbias;
  int              cur_do_edefbias = hmmonly_glocal ? FALSE                : pli->do_edefbias;
  int              cur_do_null2    = hmmonly_glocal ? pli->do_null2_hmmonly : pli->do_null2; /* null2 on by default in HMM only modes (--hmmnonull2) */
  float            trunc_mu        = hmmonly_glocal ? p7_evparam[CM_p7_GFMU]     : p7_evparam[CM_p7_LFTAU];
  float            trunc_lambda    = hmmonly_glocal ? p7_evparam[CM_p7_GFLAMBDA] : p7_evparam[CM_p7_LFLAMBDA];

  if (sq->n == 0) return eslOK;    /* silently skip length 0 seqs; they'd cause us all sorts of weird problems */
  if (nwin == 0) { 
    *ret_es = NULL;
    *ret_ee = NULL;
    *ret_eb = NULL;
    *ret_ead = NULL;
    *ret_em  = NULL;  /* issue #50 */
    *ret_nenv = 0;
    return eslOK;    /* if there's no windows to search in, return */
  }

  /* Will we use local envelope definition? Only if we're in the
   * special pipeline pass where we allow any truncated hits (only
   * possibly true if pli->do_trunc_any, pli->do_trunc_int or pli->do_trunc_only is TRUE).
   */
  do_local_envdef = (pli->cur_pass_idx == PLI_PASS_5P_AND_3P_ANY) ? TRUE : FALSE;

  /* Split merged windows that pass F4 but fail F4b into pieces? Only
   * if F4b is on, and only if we know which windows were merged.
   * Below, only in the standard pass (use_gm): in the truncated passes
   * F4b either has no bias correction (use_Rgm, use_Lgm) or the window
   * must include both the first and final residue (use_Tgm), which a
   * piece cannot.
   */
  do_f4bsplit = (pli->do_f4bsplit && cur_do_gfwdbias && wnmerged != NULL) ? TRUE : FALSE;

  if ((stg_watch = esl_stopwatch_Create()) == NULL) goto ERROR;

  nenv_alloc = nwin;
  ESL_ALLOC(es, sizeof(int64_t) * ESL_MAX(1, nenv_alloc)); // avoid 0 malloc
  ESL_ALLOC(ee, sizeof(int64_t) * ESL_MAX(1, nenv_alloc));
  ESL_ALLOC(eb, sizeof(float)   * ESL_MAX(1, nenv_alloc));
  ESL_ALLOC(ead, sizeof(P7_ALIDISPLAY *) * ESL_MAX(1, nenv_alloc));
  for(i = 0; i < nenv_alloc; i++) ead[i] = NULL;
  if(pli->do_p7deltrigger) {
    if(pli->p7env_delta_pre) { free(pli->p7env_delta_pre); pli->p7env_delta_pre = NULL; }
    ESL_ALLOC(pli->p7env_delta_pre, sizeof(float) * ESL_MAX(1, nenv_alloc));
  }
  if(hmmonly_glocal) {
    if(pli->p7env_bias) { free(pli->p7env_bias); pli->p7env_bias = NULL; }
    ESL_ALLOC(pli->p7env_bias, sizeof(float) * ESL_MAX(1, nenv_alloc));
    if(pli->p7env_winoff) { free(pli->p7env_winoff); pli->p7env_winoff = NULL; }
    ESL_ALLOC(pli->p7env_winoff, sizeof(int64_t) * ESL_MAX(1, nenv_alloc));
  }
  /* issue #50 (brief 26_0316-034): per-envelope merged-window flags, returned to
   * cm_Pipeline() (per pass) and consumed by pli_cyk_env_filter()/pli_final_stage()
   * to suppress per-envelope vitband/msvband CM band derivation for envelopes that
   * came out of a merged window. */
  ESL_ALLOC(em, sizeof(int) * ESL_MAX(1, nenv_alloc));
  esl_vec_ISet(em, ESL_MAX(1, nenv_alloc), FALSE);
  nenv = 0;
  seq = esl_sq_CreateDigital(sq->abc);

#if eslDEBUGLEVEL >= 2
  printf("#DEBUG:\n#DEBUG: PIPELINE p7EnvelopeDef() %s  %" PRId64 " residues\n", sq->name, sq->n);
#endif

  /* determine which generic model we'll need to use based on which pass we're in */
  use_gm = use_Tgm = use_Rgm = use_Lgm = FALSE; /* one of these is set to TRUE below if nec */
  if(! do_local_envdef) { 
    switch(pli->cur_pass_idx) { 
    case PLI_PASS_STD_ANY:          use_gm = TRUE; break;
    case PLI_PASS_5P_ONLY_FORCE:   use_Rgm = TRUE; break;
    case PLI_PASS_3P_ONLY_FORCE:   use_Lgm = TRUE; break;
    case PLI_PASS_5P_AND_3P_FORCE: use_Tgm = TRUE; break;
    default: ESL_FAIL(eslEINVAL, pli->errbuf, "pli_p7_env_def() invalid pass index");
    }
  }

  /* If we're in SCAN mode and we don't yet have the generic model we
   * need, read the HMM and create it.
   */
  if (pli->mode == CM_SCAN_MODELS && 
      ((use_gm  == TRUE && (*opt_gm)  == NULL) || 
       (use_Rgm == TRUE && (*opt_Rgm) == NULL) || 
       (use_Lgm == TRUE && (*opt_Lgm) == NULL) || 
       (use_Tgm == TRUE && (*opt_Tgm) == NULL))) { 
    if((*opt_hmm) == NULL) { 
      /* read the HMM from the file */
      if (pli->cmfp      == NULL) ESL_FAIL(eslENOTFOUND, pli->errbuf, "No file available to read HMM from in pli_p7_env_def()");
      if (pli->cmfp->hfp == NULL) ESL_FAIL(eslENOTFOUND, pli->errbuf, "No file available to read HMM from in pli_p7_env_def()");
      if((status = cm_p7_hmmfile_Read(pli->cmfp, pli->abc, om->offs[p7_MOFFSET], opt_hmm, NULL)) != eslOK) ESL_FAIL(status, pli->errbuf, "%s", pli->cmfp->errbuf);
    }

    if((*opt_gm) == NULL) { /* we need gm to create Lgm, Rgm or Tgm */
      *opt_gm = p7_profile_Create((*opt_hmm)->M, pli->abc);
      p7_ProfileConfig(*opt_hmm, bg, *opt_gm, 100, p7_GLOCAL);
    }
    if(use_Rgm && (*opt_Rgm == NULL)) { 
      *opt_Rgm = p7_profile_Clone(*opt_gm);
      p7_ProfileConfig5PrimeTrunc(*opt_Rgm, 100);
    }
    if(use_Lgm && (*opt_Lgm == NULL)) { 
      *opt_Lgm = p7_profile_Clone(*opt_gm);
      p7_ProfileConfig3PrimeTrunc(*opt_hmm, *opt_Lgm, 100);
    }
    if(use_Tgm && (*opt_Tgm == NULL)) { 
      *opt_Tgm = p7_profile_Clone(*opt_gm);
      p7_ProfileConfig(*opt_hmm, bg, *opt_Tgm, 100, p7_LOCAL);
      p7_ProfileConfig5PrimeAnd3PrimeTrunc(*opt_Tgm, 100);
    }
  }
  gm  = *opt_gm;
  Rgm = *opt_Rgm;
  Lgm = *opt_Lgm;
  Tgm = *opt_Tgm;
  
  for (i = 0; i < nwin; i++) {
    /* issue #50 (brief 26_0718-039): a window that pli_p7_filter() formed by
     * merging >=2 overlapping pre-merge windows may contain >1 distinct hit.
     * The vitband/msvband banded multihit domaindef can give the weaker of two
     * closely-spaced hits ~zero posterior mass and drop it, so for such merged
     * windows we force the unbanded (multihit-capable) glocal envelope def in
     * the standard (use_gm) pass below. wnmerged==NULL means "no merge info"
     * (e.g. hmmonly/full-seq paths) and is treated as unmerged. */
    int win_is_merged = (wnmerged != NULL && wnmerged[i] >= 2) ? TRUE : FALSE;
    int nenv_win_first = nenv; /* issue #50 (brief 26_0316-034): first envelope index from this window */
#if eslDEBUGLEVEL >= 2
    printf("#DEBUG: p7 envdef win: %4d of %4d [%6" PRId64 "..%6" PRId64 "] pass: %" PRId64 "\n", i, nwin, ws[i], we[i], pli->cur_pass_idx);
#endif
    /* if we require first or final residue, and don't have it, then
     * this window doesn't survive.
     */
    if(cm_pli_PassEnforcesFirstRes(pli->cur_pass_idx) && ws[i] != 1)     continue;
    if(cm_pli_PassEnforcesFinalRes(pli->cur_pass_idx) && we[i] != sq->n) continue; 

    wlen   = we[i]   - ws[i] + 1;
    subdsq = sq->dsq + ws[i] - 1;
    
    /* set up seq object for domaindef function */
    esl_sq_GrowTo(seq, wlen);
    memcpy((void*)(seq->dsq), subdsq, (wlen+1) * sizeof(uint8_t)); 
    seq->dsq[0] = seq->dsq[wlen+1] = eslDSQ_SENTINEL;
    seq->n = wlen;

    p7_bg_SetLength(bg, wlen);
    p7_bg_NullOne(bg, seq->dsq, wlen, &nullsc);

    if(do_local_envdef) { 
      /* Local envelope defn: we can use optimized matrices and,
       * consequently, p7_domaindef_ByPosteriorHeuristics().
       */
      p7_oprofile_ReconfigLength(om, wlen);
      p7_ForwardParser(seq->dsq, wlen, om, pli->oxf, NULL);
      p7_omx_GrowTo(pli->oxb, om->M, 0, wlen);
      p7_BackwardParser(seq->dsq, wlen, om, pli->oxf, pli->oxb, NULL);
      status = p7_domaindef_ByPosteriorHeuristics (seq, NULL, om, pli->oxf, pli->oxb, pli->fwd, pli->bck, pli->ddef, bg, /*long_target=*/FALSE,
						   /*bg_tmp=*/NULL, /*scores_arr=*/NULL, /*fwd_emissions_arr=*/NULL);
    }
    else {
      /* We're defining envelopes in glocal mode, so we need to fill
       * generic fwd/bck matrices and pass them to
       * p7_domaindef_GlocalByPosteriorHeuristics(), but we have to do
       * this differently depending on which pass we're in
       * (i.e. which type of *gm we're using).
       */
      if(use_Tgm) {
	/* no length reconfiguration necessary */
	if(pli->do_msvband) {
	  /* Banded F4: derive MSV bands then run banded Forward.
	   * Profile must be temporarily LOCAL for p7_Seq2Bands() (MSV hangs on GLOCAL),
	   * then restored to truncated mode. Currently only supported for use_Tgm.
	   */
	  /* Allocate or grow phi if needed, then fill with real occupancy values.
	   * p7_hmm_CalculateOccupancy() is O(M) from transition probs — negligible cost.
	   */
	  {
	    int    k;
	    float *mocc = NULL;   /* match occupancy [0..M]  */
	    float *iocc = NULL;   /* insert occupancy [0..M] */
	    if (pli->phi == NULL || Tgm->M > pli->phi_M) {
	      if (pli->phi) { for (k = 0; k <= pli->phi_M; k++) free(pli->phi[k]); free(pli->phi); }
	      ESL_ALLOC(pli->phi, sizeof(double *) * (Tgm->M + 1));
	      for (k = 0; k <= Tgm->M; k++) {
		ESL_ALLOC(pli->phi[k], sizeof(double) * 3);
		pli->phi_M = k;   /* track allocation depth for safe cleanup on error */
	      }
	    }
	    if (opt_hmm != NULL && *opt_hmm != NULL) {
	      ESL_ALLOC(mocc, sizeof(float) * (Tgm->M + 1));
	      ESL_ALLOC(iocc, sizeof(float) * (Tgm->M + 1));
	      p7_hmm_CalculateOccupancy(*opt_hmm, mocc, iocc);
	      for (k = 0; k <= Tgm->M; k++) {
		pli->phi[k][HMMMATCH]  = (double) mocc[k];
		pli->phi[k][HMMINSERT] = (double) iocc[k];
		pli->phi[k][HMMDELETE] = 0.0;   /* not used by prune_i2k() */
	      }
	      free(mocc); free(iocc);
	    } else {
	      for (k = 0; k <= Tgm->M; k++) {
		pli->phi[k][HMMMATCH]  = 1.0;   /* dummy: won't prune */
		pli->phi[k][HMMINSERT] = 0.0;
		pli->phi[k][HMMDELETE] = 0.0;
	      }
	    }
	  }
	  p7_ProfileConfig(*opt_hmm, bg, Tgm, (int)wlen, p7_LOCAL);
	  status = p7_Seq2Bands(NULL, pli->errbuf, Tgm, pli->gxf, bg, pli->p7tr, seq->dsq, (int)wlen,
				pli->phi, pli->p7sc, pli->p7len, pli->p7end, pli->p7mprob, pli->p7mcprob, pli->p7iprob, pli->p7ilprob, /*pad=*/pli->p7band_pad,
				&i2k, &kmin, &kmax, &ncells);
	  p7_ProfileConfig5PrimeAnd3PrimeTrunc(Tgm, (int)wlen);  /* restore truncated mode */
	  if(status != eslOK && status != eslEINCOMPAT) ESL_FAIL(status, pli->errbuf, "p7_Seq2Bands() failed");
	  if(status == eslEINCOMPAT || ncells == 0) {
	    /* MSV trace discontiguous/empty; fall back to unbanded */
	    if(i2k)  { free(i2k);  i2k  = NULL; }
	    if(kmin) { free(kmin); kmin = NULL; }
	    if(kmax) { free(kmax); kmax = NULL; }
	    p7_gmx_GrowTo(pli->gxf, Tgm->M, wlen);
	    cm_p7_GForwardDbl(seq->dsq, wlen, Tgm, pli->gxf, &fwdsc);
	  } else {
	    if(bnd) { cm_p7_gbands_Destroy(bnd); bnd = NULL; }
	    if((status = p7_kbands2gbands(i2k, kmin, kmax, (int)wlen, Tgm->M, &bnd)) != eslOK)
	      ESL_FAIL(status, pli->errbuf, "p7_kbands2gbands() failed");
	    free(i2k); free(kmin); free(kmax); i2k = kmin = kmax = NULL;
	    if(pli->p7bnd) { cm_p7_gbands_Destroy(pli->p7bnd); pli->p7bnd = NULL; } /* free prev window's bnd */
	    if(pli->gxfb) { cm_p7_gmxb_Destroy(pli->gxfb); pli->gxfb = NULL; }
	    if((pli->gxfb = cm_p7_gmxb_Create(bnd)) == NULL) ESL_FAIL(eslEMEM, pli->errbuf, "cm_p7_gmxb_Create failed");
	    if((status = my_p7_GForwardBanded(seq->dsq, (int)wlen, Tgm, pli->gxfb, &fwdsc)) != eslOK)
	      ESL_FAIL(status, pli->errbuf, "my_p7_GForwardBanded() failed");
	  }
	} else if(pli->do_vitband && opt_hmm != NULL && *opt_hmm != NULL) {
	  /* --vitband: derive Viterbi bands then run banded Forward.
	   * Tgm requires local mode (not glocal): bands must cover local-entry/exit cells on both ends.
	   */
	  p7_ProfileConfig(*opt_hmm, bg, Tgm, (int)wlen, p7_LOCAL);
	  status = p7_Seq2BandsVit(pli->errbuf, Tgm, pli->gxf, bg, pli->p7tr, seq->dsq, (int)wlen,
				   pli->p7band_pad, pli->p7_cm_nodepad, pli->p7vit_hopback, pli->p7vitend, &i2k, &kmin, &kmax, &ncells);
	  p7_ProfileConfig5PrimeAnd3PrimeTrunc(Tgm, (int)wlen);  /* restore truncated mode */
	  if(status != eslOK) ESL_FAIL(status, pli->errbuf, "p7_Seq2BandsVit() failed");
	  if(ncells == 0) {
	    if(i2k)  { free(i2k);  i2k  = NULL; }
	    if(kmin) { free(kmin); kmin = NULL; }
	    if(kmax) { free(kmax); kmax = NULL; }
	    p7_gmx_GrowTo(pli->gxf, Tgm->M, wlen);
	    cm_p7_GForwardDbl(seq->dsq, wlen, Tgm, pli->gxf, &fwdsc);
	  } else {
	    if(bnd) { cm_p7_gbands_Destroy(bnd); bnd = NULL; }
	    if((status = p7_kbands2gbands(i2k, kmin, kmax, (int)wlen, Tgm->M, &bnd)) != eslOK)
	      ESL_FAIL(status, pli->errbuf, "p7_kbands2gbands() failed");
	    free(i2k); free(kmin); free(kmax); i2k = kmin = kmax = NULL;
	    if(pli->p7bnd) { cm_p7_gbands_Destroy(pli->p7bnd); pli->p7bnd = NULL; } /* free prev window's bnd */
	    if(pli->gxfb) { cm_p7_gmxb_Destroy(pli->gxfb); pli->gxfb = NULL; }
	    if((pli->gxfb = cm_p7_gmxb_Create(bnd)) == NULL) ESL_FAIL(eslEMEM, pli->errbuf, "cm_p7_gmxb_Create failed");
	    if((status = my_p7_GForwardBanded(seq->dsq, (int)wlen, Tgm, pli->gxfb, &fwdsc)) != eslOK)
	      ESL_FAIL(status, pli->errbuf, "my_p7_GForwardBanded() failed");
	  }
	} else {
	  p7_gmx_GrowTo(pli->gxf, Tgm->M, wlen);
	  cm_p7_GForwardDbl(seq->dsq, wlen, Tgm, pli->gxf, &fwdsc);
	}
	/*printf("Tfwdsc: %.4f\n", fwdsc);*/
	/* We use local Fwd statistics to determine statistical
	 * significance of this score, it has already had basically a
	 * 1/log(M*(M+1)) penalty for equiprobable local begins and
	 * ends */
	sc_for_pvalue = (fwdsc - nullsc) / eslCONST_LOG2;
	P = esl_exp_surv (sc_for_pvalue,  trunc_mu,  trunc_lambda);
      }
      else if(use_Rgm) {
	p7_ReconfigLength5PrimeTrunc(Rgm, wlen);
	if(pli->do_msvband && opt_hmm != NULL && *opt_hmm != NULL) {
	  /* --msvband: derive MSV bands, banded Forward */
	  int save_mode_r = Rgm->mode;
	  {
	    int k; float *mocc = NULL, *iocc = NULL;
	    if (pli->phi == NULL || Rgm->M > pli->phi_M) {
	      if (pli->phi) { for (k = 0; k <= pli->phi_M; k++) free(pli->phi[k]); free(pli->phi); }
	      ESL_ALLOC(pli->phi, sizeof(double *) * (Rgm->M + 1));
	      for (k = 0; k <= Rgm->M; k++) { ESL_ALLOC(pli->phi[k], sizeof(double) * 3); pli->phi_M = k; }
	    }
	    ESL_ALLOC(mocc, sizeof(float) * (Rgm->M + 1));
	    ESL_ALLOC(iocc, sizeof(float) * (Rgm->M + 1));
	    p7_hmm_CalculateOccupancy(*opt_hmm, mocc, iocc);
	    for (k = 0; k <= Rgm->M; k++) { pli->phi[k][HMMMATCH] = (double)mocc[k]; pli->phi[k][HMMINSERT] = (double)iocc[k]; pli->phi[k][HMMDELETE] = 0.0; }
	    free(mocc); free(iocc);
	  }
	  p7_ProfileConfig(*opt_hmm, bg, Rgm, (int)wlen, p7_LOCAL);
	  status = p7_Seq2Bands(NULL, pli->errbuf, Rgm, pli->gxf, bg, pli->p7tr, seq->dsq, (int)wlen,
				pli->phi, pli->p7sc, pli->p7len, pli->p7end, pli->p7mprob, pli->p7mcprob, pli->p7iprob, pli->p7ilprob, /*pad=*/pli->p7band_pad,
				&i2k, &kmin, &kmax, &ncells);
	  /* restore Rgm: GLOCAL then 5PrimeTrunc */
	  p7_ProfileConfig(*opt_hmm, bg, Rgm, (int)wlen, p7_GLOCAL);
	  p7_ProfileConfig5PrimeTrunc(Rgm, (int)wlen);
	  if(status != eslOK && status != eslEINCOMPAT) ESL_FAIL(status, pli->errbuf, "p7_Seq2Bands() failed");
	  if(status == eslEINCOMPAT || ncells == 0) {
	    if(i2k) { free(i2k); i2k = NULL; } if(kmin) { free(kmin); kmin = NULL; } if(kmax) { free(kmax); kmax = NULL; }
	    p7_gmx_GrowTo(pli->gxf, Rgm->M, wlen);
	    cm_p7_GForwardDbl(seq->dsq, wlen, Rgm, pli->gxf, &fwdsc);
	  } else {
	    if(bnd) { cm_p7_gbands_Destroy(bnd); bnd = NULL; }
	    if((status = p7_kbands2gbands(i2k, kmin, kmax, (int)wlen, Rgm->M, &bnd)) != eslOK)
	      ESL_FAIL(status, pli->errbuf, "p7_kbands2gbands() failed");
	    free(i2k); i2k = NULL;
	    if(pli->band_kmin) free(pli->band_kmin); if(pli->band_kmax) free(pli->band_kmax);
	    pli->band_kmin = kmin; kmin = NULL; pli->band_kmax = kmax; kmax = NULL; pli->band_L = (int)wlen;
	    if(pli->p7bnd) { cm_p7_gbands_Destroy(pli->p7bnd); pli->p7bnd = NULL; } /* free prev window's bnd */
	    if(pli->gxfb) { cm_p7_gmxb_Destroy(pli->gxfb); pli->gxfb = NULL; }
	    if((pli->gxfb = cm_p7_gmxb_Create(bnd)) == NULL) ESL_FAIL(eslEMEM, pli->errbuf, "cm_p7_gmxb_Create failed");
	    if((status = my_p7_GForwardBanded(seq->dsq, (int)wlen, Rgm, pli->gxfb, &fwdsc)) != eslOK)
	      ESL_FAIL(status, pli->errbuf, "my_p7_GForwardBanded() failed");
	  }
	} else if(pli->do_vitband && opt_hmm != NULL && *opt_hmm != NULL) {
	  /* --vitband: Viterbi bands for Rgm (5'-truncated glocal mode).
	   * For GLOCAL (default): use Rgm as-is (already 5'-truncated glocal).
	   * For LOCAL (--vitblocal): temporarily configure LOCAL, then restore.
	   */
	  if(pli->vitband_local) {
	    int save_mode_r = Rgm->mode;
	    p7_ProfileConfig(*opt_hmm, bg, Rgm, (int)wlen, p7_LOCAL);
	    status = p7_Seq2BandsVit(pli->errbuf, Rgm, pli->gxf, bg, pli->p7tr, seq->dsq, (int)wlen,
				     pli->p7band_pad, pli->p7_cm_nodepad, pli->p7vit_hopback, pli->p7vitend, &i2k, &kmin, &kmax, &ncells);
	    p7_ProfileConfig(*opt_hmm, bg, Rgm, (int)wlen, p7_GLOCAL);
	    p7_ProfileConfig5PrimeTrunc(Rgm, (int)wlen);
	  } else {
	    status = p7_Seq2BandsVit(pli->errbuf, Rgm, pli->gxf, bg, pli->p7tr, seq->dsq, (int)wlen,
				     pli->p7band_pad, pli->p7_cm_nodepad, pli->p7vit_hopback, pli->p7vitend, &i2k, &kmin, &kmax, &ncells);
	  }
	  if(status != eslOK) ESL_FAIL(status, pli->errbuf, "p7_Seq2BandsVit() failed");
	  if(ncells == 0) {
	    if(i2k) { free(i2k); i2k = NULL; } if(kmin) { free(kmin); kmin = NULL; } if(kmax) { free(kmax); kmax = NULL; }
	    p7_gmx_GrowTo(pli->gxf, Rgm->M, wlen);
	    cm_p7_GForwardDbl(seq->dsq, wlen, Rgm, pli->gxf, &fwdsc);
	  } else {
	    if(bnd) { cm_p7_gbands_Destroy(bnd); bnd = NULL; }
	    if((status = p7_kbands2gbands(i2k, kmin, kmax, (int)wlen, Rgm->M, &bnd)) != eslOK)
	      ESL_FAIL(status, pli->errbuf, "p7_kbands2gbands() failed");
	    free(i2k); i2k = NULL;
	    if(pli->band_kmin) free(pli->band_kmin); if(pli->band_kmax) free(pli->band_kmax);
	    pli->band_kmin = kmin; kmin = NULL; pli->band_kmax = kmax; kmax = NULL; pli->band_L = (int)wlen;
	    if(pli->p7bnd) { cm_p7_gbands_Destroy(pli->p7bnd); pli->p7bnd = NULL; } /* free prev window's bnd */
	    if(pli->gxfb) { cm_p7_gmxb_Destroy(pli->gxfb); pli->gxfb = NULL; }
	    if((pli->gxfb = cm_p7_gmxb_Create(bnd)) == NULL) ESL_FAIL(eslEMEM, pli->errbuf, "cm_p7_gmxb_Create failed");
	    if((status = my_p7_GForwardBanded(seq->dsq, (int)wlen, Rgm, pli->gxfb, &fwdsc)) != eslOK)
	      ESL_FAIL(status, pli->errbuf, "my_p7_GForwardBanded() failed");
	  }
	} else {
	  p7_gmx_GrowTo(pli->gxf, Rgm->M, wlen);
	  cm_p7_GForwardDbl(seq->dsq, wlen, Rgm, pli->gxf, &fwdsc);
	}
	/*printf("Rfwdsc: %.4f\n", fwdsc);*/
	Rgm_correction = 0.;
	safe_lfwdsc = fwdsc + Rgm_correction;
	sc_for_pvalue = (safe_lfwdsc - nullsc) / eslCONST_LOG2;
	P = esl_exp_surv (sc_for_pvalue,  trunc_mu,  trunc_lambda);
      }
      else if(use_Lgm) {
	p7_ReconfigLength3PrimeTrunc(Lgm, wlen);
	if(pli->do_msvband && opt_hmm != NULL && *opt_hmm != NULL) {
	  /* --msvband: derive MSV bands, banded Forward */
	  {
	    int k; float *mocc = NULL, *iocc = NULL;
	    if (pli->phi == NULL || Lgm->M > pli->phi_M) {
	      if (pli->phi) { for (k = 0; k <= pli->phi_M; k++) free(pli->phi[k]); free(pli->phi); }
	      ESL_ALLOC(pli->phi, sizeof(double *) * (Lgm->M + 1));
	      for (k = 0; k <= Lgm->M; k++) { ESL_ALLOC(pli->phi[k], sizeof(double) * 3); pli->phi_M = k; }
	    }
	    ESL_ALLOC(mocc, sizeof(float) * (Lgm->M + 1));
	    ESL_ALLOC(iocc, sizeof(float) * (Lgm->M + 1));
	    p7_hmm_CalculateOccupancy(*opt_hmm, mocc, iocc);
	    for (k = 0; k <= Lgm->M; k++) { pli->phi[k][HMMMATCH] = (double)mocc[k]; pli->phi[k][HMMINSERT] = (double)iocc[k]; pli->phi[k][HMMDELETE] = 0.0; }
	    free(mocc); free(iocc);
	  }
	  p7_ProfileConfig(*opt_hmm, bg, Lgm, (int)wlen, p7_LOCAL);
	  status = p7_Seq2Bands(NULL, pli->errbuf, Lgm, pli->gxf, bg, pli->p7tr, seq->dsq, (int)wlen,
				pli->phi, pli->p7sc, pli->p7len, pli->p7end, pli->p7mprob, pli->p7mcprob, pli->p7iprob, pli->p7ilprob, /*pad=*/pli->p7band_pad,
				&i2k, &kmin, &kmax, &ncells);
	  /* restore Lgm: must go to GLOCAL first (3PrimeTrunc asserts non-local), then apply 3PrimeTrunc */
	  p7_ProfileConfig(*opt_hmm, bg, Lgm, (int)wlen, p7_GLOCAL);
	  p7_ProfileConfig3PrimeTrunc(*opt_hmm, Lgm, (int)wlen);
	  if(status != eslOK && status != eslEINCOMPAT) ESL_FAIL(status, pli->errbuf, "p7_Seq2Bands() failed");
	  if(status == eslEINCOMPAT || ncells == 0) {
	    if(i2k) { free(i2k); i2k = NULL; } if(kmin) { free(kmin); kmin = NULL; } if(kmax) { free(kmax); kmax = NULL; }
	    p7_gmx_GrowTo(pli->gxf, Lgm->M, wlen);
	    cm_p7_GForwardDbl(seq->dsq, wlen, Lgm, pli->gxf, &fwdsc);
	  } else {
	    if(bnd) { cm_p7_gbands_Destroy(bnd); bnd = NULL; }
	    if((status = p7_kbands2gbands(i2k, kmin, kmax, (int)wlen, Lgm->M, &bnd)) != eslOK)
	      ESL_FAIL(status, pli->errbuf, "p7_kbands2gbands() failed");
	    free(i2k); i2k = NULL;
	    if(pli->band_kmin) free(pli->band_kmin); if(pli->band_kmax) free(pli->band_kmax);
	    pli->band_kmin = kmin; kmin = NULL; pli->band_kmax = kmax; kmax = NULL; pli->band_L = (int)wlen;
	    if(pli->p7bnd) { cm_p7_gbands_Destroy(pli->p7bnd); pli->p7bnd = NULL; } /* free prev window's bnd */
	    if(pli->gxfb) { cm_p7_gmxb_Destroy(pli->gxfb); pli->gxfb = NULL; }
	    if((pli->gxfb = cm_p7_gmxb_Create(bnd)) == NULL) ESL_FAIL(eslEMEM, pli->errbuf, "cm_p7_gmxb_Create failed");
	    if((status = my_p7_GForwardBanded(seq->dsq, (int)wlen, Lgm, pli->gxfb, &fwdsc)) != eslOK)
	      ESL_FAIL(status, pli->errbuf, "my_p7_GForwardBanded() failed");
	  }
	} else if(pli->do_vitband && opt_hmm != NULL && *opt_hmm != NULL) {
	  /* --vitband: Viterbi bands for Lgm (3'-truncated glocal mode).
	   * For GLOCAL (default): use Lgm as-is (already 3'-truncated glocal).
	   * For LOCAL (--vitblocal): temporarily configure LOCAL, then restore.
	   */
	  if(pli->vitband_local) {
	    p7_ProfileConfig(*opt_hmm, bg, Lgm, (int)wlen, p7_LOCAL);
	    status = p7_Seq2BandsVit(pli->errbuf, Lgm, pli->gxf, bg, pli->p7tr, seq->dsq, (int)wlen,
				     pli->p7band_pad, pli->p7_cm_nodepad, pli->p7vit_hopback, pli->p7vitend, &i2k, &kmin, &kmax, &ncells);
	    p7_ProfileConfig(*opt_hmm, bg, Lgm, (int)wlen, p7_GLOCAL);
	    p7_ProfileConfig3PrimeTrunc(*opt_hmm, Lgm, (int)wlen);
	  } else {
	    status = p7_Seq2BandsVit(pli->errbuf, Lgm, pli->gxf, bg, pli->p7tr, seq->dsq, (int)wlen,
				     pli->p7band_pad, pli->p7_cm_nodepad, pli->p7vit_hopback, pli->p7vitend, &i2k, &kmin, &kmax, &ncells);
	  }
	  if(status != eslOK) ESL_FAIL(status, pli->errbuf, "p7_Seq2BandsVit() failed");
	  if(ncells == 0) {
	    if(i2k) { free(i2k); i2k = NULL; } if(kmin) { free(kmin); kmin = NULL; } if(kmax) { free(kmax); kmax = NULL; }
	    p7_gmx_GrowTo(pli->gxf, Lgm->M, wlen);
	    cm_p7_GForwardDbl(seq->dsq, wlen, Lgm, pli->gxf, &fwdsc);
	  } else {
	    if(bnd) { cm_p7_gbands_Destroy(bnd); bnd = NULL; }
	    if((status = p7_kbands2gbands(i2k, kmin, kmax, (int)wlen, Lgm->M, &bnd)) != eslOK)
	      ESL_FAIL(status, pli->errbuf, "p7_kbands2gbands() failed");
	    free(i2k); i2k = NULL;
	    if(pli->band_kmin) free(pli->band_kmin); if(pli->band_kmax) free(pli->band_kmax);
	    pli->band_kmin = kmin; kmin = NULL; pli->band_kmax = kmax; kmax = NULL; pli->band_L = (int)wlen;
	    if(pli->p7bnd) { cm_p7_gbands_Destroy(pli->p7bnd); pli->p7bnd = NULL; } /* free prev window's bnd */
	    if(pli->gxfb) { cm_p7_gmxb_Destroy(pli->gxfb); pli->gxfb = NULL; }
	    if((pli->gxfb = cm_p7_gmxb_Create(bnd)) == NULL) ESL_FAIL(eslEMEM, pli->errbuf, "cm_p7_gmxb_Create failed");
	    if((status = my_p7_GForwardBanded(seq->dsq, (int)wlen, Lgm, pli->gxfb, &fwdsc)) != eslOK)
	      ESL_FAIL(status, pli->errbuf, "my_p7_GForwardBanded() failed");
	  }
	} else {
	  p7_gmx_GrowTo(pli->gxf, Lgm->M, wlen);
	  cm_p7_GForwardDbl(seq->dsq, wlen, Lgm, pli->gxf, &fwdsc);
	}
	/*printf("Lfwdsc: %.4f\n", fwdsc);*/
	Lgm_correction = log(1./Lgm->M);
	safe_lfwdsc = fwdsc + Lgm_correction;
	sc_for_pvalue = (safe_lfwdsc - nullsc) / eslCONST_LOG2;
	P = esl_exp_surv (sc_for_pvalue,  trunc_mu,  trunc_lambda);
      }
      else if(use_gm) { /* normal case, not looking for truncated hits */
	p7_ReconfigLength(gm, wlen);
	if((! win_is_merged) && pli->do_msvband && opt_hmm != NULL && *opt_hmm != NULL) {
	  /* --msvband: derive MSV bands, then run banded Forward */
	  {
	    int    k;
	    float *mocc = NULL, *iocc = NULL;
	    if (pli->phi == NULL || gm->M > pli->phi_M) {
	      if (pli->phi) { for (k = 0; k <= pli->phi_M; k++) free(pli->phi[k]); free(pli->phi); }
	      ESL_ALLOC(pli->phi, sizeof(double *) * (gm->M + 1));
	      for (k = 0; k <= gm->M; k++) {
		ESL_ALLOC(pli->phi[k], sizeof(double) * 3);
		pli->phi_M = k;
	      }
	    }
	    ESL_ALLOC(mocc, sizeof(float) * (gm->M + 1));
	    ESL_ALLOC(iocc, sizeof(float) * (gm->M + 1));
	    p7_hmm_CalculateOccupancy(*opt_hmm, mocc, iocc);
	    for (k = 0; k <= gm->M; k++) {
	      pli->phi[k][HMMMATCH]  = (double) mocc[k];
	      pli->phi[k][HMMINSERT] = (double) iocc[k];
	      pli->phi[k][HMMDELETE] = 0.0;
	    }
	    free(mocc); free(iocc);
	  }
	  esl_stopwatch_Start(stg_watch);
	  p7_ProfileConfig(*opt_hmm, bg, gm, (int)wlen, p7_LOCAL);
	  status = p7_Seq2Bands(NULL, pli->errbuf, gm, pli->gxf, bg, pli->p7tr, seq->dsq, (int)wlen,
				pli->phi, pli->p7sc, pli->p7len, pli->p7end, pli->p7mprob, pli->p7mcprob, pli->p7iprob, pli->p7ilprob, /*pad=*/pli->p7band_pad,
				&i2k, &kmin, &kmax, &ncells);
	  p7_ProfileConfig(*opt_hmm, bg, gm, (int)wlen, p7_GLOCAL);  /* restore glocal mode */
	  esl_stopwatch_Stop(stg_watch);
	  pli->stg_time_seq2bands += stg_watch->elapsed;
	  if(status != eslOK && status != eslEINCOMPAT) ESL_FAIL(status, pli->errbuf, "p7_Seq2Bands() failed");
	  if(status == eslEINCOMPAT || ncells == 0) {
	    if(i2k)  { free(i2k);  i2k  = NULL; }
	    if(kmin) { free(kmin); kmin = NULL; }
	    if(kmax) { free(kmax); kmax = NULL; }
	    esl_stopwatch_Start(stg_watch);
	    p7_gmx_GrowTo(pli->gxf, gm->M, wlen);
	    cm_p7_GForwardDbl(seq->dsq, wlen, gm, pli->gxf, &fwdsc);
	    esl_stopwatch_Stop(stg_watch);
	    pli->stg_time_F4 += stg_watch->elapsed;
	  } else {
	    if(bnd) { cm_p7_gbands_Destroy(bnd); bnd = NULL; }
	    if((status = p7_kbands2gbands(i2k, kmin, kmax, (int)wlen, gm->M, &bnd)) != eslOK)
	      ESL_FAIL(status, pli->errbuf, "p7_kbands2gbands() failed");
	    free(i2k); i2k = NULL;
	    if(pli->band_kmin) free(pli->band_kmin);
	    if(pli->band_kmax) free(pli->band_kmax);
	    pli->band_kmin = kmin; kmin = NULL;
	    pli->band_kmax = kmax; kmax = NULL;
	    pli->band_L    = (int)wlen;
	    if(pli->p7bnd) { cm_p7_gbands_Destroy(pli->p7bnd); pli->p7bnd = NULL; } /* free prev window's bnd */
	    if(pli->gxfb) { cm_p7_gmxb_Destroy(pli->gxfb); pli->gxfb = NULL; }
	    if((pli->gxfb = cm_p7_gmxb_Create(bnd)) == NULL) ESL_FAIL(eslEMEM, pli->errbuf, "cm_p7_gmxb_Create failed");
	    esl_stopwatch_Start(stg_watch);
	    if((status = my_p7_GForwardBanded(seq->dsq, (int)wlen, gm, pli->gxfb, &fwdsc)) != eslOK)
	      ESL_FAIL(status, pli->errbuf, "my_p7_GForwardBanded() failed");
	    esl_stopwatch_Stop(stg_watch);
	    pli->stg_time_F4 += stg_watch->elapsed;
	  }
	} else if((! win_is_merged) && pli->do_vitband && opt_hmm != NULL && *opt_hmm != NULL) {
	  /* --vitband: derive Viterbi bands then run banded Forward.
	   * (issue #50: skipped for merged windows -> falls through to unbanded
	   * Forward below, so the F5 unbanded multihit domaindef can run.)
	   * For GLOCAL (default): gm is already in GLOCAL mode — no reconfiguration needed.
	   * For LOCAL (--vitblocal): temporarily configure LOCAL, then restore to GLOCAL.
	   */
	  if(pli->vitband_local) {
	    p7_ProfileConfig(*opt_hmm, bg, gm, (int)wlen, p7_LOCAL);
	  }
	  esl_stopwatch_Start(stg_watch);
	  status = p7_Seq2BandsVit(pli->errbuf, gm, pli->gxf, bg, pli->p7tr, seq->dsq, (int)wlen,
				   pli->p7band_pad, pli->p7_cm_nodepad, pli->p7vit_hopback, pli->p7vitend, &i2k, &kmin, &kmax, &ncells);
	  esl_stopwatch_Stop(stg_watch);
	  pli->stg_time_seq2bands += stg_watch->elapsed;
	  if(pli->vitband_local) {
	    p7_ProfileConfig(*opt_hmm, bg, gm, (int)wlen, p7_GLOCAL);  /* restore glocal mode */
	  }
	  if(status != eslOK) ESL_FAIL(status, pli->errbuf, "p7_Seq2BandsVit() failed");
	  if(ncells == 0) {
	    if(i2k)  { free(i2k);  i2k  = NULL; }
	    if(kmin) { free(kmin); kmin = NULL; }
	    if(kmax) { free(kmax); kmax = NULL; }
	    esl_stopwatch_Start(stg_watch);
	    p7_gmx_GrowTo(pli->gxf, gm->M, wlen);
	    cm_p7_GForwardDbl(seq->dsq, wlen, gm, pli->gxf, &fwdsc);
	    esl_stopwatch_Stop(stg_watch);
	    pli->stg_time_F4 += stg_watch->elapsed;
	  } else {
	    if(bnd) { cm_p7_gbands_Destroy(bnd); bnd = NULL; }
	    if((status = p7_kbands2gbands(i2k, kmin, kmax, (int)wlen, gm->M, &bnd)) != eslOK)
	      ESL_FAIL(status, pli->errbuf, "p7_kbands2gbands() failed");
	    free(i2k); i2k = NULL;
	    if(pli->band_kmin) free(pli->band_kmin);
	    if(pli->band_kmax) free(pli->band_kmax);
	    pli->band_kmin = kmin; kmin = NULL;
	    pli->band_kmax = kmax; kmax = NULL;
	    pli->band_L    = (int)wlen;
	    if(pli->p7bnd) { cm_p7_gbands_Destroy(pli->p7bnd); pli->p7bnd = NULL; } /* free prev window's bnd */
	    if(pli->gxfb) { cm_p7_gmxb_Destroy(pli->gxfb); pli->gxfb = NULL; }
	    if((pli->gxfb = cm_p7_gmxb_Create(bnd)) == NULL) ESL_FAIL(eslEMEM, pli->errbuf, "cm_p7_gmxb_Create failed");
	    esl_stopwatch_Start(stg_watch);
	    if((status = my_p7_GForwardBanded(seq->dsq, (int)wlen, gm, pli->gxfb, &fwdsc)) != eslOK)
	      ESL_FAIL(status, pli->errbuf, "my_p7_GForwardBanded() failed");
	    esl_stopwatch_Stop(stg_watch);
	    pli->stg_time_F4 += stg_watch->elapsed;
	    /* Save fwdsc and window start for --p7post_cp9b band derivation in dispatch */
	    pli->p7_fwdsc        = fwdsc;
	    pli->p7_window_start = (int)ws[i];
	    /* --p7deltrigger: compute unbanded glocal Forward to measure delta. */
	    if (pli->do_p7deltrigger) {
	      float dbg_unbanded_fwdsc;
	      p7_gmx_GrowTo(pli->gxf, gm->M, wlen);
	      cm_p7_GForwardDbl(seq->dsq, wlen, gm, pli->gxf, &dbg_unbanded_fwdsc);
	      pli->p7_fwdsc_unbanded = dbg_unbanded_fwdsc;
	    }
	  }
	} else {
	  esl_stopwatch_Start(stg_watch);
	  p7_gmx_GrowTo(pli->gxf, gm->M, wlen);
	  cm_p7_GForwardDbl(seq->dsq, wlen, gm, pli->gxf, &fwdsc);
	  esl_stopwatch_Stop(stg_watch);
	  pli->stg_time_F4 += stg_watch->elapsed;
	}
	sc_for_pvalue = (fwdsc - nullsc) / eslCONST_LOG2;
	P = esl_exp_surv (sc_for_pvalue,  p7_evparam[CM_p7_GFMU],  p7_evparam[CM_p7_GFLAMBDA]);
      }

#if eslDEBUGLEVEL >= 2
      if(cur_do_gfwd && P > cur_F4) {
	printf("#DEBUG: KILLED   window %5d [%10" PRId64 "..%10" PRId64 "]          gFwd      %6.2f bits  P %g\n", i, ws[i], we[i], sc_for_pvalue, P);
      }
#endif
      /* Does this score exceed our glocal forward filter threshold? If not,
       * move on to next seq. The glocal Forward score itself (fwdsc, above)
       * is always computed because it feeds the F4b bias test and the
       * downstream glocal envelope definition regardless of whether the F4
       * filter decision is applied; only the filtering decision is gated on
       * cur_do_gfwd (--noF4 previously left this test unconditional, GitHub
       * #84 / brief 26_0822-031). --noF4 requires --noF4b (option table),
       * so cur_do_gfwdbias below is already FALSE whenever cur_do_gfwd is
       * FALSE outside hmmonly_glocal mode. */
      if(cur_do_gfwd && P > cur_F4) continue;
      P4 = P;

      /* a piece's residues were already counted with the window it came from */
      is_piece = (own_pc != NULL && own_pc[i] > 0) ? TRUE : FALSE;
      pli->acct[pli->cur_pass_idx].n_past_gfwd++;
      if(! is_piece) pli->acct[pli->cur_pass_idx].pos_past_gfwd += wlen;

#if eslDEBUGLEVEL >= 2 
      printf("#DEBUG: SURVIVOR window %5d [%10" PRId64 "..%10" PRId64 "] survived gFwd      %6.2f bits  P %g\n", i, ws[i], we[i], sc_for_pvalue, P);
#endif      

      if(cur_do_gfwdbias) {
	/* calculate bias filter score for entire window */
	p7_bg_FilterScore(bg, seq->dsq, wlen, &filtersc);
	/* Once again, score and P-value determination depends on which 
	 * *gm we're using (see F4 code block above for comments).
	 */
	if(use_Tgm) { 
	  sc_for_pvalue = (fwdsc - filtersc) / eslCONST_LOG2;
	  P = esl_exp_surv (sc_for_pvalue,  trunc_mu,  trunc_lambda);
	}
	else if(use_Rgm || use_Lgm) { 
	  sc_for_pvalue = (safe_lfwdsc - nullsc) / eslCONST_LOG2;
	  P = esl_exp_surv (sc_for_pvalue,  trunc_mu,  trunc_lambda);
	}
	else if(use_gm) { /* normal case */
	  sc_for_pvalue = (fwdsc - filtersc) / eslCONST_LOG2;
	  P = esl_exp_surv (sc_for_pvalue,  p7_evparam[CM_p7_GFMU],  p7_evparam[CM_p7_GFLAMBDA]);
	}
	if(P > cur_F4b) { 
	  /* A merged window that F4 passed strongly may contain a hit
	   * that F4b rejects only because of the composition of the
	   * other windows merged with it: score its pieces instead. */
	  if(do_f4bsplit && use_gm && wnmerged[i] >= 2 && wlen > 2 * (int64_t) pli->cmW && P4 <= pli->F4bsplitP) { 
	    npc_split++;
	    if((status = pli_p7_split_window(pli, i, npc_split, &nwin, &ws, &we, &wnmerged, &own_ws, &own_we, &own_nm, &own_pc, &own_nalloc)) != eslOK) goto ERROR;
	  }
	  continue;
	}
#if eslDEBUGLEVEL >= 2
	printf("#DEBUG: SURVIVOR window %5d [%10" PRId64 "..%10" PRId64 "] survived gFwdBias  %6.2f bits  P %g\n", i, ws[i], we[i], sc_for_pvalue, P);
#endif 
	pli->acct[pli->cur_pass_idx].n_past_gfwdbias++;
	if(is_piece) { 
	  /* count residues that overlap the previous passing piece of the same split only once */
	  pc_start = (own_pc[i] == pc_last_id) ? ESL_MAX(ws[i], pc_last_end + 1) : ws[i];
	  if(we[i] >= pc_start) pli->acct[pli->cur_pass_idx].pos_past_gfwdbias += we[i] - pc_start + 1;
	  pc_last_id  = own_pc[i];
	  pc_last_end = we[i];
	}
	else pli->acct[pli->cur_pass_idx].pos_past_gfwdbias += wlen;
      }
      if(pli->do_time_F4) continue; 
      //if(pli->cur_pass_idx != PLI_PASS_STD_ANY) continue;
      //if(pli->cur_pass_idx != PLI_PASS_5P_ONLY_FORCE) continue;
      //if(pli->cur_pass_idx != PLI_PASS_3P_ONLY_FORCE) continue;
      //if(pli->cur_pass_idx != PLI_PASS_5P_AND_3P_FORCE) continue;
      //if(1) continue;

      /* this block needs to match up with if..else if...else if...else block calling cm_p7_GForwardDbl above */
      /* glocal HMM only mode always computes the OA alignment, even with --noali; the alignment display
       * gives the model span used for the 'trunc' label, and is now always kept (like CM/local-hmmonly
       * hits, never gated on --show_alignments), so the label and the mdl-coord/gc tblout columns no
       * longer depend on --noali (brief 26_0824-076). */
      do_aln = pli->do_hmmonly_glocal_cur;
      esl_stopwatch_Start(stg_watch);  /* time F5 */
      if(use_Tgm) {
	/* no length reconfiguration necessary */
	if((pli->do_msvband || pli->do_vitband) && pli->gxfb != NULL) {
	  /* Banded F5: run banded Backward and banded domaindef.
	   * Supports both do_aln=TRUE (OA alignment) and do_aln=FALSE (--noali).
	   */
	  if(pli->gxbb) { cm_p7_gmxb_Destroy(pli->gxbb); pli->gxbb = NULL; }
	  if((pli->gxbb = cm_p7_gmxb_Create(bnd)) == NULL) ESL_FAIL(eslEMEM, pli->errbuf, "cm_p7_gmxb_Create failed for Backward");
	  if((status = p7_GBackwardBanded(seq->dsq, (int)wlen, Tgm, pli->gxbb, &bcksc)) != eslOK)
	    ESL_FAIL(status, pli->errbuf, "p7_GBackwardBanded() failed");
	  if((status = p7_domaindef_GlocalByPosteriorHeuristics_Banded(seq, Tgm, om, pli->gxfb, pli->gxbb, fwdsc, pli->ddef, do_aln)) != eslOK)
	    ESL_FAIL(status, pli->errbuf, "unexpected failure during banded glocal envelope defn");
	  if(pli->do_p7post_cp9b) {
	    pli->p7_fwdsc        = fwdsc;
	    pli->p7_window_start = (int)ws[i];
	    pli->p7bnd = bnd; bnd = NULL;
	  } else {
	    cm_p7_gbands_Destroy(bnd); bnd = NULL;
	  }
	} else {
	  p7_gmx_GrowTo(pli->gxb, Tgm->M, wlen);
	  cm_p7_GBackwardDbl(seq->dsq, wlen, Tgm, pli->gxb, &bcksc);
	  if((status = p7_domaindef_GlocalByPosteriorHeuristics(seq, Tgm, om, pli->gxf, pli->gxb, pli->gfwd, pli->gbck, pli->ddef, cur_do_null2, do_aln)) != eslOK)
	    ESL_FAIL(status, pli->errbuf, "unexpected failure during glocal envelope defn");
	}
	/*printf("Tbcksc: %.4f\n", bcksc);*/
      }
      else if(use_Rgm) {
	if((pli->do_msvband || pli->do_vitband) && pli->gxfb != NULL && bnd != NULL) {
	  if(pli->gxbb) { cm_p7_gmxb_Destroy(pli->gxbb); pli->gxbb = NULL; }
	  if((pli->gxbb = cm_p7_gmxb_Create(bnd)) == NULL) ESL_FAIL(eslEMEM, pli->errbuf, "cm_p7_gmxb_Create failed for Backward");
	  if((status = p7_GBackwardBanded(seq->dsq, (int)wlen, Rgm, pli->gxbb, &bcksc)) != eslOK)
	    ESL_FAIL(status, pli->errbuf, "p7_GBackwardBanded() failed");
	  if((status = p7_domaindef_GlocalByPosteriorHeuristics_Banded(seq, Rgm, om, pli->gxfb, pli->gxbb, fwdsc, pli->ddef, do_aln)) != eslOK)
	    ESL_FAIL(status, pli->errbuf, "unexpected failure during banded glocal envelope defn");
	  if(pli->do_p7post_cp9b) {
	    pli->p7_fwdsc        = fwdsc;
	    pli->p7_window_start = (int)ws[i];
	    pli->p7bnd = bnd; bnd = NULL;
	  } else {
	    cm_p7_gbands_Destroy(bnd); bnd = NULL;
	  }
	} else {
	  p7_gmx_GrowTo(pli->gxb, Rgm->M, wlen);
	  cm_p7_GBackwardDbl(seq->dsq, wlen, Rgm, pli->gxb, &bcksc);
	  if((status = p7_domaindef_GlocalByPosteriorHeuristics(seq, Rgm, om, pli->gxf, pli->gxb, pli->gfwd, pli->gbck, pli->ddef, cur_do_null2, do_aln)) != eslOK) ESL_FAIL(status, pli->errbuf, "unexpected failure during glocal envelope defn");
	}
	/*printf("Rbcksc: %.4f\n", bcksc);*/
      }
      else if(use_Lgm) {
	if((pli->do_msvband || pli->do_vitband) && pli->gxfb != NULL && bnd != NULL) {
	  if(pli->gxbb) { cm_p7_gmxb_Destroy(pli->gxbb); pli->gxbb = NULL; }
	  if((pli->gxbb = cm_p7_gmxb_Create(bnd)) == NULL) ESL_FAIL(eslEMEM, pli->errbuf, "cm_p7_gmxb_Create failed for Backward");
	  if((status = p7_GBackwardBanded(seq->dsq, (int)wlen, Lgm, pli->gxbb, &bcksc)) != eslOK)
	    ESL_FAIL(status, pli->errbuf, "p7_GBackwardBanded() failed");
	  if((status = p7_domaindef_GlocalByPosteriorHeuristics_Banded(seq, Lgm, om, pli->gxfb, pli->gxbb, fwdsc, pli->ddef, do_aln)) != eslOK)
	    ESL_FAIL(status, pli->errbuf, "unexpected failure during banded glocal envelope defn");
	  if(pli->do_p7post_cp9b) {
	    pli->p7_fwdsc        = fwdsc;
	    pli->p7_window_start = (int)ws[i];
	    pli->p7bnd = bnd; bnd = NULL;
	  } else {
	    cm_p7_gbands_Destroy(bnd); bnd = NULL;
	  }
	} else {
	  p7_gmx_GrowTo(pli->gxb, Lgm->M, wlen);
	  cm_p7_GBackwardDbl(seq->dsq, wlen, Lgm, pli->gxb, &bcksc);
	  if((status = p7_domaindef_GlocalByPosteriorHeuristics(seq, Lgm, om, pli->gxf, pli->gxb, pli->gfwd, pli->gbck, pli->ddef, cur_do_null2, do_aln)) != eslOK) ESL_FAIL(status, pli->errbuf, "unexpected failure during glocal envelope defn");
	}
	/*printf("Lbcksc: %.4f\n", bcksc);*/
      }
      else { /* normal case, not looking for truncated hits */
	if((! win_is_merged) && (pli->do_msvband || pli->do_vitband) && pli->gxfb != NULL && pli->band_kmin != NULL) {
	  /* --msvband/--vitband: banded F5 with multihit domaindef.
	   * Uses banded Forward xmx for domain decoding, then
	   * banded rescore for each domain using sub-bands.
	   * issue #50: for merged windows win_is_merged is TRUE, so we fall to
	   * the unbanded standard multihit domaindef below (which correctly
	   * resolves >1 closely-spaced hit); those envelopes then get per-
	   * envelope CYK bands re-derived at dispatch time (cm_pipeline.c CYK
	   * stage falls back to per-envelope vitband when no pn-band precompute
	   * exists).
	   */
	  if(pli->gxbb) { cm_p7_gmxb_Destroy(pli->gxbb); pli->gxbb = NULL; }
	  if((pli->gxbb = cm_p7_gmxb_Create(bnd)) == NULL) ESL_FAIL(eslEMEM, pli->errbuf, "cm_p7_gmxb_Create failed for Backward");
	  if((status = p7_GBackwardBanded(seq->dsq, (int)wlen, gm, pli->gxbb, &bcksc)) != eslOK)
	    ESL_FAIL(status, pli->errbuf, "p7_GBackwardBanded() failed");
	  if((status = p7_domaindef_GlocalByPosteriorHeuristics_Banded_Multihit(
		  seq, gm, om, pli->gxfb, pli->gxbb, fwdsc,
		  pli->gfwd, pli->gbck, pli->ddef,
		  pli->band_kmin, pli->band_kmax,
		  cur_do_null2, do_aln)) != eslOK)
	    ESL_FAIL(status, pli->errbuf, "unexpected failure during banded multihit glocal envelope defn");
	  /* For --p7post_cp9b: keep bnd alive (gxfb->bnd/gxbb->bnd reference it) until next window.
	   * Transfer ownership to pli->p7bnd; it will be freed at the start of the next banded window. */
	  if(pli->do_p7post_cp9b) {
	    pli->p7bnd = bnd; bnd = NULL;
	  } else {
	    cm_p7_gbands_Destroy(bnd); bnd = NULL;
	  }
	} else {
	  p7_gmx_GrowTo(pli->gxb, gm->M, wlen);
	  cm_p7_GBackwardDbl(seq->dsq, wlen, gm, pli->gxb, &bcksc);
	  if((status = p7_domaindef_GlocalByPosteriorHeuristics(seq, gm, om, pli->gxf, pli->gxb, pli->gfwd, pli->gbck, pli->ddef, cur_do_null2, do_aln)) != eslOK) ESL_FAIL(status, pli->errbuf, "unexpected failure during glocal envelope defn");
	}
	/*printf(" bcksc: %.4f\n", bcksc);*/
      }
    } /* end of 'else' entered if (! do_local_envdef) */
    esl_stopwatch_Stop(stg_watch);
    pli->stg_time_F5 += stg_watch->elapsed;

    if (status != eslOK) ESL_FAIL(status, pli->errbuf, "envelope definition workflow failure"); /* eslERANGE can happen */
    if (pli->ddef->nregions   == 0)  continue; /* score passed threshold but there's no discrete domains here       */
    if (pli->ddef->nenvelopes == 0)  continue; /* rarer: region was found, stochastic clustered, no envelopes found */

    /* For each domain found in the p7_domaindef_*() function, determine if it passes our criteria */
    for(d = 0; d < pli->ddef->ndom; d++) {
      
      if(do_local_envdef) { /* we called p7_domaindef_ByPosteriorHeuristics() above, which fills pli->ddef->dcl[d].ad, but we don't need it */
	p7_alidisplay_Destroy(pli->ddef->dcl[d].ad);
	pli->ddef->dcl[d].ad = NULL;
      }

      env_len = pli->ddef->dcl[d].jenv - pli->ddef->dcl[d].ienv +1;
      env_sc  = pli->ddef->dcl[d].envsc;
      
      /* Make a correction to the score 
       * from hmmsearch's p7_pipeline():
       * here is the p7_pipeline code, verbatim: 
       *  Ld = hit->dcl[d].jenv - hit->dcl[d].ienv + 1;
       *  hit->dcl[d].bitscore = hit->dcl[d].envsc + (sq->n-Ld) * log((float) sq->n / (float) (sq->n+3)); 
       *  hit->dcl[d].dombias  = (pli->do_null2 ? p7_FLogsum(0.0, log(bg->omega) + hit->dcl[d].domcorrection) : 0.0); 
       *  hit->dcl[d].bitscore = (hit->dcl[d].bitscore - (nullsc + hit->dcl[d].dombias)) / eslCONST_LOG2; 
       *  hit->dcl[d].pvalue   = esl_exp_surv (hit->dcl[d].bitscore,  om->evparam[p7_FTAU], om->evparam[p7_FLAMBDA]);
       *  
       *  and here is the same code, simplified with our different names for the variables, etc 
       * (we don't use hit->dcl the way p7_pipeline does after this):  */
      env_sc            = env_sc + (wlen - env_len) * log((float) wlen / (float) (wlen+3)); /* NATS, for the moment... */
      env_edefbias      = cur_do_null2 ? p7_FLogsum(0.0, log(bg->omega) + pli->ddef->dcl[d].domcorrection) : 0.0; /* NATS, and will stay so */
      env_sc_for_pvalue = (env_sc - (nullsc + env_edefbias)) / eslCONST_LOG2; /* now BITS, as it should be */

      if(use_Rgm) env_sc_for_pvalue += Rgm_correction / eslCONST_LOG2; /* glocal env def penalized 0. for ends and log(1/Lgm->M) for begins into any state */
      if(use_Lgm) env_sc_for_pvalue += Lgm_correction / eslCONST_LOG2; /* glocal env def penalized 0. for ends and 0. for begins into M1 */

      if     (do_local_envdef)                 P = esl_exp_surv (env_sc_for_pvalue,  p7_evparam[CM_p7_LFTAU], p7_evparam[CM_p7_LFLAMBDA]);
      else if(use_Tgm || use_Rgm || use_Lgm)   P = esl_exp_surv (env_sc_for_pvalue,  trunc_mu,                trunc_lambda);
      else                                     P = esl_exp_surv (env_sc_for_pvalue,  p7_evparam[CM_p7_GFMU],  p7_evparam[CM_p7_GFLAMBDA]);
      /***************************************************/
      
      /* check if we can skip this envelope based on its P-value */
      if(P > cur_F5) {
	if(pli->ddef->dcl[d].ad) p7_alidisplay_Destroy(pli->ddef->dcl[d].ad);
	continue;
      }

#if eslDEBUGLEVEL >= 2
      printf("#DEBUG: SURVIVOR envelope     [%10" PRId64 "..%10" PRId64 "] survived F5       %6.2f bits  P %g\n", pli->ddef->dcl[d].ienv + ws[i] - 1, pli->ddef->dcl[d].jenv + ws[i] - 1, env_sc_for_pvalue, P);
#endif
      pli->acct[pli->cur_pass_idx].n_past_edef++;
      pli->acct[pli->cur_pass_idx].pos_past_edef += env_len;

      /* if we're doing a bias filter on envelopes - check if we skip envelope due to that */
      if(cur_do_edefbias) {
	/* calculate bias filter score for entire window 
	 * may want to test alternative strategies in the future.
	 */
	p7_bg_FilterScore(bg, seq->dsq, wlen, &filtersc);
	env_sc_for_pvalue = (env_sc - filtersc) / eslCONST_LOG2;
	
	if(use_Rgm) env_sc_for_pvalue += Rgm_correction / eslCONST_LOG2; /* glocal env def penalized 0. for ends and log(1/Lgm->M) for begins into any state */
	if(use_Lgm) env_sc_for_pvalue += Lgm_correction / eslCONST_LOG2; /* glocal env def penalized 0. for ends and 0. for begins into M1 */

	if     (do_local_envdef)                 P = esl_exp_surv (env_sc_for_pvalue,  p7_evparam[CM_p7_LFTAU], p7_evparam[CM_p7_LFLAMBDA]);
	else if(use_Tgm || use_Rgm || use_Lgm)   P = esl_exp_surv (env_sc_for_pvalue,  trunc_mu,                trunc_lambda);
	else                                     P = esl_exp_surv (env_sc_for_pvalue,  p7_evparam[CM_p7_GFMU],  p7_evparam[CM_p7_GFLAMBDA]);
	if(P > pli->F5b) { 
	  if(pli->ddef->dcl[d].ad) p7_alidisplay_Destroy(pli->ddef->dcl[d].ad);
	  continue;
	}
      }
#if eslDEBUGLEVEL >= 2
      printf("#DEBUG: SURVIVOR envelope     [%10" PRId64 "..%10" PRId64 "] survived F5-bias  %6.2f bits  P %g\n", pli->ddef->dcl[d].ienv + ws[i] - 1, pli->ddef->dcl[d].jenv + ws[i] - 1, env_sc_for_pvalue, P);
#endif
      pli->acct[pli->cur_pass_idx].n_past_edefbias++;
      pli->acct[pli->cur_pass_idx].pos_past_edefbias += env_len;
	
      if(pli->do_time_F5) { continue; }

      /* if we get here, the envelope has survived, add it to the growing list */
      if((nenv+1) == nenv_alloc) {
	      nenv_alloc *= 2;
	      ESL_RALLOC(es, p, sizeof(int64_t) * nenv_alloc);
	      ESL_RALLOC(ee, p, sizeof(int64_t) * nenv_alloc);
        ESL_RALLOC(eb, p, sizeof(float)   * nenv_alloc);
        ESL_RALLOC(ead, p, sizeof(P7_ALIDISPLAY *) * nenv_alloc);
        if(pli->do_p7deltrigger) ESL_RALLOC(pli->p7env_delta_pre, p, sizeof(float) * nenv_alloc);
        if(hmmonly_glocal)       ESL_RALLOC(pli->p7env_bias,      p, sizeof(float)   * nenv_alloc);
        if(hmmonly_glocal)       ESL_RALLOC(pli->p7env_winoff,    p, sizeof(int64_t) * nenv_alloc);
        ESL_RALLOC(em, p, sizeof(int) * nenv_alloc); /* issue #50 / brief 26_0316-034 */
      }
      /* Define envelope to search with CM */
      es[nenv] = pli->ddef->dcl[d].ienv + ws[i] - 1;
      ee[nenv] = pli->ddef->dcl[d].jenv + ws[i] - 1;
      eb[nenv] = env_sc_for_pvalue;
      ead[nenv] = pli->ddef->dcl[d].ad;
      pli->ddef->dcl[d].ad = NULL;
      /* --p7deltrigger: store per-envelope delta now while window gFwd scores are valid */
      if(pli->do_p7deltrigger) pli->p7env_delta_pre[nenv] = pli->p7_fwdsc_unbanded - pli->p7_fwdsc;
      if(hmmonly_glocal)       pli->p7env_bias[nenv]      = env_edefbias / eslCONST_LOG2; /* bits, like a CM hit's null3 bias */
      if(hmmonly_glocal)       pli->p7env_winoff[nenv]    = ws[i] - 1;
      /* issue #50 (brief 26_0316-034): remember whether this envelope came from a merged window */
      em[nenv] = FALSE; /* set below if it overlaps a sibling envelope from this window */
      /* --p7post_cp9b: precompute pn bands now while gxfb/gxbb are valid for window i.
       * At CYK dispatch time, all windows have been processed and pli->gxfb/gxbb/p7bnd
       * would only reflect the last window; storing per-envelope here fixes that.
       * issue #50: skip for merged windows (win_is_merged) — those ran unbanded, so
       * gxfb/gxbb/p7bnd don't correspond to this window; leaving no pn-band precompute
       * makes the CYK dispatch re-derive per-envelope vitband bands (each envelope is a
       * single resolved hit there, so vitband is correct for it). */
      if((! win_is_merged) && pli->do_p7post_cp9b && pli->gxfb != NULL && pli->gxbb != NULL && pli->p7bnd != NULL) {
	int pn_M    = pli->p7bnd->M;
	int pn_envL = (int)(ee[nenv] - es[nenv] + 1);
	int pn_new_alloc;
	/* If M changed (different CM in SCAN mode), discard old storage */
	if(pn_M != pli->p7pn_M && pli->p7pn_M != 0) {
	  free(pli->p7pn_es);    pli->p7pn_es    = NULL;
	  free(pli->p7pn_ee);    pli->p7pn_ee    = NULL;
	  free(pli->p7pn_pass);  pli->p7pn_pass  = NULL;
	  free(pli->p7pn_min_m); pli->p7pn_min_m = NULL;
	  free(pli->p7pn_max_m); pli->p7pn_max_m = NULL;
	  free(pli->p7pn_min_i); pli->p7pn_min_i = NULL;
	  free(pli->p7pn_max_i); pli->p7pn_max_i = NULL;
	  free(pli->p7pn_min_d); pli->p7pn_min_d = NULL;
	  free(pli->p7pn_max_d); pli->p7pn_max_d = NULL;
	  if(pli->p7pn_pocc) { free(pli->p7pn_pocc); pli->p7pn_pocc = NULL; }
	  pli->p7pn_nenv_alloc = 0;
	  pli->p7pn_nenv       = 0;
	}
	pli->p7pn_M = pn_M;
	/* Grow flat storage if needed */
	if(pli->p7pn_nenv >= pli->p7pn_nenv_alloc) {
	  pn_new_alloc = ESL_MAX(pli->p7pn_nenv_alloc * 2, 8);
	  ESL_REALLOC(pli->p7pn_es,    sizeof(int64_t) * pn_new_alloc);
	  ESL_REALLOC(pli->p7pn_ee,    sizeof(int64_t) * pn_new_alloc);
	  ESL_REALLOC(pli->p7pn_pass,  sizeof(int)     * pn_new_alloc);
	  ESL_REALLOC(pli->p7pn_min_m, sizeof(int) * pn_new_alloc * (pn_M+1));
	  ESL_REALLOC(pli->p7pn_max_m, sizeof(int) * pn_new_alloc * (pn_M+1));
	  ESL_REALLOC(pli->p7pn_min_i, sizeof(int) * pn_new_alloc * (pn_M+1));
	  ESL_REALLOC(pli->p7pn_max_i, sizeof(int) * pn_new_alloc * (pn_M+1));
	  ESL_REALLOC(pli->p7pn_min_d, sizeof(int) * pn_new_alloc * (pn_M+1));
	  ESL_REALLOC(pli->p7pn_max_d, sizeof(int) * pn_new_alloc * (pn_M+1));
	  ESL_REALLOC(pli->p7pn_pocc,  sizeof(float) * pn_new_alloc * (pn_M+1));
	  pli->p7pn_nenv_alloc = pn_new_alloc;
	}
	{ int pn_e = pli->p7pn_nenv;
	  pli->p7pn_es[pn_e]   = es[nenv];
	  pli->p7pn_ee[pn_e]   = ee[nenv];
	  pli->p7pn_pass[pn_e] = pli->cur_pass_idx;
	  if (pli->p7post_tau > 0.0f) {
	    if ((status = p7banded_post_to_pn_bands_tau(pli->gxfb, pli->gxbb, pli->p7_fwdsc,
					  pli->p7bnd, pli->p7_window_start, pn_M,
					  (int)es[nenv], (int)ee[nenv], pli->p7post_tau, pn_envL,
					  &pli->p7pn_min_m[pn_e*(pn_M+1)],
					  &pli->p7pn_max_m[pn_e*(pn_M+1)],
					  &pli->p7pn_min_i[pn_e*(pn_M+1)],
					  &pli->p7pn_max_i[pn_e*(pn_M+1)],
					  &pli->p7pn_min_d[pn_e*(pn_M+1)],
					  &pli->p7pn_max_d[pn_e*(pn_M+1)],
					  pli->do_pnmono, pli->do_pnmono_print)) != eslOK)
	      ESL_FAIL(status, pli->errbuf, "p7banded_post_to_pn_bands_tau() failed");
	    /* Tau variant does not compute pocc; mark this env's pocc as unset
	     * so dispatch falls back to the extent-based sp/ep collapse. */
	    { int kp; for(kp = 0; kp <= pn_M; kp++) pli->p7pn_pocc[pn_e*(pn_M+1)+kp] = -1.0f; }
	  } else {
	    if ((status = p7banded_post_to_pn_bands(pli->gxfb, pli->gxbb, pli->p7_fwdsc,
				      pli->p7bnd, pli->p7_window_start, pn_M,
				      (int)es[nenv], (int)ee[nenv], pli->p7post_thresh, pn_envL,
				      &pli->p7pn_min_m[pn_e*(pn_M+1)],
				      &pli->p7pn_max_m[pn_e*(pn_M+1)],
				      &pli->p7pn_min_i[pn_e*(pn_M+1)],
				      &pli->p7pn_max_i[pn_e*(pn_M+1)],
				      &pli->p7pn_min_d[pn_e*(pn_M+1)],
				      &pli->p7pn_max_d[pn_e*(pn_M+1)],
				      &pli->p7pn_pocc [pn_e*(pn_M+1)],
				      pli->do_pnmono, pli->do_pnmono_print)) != eslOK)
	      ESL_FAIL(status, pli->errbuf, "p7banded_post_to_pn_bands() failed");
	  }
	  pli->p7pn_nenv++;
	}
      }
      nenv++;
    }

    /* issue #50 (brief 26_0316-034): narrow the merged-window flag.
     * A merged window is only DANGEROUS when the unbanded multihit domaindef
     * returned two envelopes that overlap each other: the per-envelope vitband
     * bands pin the weaker copy's CM parse to its envelope start, so its hit
     * overlaps the stronger sibling's hit and overlap removal deletes it. A
     * merged window whose envelopes are disjoint (very often just one envelope)
     * cannot lose a hit this way, and forcing standard cp9 bands on it is pure
     * cost -- and can itself be a sensitivity loss, since unbanded envelope
     * handling is NOT universally better than banded (it fragments a degraded
     * single copy). So flag only envelopes that overlap a sibling from the same
     * window. */
    if(win_is_merged) {
      int ka, kb;
      for(ka = nenv_win_first; ka < nenv; ka++) {
        for(kb = nenv_win_first; kb < nenv; kb++) {
          if(ka == kb) continue;
          if(es[ka] <= ee[kb] && ee[ka] >= es[kb]) { em[ka] = TRUE; break; }
        }
      }
    }

    pli->ddef->ndom = 0; /* reset for next use */
  }

  /* clean up, set return variables, and return */
  if(seq    != NULL) esl_sq_Destroy(seq);
  if(own_ws != NULL) free(own_ws);
  if(own_we != NULL) free(own_we);
  if(own_nm != NULL) free(own_nm);
  if(own_pc != NULL) free(own_pc);

  *ret_es   = es;
  *ret_ee   = ee;
  *ret_eb   = eb;
  *ret_ead  = ead;
  *ret_em   = em;   /* issue #50 */
  *ret_nenv = nenv;

  if (stg_watch) esl_stopwatch_Destroy(stg_watch);
  return eslOK;

 ERROR:
  if (em) free(em);   /* issue #50 */
  if (own_ws) free(own_ws);
  if (own_we) free(own_we);
  if (own_nm) free(own_nm);
  if (own_pc) free(own_pc);
  if (stg_watch) esl_stopwatch_Destroy(stg_watch);
  ESL_EXCEPTION(eslEMEM, "Error: out of memory");
}

/* Function:  pli_cyk_env_filter()
 * Synopsis:  Given envelopes defined by an HMM, use CYK as a filter.
 * Incept:    EPN, Thu Mar  1 12:03:09 2012
 *
 * Purpose:   For each envelope x, from <es[x]>..<ee[x]>, run 
 *            CYK to see if any hits above threshold exist, if so
 *            the hit will survive the filter. 
 *
 *            In a normal pipeline run, this function call should be
 *            just after a call to pli_p7_env_def().
 *
 *            This function is similar to pli_cyk_seq_filter(), but
 *            differs in that it takes as input envelope boundaries
 *            defined by an HMM as input, while cyk_seq_filter() takes
 *            as input full length sequences that have not been
 *            analyzed with an HMM.
 *
 *            If pli->mode is CM_SCAN_MODELS, it's possible that we
 *            haven't yet read our CM from the file. This is true when
 *            (*opt_cm == NULL). If so, we read the CM from the file
 *            after positioning it to position <cm_offset> and
 *            configure the CM after setting cm->config_opts to
 *            <pli->cm_config_opts>. 
 *
 * Returns:   <eslOK> on success. If a significant hit is obtained,
 *            its information is added to the growing <hitlist>.
 *
 *            <eslEINVAL> if (in a scan pipeline) we're supposed to
 *            set GA/TC/NC bit score thresholds but the model doesn't
 *            have any.
 *
 * Throws:    <eslEMEM> on allocation failure.
 */
int
pli_cyk_env_filter(CM_PIPELINE *pli, off_t cm_offset, const ESL_SQ *sq, int64_t *p7es, int64_t *p7ee, float *p7eb, int *p7em, float *p7_evparam, int np7env, CM_t **opt_cm,
		    int64_t **ret_es, int64_t **ret_ee, int *ret_nenv)
{
  int              status;
  float            sc;                     /* bit score */
  double           P;                      /* P-value of a hit */
  int              i, si;                  /* counters */
  double           save_tau;               /* CM's tau upon entering function */
  int64_t          cyk_envi, cyk_envj;     /* cyk_envi..cyk_envj is new envelope as defined by CYK hits */
  float            cyk_env_cutoff;         /* bit score cutoff for envelope redefinition */
  CM_t            *cm = NULL;              /* ptr to *opt_cm, for convenience only */
  int              qdbidx;                 /* scan matrix qdb idx, defined differently for filter and final round */

  int             *i_surv = NULL;          /* [0..i..np7env-1], TRUE if hit i survived CYK filter, FALSE if not */
  int64_t          nenv = 0;               /* number of hits that survived CYK filter */
  int64_t         *es = NULL;              /* [0..si..nenv-1] start posn of surviving envelope si */
  int64_t         *ee = NULL;              /* [0..si..nenv-1] end   posn of surviving envelope si */
  int              enforce_i0;             /* TRUE if first nt must be included in eventual parsetree */
  int              enforce_j0;             /* TRUE if final nt must be included in eventual parsetree */
  float           *f6pval_tmp  = NULL;     /* [0..i..np7env-1] per-input-envelope F6 P-value, for --p7deltrigger */
  float           *f6delta_tmp = NULL;     /* [0..i..np7env-1] per-input-envelope gFwd delta, for --p7deltrigger */

  if (sq->n == 0)  return eslOK;    /* silently skip length 0 seqs; they'd cause us all sorts of weird problems */
  if (np7env == 0) return eslOK;    /* if there's no envelopes to search in, return */

  /* if we're in SCAN mode, and we don't yet have a CM, read it and configure it */
  if (pli->mode == CM_SCAN_MODELS && (*opt_cm == NULL)) { 
    if((status = pli_scan_mode_read_cm(pli, cm_offset, 
				       NULL, 0, /* p7_evparam, p7_max_length: irrelevant because pli->do_hmmonly_cur is FALSE */
				       opt_cm)) != eslOK) return status;
  }
  else { /* *opt_cm should be valid */
    if(opt_cm == NULL || *opt_cm == NULL) ESL_FAIL(eslEINCOMPAT, pli->errbuf, "Entered pli_final_stage() with invalid CM"); 
  }
  cm = *opt_cm;
  save_tau = cm->tau;

  /* F6 CYK scan uses el_scA[d] directly; alpha[cm->M] EL deck is never read.
   * Skip EL deck allocation for all F6 (and subsequent F7) dispatch calls.
   * pli_final_stage() restores the flag before per-hit OptAcc alignment. */
  cm->hb_mx->omit_el_deck = 1;

  enforce_i0 = cm_pli_PassEnforcesFirstRes(pli->cur_pass_idx) ? TRUE : FALSE;
  enforce_j0 = cm_pli_PassEnforcesFinalRes(pli->cur_pass_idx) ? TRUE : FALSE;

  ESL_ALLOC(i_surv, sizeof(int) * np7env);
  esl_vec_ISet(i_surv, np7env, FALSE);

  /* --p7deltrigger: per-input-envelope F6 P-value/delta storage; survivors compacted to pli->f6_pvalA/f6_deltaA below */
  if(pli->do_p7deltrigger) {
    ESL_ALLOC(f6pval_tmp, sizeof(float) * np7env);
    esl_vec_FSet(f6pval_tmp, np7env, 1.0f);
    ESL_ALLOC(f6delta_tmp, sizeof(float) * np7env);
    if(pli->p7env_delta_pre != NULL) esl_vec_FCopy(pli->p7env_delta_pre, np7env, f6delta_tmp);
    else                              esl_vec_FSet(f6delta_tmp, np7env, 0.0f);
  }

  /* --cykbands: per-envelope temporary parsetree storage; survivors copied to pli->cyk_envtreeA below */
  Parsetree_t **trA_tmp     = NULL;
  int64_t      *trA_tmp_es  = NULL;
  int64_t      *trA_tmp_ee  = NULL;
  if(pli->do_cykbands) {
    ESL_ALLOC(trA_tmp,    sizeof(Parsetree_t *) * np7env);
    ESL_ALLOC(trA_tmp_es, sizeof(int64_t)       * np7env);
    ESL_ALLOC(trA_tmp_ee, sizeof(int64_t)       * np7env);
    int ti; for(ti = 0; ti < np7env; ti++) { trA_tmp[ti] = NULL; trA_tmp_es[ti] = -1; trA_tmp_ee[ti] = -1; }
  }


  /* Determine bit score cutoff for CYK envelope redefinition, any
   * residue that exists in a CYK hit that reaches this threshold will
   * be included in the redefined envelope, any that doesn't will not
   * be.
   */
  ExpInfo_t **fcyk_expA = cm_pli_ExpInfoA(pli, cm); /* on-set, or off-set under --nonull3 (briefs 26_0422-053/26_0422-069) */
  cyk_env_cutoff = fcyk_expA[pli->fcyk_cm_exp_mode]->mu_extrap + (log(pli->F6env) / (-1 * fcyk_expA[pli->fcyk_cm_exp_mode]->lambda));

#if eslDEBUGLEVEL >= 2
  printf("#DEBUG:\n#DEBUG: PIPELINE EnvCYKFilter() %s  %" PRId64 " residues\n", sq->name, sq->n);
#endif

  for (i = 0; i < np7env; i++) {
#if eslDEBUGLEVEL >= 2
    printf("#DEBUG:\n#DEBUG: SURVIVOR Envelope %5d [%10ld..%10ld] being passed to EnvCYKFilter   pass: %" PRId64 "\n", i, p7es[i], p7ee[i], pli->cur_pass_idx);
#endif
    cm->search_opts  = pli->fcyk_cm_search_opts;
    cm->tau          = pli->fcyk_tau;
    qdbidx           = (cm->search_opts & CM_SEARCH_NONBANDED) ? SMX_NOQDB : SMX_QDB1_TIGHT;

    /* --cykbands: decide whether this envelope is high-confidence enough
     * (based on F5 bit score / P-value) that we can skip the plain CYK pass
     * and run FastCYKScanHB_shmx directly. The F5 bit score is in p7eb[i]
     * (set by pli_p7_env_def), and the P-value is computed using the same
     * exponential params used for the F5 threshold check. We treat an
     * envelope as "guaranteed survivor" if its F5 P-value is much smaller
     * than the F6 threshold (since F6 score typically tracks F5 score for
     * real hits). */
    int high_conf = FALSE;
    if(pli->do_cykbands && p7eb != NULL && p7_evparam != NULL) {
      float f5_pval;
      if(pli->cur_pass_idx == PLI_PASS_STD_ANY)
        f5_pval = esl_exp_surv(p7eb[i], p7_evparam[CM_p7_GFMU],  p7_evparam[CM_p7_GFLAMBDA]);
      else
        f5_pval = esl_exp_surv(p7eb[i], p7_evparam[CM_p7_LFTAU], p7_evparam[CM_p7_LFLAMBDA]);
      /* Threshold: F5 P-value <= 1e-10.  Empirically derived from rmark4
       * (analysis script binned envelopes by F5 P-value and measured F6
       * pass-rate): bucket -10 has ~93% pass, bucket -15 has ~100%, but
       * the cost of a wrong guess (one wasted shmx call) is small, so
       * 1e-10 strikes the right balance. */
      if(f5_pval <= 1e-10) high_conf = TRUE;
    }

    /* Tell dispatch whether to call FastCYKScanHB_shmx (yields parsetree
     * via pli->last_dispatch_tr) instead of plain FastCYKScanHB. */
    pli->cykbands_high_conf = high_conf;
    /* issue #50 (brief 26_0316-034) */
    pli->cur_env_merged = (p7em != NULL) ? p7em[i] : FALSE;
    status = pli_dispatch_cm_search(pli, cm, sq->dsq, p7es[i], p7ee[i], NULL, 0., cyk_env_cutoff, qdbidx, &sc,
                                    (pli->do_fcykenv) ? &cyk_envi : NULL,
                                    (pli->do_fcykenv) ? &cyk_envj : NULL);
    pli->cur_env_merged = FALSE;
    pli->cykbands_high_conf = FALSE;
    pli->stg_time_F6_cp9bands += pli->last_dispatch_cp9bands;
    pli->stg_time_F6_cykdp    += pli->last_dispatch_dp;

    if(status == eslERANGE) {
      pli->acct[pli->cur_pass_idx].n_overflow_fcyk++;
      if(pli->last_dispatch_tr) { FreeParsetree(pli->last_dispatch_tr); pli->last_dispatch_tr = NULL; }
      continue; /* skip envelopes that would require too big of a HMM banded matrix */
    }
    else if(status != eslOK) return status;

    P = esl_exp_surv(sc, fcyk_expA[pli->fcyk_cm_exp_mode]->mu_extrap, fcyk_expA[pli->fcyk_cm_exp_mode]->lambda);
    if(f6pval_tmp) f6pval_tmp[i] = (float)P;

    if (P > pli->F6) {
      if(pli->last_dispatch_tr) { FreeParsetree(pli->last_dispatch_tr); pli->last_dispatch_tr = NULL; }
      continue;
    }

    i_surv[i] = TRUE;
    nenv++;
    /* update envelope boundaries, if nec */
    if(pli->do_fcykenv && (cyk_envi != -1 && cyk_envj != -1)) {
      if(! enforce_i0) { p7es[i] = cyk_envi; }
      if(! enforce_j0) { p7ee[i] = cyk_envj; }
    }

    /* --cykbands: recover the F6 CYK parsetree.
     * - High-confidence path: dispatch already ran shmx, parsetree is in
     *   pli->last_dispatch_tr (from the original p7es..p7ee range, before
     *   redefinition). Just adopt it.
     * - Borderline path: run a second FastCYKScanHB_shmx on the (possibly
     *   redefined) envelope range to recover the parsetree. */
    if(pli->do_cykbands) {
      if(pli->last_dispatch_tr != NULL) {
        /* High-conf: parsetree from the dispatch shmx pass.
         * trA_tmp_es/ee is the ORIGINAL envelope (pre-redefinition) since
         * that's what shmx ran on. */
        trA_tmp[i]    = pli->last_dispatch_tr;
        trA_tmp_es[i] = (pli->do_fcykenv && cyk_envi != -1) ? cyk_envi : p7es[i];
        trA_tmp_ee[i] = (pli->do_fcykenv && cyk_envj != -1) ? cyk_envj : p7ee[i];
        /* Note: shmx scan range was the wider pre-redef envelope, but the
         * parsetree itself spans only the best (j,d) sub-range, which is
         * exactly the post-redef range. So shifting/storing as post-redef
         * envelope is correct. */
        pli->last_dispatch_tr = NULL;
      }
      else {
        Parsetree_t *new_tr = NULL;
        float dummy_sc;
        float local_mxsize_limit = (pli->mxsize_set) ? pli->mxsize_limit : pli_mxsize_limit_from_W(cm->W);
        int   tr_status = FastCYKScanHB_shmx(cm, pli->errbuf, cm->hb_mx, cm->hb_shmx, local_mxsize_limit,
                                             sq->dsq, p7es[i], p7ee[i], 0., NULL, pli->do_null3,
                                             0., NULL, NULL, &new_tr, &dummy_sc);
        if(tr_status == eslOK && new_tr != NULL) {
          trA_tmp[i]    = new_tr;
          trA_tmp_es[i] = p7es[i];
          trA_tmp_ee[i] = p7ee[i];
        }
      }
    }


#if eslDEBUGLEVEL >= 2
    printf("#DEBUG: SURVIVOR envelope     [%10" PRId64 "..%10" PRId64 "] survived EnvCYKFilter       %6.2f bits  P %g\n", p7es[i], p7ee[i], sc, P);
#endif
  }
  /* create list of surviving envelopes */
  /* Reset any per-pipeline cyk_envtreeA from a previous sequence */
  if(pli->cyk_envtreeA) {
    int ti;
    for(ti = 0; ti < pli->cyk_envtreeA_n; ti++) if(pli->cyk_envtreeA[ti]) FreeParsetree(pli->cyk_envtreeA[ti]);
    free(pli->cyk_envtreeA);    pli->cyk_envtreeA    = NULL;
    free(pli->cyk_envtreeA_es); pli->cyk_envtreeA_es = NULL;
    free(pli->cyk_envtreeA_ee); pli->cyk_envtreeA_ee = NULL;
    pli->cyk_envtreeA_n = 0;
  }
  /* Reset any per-pipeline f6_pvalA/f6_deltaA from a previous sequence */
  if(pli->f6_pvalA)  { free(pli->f6_pvalA);  pli->f6_pvalA  = NULL; pli->f6_pvalA_n  = 0; }
  if(pli->f6_deltaA) { free(pli->f6_deltaA); pli->f6_deltaA = NULL; pli->f6_deltaA_n = 0; }
  /* issue #50 (brief 26_0316-034): reset compacted merged-window flags from a previous call */
  if(pli->f7env_merged) { free(pli->f7env_merged); pli->f7env_merged = NULL; pli->f7env_merged_n = 0; }
  if(nenv > 0) {
    ESL_ALLOC(es, sizeof(int64_t) * nenv);
    ESL_ALLOC(ee, sizeof(int64_t) * nenv);
    if(pli->do_cykbands) {
      ESL_ALLOC(pli->cyk_envtreeA,    sizeof(Parsetree_t *) * nenv);
      ESL_ALLOC(pli->cyk_envtreeA_es, sizeof(int64_t)       * nenv);
      ESL_ALLOC(pli->cyk_envtreeA_ee, sizeof(int64_t)       * nenv);
      pli->cyk_envtreeA_n = nenv;
    }
    if(pli->do_p7deltrigger) {
      ESL_ALLOC(pli->f6_pvalA,  sizeof(float) * nenv);
      pli->f6_pvalA_n  = (int)nenv;
      ESL_ALLOC(pli->f6_deltaA, sizeof(float) * nenv);
      pli->f6_deltaA_n = (int)nenv;
    }
    /* issue #50 (brief 26_0316-034) */
    ESL_ALLOC(pli->f7env_merged, sizeof(int) * nenv);
    pli->f7env_merged_n = (int)nenv;
    si = 0;
    for(i = 0; i < np7env; i++) {
      if(i_surv[i]) {
	es[si] = p7es[i];
	ee[si] = p7ee[i];
	pli->acct[pli->cur_pass_idx].n_past_cyk++;
	pli->acct[pli->cur_pass_idx].pos_past_cyk += ee[si] - es[si] + 1;
	if(pli->do_cykbands) {
	  pli->cyk_envtreeA[si]    = trA_tmp ? trA_tmp[i]    : NULL;
	  pli->cyk_envtreeA_es[si] = trA_tmp ? trA_tmp_es[i] : -1;
	  pli->cyk_envtreeA_ee[si] = trA_tmp ? trA_tmp_ee[i] : -1;
	  if(trA_tmp) trA_tmp[i] = NULL; /* ownership transferred */
	}
	if(pli->f6_pvalA)  pli->f6_pvalA[si]  = f6pval_tmp  ? f6pval_tmp[i]  : 1.0f;
	if(pli->f6_deltaA) pli->f6_deltaA[si] = f6delta_tmp ? f6delta_tmp[i] : 0.0f;
	/* issue #50 (brief 26_0316-034) */
	pli->f7env_merged[si] = (p7em != NULL) ? p7em[i] : FALSE;
	si++;
      }
    }
  }
  /* free any unconsumed temp parsetrees (shouldn't happen, but safety) */
  if(trA_tmp) {
    int ti; for(ti = 0; ti < np7env; ti++) if(trA_tmp[ti]) FreeParsetree(trA_tmp[ti]);
    free(trA_tmp); free(trA_tmp_es); free(trA_tmp_ee);
  }
  if(f6pval_tmp)  { free(f6pval_tmp);  f6pval_tmp  = NULL; }
  if(f6delta_tmp) { free(f6delta_tmp); f6delta_tmp = NULL; }
  cm->tau = save_tau;
  if(i_surv != NULL) free(i_surv);
  *ret_es   = es;
  *ret_ee   = ee;
  *ret_nenv = nenv;

  return eslOK;

 ERROR:
  cm->tau = save_tau;
  if(i_surv != NULL) free(i_surv);
  if(es     != NULL) free(es);
  if(ee     != NULL) free(ee);
  *ret_es   = NULL;
  *ret_ee   = NULL;
  *ret_nenv = 0;
  ESL_FAIL(status, pli->errbuf, "out of memory");
}


/* Function:  pli_cyk_seq_filter()
 * Synopsis:  Given a sequence, use CYK as a filter and to define
 *            surviving windows.
 *
 * Incept:    EPN, Thu Mar  1 12:03:09 2012
 *
 * Purpose:   Run scanning CYK to see if any hits in <dsq> above 
 *            threshold exist. Then append adjacent residues to
 *            all such hits, merge those that overlap, and return
 *            information on the number of resulting windows and
 *            the locations of those windows in <ret_nwin>, <ret_ws>
 *            and <ret_we>.
 *
 *            This function is only called in a pipeline run if
 *            HMMs were not used to define envelopes, so when used
 *            it is the first stage of the pipeline. 
 *
 *            This function is similar to pli_cyk_env_filter(), but
 *            differs in that it takes as input a single full length
 *            sequences, while EnvCYKFilter takes as input envelopes
 *            defined by an HMM filter.
 *
 *            If pli->mode is CM_SCAN_MODELS, it's possible that we
 *            haven't yet read our CM from the file. This is true when
 *            (*opt_cm == NULL). If so, we read the CM from the file
 *            after positioning it to position <cm_offset> and
 *            configure the CM after setting cm->config_opts to
 *            <pli->cm_config_opts>. 
 *
 * Returns:   <eslOK> on success. If a significant hit is obtained,
 *            its information is added to the growing <hitlist>.
 *
 *            <eslEINVAL> if (in a scan pipeline) we're supposed to
 *            set GA/TC/NC bit score thresholds but the model doesn't
 *            have any.
 *
 * Throws:    <eslEMEM> on allocation failure.
 */
int
pli_cyk_seq_filter(CM_PIPELINE *pli, off_t cm_offset, const ESL_SQ *sq, CM_t **opt_cm, int64_t **ret_ws, int64_t **ret_we, int *ret_nwin)
{
  int              status;
  float            sc;                     /* bit score */
  double           save_tau;               /* CM's tau upon entering function */
  float            cutoff;                 /* CYK bit score cutoff, anything above this survives */
  CM_t            *cm = NULL;              /* ptr to *opt_cm, for convenience only */
  int              qdbidx;                 /* scan matrix qdb idx, defined differently for filter and final round */
  CM_TOPHITS      *sq_hitlist = NULL;      /* hits found in sq, local to this function */
  int              do_merge;               /* TRUE to merge overlapping windows at end of function */
  int              h;                      /* counter over hits */

  int64_t          nwin = 0;               /* number of windows that survived CYK filter */
  int64_t         *ws = NULL;              /* [0..i..nwin-1] start posn of surviving window i */
  int64_t         *we = NULL;              /* [0..i..nwin-1] end   posn of surviving window i */
  int              alloc_size = 1000;      /* chunk size for allocating ws, we */
  int              nwin_alloc = 0;         /* current size of ws, we */
  int64_t          iwin, jwin;             /* start, stop positions of a window */
  int64_t          next_iwin;              /* start position of next window */

  if (sq->n == 0) return eslOK;    /* silently skip length 0 seqs; they'd cause us all sorts of weird problems */

  if(pli->fcyk_cm_search_opts & CM_SEARCH_HBANDED) ESL_FAIL(eslEINCOMPAT, pli->errbuf, "pli_cyk_seq_filter() trying to use HMM bands");

  /* if we're in SCAN mode, and we don't yet have a CM, read it and configure it */
  if (pli->mode == CM_SCAN_MODELS && (*opt_cm == NULL)) { 
    if((status = pli_scan_mode_read_cm(pli, cm_offset, 
				       NULL, 0, /* p7_evparam, p7_max_length: irrelevant because pli->do_hmmonly_cur is FALSE */
				       opt_cm)) != eslOK) return status;
  }
  else { /* *opt_cm should be valid */
    if(opt_cm == NULL || *opt_cm == NULL) ESL_FAIL(eslEINCOMPAT, pli->errbuf, "Entered pli_final_stage() with invalid CM"); 
  }
  cm = *opt_cm;

  cm->search_opts = pli->fcyk_cm_search_opts;
  save_tau        = cm->tau;
  cm->tau         = pli->fcyk_tau;
  qdbidx          = (cm->search_opts & CM_SEARCH_NONBANDED) ? SMX_NOQDB : SMX_QDB1_TIGHT;
  ExpInfo_t **fcyk_expA = cm_pli_ExpInfoA(pli, cm); /* on-set, or off-set under --nonull3 (briefs 26_0422-053/26_0422-069) */
  cutoff          = fcyk_expA[pli->fcyk_cm_exp_mode]->mu_extrap + (log(pli->F6) / (-1 * fcyk_expA[pli->fcyk_cm_exp_mode]->lambda));
  sq_hitlist      = cm_tophits_Create();
  status = pli_dispatch_cm_search(pli, cm, sq->dsq, 1, sq->n, sq_hitlist, cutoff, 0., qdbidx, &sc, NULL, NULL);
  pli->stg_time_F6_cp9bands += pli->last_dispatch_cp9bands;
  pli->stg_time_F6_cykdp    += pli->last_dispatch_dp;
  if(status == eslERANGE) ESL_FAIL(status, pli->errbuf, "pli_cyk_seq_filter(), internal error, trying to use a HMM banded matrix");
  else if(status != eslOK) return status;

  /* To be safe, we only trust that start..stop of our filter-passing
   * hit is within the real hit, so we add (W-1) to start point i and
   * subtract (W-1) from j, and treat this region j-(W-1)..i+(W-1) as
   * having survived the filter.  And (unless we're using HMM bands in
   * the final stage) we merge overlapping hits following this
   * addition of residues.
   */
  
  do_merge = (pli->final_cm_search_opts & CM_SEARCH_HBANDED) ? FALSE : TRUE;
  if(do_merge) { 
    /* sort hits by position, so we can merge them after padding out */
    cm_tophits_SortByPosition(sq_hitlist);
    /* any hits in sq_hitlist will be sorted by increasing end point j */
    /* cm_tophits_Dump(stdout, sq_hitlist); */
  }

  for(h = 0; h < sq_hitlist->N; h++) { 
    if(sq_hitlist->hit[h]->stop < sq_hitlist->hit[h]->start) ESL_FAIL(eslEINVAL, pli->errbuf, "pli_cyk_seq_filter() internal error: hit is in revcomp");    

    iwin = ESL_MAX(1,     sq_hitlist->hit[h]->stop  - (cm->W-1));
    jwin = ESL_MIN(sq->n, sq_hitlist->hit[h]->start + (cm->W-1));

#if eslDEBUGLEVEL >= 2
    double P = esl_exp_surv(sq_hitlist->hit[h]->score, fcyk_expA[pli->fcyk_cm_exp_mode]->mu_extrap, fcyk_expA[pli->fcyk_cm_exp_mode]->lambda);
    printf("#DEBUG: SURVIVOR window       [%10" PRId64 "..%10" PRId64 "] survived SeqCYKFilter   %6.2f bits  P %g\n", iwin, jwin, sq_hitlist->hit[h]->score, P);
#endif

    if(do_merge) { 
      if((h+1) < sq_hitlist->N) { 
	next_iwin = ((h+1) < sq_hitlist->N) ? ESL_MAX(1, sq_hitlist->hit[h+1]->stop - (cm->W-1)) : sq->n+1;
	while(next_iwin <= jwin) { /* merge hit h and h+1 */
	  h++;
	  jwin = ESL_MIN(sq->n, sq_hitlist->hit[h]->start + (cm->W-1));
	  /* printf("\t merging with hit %" PRId64 "..%" PRId64 "\n", next_iwin, jwin); */
	  next_iwin = ((h+1) < sq_hitlist->N) ? ESL_MAX(1, sq_hitlist->hit[h+1]->stop - (cm->W-1)) : sq->n+1;
	  /* if (h == tophits->N-1) (last hit) next_i will be set as sq->n+1, breaking the while() */
	}
      }
    }

    if(nwin == nwin_alloc) { 
      nwin_alloc += alloc_size;
      ESL_REALLOC(ws, sizeof(int64_t) * nwin_alloc);
      ESL_REALLOC(we, sizeof(int64_t) * nwin_alloc);
    }
    ws[nwin] = iwin;
    we[nwin] = jwin;
    nwin++;

    pli->acct[pli->cur_pass_idx].n_past_cyk++;
    pli->acct[pli->cur_pass_idx].pos_past_cyk += jwin-iwin+1;
  }
  cm->tau = save_tau;

  if(sq_hitlist != NULL) cm_tophits_Destroy(sq_hitlist);
  *ret_ws   = ws;
  *ret_we   = we;
  *ret_nwin = nwin;

  return eslOK;

 ERROR: 
  if(sq_hitlist != NULL) cm_tophits_Destroy(sq_hitlist);
  cm->tau = save_tau;
  *ret_ws   = NULL;
  *ret_we   = NULL;
  *ret_nwin = 0;
  ESL_FAIL(status, pli->errbuf, "out of memory");
}

/* Function:  pli_final_stage()
 * Synopsis:  Final stage of pipeline: Inside or CYK.
 * Incept:    EPN, Sun Nov 28 13:47:31 2010
 *
 * Purpose:   For each envelope x, from <es[x]>..<ee[x]>, run 
 *            Inside or CYK for final hit definition.
 *
 *            In a normal pipeline run, this function call should be
 *            just after a call to pli_cyk_env_filter().
 *
 *            If pli->mode is CM_SCAN_MODELS, it's possible that we
 *            haven't yet read our CM from the file. This is true when
 *            (*opt_cm == NULL). If so, we read the CM from the file
 *            after positioning it to position <cm_offset> and
 *            configure the CM after setting cm->config_opts to
 *            <pli->cm_config_opts>. 
 *
 * Returns:   <eslOK> on success. If a significant hit is obtained,
 *            its information is added to the growing <hitlist>.
 *
 *            <eslEINVAL> if (in a scan pipeline) we're supposed to
 *            set GA/TC/NC bit score thresholds but the model doesn't
 *            have any.
 *
 * Throws:    <eslEMEM> on allocation failure.
 */
int
pli_final_stage(CM_PIPELINE *pli, off_t cm_offset, const ESL_SQ *sq, int64_t *es, int64_t *ee, int nenv, CM_TOPHITS *hitlist, CM_t **opt_cm)
{
  int              status;
  CM_HIT          *hit = NULL;        /* ptr to the current hit output data   */
  float            sc;                /* bit score */
  int              i, h;              /* counters */
  int              nhit;              /* number of hits reported */
  double           save_tau;          /* CM's tau upon entering function */
  CM_t            *cm = NULL;         /* ptr to *opt_cm, for convenience only */
  CP9Bands_t      *scan_cp9b = NULL;  /* a copy of the HMM bands derived in the final CM search stage, if its HMM banded */
  int              qdbidx;            /* scan matrix qdb idx, defined differently for filter and final round */

  if (sq->n == 0) return eslOK;    /* silently skip length 0 seqs; they'd cause us all sorts of weird problems */
  if (nenv == 0)  return eslOK;    /* if there's no envelopes to search in, return */

  /* if we're in SCAN mode, and we don't yet have a CM, read it and configure it */
  if (pli->mode == CM_SCAN_MODELS && (*opt_cm == NULL)) { 
    if((status = pli_scan_mode_read_cm(pli, cm_offset, 
				       NULL, 0, /* p7_evparam, p7_max_length: irrelevant because pli->do_hmmonly_cur is FALSE */
				       opt_cm)) != eslOK) return status;
  }
  else { /* *opt_cm should be valid */
    if(opt_cm == NULL || *opt_cm == NULL) ESL_FAIL(eslEINCOMPAT, pli->errbuf, "Entered pli_final_stage() with invalid CM"); 
  }
  cm = *opt_cm;
  save_tau = cm->tau;

  for (i = 0; i < nenv; i++) {
#if eslDEBUGLEVEL >= 2
    printf("#DEBUG:\n#DEBUG: SURVIVOR Envelope %5d [%10ld..%10ld] being passed to Final stage   pass: %" PRId64 "\n", i, es[i], ee[i], pli->cur_pass_idx);
#endif
    nhit             = hitlist->N;
    cm->search_opts  = pli->final_cm_search_opts;
    cm->tau          = pli->final_tau;
    qdbidx           = (cm->search_opts & CM_SEARCH_NONBANDED) ? SMX_NOQDB : SMX_QDB2_LOOSE;

    /* F7 Inside scan also uses el_scA[d]; keep EL deck omitted for this envelope's F7 call.
     * (Previous envelope's alignment may have restored the flag to 0.) */
    cm->hb_mx->omit_el_deck = 1;

    /* --cykbands: derive cp9 HMM bands directly from F6 CYK parsetree
     * for this envelope, install into cm->cp9b, and signal dispatch to
     * skip cp9_Seq2Bands. Also redefine the F7 envelope (es[i]..ee[i])
     * to match the parsetree's span: this ensures bands frame == search
     * frame, so the cm_BandsFromParsetree "widen to 1..L" step is valid. */
    pli->use_stored_cp9b = FALSE;
    if(pli->do_cykbands && (cm->search_opts & CM_SEARCH_HBANDED) &&
       !cm_pli_PassAllowsTruncation(pli->cur_pass_idx) &&
       pli->cyk_envtreeA != NULL && i < pli->cyk_envtreeA_n &&
       pli->cyk_envtreeA[i] != NULL) {
      Parsetree_t *tr     = pli->cyk_envtreeA[i];
      int64_t      f6_es  = es[i];
      int64_t      f6_ee  = ee[i];
      /* Per-CM-state bands: derive imin/imax/jmin/jmax/hdmin/hdmax directly
       * from the parsetree, with QDB-style child-to-parent inheritance for
       * unvisited states. Avoids the HMM-node sweep contamination that
       * breaks for permuted CMs. */
      if(cm_BandsFromCYKParsetree(cm, pli->errbuf, tr,
                                  (int)f6_es, (int)f6_ee, pli->cyk_bpad,
                                  pli->do_cykbands_strict,
                                  cm->cp9b, pli->cur_pass_idx, 0) == eslOK) {
        pli->use_stored_cp9b = TRUE;
      }
    }

    /* Stage 6's per-envelope F7-only re-run trigger was removed (Stage 7).
     * The --p7deltrigger flag is still active; the escalation now happens
     * at window-level (F6+F7 re-run) in cm_Pipeline() after pli_final_stage(). */
    /* issue #50 (brief 26_0316-034) */
    pli->cur_env_merged = (pli->f7env_merged != NULL && i < pli->f7env_merged_n) ? pli->f7env_merged[i] : FALSE;
    status = pli_dispatch_cm_search(pli, cm, sq->dsq, es[i], ee[i], hitlist, pli->T, 0., qdbidx, &sc, NULL, NULL);
    pli->cur_env_merged  = FALSE;
    pli->use_stored_cp9b = FALSE;
    pli->stg_time_F7_cp9bands += pli->last_dispatch_cp9bands;
    pli->stg_time_F7_dp       += pli->last_dispatch_dp;
    if(status == eslERANGE) {
      pli->acct[pli->cur_pass_idx].n_overflow_final++;
      continue; /* skip envelopes that would require too big a HMM banded matrix */
    }
    else if(status != eslOK) return status;

    /* if we used HMM bands during the final search stage, save a copy
     * of them, we'll use it to align any hits above threshold below.
     */
    if(cm->search_opts & CM_SEARCH_HBANDED) { 
      scan_cp9b = cp9_CloneBands(cm->cp9b, pli->errbuf);
      if(scan_cp9b == NULL) return eslEMEM;
#if eslDEBUGLEVEL >= 1
      if((status = cp9_ValidateBands(cm, pli->errbuf, cm->cp9b, es[i], ee[i], cm_pli_PassAllowsTruncation(pli->cur_pass_idx))) != eslOK) return status;
      ESL_DPRINTF1(("#DEBUG: original bands validated.\n"));
      if((status = cp9_ValidateBands(cm, pli->errbuf, scan_cp9b, es[i], ee[i], cm_pli_PassAllowsTruncation(pli->cur_pass_idx))) != eslOK) return status;
      ESL_DPRINTF1(("#DEBUG: cloned bands validated.\n"));
#endif
    }
    else { 
      scan_cp9b = NULL;
    }
  
    /* Restore EL deck allocation before per-hit OptAcc alignment:
     * cm_OptAccAlignHB unconditionally reads alpha[cm->M], so cm_hb_mx_GrowTo
     * must allocate the EL deck for alignment even though F6/F7 didn't need it. */
    cm->hb_mx->omit_el_deck = 0;

    /* add info to each hit DP scanning functions didn't have access to, and align the hits if nec */
    for (h = nhit; h < hitlist->N; h++) {
      hit = &(hitlist->unsrt[h]);
      hit->cm_idx   = pli->cur_cm_idx;
      hit->clan_idx = pli->cur_clan_idx;
      hit->seq_idx  = pli->cur_seq_idx;
      hit->pass_idx = pli->cur_pass_idx;
      hit->pvalue   = esl_exp_surv(hit->score, cm_pli_ExpInfoA(pli, cm)[pli->final_cm_exp_mode]->mu_extrap, cm_pli_ExpInfoA(pli, cm)[pli->final_cm_exp_mode]->lambda);
      hit->srcL     = sq->L; /* this may be -1, in which case it will be updated by caller (cmsearch or cmscan) when full length is known */
      hit->glocal   = (pli->final_cm_exp_mode == EXP_CM_GI || pli->final_cm_exp_mode == EXP_CM_GC) ? TRUE : FALSE;

      /* initialize remaining values we don't know yet */
      hit->evalue     = 0.;
      hit->has_evalue = FALSE;
      hit->ad         = NULL;
	  
      if (pli->mode == CM_SEARCH_SEQS) { 
	if (                       (status  = esl_strdup(sq->name, -1, &(hit->name)))  != eslOK) ESL_FAIL(eslEMEM, pli->errbuf, "allocation failure");
	if (sq->acc[0]  != '\0' && (status  = esl_strdup(sq->acc,  -1, &(hit->acc)))   != eslOK) ESL_FAIL(eslEMEM, pli->errbuf, "allocation failure");
        if (sq->desc[0] != '\0' && (status  = esl_strdup(sq->desc, -1, &(hit->desc)))  != eslOK) ESL_FAIL(eslEMEM, pli->errbuf, "allocation failure");
      } 
      else {
	if ((status  = esl_strdup(cm->name, -1, &(hit->name)))  != eslOK) ESL_FAIL(eslEMEM, pli->errbuf, "allocation failure");
	if ((status  = esl_strdup(cm->acc,  -1, &(hit->acc)))   != eslOK) ESL_FAIL(eslEMEM, pli->errbuf, "allocation failure");
        if ((status  = esl_strdup(cm->desc, -1, &(hit->desc)))  != eslOK) ESL_FAIL(eslEMEM, pli->errbuf, "allocation failure");
      }
#if eslDEBUGLEVEL >= 2
      printf("#DEBUG: SURVIVOR envelope     [%10ld..%10ld] survived Inside    %6.2f bits  P %g\n", hit->start, hit->stop, hit->score, hit->pvalue);
#endif
      /* Get an alignment of the hit. 
       */
      /* check if we need to overwrite cm->cp9b with scan_cp9b
       * because alignment of previous hit modified them in previous 
       * call to pli_align_hit(). 
       */
      if(h > nhit && scan_cp9b != NULL) { 
	if(cm->cp9b != NULL) FreeCP9Bands(cm->cp9b);
	cm->cp9b = cp9_CloneBands(scan_cp9b, pli->errbuf);
	if(cm->cp9b == NULL) return status;
      }
      /*cm_hit_Dump(stdout, hit);*/

      /* Before we create the hit alignment, we do a sanity check. If
       * we used HMM bands in the final search stage, the hit
       * alignment pli_align_hit() is about to do is expected to use
       * those bands (they're in cm->cp9b). This should be true based
       * on how the cm_pipeline_Create() function created the pipeline
       * object. But since that's a complicated function thanks to the
       * litany of command-line options that affect it, we do a check
       * here to make sure.
       */
      if(scan_cp9b != NULL && (! (pli->cm_align_opts & CM_ALIGN_HBANDED))) { 
	ESL_FAIL(eslEINVAL, pli->errbuf, "used HMM bands for Inside search stage, but won't for hit alignment, this shouldn't happen");
      }
      if(scan_cp9b == NULL && (pli->cm_align_opts & CM_ALIGN_HBANDED)) { 
	ESL_FAIL(eslEINVAL, pli->errbuf, "did not use HMM bands for Inside search stage, but will for hit alignment, this shouldn't happen");
      }
      { ESL_STOPWATCH *w_aln = esl_stopwatch_Create();
        esl_stopwatch_Start(w_aln);
        if((status = pli_align_hit(pli, cm, sq, hit)) != eslOK) { esl_stopwatch_Destroy(w_aln); return status; }
        esl_stopwatch_Stop(w_aln);
        pli->stg_time_F7_aln += w_aln->elapsed;
        esl_stopwatch_Destroy(w_aln);
      }
      
      /* Finally, if we're using model-specific bit score thresholds,
       * determine if the significance of the hit (is it reported
       * and/or included?)  Adapted from Sean's comments at an
       * analogous point in p7_pipeline():
       *
       * If we're using model-specific bit score thresholds (GA | TC | NC)
       * and we're in a cmscan pipeline (mode = CM_SCAN_MODELS), then we
       * *must* apply those reporting or inclusion thresholds now, because
       * this model is about to go away; we won't have its thresholds
       * after all targets have been processed.
       * 
       * If we're using E-value thresholds and we don't know the
       * search space size (Z_setby == CM_ZSETBY_NTARGETS), we 
       * *cannot* apply those thresholds now, and we *must* wait 
       * until all targets have been processed (see cm_tophits_Threshold()).
       * 
       * For any other thresholding, it doesn't matter whether we do
       * it here (model-specifically) or at the end (in
       * cm_tophits_Threshold()). 
       * 
       * What we actually do, then, is to set the flags if we're using
       * model-specific score thresholds (regardless of whether we're
       * in a scan or a search pipeline); otherwise we leave it to 
       * cm_tophits_Threshold(). cm_tophits_Threshold() is always
       * responsible for *counting* the reported, included sequences.
       * 
       * [xref J5/92]
       */
      
      if (pli->use_bit_cutoffs) { 
	if (cm_pli_TargetReportable(pli, hit->score, hit->evalue)) { /* evalue is invalid, but irrelevant if pli->use_bit_cutoffs */
	  hit->flags |= CM_HIT_IS_REPORTED;
	  if (cm_pli_TargetIncludable(pli, hit->score, hit->evalue)) /* ditto */
	    hit->flags |= CM_HIT_IS_INCLUDED;
	}
      }
    } /* end of 'for(h = nhit'... */
    if(scan_cp9b != NULL) { 
      FreeCP9Bands(scan_cp9b);
      scan_cp9b = NULL;
    }
  } /* end of for each envelope loop */
  cm->tau = save_tau;
  /* free the scan matrices if we just allocated them */
  if(scan_cp9b != NULL) FreeCP9Bands(scan_cp9b);

  return eslOK;
}

/* Function:  pli_final_stage_hmmonly()
 * Synopsis:  Final stage of HMM only pipeline.
 * Incept:    EPN, Sun Nov 28 13:47:31 2010
 *
 * Purpose:   Each envelope x <es[x]>..<ee[x]> is a potential
 *            HMM hit with score <esc[x]> and P7_ALIDISPLAY <ead[x]>.
 *            Check if we should include it, and if so create a 
 *            CM_HIT for it, and convert the P7_ALIDISPLAY to 
 *            a CM_ALIDISPLAY.
 *
 *            This function is only called if we're doing a special
 *            HMM only version of the pipeline (i.e. pli->do_hmmonly
 *            is TRUE).
 *
 * Returns:   <eslOK> on success. If a significant hit is obtained,
 *            its information is added to the growing <hitlist>.
 *
 *            <eslEINVAL> if (in a scan pipeline) we're supposed to
 *            set GA/TC/NC bit score thresholds but the model doesn't
 *            have any.
 *
 * Throws:    <eslEMEM> on allocation failure.
 */
int
pli_final_stage_hmmonly(CM_PIPELINE *pli, off_t cm_offset, P7_OPROFILE *om, P7_BG *bg, float *p7_evparam, const ESL_SQ *sq, int64_t *ws, int64_t *we, int nwin, CM_TOPHITS *hitlist, CM_t **opt_cm)
{
  int              status;
  int              i, d;              /* counter over windows, domains */
  CM_HIT          *hit = NULL;        /* ptr to the current hit output data   */
  CM_t            *cm = NULL;         /* ptr to *opt_cm, for convenience only */
  ESL_DSQ         *subdsq;            /* a ptr to the first position of a window */
  ESL_SQ          *seq = NULL;        /* a copy of a window */
  int64_t          wlen;              /* window length of current window */
  int64_t          prv_sqto;          /* stop position of previous hit, within window, for checking for overlaps */
  int              env_len;           /* envelope length */
  float            nullsc;            /* null model score */
  float            avgpp;             /* average PP of emitted residues in a P7_ALIDISPLAY */

  /* variables necessary only for bit score correction if
   * pli->cur_pass_idx = PLI_PASS_HMM_ONLY_ANY that is analogous to
   * one nhmmer performs, (search for 'nhmmer score adjustment' in
   * comments below). I've named this variables identically to
   * analogous ones in p7_pipeline.c::postMSV_LongTarget() (as of
   * r3976).
   */
  int   ali_len;
  float bitscore;
  int   loc_window_length;
  int   window_len;
  float nullsc2;
  float dom_bias;
  float dom_score;

  /* variables necessary for researching one of two overlapping windows
   * in case that p7_domaindef_ByPosteriorHeuristics() returns overlapping
   * domains
   */
  int64_t *rerun_ws = NULL;  /* [0..i..rerun_nwin-1], start positions in sq for window i to rerun */
  int64_t *rerun_we = NULL;  /* [0..i..rerun_nwin-1], end positions in sq for window i to rerun */
  int64_t  cur_rerun_ws;     /* current start position for a window to rerun */
  int64_t  cur_rerun_we;     /* current end position for a window to rerun */
  int      rerun_nwin   = 0; /* number of windows to rerun */
  int      rerun_nalloc = 0; /* current allocated size for rerun_ws and rerun_we */

  if (sq->n == 0) return eslOK;    /* silently skip length 0 seqs; they'd cause us all sorts of weird problems */
  if (nwin == 0)  return eslOK;    /* if there's no windows, return */
  seq = esl_sq_CreateDigital(sq->abc);

  /* if we're in SCAN mode, and we don't yet have a CM, read it and configure it */
  if (pli->mode == CM_SCAN_MODELS && (*opt_cm == NULL)) { 
    if((status = pli_scan_mode_read_cm(pli, cm_offset, p7_evparam, om->max_length, opt_cm)) != eslOK) return status;
  }
  else { /* *opt_cm should be valid */
    if(opt_cm == NULL || *opt_cm == NULL) ESL_FAIL(eslEINCOMPAT, pli->errbuf, "Entered pli_final_stage() with invalid CM"); 
  }
  cm = *opt_cm;

 /* calculate nullsc2, this mimics nhmmer from
   * p7_pipeline:postMSV_LongTarget(), as of r3976.
   */
  loc_window_length = om->max_length;
  nullsc2           =  (float)loc_window_length * log((float)loc_window_length/(loc_window_length+1)) + log(1./(loc_window_length+1));

  for (i = 0; i < nwin; i++) {
#if eslDEBUGLEVEL >= 2    
    printf("#DEBUG: p7 final stage win: %4d of %4d [%6" PRId64 "..%6" PRId64 "] pass: %" PRId64 "\n", i, nwin, ws[i], we[i], pli->cur_pass_idx);
#endif

    wlen   = we[i]   - ws[i] + 1;
    subdsq = sq->dsq + ws[i] - 1;
    /* set up seq object for domaindef function */
    esl_sq_GrowTo(seq, wlen);
    memcpy((void*)(seq->dsq), subdsq, (wlen+1) * sizeof(uint8_t)); 
    seq->dsq[0] = seq->dsq[wlen+1] = eslDSQ_SENTINEL;
    seq->n = wlen;

    p7_bg_SetLength(bg, wlen);
    p7_bg_NullOne(bg, seq->dsq, wlen, &nullsc);

    /* Local envelope defn: we can use optimized matrices and,
     * consequently, p7_domaindef_ByPosteriorHeuristics().
     */
    p7_oprofile_ReconfigLength(om, wlen);
    p7_ForwardParser(seq->dsq, wlen, om, pli->oxf, NULL);
    p7_omx_GrowTo(pli->oxb, om->M, 0, wlen);
    p7_BackwardParser(seq->dsq, wlen, om, pli->oxf, pli->oxb, NULL);
    status = p7_domaindef_ByPosteriorHeuristics (seq, /*nt_seq=*/NULL, om, pli->oxf, pli->oxb, pli->fwd, pli->bck, pli->ddef, bg,  /*long_target=*/FALSE,
						 /*bg_tmp=*/NULL, /*scores_arr=*/NULL, /*fwd_emissions_arr=*/NULL);

    if (status != eslOK) ESL_FAIL(status, pli->errbuf, "envelope definition workflow failure"); /* eslERANGE can happen */
    if (pli->ddef->nregions   == 0)  continue; /* score passed threshold but there's no discrete domains here       */
    if (pli->ddef->nenvelopes == 0)  continue; /* rarer: region was found, stochastic clustered, no envelopes found */

    /* For each domain found in the p7_domaindef_*() function, determine if it passes our criteria */
    for(d = 0; d < pli->ddef->ndom; d++) { 
      /* check if this domain overlaps with the previous one, if so
       * recursively call pli_final_stage_hmmonly with the
       * next window only, this prevents any overlapping
       * residues between HMM hits, which is important because overlap
       * removal code doesn't tolerate any overlapping nucleotides
       * (because CM pipeline implementations do not allow them)
       */
      if((d > 0) && (pli->ddef->dcl[d].ad->sqfrom <= prv_sqto)) { 
        /* overlap of >= 1 positions */
        cur_rerun_ws = prv_sqto + ws[i] - 1 + 1;
        cur_rerun_we = pli->ddef->dcl[d].ad->sqto + ws[i] - 1; 
        if(cur_rerun_ws <= cur_rerun_we) { 
          /* window length to research is >= 1 */
          if(rerun_nwin == rerun_nalloc) { 
            rerun_nalloc += 10;
            ESL_REALLOC(rerun_ws, sizeof(int64_t) * rerun_nalloc); /* yes this works on initial allocation (if rerun_ws == NULL) */
            ESL_REALLOC(rerun_we, sizeof(int64_t) * rerun_nalloc);
          }
          rerun_ws[rerun_nwin] = cur_rerun_ws;
          rerun_we[rerun_nwin] = cur_rerun_we;
          rerun_nwin++;
        }
        /* Free the P7_ALIDISPLAY */
        prv_sqto = pli->ddef->dcl[d].ad->sqto;
        p7_alidisplay_Destroy(pli->ddef->dcl[d].ad);
        pli->ddef->dcl[d].ad = NULL;
      }
      else { 
        /* only store the hit if it didn't overlap with the previous one */

        /* make nhmmer score adjustment from p7_pipeline.c::postMSV_LongTarget() as of SVN r3976
         * comments from relevant part of that function are below:  
         * 
         * note: the initial bitscore of a hit depends on the window_len of the
         * current window. Here, the score is modified (reduced) by treating
         * all passing windows as though they came from windows of length
         * om->max_length. For details, see
         * ~wheelert/notebook/2012/0130_bits_v_evalues/00NOTES (Feb 1)
         *
         * adjust the score of a hit to account for the full length model - the characters outside the envelope but in the window 
         * end of p7_pipeline.c comments
         * 
         * I define variables with identical names to
         * p7_pipeline.c::postMSV_LongTarget() to make it obvious that
         * I'm doing exactly the same thing.
         */
        env_len = pli->ddef->dcl[d].jenv - pli->ddef->dcl[d].ienv + 1;
        ali_len = pli->ddef->dcl[d].jali - pli->ddef->dcl[d].iali + 1;
        bitscore = pli->ddef->dcl[d].envsc;
        window_len = wlen;
        /* For these modifications, see notes, ~/notebook/2010/0716_hmmer_score_v_eval_bug/, end of Thu Jul 22 13:36:49 EDT 2010 */
        bitscore -= 2 * log(2. / (window_len+2))          +   (env_len-ali_len)            * log((float)window_len / (window_len+2));
        bitscore += 2 * log(2. / (loc_window_length+2));
        /* the ESL_MAX test handles the extremely rare case that the env_len is actually larger than om->max_length */
        bitscore +=  (ESL_MAX(loc_window_length, env_len) - ali_len) * log((float)loc_window_length / (float) (loc_window_length+2));
      
        dom_bias   = pli->do_null2_hmmonly ? p7_FLogsum(0.0, log(bg->omega) + pli->ddef->dcl[d].domcorrection) : 0.0;
        dom_score  = (bitscore - (nullsc2 + dom_bias))  / eslCONST_LOG2;
        prv_sqto   = pli->ddef->dcl[d].ad->sqto;
      
        if(dom_score >= pli->T) { 
          cm_tophits_CreateNextHit(hitlist, &hit);
          /* We define hit start/stop based on P7_ALIDISPLAY
           * sqfrom/sqto instead of envelope boundaries, to be consistent
           * with non-hmmonly pipeline runs, CM hit start/stop always
           * matches CM_ALIDISPLAY sqfrom/sqto.
           */
          pli->ddef->dcl[d].ad->sqfrom += ws[i] - 1;
          pli->ddef->dcl[d].ad->sqto   += ws[i] - 1;
          hit->start    = pli->ddef->dcl[d].ad->sqfrom;
          hit->stop     = pli->ddef->dcl[d].ad->sqto;
          hit->root     = -1; /* irrelevant in HMM only hit */
          hit->mode     = TRMODE_J;
          hit->score    = dom_score;

          hit->cm_idx   = pli->cur_cm_idx;
          hit->clan_idx = pli->cur_clan_idx;
          hit->seq_idx  = pli->cur_seq_idx;
          hit->pass_idx = pli->cur_pass_idx;
          hit->pvalue   = esl_exp_surv (hit->score,  p7_evparam[CM_p7_LFTAU], p7_evparam[CM_p7_LFLAMBDA]);
          hit->srcL     = sq->L; /* this may be -1, in which case it will be updated by caller (cmsearch or cmscan) when full length is known */

          hit->hmmonly  = TRUE;
          hit->glocal   = FALSE; /* all HMM hits are local (currently) */
          hit->bias     = dom_bias / eslCONST_LOG2; /* nats -> bits, as for CM hits (null3) and HMMER output */
          hit->evalue   = 0.; /* we'll redefine this later */

          /* create a CM_ALIDISPLAY from the P7_ALIDISPLAY */
          avgpp = pli->ddef->dcl[d].oasc / (1.0 + fabs((float) (pli->ddef->dcl[d].jenv - pli->ddef->dcl[d].ienv)));
          if((status = cm_alidisplay_CreateFromP7(cm, pli->errbuf, sq, hit->start, hit->score, avgpp, pli->ddef->dcl[d].ad, om, FALSE, pli->cur_pass_idx, &(hit->ad))) != eslOK) return status;
          /* Free the P7_ALIDISPLAY */
          p7_alidisplay_Destroy(pli->ddef->dcl[d].ad);
          pli->ddef->dcl[d].ad = NULL;

#if eslDEBUGLEVEL >= 2
          printf("#DEBUG: SURVIVOR envelope     [%10ld..%10ld] survived Final HMM ONLY stage    %6.2f bits  P %g\n", hit->start, hit->stop, hit->score, hit->pvalue);
#endif
      
          if (pli->mode == CM_SEARCH_SEQS) { 
            if (                       (status  = esl_strdup(sq->name, -1, &(hit->name)))  != eslOK) ESL_FAIL(eslEMEM, pli->errbuf, "allocation failure");
            if (sq->acc[0]  != '\0' && (status  = esl_strdup(sq->acc,  -1, &(hit->acc)))   != eslOK) ESL_FAIL(eslEMEM, pli->errbuf, "allocation failure");
            if (sq->desc[0] != '\0' && (status  = esl_strdup(sq->desc, -1, &(hit->desc)))  != eslOK) ESL_FAIL(eslEMEM, pli->errbuf, "allocation failure");
          } 
          else {
            if ((status  = esl_strdup(cm->name, -1, &(hit->name)))  != eslOK) ESL_FAIL(eslEMEM, pli->errbuf, "allocation failure");
            if ((status  = esl_strdup(cm->acc,  -1, &(hit->acc)))   != eslOK) ESL_FAIL(eslEMEM, pli->errbuf, "allocation failure");
            if ((status  = esl_strdup(cm->desc, -1, &(hit->desc)))  != eslOK) ESL_FAIL(eslEMEM, pli->errbuf, "allocation failure");
          }
          /* Finally, if we're using model-specific bit score thresholds,
           * determine if the significance of the hit (is it reported
           * and/or included?)  Adapted from Sean's comments at an
           * analogous point in p7_pipeline():
           *
           * If we're using model-specific bit score thresholds (GA | TC | NC)
           * and we're in a cmscan pipeline (mode = CM_SCAN_MODELS), then we
           * *must* apply those reporting or inclusion thresholds now, because
           * this model is about to go away; we won't have its thresholds
           * after all targets have been processed.
           * 
           * If we're using E-value thresholds and we don't know the
           * search space size (Z_setby == CM_ZSETBY_NTARGETS), we 
           * *cannot* apply those thresholds now, and we *must* wait 
           * until all targets have been processed (see cm_tophits_Threshold()).
           * 
           * For any other thresholding, it doesn't matter whether we do
           * it here (model-specifically) or at the end (in
           * cm_tophits_Threshold()). 
           * 
           * What we actually do, then, is to set the flags if we're using
           * model-specific score thresholds (regardless of whether we're
           * in a scan or a search pipeline); otherwise we leave it to 
           * cm_tophits_Threshold(). cm_tophits_Threshold() is always
           * responsible for *counting* the reported, included sequences.
           * 
           * [xref J5/92]
           */
          if (pli->use_bit_cutoffs) { 
            if (cm_pli_TargetReportable(pli, hit->score, hit->evalue)) { /* evalue is invalid, but irrelevant if pli->use_bit_cutoffs */
              hit->flags |= CM_HIT_IS_REPORTED;
              if (cm_pli_TargetIncludable(pli, hit->score, hit->evalue)) /* ditto */
                hit->flags |= CM_HIT_IS_INCLUDED;
            }
          }
        } /* end of 'if(dom_score >= pli->T)' */
        else { /* hit wasn't above threshold, don't forget to destroy it */
          p7_alidisplay_Destroy(pli->ddef->dcl[d].ad);
          pli->ddef->dcl[d].ad = NULL;
        }
      } /* end of 'else' entered if this domain didn't overlap with previous one */
    } /* end of for(d = 0; d < pli->ddef->ndom; d++) */ 
    pli->ddef->ndom = 0; /* reset for next use */
  } /* end of 'for(i = 0; i < win'... */

  /* if we stored any windows to rerun due to overlaps, 
   * rerun them now, with a recursive call to this function */
  if(rerun_nwin > 0) { 
    pli_final_stage_hmmonly(pli, cm_offset, om, bg, p7_evparam, sq, rerun_ws, rerun_we, rerun_nwin, hitlist, opt_cm);
  }

  /* clean up, set return variables, and return */
  if(seq != NULL) esl_sq_Destroy(seq);
  if(rerun_ws != NULL) free(rerun_ws);
  if(rerun_we != NULL) free(rerun_we);

  return eslOK;

 ERROR: 
  if(rerun_ws != NULL) free(rerun_ws);
  if(rerun_we != NULL) free(rerun_we);
  ESL_FAIL(status, pli->errbuf, "out of memory");
}

/* Function:  pli_dispatch_cm_search()
 * Synopsis:  Search a sequence from <start> to <end> with a CM.
 * Incept:    EPN, Thu Mar  1 10:29:53 2012
 *
 * Purpose:   Use a CM scanning DP algorithm to scan <dsq> from
 *            <start> to <stop>. The specific algorithm to use
 *            is specified by cm->search_opts and pli->cur_pass_idx.
 * 
 * Args:      pli         - the pipeline
 *            cm          - the CM
 *            dsq         - sequence to search
 *            start       - first position of dsq to search
 *            stop        - final position of dsq to search
 *            hitlist     - CM_TOPHITS to add to, can be NULL
 *            cutoff      - min bit score to report to hitlist, 
 *                          irrelevant if hitlist is NULL
 *            env_cutoff  - min bit score for env redefn, 
 *                          irrelevant if opt_envi, opt_envj are NULL
 *            qdbidx      - index 
 *            ret_sc      - RETURN: score returned by scanner
 *            opt_envi    - OPT RETURN: redefined envelope start (can be NULL)
 *            opt_envj    - OPT RETURN: redefined envelope stop  (can be NULL)
 *
 * Returns: eslOK on success.
 *          eslERANGE if we wanted to do HMM banded, but couldn't.
 */
int pli_dispatch_cm_search(CM_PIPELINE *pli, CM_t *cm, ESL_DSQ *dsq, int64_t start, int64_t stop, CM_TOPHITS *hitlist, float cutoff, 
			   float env_cutoff, int qdbidx, float *ret_sc, int64_t *opt_envi, int64_t *opt_envj)
{
  int status;   
  int do_trunc            = cm_pli_PassAllowsTruncation(pli->cur_pass_idx);
  int do_inside           = (cm->search_opts & CM_SEARCH_INSIDE) ? TRUE : FALSE;
  int do_hbanded          = (cm->search_opts & CM_SEARCH_HBANDED) ? TRUE : FALSE;
  int do_qdb_or_nonbanded = (do_hbanded) ? FALSE : TRUE; 
  double save_tau         = cm->tau;
  float  save_thresh1     = (cm->cp9b == NULL) ? -1. : cm->cp9b->thresh1;
  float  save_thresh2     = (cm->cp9b == NULL) ? -1. : cm->cp9b->thresh2;
  float  hbmx_Mb = 0.;     /* approximate size in Mb for HMM banded matrix for this sequence */
  float  sc = 0.;          /* score returned from DP scanner */
  float  mxsize_limit     = (pli->mxsize_set) ? pli->mxsize_limit : pli_mxsize_limit_from_W(cm->W);
  
#if eslDEBUGLEVEL >= 1
  printf("in pli_dispatch_cm_search(): do_trunc: %d do_inside: %d cutoff: %.1f env_cutoff: %.1f do_hbanded: %d hitlist?: %d opt_envi/j?: %d start: %" PRId64 " stop: %" PRId64 "\n", 
         do_trunc, do_inside, cutoff, env_cutoff, do_hbanded, (hitlist == NULL) ? 0 : 1, (opt_envi == NULL && opt_envj == NULL) ? 0 : 1, start, stop); 
#endif

  if(do_hbanded) {
    ESL_STOPWATCH *w_cp9 = esl_stopwatch_Create();
    ESL_STOPWATCH *w_dp  = esl_stopwatch_Create();

    esl_stopwatch_Start(w_cp9);
    int do_hbanded_done = FALSE; /* set TRUE once HMM bands are derived (skip other methods) */
    /* --cykbands fast path: caller (pli_final_stage) has already preloaded
     * cm->cp9b from a CYK parsetree captured during F6. Skip all cp9_Seq2Bands work. */
    if(pli->use_stored_cp9b) {
      int envL = (int)(stop - start + 1);
      int sz_status = cm_hb_mx_SizeNeeded(cm, pli->errbuf, cm->cp9b, envL, NULL, &hbmx_Mb);
      if(sz_status == eslOK && hbmx_Mb <= mxsize_limit) {
        do_hbanded_done = TRUE;
        status = eslOK; /* signal success so subsequent error check doesn't trip */
      }
      /* On any failure, fall through to recompute bands via cp9_Seq2Bands. */
    }
    /* --p7post_cp9b: use per-envelope pn_min/max precomputed at F5 time.
     * This fixes the architectural issue where gxfb/gxbb/p7bnd would only reflect
     * the last F5 window at dispatch time.  Fall back to vitband / cp9_IterateSeq2Bands
     * if no matching precomputed entry is found (e.g. final stage with updated boundaries). */
    if(!do_hbanded_done && pli->do_p7post_cp9b && pli->p7pn_nenv > 0) {
      int pn_x;
      for(pn_x = 0; pn_x < pli->p7pn_nenv; pn_x++)
	if(pli->p7pn_es[pn_x] == start && pli->p7pn_ee[pn_x] == stop &&
	   pli->p7pn_pass[pn_x] == pli->cur_pass_idx) break;
      if(pn_x < pli->p7pn_nenv) {
	int envL = (int)(stop - start + 1);
	int pn_M = pli->p7pn_M;
	status = p7pn_bands_to_cp9cm_bands(cm, pli->errbuf,
					   &pli->p7pn_min_m[pn_x*(pn_M+1)],
					   &pli->p7pn_max_m[pn_x*(pn_M+1)],
					   &pli->p7pn_min_i[pn_x*(pn_M+1)],
					   &pli->p7pn_max_i[pn_x*(pn_M+1)],
					   &pli->p7pn_min_d[pn_x*(pn_M+1)],
					   &pli->p7pn_max_d[pn_x*(pn_M+1)],
					   &pli->p7pn_pocc [pn_x*(pn_M+1)],
					   cm->cp9b, (int)start, (int)stop, envL,
					   pli->cur_pass_idx, 0);
	if(status == eslOK) {
	  if((status = cm_hb_mx_SizeNeeded(cm, pli->errbuf, cm->cp9b, envL, NULL, &hbmx_Mb)) != eslOK) {
	    esl_stopwatch_Stop(w_cp9); pli->last_dispatch_cp9bands = w_cp9->elapsed;
	    pli->last_dispatch_dp = 0.0;
	    esl_stopwatch_Destroy(w_cp9); esl_stopwatch_Destroy(w_dp);
	    goto ERROR;
	  }
	  if(hbmx_Mb > mxsize_limit) status = eslERANGE;
	}
	if(status == eslOK) do_hbanded_done = TRUE;
	/* If status != eslOK (e.g. eslERANGE): fall through to vitband / cp9_IterateSeq2Bands */
      }
    }
    /* issue #50 (brief 26_0316-034): envelopes that came out of a merged
     * (multi-hit) window were defined by the unbanded multihit glocal
     * domaindef, and a pair of them can abut or overlap by a few residues.
     * Re-deriving p7 vitband/msvband bands per-envelope here pins the CM
     * parse to the envelope's first residue, so the weaker copy's hit
     * overlaps its stronger sibling and cm_tophits overlap removal deletes
     * it outright (the tandem-copy loss 4c5bbf57 was meant to fix). Use the
     * standard cp9 bands for these, which trim the parse start correctly.
     * Merged windows are rare, so this costs nothing on the common case. */
    if(!do_hbanded_done && pli->cur_env_merged && (pli->do_msvband || pli->do_vitband)) {
      status = cp9_IterateSeq2Bands(cm, pli->errbuf, dsq, start, stop, pli->cur_pass_idx, mxsize_limit,
				    TRUE, FALSE, FALSE,
				    (! pli->do_not_iterate), FALSE, TRMODE_UNKNOWN, /* brief 26_0821-014: search never uses the ckpt engine */
				    pli->maxtau, &hbmx_Mb);
    }
    else if(!do_hbanded_done && (pli->do_msvband || pli->do_vitband) && pli->p7gm != NULL && pli->p7bg != NULL) {
      /* --msvband/--vitband path: derive p7 bands for envelope, use banded CP9 F/B */
      int    envL = (int)(stop - start + 1);
      int   *p7_kmin = NULL, *p7_kmax = NULL, *p7_i2k = NULL;
      int    p7_ncells;
      float  p7_nullsc;
      P7_PROFILE *gm_local = pli->p7gm;

      p7_ReconfigLength(gm_local, envL);
      int save_mode = gm_local->mode;

      if(pli->do_msvband) {
	/* --msvband: temporarily configure LOCAL for MSV band derivation */
	p7_ProfileConfig(cm->fp7, pli->p7bg, gm_local, envL, p7_LOCAL);

	p7_bg_SetLength(pli->p7bg, envL);
	p7_bg_NullOne(pli->p7bg, dsq + start - 1, envL, &p7_nullsc);

	p7_gmx_GrowTo(pli->gxf, gm_local->M, envL);
	pli->gxf->M = gm_local->M;
	pli->gxf->L = envL;

	/* Ensure pli->phi is sized/filled for *this* model before calling
	 * p7_Seq2Bands()/prune_i2k(): pli->phi is otherwise only
	 * (re)sized/filled in pli_p7_env_def()'s own --msvband block, which
	 * is skipped per-window whenever the window is a merged (multi-hit)
	 * window (issue #50). A model whose only windows reaching this
	 * dispatch so far were merged therefore never resizes pli->phi for
	 * its own M here, leaving it sized/filled for whatever earlier,
	 * unrelated (and possibly smaller-M) model last grew it. prune_i2k()
	 * then reads phi[i2k[i]] (i2k[i] in [0,gm_local->M-1]) past the end
	 * of that stale, undersized array -- a wild-pointer dereference,
	 * cmscan-specific because only cmscan processes many differently-
	 * sized models per thread (cmsearch fills pli->phi once per run, for
	 * its one query model, and never hits this mismatch). Confirmed by
	 * gdb: prune_i2k() SIGSEGV with i2k[i]=159, phi allocated short of
	 * that index (cm_p7_band.c:580; brief 26_0822-031). Mirrors the
	 * grow/fill block already used in pli_p7_env_def()'s non-merged
	 * --msvband branches, keyed here to gm_local->M so it is always
	 * current for the model this dispatch call is actually banding. */
	if (pli->phi == NULL || gm_local->M > pli->phi_M) {
	  int k;
	  if (pli->phi) { for (k = 0; k <= pli->phi_M; k++) free(pli->phi[k]); free(pli->phi); }
	  ESL_ALLOC(pli->phi, sizeof(double *) * (gm_local->M + 1));
	  for (k = 0; k <= gm_local->M; k++) {
	    ESL_ALLOC(pli->phi[k], sizeof(double) * 3);
	    pli->phi_M = k;
	  }
	}
	{
	  int    k;
	  float *mocc = NULL, *iocc = NULL;
	  ESL_ALLOC(mocc, sizeof(float) * (gm_local->M + 1));
	  ESL_ALLOC(iocc, sizeof(float) * (gm_local->M + 1));
	  p7_hmm_CalculateOccupancy(cm->fp7, mocc, iocc);
	  for (k = 0; k <= gm_local->M; k++) {
	    pli->phi[k][HMMMATCH]  = (double) mocc[k];
	    pli->phi[k][HMMINSERT] = (double) iocc[k];
	    pli->phi[k][HMMDELETE] = 0.0;
	  }
	  free(mocc); free(iocc);
	}

	status = p7_Seq2Bands(NULL, pli->errbuf, gm_local, pli->gxf, pli->p7bg, pli->p7tr, dsq + start - 1, envL,
			      pli->phi, 0.f, 0, 0, 0.f, 0.f, 1.f, 1.f, pli->p7band_pad,
			      &p7_i2k, &p7_kmin, &p7_kmax, &p7_ncells);

	/* Restore profile mode */
	if(save_mode == p7_GLOCAL) p7_ProfileConfig(cm->fp7, pli->p7bg, gm_local, envL, p7_GLOCAL);
	else                       p7_ReconfigLength(gm_local, envL);
      } else {
	/* --vitband: configure for Viterbi band derivation (GLOCAL or LOCAL per --vitblocal).
	 * Tgm pass always uses LOCAL regardless of --vitblocal: glocal bands exclude local-entry/exit
	 * cells that truncated hits depend on. */
	int vitband_mode = (pli->cur_pass_idx == PLI_PASS_5P_AND_3P_FORCE) ? p7_LOCAL
	                 : pli->vitband_local                               ? p7_LOCAL : p7_GLOCAL;
	p7_ProfileConfig(cm->fp7, pli->p7bg, gm_local, envL, vitband_mode);

	p7_gmx_GrowTo(pli->gxf, gm_local->M, envL);
	pli->gxf->M = gm_local->M;
	pli->gxf->L = envL;

	status = p7_Seq2BandsVit(pli->errbuf, gm_local, pli->gxf, pli->p7bg, pli->p7tr, dsq + start - 1, envL,
				 pli->p7band_pad, pli->p7_cm_nodepad, pli->p7vit_hopback, pli->p7vitend, &p7_i2k, &p7_kmin, &p7_kmax, &p7_ncells);

	/* Restore profile mode */
	if(save_mode == p7_GLOCAL) p7_ProfileConfig(cm->fp7, pli->p7bg, gm_local, envL, p7_GLOCAL);
	else                       p7_ReconfigLength(gm_local, envL);
      }

      if(status == eslOK && p7_ncells > 0) {
	/* Use p7 bands to derive CM bands via p7-banded CP9 F/B */
	{
	  status = cp9_Seq2BandsP7B(cm, pli->errbuf, cm->cp9_mx, cm->cp9_bmx, cm->cp9_bmx,
				    dsq + start - 1, envL, cm->cp9b, p7_kmin, p7_kmax,
				    (int)start, (int)stop, pli->cur_pass_idx, 0,
				    pli->do_pnmono, pli->do_pnmono_print);
	}
	if(status == eslOK) {
	  /* Check resulting CM banded matrix size */
	  if((status = cm_hb_mx_SizeNeeded(cm, pli->errbuf, cm->cp9b, envL, NULL, &hbmx_Mb)) != eslOK) {
	    if(p7_i2k) free(p7_i2k); if(p7_kmin) free(p7_kmin); if(p7_kmax) free(p7_kmax);
	    esl_stopwatch_Stop(w_cp9); pli->last_dispatch_cp9bands = w_cp9->elapsed;
	    pli->last_dispatch_dp = 0.0;
	    esl_stopwatch_Destroy(w_cp9); esl_stopwatch_Destroy(w_dp);
	    goto ERROR;
	  }
	  if(hbmx_Mb > mxsize_limit) {
	    /* bands too wide, fall back to unbanded cp9_IterateSeq2Bands */
	    status = eslERANGE;
	  }
	}
      }
      else {
	/* MSV trace failed or empty; fall back to unbanded */
	status = eslERANGE;
      }
      if(p7_i2k) free(p7_i2k); if(p7_kmin) free(p7_kmin); if(p7_kmax) free(p7_kmax);

      if(status != eslOK) {
	/* Fall back to standard unbanded cp9_IterateSeq2Bands */
	status = cp9_IterateSeq2Bands(cm, pli->errbuf, dsq, start, stop, pli->cur_pass_idx, mxsize_limit,
				      TRUE, FALSE, FALSE,
				      (! pli->do_not_iterate), FALSE, TRMODE_UNKNOWN, /* brief 26_0821-014: search never uses the ckpt engine */
				    pli->maxtau, &hbmx_Mb);
      }
    }
    else if(!do_hbanded_done) {
      /* Standard unbanded path (no p7post/vitband/msvband) */
      status = cp9_IterateSeq2Bands(cm, pli->errbuf, dsq, start, stop, pli->cur_pass_idx, mxsize_limit,
				    TRUE, FALSE, FALSE,
				    (! pli->do_not_iterate), FALSE, TRMODE_UNKNOWN, /* brief 26_0821-014: search never uses the ckpt engine */
				    pli->maxtau, &hbmx_Mb);
    }
    esl_stopwatch_Stop(w_cp9);
    pli->last_dispatch_cp9bands = w_cp9->elapsed;

    if(status == eslERANGE) {
      pli->last_dispatch_dp = 0.0;
      esl_stopwatch_Destroy(w_cp9); esl_stopwatch_Destroy(w_dp);
      goto ERROR;
    }
    else if(status != eslOK) {
      pli->last_dispatch_dp = 0.0;
      esl_stopwatch_Destroy(w_cp9); esl_stopwatch_Destroy(w_dp);
      printf("pli_dispatch_cm_search(), error: %s\n", pli->errbuf); goto ERROR;
    }
    else if(status == eslOK) {
      /* bands imply a matrix or size mxsize_limit or smaller with tau == cm->tau <= pli->maxtau */
      esl_stopwatch_Start(w_dp);
      if(do_trunc) { /* HMM banded, truncated */
	if(do_inside) {
	  status = FTrInsideScanHB(cm, pli->errbuf, cm->trhb_mx, mxsize_limit, pli->cur_pass_idx, dsq, start, stop,
				   cutoff, hitlist, pli->do_null3, env_cutoff, opt_envi, opt_envj, NULL, &sc);
	}
	else {
	  status = TrCYKScanHB(cm, pli->errbuf, cm->trhb_mx, mxsize_limit, pli->cur_pass_idx, dsq, start, stop,
			       cutoff, hitlist, pli->do_null3, env_cutoff, opt_envi, opt_envj, NULL, &sc);
	}
      }
      else { /* HMM banded, not truncated */
	if(do_inside) {
	  status = FastFInsideScanHB(cm, pli->errbuf, cm->hb_mx, mxsize_limit, dsq, start, stop,
				     cutoff, hitlist, pli->do_null3, env_cutoff, opt_envi, opt_envj, &sc);
	}
	else if(pli->cykbands_high_conf) {
	  /* High-confidence F6: skip plain CYK and run shmx directly. The
	   * envelope is virtually guaranteed to pass F6 (based on F5 P-value),
	   * so we save the redundant first plain CYK pass. */
	  Parsetree_t *new_tr = NULL;
	  status = FastCYKScanHB_shmx(cm, pli->errbuf, cm->hb_mx, cm->hb_shmx, mxsize_limit,
				      dsq, start, stop, cutoff, hitlist, pli->do_null3,
				      env_cutoff, opt_envi, opt_envj, &new_tr, &sc);
	  if(status == eslOK && new_tr != NULL) {
	    if(pli->last_dispatch_tr) FreeParsetree(pli->last_dispatch_tr);
	    pli->last_dispatch_tr = new_tr;
	  }
	}
	else {
	  /* F6 CYK: use plain (non-shadow) scan. With --cykbands, the shadow
	   * fill is paid only on F6 survivors via a separate call in
	   * pli_cyk_env_filter, not on every envelope. */
	  status = FastCYKScanHB(cm, pli->errbuf, cm->hb_mx, mxsize_limit, dsq, start, stop,
				 cutoff, hitlist, pli->do_null3, env_cutoff, opt_envi, opt_envj, &sc);
	}
      }
      esl_stopwatch_Stop(w_dp);
      pli->last_dispatch_dp = w_dp->elapsed;
    }
    esl_stopwatch_Destroy(w_cp9); esl_stopwatch_Destroy(w_dp);
  }
  else if (do_qdb_or_nonbanded) {
    pli->last_dispatch_cp9bands = 0.0;
    pli->last_dispatch_dp = 0.0;
    if(do_trunc) { 
      if(cm->trsmx == NULL) ESL_XFAIL(eslEINVAL, pli->errbuf, "pli_dispatch_cm_search(), need truncated scan mx but don't have one");
      if(do_inside) { /* not HMM banded, truncated */
	status = RefITrInsideScan(cm, pli->errbuf, cm->trsmx, qdbidx, pli->cur_pass_idx, dsq, start, stop, 
				  cutoff, hitlist, pli->do_null3, env_cutoff, opt_envi, opt_envj, NULL, NULL, &sc);
      }
      else { 
	status = RefTrCYKScan(cm, pli->errbuf, cm->trsmx, qdbidx, pli->cur_pass_idx, dsq, start, stop, 
			      cutoff, hitlist, pli->do_null3, env_cutoff, opt_envi, opt_envj, NULL, NULL, &sc);
      }
    }
    else { /* not HMM banded, not truncated */
      if(cm->smx == NULL) ESL_XFAIL(eslEINVAL, pli->errbuf, "pli_dispatch_cm_search(), need standard scan mx but don't have one");
      if(do_inside) { 
	status = FastIInsideScan(cm, pli->errbuf, cm->smx, qdbidx, dsq, start, stop, 
				 cutoff, hitlist, pli->do_null3, env_cutoff, opt_envi, opt_envj, NULL, &sc);
      }
      else { 
	status = FastCYKScan(cm, pli->errbuf, cm->smx, qdbidx, dsq, start, stop, 
			     cutoff, hitlist, pli->do_null3, env_cutoff, opt_envi, opt_envj, NULL, &sc);
      }
    }
    if(status != eslOK) { printf("pli_dispatch_cm_search(), error: %s\n", pli->errbuf); goto ERROR; }
  }

  /* revert to original parameters */
  cm->tau = save_tau;
  if(cm->cp9b != NULL) { 
    cm->cp9b->thresh1 = save_thresh1;
    cm->cp9b->thresh2 = save_thresh2;
  }

  *ret_sc = sc;

  return eslOK;
  
 ERROR: 
  cm->tau = save_tau;
  /* don't forget to thresh1 and thresh2 revert to their original values (not doing this was bug i42) */
  if(cm->cp9b != NULL) { 
    cm->cp9b->thresh1 = save_thresh1;
    cm->cp9b->thresh2 = save_thresh2;
  }
  *ret_sc      = IMPOSSIBLE;
  if(opt_envi    != NULL) *opt_envi = start;
  if(opt_envj    != NULL) *opt_envj = stop;
  return eslERANGE;
}


/* Function:  pli_align_hit()
 * Synopsis:  Align a hit that survives all stages of the pipeline to a CM.
 * Incept:    EPN, Mon Aug  8 10:46:21 2011
 *
 * Purpose:   For a given hit <hit> in sequence <sq> spanning
 *            <hit->start> to <hit->stop>, align it to a CM and create a
 *            CM_ALIDISPLAY object and store it in <hit->ad>. 
 *
 *            The algorithm used is dictated by pli->cm_align_opts.
 *            There's one important special case, if we want HMM
 *            banded optimal accuracy alignment with posteriors (which
 *            is TRUE in the default pipeline) and it will require too
 *            much memory, we failover to HMM banded CYK (NOT small
 *            D&C CYK as that would take a long long time for a big
 *            alignment). HMM banded CYK should never exceed our limit
 *            because we must have used HMM banded Inside in the final
 *            search stage (using the same bands we'll use here, those 
 *            in cm->cp9b). 
 *
 * Returns: eslOK on success, alidisplay in hit->ad.
 *          ! eslOK on an error, pli->errbuf is filled, hit->ad is NULL.
 */
int
pli_align_hit(CM_PIPELINE *pli, CM_t *cm, const ESL_SQ *sq, CM_HIT *hit)
{
  int            status;           /* Easel status code */
  CM_ALNDATA    *adata  = NULL;    /* alignment data */
  ESL_SQ        *sq2aln = NULL;    /* copy of the hit, req'd by DispatchSqAlignment() */
  ESL_STOPWATCH *watch  = NULL;    /* stopwatch for timing alignment step */
  float          null3_correction; /* null 3 bit score penalty, for CYK score */
  float          mxsize_limit = (pli->mxsize_set) ? pli->mxsize_limit : pli_mxsize_limit_from_W(cm->W);

  if(cm->cmcons == NULL) ESL_FAIL(eslEINCOMPAT, pli->errbuf, "pli_align_hit() cm->cmcons is NULL");

  if((watch = esl_stopwatch_Create()) == NULL) ESL_XFAIL(eslEMEM, pli->errbuf, "out of memory");
  esl_stopwatch_Start(watch);  

  /* make new sq object, b/c DispatchSqAlignment() requires one */
  if((sq2aln = esl_sq_CreateDigitalFrom(cm->abc, "seq", sq->dsq + hit->start - 1, hit->stop - hit->start + 1, NULL, NULL, NULL)) == NULL) {status = eslEMEM; goto ERROR; }

  cm->align_opts = pli->cm_align_opts;
  if(pli->cur_pass_idx != PLI_PASS_STD_ANY) cm->align_opts |= CM_ALIGN_TRUNC;

  /* do HMM banded aln, if nec */
  if(cm->align_opts & CM_ALIGN_HBANDED) { /* align with HMM bands */
    /* we have existing CP9 HMM bands from the final search stage, in
     * cm->cp9b (caller should have verified this). Shift them by a
     * fixed offset, this guarantees our alignment will be the same
     * hit our search found. (After this cm->cp9b bands would fail a
     * cp9_ValidateBands() check..., but don't worry about
     * that... they'll work for our purposes here.
     */
    cp9_ShiftCMBands(cm, hit->start, hit->stop, (cm->align_opts & CM_ALIGN_TRUNC) ? TRUE : FALSE);

    /* sanity check */
    if(! (cm->align_opts & CM_ALIGN_POST)) ESL_XFAIL(eslEINVAL, pli->errbuf, "pli_align_hit() using HMM bands but CM_ALIGN_POST is down");

    /* --cykbands: cm->cp9b is already CYK-parsetree-derived (installed in
     * pli_final_stage from the per-envelope F6 parsetree). The
     * cp9_ShiftCMBands above shifted it to hit-relative coords. Nothing
     * more to do here. Disable the legacy per-hit re-derivation block: */
    if(0 && pli->do_cykbands && !(cm->align_opts & CM_ALIGN_TRUNC) &&
       pli->cyk_envtree != NULL &&
       hit->start >= pli->cyk_envtree_es && hit->stop <= pli->cyk_envtree_ee) {
      int  hit_L     = hit->stop - hit->start + 1;
      int  env_L     = (int)(pli->cyk_envtree_ee - pli->cyk_envtree_es + 1);
      int  shift     = (int)(hit->start - pli->cyk_envtree_es); /* offset from env start to hit start */
      int  M         = cm->cp9b->hmm_M;
      int *new_pn_min_m = NULL, *new_pn_max_m = NULL;
      int *new_pn_min_i = NULL, *new_pn_max_i = NULL;
      int *new_pn_min_d = NULL, *new_pn_max_d = NULL;
      int  alloc_status = eslOK;
      int  k;

      if((new_pn_min_m = malloc(sizeof(int) * (M+1))) == NULL) alloc_status = eslEMEM;
      if((new_pn_max_m = malloc(sizeof(int) * (M+1))) == NULL) alloc_status = eslEMEM;
      if((new_pn_min_i = malloc(sizeof(int) * (M+1))) == NULL) alloc_status = eslEMEM;
      if((new_pn_max_i = malloc(sizeof(int) * (M+1))) == NULL) alloc_status = eslEMEM;
      if((new_pn_min_d = malloc(sizeof(int) * (M+1))) == NULL) alloc_status = eslEMEM;
      if((new_pn_max_d = malloc(sizeof(int) * (M+1))) == NULL) alloc_status = eslEMEM;

      if(alloc_status == eslOK) {
        /* Derive bands from the stored parsetree.
         * The parsetree is in 1..env_L envelope-relative coords. */
        status = cm_BandsFromParsetree(cm, pli->cyk_envtree, env_L, pli->cyk_bpad,
                                       new_pn_min_m, new_pn_max_m,
                                       new_pn_min_i, new_pn_max_i,
                                       new_pn_min_d, new_pn_max_d);
        if(status == eslOK) {
          /* Shift bands from envelope-relative coords (1..env_L) to
           * hit-relative coords (1..hit_L) by subtracting <shift>.
           * Clamp to [1..hit_L]; mark as unset if entirely outside. */
          for(k = 0; k <= M; k++) {
            int lo, hi;
            if(new_pn_min_m[k] != -1) {
              lo = new_pn_min_m[k] - shift; hi = new_pn_max_m[k] - shift;
              if(hi < 1 || lo > hit_L) { new_pn_min_m[k] = -1; new_pn_max_m[k] = -1; }
              else { if(lo < 1) lo = 1; if(hi > hit_L) hi = hit_L; new_pn_min_m[k] = lo; new_pn_max_m[k] = hi; }
            }
            if(new_pn_min_i[k] != -1) {
              lo = new_pn_min_i[k] - shift; hi = new_pn_max_i[k] - shift;
              if(hi < 1 || lo > hit_L) { new_pn_min_i[k] = -1; new_pn_max_i[k] = -1; }
              else { if(lo < 1) lo = 1; if(hi > hit_L) hi = hit_L; new_pn_min_i[k] = lo; new_pn_max_i[k] = hi; }
            }
            if(new_pn_min_d[k] != -1) {
              lo = new_pn_min_d[k] - shift; hi = new_pn_max_d[k] - shift;
              if(hi < 0 || lo > hit_L) { new_pn_min_d[k] = -1; new_pn_max_d[k] = -1; }
              else { if(lo < 0) lo = 0; if(hi > hit_L) hi = hit_L; new_pn_min_d[k] = lo; new_pn_max_d[k] = hi; }
            }
          }
          /* Re-fix node 0 special case after shift */
          new_pn_min_m[0] = 0; new_pn_max_m[0] = 0;
          new_pn_min_d[0] = -1; new_pn_max_d[0] = -1;

          /* Replace cm->cp9b bands with the shifted tight bands.
           * Pass NULL for pocc: this final-stage band-shift path constructs
           * pn arrays locally from already-cached bands; no posterior available.
           * The function falls back to extent-based sp1=sp2/ep1=ep2 collapse. */
          status = p7pn_bands_to_cp9cm_bands(cm, pli->errbuf,
                                             new_pn_min_m, new_pn_max_m,
                                             new_pn_min_i, new_pn_max_i,
                                             new_pn_min_d, new_pn_max_d,
                                             NULL,
                                             cm->cp9b, 1, hit_L, hit_L,
                                             pli->cur_pass_idx, 0);
        }
      }

      if(new_pn_min_m) free(new_pn_min_m);
      if(new_pn_max_m) free(new_pn_max_m);
      if(new_pn_min_i) free(new_pn_min_i);
      if(new_pn_max_i) free(new_pn_max_i);
      if(new_pn_min_d) free(new_pn_min_d);
      if(new_pn_max_d) free(new_pn_max_d);

      /* If anything failed, fall through to use the original (shifted) bands */
      if(status != eslOK) status = eslOK;
    }

    /* compute the HMM banded alignment */
    status = DispatchSqAlignment(cm, pli->errbuf, sq2aln, -1, mxsize_limit, hit->mode, pli->cur_pass_idx,
				 TRUE, /* TRUE: cp9b bands are valid, don't recalc them */
				 NULL, NULL, NULL, &adata);
    if(status != eslOK && status != eslERANGE) {
      goto ERROR;
    }
    else if(status == eslERANGE) { 
      /* matrix was too big, alignment not computed, failover to HMM banded CYK with no posteriors */
      cm->align_opts &= ~CM_ALIGN_OPTACC;
      cm->align_opts &= ~CM_ALIGN_POST;
      cm->align_opts |= CM_ALIGN_CYK;
      /* Note that we double max matrix size in next call to be safe,
       * this should be overkill because we know that our Inside
       * search stage using the same bands was able to use a matrix
       * less than mxsize_limit. If we can't do it now in twice
       * that, something has gone horribly wrong. (Note that the
       * required matrix size will be bigger than for an Inside scan,
       * because of the required shadow matrix, but that's roughly 25%
       * the size of the DP matrix, so the total size required for
       * alignment should never exceed twice what the Inside scan
       * required.)
       */
      status = DispatchSqAlignment(cm, pli->errbuf, sq2aln, -1, 2*mxsize_limit, hit->mode, pli->cur_pass_idx,
				   TRUE, /* TRUE: cp9b bands are valid, don't recalc them */
				   NULL, NULL, NULL, &adata);
      if (status == eslERANGE) ESL_XFAIL(eslEINVAL, pli->errbuf, "pli_align_hit() alignment HB retry mx too big, this shouldn't happen");
      else if(status != eslOK) goto ERROR;
    }
    pli->acct[pli->cur_pass_idx].n_aln_hb++;
    esl_stopwatch_Stop(watch); /* we started it above before we calc'ed the CP9 bands */ 
  }
  else { /* do non-HMM-banded alignment (! (cm->align_opts & CM_ALIGN_HBANDED)) */
    esl_stopwatch_Start(watch);
    if((status = DispatchSqAlignment(cm, pli->errbuf, sq2aln, -1, mxsize_limit, hit->mode, pli->cur_pass_idx,
				     FALSE, NULL, NULL, NULL, &adata)) != eslOK) goto ERROR;
    pli->acct[pli->cur_pass_idx].n_aln_dccyk++;
    esl_stopwatch_Stop(watch);
  }
  /* ParsetreeDump(stdout, tr, cm, sq2aln->dsq); */
    
  /* add null3 correction to sc if nec */
  if(pli->do_null3) { 
    ScoreCorrectionNull3CompUnknown(cm->abc, cm->null, sq2aln->dsq, 1, sq2aln->L, cm->null3_omega, &null3_correction);
    adata->sc  -= null3_correction;
    hit->bias   = null3_correction;
  }

  /* create the CM_ALIDISPLAY object */
  if((status = cm_alidisplay_Create(cm, pli->errbuf, adata, sq, hit->start, 
				    (cm->align_opts & CM_ALIGN_HBANDED) ? cm->cp9b->tau : -1., /* what was tau, if we used HMM bands */
				    watch->elapsed, &(hit->ad))) != eslOK) goto ERROR;

  /* clean up and return */
  cm->align_opts = pli->cm_align_opts; /* restore these */
  if(adata  != NULL) cm_alndata_Destroy(adata, FALSE); /* FALSE: don't free adata->sqp (sq2aln) */
  if(sq2aln != NULL) esl_sq_Destroy(sq2aln); 
  if(watch  != NULL) esl_stopwatch_Destroy(watch); 

  return eslOK;

 ERROR:
  cm->align_opts = pli->cm_align_opts; /* restore these */
  if(adata  != NULL) cm_alndata_Destroy(adata, FALSE); /* FALSE: don't free adata->sqp (sq2aln) */
  if(sq2aln != NULL) esl_sq_Destroy(sq2aln); 
  if(watch  != NULL) esl_stopwatch_Destroy(watch);
  hit->ad = NULL;
  return status;
}

/* Function:  pli_scan_mode_read_cm()
 * Synopsis:  Read a CM from the CM file, mid-pipeline.
 * Incept:    EPN, Thu Mar  1 15:00:27 2012
 *
 * Purpose:   When in scan mode, we don't read the CM until we know
 *            we're going to need it, i.e. at least one envelope has
 *            survived all HMM filters (or HMM filters are turned
 *            off). Here, we read the CM from the file, configure it
 *            and return it in <ret_cm>. We also update the pipeline
 *            regarding the CM we just read.
 *
 *            <p7_evparam> will be NULL and <p7_max_length> will be 0
 *            (bot are irrelevant) unless pli->do_hmmonly_cur is TRUE.
 *
 * Returns:   <eslOK> on success. <ret_cm> contains the CM.
 *
 * Throws:    <eslEMEM> on allocation failure
 *            <eslEINCOMPAT> on contract violation.
 *            In both case, *ret_cm set to NULL, pli->errbuf filled.
 */
int
pli_scan_mode_read_cm(CM_PIPELINE *pli, off_t cm_offset, float *p7_evparam, int p7_max_length, CM_t **ret_cm)
{
  int status; 
  CM_t *cm = NULL;
  int  check_fcyk_beta;  /* TRUE if we just read a CM and we need to check if its beta1 == pli->fcyk_beta */
  int  check_final_beta; /* TRUE if we just read a CM and we need to check if its beta2 == pli->final_beta */
  int   W_from_cmdline;     /* -1 (W not set on cmdline) unless pli->use_wcx is TRUE, which means --wcx was enabled */

  if (pli->mode != CM_SCAN_MODELS) ESL_FAIL(eslEINCOMPAT, pli->errbuf, "pli_scan_mode_read_cm(), pipeline isn't in SCAN mode");
  if (*ret_cm != NULL) ESL_FAIL(eslEINCOMPAT, pli->errbuf, "pli_scan_mode_read_cm(), *ret_cm != NULL");

#ifdef HMMER_THREADS
  /* lock the mutex to prevent other threads from reading the file at the same time */
  if (pli->cmfp->syncRead) { 
    if (pthread_mutex_lock (&pli->cmfp->readMutex) != 0) ESL_FAIL(eslESYS, pli->errbuf, "mutex lock failed");
  }
#endif
  cm_file_Position(pli->cmfp, cm_offset);
  /* Read the filter HMM (cm->fp7) only for --msvband / --vitband, which
   * call p7_ProfileConfig(cm->fp7,...) in envelope band derivation. No
   * other scan path uses cm->fp7 (search alignment never sets
   * CM_ALIGN_P7BANDED), and reading it costs time and memory per CM read
   * (brief 26_0821-191). */
  if((status = cm_file_Read(pli->cmfp, (pli->do_msvband || pli->do_vitband), &(pli->abc), &cm)) != eslOK) ESL_FAIL(status, pli->errbuf, "%s", pli->cmfp->errbuf);
#ifdef HMMER_THREADS
  if (pli->cmfp->syncRead) { 
    if (pthread_mutex_unlock (&pli->cmfp->readMutex) != 0) ESL_EXCEPTION(eslESYS, "mutex unlock failed");
  }
#endif    

  /* from here on, this function is very similar to
   * cmsearch.c:configure_cm() 
   */

  cm->config_opts = pli->cm_config_opts;
  cm->align_opts  = pli->cm_align_opts;
  /* check if we need to recalculate QDBs prior to building the scan matrix in cm_Configure() 
   * (we couldn't do this until we read the CM file to find out what cm->qdbinfo->beta1/beta2 were 
   */
  check_fcyk_beta  = (pli->fcyk_cm_search_opts  & CM_SEARCH_QDB) ? TRUE : FALSE;
  check_final_beta = (pli->final_cm_search_opts & CM_SEARCH_QDB) ? TRUE : FALSE;
  if((status = CheckCMQDBInfo(cm->qdbinfo, pli->fcyk_beta, check_fcyk_beta, pli->final_beta, check_final_beta)) == eslFAIL) { 
    cm->config_opts   |= CM_CONFIG_QDB;
    cm->qdbinfo->beta1 = pli->fcyk_beta;
    cm->qdbinfo->beta2 = pli->final_beta;
  }
  /* else we don't have to change cm->qdbinfo->beta1/beta2 */
  
  W_from_cmdline = pli->do_wcx ? (int) (cm->clen * pli->wcx) : -1; /* -1: use W from CM file */
  if((status = cm_Configure(cm, pli->errbuf, W_from_cmdline)) != eslOK) goto ERROR;
  /* update the pipeline about the model */
  if((status = cm_pli_NewModel(pli, CM_NEWMODEL_CM, cm, cm->clen, cm->W, CMCountNodetype(cm, MATP_nd),
			       NULL, NULL, p7_evparam, p7_max_length, pli->cur_cm_idx, pli->cur_clan_idx, NULL)) /* NULL: om, bg, glocal_kh */
     != eslOK) goto ERROR;
  
  *ret_cm = cm;
  return eslOK;

 ERROR: 
  if(cm != NULL) FreeCM(cm);
  *ret_cm = NULL;
  return status;
}

/* Function:  pli_copy_subseq()
 * Incept:    EPN, Tue Aug  9 11:13:02 2011
 *
 * Purpose: Copy a subsequence of an existing sequence <src_sq>
 *           starting at position <i>, of length <L> to another
 *           sequence object <dest_sq>. Copy only residues from
 *           <i>..<i>+<L>-1. <dest_sq> must be pre-allocated.
 *
 * Returns: eslOK on success. 
 */
void
pli_copy_subseq(const ESL_SQ *src_sq, ESL_SQ *dest_sq, int64_t i, int64_t L)
{ 
  /*printf("entering pli_copy_subseq i: %" PRId64 " j: %" PRId64 " L: %" PRId64 " start-end: %" PRId64 "... %" PRId64 "\n",
    i, i+L-1, L, src_sq->start, src_sq->end);
    fflush(stdout);*/

  esl_sq_Reuse(dest_sq);
  esl_sq_GrowTo(dest_sq, L);
  memcpy((void*)(dest_sq->dsq+1), src_sq->dsq+i, L * sizeof(ESL_DSQ));
  dest_sq->dsq[0] = dest_sq->dsq[L+1] = eslDSQ_SENTINEL;
  dest_sq->n      = L;
  dest_sq->L      = src_sq->L;

  if(src_sq->start <= src_sq->end) { 
    ESL_DASSERT1((L <= (src_sq->end - src_sq->start + 1)));
    /*assert(L <= (src_sq->end - src_sq->start + 1));*/
    dest_sq->start = src_sq->start  + i - 1;
    dest_sq->end   = dest_sq->start + L - 1;
  }
  else { 
    ESL_DASSERT1((L <= (src_sq->start - src_sq->end + 1)));
    /*assert(L <= (src_sq->start - src_sq->end + 1));*/
    dest_sq->start = src_sq->end    + L - 1;
    dest_sq->end   = dest_sq->start - L + 1;
  }
  /*printf("leaving copy_subseq dest_sq->start..end: %" PRId64 " %" PRId64 " n: %" PRId64 "\n",
    dest_sq->start, dest_sq->end, dest_sq->n);*/

  esl_sq_SetName     (dest_sq, src_sq->name);
  esl_sq_SetAccession(dest_sq, src_sq->acc);
  esl_sq_SetDesc     (dest_sq, src_sq->desc);

  return;
}

/* Function:  pli_describe_pass()
 * Date:      EPN, Tue Nov 29 04:39:38 2011
 *
 * Purpose:   Translate internal flags for pipeline pass index
 *            into human-readable strings, for clearer output.
 * 
 * Args:      pass_idx - a pipeline pass index
 *                       PLI_PASS_CM_SUMMED | PLI_PASS_STD_ANY | PLI_PASS_5P_ONLY_FORCE |
 *                       PLI_PASS_3P_ONLY_FORCE | PLI_PASS_5P_AND_3P_FORCE | PLI_PASS_HMM_ONLY_ANY
 *
 * Returns:   the appropriate string
 */
char *
pli_describe_pass(int pass_idx) 
{
  switch (pass_idx) {
  case PLI_PASS_CM_SUMMED:       return "(standard and truncated passes)"; break;
  case PLI_PASS_STD_ANY:         return "(full sequences)";                break;
  case PLI_PASS_5P_ONLY_FORCE:   return "(5' terminal sequence regions)";  break;
  case PLI_PASS_3P_ONLY_FORCE:   return "(3' terminal sequence regions)";  break;
  case PLI_PASS_5P_AND_3P_FORCE: return "(full sequences short enough to contain a 5' and 3' truncated hit)"; break;
  case PLI_PASS_5P_AND_3P_ANY:   return "(full sequences, allowing truncated hits)"; break;
  case PLI_PASS_HMM_ONLY_ANY:    return "(HMM only mode: full sequences, allowing truncated hits)"; break;
  default: cm_Fail("bogus pipeline pass index %d\n", pass_idx); break;
  }
  return "";
}

/* Function:  pli_describe_hits_for_pass()
 * Date:      EPN, Thu Apr 19 05:50:54 2012
 *
 * Purpose:   Translate internal flags for pipeline pass index
 *            into human-readable strings describe types of hits
 *            found in that pass, for clearer output.
 * 
 * Args:      pass_idx - a pipeline pass index
 *                       PLI_PASS_CM_SUMMED | PLI_PASS_STD_ANY | PLI_PASS_5P_ONLY_FORCE |
 *                       PLI_PASS_3P_ONLY_FORCE | PLI_PASS_5P_AND_3P_FORCE | PLI_PASS_HMM_ONLY_ANY
 *
 * Returns:   the appropriate string
 */
char *
pli_describe_hits_for_pass(int pass_idx) 
{
  switch (pass_idx) {
  case PLI_PASS_CM_SUMMED:       return "CM hits reported:";                     break;
  case PLI_PASS_STD_ANY:         return "non-truncated CM hits reported:";       break;
  case PLI_PASS_5P_ONLY_FORCE:   return "5' truncated CM hits reported:";        break;
  case PLI_PASS_3P_ONLY_FORCE:   return "3' truncated CM hits reported:";        break;
  case PLI_PASS_5P_AND_3P_FORCE: return "5' and 3' truncated CM hits reported:"; break;
  case PLI_PASS_5P_AND_3P_ANY:   return "CM hits reported:";                     break;
  case PLI_PASS_HMM_ONLY_ANY:    return "HMM hits reported:";                    break;
  default: cm_Fail("bogus pipeline pass index %d\n", pass_idx); break;
  }
  return "";
}

/* Function:  pli_mxsize_limit_from_W()
 * Date:      EPN, Fri May 30 15:28:04 2014
 *
 * Purpose:   Determine the HMM banded matrix size limit dependent on
 *            W. This is used separately for each model in the pipeline
 *            unless the user set --mxsize in 'cmsearch' or 'cmscan'.
 * 
 * Args:      W: cm->W, the window length for the current CM
 *
 * Returns:   the maximum matrix size for the given W.
 */
float 
pli_mxsize_limit_from_W(int W)
{
  float mxsize;

  mxsize  = (float) W - (float) DEFAULT_HB_MXSIZE_MIN_W;
  mxsize /= (float) DEFAULT_HB_MXSIZE_MAX_W  - (float) DEFAULT_HB_MXSIZE_MIN_W;
  mxsize *= (float) DEFAULT_HB_MXSIZE_MAX_MB - (float) DEFAULT_HB_MXSIZE_MIN_MB;
  mxsize += (float) DEFAULT_HB_MXSIZE_MIN_MB;

  /* at this point, mxsize is probably less than the minimum allowed (DEFAULT_HB_MXSIZE_MIN_MB)
   * (depending on what that's set to). It may even be a negative number! So it's important
   * to enforce the minimum and maximum here.
   */
  mxsize = ESL_MIN(mxsize, DEFAULT_HB_MXSIZE_MAX_MB);
  mxsize = ESL_MAX(mxsize, DEFAULT_HB_MXSIZE_MIN_MB);

  /*printf("in mxsize_limit_from_W(): W: %d returning %.3f\n", W, mxsize);*/
  return mxsize;
}

/* Function:  pli_check_one_or_zero_envelopes()
 * Date:      EPN, Tue Jun  5 11:06:15 2018
 *
 * Purpose:   Given a set of envelopes for all passes, check 
 *            if all passes have 0 or 1 envelopes. Return '1'
 *            if all passes have 0 or 1 envelopes, or 0 if 
 *            not.
 * 
 * Args:      nA:  [0..p..NPLI_PASSES] number of envelopes 
 *
 * Returns:   '1' if all values in nA are 0 or 1
 */
int
pli_check_one_or_zero_envelopes(int *nA)
{
  int p;

  for(p = PLI_PASS_STD_ANY; p < NPLI_PASSES; p++) { 
    if(nA[p] != 0 && nA[p] != 1) return 0;
  }
  return 1;
}

/* Function:  pli_get_pass_of_best_envelope()
 * Date:      EPN, Tue Jun  5 11:13:17 2018
 *
 * Purpose:   Given a set of envelopes for all passes, return 
 *            pass index that has envelope with the highest score.
 * 
 * Args:      bAA: [0..p..NPLI_PASSES][0..i..nA[p]-1] envelope bit scores
 *            nA:  [0..p..NPLI_PASSES] number of envelopes 
 *
 * Returns:   <best_idx> index of pass with highest scoring envelope
 *            -1 if all passes have zero envelopes
 */
int
pli_get_pass_of_best_envelope(float **bAA, int *nA)
{
  int p;
  int i;
  int best_idx = -1;
  float best_sc = 0.;

  for(p = PLI_PASS_STD_ANY; p < NPLI_PASSES; p++) { 
    for(i = 0; i < nA[p]; i++) { 
      if(best_idx == -1 || bAA[p][i] > best_sc) { 
        best_idx = p; 
        best_sc  = bAA[p][i];
      }
    }
  }

  return best_idx;
}

/* Function:  pli_check_full_length_envelopes()
 * Date:      EPN, Tue Jun  5 11:23:07 2018
 * 
 * Purpose:   Given a set of envelopes for all passes, 
 *            check if all envelopes include the full sequence.
 *
 * Args:      sAA: [0..p..NPLI_PASSES][0..i..nA[p]-1] envelope start positions 
 *            eAA: [0..p..NPLI_PASSES][0..i..nA[p]-1] envelope end positions 
 *            nA:  [0..p..NPLI_PASSES] number of envelopes 
 *            L:   length of sequence
 *
 * Returns:   '1' if all envelopes include the full sequence
 *            '0' if not, or if there are zero envelopes
 */
int
pli_check_full_length_envelopes(int64_t **sAA, int64_t **eAA, int *nA, int64_t L)
{
  int p;
  int i;
  int at_least_one = 0;

  for(p = PLI_PASS_STD_ANY; p < NPLI_PASSES; p++) { 
    for(i = 0; i < nA[p]; i++) { 
      at_least_one = 1;
      if(sAA[p][i] != 1 || eAA[p][i] != L) { 
        return 0;
      }
    }
  }

  return at_least_one;
}

/* Function:  pli_check_overlap_envelopes()
 * Date:      EPN, Tue Jun  5 11:32:39 2018
 * 
 * Purpose:   Given a set of envelopes for all passes, 
 *            check if all envelopes overlap by at least <min_fract>
 *            with best envelope, which is specified by <best_pass_idx>
 *            and <best_env_idx>.
 *
 * Args:      sAA: [0..p..NPLI_PASSES][0..i..nA[p]-1] envelope start positions 
 *            eAA: [0..p..NPLI_PASSES][0..i..nA[p]-1] envelope end positions 
 *            nA:  [0..p..NPLI_PASSES] number of envelopes 
 *            best_pass_idx: pass idx of best envelope
 *            best_env_idx:  envelope idx of best envelope
 *            start_offset:  offset to add to start and end of envelopes in PLI_PASS_3P_ONLY_FORCE pass
 *            min_fract:     minimum fraction of overlap
 *            ret_val:       RETURN: filled with '1' if all envelopes overlap sufficiently
 *            errbuf:        error message buffer
 *
 * Returns:   eslOK on success, *ret_pass filled
 *            ! eslOK on an error, errbuf filled
 */
int
pli_check_overlap_envelopes(int64_t **sAA, int64_t **eAA, int *nA, int best_pass_idx, int best_env_idx, int64_t start_offset, float min_fract, int *ret_val, char *errbuf)
{
  int status;
  int p;
  int i;
  int imax;
  int64_t best_start;
  int64_t best_end;
  int64_t best_len;
  int64_t cur_start;
  int64_t cur_end;
  int64_t cur_len;
  int64_t cur_olap = -1;
  int violation = 0; 

  best_start = sAA[best_pass_idx][best_env_idx];
  best_end   = eAA[best_pass_idx][best_env_idx];
  if(best_pass_idx == PLI_PASS_3P_ONLY_FORCE) { 
    best_start += start_offset; 
    best_end   += start_offset; 
  }
  best_len = best_end - best_start + 1;

  for(p = PLI_PASS_STD_ANY; p < NPLI_PASSES; p++) { 
    imax = nA[p]; /* need to set this before loop because our break loop convention sets p to NPLI_PASSES+1 so check of nA[p] would be out of bounds after that */
    for(i = 0; i < imax; i++) { 
      if(p != best_pass_idx || i != best_env_idx) { 
        cur_start = sAA[p][i];
        cur_end   = eAA[p][i];
        if(p == PLI_PASS_3P_ONLY_FORCE) { 
          cur_start += start_offset; 
          cur_end   += start_offset; 
        }
        cur_len = cur_end - cur_start + 1;
        if((status = cm_tophits_OverlapNres(cur_start, cur_end, best_start, best_end, &cur_olap, errbuf)) != eslOK) return status;
        /*printf("returned from cm_tophits_OverlapNres, cur_start: %" PRId64 " cur_end: %" PRId64 "best_start: %" PRId64 " best_end: %" PRId64 " cur_olap: %" PRId64 "\n", cur_start, cur_end, best_start, best_end, cur_olap);*/
        if(cur_olap < (ESL_MIN(best_len, cur_len) * min_fract)) { 
          /* break loop */
          violation = 1; 
          i = imax+1;
          p = NPLI_PASSES+1;
        }
      }
    }
  }

  if(violation) { /* at least one hit does not overlap sufficiently */
    *ret_val = 0;
  }
  else { /* all hits overlap sufficiently */
    *ret_val = 1;
  }

  return eslOK;
}

#if 0
/* EPN, Fri Mar 2 13:46:18 2012 
 * This function was developed when I was experimenting with using
 * multiple HMM filters, which was later scrapped. It's left here for
 * reference.
 */

/* Function:  merge_windows_from_two_lists()
 * Synopsis:  Merge two sorted lists of windows into one, collapsing overlapping windows together. 
 * Incept:    EPN, Mon Nov 29 14:47:40 2010
 *
 * Purpose:   Given two lists of windows, merge them into one list
 *            by collapsing any overlapping windows into a single window. 
 *
 *            Each window in list 1 is defined as:
 *            <ws1[i]>..we1[i] for i=0..<nwin1-1>
 *
 *            Each window in list 2 is defined as:
 *            <ws2[i]>..we2[i] for i=0..<nwin2-1>
 *
 *            The windows within each list must be sorted in
 *            increasing order and be non-overlapping, i.e. the
 *            following must hold:
 *
 *            ws1[i] <  ws1[j] for all i < j.
 *            ws1[i] <= we1[i] for all i.
 *
 *            ws2[i] <  ws2[j] for all i < j.
 *            ws2[i] <= we2[i] for all i.
 *
 *            Note, we check that these conditions hold at the
 *            beginning of the function, and return eslEINVAL if not.
 *
 *            A new list is created and returned, as <mws>,
 *            <mwe>, and <nmwin>, start, end positions and 
 *            number of windows respectively. 
 *
 *            The lowest P-value of any of the merged windows is also
 *            kept, and returned in <ret_mwp>, <ret_mwp[i]> is the
 *            lowest P-value of any of the P-values from <wp1>/<wp2>
 *            for windows that were merged together to create
 *            <mws>..<mwe>. If the P-value was from a window in list 1
 *            (<wp1>), <ret_mwl[i]> is set as 1, if it is from a
 *            window from list 2 (<wp2>), <ret_mwl[i]> is set as 2.
 * 
 * Returns:   New merged list in <ret_mws>, <ret_mwe>, <ret_mwp>,
 *            <ret_mwl>, <ret_nmwin>, storing start position, end
 *            position, P-value and list origin of each of the
 *            <ret_nmwin> windows in the merged list.
 */
int
merge_windows_from_two_lists(int64_t *ws1, int64_t *we1, double *wp1, int *wl1, int nwin1, int64_t *ws2, int64_t *we2, double *wp2, int *wl2, int nwin2, int64_t **ret_mws, int64_t **ret_mwe, double **ret_mwp, int **ret_mwl, int *ret_nmwin)
{
  int status;
  int64_t *mws = NULL;
  int64_t *mwe = NULL;
  double  *mwp = NULL;
  int     *mwl = NULL;
  int nmwin;
  int mi, i1, i2;
  int nalloc;

  /* check that our required conditions hold */
  for(i1 = 0; i1 < nwin1-1; i1++) if(ws1[i1] >= ws1[i1+1]) return eslEINVAL;
  for(i2 = 0; i2 < nwin2-1; i2++) if(ws2[i2] >= ws2[i2+1]) return eslEINVAL;
  for(i1 = 0; i1 < nwin1; i1++) if(ws1[i1] > we1[i1]) return eslEINVAL;
  for(i2 = 0; i2 < nwin2; i2++) if(ws2[i2] > we2[i2]) return eslEINVAL;

  nalloc = nwin1 + nwin2; /* we'll never exceed this */
  ESL_ALLOC(mws, sizeof(int64_t) * ESL_MAX(1, nalloc)); // avoid 0 malloc 
  ESL_ALLOC(mwe, sizeof(int64_t) * ESL_MAX(1, nalloc));
  ESL_ALLOC(mwp, sizeof(double)  * ESL_MAX(1, nalloc));
  ESL_ALLOC(mwl, sizeof(int)     * ESL_MAX(1, nalloc));

  i1 = 0;
  i2 = 0;
  mi = 0;
  while(i1 < nwin1 || i2 < nwin2) { 
    if((i1 < nwin1) && ((i2 == nwin2) || (ws1[i1] < ws2[i2]))) {
      /**************************************************
       * case 1: our next hit, in order is from list 1 *
       **************************************************/
      /* initialize merged hit as copy of hit from list 1 */
      mws[mi] = ws1[i1]; /* our merged window begins at ws1[i1], this won't change */
      mwp[mi] = wp1[i1]; /* for now, our best P-value is wp1[i1] */
      mwl[mi] = wl1[i1]; /* for now, our best P-value comes from list 1 */
      mwe[mi] = we1[i1]; /* for now, our merged window ends at we1[i1] */
      /* merge with all overlapping windows in list 2 */
      while((i2 < nwin2) && (mwe[mi] >= ws2[i2])) { /* check all windows in list 2 that overlap with our current list 1 window */
	mwe[mi] = ESL_MAX(mwe[mi], we2[i2]); /* our merged window now ends at larger of mwe[me] and we2[i2] */
	if(wp2[i2] < mwp[mi]) { 
	  mwp[mi] = wp2[i2];  /* our best P-value now is wp2[i2] */
	  mwl[mi] = wl2[i2];  /* our best P-value now comes from list 2 */
	}
	i2++;
      }
      i1++;
      /* finally, if we merged any windows from list 2, our window is possibly larger, 
       * so we merge with all now-overlapping windows in list 1 */
      while((i1 < nwin1) && (mwe[mi] >= ws1[i1])) { 
	mwe[mi] = ESL_MAX(mwe[mi], we1[i1]); /* our merged window now ends at larger of mwe[me] and we2[i2] */
	if(wp1[i1] < mwp[mi]) { 
	  mwp[mi] = wp1[i1];  /* our best P-value now is wp1[i1] */
	  mwl[mi] = wl1[i1];  /* our best P-value now comes from list 1 */
	}
	i1++;
      }
      mi++;
    }
    else { 
      /****************************************************************************************************************
       * case 2: our next hit, in order is from list 2, same code as case 1, with list 1 and list 2 variables inverted *
       ****************************************************************************************************************/
      /* initialize merged hit as copy of hit from list 2 */
      mws[mi] = ws2[i2]; /* our merged window begins at ws1[i2], this won't change */
      mwp[mi] = wp2[i2]; /* for now, our best P-value is wp2[i2] */
      mwl[mi] = wl2[i2]; /* for now, our best P-value comes from list 2 */
      mwe[mi] = we2[i2]; /* for now, our merged window ends at we2[i2] */
      /* merge with all overlapping windows in list 1 */
      while((i1 < nwin1) && (mwe[mi] >= ws1[i1])) { /* check all windows in list 1 that overlap with our current list 2 window */
	mwe[mi] = ESL_MAX(mwe[mi], we1[i1]); /* our merged window now ends at larger of mwe[me] and we1[i1] */
	if(wp1[i1] < mwp[mi]) { 
	  mwp[mi] = wp1[i1];  /* our best P-value now is wp1[i1] */
	  mwl[mi] = wl1[i1];  /* our best P-value now comes from list 1 */
	}
	i1++;
      }
      i2++;
      /* finally, if we merged any windows from list 1, our window is possibly larger, 
       * so we merge with all now-overlapping windows in list 2 */
      while((i2 < nwin2) && (mwe[mi] >= ws2[i2])) { /* check all windows in list 2 that overlap with our current list 1 window */
	mwe[mi] = ESL_MAX(mwe[mi], we2[i2]); /* our merged window now ends at larger of mwe[me] and we2[i2] */
	if(wp2[i2] < mwp[mi]) { 
	  mwp[mi] = wp2[i2];  /* our best P-value now is wp2[i2] */
	  mwl[mi] = wl2[i2];  /* our best P-value now comes from list 2 */
	}
	i2++;
      }
      mi++;
    }
  }
  nmwin = mi;

  /*
  for(i1 = 0; i1 < nwin1; i1++) printf("list1 win %5d  %10" PRId64 "..%10" PRId64 " P: %10g\n", i1, ws1[i1], we1[i1], wp1[i1]);
  printf("\n");
  for(i2 = 0; i2 < nwin2; i2++) printf("list2 win %5d  %10" PRId64 "..%10" PRId64 " P: %10g\n", i2, ws2[i2], we2[i2], wp2[i2]);
  printf("\n");
  for(mi = 0; mi < nmwin; mi++) printf("mlist win %5d  %10" PRId64 "..%10" PRId64 " P: %10g  %d\n", mi, mws[mi], mwe[mi], mwp[mi], mwl[mi]);
  printf("\n");
  */

  *ret_mws = mws;
  *ret_mwe = mwe;
  *ret_mwp = mwp;
  *ret_mwl = mwl;
  *ret_nmwin = nmwin;

  return eslOK;

 ERROR:
  return status;
}
#endif

