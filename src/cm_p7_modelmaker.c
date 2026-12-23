/* cm_p7_modelmaker.c
 * EPN, Tue Aug  5 15:32:34 2008
 *
 * Construct a p7 model from CM and its CP9 HMM.
 */
#include <esl_config.h>
#include <p7_config.h>
#include "config.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <ctype.h>

#include "easel.h"		
#include "esl_exponential.h"		
#include "esl_msa.h"		
#include "esl_gumbel.h"
#include "esl_random.h"
#include "esl_randomseq.h"
#include "esl_stack.h"
#ifdef HMMER_THREADS
#include "esl_threads.h"
#include "esl_workqueue.h"
#endif
#include "esl_vectorops.h"
#include "esl_wuss.h"

#include "hmmer.h"

#include "infernal.h"

/* A p7 HMM's EFFN line is rejected by HMMER's reader (p7_hmmfile.c) unless it is
 * strictly positive, but `cmbuild --eset 0` sets cm->eff_nseq to exactly 0, which
 * an ML p7 filter HMM inherits verbatim (below). Floor it here so the written
 * filter HMM stays loadable; the CM's own EFFN line is untouched (0 is legal
 * there). 1e-6 is the smallest value HMMER's "%f" EFFN writer prints as nonzero,
 * so --eset 0 still reads as effectively zero. It only changes the recorded
 * number, not any probability. brief 26_0824-079.
 */
#define CM_P7_FILTER_EFFN_MIN 0.000001

/* Function: BuildP7HMM_MatchEmitsOnly()
 * Incept:   EPN, Tue Aug  5 15:33:00 2008
 * 
 * Purpose:  Create and fill a P7_HMM object from a CM and its CP9 HMM.
 *           Copy only the match emissions of the CP9 HMM, the rest of 
 *           the p7 model parameters are irrelevant. 
 * 
 * Args:     cm        - the cm
 *           cp9       - the cp9 HMM to build the p7 HMM from (usually cm->cp9loc)
 *           ret_p7    - RETURN: new p7 model 
 *           
 * Return:   eslOK   on success
 *
 * Throws:   eslEINCOMPAT on contract violation
 *           eslEMEM on memory error
 */
int
BuildP7HMM_MatchEmitsOnly(CM_t *cm, CP9_t *cp9, P7_HMM **ret_p7)
{
  int        status;
  P7_HMM     *hmm = NULL;        /* RETURN: new hmm */
  int        k;

  if(cp9 == NULL)         return eslEINCOMPAT; 
  if(cp9->M != cm->clen)  return eslEINCOMPAT;

  if ((hmm    = p7_hmm_Create(cm->clen, cm->abc)) == NULL)  return eslEMEM;
  if ((status = p7_hmm_Zero(hmm))                 != eslOK) return status;

  /* copy only match emissions */
  for (k = 1; k <= cm->clen; k++) esl_vec_FCopy(cp9->mat[k], cm->abc->K, hmm->mat[k]);

  /* parameterize, hacked from hmmer/p7_prior.c::p7_ParameterEstimation() */
  /* match transitions */
  for (k = 1; k <= hmm->M; k++) esl_vec_FNorm(hmm->t[k],   3); 

  /* insert transitions */
  for (k = 1; k <= hmm->M; k++) esl_vec_FNorm(hmm->t[k]+3, 2); 

  /* delete transitions */
  for (k = 1; k < hmm->M; k++) esl_vec_FNorm(hmm->t[k]+5, 2); 
  /* For k=0, which is unused; convention sets TMM=1.0, TMD=0.0
   * For k=M, TMM = 1.0 (to the E state) and TMD=0.0 (no next D; must go to E).
   */
  hmm->t[0][p7H_DM] = hmm->t[hmm->M][p7H_DM] = 1.0;
  hmm->t[0][p7H_DD] = hmm->t[hmm->M][p7H_DD] = 0.0;

  /* insert emissions */
  for (k = 0; k <= hmm->M; k++) esl_vec_FNorm(hmm->ins[k], hmm->abc->K); /* normalize inserts (0.25 each) */

  p7_hmm_SetName(hmm, cm->name);
  p7_hmm_SetAccession(hmm, cm->acc);
  p7_hmm_SetDescription(hmm, cm->desc);
  p7_hmm_SetCtime(hmm);
  if((status = p7_hmm_SetConsensus(hmm, NULL)) != eslOK) goto ERROR;
  if(cm->comlog != NULL) { 
    if((status = esl_strdup(cm->comlog, -1, &(hmm->comlog))) != eslOK) goto ERROR;
  }
  else { 
    hmm->comlog = NULL;
  }

  hmm->eff_nseq = ESL_MAX(cm->eff_nseq, CM_P7_FILTER_EFFN_MIN);
  hmm->nseq     = cm->nseq;
  hmm->checksum = 0;

  *ret_p7 = hmm;

  return eslOK;

 ERROR: 
  if(hmm != NULL) p7_hmm_Destroy(hmm);
  return status;
}

/* Function: cm_cp9_to_p7()
 * Incept:   EPN, Fri Sep 24 13:46:37 2010
 * 
 * Purpose:  Create and fill a P7_HMM object from a CM and a CP9 HMM.
 * 
 * Args:     cm     - the cm, must have a cp9 model in it.
 *           cp9    - the CP9 HMM, usually cm->cp9loc
 *           errbuf - for error messages
 *
 * Return:   eslOK on success
 * Throws:   eslEINCOMPAT on contract violation, errbuf filled.
 *           eslEMEM on memory error, errbuf filled.
 */
int
cm_cp9_to_p7(CM_t *cm, CP9_t *cp9, char *errbuf)
{
  int        status;
  int        k;

  /* contract check */
  if(cp9 == NULL)            ESL_XFAIL(eslEINCOMPAT, errbuf, "trying to create a p7 from cp9 HMM, but cp9 is NULL");
  if(cm->mlp7 != NULL)       ESL_XFAIL(eslEINCOMPAT, errbuf, "trying to create ml p7, but it already exists");
  if(cm->W == 0)             ESL_XFAIL(eslEINCOMPAT, errbuf, "trying to create ml p7, cm->W is 0");
  if(cp9->M != cm->clen)     ESL_XFAIL(eslEINCOMPAT, errbuf, "trying to create ml p7, cm->clen != cp9->M");
  if(cm->cmcons == NULL)     ESL_XFAIL(eslEINCOMPAT, errbuf, "trying to create ml p7, cm->cmcons is NULL, we need it's structure string");

  if ((cm->mlp7 = p7_hmm_Create(cm->clen, cm->abc)) == NULL) ESL_XFAIL(eslEMEM, errbuf, "out of memory");
  p7_hmm_Zero(cm->mlp7);

  /* copy transitions */
  for (k = 0; k <= cm->mlp7->M; k++) { 
    cm->mlp7->t[k][p7H_MM] = cp9->t[k][CTMM];
    cm->mlp7->t[k][p7H_MI] = cp9->t[k][CTMI];
    cm->mlp7->t[k][p7H_MD] = cp9->t[k][CTMD];
    cm->mlp7->t[k][p7H_IM] = cp9->t[k][CTIM];
    cm->mlp7->t[k][p7H_II] = cp9->t[k][CTII];
    cm->mlp7->t[k][p7H_DM] = cp9->t[k][CTDM];
    cm->mlp7->t[k][p7H_DD] = cp9->t[k][CTDD];
    /* note: the cp9 CTDI and CTID transitions do not exist the p7 model */
  }
  /* normalize match transitions */
  for (k = 1; k <= cm->mlp7->M; k++) esl_vec_FNorm(cm->mlp7->t[k],  3); 
  /* normalize insert transitions */
  for (k = 0; k < cm->mlp7->M; k++) esl_vec_FNorm(cm->mlp7->t[k]+3, 2); 
  /* normalize delete transitions */
  for (k = 1; k < cm->mlp7->M; k++) esl_vec_FNorm(cm->mlp7->t[k]+5, 2); 

  /* enforce HMMER conventions */
  cm->mlp7->t[cm->mlp7->M][p7H_MD] = 0.0;
  esl_vec_FNorm(cm->mlp7->t[cm->mlp7->M], 3);
  cm->mlp7->t[0][p7H_DM] = cm->mlp7->t[cm->mlp7->M][p7H_DM] = 1.0;
  cm->mlp7->t[0][p7H_DD] = cm->mlp7->t[cm->mlp7->M][p7H_DD] = 0.0;

  /* enforce INFERNAL CP9 convention, the 0'th node's MM transition is really begin[0] */
  cm->mlp7->t[0][p7H_MM] = cp9->begin[1];
  esl_vec_FNorm(cm->mlp7->t[0], 3);

  /* match emissions: copy, then normalize (should be unnec actually) */
  for (k = 1; k <= cm->clen; k++) esl_vec_FCopy(cp9->mat[k], cm->abc->K, cm->mlp7->mat[k]);
  for (k = 1; k <= cm->clen; k++) esl_vec_FNorm(cm->mlp7->mat[k], cm->abc->K);
  /* special case */
  esl_vec_FSet(cm->mlp7->mat[0], cm->mlp7->abc->K, 0.);
  cm->mlp7->mat[0][0] = 1.0;

  /* insert emissions: copy, then normalize (should be unnec actually) */
  for (k = 0; k <= cm->clen; k++) esl_vec_FCopy(cp9->ins[k], cm->abc->K, cm->mlp7->ins[k]);
  for (k = 0; k <= cm->clen; k++) esl_vec_FNorm(cm->mlp7->ins[k], cm->abc->K);

  /* copy cm->W as max_length */
  cm->mlp7->max_length = cm->W;

  p7_hmm_SetName       (cm->mlp7, cm->name);
  p7_hmm_SetAccession  (cm->mlp7, cm->acc);
  p7_hmm_SetDescription(cm->mlp7, cm->desc);
  p7_hmm_SetCtime      (cm->mlp7);
  if((status = p7_hmm_SetConsensus(cm->mlp7, NULL)) != eslOK) ESL_XFAIL(status, errbuf, "out of memory");
  if(cm->comlog != NULL) { 
    if((status = esl_strdup(cm->comlog, -1, &(cm->mlp7->comlog))) != eslOK) goto ERROR;
  }
  else { 
    cm->mlp7->comlog = NULL;
  }

  /* copy CM's RF annotation to mlp7 */
  if(cm->flags & CMH_RF && cm->rf != NULL) { 
    ESL_ALLOC(cm->mlp7->rf, sizeof(char) * (cm->clen+2));
    strcpy(cm->mlp7->rf, cm->rf);
    cm->mlp7->flags |= p7H_RF;
  }

  /* copy CM's consensus structure annotation to mlp7 */
  if(cm->cmcons != NULL) { 
    ESL_ALLOC(cm->mlp7->cs, sizeof(char) * (cm->clen+2));
    cm->mlp7->cs[0] = ' ';
    for(k = 1; k <= cm->clen; k++) { 
      cm->mlp7->cs[k] = cm->cmcons->cstr[k-1]; /* cmcons->cstr is 0..cm->clen-1, mlp7->cs is 1..cm->clen */
    }
    cm->mlp7->cs[cm->clen+1] = '\0';
    cm->mlp7->flags |= p7H_CS;
  }    

  cm->mlp7->eff_nseq = ESL_MAX(cm->eff_nseq, CM_P7_FILTER_EFFN_MIN);
  cm->mlp7->nseq     = cm->nseq;
  if(cm->flags & CMH_CHKSUM) { 
    cm->mlp7->checksum = cm->checksum;
    cm->mlp7->flags |= p7H_CHKSUM;
  }    
  else { 
    cm->mlp7->checksum = 0;
  }

  /* set the model composition */
  if ((status = p7_hmm_SetComposition(cm->mlp7)) != eslOK) ESL_XFAIL(status, errbuf, "out of memory");

  cm->flags |= CMH_MLP7; /* raise the P7 flag */

  return eslOK;

 ERROR:
  if(cm->mlp7 != NULL) { p7_hmm_Destroy(cm->mlp7); cm->mlp7 = NULL; }
  return status;
}

/* Cheap glocal-Forward lambda predictor (briefs 26_0719-053/26_0719-055,
 * deployed by brief 26_0719-054; supersedes the 2-feature 046/048/049 form).
 *
 * The glocal Forward E-value slope (GFLAMBDA) is predicted in closed form
 * from four model features instead of being reused from the local Forward
 * lambda:
 *     z0 = log(clen)                    z1 = mean_H
 *     z2 = mean_H^2                     z3 = log(min(eff_nseq, 20))
 * where mean_H is the mean per-column relative entropy (bits) of the match
 * emissions vs a uniform background (mean_relentropy_bits()) and eff_nseq is
 * the *calibrated HMM's own* effective sequence count, hmm->eff_nseq (brief
 * 26_0719-064; see the note in cm_p7_Calibrate()).
 * The coefficients are a z-scored OLS linear fit in log space (natural
 * log/exp), refit by brief 26_0719-055 on the combined pool of brief
 * 26_0719-053's 1053 held-out-validated multi-sequence families plus 64 real
 * nseq=1 models. Source of truth:
 * brief055_run/lambda_refit_nseq1.json -> results.H_mandatory.spec.
 *
 * Why this form: lambda error is depth-amplified (tau error is not), so
 * lambda accuracy dominates the deep tail where the real user-facing
 * `cmsearch --hmmonly -g` E-values live. Adding mean_H^2 and the eff_nseq term
 * takes the held-out deep-tail (P=1e-8) median error to 0.354 log10 units
 * (2.3x) at only N=4 samples -- better than the old 2-feature form at
 * --EgfN 50. The 26_0719-055 refit additionally brings the single-sequence (nseq=1)
 * class to population parity (5.4x -> 2.3x) at no cost to the multi-seq
 * population. mean_H^2 is quadratic in a *bounded* feature (not in clen), so
 * it does not blow up on extrapolation at large clen: brief 26_0719-053 gate D
 * measured the large-clen filter-safety envelope IMPROVING, max|dS*|
 * 11.83 -> 10.78 bits.
 *
 * Kept as a clean swappable static const block: mu/sd are the training-set
 * feature means/sds, coef[0] is the intercept and coef[1..4] multiply
 * z0..z3 in order.
 */
static const double gfcalib_feat_mu[4] = {
  4.77095051518072,     /* log(clen)                */
  0.5804811877658898,   /* mean_H                   */
  0.3882958223057928,   /* mean_H^2                 */
  0.90508110760581      /* log(min(eff_nseq, 20))   */
};
static const double gfcalib_feat_sd[4] = {
  0.7059490720195424,
  0.22657760912255817,
  0.335344075259694,
  0.7676273070778664
};
static const double gfcalib_coef[5]    = {
  -0.725985532232747,    /* intercept */
  -0.2118010089398733,   /* z0 */
  -0.39601282842140223,  /* z1 */
   0.2423273564376488,   /* z2 */
  -0.06810158052837548   /* z3 */
};

/* Learned tau shrinkage correction (briefs 26_0719-053/26_0719-055, deployed
 * by brief 26_0719-054). Applied on top of the all-order-statistic raw tau
 * returned by cm_p7_Tau(); see gfcalib_shrink_tau() below for the formula and
 * the exact parametrization. Source of truth:
 * brief055_run/shrinkage_spec_combined.json -> spec_all, fit by
 * scripts/fit_task055_shrinkage_combined.py on the combined
 * {1097 multi-seq + 64 nseq=1} pool.
 *
 * That fit was for N=4 sampled scores. Unlike the other blocks, this one
 * fits the tau_raw*lambda coefficient freely, and every coefficient
 * moves with N: refit on the same pool and recipe at N = 4, 8, 10, 20,
 * 48 and 50 (brief 26_0824-106), the tau_raw*lambda coefficient goes
 * -0.543 (N=4), -0.274 (8), -0.059 (48), i.e. the slope on tau_raw from
 * 0.946 to 0.994, and the ln(clen) one changes sign. So each coefficient
 * is a_j + b_j/sqrt(N) + e_j/N, fit to the refits at N = 4, 10, 20 and
 * 50; at N = 8 and 48, which were not used, it is within 0.009 of the
 * direct refit (0.0003 at N=4). The mu/sd standardization is the N=4
 * fit's at every N. The training pool's clen is 19..3449: on genome-scale
 * models (clen 7,500-29,000; zero-basepair, N=8) both the lambda and the
 * tau_raw*lambda feature are far outside it (brief 26_0824-106 found
 * lambda ~65% too high on dengue, clen 10,723, against simulation).
 */
static const double gfcalib_shrink_mu[4] = {
   5.109825312361632,    /* log(clen)                */
   0.5437359378271508,   /* mean_H                   */
   1.1712644136150876,   /* log(min(eff_nseq, 20))   */
 -10.058235004116202     /* tau_raw * lambda         */
};
static const double gfcalib_shrink_sd[4] = {
   1.0783021543068307,
   0.21815714303833725,
   0.9871147041905497,
  10.076412813149693
};
static const double gfcalib_shrink_coef[5] = {   /* a_j of a_j + b_j/sqrt(N) + e_j/N */
   1.308409004150161,    /* intercept */
   0.1468983926669381,   /* z0 */
  -0.009701587714251357, /* z1 */
  -0.07454546841723339,  /* z2 */
  -0.0051114229607728    /* z3 */
};
static const double gfcalib_shrink_coefb[5] = {  /* b_j */
  -0.5118266619630357,
  -0.06123572953712242,
   0.002997556716772487,
  -0.030123622271715028,
  -0.07602288593990181
};
static const double gfcalib_shrink_coefe[5] = {  /* e_j */
   0.15985911639317338,
  -2.0127557417953663,
  -0.8422515493049105,
  -0.43798008784278725,
  -2.000524502179229
};

/* ML-HMM filter (--p7ml) glocal-Forward lambda predictor and tau shrinkage
 * (brief 26_0824-085; coefficients refit by brief 26_0824-093, deployed by
 * brief 26_0824-094).
 *
 * A model that has at least one base pair gets the CM's maximum-likelihood
 * p7 HMM as its filter (first with cmbuild --p7ml, now by default) instead of
 * the entropy-weighted filter built by p7_Builder(). The default coefficient
 * blocks above were trained on p7_Builder() filters only. On ML-HMM filters
 * they overpredict lambda by ~16% (median predicted/true 1.160 on 792
 * models), which is ~19x permissive at P=1e-8. These blocks have the SAME
 * functional forms and features as the default ones; only the coefficients
 * are refit. See cm_p7_UseP7mlPredictor() for when they are used.
 *
 * The first fit (brief 26_0824-085) was on 1533 filters: 792 real
 * basepaired models, each rebuilt from its exact source alignment with
 * --p7ml and with --p7ml --enone. The coefficients below replace it. They
 * are a refit of the same form and the same 4 features on fresh references
 * for the ML-HMM filters of the 792 default (entropy-weighted) builds only.
 * Clan-grouped 5-fold CV, deployed lambda and tau at P=1e-8: 6/792 models
 * over 10x permissive, worst 309x (first fit on the same references: 13/792,
 * worst 661x); on 13 held-out models, 0 over 10x permissive, worst 5.6x
 * (first fit: 1, worst 32x).
 *
 * Training set: the ML-HMM filters of 792 real basepaired models, default
 * cmbuild options: clen 20..2987, mean_H 0.12..1.59, eff_nseq 0.30..351.
 * (These are the same models, alignments, match emissions and features as
 * the h3pri training set below.) Builds with --enone, whose filter eff_nseq
 * reaches nseq, are outside this range.
 * The eff_nseq feature is capped at GFCALIB_P7ML_EFFN_CAP (1000), not at the
 * default path's 20: an ML-HMM filter's eff_nseq is the CM's, which reaches
 * nseq under --enone, and in the first fit capping at 20 discarded the
 * information that separates those models (CV over-10x-permissive count on
 * --p7ml --enone: 70/792 with a cap of 20, 34/792 with 1000). The fitted
 * eff_nseq coefficient is negative, so a larger eff_nseq that the cap clips
 * would have predicted a smaller (more conservative) lambda.
 * Reference lambda/tau: one glocal-Forward fit per filter to N=500,000 sampled
 * scores (L = max(100, 2*clen)), an exponential tail fit to the top 7,500
 * scores, i.e. tailp 0.015. tau is converted to the GFMU convention,
 * P(S >= x) = exp(-lambda (x - tau)), before fitting.
 * Lambda: plain OLS on ln(lambda_ref), same 4 z-scored features as
 * predict_glocal_lambda().
 * Tau shrinkage: same form as gfcalib_shrink_tau() and the same eff_nseq
 * cap, target d = lambda*(tau_ref - tau_raw), with lambda from the lambda
 * block below. tau_raw is cm_p7_Tau()'s N=4 all-order estimate, simulated by
 * 200 draws of 4 scores per filter from a separate 20,000-score sample. As
 * for the h3pri block, the tau_raw*lambda coefficient is fixed at 0 (fit
 * freely, it extrapolates badly to clen > 1000 models); the mu/sd entries
 * for that slot are the training values and are unused.
 * The shrinkage depends on the number of sampled scores N (--EgfN) only
 * through its intercept, which is a + b/sqrt(N): brief 26_0824-101 refit
 * the block at N = 4, 10, 20 and 50 (the other three coefficients moved
 * by < 0.01), and a, b are the least-squares line through those four
 * intercepts (residuals <= 0.003; brief 26_0824-106). At N=4 it gives
 * 0.9503, against 0.9515 fit at N=4 alone.
 */
#define GFCALIB_EFFN_CAP       20.0    /* eff_nseq feature cap, default coefficients */
#define GFCALIB_P7ML_EFFN_CAP  1000.0   /* eff_nseq feature cap, --p7ml coefficients  */

static const double gfcalib_p7ml_feat_mu[4] = {
  4.746173718523467,     /* log(clen)                */
  0.5129225078282832,    /* mean_H                   */
  0.30686184301261454,   /* mean_H^2                 */
  0.9778077067982784     /* log(min(eff_nseq, 1000)) */
};
static const double gfcalib_p7ml_feat_sd[4] = {
  0.6949022174011115,
  0.20921841213373146,
  0.3097855321419003,
  0.9161919637803846
};
static const double gfcalib_p7ml_coef[5] = {
  -0.802848964804241,    /* intercept */
  -0.20529312679726702,  /* z0 */
  -0.2788312958639158,   /* z1 */
   0.1517939489190182,   /* z2 */
  -0.04042631739252816   /* z3 */
};
static const double gfcalib_p7ml_shrink_mu[4] = {
   4.746173718522384,    /* log(clen)                */
   0.5129225078281033,   /* mean_H                   */
   0.9778077067981225,   /* log(min(eff_nseq, 1000)) */
  -7.9498393528252995    /* tau_raw * lambda (unused: coef 0) */
};
static const double gfcalib_p7ml_shrink_sd[4] = {
   0.6949022174011434,
   0.20921841213372397,
   0.9161919637803163,
   4.790158107614321
};
static const double gfcalib_p7ml_shrink_coef[5] = {
   1.1541923845003343,   /* intercept: a, of a + b/sqrt(N) (gfcalib_p7ml_shrink_coefb) */
   0.1377075531998984,   /* z0 */
  -0.004377423254517349, /* z1 */
   0.028990444156758048, /* z2 */
   0.0                   /* z3: fixed at 0, see above */
};
static const double gfcalib_p7ml_shrink_coefb[5] = {
  -0.407864918663076,    /* intercept: b, of a + b/sqrt(N) */
   0.0, 0.0, 0.0, 0.0
};

/* ML-HMM filter glocal-Forward lambda predictor and tau shrinkage for an
 * entropy-modified model (brief 26_0824-096).
 *
 * The --p7ml blocks above are fit on default (entropy-weighted) builds
 * only. On --enone builds, whose filter eff_nseq is nseq, they are about
 * 3x conservative at P=1e-8 (median -0.47 log10 on 792 models, brief
 * 26_0824-095): fewer windows pass the filter than the threshold intends.
 * These blocks have the same form, features, eff_nseq cap and fixed-0
 * tau_raw*lambda coefficient, fit on --enone references only. They are
 * used for a model with base pairs that cm_IsEntropyModified() calls
 * entropy-modified: its eff_nseq differs from what default weighting
 * would give it (--enone, --eset, --ere, --eforce), decided from the CM
 * alone, so that cmbuild and cmconvert's conversion agree.
 *
 * Training set: the ML-HMM filters of 741 real basepaired models built
 * with --enone (brief 26_0824-084's references; the other 51 of the 792
 * are identical to their default build's filter and were dropped): clen
 * 35..2987, mean_H 0.37..1.77, eff_nseq 1..1178.
 * Reference lambda/tau, the lambda fit and the tau shrinkage fit are as
 * for the --p7ml blocks above (N=500,000 sampled scores, tailp 0.015,
 * tau in the GFMU convention; 200 simulated N=4 draws per filter).
 * Clan-grouped 5-fold CV on --enone builds, deployed lambda and tau at
 * P=1e-8, median over models: +0.12 log10 (the default-build --p7ml
 * block: -0.48), 49/741 models over 10x permissive (--p7ml block: 11),
 * 56/741 over 10x conservative (--p7ml block: 151).
 * As for the --p7ml block, the tau shrinkage intercept is a + b/sqrt(N)
 * in the sample size N (brief 26_0824-106): the same data and draws
 * refit at N = 4, 8, 10, 20, 48 and 50 give intercepts on that line to
 * within 0.0008, and the other three coefficients move by < 0.006. At N=4
 * it gives 0.9891, against 0.9892 fit at N=4 alone.
 * Builds with a lower relative entropy than the default (--ere below
 * 0.59) are entropy-modified too, but were in neither training set;
 * this block is up to 56,000x conservative on them (brief 26_0824-097),
 * so they get the lower-entropy block below or, outside its domain,
 * simulated glocal Forward stats (cm_p7_CalibrateDerivedFilterHMMs();
 * briefs 26_0824-099/26_0824-102).
 */
static const double gfcalib_p7mlemod_feat_mu[4] = {
   4.809867461044248,     /* log(clen) */
   1.0608453531680004,    /* mean_H */
   1.1841689218641316,    /* mean_H^2 */
   2.9997157742028926     /* log(min(eff_nseq, 1000)) */
};
static const double gfcalib_p7mlemod_feat_sd[4] = {
   0.6532350150450948,
   0.2424377415461381,
   0.519782322917501,
   1.2895030563720502
};
static const double gfcalib_p7mlemod_coef[5] = {
  -1.1412910373668284,    /* intercept */
  -0.1791553110086717,    /* z0 */
  -0.22911003146348066,   /* z1 */
   0.18771245372493395,   /* z2 */
  -0.058648689531253906   /* z3 */
};
static const double gfcalib_p7mlemod_shrink_mu[4] = {
   4.809867461043248,     /* log(clen) */
   1.0608453531680544,    /* mean_H */
   2.9997157742053044,    /* log(min(eff_nseq, 1000)) */
  -20.340470389065157     /* tau_raw * lambda */
};
static const double gfcalib_p7mlemod_shrink_sd[4] = {
   0.6532350150451282,
   0.24243774154613296,
   1.2895030563721235,
   18.658146975482538
};
static const double gfcalib_p7mlemod_shrink_coef[5] = {
   1.2002664402245498,    /* intercept: a, of a + b/sqrt(N) (gfcalib_p7mlemod_shrink_coefb) */
   0.1311165933432739,    /* z0 */
  -0.05584079030324559,   /* z1 */
   0.038052970602297814,  /* z2 */
   0.0                    /* z3: fixed at 0, as for the --p7ml block */
};
static const double gfcalib_p7mlemod_shrink_coefb[5] = {
  -0.4223385643267584,    /* intercept: b, of a + b/sqrt(N) */
   0.0, 0.0, 0.0, 0.0
};

/* ML-HMM filter glocal-Forward lambda predictor for a lower-entropy
 * model (fit by brief 26_0824-100 on brief 26_0824-098's references,
 * deployed by brief 26_0824-102).
 *
 * A model with base pairs that cm_IsEntropyModified() calls
 * entropy-modified, and whose relative entropy is below the default
 * target (e.g. cmbuild --ere 0.4, --eset 1), was in neither the --p7ml
 * nor the entropy-modified training set, and both of those blocks are
 * often over 10x conservative on it at P=1e-8 (up to 56,000x; brief
 * 26_0824-097). This block is fit on such builds. It has its own,
 * larger form:
 *     ln lambda = c0 + sum_j c_j (x_j - mu_j) / sd_j
 * over the 8 terms
 *     ln clen, ln mean_H, ln clen * ln mean_H, (ln mean_H)^2,
 *     ln min(eff_nseq, 1000), cshare, cshare * ln mean_H, t_MM
 * where mean_H is mean_relentropy_bits(); cshare is the relative entropy
 * (bits, uniform background) of the mean match emission vector over
 * nodes 1..M, divided by mean_H (the share of the filter's information
 * that is overall composition bias); t_MM is the mean M->M transition
 * probability over nodes 1..M (lowre_lambda_features()). Before the
 * terms are formed, mean_H, ln min(eff_nseq, 1000), cshare and t_MM are
 * clamped to their training ranges (gfcalib_lowre_lo/hi); ln clen is
 * NOT clamped: the form is linear in it, and clamping it at the
 * training maximum made predictions for clen 1533 models 20% too high.
 * mu is the --p7ml block's tau shrinkage, unchanged, fed this lambda.
 *
 * Training set: 1,334 unique filters from 300 real basepaired models,
 * each built with 10 lowered-entropy settings (--ere, --eset), clen <=
 * 807 (brief 26_0824-098). Reference lambda/tau as for the --p7ml
 * blocks: N=500,000 sampled scores, an exponential tail fit to the top
 * 7,500 (tailp 0.015). Plain OLS on ln(lambda_ref), one row per filter;
 * t_MM was the only transition feature that clan-grouped nested forward
 * selection kept (5/5 folds).
 * Clan-grouped 5-fold CV (rms 0.039 in ln lambda), deployed lambda and
 * tau at P=1e-8 on the 1,394 builds in the domain below: per-model
 * median over 200 N=4 draws, 9 over 10x permissive (99.4% within), 2
 * over 10x conservative, none over 50x permissive or 100x conservative;
 * one real cmbuild draw, 21 over 10x permissive (98.5% within), 13 over
 * 10x conservative, none over 50x/100x. On 58 builds of 13 held-out
 * families, 1 over 10x permissive (17x) and 1 over 10x conservative.
 *
 * Domain: filter mean_H >= GFCALIB_LOWRE_MIN_MEANH, AND clen <=
 * GFCALIB_LOWRE_MAX_CLEN or cshare < GFCALIB_LOWRE_MAX_CSHARE.
 * GFCALIB_LOWRE_MAX_CLEN is 800, a round number just inside the
 * training maximum of 807 (it was 807 until 2026-12; only biased-
 * composition models of clen 801-807 are affected, and they are now
 * simulated).
 * Below a filter mean_H of 0.10 bits no form tried was safe (up to
 * 2,000x permissive on single draws). Above clen 807, the training
 * maximum, references for the in-domain filters of every non-rRNA
 * Rfam model with clen > 807 (AsrC, snR86, Sacc_telomerase,
 * Telomerase_Asco) and of SSU and LSU rRNA and MISL (briefs
 * 26_0824-103/26_0824-104/26_0824-105) showed that the lambda error
 * there grows with mean_H and with cshare: all of them were within
 * 10x at P=1e-8 except Sacc_telomerase (cshare 0.06-0.09), whose
 * lambda is overpredicted by 9-16%, 14-18x permissive at P=1e-8 on
 * the real cmbuild draw. So above clen 800 a filter is in the domain
 * only if its cshare is below 0.04. That threshold was chosen after
 * seeing Sacc_telomerase; brief 26_0824-105 then confirmed the
 * direction (error rising with cshare, slope as before) out of sample
 * on AsrC, snR86 and Telomerase_Asco, but no failing model has tested
 * the 0.04 value itself. Lower-entropy models outside the domain have
 * their glocal Forward stats simulated
 * (cm_p7_CalibrateDerivedFilterHMMs()).
 */
#define GFCALIB_LOWRE_MIN_MEANH  0.10  /* lower-entropy block domain: filter mean_H >= this (bits)      */
#define GFCALIB_LOWRE_MAX_CLEN   800   /* lower-entropy block domain: clen <= this, or ...              */
#define GFCALIB_LOWRE_MAX_CSHARE 0.04  /*   ... cshare < this (brief 26_0824-106; see above)            */

static const double gfcalib_lowre_feat_mu[8] = {
   5.012472030538394,     /* ln clen                  */
  -1.5630031805447857,    /* ln mean_H                */
  -8.03281313381421,      /* ln clen * ln mean_H      */
   2.8466290179654106,    /* (ln mean_H)^2            */
  -0.1652186110887821,    /* ln min(eff_nseq, 1000)   */
   0.03607130943449407,   /* cshare                   */
  -0.06176032053545916,   /* cshare * ln mean_H       */
   0.9648990044977535     /* t_MM                     */
};
static const double gfcalib_lowre_feat_sd[8] = {
   0.7447548931023772,
   0.6353346170108278,
   3.7683104402348158,
   2.1470170337960446,
   0.8927305231909521,
   0.03492860652790043,
   0.08270730813969887,
   0.009062843325657073
};
static const double gfcalib_lowre_coef[9] = {
  -0.4734812932286218,    /* intercept */
  -0.15005295801554883,   /* ln clen */
  -0.3781872529979473,    /* ln mean_H */
   0.25095447029719775,   /* ln clen * ln mean_H */
   0.15389176940441107,   /* (ln mean_H)^2 */
  -0.021354922128864032,  /* ln min(eff_nseq, 1000) */
   0.0030038115344062613, /* cshare */
   0.02702318170533396,   /* cshare * ln mean_H */
  -0.0223413098909292     /* t_MM */
};
/* clamps on the raw inputs: mean_H, ln min(eff_nseq, 1000), cshare, t_MM */
static const double gfcalib_lowre_lo[4] = { 0.0353005, -2.3028251217986546, 0.00027154958469992064, 0.902018 };
static const double gfcalib_lowre_hi[4] = { 1.5297445,  2.3882609202006333, 0.43130023222639147,    0.980574 };

/* HMM-only search HMM (h3pri) glocal-Forward lambda predictor and tau
 * shrinkage (brief 26_0824-093).
 *
 * A model with at least one base pair gets an HMM-only search HMM
 * (cm->hp7, CM_HP7_H3PRI) with the same match emissions as its ML HMM
 * filter but re-estimated transitions. Its glocal Forward E-value
 * parameters (the EHP7GF line) were predicted with the --p7ml blocks
 * above, whose features (clen, mean_H, eff_nseq) are identical for the two
 * HMMs, so it got exactly the filter's lambda. Its true lambda is higher
 * (the --p7ml block's predicted/true lambda median is 0.850 on these HMMs),
 * so its P-values were too conservative: about 14x at P=1e-8 (median over
 * 792 models). These blocks have the SAME functional forms and features as
 * the --p7ml ones, refit on h3pri references; see cm_p7_HMMOnlyPredictor()
 * for when they are used.
 *
 * Training set: the HMM-only search HMMs of 792 real basepaired models (the
 * same models and alignments as the --p7ml training set), default cmbuild
 * options: clen 20..2987, mean_H 0.12..1.59, eff_nseq 0.30..351.
 * Reference lambda/tau: one glocal-Forward fit per HMM to N=500,000 sampled
 * scores (L = max(100, 2*clen)), an exponential tail fit to the top 7,500
 * scores, i.e. tailp 0.015. tau is converted to the GFMU convention,
 * P(S >= x) = exp(-lambda (x - tau)), before fitting.
 * Lambda: plain OLS on ln(lambda_ref), the 4 z-scored features of
 * predict_glocal_lambda(), eff_nseq capped at GFCALIB_P7ML_EFFN_CAP.
 * Adding up to two transition features (forward selection inside
 * clan-grouped 5-fold CV, from per-node mean transition probabilities,
 * insert/delete run lengths, transition entropy and an expected glocal path
 * length) improved the CV fit of ln(lambda) by only 2%, chose different
 * features in different folds, and was no better on 13 held-out models,
 * so none is used.
 * Tau shrinkage: same form as gfcalib_shrink_tau(), target
 * d = lambda*(tau_ref - tau_raw), with lambda from the lambda block below;
 * tau_raw is cm_p7_Tau()'s N=4 all-order estimate, simulated by 200 draws
 * of 4 scores per HMM from a separate 20,000-score sample. The tau_raw*lambda
 * coefficient is fixed at 0: fit freely, it is strongly negative and
 * extrapolates badly to clen > 1000 models (25-700x conservative at P=1e-8
 * on SSU/LSU rRNA). The mu/sd entries for that slot are the training values
 * and are unused. As for the --p7ml block, the intercept is a + b/sqrt(N)
 * (briefs 26_0824-101/26_0824-106; residuals at N = 4, 10, 20, 50
 * <= 0.0004; at N=4 it gives 1.0368, against 1.0367 fit at N=4 alone).
 * Clan-grouped 5-fold CV, deployed fold at P=1e-8 (lambda and tau),
 * median over models: 1.02x (the --p7ml block on these HMMs: 13.9x
 * conservative); 15/792 models over 10x permissive (the --p7ml block on the
 * ML HMM filters of the same models: 13/792).
 */
static const double gfcalib_h3pri_feat_mu[4] = {
  4.746173718523467,     /* log(clen)                */
  0.5129225078282832,    /* mean_H                   */
  0.30686184301261454,   /* mean_H^2                 */
  0.9778077067982784     /* log(min(eff_nseq, 1000)) */
};
static const double gfcalib_h3pri_feat_sd[4] = {
  0.6949022174011115,
  0.20921841213373146,
  0.3097855321419003,
  0.9161919637803846
};
static const double gfcalib_h3pri_coef[5] = {
  -0.6375679544879679,   /* intercept */
  -0.20705865210311858,  /* z0 */
  -0.361139105143229,    /* z1 */
   0.22005599227708716,  /* z2 */
  -0.0737972751517578    /* z3 */
};
static const double gfcalib_h3pri_shrink_mu[4] = {
   4.746173718522384,    /* log(clen)                */
   0.5129225078281033,   /* mean_H                   */
   0.9778077067981225,   /* log(min(eff_nseq, 1000)) */
  -5.73758392185578      /* tau_raw * lambda (unused: coef 0) */
};
static const double gfcalib_h3pri_shrink_sd[4] = {
   0.6949022174011434,
   0.20921841213372397,
   0.9161919637803163,
   3.061801665232784
};
static const double gfcalib_h3pri_shrink_coef[5] = {
   1.2446458823093187,   /* intercept: a, of a + b/sqrt(N) (gfcalib_h3pri_shrink_coefb) */
   0.19548268124706814,  /* z0 */
   0.02529982569732728,  /* z1 */
  -0.001734425516458377, /* z2 */
   0.0                   /* z3: fixed at 0, see above */
};
static const double gfcalib_h3pri_shrink_coefb[5] = {
  -0.415706331771774,    /* intercept: b, of a + b/sqrt(N) */
   0.0, 0.0, 0.0, 0.0
};

/* GFCALIB_BLOCK: one coefficient block and the eff_nseq feature cap it was
 * fit with; gfcalib_lambda_block()/gfcalib_shrink_block() pick the block
 * for a predictor code CM_P7_GFPRED_* (brief 26_0824-093).
 */
typedef struct {
  const double *mu;
  const double *sd;
  const double *coef;
  const double *coefb;  /* tau shrinkage only: optional 1/sqrt(N) terms, see gfcalib_shrink_tau() */
  const double *coefe;  /* tau shrinkage only: optional 1/N terms, see gfcalib_shrink_tau()       */
  double        cap;
} GFCALIB_BLOCK;

static GFCALIB_BLOCK
gfcalib_lambda_block(int gfpred)
{
  GFCALIB_BLOCK b;
  b.coefb = b.coefe = NULL;
  switch (gfpred) {
  case CM_P7_GFPRED_P7ML:  b.mu = gfcalib_p7ml_feat_mu;  b.sd = gfcalib_p7ml_feat_sd;  b.coef = gfcalib_p7ml_coef;  b.cap = GFCALIB_P7ML_EFFN_CAP; break;
  case CM_P7_GFPRED_P7MLEMOD: b.mu = gfcalib_p7mlemod_feat_mu; b.sd = gfcalib_p7mlemod_feat_sd; b.coef = gfcalib_p7mlemod_coef; b.cap = GFCALIB_P7ML_EFFN_CAP; break;
  case CM_P7_GFPRED_H3PRI: b.mu = gfcalib_h3pri_feat_mu; b.sd = gfcalib_h3pri_feat_sd; b.coef = gfcalib_h3pri_coef; b.cap = GFCALIB_P7ML_EFFN_CAP; break;
  default:                 b.mu = gfcalib_feat_mu;       b.sd = gfcalib_feat_sd;       b.coef = gfcalib_coef;       b.cap = GFCALIB_EFFN_CAP;      break;
  }
  return b;
}

static GFCALIB_BLOCK
gfcalib_shrink_block(int gfpred)
{
  GFCALIB_BLOCK b;
  b.coefb = b.coefe = NULL;
  switch (gfpred) {
  case CM_P7_GFPRED_P7ML:  b.mu = gfcalib_p7ml_shrink_mu;  b.sd = gfcalib_p7ml_shrink_sd;  b.coef = gfcalib_p7ml_shrink_coef;  b.coefb = gfcalib_p7ml_shrink_coefb; b.cap = GFCALIB_P7ML_EFFN_CAP; break;
  case CM_P7_GFPRED_P7MLLOWRE: /* the --p7ml tau shrinkage, unchanged (brief 26_0824-100), with its law in N (brief 26_0824-106) */
                           b.mu = gfcalib_p7ml_shrink_mu;  b.sd = gfcalib_p7ml_shrink_sd;  b.coef = gfcalib_p7ml_shrink_coef;  b.coefb = gfcalib_p7ml_shrink_coefb; b.cap = GFCALIB_P7ML_EFFN_CAP; break;
  case CM_P7_GFPRED_P7MLEMOD: b.mu = gfcalib_p7mlemod_shrink_mu; b.sd = gfcalib_p7mlemod_shrink_sd; b.coef = gfcalib_p7mlemod_shrink_coef; b.coefb = gfcalib_p7mlemod_shrink_coefb; b.cap = GFCALIB_P7ML_EFFN_CAP; break;
  case CM_P7_GFPRED_H3PRI: b.mu = gfcalib_h3pri_shrink_mu; b.sd = gfcalib_h3pri_shrink_sd; b.coef = gfcalib_h3pri_shrink_coef; b.coefb = gfcalib_h3pri_shrink_coefb; b.cap = GFCALIB_P7ML_EFFN_CAP; break;
  default:                 b.mu = gfcalib_shrink_mu;       b.sd = gfcalib_shrink_sd;       b.coef = gfcalib_shrink_coef;       b.coefb = gfcalib_shrink_coefb; b.coefe = gfcalib_shrink_coefe; b.cap = GFCALIB_EFFN_CAP; break;
  }
  return b;
}

/* mean_relentropy_bits()
 * Mean over the M match columns of the relative entropy (bits) of the match
 * emission distribution vs a uniform 1/K background. Matches the training
 * feature exactly (scripts/extract_p7_features.py:42,86-91): uniform 1/K
 * background (0.25 for RNA), per-column renormalize for fp roundoff, skip
 * p<=0 terms. brief 26_0719-046.
 */
static double
mean_relentropy_bits(const P7_HMM *hmm)
{
  int    k, a;
  int    K  = hmm->abc->K;
  double bg = 1.0 / (double) K;   /* uniform background, matches training (not bg->f) */
  double sum_H = 0.;

  for (k = 1; k <= hmm->M; k++) {
    double s = 0.;
    double h = 0.;
    for (a = 0; a < K; a++) s += hmm->mat[k][a];
    if (s <= 0.) continue;
    for (a = 0; a < K; a++) {
      double p = hmm->mat[k][a] / s;    /* renormalize (fp roundoff), as in training */
      if (p > 0.) h += p * (log(p / bg) / eslCONST_LOG2);  /* log2 */
    }
    sum_H += h;
  }
  return sum_H / (double) hmm->M;
}

/* gfcalib_effn_feature()
 * The eff_nseq feature shared by the lambda predictor and the tau shrinkage:
 * log(min(eff_nseq, 20)) -- exactly as fit
 * (scripts/fit_task055_shrinkage_combined.py::corr_features/lam_features_H).
 *
 * The 20.0 cap is part of the fitted form: real SEEDs saturate around
 * eff_nseq 3-17, the training pool has little support above 20 (one model sits
 * at 10000), so the cap keeps a deep alignment from extrapolating off the fit.
 * <cap> is GFCALIB_EFFN_CAP (20) for the default coefficients and
 * GFCALIB_P7ML_EFFN_CAP (1000) for the --p7ml ones (brief 26_0824-085).
 *
 * There is deliberately NO floor at 1.0. Entropy weighting routinely produces
 * eff_nseq < 1 -- 51/1097 of the brief-053 multi-seq training pool (min 0.30)
 * and 20/64 of the brief-055 nseq=1 pool (min 0.72) -- and the fit consumed
 * those raw values. Flooring at 1 would silently make the deployed code
 * disagree with the fitted formula on a real minority of models. The only
 * guard is a tiny epsilon against a nonpositive eff_nseq (log domain error);
 * it is unreachable for a real CM, and gate 0 of brief 26_0719-054 checks
 * eff_nseq > 0 at the call site. brief 26_0719-054.
 */
static double
gfcalib_effn_feature(double eff_nseq, double cap)
{
  double e = eff_nseq;
  if (e < 1e-3) e = 1e-3;    /* log-domain guard only; unreachable for a real CM */
  if (e > cap)  e = cap;
  return log(e);
}

/* predict_glocal_lambda()
 * Closed-form glocal Forward lambda predictor, 5-feature form
 * (briefs 26_0719-053/26_0719-055, deployed by brief 26_0719-054):
 *     lambda = exp(c0 + c1*z0 + c2*z1 + c3*z2 + c4*z3)
 * clen = hmm->M; mean_H from mean_relentropy_bits(); eff_nseq is the CM's
 * effective sequence count. <gfpred> (CM_P7_GFPRED_*) picks the
 * coefficient block: default, --p7ml (brief 26_0824-085) or h3pri
 * (brief 26_0824-093).
 */
static double
predict_glocal_lambda(int clen, double mean_H, double eff_nseq, int gfpred)
{
  GFCALIB_BLOCK b    = gfcalib_lambda_block(gfpred);
  const double *mu   = b.mu;
  const double *sd   = b.sd;
  const double *coef = b.coef;
  double        cap  = b.cap;
  double x0 = log((double) clen);   /* natural log */
  double x1 = mean_H;
  double x2 = mean_H * mean_H;
  double x3 = gfcalib_effn_feature(eff_nseq, cap);
  double z0 = (x0 - mu[0]) / sd[0];
  double z1 = (x1 - mu[1]) / sd[1];
  double z2 = (x2 - mu[2]) / sd[2];
  double z3 = (x3 - mu[3]) / sd[3];
  return exp(coef[0] + coef[1] * z0 + coef[2] * z1
                     + coef[3] * z2 + coef[4] * z3);
}

/* lowre_lambda_features()
 * Incept:   EPN, Wed Nov 25 2026 (w/Claude)
 *
 * The two features of the lower-entropy lambda block that the other
 * blocks don't use, from <hmm> (brief 26_0824-100):
 *   <*ret_cshare>: the relative entropy (bits) vs a uniform 1/K
 *     background of c, the mean over match states 1..M of the match
 *     emission vectors (each renormalized, as in mean_relentropy_bits()),
 *     divided by <mean_H>;
 *   <*ret_tMM>: the mean of t(M_k -> M_k+1) over nodes 1..M (node M's
 *     is its M->E transition), as brief 26_0824-098's feature table
 *     computed it.
 */
static void
lowre_lambda_features(const P7_HMM *hmm, double mean_H, double *ret_cshare, double *ret_tMM)
{
  int    k, a;
  int    K  = hmm->abc->K;
  double bg = 1.0 / (double) K;
  double c[p7_MAXABET];
  double cre = 0.;
  double tMM = 0.;

  for (a = 0; a < K; a++) c[a] = 0.;
  for (k = 1; k <= hmm->M; k++) {
    double s = 0.;
    for (a = 0; a < K; a++) s += hmm->mat[k][a];
    if (s > 0.) for (a = 0; a < K; a++) c[a] += hmm->mat[k][a] / s;
    tMM += hmm->t[k][p7H_MM];
  }
  for (a = 0; a < K; a++) {
    c[a] /= (double) hmm->M;
    if (c[a] > 0.) cre += c[a] * (log(c[a] / bg) / eslCONST_LOG2);
  }
  *ret_cshare = cre / mean_H;
  *ret_tMM    = tMM / (double) hmm->M;
}

/* predict_glocal_lambda_lowre()
 * Incept:   EPN, Wed Nov 25 2026 (w/Claude)
 *
 * The glocal Forward lambda of a lower-entropy model's filter <hmm>,
 * from the lower-entropy block (gfcalib_lowre_*; briefs
 * 26_0824-100/26_0824-102). <mean_H> is mean_relentropy_bits(<hmm>).
 * mean_H, ln min(eff_nseq, 1000), cshare and t_MM are clamped to the
 * training ranges before the terms are formed; ln clen is not.
 */
static double
predict_glocal_lambda_lowre(const P7_HMM *hmm, double mean_H)
{
  const double *mu   = gfcalib_lowre_feat_mu;
  const double *sd   = gfcalib_lowre_feat_sd;
  const double *coef = gfcalib_lowre_coef;
  double cshare, tMM;
  double x[8];
  double mh, le, lc, lh, cs;
  double lnlam;
  int    j;

  lowre_lambda_features(hmm, mean_H, &cshare, &tMM);
  mh  = ESL_MIN(ESL_MAX(mean_H, gfcalib_lowre_lo[0]), gfcalib_lowre_hi[0]);
  le  = ESL_MIN(ESL_MAX(gfcalib_effn_feature(hmm->eff_nseq, GFCALIB_P7ML_EFFN_CAP), gfcalib_lowre_lo[1]), gfcalib_lowre_hi[1]);
  cs  = ESL_MIN(ESL_MAX(cshare, gfcalib_lowre_lo[2]), gfcalib_lowre_hi[2]);
  tMM = ESL_MIN(ESL_MAX(tMM,    gfcalib_lowre_lo[3]), gfcalib_lowre_hi[3]);
  lc  = log((double) hmm->M);   /* not clamped */
  lh  = log(mh);

  x[0] = lc;
  x[1] = lh;
  x[2] = lc * lh;
  x[3] = lh * lh;
  x[4] = le;
  x[5] = cs;
  x[6] = cs * lh;
  x[7] = tMM;
  lnlam = coef[0];
  for (j = 0; j < 8; j++) lnlam += coef[j+1] * (x[j] - mu[j]) / sd[j];
  return exp(lnlam);
}

/* gfcalib_shrink_tau()
 * Learned shrinkage correction applied to the raw all-order-statistic tau
 * returned by cm_p7_Tau() (briefs 26_0719-053/26_0719-055, deployed by brief
 * 26_0719-054).
 *
 * The raw all-order average is the *worst* unshrunk estimator of the family
 * tried in brief 26_0719-041, but the best once shrunk: averaging all N
 * anchors minimizes variance, and the learned correction removes the bias
 * that averaging the low-rank anchors introduces. The last feature
 * (tau_raw*lambda) is what does the shrinking -- it partly replaces the noisy
 * N=4 sample estimate with a deterministic feature-based one.
 *
 * Parametrization matches scripts/fit_task055_shrinkage_combined.py exactly:
 * the OLS target there is d = lambda*(tau_gt - tau_raw) (a dimensionless
 * quantity), so the predicted d_hat must be divided by lambda to get a
 * correction in bits before adding it to tau_raw (fit script line 178,
 * `te_raw + apply_ols(spec, Xs) / lam`). Getting that factor of lambda wrong
 * is the easy mistake here; gate 2 of brief 26_0719-054 checks it.
 *
 * Deterministic in (features, sorted sample), so GFMU stays byte-identical
 * across --cpu.
 *
 * The bias of tau_raw, and so the correction, depends on <N>, the number
 * of sampled scores tau_raw averages (--EgfN). Each coefficient is
 *     coef[j] + coefb[j]/sqrt(N) + coefe[j]/N
 * where a block's coefb/coefe may be NULL (no such terms). For the blocks
 * with the tau_raw*lambda coefficient fixed at 0, only the intercept
 * depends on N (brief 26_0824-101; implemented by brief 26_0824-106).
 */
static double
gfcalib_shrink_tau(double tau_raw, double lambda, int clen, double mean_H, double eff_nseq, int N, int gfpred)
{
  GFCALIB_BLOCK b    = gfcalib_shrink_block(gfpred);
  const double *mu   = b.mu;
  const double *sd   = b.sd;
  double        coef[5];
  double        cap  = b.cap;
  int           j;
  double x0 = log((double) clen);
  double x1 = mean_H;
  double x2 = gfcalib_effn_feature(eff_nseq, cap);
  double x3 = tau_raw * lambda;
  double z0 = (x0 - mu[0]) / sd[0];
  double z1 = (x1 - mu[1]) / sd[1];
  double z2 = (x2 - mu[2]) / sd[2];
  double z3 = (x3 - mu[3]) / sd[3];
  double d_hat;

  for (j = 0; j < 5; j++) {
    coef[j] = b.coef[j];
    if (b.coefb != NULL) coef[j] += b.coefb[j] / sqrt((double) N);
    if (b.coefe != NULL) coef[j] += b.coefe[j] / (double) N;
  }
  d_hat = coef[0] + coef[1] * z0
                         + coef[2] * z1
                         + coef[3] * z2
                         + coef[4] * z3;
  return tau_raw + d_hat / lambda;    /* d_hat is in units of lambda*bits */
}

/* Function: cm_p7_UseP7mlPredictor()
 * Incept:   EPN, Fri Oct  2 2026 (w/Claude)
 *
 * Purpose:  Decide which glocal lambda/tau coefficients
 *           cm_p7_Calibrate() should use for the filter HMM of <cm>.
 *           If the filter is the CM's ML p7 HMM (<filter_is_mlp7>)
 *           AND <cm> has at least one base pair, that is the --p7ml
 *           block (brief 26_0824-085, refit by brief 26_0824-093) for
 *           a default-like <cm>, or the entropy-modified block
 *           (brief 26_0824-096) if <entropy_modified>. Otherwise it
 *           is the default block: zero-basepair models keep it even
 *           when their filter is the ML HMM, because the default
 *           predictor is already accurate for them.
 *
 *           Every caller of cm_p7_Calibrate() that is calibrating a
 *           CM's filter should get its <gfpred> argument from
 *           here, so that all of them make the same decision for the
 *           same model.
 *
 * Args:     cm               - the CM whose filter is being calibrated
 *           filter_is_mlp7   - TRUE if the filter HMM is cm->mlp7 (or a
 *                              copy of it)
 *           entropy_modified - TRUE if <cm> is entropy-modified, from
 *                              cm_IsEntropyModified() (brief 26_0824-096)
 *
 * Returns:  CM_P7_GFPRED_P7ML, CM_P7_GFPRED_P7MLEMOD or
 *           CM_P7_GFPRED_DEFAULT.
 */
int
cm_p7_UseP7mlPredictor(CM_t *cm, int filter_is_mlp7, int entropy_modified)
{
  if (! filter_is_mlp7)                     return CM_P7_GFPRED_DEFAULT;
  if (CMCountNodetype(cm, MATP_nd) == 0)    return CM_P7_GFPRED_DEFAULT;
  return entropy_modified ? CM_P7_GFPRED_P7MLEMOD : CM_P7_GFPRED_P7ML;
}

/* Function: cm_p7_HMMOnlyPredictor()
 * Incept:   EPN, Fri Nov 20 2026 (w/Claude)
 *
 * Purpose:  Return the glocal lambda/tau coefficient block
 *           (CM_P7_GFPRED_*) that cm_p7_Calibrate() should use for
 *           the HMM-only search HMM of <cm> (cm->hp7, a CM_HP7_H3PRI
 *           transform of its ML p7 HMM): CM_P7_GFPRED_H3PRI if <cm>
 *           has at least one base pair (brief 26_0824-093), else
 *           CM_P7_GFPRED_DEFAULT, the block zero-basepair models
 *           already use for both of their HMMs.
 *
 * Args:     cm - the CM whose HMM-only search HMM is being calibrated
 *
 * Returns:  CM_P7_GFPRED_H3PRI or CM_P7_GFPRED_DEFAULT.
 */
int
cm_p7_HMMOnlyPredictor(CM_t *cm)
{
  return (CMCountNodetype(cm, MATP_nd) > 0) ? CM_P7_GFPRED_H3PRI : CM_P7_GFPRED_DEFAULT;
}

/* Function: cm_p7_Calibrate()
 * Incept:   EPN, Tue Nov  9 06:16:57 2010
 *
 * Purpose:  Calibrate a p7 HMM for local MSV, Viterbi, Forward and
 *           also glocal Forward.
 * 
 * Args:     hmm       - the hmm
 *           errbuf    - for error messages
 *           ElmL      - length of sequences to sample for local MSV
 *           ElvL      - length of sequences to sample for local Vit
 *           ElfL      - length of sequences to sample for local Fwd
 *           EgfL      - length of sequences to sample for glocal Fwd
 *           ElmN      - number of sequences to sample for local MSV
 *           ElvN      - number of sequences to sample for local Vit
 *           ElfN      - number of sequences to sample for local Fwd
 *           EgfN      - number of sequences to sample for glocal Fwd; the tau
 *                       shrinkage is applied at this N (gfcalib_shrink_tau(); brief
 *                       26_0824-106), so callers with a fixed N (cmconvert's v1.0
 *                       path, 200; cmbuild --Ebig, 10000) get the right correction
 *           ElfT      - fraction of tail mass to fit for  local Fwd (usually (HMMER3 is) 0.04)
 *           EgfT      - fraction of tail mass to fit for glocal Fwd
 *           seed      - RNG seed for calibration (0=one-time arbitrary)
 *           ncpus     - number of CPUs for threaded glocal Fwd calibration (0=serial)
 *           gfpred    - which glocal lambda/tau coefficients to use, CM_P7_GFPRED_*:
 *                       for a CM's filter HMM get it from cm_p7_UseP7mlPredictor()
 *                       (briefs 26_0824-085/26_0824-096), for its HMM-only search HMM from
 *                       cm_p7_HMMOnlyPredictor() (brief 26_0824-093); the lower-entropy
 *                       block, CM_P7_GFPRED_P7MLLOWRE, is chosen only by
 *                       cm_p7_CalibrateDerivedFilterHMMs() (brief 26_0824-102)
 *           do_sim    - TRUE to simulate glocal Forward stats instead of predicting
 *                       them: fit an exponential to the top <EgfT> fraction of
 *                       <EgfN> sampled scores (cm_p7_GlocalFwdSimFit()); no
 *                       predictor and no shrinkage, <gfpred> is then
 *                       ignored (cmbuild --Esim, brief 26_0824-087)
 *           ret_gfmu  - RETURN: mu for glocal forward
 *           ret_gflambda - RETURN: lambda for glocal forward
 *
 * Return:   eslOK   on success
 *
 * Throws:   eslEINCOMPAT on contract violation
 *           eslEMEM on memory error
 */
static int cm_p7_calibrate_scaled(P7_HMM *hmm, char *errbuf, int ElmL, int ElvL, int ElfL, int EgfL, int ElmN, int ElvN, int ElfN, int EgfN,
                                  double ElfT, double EgfT, int seed, int ncpus, int gfpred, int do_sim, double gflambda_scale,
                                  double *ret_gfmu, double *ret_gflambda);

int
cm_p7_Calibrate(P7_HMM *hmm, char *errbuf,
		int ElmL, int ElvL, int ElfL, int EgfL,
		int ElmN, int ElvN, int ElfN, int EgfN,
		double ElfT, double EgfT,
		int seed, int ncpus, int gfpred, int do_sim,
		double *ret_gfmu, double *ret_gflambda)
{
  return cm_p7_calibrate_scaled(hmm, errbuf, ElmL, ElvL, ElfL, EgfL, ElmN, ElvN, ElfN, EgfN, ElfT, EgfT,
                                seed, ncpus, gfpred, do_sim, 1.0, ret_gfmu, ret_gflambda);
}

/* cm_p7_calibrate_scaled()
 * Incept:   EPN, Wed Dec  9 2026 (w/Claude)
 *
 * cm_p7_Calibrate(), with the predicted glocal Forward lambda multiplied
 * by <gflambda_scale> before the tau sample is drawn, so GFMU follows
 * from the scaled lambda through the usual tau correction. 1.0 leaves
 * cm_p7_Calibrate() unchanged; it is ignored with <do_sim>. Only
 * cm_p7_CalibrateDerivedFilterHMMs() passes anything else, for the
 * HMM-only search HMM of an entropy-modified CM (brief 26_0824-110;
 * see h3pri_c1_lambda_scale()).
 */
static int
cm_p7_calibrate_scaled(P7_HMM *hmm, char *errbuf,
                       int ElmL, int ElvL, int ElfL, int EgfL,
                       int ElmN, int ElvN, int ElfN, int EgfN,
                       double ElfT, double EgfT,
                       int seed, int ncpus, int gfpred, int do_sim, double gflambda_scale,
                       double *ret_gfmu, double *ret_gflambda)
{
  int        status;
  P7_OPROFILE    *om = NULL;
  P7_BG          *bg = NULL;
  P7_PROFILE     *gm = NULL;
  ESL_RANDOMNESS *r  = NULL;
  double lmmu, lvmu, lftau, gfmu;
  double lmlam, lvlam, lflam, gflambda, lambda;

  /*printf("cm_p7_Calibrate:\n\tElmL: %d\n\tElvL: %d\n\tElfL: %d\n\tEgfL: %d\n\tElmN: %d\n\tElvN: %d\n\tElfN: %d\n\tEgfN: %d\n\tElfT: %f\n\tEgfT: %f\n\n", ElmL, ElvL, ElfL, EgfL, ElmN, ElvN, ElfN, EgfN, ElfT, EgfT, do_real, do_null3, do_fitlam, do_bias);*/

  /* most of this code stolen from hmmer's evalues.c::p7_Calibrate() */
  if (seed > 0) { if ((r = esl_randomness_CreateFast(seed)) == NULL) ESL_XFAIL(eslEMEM, errbuf, "cm_p7_Calibrate(): failed to create RNG"); }
  else          { if ((r = esl_randomness_Create(0))       == NULL) ESL_XFAIL(eslEMEM, errbuf, "cm_p7_Calibrate(): failed to create RNG"); }
  if ((bg     = p7_bg_Create(hmm->abc)) == NULL)                          ESL_XFAIL(eslEMEM, errbuf, "cm_p7_Calibrate(): failed to allocate background");
  if ((gm     = p7_profile_Create(hmm->M, hmm->abc))  == NULL)            ESL_XFAIL(eslEMEM, errbuf, "cm_p7_Calibrate(): failed to allocate profile");
  if ((status = p7_ProfileConfig(hmm, bg, gm, ElmL, p7_LOCAL)) != eslOK)  ESL_XFAIL(status,  errbuf, "cm_p7_Calibrate(): failed to configure profile");
  if ((om     = p7_oprofile_Create(hmm->M, hmm->abc)) == NULL)            ESL_XFAIL(eslEMEM, errbuf, "cm_p7_Calibrate(): failed to create optimized profile");
  if ((status = p7_oprofile_Convert(gm, om)) != eslOK)                    ESL_XFAIL(status,  errbuf, "cm_p7_Calibrate(): failed to convert to optimized profile");

  /* The calibration steps themselves */
  lambda = lmlam = lvlam = lflam = 0.;
  if ((status = p7_Lambda      (hmm, bg, &lambda))                         != eslOK) ESL_XFAIL(status,  errbuf, "failed to determine lambda");
  if ((status = p7_MSVMu    (r, om, bg, ElmL, ElmN, lambda, &lmmu))        != eslOK) ESL_XFAIL(status,  errbuf, "failed to determine msv mu");
  if ((status = p7_ViterbiMu(r, om, bg, ElvL, ElvN, lambda, &lvmu))        != eslOK) ESL_XFAIL(status,  errbuf, "failed to determine vit mu");
  if ((status = p7_Tau      (r, om, bg, ElfL, ElfN, lambda, ElfT, &lftau)) != eslOK)   ESL_XFAIL(status,  errbuf, "failed to determine fwd tau");

  /* set the p7's evparam[] */
  hmm->evparam[p7_MMU]     = lmmu;
  hmm->evparam[p7_MLAMBDA] = lambda;
  hmm->evparam[p7_VMU]     = lvmu;  
  hmm->evparam[p7_VLAMBDA] = lambda;
  hmm->evparam[p7_FTAU]    = lftau; 
  hmm->evparam[p7_FLAMBDA] = lambda;
  hmm->flags              |= p7H_STATS;

  /* finally, determine Glocal Forward stats (briefs 26_0719-053/26_0719-055,
   * deployed by brief 26_0719-054).
   *
   * GFLAMBDA is predicted in closed form from (clen, mean_H, mean_H^2,
   * eff_nseq) -- NOT reused from the local Forward lambda. GFMU (tau) is then
   * the all-order-statistic average returned by cm_p7_Tau() at the predicted
   * lambda, plus a learned shrinkage correction applied here. EgfT (tailp) is
   * unused on this path; the tailp choice (0.015) is baked into the trained
   * lambda predictor.
   *
   * The shrinkage is applied here rather than inside cm_p7_Tau() so that all
   * the feature machinery lives in one place and cm_p7_Tau() keeps its
   * signature: everything the correction needs (clen, mean_H, eff_nseq, the
   * predicted lambda) is already in hand at this point.
   *
   * NOTE on eff_nseq: this reads hmm->eff_nseq, the effective sequence count
   * of the object actually being calibrated -- not the CM's eff_nseq (brief
   * 26_0719-064, reversing brief 26_0719-054's choice to pass the CM's value
   * in explicitly). Brief 26_0719-054 correctly made the code match the training
   * data. What had never been checked was whether the training used the
   * right model's parameter. It did not: the object calibrated here is the
   * filter HMM, whose eff_nseq is invariant to the CM's entropy-weighting
   * flags, and whose ground-truth lambda is likewise invariant -- while the
   * CM's eff_nseq moves 3 orders of magnitude across those flags.
   *
   * With <do_sim> (cmbuild --Esim, brief 26_0824-087) none of the above
   * applies: GFLAMBDA and GFMU are both fit directly to the top <EgfT>
   * fraction of <EgfN> sampled scores. This is for builds outside the
   * predictor's trained domain (a custom prior; --eset 0 reaching an
   * ML-HMM filter), where the predicted lambda can be off by orders of
   * magnitude in E-value.
   */
  if (do_sim) {
    if ((status = p7_ProfileConfig(hmm, bg, gm, EgfL, p7_GLOCAL)) != eslOK) goto ERROR;
    if ((status = cm_p7_GlocalFwdSimFit(r, errbuf, gm, bg, EgfL, EgfN, EgfT, ncpus, &gfmu, &gflambda)) != eslOK) goto ERROR;
  }
  else {
    double mean_H  = mean_relentropy_bits(hmm);
    double tau_raw;

    gflambda = (gfpred == CM_P7_GFPRED_P7MLLOWRE) ?
      predict_glocal_lambda_lowre(hmm, mean_H) :  /* brief 26_0824-102 */
      predict_glocal_lambda(hmm->M, mean_H, hmm->eff_nseq, gfpred);
    gflambda *= gflambda_scale;                  /* 1.0 except for h3pri_c1_lambda_scale() (brief 26_0824-110) */
    if ((status = p7_ProfileConfig(hmm, bg, gm, EgfL, p7_GLOCAL)) != eslOK) goto ERROR;
    if ((status = cm_p7_Tau(r, errbuf, NULL, gm, bg, EgfL, EgfN, gflambda, EgfT, ncpus, &tau_raw)) != eslOK) ESL_XFAIL(status,  errbuf, "failed to determine fwd tau");
    gfmu = gfcalib_shrink_tau(tau_raw, gflambda, hmm->M, mean_H, hmm->eff_nseq, EgfN, gfpred);
  }

  esl_randomness_Destroy(r); 
  p7_bg_Destroy(bg);         
  p7_oprofile_Destroy(om);   
  p7_profile_Destroy(gm);   
  
  if(ret_gfmu != NULL)     *ret_gfmu = gfmu;
  if(ret_gflambda != NULL) *ret_gflambda = gflambda;

  return eslOK;

 ERROR: 
  if(r != NULL)  esl_randomness_Destroy(r); 
  if(bg != NULL) p7_bg_Destroy(bg);         
  if(om != NULL) p7_oprofile_Destroy(om);   
  if(gm != NULL) p7_profile_Destroy(gm);   
  if(ret_gfmu != NULL) *ret_gfmu = 0.;
  if(ret_gflambda != NULL) *ret_gflambda = 0.;
  return status;
}

/* Structure for passing work units through the work queue
 * in the threaded glocal Forward calibration path.
 * A small pool of these structs cycles between reader and workers.
 */
typedef struct {
  ESL_DSQ *dsq;     /* digital sequence buffer, 1..L (owned by this struct) */
  int      L;       /* sequence length; 0 = sentinel (stop signal) */
  double   sc;      /* RETURN: bit score (fwd - null) / log2 */
  int      idx;     /* sequence index in xv[] array; -1 for sentinel */
} CM_P7_TAU_WORK;

#ifdef HMMER_THREADS
/* Per-worker data for threaded glocal Forward calibration.
 * Each worker accumulates scores in its own local scA[] array,
 * which the main thread merges after all workers finish.
 * This follows the cmcalibrate pattern.
 */
typedef struct {
  P7_PROFILE      *gm;
  P7_BG           *bg;
  ESL_WORK_QUEUE  *queue;
  double          *scA;     /* worker-local score array, pre-allocated by main thread */
  int              nsc;     /* number of scores stored in scA */
} CM_P7_TAU_WINFO;

/* cm_p7_tau_thread_worker()
 * Worker function for threaded glocal Forward calibration.
 * Each worker pulls sequences from the queue, runs
 * cm_p7_GForwardDblScore(), and accumulates bit scores
 * in its own local scA[] array.
 */
static void
cm_p7_tau_thread_worker(void *arg)
{
  ESL_THREADS      *obj = (ESL_THREADS *) arg;
  int               workeridx;
  CM_P7_TAU_WINFO  *winfo;
  CM_P7_TAU_WORK   *work = NULL;
  void             *newwork;

  esl_threads_Started(obj, &workeridx);
  winfo = (CM_P7_TAU_WINFO *) esl_threads_GetData(obj, workeridx);

  winfo->nsc = 0;

  esl_workqueue_WorkerUpdate(winfo->queue, NULL, &newwork);
  work = (CM_P7_TAU_WORK *) newwork;

  while (work->L > 0)   /* sentinel: L==0 means stop */
    {
      double fsc;
      float  nullsc;

      cm_p7_GForwardDblScore(work->dsq, work->L, winfo->gm, &fsc);
      p7_bg_NullOne(winfo->bg, work->dsq, work->L, &nullsc);

      winfo->scA[winfo->nsc] = (fsc - (double) nullsc) / eslCONST_LOG2;
      winfo->nsc++;

      esl_workqueue_WorkerUpdate(winfo->queue, work, &newwork);
      work = (CM_P7_TAU_WORK *) newwork;
    }
  esl_workqueue_WorkerUpdate(winfo->queue, work, NULL);
  esl_threads_Finished(obj, workeridx);
}
#endif /* HMMER_THREADS */


/* cm_p7_sample_scores()
 * Incept:    EPN, Fri Oct  2 2026 (w/Claude)
 *
 * Purpose:   Sample <N> iid sequences of length <L> from the background
 *            <bg> and score each one against <om> (optimized profile,
 *            local Forward) or <gm> (generic profile, typically glocal
 *            Forward); exactly one of <om>/<gm> must be non-NULL.
 *            The <N> bit scores are returned in <xv>, which the caller
 *            allocates. When <ncpus> > 0 and <gm> is non-NULL, the
 *            Forward evaluations are threaded; sequences are always
 *            generated by the main thread from <r>, so the multiset of
 *            scores is identical for any <ncpus>, but their ORDER in
 *            <xv> is not: callers must sort <xv> before using it.
 *
 *            This is the sampling half of what used to be
 *            cm_p7_Tau()'s body, split out unchanged so that
 *            cm_p7_GlocalFwdSimFit() can share it (brief 26_0824-087).
 *
 * Returns:   <eslOK> on success.
 *
 * Throws:    <eslEINVAL> on contract violation; <eslEMEM> on allocation
 *            error.
 */
static int
cm_p7_sample_scores(ESL_RANDOMNESS *r, P7_OPROFILE *om, P7_PROFILE *gm, P7_BG *bg, int L, int N, int ncpus, double *xv)
{
  P7_OMX  *ox = NULL;

  ESL_DSQ *dsq     = NULL;
  float    fsc, nullsc;
  double   gfsc;      /* generic (glocal) Forward score, double (brief 26_0821-161) */
  int      status;
  int      i;
  int do_generic;

  if(om == NULL && gm == NULL) { status = eslEINVAL; goto ERROR; }
  if(om != NULL && gm != NULL) { status = eslEINVAL; goto ERROR; }
  do_generic = (gm != NULL) ? TRUE : FALSE;

  /* Initialize the global p7_FLogsum() lookup table ONCE, here in the main
   * thread, before any worker scores a sequence (brief 26_0719-046). The
   * per-call init previously inside cm_p7_GForwardScoreOnly() raced with
   * concurrent reads under --cpu>0 and made GFMU nondeterministic. It writes
   * the same deterministic values every time, so a single up-front init makes
   * the threaded and serial scoring paths bit-identical. */
  p7_FLogsumInit();

  if(do_generic) p7_ReconfigLength(gm, L);
  else           p7_oprofile_ReconfigLength(om, L);
  p7_bg_SetLength(bg, L);

#ifdef HMMER_THREADS
  /* Threaded path for generic (glocal) Forward calibration.
   * Pattern: main thread pre-generates all N sequences, then
   * uses a small pool of recycling work items to feed workers.
   */
  if(do_generic && ncpus > 0)
    {
      ESL_THREADS      *threadObj = NULL;
      ESL_WORK_QUEUE   *queue     = NULL;
      CM_P7_TAU_WINFO  *winfo    = NULL;
      CM_P7_TAU_WORK   *wpool    = NULL;     /* small recycling pool */
      ESL_DSQ         **dsqpool   = NULL;     /* all N pre-generated sequences */
      int               npool;                /* size of recycling pool */
      int               next_seq;             /* next sequence to assign */
      int               sentinels_sent;
      int               j;
      void             *newptr;
      CM_P7_TAU_WORK   *work;

      /* 1. Pre-generate all N sequences deterministically */
      ESL_ALLOC(dsqpool, sizeof(ESL_DSQ *) * N);
      for (i = 0; i < N; i++) {
	ESL_ALLOC(dsqpool[i], sizeof(ESL_DSQ) * (L+2));
	if((status = esl_rsq_xfIID(r, bg->f, bg->abc->K, L, dsqpool[i])) != eslOK) goto ERROR;
      }

      /* 2. Create recycling pool of work items */
      npool = ncpus * 2;
      ESL_ALLOC(wpool, sizeof(CM_P7_TAU_WORK) * npool);
      for (j = 0; j < npool; j++) {
	wpool[j].dsq = NULL;
	wpool[j].L   = 0;
	wpool[j].sc  = 0.;
	wpool[j].idx = -1;
      }

      /* 3. Set up threads and work queue */
      threadObj = esl_threads_Create(&cm_p7_tau_thread_worker);
      queue     = esl_workqueue_Create(npool);

      ESL_ALLOC(winfo, sizeof(CM_P7_TAU_WINFO) * ncpus);
      for (j = 0; j < ncpus; j++) {
	winfo[j].gm    = gm;
	winfo[j].bg    = bg;
	winfo[j].queue = queue;
	winfo[j].nsc   = 0;
	ESL_ALLOC(winfo[j].scA, sizeof(double) * N);  /* pre-alloc to max possible */
	esl_threads_AddThread(threadObj, &winfo[j]);
      }

      /* 4. Initialize queue with empty work items */
      for (j = 0; j < npool; j++)
	esl_workqueue_Init(queue, &wpool[j]);

      /* 5. Reader loop: fill work items with pre-generated sequences
       * and push to workers. Workers accumulate scores in their
       * own local scA[] arrays.
       */
      esl_workqueue_Reset(queue);
      esl_threads_WaitForStart(threadObj);

      next_seq       = 0;
      sentinels_sent = 0;

      /* get first empty work item */
      status = esl_workqueue_ReaderUpdate(queue, NULL, &newptr);
      if (status != eslOK) goto ERROR;
      work = (CM_P7_TAU_WORK *) newptr;

      while (sentinels_sent < ncpus)
	{
	  /* fill work item with next sequence, or make it a sentinel */
	  if (next_seq < N) {
	    work->dsq = dsqpool[next_seq];
	    work->L   = L;
	    work->idx = next_seq;
	    next_seq++;
	  } else {
	    work->dsq = NULL;
	    work->L   = 0;    /* sentinel */
	    work->idx = -1;
	    sentinels_sent++;
	  }

	  /* send filled/sentinel item, get back a recycled one */
	  status = esl_workqueue_ReaderUpdate(queue, work, &newptr);
	  if (status != eslOK) goto ERROR;
	  work = (CM_P7_TAU_WORK *) newptr;
	}

      esl_threads_WaitForFinish(threadObj);
      esl_workqueue_Complete(queue);

      /* 6. Merge per-worker scores into xv[], following cmcalibrate pattern */
      {
	int n = 0;
	for (j = 0; j < ncpus; j++) {
	  for (i = 0; i < winfo[j].nsc; i++)
	    xv[n++] = winfo[j].scA[i];
	}
      }

      /* 7. Cleanup thread resources */
      for (i = 0; i < N; i++)
	free(dsqpool[i]);
      free(dsqpool);
      free(wpool);
      for (j = 0; j < ncpus; j++)
	free(winfo[j].scA);
      free(winfo);
      esl_workqueue_Destroy(queue);
      esl_threads_Destroy(threadObj);
    }
  else
#endif /* HMMER_THREADS */
    {
      /* Serial path (original behavior) */
      if(! do_generic) {
	ox = p7_omx_Create(om->M, 0, L);
	if (ox == NULL) { status = eslEMEM; goto ERROR; }
      }

      ESL_ALLOC(dsq, sizeof(ESL_DSQ) * (L+2));

      for (i = 0; i < N; i++)
	{
	  if((status = esl_rsq_xfIID(r, bg->f, bg->abc->K, L, dsq)) != eslOK) goto ERROR;
	  if(do_generic) {
	    if ((status = cm_p7_GForwardDblScore(dsq, L, gm, &gfsc))   != eslOK) goto ERROR;
	  }
	  else {
	    if ((status = p7_ForwardParser(dsq, L, om, ox, &fsc))      != eslOK) goto ERROR;
	  }
	  if((status = p7_bg_NullOne(bg, dsq, L, &nullsc))          != eslOK) goto ERROR;
	  /* the generic score is the same expression as the threaded worker's,
	   * so serial and threaded xv[] -- and thus GFMU -- are bit-identical
	   * across --cpu (brief 26_0719-046). */
	  if(do_generic) xv[i] = (gfsc - (double) nullsc) / eslCONST_LOG2;
	  else           xv[i] = (double)((fsc - nullsc) / eslCONST_LOG2);
	}

      free(dsq); dsq = NULL;
      if (ox != NULL) { p7_omx_Destroy(ox); ox = NULL; }
    }

  return eslOK;

 ERROR:
  if (dsq != NULL) free(dsq);
  if (ox  != NULL) p7_omx_Destroy(ox);
  return status;
}


/* Function:  cm_p7_Tau()
 * Synopsis:  Determine Forward tau by brief simulation.
 * Incept:    SRE, Thu Aug  9 15:08:39 2007 [Janelia] (p7_Tau())
 *
 * Purpose:   Identical to p7_Tau() except that it can handle
 *            either an optimized profile or a generic profile,
 *            the latter of which is used for glocal Forward.
 *            See hmmer/evalues.c::cm_p7_Tau for additional information.
 *
 *            When <ncpus> > 0 and <gm> is non-NULL (generic/glocal
 *            path), the N Forward evaluations are parallelized
 *            across <ncpus> worker threads. Sequences are
 *            pre-generated by the main thread for reproducibility.
 *
 * Args:      r      : source of randomness
 *            errbuf : for error messages
 *            om     : configured profile (optimized), if non-NULL, <gm> must be NULL
 *            gm     : configured profile (generic),   if non-NULL, <om> must be NULL
 *            bg     : null model (for background residue frequencies)
 *            L      : mean length model for seq emission from profile
 *            N      : number of sequences to generate
 *            lambda : expected slope of the exponential tail (from p7_Lambda())
 *            tailp  : tail mass from which we will extrapolate mu
 *            ncpus  : number of CPUs for threaded glocal Fwd (0=serial)
 *            ret_tau : RETURN: estimate for the Forward tau (base of
 *                      exponential tail). On the glocal path this is the RAW
 *                      all-order-statistic tau -- the caller is expected to
 *                      apply gfcalib_shrink_tau() to it to get the final
 *                      GFMU. See brief 26_0719-054.
 *
 * Returns:   <eslOK> on success, and <*ret_tau> is the tau estimate.
 *
 * Throws:    <eslEMEM> on allocation error, and <*ret_tau> is 0.
 */
int
cm_p7_Tau(ESL_RANDOMNESS *r, char *errbuf, P7_OPROFILE *om, P7_PROFILE *gm, P7_BG *bg, int L, int N, double lambda, double tailp, int ncpus, double *ret_tau)
{
  double  *xv      = NULL;
  int      status;

  ESL_ALLOC(xv,  sizeof(double)  * N);
  if ((status = cm_p7_sample_scores(r, om, gm, bg, L, N, ncpus, xv)) != eslOK) goto ERROR;

  /* known-lambda all-order-statistic tau estimator (briefs 26_0719-041/
   * 26_0719-053, deployed by brief 26_0719-054; replaces the top-half
   * estimator of brief 26_0719-046). Given the N sampled bit scores and the
   * *predicted* glocal lambda passed in <lambda>, sort ascending and use the
   * distribution-free order-statistic identity E[S(X_(k))] = (N-k+1)/(N+1)
   * under an exponential tail S(x)=exp(-lambda*(x-tau)):
   *     tau_hat_(k) = X_(k) + log((N-k+1)/(N+1)) / lambda
   * then average the anchors over ALL k = 1..N (brief 26_0719-041's
   * "known_allavg"; matches Python tau_k.mean()).
   *
   * On its own this is the *worst* raw estimator of the family -- averaging
   * in the low-rank anchors is biased -- but it has the lowest variance, and
   * it is the best of the family once the caller applies the learned
   * shrinkage correction that removes that bias (gfcalib_shrink_tau()). So
   * what this function returns is a raw tau, not the final GFMU.
   *
   * The sort makes the result independent of the threaded worker merge order,
   * so (tau,lambda) is byte-identical across --cpu. <tailp> (EgfT) is
   * intentionally UNUSED here -- the tailp choice is baked into the predicted
   * lambda.
   */
  esl_vec_DSortIncreasing(xv, N);
  {
    double tau_sum = 0.;
    int    k;
    for (k = 0; k < N; k++) {            /* k is 0-based rank */
      double p_k = (double) (N - k) / (double) (N + 1);   /* (N-(k+1)+1)/(N+1) */
      tau_sum += xv[k] + log(p_k) / lambda;
    }
    *ret_tau = tau_sum / (double) N;
  }

  free(xv);
  return eslOK;

 ERROR:
  *ret_tau = 0.;
  if (xv  != NULL) free(xv);
  return status;
}


/* Function:  cm_p7_FitExpTail()
 * Synopsis:  Peak-over-threshold exponential fit to the top of a sample.
 * Incept:    EPN, Fri Oct  2 2026 (w/Claude)
 *
 * Purpose:   Given <N> scores <xv> sorted in DECREASING order, fit an
 *            exponential tail P(S > x) = exp(-lambda (x - mu)) to the
 *            top <tailp> fraction of them by maximum likelihood:
 *
 *              k      = ceil(tailp * N)   (at least 2, at most N)
 *              u      = xv[k-1], the k-th largest score
 *              lambda = k / sum_{i<k} (xv[i] - u)
 *              mu     = u + log(k/N) / lambda
 *
 *            lambda is esl_exp_FitComplete() on the top k scores, and
 *            mu places the tail so that P(S > u) = k/N. (With the
 *            cmbuild --Esim defaults, N=5000 and tailp=0.05, k = 250
 *            and log(k/N) = log(0.05); brief 26_0824-086 chose this
 *            fit, brief 26_0824-087 implemented it.)
 *
 *            The ceil() is taken after subtracting a small tolerance
 *            so that a float <tailp> like 0.05f, whose product with N
 *            lands a hair above an integer, does not round k up.
 *
 * Args:      xv         - scores, sorted decreasing, [0..N-1]
 *            N          - number of scores
 *            tailp      - fraction of the sample to fit, 0 < tailp <= 1
 *            ret_mu     - RETURN: mu of the fitted tail
 *            ret_lambda - RETURN: lambda of the fitted tail
 *
 * Returns:   <eslOK> on success.
 *
 * Throws:    <eslEINVAL> if N < 2, tailp is out of range, or the top k
 *            scores are all equal (no tail to fit); <*ret_mu> and
 *            <*ret_lambda> are 0.
 */
int
cm_p7_FitExpTail(const double *xv, int N, double tailp, double *ret_mu, double *ret_lambda)
{
  int    status;
  int    k;
  double u, lambda;

  if (N < 2 || tailp <= 0. || tailp > 1.) { status = eslEINVAL; goto ERROR; }
  k = (int) ceil(tailp * (double) N - 1e-4);
  k = ESL_MAX(k, 2);
  k = ESL_MIN(k, N);

  if ((status = esl_exp_FitComplete((double *) xv, k, &u, &lambda)) != eslOK) goto ERROR;
  if (! isfinite(lambda) || lambda <= 0.) { status = eslEINVAL; goto ERROR; }

  *ret_lambda = lambda;
  *ret_mu     = u + log((double) k / (double) N) / lambda;
  return eslOK;

 ERROR:
  *ret_mu     = 0.;
  *ret_lambda = 0.;
  return status;
}

/* Function:  cm_p7_GlocalFwdSimFit()
 * Synopsis:  Simulate glocal Forward E-value parameters.
 * Incept:    EPN, Fri Oct  2 2026 (w/Claude)
 *
 * Purpose:   Score <N> iid random sequences of length <L> against the
 *            glocal generic profile <gm> (as cm_p7_Tau() does), and fit
 *            mu and lambda of an exponential tail to the top <tailp>
 *            fraction of the scores with cm_p7_FitExpTail(). This is
 *            the cmbuild --Esim alternative to predicting lambda and
 *            shrinking tau (brief 26_0824-087).
 *
 *            The scores are sorted before fitting, so the result is
 *            identical for any <ncpus> given the same <r>.
 *
 * Args:      r          - source of randomness
 *            errbuf     - for error messages
 *            gm         - glocal generic profile
 *            bg         - null model
 *            L          - length of sequences to sample
 *            N          - number of sequences to sample
 *            tailp      - fraction of the N scores to fit
 *            ncpus      - number of CPUs for threaded scoring (0=serial)
 *            ret_mu     - RETURN: glocal Forward mu
 *            ret_lambda - RETURN: glocal Forward lambda
 *
 * Returns:   <eslOK> on success.
 *
 * Throws:    <eslEMEM> on allocation error; <eslEINVAL> if the fit
 *            fails; <errbuf> is filled; <*ret_mu>, <*ret_lambda> are 0.
 */
int
cm_p7_GlocalFwdSimFit(ESL_RANDOMNESS *r, char *errbuf, P7_PROFILE *gm, P7_BG *bg, int L, int N, double tailp, int ncpus, double *ret_mu, double *ret_lambda)
{
  int     status;
  double *xv = NULL;

  ESL_ALLOC(xv, sizeof(double) * N);
  if ((status = cm_p7_sample_scores(r, NULL, gm, bg, L, N, ncpus, xv)) != eslOK) ESL_XFAIL(status, errbuf, "failed to sample glocal Fwd scores");
  esl_vec_DSortDecreasing(xv, N);
  if ((status = cm_p7_FitExpTail(xv, N, tailp, ret_mu, ret_lambda)) != eslOK) ESL_XFAIL(status, errbuf, "failed to fit glocal Fwd exponential tail (N=%d, tail fraction %g)", N, tailp);

  free(xv);
  return eslOK;

 ERROR:
  if (xv != NULL) free(xv);
  *ret_mu     = 0.;
  *ret_lambda = 0.;
  return status;
}

/* Function: cm_SetFilterHMM()
 * Incept:   EPN, Mon Dec 27 07:59:47 2010
 * 
 * Purpose:  Assign a p7 HMM as a CM's filter hmm (cm->fp7)
 * 
 * Args:     cm       - the CM
 *           hmm      - the HMM to add
 *           gfmu     - glocal forward mu parameter
 *           gflambda - glocal forward lambda parameter
 *           errbuf   - for error messages 
 *           
 * Return:   eslOK   on success
 *
 * Throws:   eslEINCOMPAT on contract violation
 *           eslEMEM on memory error
 */
int
cm_SetFilterHMM(CM_t *cm, P7_HMM *hmm, double gfmu, double gflambda)
{
  if(cm->fp7 != NULL) { 
    p7_hmm_Destroy(cm->fp7);
  }
  cm->fp7 = hmm;

  if(hmm->flags & p7H_STATS) {
    cm->fp7_evparam[CM_p7_LMMU]     = hmm->evparam[p7_MMU];
    cm->fp7_evparam[CM_p7_LMLAMBDA] = hmm->evparam[p7_MLAMBDA];
    cm->fp7_evparam[CM_p7_LVMU]     = hmm->evparam[p7_VMU];
    cm->fp7_evparam[CM_p7_LVLAMBDA] = hmm->evparam[p7_VLAMBDA];
    cm->fp7_evparam[CM_p7_LFTAU]    = hmm->evparam[p7_FTAU];
    cm->fp7_evparam[CM_p7_LFLAMBDA] = hmm->evparam[p7_FLAMBDA];
    cm->fp7_evparam[CM_p7_GFMU]     = gfmu;
    cm->fp7_evparam[CM_p7_GFLAMBDA] = gflambda;
  }    
  else { /* this should never happen */
    cm->fp7_evparam[CM_p7_LMMU]     = 0.;
    cm->fp7_evparam[CM_p7_LMLAMBDA] = 0.;
    cm->fp7_evparam[CM_p7_LVMU]     = 0.;
    cm->fp7_evparam[CM_p7_LVLAMBDA] = 0.;
    cm->fp7_evparam[CM_p7_LFTAU]    = 0.;
    cm->fp7_evparam[CM_p7_LFLAMBDA] = 0.;
    cm->fp7_evparam[CM_p7_GFMU]     = 0.;
    cm->fp7_evparam[CM_p7_GFLAMBDA] = 0.;
  }
  cm->flags |= CMH_FP7; /* raise the FP7 flag */

  return eslOK;
}

/* Function: cm_SetHMMOnlyHMM()
 * Incept:   EPN, Fri Oct 30 2026 (w/Claude)
 *
 * Purpose:  Assign <hmm> as a CM's HMM-only search HMM (cm->hp7),
 *           the counterpart of cm_SetFilterHMM() for cm->fp7. Copies
 *           <hmm>'s local E-value parameters and <gfmu>, <gflambda>
 *           into cm->hp7_evparam. The caller sets cm->hp7_xform.
 *
 * Return:   eslOK on success.
 */
int
cm_SetHMMOnlyHMM(CM_t *cm, P7_HMM *hmm, double gfmu, double gflambda)
{
  if(cm->hp7 != NULL && cm->hp7 != hmm) p7_hmm_Destroy(cm->hp7);
  cm->hp7 = hmm;

  if(hmm->flags & p7H_STATS) {
    cm->hp7_evparam[CM_p7_LMMU]     = hmm->evparam[p7_MMU];
    cm->hp7_evparam[CM_p7_LMLAMBDA] = hmm->evparam[p7_MLAMBDA];
    cm->hp7_evparam[CM_p7_LVMU]     = hmm->evparam[p7_VMU];
    cm->hp7_evparam[CM_p7_LVLAMBDA] = hmm->evparam[p7_VLAMBDA];
    cm->hp7_evparam[CM_p7_LFTAU]    = hmm->evparam[p7_FTAU];
    cm->hp7_evparam[CM_p7_LFLAMBDA] = hmm->evparam[p7_FLAMBDA];
    cm->hp7_evparam[CM_p7_GFMU]     = gfmu;
    cm->hp7_evparam[CM_p7_GFLAMBDA] = gflambda;
  }
  else esl_vec_FSet(cm->hp7_evparam, CM_p7_NEVPARAM, CM_p7_EVPARAM_UNSET);

  return eslOK;
}

/* HMM-only search HMM transforms (cm_p7_HMMOnlyTransform()).
 *
 * Ported from the brief 26_0821-143 prototype (its search mode a2,
 * here CM_HP7_H3PRI), unchanged in arithmetic, so that the
 * landed HMMs are the ones the R0b decision was measured on (briefs
 * 26_0821-143/26_0821-146/26_0821-158). The prototype's a1 (no CM
 * prior back-out) was used for non-default priors until brief
 * 26_0821-165 stored the build prior's alphas in the CM file.
 *
 * HMMER/Infernal p7 DNA transition prior (single Dirichlets), as in
 * cmbuild's cm_p7_prior_CreateNucleic() and HMMER's
 * p7_prior_CreateNucleic().
 */
static const double hp7_atm[3] = { 2.0,  0.1, 0.1 }; /* MM MI MD */
static const double hp7_ati[2] = { 0.06, 0.2 };      /* IM II    */
static const double hp7_atd[2] = { 0.1,  0.2 };      /* DM DD    */
/* Default CM transition prior (Prior_Default()), MATL->MATL sets mapped
 * to HMM transitions (CM_HP7_NALPHA, order MM MI MD IM II DM DD):
 * MM,MI,MD <- ML->ML,IL,D; IM,II <- IL->ML+IL->D, IL->IL; DM,DD <-
 * D->ML, D->D (brief 26_0821-139), rounded to 6 decimals as on a CM
 * file's HP7A line. The alphas a CM file's transform uses are in
 * cm->hp7_alpha: these, unless an HP7A line says otherwise (brief
 * 26_0821-165; see Prior_HMMOnlyAlpha()). */
static const double hp7_cm_alpha_default[CM_HP7_NALPHA] = { 1.809433, 0.015186, 0.038601, 1.032015, 0.601223, 0.127366, 0.277087 };

/* Function: cm_p7_DefaultHMMOnlyAlpha()
 * Incept:   EPN, Fri Oct 30 2026 (w/Claude)
 *
 * Purpose:  Set <alpha>[0..CM_HP7_NALPHA-1] to the default CM
 *           prior's MATL->MATL transition alphas mapped to HMM
 *           transitions, as cm_p7_HMMOnlyTransform() uses them: the
 *           value of cm->hp7_alpha for a CM file without an HP7A
 *           line.
 */
void
cm_p7_DefaultHMMOnlyAlpha(double *alpha)
{
  esl_vec_DCopy(hp7_cm_alpha_default, CM_HP7_NALPHA, alpha);
}

/* hp7_deprior(): on entry c[] = n_k * p[]; replace it with the counts
 * that the Dirichlet <a> would have turned into p[] (the CM prior backed
 * out), rescaled to keep the total at n_k. The inversion is exact only
 * for MATL-derived nodes, given the alphas of the prior the CM was
 * built with (elsewhere an mlp7 set mixes several CM states), and
 * with n_k ~ 0 it would otherwise leave phantom counts of order
 * sum(a). */
static void
hp7_deprior(double *c, const float *p, const double *a, int n)
{
  double A = 0., N = 0.;
  int    i;
  for(i = 0; i < n; i++) { A += a[i]; N += c[i]; }
  for(i = 0; i < n; i++) c[i] = ESL_MAX(0., p[i] * (N + A) - a[i]);
  for(i = 0, A = 0.; i < n; i++) A += c[i];
  if(A > 0.) for(i = 0; i < n; i++) c[i] *= N / A;
}

/* hp7_postmean(): Dirichlet posterior mean of counts <c> under <a>, into <t>. */
static void
hp7_postmean(double *c, const double *a, int n, float *t)
{
  double s = 0.;
  int    i;
  for(i = 0; i < n; i++) s += c[i] + a[i];
  for(i = 0; i < n; i++) t[i] = (c[i] + a[i]) / s;
}

/* Function: cm_p7_HMMOnlyTransform()
 * Incept:   EPN, Fri Oct 30 2026 (w/Claude)
 *
 * Purpose:  Create the HMM-only search HMM from a CM's ML p7 HMM
 *           <mlp7> (built from the globally configured CM, as by
 *           cm_p7_DeriveFilterHMMs()) and return it in <*ret_hmm>.
 *           It is a copy of <mlp7> with transitions replaced, using
 *           only <mlp7> and constants:
 *
 *           CM_HP7_ML:    none (an unchanged copy).
 *           CM_HP7_H3PRI: start from counts
 *                      c[k][x] = neff * occ(s_k) * t_ml[k][x], where occ
 *                      is mlp7's glocal expected state occupancy
 *                      (M: mocc; I: expected insert residues; D:
 *                      1-mocc; B (k=0): 1) and neff = mlp7->eff_nseq;
 *                      back the CM transition prior <alpha> (the CM's
 *                      MATL->MATL Dirichlet alphas, CM_HP7_NALPHA of
 *                      them, order MM MI MD IM II DM DD; NULL for the
 *                      default prior's) out of them, so that the HMMER
 *                      prior isn't applied on top of the CM prior's own
 *                      shrinkage (brief 26_0821-143 §3, its arm a2);
 *                      then take the Dirichlet posterior mean under the
 *                      HMMER DNA transition prior. Exact only if
 *                      <alpha> are those of the prior the CM was built
 *                      with (cm->hp7_alpha; brief 26_0821-165).
 *
 *           Every transform ends with HMMER's edge conventions.
 *           Emissions, eff_nseq and annotation are mlp7's.
 *
 * Returns:  eslOK on success.
 *           eslEINVAL on an unknown <xform>, errbuf filled.
 *           eslEMEM on allocation failure.
 */
int
cm_p7_HMMOnlyTransform(const P7_HMM *mlp7, int xform, const double *alpha, P7_HMM **ret_hmm, char *errbuf)
{
  int      status;
  P7_HMM  *h    = NULL;
  float   *mocc = NULL;
  float   *iocc = NULL;
  double **C    = NULL;
  double   neff, om, od;
  int      M    = mlp7->M;
  int      k, x;

  if(xform != CM_HP7_ML && xform != CM_HP7_H3PRI) ESL_XFAIL(eslEINVAL, errbuf, "cm_p7_HMMOnlyTransform(): unknown transform code %d", xform);
  if(alpha == NULL) alpha = hp7_cm_alpha_default;
  if((h = p7_hmm_Clone(mlp7)) == NULL) ESL_XFAIL(eslEMEM, errbuf, "out of memory");
  if(xform == CM_HP7_ML) { *ret_hmm = h; return eslOK; }

  neff = h->eff_nseq;
  ESL_ALLOC(mocc, sizeof(float) * (M+1));
  ESL_ALLOC(iocc, sizeof(float) * (M+1));
  ESL_ALLOC(C,    sizeof(double *) * (M+1));
  for(k = 0; k <= M; k++) C[k] = NULL;
  for(k = 0; k <= M; k++) ESL_ALLOC(C[k], sizeof(double) * p7H_NTRANSITIONS);

  /* expected transition counts per glocal pass, then times neff
   * (in that order, as in the prototype, for identical rounding) */
  p7_hmm_CalculateOccupancy(mlp7, mocc, iocc);
  for(k = 0; k <= M; k++) {
    om = (k == 0) ? 1.0 : mocc[k];
    od = (k == 0) ? 0.0 : 1.0 - mocc[k];
    for(x = p7H_MM; x <= p7H_MD; x++) C[k][x] = om      * mlp7->t[k][x];
    for(x = p7H_IM; x <= p7H_II; x++) C[k][x] = iocc[k] * mlp7->t[k][x];
    for(x = p7H_DM; x <= p7H_DD; x++) C[k][x] = od      * mlp7->t[k][x];
    esl_vec_DScale(C[k], p7H_NTRANSITIONS, neff);
  }
  for(k = 0; k <= M; k++) {
    hp7_deprior(C[k]+p7H_MM, mlp7->t[k]+p7H_MM, alpha,   3);  /* MM MI MD */
    hp7_deprior(C[k]+p7H_IM, mlp7->t[k]+p7H_IM, alpha+3, 2);  /* IM II    */
    if(k >= 1 && k < M) hp7_deprior(C[k]+p7H_DM, mlp7->t[k]+p7H_DM, alpha+5, 2); /* DM DD */
  }
  for(k = 0; k <= M; k++) {
    hp7_postmean(C[k]+p7H_MM, hp7_atm, 3, h->t[k]+p7H_MM);
    hp7_postmean(C[k]+p7H_IM, hp7_ati, 2, h->t[k]+p7H_IM);
    if(k >= 1 && k < M) hp7_postmean(C[k]+p7H_DM, hp7_atd, 2, h->t[k]+p7H_DM);
  }
  /* HMMER edge conventions (p7_ParameterEstimation(), cm_cp9_to_p7()) */
  h->t[M][p7H_MD] = 0.0;
  esl_vec_FNorm(h->t[M], 3);
  h->t[0][p7H_DM] = h->t[M][p7H_DM] = 1.0;
  h->t[0][p7H_DD] = h->t[M][p7H_DD] = 0.0;
  if((status = p7_hmm_SetComposition(h)) != eslOK) ESL_XFAIL(status, errbuf, "out of memory");

  for(k = 0; k <= M; k++) free(C[k]);
  free(C); free(mocc); free(iocc);
  *ret_hmm = h;
  return eslOK;

 ERROR:
  if(C != NULL) { for(k = 0; k <= M; k++) if(C[k] != NULL) free(C[k]); free(C); }
  if(mocc != NULL) free(mocc);
  if(iocc != NULL) free(iocc);
  if(h    != NULL) p7_hmm_Destroy(h);
  *ret_hmm = NULL;
  return status;
}

/* Function: cm_p7_HMMOnlyXformString(), cm_p7_HMMOnlyXformCode()
 * Incept:   EPN, Fri Oct 30 2026 (w/Claude)
 *
 * Purpose:  Convert an HMM-only transform code (CM_HP7_*) to the
 *           string used on a CM file's HP7 line ("ml", "h3pri"), and
 *           back. cm_p7_HMMOnlyXformCode() returns -1 for an
 *           unrecognized string. (Development files written between
 *           briefs 26_0821-162 and 26_0821-165 said "a2" for h3pri, and
 *           "a1" for a retired transform; formats that were never
 *           released aren't supported, so those are rejected.)
 */
const char *
cm_p7_HMMOnlyXformString(int xform)
{
  switch(xform) {
  case CM_HP7_ML:    return "ml";
  case CM_HP7_H3PRI: return "h3pri";
  }
  return "?";
}
int
cm_p7_HMMOnlyXformCode(const char *s)
{
  if(strcmp(s, "ml") == 0) return CM_HP7_ML;
  if(strcmp(s, "h3pri") == 0) return CM_HP7_H3PRI;
  return -1;
}

/* Function: cm_p7_DeriveFilterHMMs()
 * Incept:   EPN, Fri Oct 30 2026 (w/Claude)
 *
 * Purpose:  Derive a CM's p7 HMMs from the CM alone (brief
 *           26_0821-162, decision R0b): the filter HMM, which is the
 *           CM's ML p7 HMM (mlp7) built from the globally configured
 *           CM, returned in <*ret_fp7>; and, if <xform> is not
 *           CM_HP7_ML, the HMM-only search HMM, mlp7 transformed by
 *           cm_p7_HMMOnlyTransform() with the CM prior alphas
 *           cm->hp7_alpha, in <*ret_hp7> (else NULL).
 *
 *           <cm> must not be configured. It isn't changed: a clone is
 *           configured (global, W taken from <cm>, no band
 *           calculation) to build mlp7. Both HMMs get Infernal's
 *           consensus annotation and no E-value parameters.
 *
 *           The derivation is deterministic, so every program that
 *           reads the same CM gets the same HMMs. cmbuild calibrates
 *           the HMMs derived from the CM as written to its output
 *           file (rounded), so the stored E-value parameters belong
 *           to exactly the HMMs a reader derives.
 *
 * Returns:  eslOK on success, errbuf filled on failure.
 */
int
cm_p7_DeriveFilterHMMs(CM_t *cm, int xform, P7_HMM **ret_fp7, P7_HMM **ret_hp7, char *errbuf)
{
  int     status;
  CM_t   *tcm = NULL;
  P7_HMM *fp7 = NULL;
  P7_HMM *hp7 = NULL;

  if(cm->flags & CM_IS_CONFIGURED) ESL_XFAIL(eslEINCOMPAT, errbuf, "cm_p7_DeriveFilterHMMs(): CM %s is already configured", cm->name);
  if(cm->W < 1)                    ESL_XFAIL(eslEINCOMPAT, errbuf, "cm_p7_DeriveFilterHMMs(): CM %s has no W", cm->name);

  if((status = cm_Clone(cm, errbuf, &tcm)) != eslOK) goto ERROR;
  /* global, no truncation; keep W and the bands as read (CM_CONFIG_NOQDB) */
  tcm->config_opts = CM_CONFIG_NOQDB;
  tcm->align_opts  = 0;
  tcm->search_opts = 0;
  if((status = cm_Configure(tcm, errbuf, -1)) != eslOK) goto ERROR;
  fp7 = tcm->mlp7;
  tcm->mlp7   = NULL;
  tcm->flags &= ~CMH_MLP7;
  FreeCM(tcm);
  tcm = NULL;

  if(xform != CM_HP7_ML) {
    if((status = cm_p7_HMMOnlyTransform(fp7, xform, cm->hp7_alpha, &hp7, errbuf)) != eslOK) goto ERROR;
    if((status = cm_p7_hmm_SetConsensus(hp7)) != eslOK) ESL_XFAIL(status, errbuf, "Unable to set the HMM-only HMM consensus annotation");
  }
  if((status = cm_p7_hmm_SetConsensus(fp7)) != eslOK) ESL_XFAIL(status, errbuf, "Unable to set the HMM filter consensus annotation");

  *ret_fp7 = fp7;
  if(ret_hp7 != NULL) *ret_hp7 = hp7; else if(hp7 != NULL) p7_hmm_Destroy(hp7);
  return eslOK;

 ERROR:
  if(tcm != NULL) FreeCM(tcm);
  if(fp7 != NULL) p7_hmm_Destroy(fp7);
  if(hp7 != NULL) p7_hmm_Destroy(hp7);
  *ret_fp7 = NULL;
  if(ret_hp7 != NULL) *ret_hp7 = NULL;
  return status;
}

/* Function: cm_p7_AttachDerivedFilterHMMs()
 * Incept:   EPN, Fri Oct 30 2026 (w/Claude)
 *
 * Purpose:  For a CM just read from a file that stores no filter HMM
 *           (format 1/e): derive cm->fp7 and, unless cm->hp7_xform is
 *           CM_HP7_ML, cm->hp7 with cm_p7_DeriveFilterHMMs(), and give
 *           each the E-value parameters already read into
 *           cm->fp7_evparam / cm->hp7_evparam (if they are set).
 *           Raises CMH_FP7 and CMH_FP7_DERIVED.
 *
 * Returns:  eslOK on success, errbuf filled on failure.
 */
int
cm_p7_AttachDerivedFilterHMMs(CM_t *cm, char *errbuf)
{
  int     status;
  P7_HMM *fp7 = NULL;
  P7_HMM *hp7 = NULL;

  if((status = cm_p7_DeriveFilterHMMs(cm, cm->hp7_xform, &fp7, &hp7, errbuf)) != eslOK) return status;
  if(cm->fp7 != NULL) p7_hmm_Destroy(cm->fp7);
  if(cm->hp7 != NULL) p7_hmm_Destroy(cm->hp7);
  cm->fp7 = fp7;
  cm->hp7 = hp7;
  if(cm->fp7_evparam[CM_p7_LMMU] != CM_p7_EVPARAM_UNSET) {
    fp7->evparam[p7_MMU]     = cm->fp7_evparam[CM_p7_LMMU];
    fp7->evparam[p7_MLAMBDA] = cm->fp7_evparam[CM_p7_LMLAMBDA];
    fp7->evparam[p7_VMU]     = cm->fp7_evparam[CM_p7_LVMU];
    fp7->evparam[p7_VLAMBDA] = cm->fp7_evparam[CM_p7_LVLAMBDA];
    fp7->evparam[p7_FTAU]    = cm->fp7_evparam[CM_p7_LFTAU];
    fp7->evparam[p7_FLAMBDA] = cm->fp7_evparam[CM_p7_LFLAMBDA];
    fp7->flags |= p7H_STATS;
  }
  if(hp7 != NULL && cm->hp7_evparam[CM_p7_LMMU] != CM_p7_EVPARAM_UNSET) {
    hp7->evparam[p7_MMU]     = cm->hp7_evparam[CM_p7_LMMU];
    hp7->evparam[p7_MLAMBDA] = cm->hp7_evparam[CM_p7_LMLAMBDA];
    hp7->evparam[p7_VMU]     = cm->hp7_evparam[CM_p7_LVMU];
    hp7->evparam[p7_VLAMBDA] = cm->hp7_evparam[CM_p7_LVLAMBDA];
    hp7->evparam[p7_FTAU]    = cm->hp7_evparam[CM_p7_LFTAU];
    hp7->evparam[p7_FLAMBDA] = cm->hp7_evparam[CM_p7_LFLAMBDA];
    hp7->flags |= p7H_STATS;
  }
  cm->flags |= (CMH_FP7 | CMH_FP7_DERIVED);
  return eslOK;
}

/* Function: cm_p7_DefaultGfwdN()
 * Incept:   EPN, Mon Dec  7 2026 (w/Claude)
 *
 * Purpose:  Return the default number of random sequences whose
 *           glocal Forward scores set the mu of a CM's filter and
 *           HMM-only HMMs (cmbuild --EgfN), for a CM of consensus
 *           length <clen>: CM_P7_GFWDN_SHORT (48) if <clen> is below
 *           CM_P7_GFWDN_LONG_CLEN (4000), else CM_P7_GFWDN_LONG (8).
 *
 *           Each build's mu carries the random error of its N-score
 *           sample, which falls as 1/sqrt(N); at the old default N=4
 *           it was 89-98% of the error at the filter thresholds
 *           (P~1e-3) (brief 26_0824-101). Sampling runs in rounds of
 *           --cpu sequences (default 4), so N is a multiple of 4.
 *           Above clen 4000 (in practice zero-basepair genome-scale
 *           models) each round is expensive, and 8 is one round more
 *           than N=4. N depends only on clen, never on measured time,
 *           so a CM's parameters do not depend on the machine.
 *           (brief 26_0824-106; Eric's decision in brief 26_0824-101)
 */
int
cm_p7_DefaultGfwdN(int clen)
{
  return (clen < CM_P7_GFWDN_LONG_CLEN) ? CM_P7_GFWDN_SHORT : CM_P7_GFWDN_LONG;
}

/* Function: cm_p7_CalOptsSetDefaults()
 * Incept:   EPN, Fri Oct 30 2026 (w/Claude)
 *
 * Purpose:  Set <co> to the default calibration settings for a CM's
 *           derived filter and HMM-only HMMs (cmbuild's defaults for
 *           --ElL etc.; its option table shows the same values) for a
 *           CM of consensus length <clen>; the glocal Forward sample
 *           size is cm_p7_DefaultGfwdN(<clen>) (brief 26_0824-106).
 *           If <do_sim>, the glocal
 *           Forward parameters are simulated, not predicted, with
 *           5000 sequences and a 5% tail (brief 26_0824-086).
 *           (brief 26_0821-165) The same two settings are kept in
 *           co->sim_gfwdN and co->sim_gftailp for a CM whose
 *           simulation cm_p7_CalibrateDerivedFilterHMMs() forces
 *           (brief 26_0824-099); a caller that changes the glocal
 *           Forward sample size or tail for simulation (cmbuild
 *           --EgfN, --Egftp) changes those too.
 */
void
cm_p7_CalOptsSetDefaults(CM_P7_CALOPTS *co, int clen, int do_sim)
{
  co->lmsvL   = co->lvitL = 200;
  co->lfwdL   = 100;
  co->gfwdL   = ESL_MAX(100, 2.*clen);
  co->lmsvN   = co->lvitN = co->lfwdN = 200;
  co->sim_gfwdN   = 5000;
  co->sim_gftailp = 0.05;
  co->gfwdN   = do_sim ? co->sim_gfwdN   : cm_p7_DefaultGfwdN(clen);
  co->lftailp = 0.055;
  co->gftailp = do_sim ? co->sim_gftailp : 0.065;
  co->seed    = 42;
  co->do_sim  = do_sim;
  co->etarget_rule = CM_ETARGET_RULE_CUR;  /* a CM built by this version (brief 26_0824-096) */
}

/* Function: cm_p7_DeriveFilterHMMsAsWritten()
 * Incept:   EPN, Fri Oct 30 2026 (w/Claude)
 *
 * Purpose:  Write <cm> as it will appear in a CM file (format 1/e,
 *           without E-value parameters for its HMMs) to a memory
 *           buffer, read it back, and derive its filter HMM and (for
 *           cm->hp7_xform other than CM_HP7_ML) HMM-only HMM from
 *           the copy read back, with cm_p7_DeriveFilterHMMs(). A CM
 *           file stores probabilities to 3-5 digits, so HMMs derived
 *           from <cm> itself would differ from those a reader derives
 *           by up to ~1e-3 in ln p (5e-3 for the HMM-only HMM; brief
 *           26_0821-143 §8); these don't. <cm> must not carry a
 *           filter HMM read from an older CM file (1/e can't be
 *           written then). (brief 26_0821-162; moved here from
 *           cmbuild for cmconvert's conversion of older CMs, brief 26_0821-165)
 *
 *           Also decide, from the same copy, whether <cm> is
 *           entropy-modified (cm_IsEntropyModified() under rule
 *           <etarget_rule>), so that cmbuild and cmconvert's conversion
 *           decide from the same rounded parameters (brief
 *           26_0824-096), and return the copy's relative entropy and
 *           default target that it used (brief 26_0824-099).
 *
 * Returns:  eslOK on success, errbuf filled on failure. <*ret_emod> is
 *           TRUE if <cm> is entropy-modified, else FALSE;
 *           <*opt_ret_relent> and <*opt_ret_target>, if non-NULL, are
 *           cm_IsEntropyModified()'s relative entropy and target.
 */
int
cm_p7_DeriveFilterHMMsAsWritten(CM_t *cm, int etarget_rule, P7_HMM **ret_fp7, P7_HMM **ret_hp7, int *ret_emod, double *opt_ret_relent, double *opt_ret_target, char *errbuf)
{
  int           status;
  char         *buf  = NULL;
  size_t        size = 0;
  FILE         *mfp  = NULL;
  CM_FILE      *cmfp = NULL;
  CM_t         *rcm  = NULL;
  ESL_ALPHABET *abc  = NULL;

  if ((mfp = open_memstream(&buf, &size)) == NULL) ESL_XFAIL(eslESYS, errbuf, "cm_p7_DeriveFilterHMMsAsWritten(): open_memstream() failed");
  if ((status = cm_file_WriteASCII(mfp, CM_FILE_1e, cm)) != eslOK) ESL_XFAIL(status, errbuf, "cm_p7_DeriveFilterHMMsAsWritten(): failed to write CM %s", cm->name);
  if (fclose(mfp) != 0) { mfp = NULL; ESL_XFAIL(eslESYS, errbuf, "cm_p7_DeriveFilterHMMsAsWritten(): fclose() failed"); }
  mfp = NULL;

  abc = (ESL_ALPHABET *) cm->abc; /* the derived HMMs point to <cm>'s alphabet */
  if ((status = cm_file_OpenBuffer(buf, (int) size, FALSE, &cmfp)) != eslOK) ESL_XFAIL(status, errbuf, "cm_p7_DeriveFilterHMMsAsWritten(): failed to open CM buffer");
  if ((status = cm_file_Read(cmfp, FALSE, &abc, &rcm)) != eslOK)              ESL_XFAIL(status, errbuf, "cm_p7_DeriveFilterHMMsAsWritten(): failed to read CM %s back:\n%s", cm->name, cmfp->errbuf);
  if ((status = cm_p7_DeriveFilterHMMs(rcm, cm->hp7_xform, ret_fp7, ret_hp7, errbuf)) != eslOK) goto ERROR;
  *ret_emod = cm_IsEntropyModified(rcm, etarget_rule, opt_ret_relent, opt_ret_target);

  FreeCM(rcm);
  cm_file_Close(cmfp);
  free(buf);
  return eslOK;

 ERROR:
  if (mfp  != NULL) fclose(mfp);
  if (rcm  != NULL) FreeCM(rcm);
  if (cmfp != NULL) cm_file_Close(cmfp);
  if (buf  != NULL) free(buf);
  return status;
}

/* h3pri_c1_lambda_scale()
 * Incept:   EPN, Wed Dec  9 2026 (w/Claude)
 *
 * The factor by which the HMM-only search HMM's predicted glocal Forward
 * lambda is multiplied (cm_p7_calibrate_scaled()), given that the filter
 * HMM <fhmm> of the same CM was calibrated with block <gfpred>, predicted
 * (not simulated), and got lambda <fgflambda>.
 *
 * The h3pri block (CM_P7_GFPRED_H3PRI, brief 26_0824-093) was fit on
 * default builds only, and it does not know that an entropy-modified
 * build's weighting moved the tail. On those builds it predicts too
 * small a lambda, the same way the default-build filter block (--p7ml,
 * M1) does on the same filters, and its E-values are too conservative:
 *  - relative entropy at or above the target (--enone, --ere above it),
 *    51 --enone builds: median 9.7x conservative at P=1e-8 (one real N=4
 *    draw), 25 builds over 10x, 5 over 100x, growing with the build's
 *    eff_nseq raise over its default build (brief 26_0824-107);
 *  - lower-entropy builds in the lower-entropy block's domain, 36 builds:
 *    median 5.9x conservative, 12 over 10x, 3 over 100x, worse at low
 *    mean_H (brief 26_0824-109).
 * The filter of such a build already has a block that accounts for the
 * weighting (the entropy-modified block, or the lower-entropy one), so
 * its lambda divided by the --p7ml block's lambda for the same filter
 * features measures how far the weighting moved the tail. That ratio
 * corrects the h3pri lambda (no new parameters; "C1"):
 *     lambda_h3pri = lambda_H3PRI * lambda_filter / lambda_P7ML(filter).
 * In briefs 26_0824-107/26_0824-109 (at N=4) this took the --enone median
 * from 9.7x to 1.7x conservative (over 10x conservative: 25 -> 9 builds)
 * and the lower-entropy median from 5.9x to 2.5x (over 100x conservative:
 * 3 -> 0), with no new build over 50x permissive. Builds whose eff_nseq is
 * raised 30x or more over their default build stay about 90x conservative.
 * Both HMMs have the same match emissions, clen and eff_nseq, so the
 * filter's features are the h3pri HMM's.
 *
 * Returns 1.0 (no change) unless <gfpred> is CM_P7_GFPRED_P7MLEMOD or
 * CM_P7_GFPRED_P7MLLOWRE, i.e. unless the CM has base pairs, is entropy-
 * modified, and its filter was predicted; the caller skips the call
 * when the build is simulated.
 */
static double
h3pri_c1_lambda_scale(const P7_HMM *fhmm, int gfpred, double fgflambda)
{
  if (gfpred != CM_P7_GFPRED_P7MLEMOD && gfpred != CM_P7_GFPRED_P7MLLOWRE) return 1.0;
  return fgflambda / predict_glocal_lambda(fhmm->M, mean_relentropy_bits(fhmm), fhmm->eff_nseq, CM_P7_GFPRED_P7ML);
}

/* Function: cm_p7_CalibrateDerivedFilterHMMs()
 * Incept:   EPN, Fri Oct 30 2026 (w/Claude)
 *
 * Purpose:  Derive <cm>'s filter HMM (its ML p7 HMM) and, unless
 *           cm->hp7_xform is CM_HP7_ML, its HMM-only search HMM (with
 *           the CM prior alphas cm->hp7_alpha) from <cm> as it will
 *           be written to a CM file, calibrate both with settings
 *           <co> on <ncpus> threads, and attach them to <cm> as
 *           cm->fp7 and cm->hp7 with their E-value parameters, raising
 *           CMH_FP7_DERIVED. This is how cmbuild gives a CM its
 *           filter HMMs (brief 26_0821-162), and how cmconvert's
 *           conversion replaces the filter HMM stored in an older CM
 *           file (brief 26_0821-165). The filter HMM's glocal
 *           lambda/tau coefficients depend on whether <cm> is
 *           entropy-modified (cm_IsEntropyModified() under
 *           co->etarget_rule; brief 26_0824-096).
 *
 *           Unless co->do_sim already says to simulate, an entropy-
 *           modified <cm> with base pairs whose relative entropy is
 *           below the default target (e.g. cmbuild --ere 0.4, or
 *           --eset 1) is a lower-entropy CM: neither the --p7ml nor
 *           the entropy-modified block was trained on such filters,
 *           and both are often over 10x conservative on them, up to
 *           56,000x at P=1e-8 (brief 26_0824-097). If its filter's
 *           mean match relative entropy is at least
 *           GFCALIB_LOWRE_MIN_MEANH, and either its clen is at most
 *           GFCALIB_LOWRE_MAX_CLEN or its composition share (cshare,
 *           lowre_lambda_features()) is below GFCALIB_LOWRE_MAX_CSHARE,
 *           the filter gets the lower-entropy lambda block (brief
 *           26_0824-100; deployed by brief 26_0824-102; cshare rule
 *           by brief 26_0824-106). Otherwise the glocal Forward parameters of
 *           both HMMs are simulated, as with co->do_sim, with
 *           co->sim_gfwdN sequences and tail co->sim_gftailp (brief
 *           26_0824-099), and <*opt_ret_lowre_sim> says so, so the
 *           caller can say so too. The decision is made from <cm> as
 *           written, so cmbuild and cmconvert's conversion make the same
 *           one, and with the same co->seed they write the same
 *           parameters.
 *
 *           For an entropy-modified <cm> with base pairs whose filter
 *           is predicted (by the entropy-modified or the lower-entropy
 *           block), the HMM-only search HMM's predicted lambda is then
 *           corrected by the ratio of the filter's lambda to the
 *           --p7ml block's lambda for the same filter
 *           (h3pri_c1_lambda_scale(); brief 26_0824-110).
 *
 *           Any filter HMM <cm> carries (and its E-value parameters)
 *           is discarded first.
 *
 * Args:     cm                - the CM
 *           co                - calibration settings
 *           ncpus             - number of worker threads (0: serial)
 *           opt_ret_lowre_sim - optRETURN: TRUE if simulation was forced
 *                               for a lower-entropy <cm> (outside the
 *                               lower-entropy block's domain), else FALSE
 *           opt_ret_relent    - optRETURN: <cm>'s mean match relative entropy
 *                               (cm_IsEntropyModified(), as written)
 *           opt_ret_target    - optRETURN: the default target it was compared to
 *           opt_ret_emod      - optRETURN: TRUE if <cm> is entropy-modified
 *                               (cm_IsEntropyModified(), as written), else
 *                               FALSE; cmbuild uses it to choose <cm>'s
 *                               fastcal E-value predictor too (brief
 *                               26_0823-031)
 *           errbuf            - for error messages
 *
 * Returns:  eslOK on success, errbuf filled on failure.
 */
int
cm_p7_CalibrateDerivedFilterHMMs(CM_t *cm, const CM_P7_CALOPTS *co, int ncpus, int *opt_ret_lowre_sim, double *opt_ret_relent, double *opt_ret_target, int *opt_ret_emod, char *errbuf)
{
  int     status;
  P7_HMM *fhmm = NULL;
  P7_HMM *hhmm = NULL;
  double  fgfmu, fgflambda;
  double  hgfmu, hgflambda;
  int     emod;
  double  relent, target;
  int     gfpred;
  int     lowre_sim = FALSE;
  int     do_sim    = co->do_sim;
  int     gfwdN     = co->gfwdN;
  double  gftailp   = co->gftailp;

  if(opt_ret_lowre_sim != NULL) *opt_ret_lowre_sim = FALSE;

  if(cm->fp7 != NULL) { p7_hmm_Destroy(cm->fp7); cm->fp7 = NULL; }
  if(cm->hp7 != NULL) { p7_hmm_Destroy(cm->hp7); cm->hp7 = NULL; }
  cm->flags &= ~(CMH_FP7 | CMH_FP7_DERIVED);
  esl_vec_FSet(cm->fp7_evparam, CM_p7_NEVPARAM, CM_p7_EVPARAM_UNSET);
  esl_vec_FSet(cm->hp7_evparam, CM_p7_NEVPARAM, CM_p7_EVPARAM_UNSET);

  if((status = cm_p7_DeriveFilterHMMsAsWritten(cm, co->etarget_rule, &fhmm, &hhmm, &emod, &relent, &target, errbuf)) != eslOK) return status;
  gfpred = cm_p7_UseP7mlPredictor(cm, TRUE, emod);

  /* a lower-entropy CM: the lower-entropy block in its domain (brief
   * 26_0824-102), else simulate, don't predict (brief 26_0824-099) */
  if(! do_sim && gfpred == CM_P7_GFPRED_P7MLEMOD && relent < target) {
    double fmean_H = mean_relentropy_bits(fhmm);
    double cshare  = 0.;
    double tMM;
    int    in_domain = FALSE;
    if(fmean_H >= GFCALIB_LOWRE_MIN_MEANH) {
      if(fhmm->M <= GFCALIB_LOWRE_MAX_CLEN) in_domain = TRUE;
      else { /* above the training clens only with a low composition share (brief 26_0824-106) */
        lowre_lambda_features(fhmm, fmean_H, &cshare, &tMM);
        if(cshare < GFCALIB_LOWRE_MAX_CSHARE) in_domain = TRUE;
      }
    }
    if(in_domain) {
      gfpred = CM_P7_GFPRED_P7MLLOWRE;
    }
    else {
      lowre_sim = TRUE;
      do_sim    = TRUE;
      gfwdN     = co->sim_gfwdN;
      gftailp   = co->sim_gftailp;
    }
  }

  /* calibrate the filter HMM, then the HMM-only HMM the same way (as
   * the prototype measured in brief 26_0821-143) */
  if((status = cm_p7_Calibrate(fhmm, errbuf,
                               co->lmsvL, co->lvitL, co->lfwdL, co->gfwdL, /* length of sequences to search for local (lL) and glocal (gL) modes */
                               co->lmsvN, co->lvitN, co->lfwdN, gfwdN,     /* number of seqs to search for each alg */
                               co->lftailp,                                /* fraction of tail mass to fit for local Fwd */
                               gftailp,                                    /* fraction of tail mass to fit for glocal Fwd */
                               co->seed,                                   /* RNG seed for calibration */
                               ncpus,
                               gfpred,                                     /* the filter is the ML HMM: --p7ml lambda/tau coefficients, by weighting (briefs 26_0824-085/26_0824-096/26_0824-102) */
                               do_sim,                                     /* simulate, don't predict, glocal Fwd stats? (briefs 26_0824-087/26_0824-099) */
                               &fgfmu, &fgflambda))
     != eslOK) { ESL_XFAIL(status, errbuf, "Error calibrating the filter p7 HMM"); }
  if(hhmm != NULL) {
    if((status = cm_p7_calibrate_scaled(hhmm, errbuf,
                                 co->lmsvL, co->lvitL, co->lfwdL, co->gfwdL,
                                 co->lmsvN, co->lvitN, co->lfwdN, gfwdN,
                                 co->lftailp, gftailp,
                                 co->seed,
                                 ncpus,
                                 cm_p7_HMMOnlyPredictor(cm),               /* h3pri lambda/tau coefficients if the CM has base pairs (brief 26_0824-093) */
                                 do_sim,
                                 do_sim ? 1.0 : h3pri_c1_lambda_scale(fhmm, gfpred, fgflambda), /* entropy-modified: the filter block's correction (brief 26_0824-110) */
                                 &hgfmu, &hgflambda))
       != eslOK) { ESL_XFAIL(status, errbuf, "Error calibrating the HMM-only p7 HMM"); }
  }

  if((status = cm_SetFilterHMM(cm, fhmm, fgfmu, fgflambda)) != eslOK) ESL_XFAIL(status, errbuf, "Unable to set the HMM filter for the CM");
  fhmm = NULL;
  cm->flags |= CMH_FP7_DERIVED;
  if(hhmm != NULL) {
    if((status = cm_SetHMMOnlyHMM(cm, hhmm, hgfmu, hgflambda)) != eslOK) ESL_XFAIL(status, errbuf, "Unable to set the HMM-only HMM for the CM");
    hhmm = NULL;
  }
  if(opt_ret_lowre_sim != NULL) *opt_ret_lowre_sim = lowre_sim;
  if(opt_ret_relent    != NULL) *opt_ret_relent    = relent;
  if(opt_ret_target    != NULL) *opt_ret_target    = target;
  if(opt_ret_emod      != NULL) *opt_ret_emod      = emod;
  return eslOK;

 ERROR:
  if(fhmm != NULL) p7_hmm_Destroy(fhmm);
  if(hhmm != NULL) p7_hmm_Destroy(hhmm);
  return status;
}

/* Function: cm_p7_UseHMMOnlyFilter()
 * Incept:   EPN, Fri Oct 30 2026 (w/Claude)
 *
 * Purpose:  Make the HMM-only search HMM the active filter HMM of
 *           <cm>, for a model that cmsearch will search in HMM-only
 *           mode: if cm->hp7 is set, swap it (and its E-value
 *           parameters) into cm->fp7, so that every user of cm->fp7
 *           sees it. Does nothing if cm->hp7 is NULL (HMM-only search
 *           then uses the filter HMM itself), or if it was already
 *           called for <cm>.
 *
 * Returns:  TRUE if the HMM-only HMM is now cm->fp7 and differs from
 *           the filter HMM, FALSE otherwise.
 */
int
cm_p7_UseHMMOnlyFilter(CM_t *cm)
{
  P7_HMM *tmp;
  float   ev[CM_p7_NEVPARAM];

  if(cm->hp7 == NULL)   return FALSE;
  if(cm->hp7_is_active) return TRUE;
  tmp     = cm->fp7;
  cm->fp7 = cm->hp7;
  cm->hp7 = tmp;
  esl_vec_FCopy(cm->fp7_evparam, CM_p7_NEVPARAM, ev);
  esl_vec_FCopy(cm->hp7_evparam, CM_p7_NEVPARAM, cm->fp7_evparam);
  esl_vec_FCopy(ev,              CM_p7_NEVPARAM, cm->hp7_evparam);
  cm->hp7_is_active = TRUE;
  return TRUE;
}

/* Function: dump_p7()
 * Incept:   EPN, Fri Sep 24 14:22:49 2010
 * 
 * Purpose:  Dump parameters of a p7 HMM to a file.
 * 
 * Args:     hmm       - the p7 HMM
 *           fp        - the file to print to
 *           
 * Return:   eslOK   on success
 *
 * Throws:   eslEINCOMPAT on contract violation
 *           eslEMEM on memory error
 */
int
dump_p7(P7_HMM *hmm, FILE *fp)
{
  return p7_hmmfile_WriteASCII(fp, -1, hmm);
}


/* Function: cm_p7_hmm_Sizeof()
 * Incept:   EPN, Wed Jan 18 10:10:10 2012
 * 
 * Purpose:  Calculate and return size of a P7_HMM
 *           in Mb.
 * 
 * Args:     hmm       - the p7 HMM
 *           
 * Return:   size of hmm in Mb
 */
float
cm_p7_hmm_Sizeof(P7_HMM *hmm)
{
  float bytes = 0.;

  bytes = sizeof(P7_HMM);

  if(hmm->M > 0 && hmm->abc != NULL) 
  /* following from p7_hmm_CreateBody() */
  bytes += sizeof(float *) * (hmm->M+1); /* t */
  bytes += sizeof(float *) * (hmm->M+1); /* mat */
  bytes += sizeof(float *) * (hmm->M+1); /* ins */

  bytes += sizeof(float) * p7H_NTRANSITIONS*(hmm->M+1); /* t */
  bytes += sizeof(float *) * hmm->abc->K * (hmm->M+1); /* mat */
  bytes += sizeof(float *) * hmm->abc->K * (hmm->M+1); /* ins */

  if(hmm->rf        != NULL) bytes += sizeof(char) * (hmm->M+2); 
  if(hmm->consensus != NULL) bytes += sizeof(char) * (hmm->M+2); 
  if(hmm->cs        != NULL) bytes += sizeof(char) * (hmm->M+2); 
  if(hmm->ca        != NULL) bytes += sizeof(char) * (hmm->M+2); 
  if(hmm->map       != NULL) bytes += sizeof(int)  * (hmm->M+1); 

  return bytes / 1000000.;
}

/* Function:  cm_p7_hmm_SetConsensus()
 * Incept:    EPN, Wed May  9 14:13:37 2012 
 * Synopsis:  Set the consensus residue line of the HMM.
 *
 * Purpose:   Sets the consensus annotation line of the model <hmm>.
 *            
 *            Based on p7_hmm_SetConsensus() which is flexible to
 *            setting the consensus as a single sequence or a
 *            consensus from a multiple sequence alignment.  Here,
 *            only the latter case is handled, i.e. but in the future,
 *            we should relax this to allow for single sequence
 *            models.
 *
 *            This function only exists because p7_hmm_SetConsensus()
 *            uses a threshold probability of 0.9 for setting
 *            a consensus residue as uppercase, while we want 
 *            to be able to use 0.5 since that's what we use with
 *            single stranded CM positions. (Actually we use 1.0 
 *            bits, which equates to a 0.5 probability for a default
 *            null1 model (so using 0.5 will be wrong for non-standard
 *            null models...)).
 *
 *            The most likely (highest emission probability) residue
 *            is the consensus at each position.  If the emission
 *            probability is $\geq$ certain threshold (0.5), the
 *            residue is upper cased.
 *            
 * Args:      hmm - model with valid probability parameters mat[1..M][x]
 *           
 * Returns:   <eslOK> on success. The <p7H_CONS> flag on the <hmm> is raised
 *            if it wasn't already. The <hmm->consensus> line is set.
 *
 * Throws:    <eslEMEM> on allocation error. The <p7H_CONS> is dropped, even
 *            if it was up to begin with, and the <hmm->consensus> is <NULL>,
 *            even if we had one to begin with.
 *
 */
int
cm_p7_hmm_SetConsensus(P7_HMM *hmm)
{
  int   k, x;
  float mthresh = 0.5;
  int   status;
  
  /* allocation, if needed */
  if (! hmm->consensus) ESL_ALLOC(hmm->consensus, sizeof(char) * (hmm->M+2));

  /* set our arbitrary threshold for upper/lower casing */

  hmm->consensus[0] = ' ';
  for (k = 1; k <= hmm->M; k++) 
    {
      x = esl_vec_FArgMax(hmm->mat[k], hmm->abc->K);
      hmm->consensus[k] = ((hmm->mat[k][x] >= mthresh) ? toupper(hmm->abc->sym[x]) : tolower(hmm->abc->sym[x]));
    }
  hmm->consensus[hmm->M+1] = '\0';
  hmm->flags  |= p7H_CONS;	
  return eslOK;

 ERROR:
  if (hmm->consensus) free(hmm->consensus);
  hmm->consensus = NULL;
  hmm->flags    &= (~p7H_CONS);	
  return status;
}

/*****************************************************************
 * Unit tests and test driver.
 *****************************************************************/
#ifdef CM_P7_MODELMAKER_TESTDRIVE
/*
  gcc -o cm_p7_modelmaker_utest -std=gnu99 -g -O2 -I. -L. -I../hmmer/src -L../hmmer/src -I../easel -L../easel -DCM_P7_MODELMAKER_TESTDRIVE cm_p7_modelmaker.c -linfernal -lhmmer -leasel -lm
  ./cm_p7_modelmaker_utest
*/
#include "esl_dirichlet.h"
#include "esl_getopts.h"
#include "esl_mixdchlet.h"

/* utest_FitExpTail()
 * Incept:    EPN, Fri Oct  2 2026 (w/Claude)
 *
 * cm_p7_FitExpTail() (cmbuild --Esim, brief 26_0824-087) must recover a
 * known tail from a sample whose body is NOT exponential: p0*N of the
 * <N> scores are <tmu> plus an Exponential(<tlambda>) draw, and the rest
 * are uniform on [<tmu>-20, <tmu>). The survival function above <tmu> is
 * p0 * exp(-tlambda (x - tmu)), i.e. an exponential with
 * lambda = tlambda and mu = tmu + log(p0)/tlambda. (The tail count is
 * fixed rather than binomial so that the top p0 fraction is exactly the
 * tail draws, and the test measures only the estimator's own error.)
 * Fitting the top p0 fraction should recover both. With the cmbuild
 * defaults (N=5000, p0=0.05; k=250) lambda's relative standard error is
 * about 1/sqrt(250) = 6% per sample, and its sampling distribution is
 * right-skewed, so each sample gets a loose bound (40%, ~6 s.e.) and the
 * mean over all <nrep> samples a tighter one (7%; ~4 s.e. at nrep=20,
 * allowing for the plain MLE's k/(k-2) = +0.8% bias).
 *
 * Also checks that a float tail fraction (0.05f, as an option value can
 * arrive) gives the same k, and so the same fit, as the double 0.05.
 */
static void
utest_FitExpTail(ESL_RANDOMNESS *r, int N, int nrep)
{
  char    msg[] = "cm_p7_FitExpTail() unit test failed";
  double  p0      = 0.05;
  double  tmu     = 10.0;
  double  tlambda = 0.693;
  double  true_mu = tmu + log(p0) / tlambda;
  double *xv      = NULL;
  double  mu, lambda, mu_f, lambda_f;
  double  lambda_sum = 0.;
  double  mu_sum     = 0.;
  int     ntail;
  int     rep, i;
  int     status;

  ESL_ALLOC(xv, sizeof(double) * N);
  ntail = (int) (p0 * N + 0.5);
  for (rep = 0; rep < nrep; rep++) {
    for (i = 0; i < N; i++)
      xv[i] = (i < ntail) ? esl_exp_Sample(r, tmu, tlambda) : tmu - 20. * esl_random(r);
    esl_vec_DSortDecreasing(xv, N);

    if (cm_p7_FitExpTail(xv, N, p0, &mu, &lambda) != eslOK)                 esl_fatal(msg);
    if (fabs(lambda - tlambda) / tlambda > 0.40)                             esl_fatal("%s: rep %d lambda %g, expected %g", msg, rep, lambda, tlambda);
    if (fabs(mu - true_mu) * tlambda > 1.5)                                  esl_fatal("%s: rep %d mu %g, expected %g",     msg, rep, mu, true_mu);
    lambda_sum += lambda;
    mu_sum     += mu;

    if (cm_p7_FitExpTail(xv, N, (float) p0, &mu_f, &lambda_f) != eslOK)     esl_fatal(msg);
    if (mu_f != mu || lambda_f != lambda)                                    esl_fatal("%s: float vs double tail fraction differ", msg);
  }
  if (fabs(lambda_sum / nrep - tlambda) / tlambda > 0.07) esl_fatal("%s: mean lambda %g, expected %g", msg, lambda_sum / nrep, tlambda);
  if (fabs(mu_sum     / nrep - true_mu) * tlambda > 0.30) esl_fatal("%s: mean mu %g, expected %g",     msg, mu_sum     / nrep, true_mu);

  /* contract: too few scores, bad fraction, and a tail with no spread are errors */
  xv[0] = xv[1] = xv[2] = 1.0;
  if (cm_p7_FitExpTail(xv, 1, 0.05, &mu, &lambda) != eslEINVAL) esl_fatal("%s: N=1 not rejected",            msg);
  if (cm_p7_FitExpTail(xv, N, 0.,   &mu, &lambda) != eslEINVAL) esl_fatal("%s: tailp=0 not rejected",        msg);
  if (cm_p7_FitExpTail(xv, 3, 1.0,  &mu, &lambda) != eslEINVAL) esl_fatal("%s: flat tail not rejected",      msg);

  free(xv);
  return;

 ERROR:
  esl_fatal("%s: allocation failed", msg);
}

/* utest_HMMOnlyTransform()
 * Incept:    EPN, Fri Oct 30 2026 (w/Claude)
 *
 * The HMM-only transform CM_HP7_H3PRI backs the CM's transition prior
 * out of the ML p7 HMM's transitions, then re-estimates them under
 * HMMER's DNA prior (cm_p7_HMMOnlyTransform(), brief 26_0821-165).
 *
 * 1. Prior_HMMOnlyAlpha() maps the default prior to the constants that
 *    a CM file without an HP7A line uses, to their 6 printed decimals;
 *    and a mixture MATL->MATL transition prior is refused.
 * 2. Exactness. Make an HMM whose transitions are exactly the posterior
 *    mean, under a non-default Dirichlet <alpha>, of known counts: per
 *    set, N * p_true, with N the transform's own count total for that
 *    set (eff_nseq times the HMM's occupancy of the set's state, which
 *    depends on the transitions, so iterate to a fixed point). With
 *    <alpha> backed out, the transform must give the HMMER posterior
 *    mean of the known counts; with the default alphas, it must not.
 *    Compared at k = 0..M-1 (k = M gets HMMER's edge conventions).
 */
static void
utest_HMMOnlyTransform(ESL_RANDOMNESS *r, ESL_ALPHABET *abc, int M)
{
  char     msg[]  = "cm_p7_HMMOnlyTransform() unit test failed";
  double   alpha[CM_HP7_NALPHA] = { 1.2, 0.3, 0.2, 0.9, 1.5, 0.4, 0.6 }; /* MM MI MD IM II DM DD */
  double   dflt[CM_HP7_NALPHA], palpha[CM_HP7_NALPHA];
  int      soff[3] = { p7H_MM, p7H_IM, p7H_DM };  /* first transition of each set */
  int      sn[3]   = { 3, 2, 2 };
  int      aoff[3] = { 0, 3, 5 };                 /* first alpha of each set */
  const double *hpa[3] = { hp7_atm, hp7_ati, hp7_atd };
  Prior_t *pri    = NULL;
  P7_HMM  *hmm    = NULL;
  P7_HMM  *h      = NULL;
  float   *mocc   = NULL;
  float   *iocc   = NULL;
  double **ptrue  = NULL;
  double   neff   = 10.;
  char     errbuf[eslERRBUFSIZE];
  double   N, A, c[3], maxd, maxchange;
  float    t[3];
  float    exp_t[3];
  int      k, x, set, iter;
  int      status;

  /* 1. */
  pri = Prior_Default();
  cm_p7_DefaultHMMOnlyAlpha(dflt);
  if (! Prior_HMMOnlyAlpha(pri, palpha)) esl_fatal("%s: default prior's MATL transitions not single Dirichlets", msg);
  for (x = 0; x < CM_HP7_NALPHA; x++)
    if (fabs(palpha[x] - dflt[x]) > 5e-7) esl_fatal("%s: default prior alpha %d is %g, constant is %g", msg, x, palpha[x], dflt[x]);
  esl_mixdchlet_Destroy(pri->t[pri->tsetmap[MATL_D][MATL_nd]]);
  pri->t[pri->tsetmap[MATL_D][MATL_nd]] = esl_mixdchlet_Create(2, 3);
  if (Prior_HMMOnlyAlpha(pri, palpha))   esl_fatal("%s: mixture MATL_D->MATL prior not refused", msg);
  Prior_Destroy(pri);

  /* 2. */
  if (p7_hmm_Sample(r, M, abc, &hmm) != eslOK) esl_fatal("%s: p7_hmm_Sample() failed", msg);
  hmm->eff_nseq = neff;
  ESL_ALLOC(mocc,  sizeof(float)    * (M+1));
  ESL_ALLOC(iocc,  sizeof(float)    * (M+1));
  ESL_ALLOC(ptrue, sizeof(double *) * (M+1));
  for (k = 0; k <= M; k++) {
    ESL_ALLOC(ptrue[k], sizeof(double) * p7H_NTRANSITIONS);
    /* true proportions, bounded away from 0 so no back-out clamps */
    for (set = 0; set < 3; set++) {
      esl_dirichlet_DSampleUniform(r, sn[set], ptrue[k] + soff[set]);
      for (x = 0; x < sn[set]; x++) ptrue[k][soff[set]+x] = 0.5 * ptrue[k][soff[set]+x] + 0.5 / sn[set];
    }
  }
  for (iter = 0, maxchange = 1.; iter < 500 && maxchange > 1e-7; iter++) {
    p7_hmm_CalculateOccupancy(hmm, mocc, iocc);
    maxchange = 0.;
    for (k = 0; k < M; k++)
      for (set = 0; set < 3; set++) {
        if (set == 2 && k == 0) continue;
        N = neff * ((set == 0) ? ((k == 0) ? 1.0 : mocc[k]) : (set == 1) ? iocc[k] : 1.0 - mocc[k]);
        for (x = 0, A = 0.; x < sn[set]; x++) A += alpha[aoff[set]+x];
        for (x = 0; x < sn[set]; x++) {
          t[x] = (N * ptrue[k][soff[set]+x] + alpha[aoff[set]+x]) / (N + A);
          maxchange = ESL_MAX(maxchange, fabs(t[x] - hmm->t[k][soff[set]+x]));
          hmm->t[k][soff[set]+x] = t[x];
        }
      }
  }
  if (maxchange > 1e-6) esl_fatal("%s: counts fixed point didn't converge (%g)", msg, maxchange);

  /* with <alpha> backed out: the HMMER posterior mean of the true counts */
  if (cm_p7_HMMOnlyTransform(hmm, CM_HP7_H3PRI, alpha, &h, errbuf) != eslOK) esl_fatal("%s: transform failed: %s", msg, errbuf);
  p7_hmm_CalculateOccupancy(hmm, mocc, iocc);
  maxd = 0.;
  for (k = 0; k < M; k++)
    for (set = 0; set < 3; set++) {
      if (set == 2 && k == 0) continue;
      N = neff * ((set == 0) ? ((k == 0) ? 1.0 : mocc[k]) : (set == 1) ? iocc[k] : 1.0 - mocc[k]);
      for (x = 0; x < sn[set]; x++) c[x] = N * ptrue[k][soff[set]+x];
      hp7_postmean(c, hpa[set], sn[set], exp_t);
      for (x = 0; x < sn[set]; x++) maxd = ESL_MAX(maxd, fabs(exp_t[x] - h->t[k][soff[set]+x]));
    }
  if (maxd > 1e-5) esl_fatal("%s: with the build prior's alphas, transitions differ from the true counts' by %g", msg, maxd);
  p7_hmm_Destroy(h);

  /* with the default alphas (the wrong prior): not exact */
  if (cm_p7_HMMOnlyTransform(hmm, CM_HP7_H3PRI, NULL, &h, errbuf) != eslOK) esl_fatal("%s: transform failed: %s", msg, errbuf);
  maxd = 0.;
  for (k = 0; k < M; k++)
    for (set = 0; set < 3; set++) {
      if (set == 2 && k == 0) continue;
      N = neff * ((set == 0) ? ((k == 0) ? 1.0 : mocc[k]) : (set == 1) ? iocc[k] : 1.0 - mocc[k]);
      for (x = 0; x < sn[set]; x++) c[x] = N * ptrue[k][soff[set]+x];
      hp7_postmean(c, hpa[set], sn[set], exp_t);
      for (x = 0; x < sn[set]; x++) maxd = ESL_MAX(maxd, fabs(exp_t[x] - h->t[k][soff[set]+x]));
    }
  if (maxd < 1e-3) esl_fatal("%s: the default alphas recovered non-default-prior counts (max diff %g)", msg, maxd);
  p7_hmm_Destroy(h);

  for (k = 0; k <= M; k++) free(ptrue[k]);
  free(ptrue); free(mocc); free(iocc);
  p7_hmm_Destroy(hmm);
  return;

 ERROR:
  esl_fatal("%s: allocation failed", msg);
}

static ESL_OPTIONS options[] = {
  /* name           type      default  env  range toggles reqs incomp  help                                       docgroup*/
  { "-h",        eslARG_NONE,   FALSE, NULL, NULL,  NULL,  NULL, NULL, "show brief help and exit",                         0 },
  { "--version", eslARG_NONE,   FALSE, NULL, NULL,  NULL,  NULL, NULL, "show version info and exit",                       0 },
  { "-s",        eslARG_INT,     "42", NULL, NULL,  NULL,  NULL, NULL, "set random number seed to <n>",                    0 },
  { "-N",        eslARG_INT,   "5000", NULL, "n>1", NULL,  NULL, NULL, "number of scores per sample",                      0 },
  { "-R",        eslARG_INT,     "20", NULL, "n>0", NULL,  NULL, NULL, "number of samples to fit",                         0 },
  {  0, 0, 0, 0, 0, 0, 0, 0, 0, 0 },
};
static char usage[]  = "[-options]";
static char banner[] = "test driver for cm_p7_modelmaker.c";

int
main(int argc, char **argv)
{
  ESL_GETOPTS    *go = cm_CreateDefaultApp("cm_p7_modelmaker_utest", options, 0, argc, argv, banner, usage);
  ESL_RANDOMNESS *r  = esl_randomness_CreateFast(esl_opt_GetInteger(go, "-s"));

  ESL_ALPHABET   *abc = esl_alphabet_Create(eslRNA);

  utest_FitExpTail(r, esl_opt_GetInteger(go, "-N"), esl_opt_GetInteger(go, "-R"));
  utest_HMMOnlyTransform(r, abc, 60);

  esl_alphabet_Destroy(abc);

  esl_randomness_Destroy(r);
  esl_getopts_Destroy(go);
  return eslOK;
}
#endif /*CM_P7_MODELMAKER_TESTDRIVE*/
