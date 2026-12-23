/* eweight.c [EPN 11.07.05]
 * based on: HMMER 2.4devl's lsj_eweight.c
 * Most original comments from lsj_eweight.c untouched.
 * 
 * LSJ, Wed Feb  4 15:03:58 CST 2004
 * 
 * entropy targeting:
 * Code for setting effective sequence number (in cmbuild) by
 * achieving a certain target entropy loss, relative to background
 * null distribution.
 */

#include <esl_config.h>
#include <p7_config.h>
#include "config.h"

#include <stdio.h>
#include <string.h>
#include <math.h>

#include "easel.h"
#include "esl_rootfinder.h"
#include "esl_vectorops.h"

#include "hmmer.h"

#include "infernal.h"

struct ew_param_s {
  CM_t      *cm;		/* ptr to the original count-based CM, cm->t and cm->e be changed, but we have a copy of the original data in t_orig and e_orig */
  const Prior_t *pri;		/* Dirichlet prior used to parameterize from counts */
  float           **t_orig;     /* copy of initial (when this object was created) CM transitions in counts form */
  float           **e_orig;     /* copy of initial (when this object was created) CM emissions   in counts form */
  float           *begin_orig;  /* copy of initial (when this object was created) CM begin transitions in counts form */
  float           *end_orig;    /* copy of initial (when this object was created) CM end transitions in counts form */
  double           etarget;	/* information content target, in bits */
};


/* Evaluate fx = cm rel entropy - etarget, which we want to be = 0,
 * for effective sequence number <Neff>.
 */
static int
cm_eweight_target_f(double Neff, void *params, double *ret_fx)
{
  struct ew_param_s *p = (struct ew_param_s *) params;
  int v, i;

  /* copy parameters from to p->*_orig to CM arrays */
  for (v = 0; v < p->cm->M; v++) {
    for (i = 0; i < MAXCONNECT; i++)                    p->cm->t[v][i] = p->t_orig[v][i];
    for (i = 0; i < p->cm->abc->K * p->cm->abc->K; i++) p->cm->e[v][i] = p->e_orig[v][i];
    p->cm->begin[v] = p->begin_orig[v];
    p->cm->end[v]   = p->end_orig[v];
  }
  cm_Rescale(p->cm, Neff / (double) p->cm->nseq);
  PriorifyCM(p->cm, p->pri);
  *ret_fx = cm_MeanMatchRelativeEntropy(p->cm) - p->etarget; /* only diff with hmm_eweight_target_f */
  return eslOK;
}

/* Evaluate fx = hmm rel entropy - etarget, which we want to be = 0,
 * for effective sequence number <x>. Differs from cm_eweight_target_f
 * in that emissions from MATP_MP pair emitting states are marginalized
 * out, effectively treating the CM like an HMM. This is done with
 * a cm_MeanMatchRelativeEntropyHMM() instead of cm_MeanMatchRelativeEntropy().
 *
 */
static int
hmm_eweight_target_f(double Neff, void *params, double *ret_fx)
{
  struct ew_param_s *p = (struct ew_param_s *) params;
  int v, i;
  /*printf("hmm_eweight_target_f() Neff: %f\n", Neff); */

  /* copy parameters from CM to p->*_orig arrays */
  for (v = 0; v < p->cm->M; v++) {
    for (i = 0; i < MAXCONNECT; i++)                    p->cm->t[v][i] = p->t_orig[v][i];
    for (i = 0; i < p->cm->abc->K * p->cm->abc->K; i++) p->cm->e[v][i] = p->e_orig[v][i];
    p->cm->begin[v] = p->begin_orig[v];
    p->cm->end[v]   = p->end_orig[v];
  }
  cm_Rescale(p->cm, Neff / (double) p->cm->nseq);
  PriorifyCM(p->cm, p->pri);
  *ret_fx = cm_MeanMatchRelativeEntropyHMM(p->cm) - p->etarget; /* only diff with cm_eweight_target_f */
  return eslOK;
}

/* Function:  cm_EntropyWeight()
 * Incept:    EPN, Mon Jan  7 07:19:46 2008
 *            based on HMMER3's p7_EntropyWeight() 
 *            SRE, Fri May  4 15:32:59 2007 [Janelia]
 *
 * Purpose:   Use the "entropy weighting" algorithm to determine
 *            what effective sequence number we should use, and 
 *            return it in <ret_Neff>. 
 *            
 *            Caller provides a count-based <cm>, and the
 *            Dirichlet prior <pri> that's to be used to parameterize
 *            models; neither of these will be modified. 
 *            Caller also provides the relative entropy
 *            target in bits in <etarget>. 
 *            
 *            <ret_Neff> will range from min_Neff to the true number of
 *            sequences counted into the model, <hmm->nseq>.
 *
 *            If <pretend_cm_is_hmm> is TRUE the CM's MATP_MP pair
 *            emissions are marginalized, treating pair emitting states
 *            effectively as a pair of singlet emitting states. 
 *            
 *            Minimum allowed Neff is <min_Neff>. Maximum allowed Neff
 *            is <max_Neff> (new as of v1.1.3, controllable via
 *            cmbuild cmdline option --emaxseq).)
 *
 * Returns:   <eslOK> on success. 
 *
 * Throws:    <eslEMEM> on allocation failure.
 */
int
cm_EntropyWeight(CM_t *cm, const Prior_t *pri, double etarget, double min_Neff, double max_Neff, int pretend_cm_is_hmm, double *ret_hmm_re, double *ret_Neff)
{
  int status;
  ESL_ROOTFINDER *R = NULL;
  struct ew_param_s p;
  double Neff;
  double fx;
  double xl;                    /* left end of the bisection interval */
  double hmm_re;
  int v, i;

  /* Store parameters in the structure we'll pass to the rootfinder
   */
  p.cm = cm;
  /* copy parameters of the CM that will be changed by cm_Rescale() */
  ESL_ALLOC(p.t_orig,     (cm->M) * sizeof(float *));
  ESL_ALLOC(p.e_orig,     (cm->M) * sizeof(float *));
  ESL_ALLOC(p.begin_orig, (cm->M) * sizeof(float));
  ESL_ALLOC(p.end_orig,   (cm->M) * sizeof(float));

  p.t_orig[0]   = NULL;
  p.e_orig[0]   = NULL;
  ESL_ALLOC(p.t_orig[0], MAXCONNECT * cm->M * sizeof(float));
  ESL_ALLOC(p.e_orig[0], cm->abc->K * cm->abc->K * cm->M * sizeof(float));
  for (v = 0; v < cm->M; v++) {
    p.t_orig[v]    = p.t_orig[0]    + v * MAXCONNECT;
    p.e_orig[v]    = p.e_orig[0]    + v * (cm->abc->K * cm->abc->K);
  }
  for (v = 0; v < p.cm->M; v++) {
    for (i = 0; i < MAXCONNECT; i++)              p.t_orig[v][i] = cm->t[v][i];
    for (i = 0; i < cm->abc->K * cm->abc->K; i++) p.e_orig[v][i] = cm->e[v][i];
    p.begin_orig[v] = cm->begin[v];
    p.end_orig[v]   = cm->end[v];
  }
  p.pri = pri;
  p.etarget = etarget;

  /* First, check if min_Neff gives a rel entropy >= e.target, if so
   * set Neff to min_Neff.  In this case its impossible to get a Neff
   * < min_Neff such that a relent == etarget, so we use min_Neff;
   */
  Neff = min_Neff;
  if(pretend_cm_is_hmm) { if ((status = hmm_eweight_target_f(Neff, &p, &fx)) != eslOK)    goto ERROR; } 
  else                  { if ((status = cm_eweight_target_f(Neff, &p, &fx)) != eslOK)     goto ERROR; } 

  if(fx < 0.) { /* an Neff > min_Neff that gives a rel entropy of p.etarget is achievable, find it */

    /* check if max_Neff gives a rel_entropy < e.target, if so set
     * Neff to max_Neff.  In this case its impossible to get a Neff >
     * max_Neff such that relent == etarget, so we use max_Neff;
     * (max_Neff is typically cm->nseq (for cmbuild, this it's 
     * cm->nseq unless --emaxseq is used on cmdline). Using
     * max_Neff in this way is new in v1.1.3, in versions 1.1.2
     * and earlier max_Neff was fixed at cm->nseq.
     */
    Neff = max_Neff;
    if(pretend_cm_is_hmm) { if ((status = hmm_eweight_target_f(Neff, &p, &fx)) != eslOK)    goto ERROR; } 
    else                  { if ((status = cm_eweight_target_f(Neff, &p, &fx)) != eslOK)     goto ERROR; } 
    
    if (fx > 0.) { 
      /* Bisect over [0, max_Neff], unless that interval does not
       * bracket a root; then bisect over [min_Neff, max_Neff], which
       * always does (f(min_Neff) < 0 < f(max_Neff) from the checks
       * above). Relative entropy is not monotonic in Neff near 0:
       * with the default Dirichlet mixture priors, the base pair
       * relative entropy of the prior alone (Neff = 0) can exceed
       * that at small Neff > 0. So a low target (e.g. --ere 0.38 on
       * a model with many base pairs) can give f(0) >= 0 while
       * f(min_Neff) < 0, and bisecting over [0, max_Neff] failed
       * with "xl,xr do not bracket a root" (brief 26_0821-150).
       */
      if(pretend_cm_is_hmm) { if ((status = hmm_eweight_target_f(0., &p, &fx)) != eslOK)    goto ERROR; }
      else                  { if ((status = cm_eweight_target_f(0., &p, &fx)) != eslOK)     goto ERROR; }
      xl = (fx < 0.) ? 0. : min_Neff;

      if(pretend_cm_is_hmm) { if ((R = esl_rootfinder_Create(hmm_eweight_target_f, &p))    == NULL) {status = eslEMEM; goto ERROR;} }
      else                  { if ((R = esl_rootfinder_Create(cm_eweight_target_f, &p))     == NULL) {status = eslEMEM; goto ERROR;} }
      esl_rootfinder_SetAbsoluteTolerance(R, 0.01); /* getting Neff to ~2 sig digits is fine */
      if ((status = esl_root_Bisection(R, xl, max_Neff, &Neff)) != eslOK) goto ERROR;
      
      esl_rootfinder_Destroy(R);
    }
  }
  /* we've found Neff, determine the relative entropy of the CM if we marginalize the MP pair emissions,
   * this is (ALMOST) the relative entropy of the CP9 HMM we'll eventually construct from it,
   * (it's only ALMOST b/c the CP9 will have marginalized emissions from the MATP_MP PLUS the MATP_ML
   * state weighted by the expected number of times each state is visited). 
   */
  hmm_re = cm_MeanMatchRelativeEntropyHMM(p.cm);

  /* reset CM params to their original values */
  for (v = 0; v < cm->M; v++) {
    for (i = 0; i < MAXCONNECT; i++)              cm->t[v][i] = p.t_orig[v][i];
    for (i = 0; i < cm->abc->K * cm->abc->K; i++) cm->e[v][i] = p.e_orig[v][i];
    cm->begin[v] = p.begin_orig[v];
    cm->end[v]   = p.end_orig[v];
  }
  /* free params p */
  free(p.t_orig[0]);
  free(p.t_orig);
  free(p.e_orig[0]);
  free(p.e_orig);
  free(p.begin_orig);
  free(p.end_orig);

  *ret_hmm_re = hmm_re;
  *ret_Neff = Neff;
  return eslOK;

 ERROR:
  if (R    != NULL)   esl_rootfinder_Destroy(R);
  *ret_Neff = (double) cm->nseq;
  return status;
}

/* Function:  cm_TargetRelEntropy()
 * Incept:    EPN, Mon Nov 23 2026 (w/Claude)
 *
 * Purpose:   Return the mean match relative entropy target (bits per
 *            consensus position) that cmbuild's entropy weighting
 *            aims for: <re_min>, or a length-dependent minimum for a
 *            model of consensus length <clen> if that is larger. The
 *            length-dependent minimum is HMMER3's (hmmer/src/
 *            p7_builder.c as of svn rev 3986 (04.16.12); xref J5/36)
 *            with sigma <esigma> (cmbuild --esigma, default
 *            DEFAULT_ESIGMA). Moved here from cmbuild's
 *            set_target_relent() so that cm_DefaultTargetRelEntropy()
 *            shares it (brief 26_0824-096).
 *
 * Args:      clen   - consensus length (2*MATP + MATL + MATR)
 *            re_min - target if the length minimum is smaller
 *            esigma - sigma of the length minimum
 *
 * Returns:   the target, in bits.
 */
double
cm_TargetRelEntropy(int clen, double re_min, double esigma)
{
  double etarget = (esigma - eslCONST_LOG2R * log( 2.0 / ((double) clen * (double) (clen+1)))) / (double) clen;
  return ESL_MAX(etarget, re_min);
}

/* Function:  cm_DefaultTargetRelEntropy()
 * Incept:    EPN, Mon Nov 23 2026 (w/Claude)
 *
 * Purpose:   Return the relative entropy target that default entropy
 *            weighting (cmbuild with no --ere, --enone, --eset or
 *            --esigma) aims for, for an RNA model of consensus length
 *            <clen> with <nbps> base pairs, under rule <rule>:
 *
 *            CM_ETARGET_RULE_CUR:  this version's: DEFAULT_ETARGET
 *               (0.59 bits) or the length minimum, with or without
 *               base pairs (brief 26_0821-182).
 *            CM_ETARGET_RULE_V1P1: Infernal 1.1.x's: the same, except
 *               V1P1_ETARGET_NOBP (0.38 bits) instead of 0.59 for a
 *               model with no base pairs.
 *            CM_ETARGET_RULE_V1P0: Infernal 1.0-1.0.2's (cmbuild
 *               --v1p0): a different length-dependent target, at
 *               least DEFAULT_ETARGET.
 *
 * Args:      clen - consensus length (2*MATP + MATL + MATR)
 *            nbps - number of base pairs (MATP nodes)
 *            rule - CM_ETARGET_RULE_*
 *
 * Returns:   the target, in bits.
 */
double
cm_DefaultTargetRelEntropy(int clen, int nbps, int rule)
{
  double etarget;

  switch (rule) {
  case CM_ETARGET_RULE_V1P1:
    return cm_TargetRelEntropy(clen, (nbps > 0) ? DEFAULT_ETARGET : V1P1_ETARGET_NOBP, DEFAULT_ESIGMA);
  case CM_ETARGET_RULE_V1P0:
    /* HMMER3's default as of Tue Jul 10 2007, with eX = 6.0 (formerly cmbuild's version_1p0_default_target_relent()) */
    etarget = 6.* (6.0 + log(((double) clen * (double) (clen+1)) / 2.) / log(2.)) / (double)(2*clen + 4);
    return ESL_MAX(etarget, DEFAULT_ETARGET);
  default:
    return cm_TargetRelEntropy(clen, DEFAULT_ETARGET, DEFAULT_ESIGMA);
  }
}

/* Function:  cm_IsEntropyModified()
 * Incept:    EPN, Mon Nov 23 2026 (w/Claude)
 *
 * Purpose:   Decide from <cm> alone (no alignment) whether its
 *            effective sequence number differs from the one default
 *            entropy weighting would have given it ("entropy-
 *            modified", e.g. by --enone, --eset, --ere or --eforce),
 *            or not ("default-like"), so that cmbuild and cmconvert's
 *            conversion make the same decision for the same model
 *            (brief 26_0824-096).
 *
 *            cm_EntropyWeight() leaves a default build in one of
 *            three states, and <cm> is default-like iff it is in one
 *            of them, with mean match relative entropy <re>
 *            (cm_MeanMatchRelativeEntropy(), as cm_EntropyWeight()
 *            measures it) and default target <t>
 *            (cm_DefaultTargetRelEntropy() under <rule>):
 *            1. target reached: |re - t| <= CM_EMOD_RELENT_TOL and
 *               eff_nseq <= nseq (+CM_EMOD_EFFN_TOL). Default
 *               weighting never raises eff_nseq above nseq; --eforce
 *               can, at the default target.
 *            2. target missed at the maximum: eff_nseq = nseq
 *               (within CM_EMOD_EFFN_TOL) and re <= t (+tol).
 *            3. target exceeded at the minimum: eff_nseq =
 *               DEFAULT_EMINSEQ and re >= t (-tol).
 *            A build whose options didn't change its eff_nseq (e.g.
 *            --ere below the length minimum, or --enone when default
 *            weighting already ends at nseq) is default-like, as it
 *            should be.
 *
 *            CM_EMOD_RELENT_TOL (0.005 bits) sits between the largest
 *            |re - t| of a default build (0.0031 bits; a CM file
 *            stores probabilities to 3-5 digits and the bisection
 *            stops within 0.01 of the root) and the smallest of a
 *            build with a different eff_nseq (0.0062 bits), measured
 *            on builds of 98 models under 13 weighting settings
 *            (brief 26_0824-096).
 *
 * Args:      cm             - the CM (parameterized)
 *            rule           - CM_ETARGET_RULE_* of the cmbuild that built <cm>
 *            opt_ret_relent - optRETURN: <cm>'s mean match relative entropy
 *            opt_ret_target - optRETURN: the default target
 *
 * Returns:   TRUE if <cm> is entropy-modified, FALSE if default-like.
 */
int
cm_IsEntropyModified(const CM_t *cm, int rule, double *opt_ret_relent, double *opt_ret_target)
{
  int    nd;
  int    nbps = 0;
  double re   = cm_MeanMatchRelativeEntropy(cm);
  double effn = (double) cm->eff_nseq;
  double nseq = (double) cm->nseq;
  double t;
  int    default_like;

  for (nd = 0; nd < cm->nodes; nd++) if (cm->ndtype[nd] == MATP_nd) nbps++;
  t = cm_DefaultTargetRelEntropy(cm->clen, nbps, rule);

  default_like = ((fabs(re - t) <= CM_EMOD_RELENT_TOL && effn <= nseq + CM_EMOD_EFFN_TOL) ||   /* 1. target reached       */
                  (fabs(effn - nseq) <= CM_EMOD_EFFN_TOL && re <= t + CM_EMOD_RELENT_TOL)  ||   /* 2. missed at eff_nseq = nseq */
                  (fabs(effn - DEFAULT_EMINSEQ) <= 1e-6 && re >= t - CM_EMOD_RELENT_TOL)) ? TRUE : FALSE; /* 3. exceeded at the minimum */

  if (opt_ret_relent != NULL) *opt_ret_relent = re;
  if (opt_ret_target != NULL) *opt_ret_target = t;
  return default_like ? FALSE : TRUE;
}

/* Function:  cm_Rescale() 
 *            
 * Incept:    EPN 11.07.05
 * based on:  HMMER's plan7.c's Plan7Rescale() (Steve Johnson)
 *
 * Purpose:   Scale a counts-based CM by some factor, for
 *            adjusting counts to a new effective sequence number.
 *
 * Args:      cm         - counts based CM.
 *            scale      - scaling factor (e.g. eff_nseq/nseq); 1.0= no scaling.
 *
 * Returns:   (void)
 */
void 
cm_Rescale(CM_t *cm, float scale)
{
  int v;

  for (v = 0; v < cm->M; v++)
    {
      /* Scale transition counts vector if not a BIF or E state */
      if (cm->sttype[v] != B_st && cm->sttype[v] != E_st)
	{
	  /* Number of transitions is cm->cnum[v] */
	  esl_vec_FScale(cm->t[v], cm->cnum[v], scale);
	}
      /* Scale emission counts vectors */
      if (cm->sttype[v] == MP_st)
	{       /* Consensus base pairs */
	  esl_vec_FScale(cm->e[v], (cm->abc->K*cm->abc->K), scale);
	}
      else if ((cm->sttype[v] == ML_st) ||
	       (cm->sttype[v] == MR_st) ||
	       (cm->sttype[v] == IL_st) ||
	       (cm->sttype[v] == IR_st))
	{      /* singlets (some consensus, some not)*/
	  esl_vec_FScale(cm->e[v], cm->abc->K, scale);
	}
    }/* end loop over states v */

  /* begin, end transitions; only valid [0..M-1] */
  esl_vec_FScale(cm->begin, cm->M, scale);
  esl_vec_FScale(cm->end,   cm->M, scale);
  
  return;
}

/* Function:  cp9_Rescale() 
 *            EPN based on Steve Johnsons plan 7 version
 *
 * Purpose:   Scale a counts-based HMM by some factor, for
 *            adjusting counts to a new effective sequence number.
 *
 * Args:      hmm        - counts based HMM.
 *            scale      - scaling factor (e.g. eff_nseq/nseq); 1.0= no scaling.
 *
 * Returns:   (void)
 */
void 
cp9_Rescale(CP9_t *hmm, float scale)
{
  int k;

  /* emissions and transitions in the main model.
   * Note that match states are 1..M, insert states are 0..M,
   * and deletes are 0..M-1
   */
  for(k = 1; k <= hmm->M; k++) 
    esl_vec_FScale(hmm->mat[k], hmm->abc->K, scale);
  for(k = 0; k <=  hmm->M; k++) 
    esl_vec_FScale(hmm->ins[k], hmm->abc->K, scale);
  for(k = 0; k <  hmm->M; k++) 
    esl_vec_FScale(hmm->t[k],   cp9_NTRANS,             scale);

  /* begin, end transitions; only valid [1..M] */
  esl_vec_FScale(hmm->begin+1, hmm->M, scale);
  esl_vec_FScale(hmm->end+1,   hmm->M, scale);
  
  return;
}

/* Function:  cm_MeanMatchInfo()
 * Incept:    SRE, Fri May  4 11:43:56 2007 [Janelia]
 *
 * Purpose:   Calculate the mean information content per match state
 *            emission distribution, in bits:
 *            
 *            \[
 *              \frac{1}{M} \sum_{k=1}^{M}
 *                \left[ 
 *                   - \sum_x p_k(x) \log_2 p_k(x) 
 *                   + \sum_x f(x) \log_2 f(x)
 *                \right] 
 *            \]
 *            
 *            where $p_k(x)$ is emission probability for symbol $x$
 *            from match state $k$, and $f(x)$ is the null model's
 *            background emission probability for $x$.
 *            
 */
double
cm_MeanMatchInfo(const CM_t *cm)
{
  return esl_vec_FEntropy(cm->null, cm->abc->K) - cm_MeanMatchEntropy(cm);
}

/*
 * Function: cm_MeanMatchEntropy
 * Incept:   EPN, Tue May  1 14:06:37 2007
 *           Updated to match Sean's analogous p7_MeanMatchEntropy() in 
 *           HMMER3's hmmstat.c, EPN, Sat Jan  5 14:48:27 2008.
 * 
 * Purpose:   Calculate the mean entropy per match state emission
 *            distribution, in bits:
 *            
 *            \[
 *              \frac{1}{clen} \sum_{v=0}^{M-1} -\sum_x p_v(x) \log_2 p_v(x)
 *            \]
 *       
 *            where $p_v(x)$ is emission probability for symbol $x$
 *            from MATL\_ML, MATR\_MR or MATP\_MP state $v$. For MATP\_MP
 *            states symbols $x$ are base pairs.
 */
double
cm_MeanMatchEntropy(const CM_t *cm)
{
  int    v;
  double H = 0.;

  for (v = 0; v < cm->M; v++)
    {
      if(cm->stid[v] == MATP_MP)
       H += esl_vec_FEntropy(cm->e[v], (cm->abc->K * cm->abc->K));
      else if(cm->stid[v] == MATL_ML || 
	      cm->stid[v] == MATR_MR)
	H += esl_vec_FEntropy(cm->e[v], cm->abc->K);
    }
  H /= (double) cm->clen;
  return H;
}


/* Function:  cm_MatchStateRelEntropy()
 * Incept:    EPN, Fri Apr  4 2026
 *
 * Purpose:   Calculate the relative entropy (KL divergence) in bits for
 *            a single CM match state <v>. For MATP_MP states, uses the
 *            full joint base pair emission distribution (K*K elements)
 *            against the pair null (product of background marginals).
 *            For MATL_ML / MATR_MR states, uses the singlet emission
 *            distribution against the background null.
 *
 * Args:      cm        - the covariance model (parameterized)
 *            v         - state index (must be MATP_MP, MATL_ML, or MATR_MR)
 *            pair_null - pre-computed pair null model [K*K], only used for MATP_MP
 *                        (caller may pass NULL if v is not MATP_MP)
 *
 * Returns:   relative entropy in bits; 0.0 if state type is not a match emitter.
 */
double
cm_MatchStateRelEntropy(const CM_t *cm, int v, const float *pair_null)
{
  if(cm->stid[v] == MATP_MP)
    return esl_vec_FRelEntropy(cm->e[v], pair_null, cm->abc->K * cm->abc->K);
  else if(cm->stid[v] == MATL_ML || cm->stid[v] == MATR_MR)
    return esl_vec_FRelEntropy(cm->e[v], cm->null, cm->abc->K);
  else
    return 0.;
}

/* Function:  cm_MatchStateRelEntropyHMM()
 * Incept:    EPN, Fri Apr  4 2026
 *
 * Purpose:   Calculate the relative entropy (KL divergence) in bits for
 *            a single CM match state <v>, treating it like an HMM: for
 *            MATP_MP states, marginalize the base pair emissions to left
 *            and right singlet distributions, then sum their KL vs null.
 *            For MATL_ML / MATR_MR states, identical to
 *            cm_MatchStateRelEntropy().
 *
 * Args:      cm        - the covariance model (parameterized)
 *            v         - state index (must be MATP_MP, MATL_ML, or MATR_MR)
 *            opt_ret_left_KL  - optRETURN: KL of left marginal (NULL to skip)
 *            opt_ret_right_KL - optRETURN: KL of right marginal (NULL to skip)
 *
 * Returns:   total relative entropy in bits (left + right for pairs);
 *            0.0 if state type is not a match emitter.
 */
double
cm_MatchStateRelEntropyHMM(const CM_t *cm, int v,
			    double *opt_ret_left_KL, double *opt_ret_right_KL)
{
  int   K = cm->abc->K;
  int   i, j;
  float left_e[K];
  float right_e[K];
  double left_KL, right_KL;

  if(cm->stid[v] == MATP_MP) {
    /* left marginal */
    esl_vec_FSet(left_e, K, 0.);
    for(i = 0; i < K; i++)
      for(j = i*K; j < (i+1)*K; j++)
	left_e[i] += cm->e[v][j];
    esl_vec_FNorm(left_e, K);
    left_KL = esl_vec_FRelEntropy(left_e, cm->null, K);

    /* right marginal */
    esl_vec_FSet(right_e, K, 0.);
    for(i = 0; i < K; i++)
      for(j = i; j < K*K; j += K)
	right_e[i] += cm->e[v][j];
    esl_vec_FNorm(right_e, K);
    right_KL = esl_vec_FRelEntropy(right_e, cm->null, K);

    if(opt_ret_left_KL)  *opt_ret_left_KL  = left_KL;
    if(opt_ret_right_KL) *opt_ret_right_KL = right_KL;
    return left_KL + right_KL;
  }
  else if(cm->stid[v] == MATL_ML || cm->stid[v] == MATR_MR) {
    double kl = esl_vec_FRelEntropy(cm->e[v], cm->null, K);
    if(opt_ret_left_KL)  *opt_ret_left_KL  = kl;
    if(opt_ret_right_KL) *opt_ret_right_KL = 0.;
    return kl;
  }
  else {
    if(opt_ret_left_KL)  *opt_ret_left_KL  = 0.;
    if(opt_ret_right_KL) *opt_ret_right_KL = 0.;
    return 0.;
  }
}


/* Function:  cm_MeanMatchRelativeEntropy()
 * Incept:    SRE, Fri May 11 09:25:01 2007 [Janelia]
 *
 * Purpose:   Calculate the mean relative entropy per match state emission
 *            distribution, in bits. For MATP_MP states, uses the full
 *            joint base pair distribution. Calls cm_MatchStateRelEntropy()
 *            per state.
 */
double
cm_MeanMatchRelativeEntropy(const CM_t *cm)
{
  int    status;
  int    v;
  double KL = 0.;
  float *pair_null;
  int    i, j;

  ESL_ALLOC(pair_null, (sizeof(float) * cm->abc->K * cm->abc->K));
  for(i = 0; i < cm->abc->K; i++)
    for(j = 0; j < cm->abc->K; j++)
      pair_null[(i * cm->abc->K) + j] = cm->null[i] * cm->null[j];

  for (v = 0; v < cm->M; v++)
    KL += cm_MatchStateRelEntropy(cm, v, pair_null);

  free(pair_null);
  KL /= (double) cm->clen;
  return KL;

 ERROR:
  cm_Fail("Memory allocation error.");
  return 0.; /* NOTREACHED */
}


/* Function:  cm_MeanMatchInfoHMM()
 * Incept:    EPN, Mon Feb 18 07:43:01 2008
 *
 * Purpose:   Calculate the mean information content per match state
 *            emission distribution, in bits:
 *            
 *            \[
 *              \frac{1}{M} \sum_{k=1}^{M}
 *                \left[ 
 *                   - \sum_x p_k(x) \log_2 p_k(x) 
 *                   + \sum_x f(x) \log_2 f(x)
 *                \right] 
 *            \]
 *            
 *            where $p_k(x)$ is emission probability for symbol $x$
 *            from match state $k$, and $f(x)$ is the null model's
 *            background emission probability for $x$.
 *
 *            Differs from cm_MeanMatchInfo() in that base pair emissions
 *            are marginalized, in effect treating the CM like an HMM that
 *            can only emit 1 residue at a time.
 *            
 */
double
cm_MeanMatchInfoHMM(const CM_t *cm)
{
  return esl_vec_FEntropy(cm->null, cm->abc->K) - cm_MeanMatchEntropyHMM(cm);
}

/* Function: cm_MeanMatchEntropyHMM
 * Incept:   EPN, Mon Feb 18 08:06:20 2008
 *           Updated to match Sean's analogous p7_MeanMatchEntropy() in 
 *           HMMER3's hmmstat.c, EPN, Sat Jan  5 14:48:27 2008.
 * 
 * Purpose:   Calculate the mean entropy per match state emission
 *            distribution, in bits:
 *            
 *            \[
 *              \frac{1}{clen} \sum_{v=0}^{M-1} -\sum_x p_v(x) \log_2 p_v(x)
 *            \]
 *       
 *            where $p_v(x)$ is emission probability for symbol $x$
 *            from MATL\_ML, MATR\_MR or MATP\_MP state $v$. For MATP\_MP
 *            states symbols $x$ are base pairs.
 *
 *            Differs from cm_MeanMatchEntropy() in that base pair emissions
 *            are marginalized, in effect treating the CM like an HMM that
 *            can only emit 1 residue at a time.
 */
double
cm_MeanMatchEntropyHMM(const CM_t *cm)
{
  int    v;
  double H = 0.;
  float left_e[cm->abc->K];
  float right_e[cm->abc->K];
  int i,j;

  for (v = 0; v < cm->M; v++) { 
      if(cm->stid[v] == MATP_MP) { 
	/* calculate marginals */
	/* left half */
	esl_vec_FSet(left_e, cm->abc->K, 0.);
	for(i = 0; i < cm->abc->K; i++) { 
	  for(j = (i*cm->abc->K); j < ((i+1)*cm->abc->K); j++) {
	    left_e[i] += cm->e[v][j];
	  }
	  H += esl_vec_FEntropy(left_e, cm->abc->K);
	}
	/* right half */
	esl_vec_FSet(right_e, cm->abc->K, 0.);
	for(i = 0; i < cm->abc->K; i++) { 
	  for(j = i; j < cm->abc->K * cm->abc->K; j += cm->abc->K) { 
	    right_e[i] += cm->e[v][j]; 
	  }
	  H += esl_vec_FEntropy(right_e, cm->abc->K);
	}
      }
      else if(cm->stid[v] == MATL_ML || 
	      cm->stid[v] == MATR_MR) { 
	H += esl_vec_FEntropy(cm->e[v], cm->abc->K);
      }
  }
  H /= (double) cm->clen;
  return H;
}

/* Function:  cm_MeanMatchRelativeEntropyHMM()
 * Incept:    EPN, Mon Feb 18 08:06:24 2008
 *
 * Purpose:   Calculate the mean relative entropy per match state emission
 *            distribution, in bits, treating the CM like an HMM: MATP_MP
 *            pair emissions are marginalized to singlets. Calls
 *            cm_MatchStateRelEntropyHMM() per state.
 */
double
cm_MeanMatchRelativeEntropyHMM(const CM_t *cm)
{
  int    v;
  double KL = 0.;

  for (v = 0; v < cm->M; v++)
    KL += cm_MatchStateRelEntropyHMM(cm, v, NULL, NULL);

  KL /= (double) cm->clen;
  return KL;
}


/* Function:  cm_MutualInformationPerNode()
 * Incept:    EPN, Fri Apr  4 2026
 *
 * Purpose:   For each MATP node in the CM, compute the mutual information
 *            (in bits) between the left and right base pair positions:
 *
 *              MI(v) = KL_pair(v) - KL_left_marginal(v) - KL_right_marginal(v)
 *
 *            where KL_pair is the relative entropy of the full 16-element
 *            joint emission distribution vs pair null, and KL_left/right
 *            are the relative entropies of the marginalized singlet
 *            distributions vs singlet null.
 *
 *            MI measures how much information is in the base pair
 *            covariation that the HMM cannot capture. High MI positions
 *            are where p7 Viterbi is most likely to disagree with the CM
 *            alignment, and thus where wider bands are needed.
 *
 *            For MATL_ML and MATR_MR states, MI is 0 (no pair partner).
 *            Non-match states are set to 0.
 *
 * Args:      cm        - the covariance model (parameterized)
 *            ret_mi    - RETURN: [0..cm->M-1] MI per state in bits
 *                        (caller frees)
 *
 * Returns:   eslOK on success; ret_mi is allocated and filled.
 */
int
cm_MutualInformationPerNode(const CM_t *cm, float **ret_mi)
{
  int    status;
  int    v;
  int    i, j;
  int    K = cm->abc->K;
  float *mi      = NULL;
  float *pair_null = NULL;
  double kl_pair, kl_left, kl_right;

  ESL_ALLOC(mi,        sizeof(float) * cm->M);
  ESL_ALLOC(pair_null, sizeof(float) * K * K);

  for(i = 0; i < K; i++)
    for(j = 0; j < K; j++)
      pair_null[i*K + j] = cm->null[i] * cm->null[j];

  for(v = 0; v < cm->M; v++) {
    if(cm->stid[v] == MATP_MP) {
      kl_pair = cm_MatchStateRelEntropy(cm, v, pair_null);
      cm_MatchStateRelEntropyHMM(cm, v, &kl_left, &kl_right);
      mi[v] = (float)(kl_pair - kl_left - kl_right);
      if(mi[v] < 0.) mi[v] = 0.;  /* numerical noise */
    }
    else {
      mi[v] = 0.;
    }
  }

  free(pair_null);
  *ret_mi = mi;
  return eslOK;

 ERROR:
  if(mi)        free(mi);
  if(pair_null)  free(pair_null);
  *ret_mi = NULL;
  return status;
}

/* Function:  cp9_MeanMatchInfo()
 * Incept:    SRE, Fri May  4 11:43:56 2007 [Janelia]
 *
 * Purpose:   Calculate the mean information content per match state
 *            emission distribution, in bits:
 *            
 *            \[
 *              \frac{1}{M} \sum_{k=1}^{M}
 *                \left[ 
 *                   - \sum_x p_k(x) \log_2 p_k(x) 
 *                   + \sum_x f(x) \log_2 f(x)
 *                \right] 
 *            \]
 *            
 *            where $p_k(x)$ is emission probability for symbol $x$
 *            from match state $k$, and $f(x)$ is the null model's
 *            background emission probability for $x$.
 *            
 *            This statistic is used in "entropy weighting" to set the
 *            total sequence weight when model building.
 */
double
cp9_MeanMatchInfo(const CP9_t *cp9)
{
  return esl_vec_FEntropy(cp9->null, cp9->abc->K) - cp9_MeanMatchEntropy(cp9);
}

/* Function:  cp9_MeanMatchEntropy()
 * Incept:    SRE, Fri May  4 13:37:15 2007 [Janelia]
 *
 * Purpose:   Calculate the mean entropy per match state emission
 *            distribution, in bits:
 *            
 *            \[
 *              \frac{1}{M} \sum_{k=1}^{M} -\sum_x p_k(x) \log_2 p_k(x)
 *            \]
 *       
 *            where $p_k(x)$ is emission probability for symbol $x$
 *            from match state $k$.
 */
double
cp9_MeanMatchEntropy(const CP9_t *cp9)
{
  int    k;
  double H = 0.;

  for (k = 1; k <= cp9->M; k++)
    H += esl_vec_FEntropy(cp9->mat[k], cp9->abc->K);
  H /= (double) cp9->M;
  return H;
}


/* Function:  cp9_MeanMatchRelativeEntropy()
 * Incept:    SRE, Fri May 11 09:25:01 2007 [Janelia]
 *
 * Purpose:   Calculate the mean relative entropy per match state emission
 *            distribution, in bits:
 *            
 *            \[
 *              \frac{1}{M} \sum_{k=1}^{M} \sum_x p_k(x) \log_2 \frac{p_k(x)}{f(x)}
 *            \]
 *       
 *            where $p_k(x)$ is emission probability for symbol $x$
 *            from match state $k$, and $f(x)$ is the null model's 
 *            background emission probability for $x$. 
 */
double
cp9_MeanMatchRelativeEntropy(const CP9_t *cp9)
{
  int    k;
  double KL = 0.;

  for (k = 1; k <= cp9->M; k++) { 
    KL += esl_vec_FRelEntropy(cp9->mat[k], cp9->null, cp9->abc->K);
  }
  KL /= (double) cp9->M;
  return KL;
}

