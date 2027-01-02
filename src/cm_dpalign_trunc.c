/* cm_dpalign_trunc.c
 *                                                         
 * DP functions for truncated HMM banded and non-banded, non-D&C CM
 * alignment of a full target sequence. 
 *
 * All functions use a DP matrix and or shadow matrix, either
 * non-banded (CM_TR_MX, CM_TR_SHADOW_MX) or HMM banded (CM_TR_HB_MX,
 * CM_TR_HB_SHADOW_MX).  The HMM banded matrices only have cells
 * within bands allocated, and further for each state v, J, L, R, or T
 * matrix cells are only available if cp9b->do_{J,L,R,T}[v]. The bands
 * are derived from a HMM Forward/Backward alignment of the target
 * sequence and are stored in a CP9Bands_t object, a pointer to which
 * must exist in the cm (CM_t object).
 * 
 * The non-banded, non-D&C alignment functions are mainly useful for
 * understanding and/or debugging the HMM banded versions.  These are
 * consistent (same logic/code organization) with their HMM banded
 * counterparts. They are memory intensive. For small memory
 * non-banded alignment functions see truncyk.c.
 *
 * Many of the functions here were based on analogous ones for
 * standard (non-truncated) CYK/Inside/Outside alignment in
 * cm_dpalign.c.
 *
 * List of functions: 
 * non-banded version          HMM banded version
 * -------------------------   -----------------------
 * cm_tr_alignT()              cm_tr_alignT_hb()
 * cm_TrAlignSizeNeeded()      cm_TrAlignSizeNeededHB()
 * cm_TrAlign()                cm_TrAlignHB()
 * cm_TrCYKInsideAlign()       cm_TrCYKInsideAlignHB()
 * cm_TrInsideAlign()          cm_TrInsideAlignHB()
 * cm_TrOptAccAlign()          cm_TrOptAccAlignHB()
 * cm_TrCYKOutsideAlign()*     cm_TrCYKOutsideAlignHB()*
 * cm_TrOutsideAlign()         cm_TrOutsideAlignHB()
 * cm_TrPosterior()            cm_TrPosteriorHB()  
 * cm_TrEmitterPosterior()     cm_TrEmitterPosteriorHB()  
 *
 * * cm_TrCYKOutsideAlign() and cm_TrCYKOutsideAlignHB() are for
 * reference and debugging only. They're not called by any of the main
 * Infernal programs, only by test programs.
 *
 * Notes specific to truncated alignment: 
 * 
 * In truncated alignment, four matrices (J, L, R, and T) exist where
 * there was only one in standard alignment (which is essentially
 * implicitly the J matrix).  For each mode, TrCYKInside and TrInside
 * functions will find the optimal alignment for that mode and store
 * it in {J,L,R,T}alpha[0][L][L] (or the HMM banded equivalent
 * {J,L,R,T}alpha[0][jp_0][Lp_0]). The overall optimal alignment is
 * the highest scoring optimal alignment in any mode. That is, in
 * TrInside we have to choose the mode and then the Inside score is
 * the score of all alignments in that mode, not the score of all
 * alignments in any mode.
 * 
 * Naively, in non-banded mode we have to fill in all four matrices,
 * but in many cases we already know the marginal mode of the entire
 * alignment. This will always be TRUE in TrOutside, TrPosterior and
 * TrEmitterPosterior because we must have already done TrCYKInside or
 * TrInside and so we already know the optimal mode. In TrOutside it
 * is vital that we only consider alignments in the optimal mode or
 * else the TrPosterior values will be invalid (see ELN3 p.10-11). In
 * some cases we we will know the optimal mode when we enter
 * TrCYKInside or TrInside functions, i.e. if we're in a search
 * pipeline and we've already determined there is a hit in a
 * particular marginal mode by running a scanning TrCYK or TrInside
 * function (see cm_dpsearch_trunc.c).
 * 
 * If we know the optimal mode, stored in <optimal_mode>, upon
 * entering any of these functions we can usually save time by only
 * filling in a subset of the four matrices, this is controlled within
 * the functions by the <fill_J>, <fill_L>, <fill_R> and <fill_T>
 * parameters. Specifically:
 *
 * <optimal_mode>       <fill_J>  <fill_L>  <fill_R>  <fill_T>
 * ---------------  --------  --------  --------  --------
 * TRMODE_J         TRUE      FALSE     FALSE     FALSE
 * TRMODE_L         TRUE      TRUE      FALSE     FALSE
 * TRMODE_R         TRUE      FALSE     TRUE      FALSE
 * TRMODE_T         TRUE      TRUE      TRUE      TRUE 
 * TRMODE_UNKNOWN   TRUE      TRUE      TRUE      TRUE 
 * 
 * The <fill_*> values are set in cm_TrFillFromMode(). We then use the
 * <fill_*> variables to save time in the DP recursions by skipping
 * unnecessary matrices. Since fill_J is always TRUE we don't actually
 * need a fill_J parameter.  (For Outside functions fill_T
 * is implicitly TRUE but we only have to set Tbeta values for a
 * single cell per B state, the one corresponding to a full alignment
 * of all 1..L residues are that state. This is done when initializing
 * the Tbeta matrix.)
 * 
 * <fill_*> values are used in both non-banded and HMM banded
 * matrices. In HMM banded functions we have similar per-state
 * information stored in cp9b->Jvalid[], cp9b->Lvalid[],
 * cp9b->Rvalid[], cp9b->Tvalid[] arrays which dictate if we need to
 * fill in J,L,R,T decks for each state. These were determined based
 * on the HMM posterior values for the start and end positions of the
 * alignment (see
 * hmmband.c:cp9_MarginalCandidatesFromStartEndPositions()).  These
 * values can be used in combination with the fill_* values, that is,
 * both are relevant. For example, if fill_L is FALSE, the we never
 * fill in L matrix values for any state. But if it is TRUE, we only
 * fill in L matrix values for those states for which cp9b->Lvalid[]
 * is TRUE.
 * 
 * EPN, Wed Sep  7 12:13:00 2011
 */

#include <esl_config.h>
#include <p7_config.h>
#include "config.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>
#include <math.h>
#include <time.h>

#include "easel.h"
#include "esl_sqfile.h"
#include "esl_stack.h"
#include "esl_stopwatch.h"
#include "esl_vectorops.h"

#include "hmmer.h"

#include "infernal.h"

static int   cm_tr_alignT   (CM_t *cm, char *errbuf, ESL_DSQ *dsq, int L, float size_limit, char optimal_mode, int pass_idx, int do_optacc, CM_TR_MX    *mx, CM_TR_SHADOW_MX    *shmx, CM_TR_EMIT_MX    *emit_mx, Parsetree_t **ret_tr, char *ret_mode, float *ret_sc_or_pp);
static int   cm_tr_alignT_hb(CM_t *cm, char *errbuf, ESL_DSQ *dsq, int L, float size_limit, char optimal_mode, int pass_idx, int do_optacc, CM_TR_HB_MX *mx, CM_TR_HB_SHADOW_MX *shmx, CM_TR_HB_EMIT_MX *emit_mx, Parsetree_t **ret_tr, char *ret_mode, float *ret_sc_or_pp);

/* Function: cm_tr_alignT()
 * Date:     EPN, Sat Sep 10 11:25:37 2011
 *           EPN, Sun Nov 18 19:21:30 2007 [cm_alignT()]
 *
 * Note:     based on insideT() [SRE, Fri Aug 11 12:08:18 2000 [Pittsburgh]]
 *
 * Purpose: Call either cm_TrCYKInsideAlign() (if !<do_optacc>), or
 *           cm_TrOptAccAlign() (if <do_optacc>), get vjd shadow
 *           matrix; then trace back and append to an existing but
 *           empty parsetree tr.  The full sequence 1..L will be
 *           aligned. This function is nearly identical to
 *           cm_tr_alignT_hb() with the important difference that HMM
 *           bands are not used here.
 *        
 *           If <do_optacc>==TRUE then <emit_mx> must != NULL and
 *           <optimal_mode> must not be TRMODE_UNKNOWN, it will have been
 *           determined by caller from a cm_TrInsideAlign() call and
 *           passed in. If <do_optacc> is FALSE, then we're doing CYK
 *           alignment and we may or may not know the truncation mode
 *           of the alignment yet. If we know (e.g. if we're being
 *           called from a search/scan pipeline that already ran a
 *           scanning trCYK) then <optimal_mode> will be TRMODE_J,
 *           TRMODE_L, TRMODE_R or TRMODE_T, if not (e.g. if we're
 *           being called for 'cmalign') then <optimal_mode> will be
 *           TRMODE_UNKNOWN and we'll determine it via CYK.
 *
 * Args:     cm           - the model 
 *           errbuf       - char buffer for reporting errors
 *           dsq          - the digitized sequence [1..L]   
 *           L            - length of the dsq to align
 *           size_limit   - max size in Mb for DP matrix
 *           optimal_mode - the optimal alignment mode, TRMODE_UNKNOWN if unknown
 *           pass_idx     - pipeline pass index, indicates what truncation penalty to use
 *           do_optacc    - TRUE to align with optimal accuracy, else use CYK
 *           mx           - the DP matrix to fill in
 *           shmx         - the shadow matrix to fill in
 *           emit_mx      - the pre-filled emit matrix, must be non-NULL if do_optacc
 *           ret_tr       - RETURN: the optimal parsetree
 *           ret_mode     - RETURN: mode of optimal alignment (TRMODE_J | TRMODE_L | TRMODE_R | TRMODE_T)
 *           ret_sc_or_pp - RETURN: optimal score (CYK if !do_optacc, else avg PP of all 1..L residues) 
 *
 * Returns:  <eslOK>     on success.
 * Throws:   <eslERANGE> if required DP matrix size exceeds <size_limit>, in 
 *                       this case, alignment has been aborted, ret_* variables are not valid
 *           <eslEINVAL> on invalid tro or traceback problem: bogus state
 */
int
cm_tr_alignT(CM_t *cm, char *errbuf, ESL_DSQ *dsq, int L, float size_limit, char optimal_mode, int pass_idx, int do_optacc, 
             CM_TR_MX *mx, CM_TR_SHADOW_MX *shmx, CM_TR_EMIT_MX *emit_mx, Parsetree_t **ret_tr, char *ret_mode, float *ret_sc_or_pp)
{
  int       status;
  Parsetree_t *tr = NULL;       /* the parsetree */
  float     sc;			/* the score of the CYK alignment */
  float     pp;			/* avg pp of all emitted residues in optacc alignment */
  ESL_STACK *pda_i;             /* stack that tracks bifurc parent of a right start */
  ESL_STACK *pda_c;             /* stack that tracks mode of bifurc parent of a right start */
  int       v,j,d,i;		/* indices for state, seq positions */
  int       k;			/* right subtree len for bifurcs */
  int       y, yoffset;         /* child state y, it's offset */
  int       bifparent;          /* B_st parent */
  /* variables specific to truncated version */
  char      mode;               /* current truncation mode: TRMODE_J | TRMODE_L | TRMODE_R | TRMODE_T */
  char      prvmode, nxtmode;   /* previous, next truncation mode */
  int       b;                  /* local entry state for best overall alignment */
  int       pty_idx;            /* index for truncation penalty, determined by pass_idx */

  if(do_optacc) {
    if((status = cm_TrOptAccAlign(cm, errbuf, dsq, L, 
				  size_limit,   /* max size of DP matrix */
				  optimal_mode, /* marginal mode of optimal alignment */
				  pass_idx,     /* truncation penalty index */
				  mx,	        /* the DP matrix, to expand and fill-in */
				  shmx,	        /* the shadow matrix, to expand and fill-in */
				  emit_mx,      /* pre-calc'ed emit matrix */
				  &b,           /* the entry point for optimal alignment */
				  &pp))         /* avg post prob of all emissions in optimally accurate parsetree */
       != eslOK) return status;
    mode  = optimal_mode;
  }
  else { 
    if((status = cm_TrCYKInsideAlign(cm, errbuf, dsq, L,
				     size_limit,         /* max size of DP matrix */
				     optimal_mode,       /* marginal mode of optimal alignment, TRMODE_UNKNOWN if unknown */
				     pass_idx,           /* truncation penalty index */
				     mx,                 /* the HMM banded mx */
				     shmx,	         /* the HMM banded shadow matrix */
				     &b,                 /* entry point for optimal alignment */
				     &mode, &sc))        /* mode (J,L,R or T) and score of CYK parsetree */
       != eslOK) return status; 
    optimal_mode = mode;
  }

  /* Create and initialize the parsetree */
  tr = CreateParsetree(100);
  /* set the 2 truncation-specific parsetree values: 
   * is_std is always set to FALSE for truncation mode, 
   * trpenalty is truncation penalty assessed in DP function, differs if we're local or global 
   * and if we allowed 5' OR 3' truncations or 5' AND 3' truncations 
   */
  tr->is_std = FALSE; /* lower is_std flag, now we'll know this parsetree was created by a truncated (non-standard) alignment function */
  tr->pass_idx = pass_idx; 
  if((pty_idx = cm_tr_penalties_IdxForPass(pass_idx)) == -1) ESL_FAIL(eslEINCOMPAT, errbuf, "cm_tr_alignT(), unexpected pass idx: %d", pass_idx);
  tr->trpenalty = (cm->flags & CMH_LOCAL_BEGIN) ? cm->trp->l_ptyAA[pty_idx][b] : cm->trp->g_ptyAA[pty_idx][b];
  InsertTraceNodewithMode(tr, -1, TRACE_LEFT_CHILD, 1, L, 0, mode); /* init: attach the root S */

  pda_i = esl_stack_ICreate();
  pda_c = esl_stack_CCreate();
  if(pda_i == NULL) goto ERROR;
  if(pda_c == NULL) goto ERROR;
  v = 0;
  i = 1;
  j = d = L;

  while (1) {
#if eslDEBUGLEVEL >= 1
    if(cm->sttype[v] != EL_st) printf("#DEBUG: v: %4d  mode: %4d  j: %4d d: %4d\n", v, mode, j, d);
    else                       printf("#DEBUG: v: %4d  mode: %4d  j: %4d d: %4d EL\n", v, mode, j, d);
#endif

    if (cm->sttype[v] == B_st) {
      /* get k, the len of right fragment */
      if     (mode == TRMODE_J) k = shmx->Jkshadow[v][j][d];
      else if(mode == TRMODE_L) k = shmx->Lkshadow[v][j][d];
      else if(mode == TRMODE_R) k = shmx->Rkshadow[v][j][d];
      else if(mode == TRMODE_T) k = shmx->Tkshadow[v][j][d];
      else                      ESL_FAIL(eslEINVAL, errbuf, "bogus truncation mode for B state: %d\n", mode);
      /* if k is 0, right fragment is of length 0 */
      /* determine mode of right child */
      prvmode = mode;
      if     (mode == TRMODE_J) ; /* do nothing, in J mode, right child mode remains TRMODE_J */
      else if(mode == TRMODE_L) mode = TRMODE_L; /* in TRMODE_L, right child is always Left marginal */
      else if(mode == TRMODE_R) mode = shmx->Rkmode[v][j][d];     
      else if(mode == TRMODE_T) mode = TRMODE_L; /* in TRMODE_T, right child is always Left marginal */

      /* Store info about the right fragment that we'll retrieve later:
       */
      if((status = esl_stack_CPush(pda_c, mode))    != eslOK) goto ERROR;  /* remember the mode of right child */
      if((status = esl_stack_IPush(pda_i, j))       != eslOK) goto ERROR;  /* remember the end j    */
      if((status = esl_stack_IPush(pda_i, k))       != eslOK) goto ERROR;  /* remember the subseq length k for right child */
      if((status = esl_stack_IPush(pda_i, tr->n-1)) != eslOK) goto ERROR;  /* remember the trace index of the parent B state */

      /* Determine mode of left start state */
      if     (prvmode == TRMODE_J) mode = TRMODE_J;
      else if(prvmode == TRMODE_L) mode = shmx->Lkmode[v][j][d]; 
      else if(prvmode == TRMODE_R) mode = TRMODE_R; /* for R mode, left child is always Right marginal */
      else if(prvmode == TRMODE_T) mode = TRMODE_R; /* for T mode, left child is always Right marginal */

      /* Deal with attaching left start state.
       */
      j = j-k;
      d = d-k;
      i = j-d+1;
   
      y = cm->cfirst[v];
      InsertTraceNodewithMode(tr, tr->n-1, TRACE_LEFT_CHILD, i, j, y, mode);
      v = y;

#if eslDEBUGLEVEL >= 2
      /* Uncomment to dump parsetree */
      /* printf("added BEGL_S, dumping parsetree (prvmode: %d mode: %d:\n", prvmode, mode); */
      /* ParsetreeDump(stdout, tr, cm, dsq); */
#endif 
    } else if (cm->sttype[v] == E_st || cm->sttype[v] == EL_st) {
      /* We don't trace back from an E or EL. Instead, we're done with the
       * left branch of the tree, and we try to swing over to the right
       * branch by popping a right start off the stack and attaching
       * it. If the stack is empty, then we're done with the
       * traceback altogether. This is the only way to break the
       * while (1) loop.
       */
      if (esl_stack_IPop(pda_i, &bifparent) == eslEOD) break;
      esl_stack_IPop(pda_i, &d);
      esl_stack_IPop(pda_i, &j);
      esl_stack_CPop(pda_c, &mode);
      v = tr->state[bifparent];	/* recover state index of B */
      y = cm->cnum[v];		/* find state index of right S */
      i = j-d+1;
				/* attach the S to the right */
      InsertTraceNodewithMode(tr, bifparent, TRACE_RIGHT_CHILD, i, j, y, mode);

#if eslDEBUGLEVEL >= 2
      /* Uncomment to dump parsetree */
      /* printf("added E or EL, dumping parsetree:\n"); */
      /* ParsetreeDump(stdout, tr, cm, dsq); */
#endif

      v = y;
    } 
    else {
      /* get yoffset */
      if     (mode == TRMODE_J) yoffset = shmx->Jyshadow[v][j][d];
      else if(mode == TRMODE_L) yoffset = shmx->Lyshadow[v][j][d];
      else if(mode == TRMODE_R) yoffset = shmx->Ryshadow[v][j][d];
      else if(mode == TRMODE_T) { 
	/* v==0 is a special case, must be a local begin (shmx->Tyshadow[] doesn't exist) */
	if(v == 0) yoffset = USED_TRUNC_BEGIN; 
	else       ESL_FAIL(eslEINVAL, errbuf, "truncation mode T for non B, not ROOT_S state");
      }
      else { 
        ESL_FAIL(eslEINVAL, errbuf, "bogus truncation mode %d\n", mode);
      }
#if eslDEBUGLEVEL >= 2
      printf("#DEBUG: v: %d std mode: %d yoffset: %d ", v, mode, yoffset);
#endif
      /* determine nxtmode, and correct yoffset */
      if     (yoffset == USED_TRUNC_BEGIN) { yoffset = USED_TRUNC_BEGIN; nxtmode = mode; } /* yoffset, mode don't change */
      else if(yoffset == USED_TRUNC_END)   { yoffset = USED_TRUNC_END;   } /* nxtmode is irrelevant in this case */
      else if(yoffset == USED_EL)          { yoffset = USED_EL;          } /* nxtmode is irrelevant in this case */
      else if(yoffset >= TRMODE_R_OFFSET)  { nxtmode = TRMODE_R; yoffset -= TRMODE_R_OFFSET; }
      else if(yoffset >= TRMODE_L_OFFSET)  { nxtmode = TRMODE_L; yoffset -= TRMODE_L_OFFSET; }
      else if(yoffset >= TRMODE_J_OFFSET)  { nxtmode = TRMODE_J; yoffset -= TRMODE_J_OFFSET; }
      else                                  ESL_FAIL(eslEINVAL, errbuf, "yoffset out of bounds: %d\n", yoffset);
#if eslDEBUGLEVEL >= 2
      printf("new yoffset: %d nxtmode: %d\n", yoffset, nxtmode);
      if(mode == TRMODE_J) printf("HEYA J v: %4d j: %4d d: %4d mode: %4d yoffset: %4d nxtmode: %4d\n", v, j, d, mode, yoffset, nxtmode);
      if(mode == TRMODE_L) printf("HEYA L v: %4d j: %4d d: %4d mode: %4d yoffset: %4d nxtmode: %4d\n", v, j, d, mode, yoffset, nxtmode);
      if(mode == TRMODE_R) printf("HEYA R v: %4d j: %4d d: %4d mode: %4d yoffset: %4d nxtmode: %4d\n", v, j, d, mode, yoffset, nxtmode);
#endif
      switch (cm->sttype[v]) { 
      case  D_st:
	break;
      case MP_st:
	if ( mode == TRMODE_J )          i++;
	if ( mode == TRMODE_L && d > 0 ) i++;
	if ( mode == TRMODE_J )          j--;
	if ( mode == TRMODE_R && d > 0 ) j--;
	break;
      case ML_st:
	if ( mode == TRMODE_J )          i++;
	if ( mode == TRMODE_L && d > 0 ) i++;
	break;
      case MR_st:
	if ( mode == TRMODE_J )          j--;
	if ( mode == TRMODE_R && d > 0 ) j--;
	break;
      case IL_st:
	if ( mode == TRMODE_J )          i++;
	if ( mode == TRMODE_L && d > 0 ) i++;
	break;
      case IR_st:
	if ( mode == TRMODE_J )          j--;
	if ( mode == TRMODE_R && d > 0 ) j--;
	break;
      case  S_st:
	break;
      default: ESL_FAIL(eslEINVAL, errbuf, "bogus state type %d \n", cm->sttype[v]);
      }
      d = j-i+1;

      if (yoffset == USED_EL || yoffset == USED_TRUNC_END) 
	{	/* a local alignment end  or a truncation end */
	  if(yoffset == USED_EL) { 
	    InsertTraceNodewithMode(tr, tr->n-1, TRACE_LEFT_CHILD, i, j, cm->M, mode);
#if eslDEBUGLEVEL >= 2
            /* Uncomment to dump parsetree */
	    /* printf("added USED_EL or USED_TRUNC_END, dumping parsetree:\n"); */
	    /* ParsetreeDump(stdout, tr, cm, dsq); */
#endif
	  }
	  v = cm->M;		/* now we're in EL (if USED_TRUNC_END, we act like we are) */
	}
      else if (yoffset == USED_TRUNC_BEGIN) 
	{ /* local begin; can only happen once, from root */
	  InsertTraceNodewithMode(tr, tr->n-1, TRACE_LEFT_CHILD, i, j, b, mode);
	  v = b;
	}
      else 
	{
	  mode = nxtmode;
	  y = cm->cfirst[v] + yoffset;
	  InsertTraceNodewithMode(tr, tr->n-1, TRACE_LEFT_CHILD, i, j, y, mode);
#if eslDEBUGLEVEL >= 2
          /* Uncomment to dump parsetree */
	  /* printf("STD yoffset: %d\n", yoffset); */
	  /* printf("added standard, dumping parsetree:\n"); */
	  /* ParsetreeDump(stdout, tr, cm, dsq); */
#endif
	  v = y;
	}
    }
  }
  esl_stack_Destroy(pda_i);  /* it should be empty; we could check; naaah. */
  esl_stack_Destroy(pda_c);  /* it should be empty; we could check; naaah. */

  if(ret_tr       != NULL) *ret_tr   = tr; else FreeParsetree(tr);
  if(ret_mode     != NULL) *ret_mode = optimal_mode;
  if(ret_sc_or_pp != NULL) *ret_sc_or_pp = do_optacc ? pp : sc;

  return eslOK;

 ERROR:
  ESL_FAIL(status, errbuf, "out of memory");
  return status; /* NEVERREACHED */
}

/* Function: cm_tr_alignT_hb()
 * Date:     EPN, Thu Sep  8 07:59:10 2011
 *           EPN 03.29.06 (cm_alignT_hb())
 *
 * Purpose:  Call either cm_TrCYKInsideAlignHB() (if !<do_optacc>), or
 *           cm_TrOptAccAlignHB() (if <do_optacc>), get vjd shadow
 *           matrix; then trace back and append to an existing but
 *           empty parsetree tr.  The full sequence 1..L will be
 *           aligned. This function is nearly identical to
 *           cm_tr_alignT() with the important difference that HMM
 *           bands are used here.
 *        
 *           If <do_optacc>==TRUE then <emit_mx> must != NULL and
 *           <optimal_mode> must not be TRMODE_UNKNOWN, it will have been
 *           determined by caller from a cm_TrInsideAlign() call and
 *           passed in. If <do_optacc> is FALSE, then we're doing CYK
 *           alignment and we may or may not know the truncation mode
 *           of the alignment yet. If we know (e.g. if we're being
 *           called from a search/scan pipeline that already ran a
 *           scanning trCYK) then <optimal_mode> will be TRMODE_J,
 *           TRMODE_L, TRMODE_R or TRMODE_T, if not (e.g. if we're
 *           being called for 'cmalign') then <optimal_mode> will be
 *           TRMODE_UNKNOWN and we'll determine it via CYK.
 *
 * Args:     cm           - the model 
 *           errbuf       - char buffer for reporting errors
 *           dsq          - the digitized sequence [1..L]   
 *           L            - length of the dsq to align
 *           size_limit   - max size in Mb for DP matrix
 *           optimal_mode - the optimal alignment mode, TRMODE_UNKNOWN if unknown
 *           pass_idx     - pipeline pass index, indicates what truncation penalty to use
 *           do_optacc    - TRUE to align with optimal accuracy, else use CYK
 *           mx           - the DP matrix to fill in
 *           shmx         - the shadow matrix to fill in
 *           emit_mx      - the pre-filled emit matrix, must be non-NULL if do_optacc
 *           ret_tr       - RETURN: the optimal parsetree
 *           ret_mode     - RETURN: mode of optimal alignment (TRMODE_J | TRMODE_L | TRMODE_R | TRMODE_T)
 *           ret_sc_or_pp - RETURN: optimal score (CYK if !do_optacc, else avg PP of all 1..L residues) 
 *
 * Returns:  <eslOK>     on success.
 * Throws:   <eslERANGE> if required DP matrix size exceeds <size_limit>, in 
 *                       this case, alignment has been aborted, ret_* variables are not valid
 *           <eslEINVAL> on invalide tro or traceback problem: bogus state
 */
int
cm_tr_alignT_hb(CM_t *cm, char *errbuf, ESL_DSQ *dsq, int L, float size_limit, char optimal_mode, int pass_idx, int do_optacc, 
                CM_TR_HB_MX *mx, CM_TR_HB_SHADOW_MX *shmx, CM_TR_HB_EMIT_MX *emit_mx, Parsetree_t **ret_tr, char *ret_mode, float *ret_sc_or_pp)
{
  int       status;         
  Parsetree_t *tr = NULL;       /* the parsetree */
  float     sc;			/* the score of the CYK alignment */
  float     pp;			/* avg pp of all emitted residues in optacc alignment */
  ESL_STACK *pda_i;             /* stack that tracks bifurc parent of a right start */
  ESL_STACK *pda_c;             /* stack that tracks mode of bifurc parent of a right start */
  int       v,j,d,i;		/* indices for state, seq positions */
  int       k;			/* right subtree len for bifurcs */
  int       y, yoffset;         /* child state y, it's offset */
  int       bifparent;          /* B_st parent */
  int       jp_v;               /* j-jmin[v] for current j, and current v */
  int       dp_v;               /* d-hd_min(cp9b, v, jp_v) for current j, current v, current d*/
  char      mode;               /* current truncation mode: TRMODE_J | TRMODE_L | TRMODE_R | TRMODE_T */
  char      prvmode, nxtmode;   /* previous, next truncation mode */
  int       allow_S_trunc_end;  /* set to true to allow d==0 BEGL_S and BEGR_S truncated ends */
  int       allow_S_local_end;  /* set to true to allow d==0 BEGL_S and BEGR_S local ends if(do_optacc) */
  int       b;                  /* local entry state for best overall alignment */
  int       pty_idx;            /* index for truncation penalty, determined by pass_idx */

  /* pointers to cp9b data for convenience */
  CP9Bands_t  *cp9b = cm->cp9b;
  int         *jmin = cp9b->jmin;
  int         *jmax = cp9b->jmax;
  int       **hdmin = cp9b->hdmin;
  int       **hdmax = cp9b->hdmax;

  /* ensure full sequence is within bands */
  if (cp9b->jmin[0]             > L || cp9b->jmax[0]             < L) ESL_FAIL(eslEINVAL, errbuf, "cm_tr_alignT_hb(): L (%d) is outside ROOT_S's j band (%d..%d)\n", L, cp9b->jmin[0], cp9b->jmax[0]);
  if (hd_min(cp9b, 0, L-jmin[0]) > L || hd_max(cp9b, 0, L-jmin[0]) < L) ESL_FAIL(eslEINVAL, errbuf, "cm_tr_alignT_hb(): L (%d) is outside ROOT_S's d band (%d..%d)\n", L, hd_min(cp9b, 0, L-jmin[0]), hd_max(cp9b, 0, L-jmin[0]));

  if(do_optacc) {
    if((status = cm_TrOptAccAlignHB(cm, errbuf, dsq, L,
				    size_limit,   /* max size of DP matrix */
				    optimal_mode, /* marginal mode of optimal alignment */
				    pass_idx,     /* truncation penalty index */
				    mx,	          /* the DP matrix, to expand and fill-in */
				    shmx,	  /* the shadow matrix, to expand and fill-in */
				    emit_mx,      /* pre-calc'ed emit matrix */
				    &b,           /* the entry point for optimal alignment */
				    &pp))         /* avg post prob of all emissions in optimally accurate parsetree */
       != eslOK) return status;
    mode = optimal_mode;
  }
  else {
    if((status = cm_TrCYKInsideAlignHB(cm, errbuf, dsq, L,
				       size_limit,         /* max size of DP matrix */
				       optimal_mode,       /* marginal mode of optimal alignment, TRMODE_UNKNOWN if unknown */
				       pass_idx,           /* truncation penalty index */
				       mx,                 /* the HMM banded mx */
				       shmx,	           /* the HMM banded shadow matrix */
				       &b,                 /* entry point for optimal alignment */
				       &mode, &sc))        /* mode (J,L,R or T) and score of CYK parsetree */
       != eslOK) return status;
    optimal_mode = mode;
  }

  /* Create and initialize the parsetree */
  tr = CreateParsetree(100);
  /* set the 2 truncation-specific parsetree values: 
   * is_std is always set to FALSE for truncation mode, 
   * trpenalty is truncation penalty assessed in DP function, differs if we're local or global 
   * and if we allowed 5' OR 3' truncations or 5' AND 3' truncations 
   */
  tr->is_std = FALSE; /* lower is_std flag, now we'll know this parsetree was created by a truncated (non-standard) alignment function */
  tr->pass_idx = pass_idx; 
  if((pty_idx = cm_tr_penalties_IdxForPass(pass_idx)) == -1) ESL_FAIL(eslEINCOMPAT, errbuf, "cm_tr_alignT_hb(), unexpected pass idx: %d", pass_idx);
  tr->trpenalty = (cm->flags & CMH_LOCAL_BEGIN) ? cm->trp->l_ptyAA[pty_idx][b] : cm->trp->g_ptyAA[pty_idx][b];
  InsertTraceNodewithMode(tr, -1, TRACE_LEFT_CHILD, 1, L, 0, mode); /* init: attach the root S */

  pda_i = esl_stack_ICreate();
  pda_c = esl_stack_CCreate();
  if(pda_i == NULL) goto ERROR;
  if(pda_c == NULL) goto ERROR;
  v = 0;
  i = 1;
  j = d = L;

  while (1) {
#if eslDEBUGLEVEL >= 1
    if(cm->sttype[v] != EL_st) printf("#DEBUG: v: %4d  mode: %4d  j: %4d (%4d..%4d)  d: %4d\n", v, mode, j, jmin[v], jmax[v], d);
    else                       printf("#DEBUG: v: %4d  mode: %4d  j: %4d             d: %4d EL\n", v, mode, j, d);
#endif
    /* super special case for HMM banded truncated mode, explained below, after the crazy if */
    if((cm->stid[v] == BEGL_S || cm->stid[v] == BEGR_S) && d == 0 && 
       ((mode == TRMODE_J && (! cp9b->Jvalid[v]))  ||            /* J mode, but J mode is disallowed for state v */
	(mode == TRMODE_L && (! cp9b->Lvalid[v]))  ||            /* L mode, but L mode is disallowed for state v */
	(mode == TRMODE_R && (! cp9b->Rvalid[v]))  ||            /* R mode, but R mode is disallowed for state v */
	(j < jmin[v]             || j > jmax[v]) ||              /* j is outside v's j band */
	(d < hd_min(cp9b, v, j-jmin[v]) || d > hd_max(cp9b, v, j-jmin[v])))) { /* j is within v's j band, but d is outside j's d band */
      /* special case: v is a BEGL_S or BEGR_S and either we're in a
       * truncated alignment mode for v that is disallowed by the
       * bands or j is outside v's j band or j is within the band but
       * d is outside j's d band.  We allow this case if d == 0 b/c
       * we're doing a truncated end out of this state immediately,
       * i.e. we're not really using the state at all we're just using
       * it so we can use its parent B state and its sister left or
       * right start state. This only occurs if the parent bif state
       * emitted the full sequence via the other child (BEGR_S or
       * BEGL_S).
       *
       * This will usually occur if v is a BEGL_S and we're in R mode,
       * or v is a BEGR_S and we're in L mode, but not always. We need
       * to also allow a similar case that also occurs in
       * *non-truncated* optimal accuracy alignment. See
       * cm_dpalign.c::cm_alignT_hb() at the analogous point in that
       * function for details.
       */
      ESL_DASSERT1(((cm->stid[v] == BEGL_S && mode == TRMODE_R) || (cm->stid[v] == BEGR_S && mode == TRMODE_L)));
      if((cm->stid[v] == BEGL_S && mode == TRMODE_R) || (cm->stid[v] == BEGR_S && mode == TRMODE_L)) {
	allow_S_trunc_end = TRUE; /* this sets yoffset to USED_TRUNC_END in the final 'else' of below code block */
	allow_S_local_end = FALSE;
      }
      else if (do_optacc) { 
	allow_S_local_end = TRUE; /* this sets yoffset to USED_EL in the final 'else' of below code block */
	allow_S_trunc_end = FALSE;
      }
    }
    else if (cm->sttype[v] != EL_st) { /* normal case, determine jp_v, dp_v; j, d offset values given bands */
      jp_v = j - jmin[v];
      dp_v = d - hd_min(cp9b, v, jp_v);
      allow_S_trunc_end = FALSE;
      allow_S_local_end = FALSE;
      assert(j >= jmin[v]        && j <= jmax[v]);
      assert(d >= hd_min(cp9b, v, jp_v) && d <= hd_max(cp9b, v, jp_v));
      ESL_DASSERT1((j >= jmin[v]        && j <= jmax[v]));
      ESL_DASSERT1((d >= hd_min(cp9b, v, jp_v) && d <= hd_max(cp9b, v, jp_v)));
    }

    if (cm->sttype[v] == B_st) {
      /* get k, the len of right fragment */
      if     (mode == TRMODE_J) k = shmx->Jkshadow[v][jp_v][dp_v];
      else if(mode == TRMODE_L) k = shmx->Lkshadow[v][jp_v][dp_v];
      else if(mode == TRMODE_R) k = shmx->Rkshadow[v][jp_v][dp_v];
      else if(mode == TRMODE_T) k = shmx->Tkshadow[v][jp_v][dp_v];
      else                           ESL_FAIL(eslEINVAL, errbuf, "bogus truncation mode for B state: %d\n", mode);
      /* if k is 0, right fragment is of length 0 */
      /* determine mode of right child */
      prvmode = mode;
      if     (mode == TRMODE_J) ; /* do nothing, in J mode, right child mode remains TRMODE_J */
      else if(mode == TRMODE_L) mode = TRMODE_L; /* in TRMODE_L, right child is always Left marginal */
      else if(mode == TRMODE_R) mode = shmx->Rkmode[v][jp_v][dp_v];     
      else if(mode == TRMODE_T) mode = TRMODE_L; /* in TRMODE_T, right child is always Left marginal */

      /* Store info about the right fragment that we'll retrieve later:
       */
      if((status = esl_stack_CPush(pda_c, mode))    != eslOK) goto ERROR;  /* remember the mode of right child */
      if((status = esl_stack_IPush(pda_i, j))       != eslOK) goto ERROR;  /* remember the end j    */
      if((status = esl_stack_IPush(pda_i, k))       != eslOK) goto ERROR;  /* remember the subseq length k for right child */
      if((status = esl_stack_IPush(pda_i, tr->n-1)) != eslOK) goto ERROR;  /* remember the trace index of the parent B state */

      /* Determine mode of left start state */
      if     (prvmode == TRMODE_J) mode = TRMODE_J;
      else if(prvmode == TRMODE_L) mode = shmx->Lkmode[v][jp_v][dp_v]; 
      else if(prvmode == TRMODE_R) mode = TRMODE_R; /* for R mode, left child is always Right marginal */
      else if(prvmode == TRMODE_T) mode = TRMODE_R; /* for T mode, left child is always Right marginal */

      /* Deal with attaching left start state.
       */
      j = j-k;
      d = d-k;
      i = j-d+1;
   
      y = cm->cfirst[v];
      InsertTraceNodewithMode(tr, tr->n-1, TRACE_LEFT_CHILD, i, j, y, mode);
      v = y;

#if eslDEBUGLEVEL >= 2
      /* Uncomment to dump parsetree */
      /* printf("added BEGL_S, dumping parsetree (prvmode: %d mode: %d:\n", prvmode, mode); */
      /* ParsetreeDump(stdout, tr, cm, dsq); */
#endif
    } 
    else if (cm->sttype[v] == E_st || cm->sttype[v] == EL_st) {
      /* We don't trace back from an E or EL. Instead, we're done with the
       * left branch of the tree, and we try to swing over to the right
       * branch by popping a right start off the stack and attaching
       * it. If the stack is empty, then we're done with the
       * traceback altogether. This is the only way to break the
       * while (1) loop.
       */
      if (esl_stack_IPop(pda_i, &bifparent) == eslEOD) break;
      esl_stack_IPop(pda_i, &d);
      esl_stack_IPop(pda_i, &j);
      esl_stack_CPop(pda_c, &mode);
      v = tr->state[bifparent];	/* recover state index of B */
      y = cm->cnum[v];		/* find state index of right S */
      i = j-d+1;
				/* attach the S to the right */
      InsertTraceNodewithMode(tr, bifparent, TRACE_RIGHT_CHILD, i, j, y, mode);
#if eslDEBUGLEVEL >= 2
      /* Uncomment to dump parsetree */
      /* printf("added E or EL, dumping parsetree:\n"); */
      /* ParsetreeDump(stdout, tr, cm, dsq); */
#endif

      v = y;
    } 
    else {
      /* get yoffset */
      if(allow_S_trunc_end) { 
	yoffset = USED_TRUNC_END; /* nxt mode is irrelevant in this case */
      }
      else if(allow_S_local_end) { 
	yoffset = USED_EL; /* nxt mode is irrelevant in this case */
      }
      else { 
	if     (mode == TRMODE_J) yoffset = shmx->Jyshadow[v][jp_v][dp_v];
	else if(mode == TRMODE_L) yoffset = shmx->Lyshadow[v][jp_v][dp_v];
	else if(mode == TRMODE_R) yoffset = shmx->Ryshadow[v][jp_v][dp_v];
	else if(mode == TRMODE_T) { 
	  /* v==0 is a special case, must be a local begin (shmx->Tyshadow[] doesn't exist) */
	  if(v == 0) yoffset = USED_TRUNC_BEGIN; 
	  else       ESL_FAIL(eslEINVAL, errbuf, "truncation mode T for non B, not ROOT_S state");
	}
	else { 
	  ESL_FAIL(eslEINVAL, errbuf, "bogus truncation mode %d\n", mode);
	}
      }
#if eslDEBUGLEVEL >= 2
      printf("#DEBUG: v: %d std mode: %d yoffset: %d ", v, mode, yoffset);
#endif
      /* determine nxtmode, and correct yoffset */
      if     (yoffset == USED_TRUNC_BEGIN) { yoffset = USED_TRUNC_BEGIN; nxtmode = mode; } /* yoffset, mode don't change */
      else if(yoffset == USED_TRUNC_END)   { yoffset = USED_TRUNC_END; } /* nxtmode is irrelevant in this case */
      else if(yoffset == USED_EL)          { yoffset = USED_EL;        } /* nxtmode is irrelevant in this case */
      else if(yoffset >= TRMODE_R_OFFSET)  { nxtmode = TRMODE_R; yoffset -= TRMODE_R_OFFSET; }
      else if(yoffset >= TRMODE_L_OFFSET)  { nxtmode = TRMODE_L; yoffset -= TRMODE_L_OFFSET; }
      else if(yoffset >= TRMODE_J_OFFSET)  { nxtmode = TRMODE_J; yoffset -= TRMODE_J_OFFSET; }
      else                                  ESL_FAIL(eslEINVAL, errbuf, "yoffset out of bounds: %d\n", yoffset);
#if eslDEBUGLEVEL >= 2
      printf("new yoffset: %d nxtmode: %d\n", yoffset, nxtmode);
      if(mode == TRMODE_J) printf("HEYA J v: %4d j: %4d d: %4d mode: %4d yoffset: %4d nxtmode: %4d\n", v, j, d, mode, yoffset, nxtmode);
      if(mode == TRMODE_L) printf("HEYA L v: %4d j: %4d d: %4d mode: %4d yoffset: %4d nxtmode: %4d\n", v, j, d, mode, yoffset, nxtmode);
      if(mode == TRMODE_R) printf("HEYA R v: %4d j: %4d d: %4d mode: %4d yoffset: %4d nxtmode: %4d\n", v, j, d, mode, yoffset, nxtmode);
#endif
      switch (cm->sttype[v]) { 
      case  D_st:
	break;
      case MP_st:
	if ( mode == TRMODE_J )          i++;
	if ( mode == TRMODE_L && d > 0 ) i++;
	if ( mode == TRMODE_J )          j--;
	if ( mode == TRMODE_R && d > 0 ) j--;
	break;
      case ML_st:
	if ( mode == TRMODE_J )          i++;
	if ( mode == TRMODE_L && d > 0 ) i++;
	break;
      case MR_st:
	if ( mode == TRMODE_J )          j--;
	if ( mode == TRMODE_R && d > 0 ) j--;
	break;
      case IL_st:
	if ( mode == TRMODE_J )          i++;
	if ( mode == TRMODE_L && d > 0 ) i++;
	break;
      case IR_st:
	if ( mode == TRMODE_J )          j--;
	if ( mode == TRMODE_R && d > 0 ) j--;
	break;
      case  S_st:
	break;
      default: ESL_FAIL(eslEINVAL, errbuf, "bogus state type %d \n", cm->sttype[v]);
      }
      d = j-i+1;

      if (yoffset == USED_EL || yoffset == USED_TRUNC_END) 
	{	/* a local alignment end  or a truncation end */
	  if(yoffset == USED_EL) { 
	    InsertTraceNodewithMode(tr, tr->n-1, TRACE_LEFT_CHILD, i, j, cm->M, mode);
#if eslDEBUGLEVEL >= 2
            /* Uncomment to dump parsetree */
	    /* printf("added USED_EL or USED_TRUNC_END, dumping parsetree:\n"); */
	    /* ParsetreeDump(stdout, tr, cm, dsq); */
#endif
	  }
	  v = cm->M; /* now we're in EL (if USED_TRUNC_END, we act like we are) */
	}
      else if (yoffset == USED_TRUNC_BEGIN) 
	{ /* local begin; can only happen once, from root */
	  InsertTraceNodewithMode(tr, tr->n-1, TRACE_LEFT_CHILD, i, j, b, mode);
	  v = b;
	}
      else 
	{
	  mode = nxtmode;
	  y = cm->cfirst[v] + yoffset;
	  InsertTraceNodewithMode(tr, tr->n-1, TRACE_LEFT_CHILD, i, j, y, mode);
#if eslDEBUGLEVEL >= 2
          /* Uncomment to dump parsetree */
	  /* printf("STD yoffset: %d\n", yoffset); */
	  /* printf("added standard, dumping parsetree:\n"); */
	  /* ParsetreeDump(stdout, tr, cm, dsq); */
#endif
	  v    = y;
	}
    }
    /*ParsetreeDump(stdout, tr, cm, dsq);*/
  }
  esl_stack_Destroy(pda_i);  /* it should be empty; we could check; naaah. */
  esl_stack_Destroy(pda_c);  /* it should be empty; we could check; naaah. */

  if(ret_tr       != NULL) *ret_tr   = tr; else FreeParsetree(tr);
  if(ret_mode     != NULL) *ret_mode = optimal_mode;
  if(ret_sc_or_pp != NULL) *ret_sc_or_pp = do_optacc ? pp : sc;

  return eslOK;

 ERROR:
  ESL_FAIL(status, errbuf, "out of memory");
  return status; /* NEVERREACHED */
}


/* Function: cm_TrAlignSizeNeeded()
 * Date:     EPN, Thu Jan 12 10:15:08 2012
 *
 * Purpose:  Determine size in Mb required to successfully call
 *           cm_TrAlign() for a given model <cm>, sequence length
 *           <L> and alignment options in <do_sample> and <do_post>.
 *
 *           We are ignorant of any preset marginal alignment mode,
 *           because that doesn't affect how the matrices are
 *           allocated (although it can affect which cells are filled
 *           in).
 *
 *           Return <eslERANGE> if required size exceeds size_limit.
 *           
 * Args:     cm         - the covariance model
 *           errbuf     - char buffer for reporting errors
 *           L          - length of sequence 
 *           size_limit - max size in Mb for all required matrices, return eslERANGE if exceeded
 *           do_sample  - TRUE to sample a parsetree from the Inside matrix
 *           do_post    - TRUE to do posteriors
 *           ret_mxmb   - RETURN: size in Mb of required CM_TR_MX (we'll need 2 of these if do_post)
 *           ret_emxmb  - RETURN: size in Mb of required CM_TR_EMIT_MX   (0. if we won't need one) 
 *           ret_shmxmb - RETURN: size in Mb of required CM_TR_SHADOW_MX (0. if we won't need one)
 *           ret_totmb  - RETURN: size in Mb of all required matrices 
 * 
 * Returns: <eslOK> on success.
 * 
 * Throws:  <eslEINVAL> on contract violation
 *          <eslERANGE> if total size of all matrices exceeds <size_limit>
 */
int
cm_TrAlignSizeNeeded(CM_t *cm, char *errbuf, int L, float size_limit, int do_sample, int do_post,
		     float *ret_mxmb, float *ret_emxmb, float *ret_shmxmb, float *ret_totmb)
{
  int          status;
  float        totmb    = 0.;  /* total Mb required for all matrices (that must be simultaneously in memory) */
  float        mxmb     = 0.;  /* Mb required for CM_MX */
  float        emxmb    = 0.;  /* Mb required for CM_EMIT_MX */
  float        shmxmb   = 0.;  /* Mb required for CM_SHADOW_MX */

  /* we pass NULL values to the *_mx_SizeNeeded() functions because we don't care about cell counts */

  /* we will always need an Inside or CYK matrix */
  if((status = cm_tr_mx_SizeNeeded(cm, errbuf, L, NULL, NULL, NULL, NULL, &mxmb)) != eslOK) return status;
  totmb = mxmb;

  /* if calc'ing posteriors, we'll also need an Outside matrix (which
   * we'll reuse as the Posterior matrix, so only count it once) and
   * an emit matrix.
   */
  if(do_post) { 
    totmb += mxmb; 
    if((status = cm_tr_emit_mx_SizeNeeded(cm, errbuf, L, NULL, NULL, &emxmb)) != eslOK) return status;
    totmb += emxmb;
  }

  /* if we're not sampling an alignment, we'll also need a shadow
   * matrix for the traceback.
   */
  if(! do_sample) { 
    if((status = cm_tr_shadow_mx_SizeNeeded(cm, errbuf, L, NULL, NULL, NULL, NULL, NULL, NULL, NULL, &shmxmb)) != eslOK) return status;
    totmb += shmxmb;
  }

  if (ret_mxmb   != NULL) *ret_mxmb    = mxmb;
  if (ret_emxmb  != NULL) *ret_emxmb   = emxmb;
  if (ret_shmxmb != NULL) *ret_shmxmb  = shmxmb;
  if (ret_totmb  != NULL) *ret_totmb   = totmb;

#if eslDEBUGLEVEL >= 1  
  printf("#DEBUG: cm_TrAlignSizeNeeded()\n"); 
  printf("#DEBUG: \t mxmb:  %.2f\n", mxmb);
  printf("#DEBUG: \t emxmb: %.2f\n", emxmb);
  printf("#DEBUG: \t shmxmb:%.2f\n", shmxmb);
  printf("#DEBUG: \t totmb: %.2f\n", totmb);
  printf("#DEBUG: \t limit: %.2f\n", size_limit);
#endif

  if(totmb > size_limit) ESL_FAIL(eslERANGE, errbuf, "non-banded truncated alignment mxes need %.2f Mb > %.2f Mb limit.\n%s", totmb, (float) size_limit, (cm->flags & CMH_LOCAL_END) ? "Use --mxsize, -g or --notrunc." : "Use --mxsize or --notrunc.");

  return eslOK;
}

/* Function: cm_TrAlignSizeNeededHB()
 * Date:     EPN, Thu Jan 12 10:24:20 2012
 *
 * Purpose:  Determine size in Mb required to successfully call
 *           cm_TrAlignHB() for a given model <cm>, sequence length
 *           <L>, HMM bands <cm->cp9b> and alignment options 
 *           in <do_sample> and <do_post>.
 *
 *           We are ignorant of any preset marginal alignment mode,
 *           because that doesn't affect how the matrices are
 *           allocated (although it can affect which cells are filled
 *           in).
 *
 *           Return <eslERANGE> if required size exceeds size_limit.
 *           
 * Args:     cm          - the covariance model
 *           errbuf      - char buffer for reporting errors
 *           L           - length of sequence 
 *           size_limit  - max size in Mb for all required matrices, return eslERANGE if exceeded
 *           do_sample   - TRUE to sample a parsetree from the Inside matrix
 *           do_post     - TRUE to do posteriors
 *           ret_mxmb    - RETURN: size in Mb of required CM_TR_HB_MX (we'll need 2 of these if do_post)
 *           ret_emxmb   - RETURN: size in Mb of required CM_TR_HB_EMIT_MX   (0. if we won't need one) 
 *           ret_shmxmb  - RETURN: size in Mb of required CM_TR_HB_SHADOW_MX (0. if we won't need one)
 *           ret_cp9mxmb - RETURN: size in Mb of all CP9 matrices needed (fwd and possibly bck) 
 *           ret_cmtotmb - RETURN: size in Mb of all CM matrices (ret_mxmb + ret_emxmb + ret_shmxmb) 
 *           ret_totmb   - RETURN: size in Mb of all required matrices 
 * 
 * Returns: <eslOK> on success.
 * 
 * Throws:  <eslEINVAL> on contract violation
 *          <eslERANGE> if total size of all matrices exceeds <size_limit>
 */
static int
align_size_needed_hb_ex(CM_t *cm, char *errbuf, int L, float size_limit, int do_sample, int do_post, int el_banded,
		       float *ret_mxmb, float *ret_emxmb, float *ret_shmxmb, float *ret_cp9mxmb, 
                       float *ret_cmtotmb, float *ret_totmb)
{
  int          status;
  float        totmb    = 0.;  /* total Mb required for all matrices including cp9 matrices (that must be simultaneously in memory) */
  float        cmtotmb  = 0.;  /* total Mb required for all CM matrices */
  float        mxmb     = 0.;  /* Mb required for CM_MX */
  float        emxmb    = 0.;  /* Mb required for CM_EMIT_MX */
  float        shmxmb   = 0.;  /* Mb required for CM_SHADOW_MX */
  float        cp9mxmb  = 0.;  /* Mb required for two CP9_MX */

  /* we pass NULL values to the *_mx_SizeNeeded() functions because we don't care about cell counts */

  /* we will always need an Inside or CYK matrix */
  if((status = (el_banded ? cm_tr_hb_mx_SizeNeededELBanded(cm, errbuf, cm->cp9b, L, NULL, NULL, NULL, NULL, &mxmb) : cm_tr_hb_mx_SizeNeeded(cm, errbuf, cm->cp9b, L, NULL, NULL, NULL, NULL, &mxmb))) != eslOK) return status;
  cmtotmb = mxmb;

  /* if calc'ing posteriors, we'll also need an Outside matrix (which
   * we'll reuse as the Posterior matrix, so only count it once) and
   * an emit matrix.
   */
  if(do_post) { 
    cmtotmb += mxmb; 
    if((status = cm_tr_hb_emit_mx_SizeNeeded(cm, errbuf, cm->cp9b, L, NULL, NULL, &emxmb)) != eslOK) return status;
    cmtotmb += emxmb;
  }

  /* if we're not sampling an alignment, we'll also need a shadow
   * matrix for the traceback.
   */
  if(! do_sample) { 
    if((status = cm_tr_hb_shadow_mx_SizeNeeded(cm, errbuf, cm->cp9b, NULL, NULL, NULL, NULL, NULL, NULL, NULL, &shmxmb)) != eslOK) return status;
    cmtotmb += shmxmb;
  }

  /* <size_limit> (--mxsize) bounds the CM DP matrices only. Like the HMM matrices, the
   * scratch rows the HB kernels' IL/IR blocks allocate are not counted: at most a few
   * band widths of floats per row group, ~0.3% of the matrices on the inputs measured
   * (brief 26_0821-240).
   */

  cp9mxmb = SizeNeededCP9Matrix(L, cm->cp9->M, NULL, NULL);
  cp9mxmb += cp9mxmb; /* add size of bck matrix */

  totmb = cmtotmb + cp9mxmb;

  if (ret_mxmb    != NULL) *ret_mxmb    = mxmb;
  if (ret_emxmb   != NULL) *ret_emxmb   = emxmb;
  if (ret_shmxmb  != NULL) *ret_shmxmb  = shmxmb;
  if (ret_cp9mxmb != NULL) *ret_cp9mxmb = cp9mxmb;
  if (ret_cmtotmb != NULL) *ret_cmtotmb = cmtotmb;
  if (ret_totmb   != NULL) *ret_totmb   = totmb;

#if eslDEBUGLEVEL >= 1  
  printf("#DEBUG: cm_TrAlignSizeNeededHB()\n");
  printf("#DEBUG: \t mxmb:    %.2f\n", mxmb);
  printf("#DEBUG: \t emxmb:   %.2f\n", emxmb);
  printf("#DEBUG: \t shmxmb:  %.2f\n", shmxmb);
  printf("#DEBUG: \t cp9mxmb: %.2f\n", cp9mxmb);
  printf("#DEBUG: \t cmtotmb: %.2f\n", cmtotmb);
  printf("#DEBUG: \t totmb:   %.2f\n", totmb);
  printf("#DEBUG: \t limit:   %.2f\n", size_limit);
#endif

  /*printf("cm_TrAlignSizeNeededHB() returning %.2f\n", mxmb);*/

  if(cmtotmb > size_limit) ESL_FAIL(eslERANGE, errbuf, "banded trc DP mxes need %.1f>%.1f Mb (+%.1f Mb HMM mxes).\n%s", cmtotmb, (float) size_limit, cp9mxmb,
				    (! (cm->flags & CMH_LOCAL_END)) ? "Use --mxsize, --notrunc, --tau or --maxtau." : (el_banded ? "Use --mxsize, -g, --notrunc, --tau or --maxtau." : "Use --mxsize, -g or --notrunc."));
  
  return eslOK;
}

/* Function: cm_TrAlignSizeNeededHB()
 *           cm_TrAlignSizeNeededHBELBanded()
 * Incept:   EPN, Wed Oct  7 2026 (w/Claude)
 *
 * Purpose:  cm_TrAlignSizeNeededHB() counts the CM_TR_HB_MX EL (local end) deck(s) as the
 *           full [0..L][0..j] triangle, a safe over-estimate that the band
 *           derivation tau ratchets compare to <size_limit>.
 *           cm_TrAlignSizeNeededHBELBanded() counts them the way cm_tr_hb_mx_GrowTo()
 *           actually lays them out (banded, sparse EL), for choosing an
 *           engine (cmalign --mxsize engine auto-escalation, tier (a)).
 *           Arguments and returns are otherwise identical, see above.
 */
int
cm_TrAlignSizeNeededHB(CM_t *cm, char *errbuf, int L, float size_limit, int do_sample, int do_post,
                       float *ret_mxmb, float *ret_emxmb, float *ret_shmxmb, float *ret_cp9mxmb,
                       float *ret_cmtotmb, float *ret_totmb)
{
  return align_size_needed_hb_ex(cm, errbuf, L, size_limit, do_sample, do_post, FALSE,
                                 ret_mxmb, ret_emxmb, ret_shmxmb, ret_cp9mxmb, ret_cmtotmb, ret_totmb);
}
int
cm_TrAlignSizeNeededHBELBanded(CM_t *cm, char *errbuf, int L, float size_limit, int do_sample, int do_post,
                               float *ret_mxmb, float *ret_emxmb, float *ret_shmxmb, float *ret_cp9mxmb,
                               float *ret_cmtotmb, float *ret_totmb)
{
  return align_size_needed_hb_ex(cm, errbuf, L, size_limit, do_sample, do_post, TRUE,
                                 ret_mxmb, ret_emxmb, ret_shmxmb, ret_cp9mxmb, ret_cmtotmb, ret_totmb);
}

/* Function: cm_TrAlign()
 * Incept:   EPN, Sat Sep 10 12:58:09 2011
 * 
 * Purpose: Wrapper for the cm_tr_alignTb() routine - solve a full
 *           alignment problem using trCYK, truncated optimal accuracy
 *           or sampling and return the traceback and the score.
 *           
 *           Identical to cm_TrAlignHB() but HMM bands are not used here.
 * 
 *           Input arguments allow this function to be run in 6 'modes':
 *
 *           mode      returns                 arguments
 *           ----  ----------------  ----------------------------------------
 *                 tr        ppstrs  do_optacc  do_sample post_mx   ret_ppstr
 *                 ----------------  ----------------------------------------
 *              1. CYK       no      FALSE      FALSE      NULL      NULL
 *              2. CYK       yes     FALSE      FALSE     !NULL     !NULL
 *              3. Opt acc   no      TRUE       FALSE     !NULL      NULL
 *              4. Opt acc   yes     TRUE       FALSE     !NULL     !NULL
 *              5. sampled   no      FALSE      TRUE       NULL      NULL
 *              6. sampled   yes     FALSE      TRUE      !NULL     !NULL
 *
 *           CYK parsetrees are most the likely parsetree, 'Opt acc'
 *           parsetrees are Holmes/Durbin optimally accurate
 *           parsetrees, the parse that maximizes the summed posterior
 *           probability of emitted residues. A sampled parsetree
 *           is a parsetree sampled from an Inside matrix based on
 *           its probability.
 *
 *           We can enforce that the parsetree found be in a
 *           particular marginal alignment mode via a <preset_mode>
 *           value other than TRMODE_UNKNOWN. This can be useful we're
 *           called from a search/scan pipeline and a scanning
 *           truncated DP search algorithm has already determined the
 *           optimal truncation mode for the alignment, as we'll save
 *           time by only performing the required DP calculations for
 *           that mode in the DP functions we call here. In that case,
 *           <ret_mode> will necessarily be equal to <preset_mode>.
 *           Alternatively, if <preset_mode> is TRMODE_UNKNOWN then
 *           we'll determine it here and return a known mode (TRMODE_J
 *           | TRMODE_L | TRMODE_R | TRMODE_T) in <ret_mode>.
 *
 * Args:     cm          - the covariance model
 *           errbuf      - char buffer for reporting errors
 *           dsq         - the digitized sequence, 1..L
 *           L           - length of sequence 
 *           size_limit  - max number of Mb for DP matrix, if matrix is bigger return eslERANGE 
 *           preset_mode - the alignment mode to enforce, if TRMODE_UNKNOWN we determine mode here
 *           pass_idx     - pipeline pass index, indicates what truncation penalty to use
 *           do_optacc   - TRUE to not do CYK alignment, determine the Holmes/Durbin optimally 
 *                         accurate parsetree in ret_tr, requires post_mx != NULL
 *           do_sample   - TRUE to sample a parsetree from the Inside matrix
 *           mx          - the main dp matrix, only cells within bands in cm->cp9b will be valid. 
 *           shmx        - the HMM banded shadow matrix to fill in and traceback, same cells as mx are valid.
 *           post_mx     - dp matrix for posterior calculation, can be NULL only if !do_optacc
 *           emit_mx     - emit matrix to fill
 *           r           - source of randomness, must be non-NULL only if do_sample==TRUE
 *           ret_ppstr   - RETURN: posterior code 1, (pass NULL if not wanted, must be NULL if post_mx == NULL)
 *           ret_tr      - RETURN: parsetree (either optimal or sampled, pass NULL if not wanted)
 *           ret_mode    - RETURN: mode of ret_tr, will be <preset_mode> unless that was TRMODE_UNKNOWN
 *           ret_avgpp   - RETURN: avg PP of emitted residues in parsetree (CYK or optacc) if ret_ppstr == NULL, set as 0.
 *           ret_sc      - RETURN: score of the alignment in bits (Inside score if do_optacc) 
 * 
 * Returns: <eslOK> on success.
 * 
 * Throws:  <eslEINVAL> on contract violation
 *          <eslERANGE> if required CM_TR_MX for Inside/Outside/CYK/Posterior exceeds <size_limit>
 */
int
cm_TrAlign(CM_t *cm, char *errbuf, ESL_DSQ *dsq, int L, float size_limit, char preset_mode, int pass_idx,
	   int do_optacc, int do_sample, CM_TR_MX *mx, CM_TR_SHADOW_MX *shmx, CM_TR_MX *post_mx, 
	   CM_TR_EMIT_MX *emit_mx, ESL_RANDOMNESS *r, char **ret_ppstr, Parsetree_t **ret_tr, 
	   char *ret_mode, float *ret_avgpp, float *ret_sc)
{
  int          status;
  Parsetree_t *tr = NULL;
  float        sc     = 0.;
  float        avgpp  = 0.;
  float        ins_sc = 0.;
  int          do_post;
  char        *ppstr = NULL;
  int          have_ppstr;
  char         mode = TRMODE_UNKNOWN;  /* mode of tr, <ret_mode> set as this */

  have_ppstr = (ret_ppstr != NULL)       ? TRUE : FALSE;
  do_post    = (do_optacc || have_ppstr) ? TRUE : FALSE;

  /* Contract check */
  if(do_optacc && do_sample)         ESL_FAIL(eslEINCOMPAT, errbuf, "cm_TrAlign(), do_optacc and do_sample are both TRUE.");
  if(do_optacc && post_mx == NULL)   ESL_FAIL(eslEINCOMPAT, errbuf, "cm_TrAlign(), do_optacc is TRUE, but post_mx == NULL.\n");
  if(do_sample && r       == NULL)   ESL_FAIL(eslEINCOMPAT, errbuf, "cm_TrAlign(), do_sample but r is NULL.");

  /* if do_post:   fill Inside, Outside, Posterior matrices, in that order.
   * if do_sample: fill Inside and sample from it.
   */
  if(do_post || do_sample) { 
    if((status = cm_TrInsideAlign(cm, errbuf, dsq, L, size_limit, preset_mode, pass_idx, mx, &mode, &ins_sc)) != eslOK) return status;
    /* mode will equal preset_mode unless preset_mode is TRMODE_UNKNOWN, in which case it will be mode that gives max inside score  */
    if(do_sample) { 
      if((status = cm_TrStochasticParsetree(cm, errbuf, dsq, L, preset_mode, pass_idx, mx, r, &tr, &mode, &sc)) != eslOK) return status; 
      /* mode may be changed if preset_mode is TRMODE_UNKNOWN, else it will equal preset mode */
    }
    if(do_post) { /* Inside was called above, now do Outside, then Posterior */
      if((status = cm_TrOutsideAlign    (cm, errbuf, dsq, L, size_limit, mode, pass_idx, (cm->align_opts & CM_ALIGN_CHECKINOUT), post_mx, mx)) != eslOK) return status;
      if((status = cm_TrPosterior       (cm, errbuf,      L, size_limit, mode, mx, post_mx, post_mx)) != eslOK) return status;   
      if((status = cm_TrEmitterPosterior(cm, errbuf,      L, size_limit, mode, (cm->align_opts & CM_ALIGN_CHECKINOUT), post_mx, emit_mx)) != eslOK) return status;   
    }
  }
  else { 
    mode = preset_mode; /* this allows us to pass <mode> (not <preset_mode>) into cm_tr_alignT() below for all cases */
  }

  if(!do_sample) { /* if do_sample, we already have a parsetree */
    if((status = cm_tr_alignT(cm, errbuf, dsq, L, size_limit, mode, pass_idx, do_optacc, mx, shmx, emit_mx, &tr, &mode, (do_optacc) ? NULL : &sc)) != eslOK) return status;
  }
  /* --cyk with posteriors: Inside chose the mode with the full-length bonus and CYK
   * then ran in that mode, so report the CYK parse's score under the bonus too
   * (cm_tr_FullLengthBonus(); the J entry state itself was chosen without it). */
  if(do_post && (! do_optacc) && (! do_sample) && mode == TRMODE_J && tr != NULL && tr->n > 1 && cm_tr_IsFullLengthEntry(cm, tr->state[1]))
    sc += cm_tr_FullLengthBonus(cm, preset_mode);

  if(have_ppstr || do_optacc) { /* call cm_PostCode to get average PP and optionally a PP string (if have_ppstr) */
    if((status = cm_TrPostCode(cm, errbuf, L, emit_mx, tr, (have_ppstr) ? &ppstr : NULL, &avgpp)) != eslOK) return status;
  }

  if (ret_ppstr  != NULL) *ret_ppstr  = ppstr; else if(ppstr != NULL) free(ppstr);
  if (ret_tr     != NULL) *ret_tr     = tr;    else if(tr    != NULL) FreeParsetree(tr);
  if (ret_mode   != NULL) *ret_mode   = mode;
  if (ret_avgpp  != NULL) *ret_avgpp  = avgpp;
  if (ret_sc     != NULL) *ret_sc     = (do_optacc) ? ins_sc : sc;

  ESL_DPRINTF1(("#DEBUG: returning from cm_TrAlign() sc : %f\n", sc)); 
  return eslOK;
}

/* Function: cm_TrAlignHB()
 * Incept:   EPN, Thu Sep  8 08:55:26 2011
 *           EPN, Fri Oct 26 09:31:43 2007 [FastAlignHB()]
 * 
 * Purpose: Wrapper for the cm_tr_alignT_hb() routine - solve a full
 *           alignment problem using trCYK, truncated optimal accuracy
 *           or sampling and return the traceback and the score,
 *           without dividing & conquering, but by using bands on the
 *           j and d dimensions of the DP matrix.  Bands derived by
 *           HMM Forward/Backward runs. Optionally return a posterior
 *           code string.
 *           
 *           Identical to cm_TrAlign() but HMM bands are used here.
 *           See that function's 'Purpose' for more details.
 *
 * Args:     cm          - the covariance model
 *           errbuf      - char buffer for reporting errors
 *           dsq         - the digitized sequence, 1..L
 *           L           - length of sequence 
 *           size_limit  - max number of Mb for DP matrix, if matrix is bigger return eslERANGE 
 *           preset_mode - the alignment mode to enforce, if TRMODE_UNKNOWN we determine mode here
 *           pass_idx    - pipeline pass index, indicates what truncation penalty to use
 *           do_optacc   - TRUE to not do CYK alignment, determine the Holmes/Durbin optimally 
 *                         accurate parsetree in ret_tr, requires post_mx != NULL
 *           do_sample   - TRUE to sample a parsetree from the Inside matrix
 *           mx          - the main dp matrix, only cells within bands in cm->cp9b will be valid. 
 *           shmx        - the HMM banded shadow matrix to fill in and traceback, same cells as mx are valid.
 *           post_mx     - dp matrix for posterior calculation, can be NULL only if !do_optacc
 *           emit_mx     - emit matrix to fill
 *           r           - source of randomness, must be non-NULL only if do_sample==TRUE
 *           ret_ppstr   - RETURN: posterior code 1, (pass NULL if not wanted, must be NULL if post_mx == NULL)
 *           ret_ins_sc  - RETURN: if(do_optacc || ret_ppstr != NULL): inside score of sequence in bits
 *                                 else: should be NULL (inside will not be run)
 *           ret_tr      - RETURN: traceback (pass NULL if trace isn't wanted)
 *           ret_mode    - RETURN: mode of ret_tr, will be <preset_mode> unless that was TRMODE_UNKNOWN
 *           ret_sc      - RETURN: score of the alignment in bits (Inside score if do_optacc) 
 * 
 * Returns: <ret_tr>, <ret_ppstr>, <ret_sc>, see 'Args' section
 * 
 * Returns: <eslOK> on success
 * 
 * Throws:  <eslEINVAL> on contract violation
 *          <eslERANGE> if required CM_TR_HB_MX for Inside/Outside/CYK/Posterior exceeds <size_limit>
 */
int
cm_TrAlignHB(CM_t *cm, char *errbuf, ESL_DSQ *dsq, int L, float size_limit, char preset_mode, int pass_idx,
	     int do_optacc, int do_sample, CM_TR_HB_MX *mx, CM_TR_HB_SHADOW_MX *shmx, CM_TR_HB_MX *post_mx, 
	     CM_TR_HB_EMIT_MX *emit_mx, ESL_RANDOMNESS *r, char **ret_ppstr, Parsetree_t **ret_tr, 
	     char *ret_mode, float *ret_avgpp, float *ret_sc)
{
  int          status;
  Parsetree_t *tr = NULL;
  float        sc     = 0.;
  float        avgpp  = 0.;
  float        ins_sc = 0.;
  int          do_post;
  char        *ppstr = NULL;
  int          have_ppstr;
  char         mode = TRMODE_UNKNOWN;  /* mode of tr, <ret_mode> set as this */

  have_ppstr = (ret_ppstr != NULL)       ? TRUE : FALSE;
  do_post    = (do_optacc || have_ppstr) ? TRUE : FALSE;

  /* Contract check */
  if(do_optacc && do_sample)         ESL_FAIL(eslEINCOMPAT, errbuf, "cm_TrAlignHB(), do_optacc and do_sample are both TRUE.");
  if(do_optacc && post_mx == NULL)   ESL_FAIL(eslEINCOMPAT, errbuf, "cm_TrAlignHB(), do_optacc is TRUE, but post_mx == NULL.\n");
  if(do_sample && r       == NULL)   ESL_FAIL(eslEINCOMPAT, errbuf, "cm_TrAlignHB(), do_sample but r is NULL.");

  /* if do_post, fill Inside, Outside, Posterior matrices, in that order */
  /* if do_sample (and !do_post) fill Inside and sample from it */
  if(do_post || do_sample) {
    if((status = cm_TrInsideAlignHB (cm, errbuf, dsq, L, size_limit, preset_mode, pass_idx, mx, &mode, &ins_sc)) != eslOK) return status;
    /* mode will equal preset_mode unless preset_mode is TRMODE_UNKNOWN, in which case it will be mode that gives max inside score  */
    if(do_sample) {
      if((status = cm_TrStochasticParsetreeHB(cm, errbuf, dsq, L, preset_mode, pass_idx, mx, r, &tr, &mode, &sc)) != eslOK) return status;
      /* mode may be changed if preset_mode is TRMODE_UNKNOWN, else it will equal preset mode */
    }
    if(do_post) { /* Inside was called above, now do Outside, then Posterior, then EmitterPosterior */
      if((status = cm_TrOutsideAlignHB    (cm, errbuf, dsq, L, size_limit, mode, pass_idx, (cm->align_opts & CM_ALIGN_CHECKINOUT), post_mx, mx)) != eslOK) return status;
      if((status = cm_TrPosteriorHB       (cm, errbuf,      L, size_limit, mode, mx, post_mx, post_mx)) != eslOK) return status;
      if((status = cm_TrEmitterPosteriorHB(cm, errbuf,      L, size_limit, mode, (cm->align_opts & CM_ALIGN_CHECKINOUT), post_mx, emit_mx)) != eslOK) return status;
    }
  }
  else {
    mode = preset_mode; /* this allows us to pass <mode> (not <preset_mode>) into cm_tr_alignT() below for all cases */
  }

  if(!do_sample) { /* if do_sample, we already have a parsetree */
    if((status = cm_tr_alignT_hb(cm, errbuf, dsq, L, size_limit, mode, pass_idx, do_optacc, mx, shmx, emit_mx, &tr, &mode, (do_optacc) ? NULL : &sc)) != eslOK) return status;
  }
  /* --cyk with posteriors: Inside chose the mode with the full-length bonus and CYK
   * then ran in that mode, so report the CYK parse's score under the bonus too
   * (cm_tr_FullLengthBonus(); the J entry state itself was chosen without it). */
  if(do_post && (! do_optacc) && (! do_sample) && mode == TRMODE_J && tr != NULL && tr->n > 1 && cm_tr_IsFullLengthEntry(cm, tr->state[1]))
    sc += cm_tr_FullLengthBonus(cm, preset_mode);

  if(have_ppstr || do_optacc) {
    if((status = cm_TrPostCodeHB(cm, errbuf, L, emit_mx, tr, (have_ppstr) ? &ppstr : NULL, &avgpp)) != eslOK) return status;
  }

#if eslDEBUGLEVEL >= 2
  /* Uncomment to dump emitmap and parsetree */
  /* CMEmitMap_t *emap; */
  /* emap = CreateEmitMap(cm); */
  /* DumpEmitMap(stdout, emap, cm); */
  /* FreeEmitMap(emap); */
  /* ParsetreeDump(stdout, tr, cm, dsq); */
#endif

  if (ret_ppstr  != NULL) *ret_ppstr  = ppstr; else if(ppstr != NULL) free(ppstr);
  if (ret_tr     != NULL) *ret_tr     = tr;    else if(tr    != NULL) FreeParsetree(tr);
  if (ret_mode   != NULL) *ret_mode   = mode;    
  if (ret_avgpp  != NULL) *ret_avgpp  = avgpp;
  if (ret_sc     != NULL) *ret_sc     = (do_optacc) ? ins_sc : sc;

  ESL_DPRINTF1(("#DEBUG: returning from cm_TrAlignHB() sc : %f\n", sc));
  return eslOK;
}

/*****************************************************************
 * Checkpointed sqrt(M)-memory TRUNCATED HMM-banded OptAcc engine
 *
 * Brief 26_0610-029: library port of the validated standalone driver
 *   ckpttr_drv.c (027) -- checkpointed truncated Inside + Outside + fused
 *   posterior + OptAcc max-DP + mode-aware traceback, for a bps=0 (pure
 *   MATL chain) global CM in the three marginal modes that can occur there:
 *   J (joint/full), L (left/3'-trunc), R (right/5'-trunc).  T mode is
 *   provably absent at bps=0 (T is written only at B states; bps=0 has none).
 *
 * The recurrences mirror cm_TrInsideAlignHB / cm_TrOutsideAlignHB /
 * cm_TrEmitterPosteriorHB / cm_TrOptAccAlignHB / cm_tr_alignT_hb
 * cell-for-cell (FLogsum/max call order preserved) for S/IL/IR/ML/D/E in
 * global mode (no local begins/ends, no EL).  Only deck *storage* is
 * windowed (sqrt(M) per-mode seed decks + recompute), so the output (Z,
 * resolved mode, Jl/Ll/Jr/Rr emit posteriors, parsetree, per-residue PP)
 * is byte-for-byte identical to the stock cm_TrAlignHB() OptAcc path.
 *
 * Routed by the CM_ALIGN_CHECKPT align_opt; cm_CheckptTrAlignHB_Qualifies()
 * gates engagement (stock path used otherwise).  These functions do NOT
 * touch cm->trhb_mx / trhb_omx / trhb_shmx (they allocate their own
 * sqrt(M) decks); they DO grow + fill the passed truncated <emit_mx>,
 * which is the deliverable read by cm_TrPostCodeHB().
 *
 * The per-call TR_CKPT_CTX (mirroring the 028 non-truncated CKPT_CTX in
 * cm_dpalign.c) replaces the driver's file-scope statics, keeping the
 * library reentrant / thread-safe (cmalign may run multithreaded).
 *****************************************************************/

typedef struct tr_ckpt_ctx_s {
  CM_t    *cm;
  ESL_DSQ *dsq;
  int      L;
  int      M;
  int     *jmin, *jmax, *imin, *imax;
  int    **hdmin, **hdmax;
  int     *Jv, *Lv, *Rv, *Tv;  /* [v] cp9b Jvalid/Lvalid/Rvalid/Tvalid           */
  int      fill_L, fill_R, fill_T; /* fill L/R/T modes? (both TRUE during Inside,
                                * then narrowed to the resolved mode for B/OA/TB) */
  /* rung-4 (R4.2a): per-B-state pins from the trunc-D&C parse.  Indexed by B
   * state v.  kind: 0=unreached (planes IMPOSSIBLE), 1=INTERIOR (k*=kpin[v]),
   * 2=LEFT_FULL (right child empty, whole span on left), 3=RIGHT_FULL (left
   * child empty, whole span on right).  The single pinned B-combine is
   * P_bmode[v] += P_lmode[y][..] + P_rmode[z][..].                            */
  int     *bkind;              /* [v] pin kind for B states (see above)         */
  int     *kpin;              /* [v] right-fragment length k* (INTERIOR)       */
  char    *bbmode, *blmode, *brmode; /* [v] B/left-child/right-child modes      */
  float   *g_pty;              /* [v] global truncation penalty for this pass    */
  char     preset_mode;        /* resolved alignment mode (Outside/OptAcc init)  */
  float  **Jl_pp, **Ll_pp;     /* alias to emit_mx->Jl_pp / Ll_pp (left emit)    */
  float  **Jr_pp, **Rr_pp;     /* alias to emit_mx->Jr_pp / Rr_pp (right emit)   */
  int64_t *deck_nc;            /* [v] number of cells in deck v                  */
  int     *deck_njr;           /* [v] number of j-rows in deck v (jmax-jmin+1)   */
  int64_t  cur_bytes;          /* live CM-DP cell bytes (working-set tracking)   */
  int64_t  peak_bytes;         /* high-water mark of cur_bytes                   */
  /* R-L.3: EL (local-end) support, all NULL/0 unless CMH_LOCAL_END.  Per 060's
   * finding, truncated EL is per-marginal-mode and does NOT couple across
   * modes: Forward is a fixed ramp (no deck, per mode); Outside/OptAcc each
   * need their own banded EL deck per mode (J/L/R), mirroring the 028/R-L.2
   * non-trunc elbeta/elalpha recipe 3x.  Banding: row r (the EL-state's own
   * (j,d) as read via the mode's own row/col shift) stores d=0..eldmax[r]. */
  int      have_el;            /* TRUE iff cm->flags & CMH_LOCAL_END             */
  float    el_selfsc;          /* cm->el_selfsc (EL self-loop emit score)        */
  float   *el_esc;             /* [0..M-1] J-mode all-deletes-to-E score (DZero) */
  float    el_endsc;           /* the (shared) v->EL transition score            */
  int     *Jeldmax, *Leldmax, *Reldmax;      /* [0..L] per-mode EL row d-upper-edge */
  float  **Jelbeta,  **Lelbeta,  **Relbeta;  /* [0..L][0..eldmax[r]] Outside EL decks (Step B) */
  float  **Jelalpha, **Lelalpha, **Relalpha; /* [0..L][0..eldmax[r]] OptAcc EL prefix-sums (Step OA/TB) */
  float   *ilsc;               /* [0..2*(L+1)-1] IL scratch rows (J, L) for the OptAcc/CYK deck helpers, allocated on first use (brief 26_0821-240) */
  char    *ilsh;               /* [0..2*(L+1)-1] their shadow codes */
  float   *ioterm;             /* [0..ILIR_NROWS*io_tpr-1][0..io_maxdw-1] IL/IR term rows for the Inside/Outside deck helpers, allocated on first use (brief 26_0821-249) */
  float  **ioptr;              /* [0..(2*ILIR_NROWS+1)*io_tpr-1] Outside: each row's J, then L term rows, then the current row's R term rows */
  int     *ioint;              /* [0..(4*ILIR_NROWS+2)*io_tpr-1] their dp_v ranges */
  int      io_tpr;             /* max number of term rows per row j: max(3 * max pnum, 2 * MAXCONNECT) */
  int      io_maxdw;           /* largest d band width of any state at any j, the length of a term row */
  int64_t  io_bytes;           /* bytes of ioterm/ioptr/ioint, counted in cur_bytes while allocated */
  int     *io_vhdn, *io_vhdx;  /* [0..L] Outside deck: v's d band limits at each j, allocated on first use */
} TR_CKPT_CTX;

/* Function: trckpt_io_scratch(), trckpt_io_bands(), trckpt_io_free()
 * Date:     EPN, Thu Dec 31 2026 (w/Claude)
 *
 * Purpose:  trckpt_io_scratch() allocates, on first use, the term rows
 *           and their index arrays used by the IL/IR blocks of
 *           trckpt_tr_inside_deck() and trckpt_tr_outside_deck(), sized
 *           from the bands of this call; trckpt_io_bands() allocates
 *           Outside's per-j d band arrays (io_vhdn, io_vhdx). Both are
 *           counted in cur_bytes/peak_bytes like the other checkpoint
 *           scratch and, like the HB kernels' IL/IR scratch, not
 *           against --mxsize. trckpt_io_free() frees both; callers free
 *           them after their last Inside/Outside deck (a later deck call
 *           would allocate them again) and at cleanup (brief
 *           26_0821-249).
 */
static void
trckpt_io_scratch(TR_CKPT_CTX *cx)
{
  int     v, maxpnum = 1;
  int64_t nterm, nptr, nint;

  if (cx->ioterm != NULL) return;
  for (v = 0; v < cx->cm->M; v++) maxpnum = ESL_MAX(maxpnum, cx->cm->pnum[v]);
  cx->io_tpr   = ESL_MAX(3 * maxpnum, 2 * MAXCONNECT);
  cx->io_maxdw = ilir_max_dband(cx->cm->cp9b, cx->cm->M);
  nterm = (int64_t) ILIR_NROWS * cx->io_tpr * cx->io_maxdw;
  nptr  = (int64_t) (2 * ILIR_NROWS + 1) * cx->io_tpr;
  nint  = (int64_t) (4 * ILIR_NROWS + 2) * cx->io_tpr;
  cx->ioterm = malloc(sizeof(float)   * nterm);
  cx->ioptr  = malloc(sizeof(float *) * nptr);
  cx->ioint  = malloc(sizeof(int)     * nint);
  if (cx->ioterm == NULL || cx->ioptr == NULL || cx->ioint == NULL) cm_Fail("trckpt_io_scratch(): out of memory");
  cx->io_bytes   = (int64_t) sizeof(float) * nterm + (int64_t) sizeof(float *) * nptr + (int64_t) sizeof(int) * nint;
  cx->cur_bytes += cx->io_bytes;
  if (cx->cur_bytes > cx->peak_bytes) cx->peak_bytes = cx->cur_bytes;
}
static void
trckpt_io_bands(TR_CKPT_CTX *cx)
{
  if (cx->io_vhdn != NULL) return;
  cx->io_vhdn = malloc(sizeof(int) * 2 * (cx->L+1));
  if (cx->io_vhdn == NULL) cm_Fail("trckpt_io_bands(): out of memory");
  cx->io_vhdx    = cx->io_vhdn + (cx->L+1);
  cx->cur_bytes += (int64_t) sizeof(int) * 2 * (cx->L+1);
  if (cx->cur_bytes > cx->peak_bytes) cx->peak_bytes = cx->cur_bytes;
}
static void
trckpt_io_free(TR_CKPT_CTX *cx)
{
  if (cx->ioterm  != NULL) cx->cur_bytes -= cx->io_bytes;
  if (cx->io_vhdn != NULL) cx->cur_bytes -= (int64_t) sizeof(int) * 2 * (cx->L+1);
  free(cx->ioterm); free(cx->ioptr); free(cx->ioint); free(cx->io_vhdn);
  cx->ioterm = NULL; cx->ioptr = NULL; cx->ioint = NULL; cx->io_vhdn = NULL; cx->io_vhdx = NULL; cx->io_bytes = 0;
}

/* deck = float** of j-rows; row[0] is the start of the contiguous cell block. */
static float **
trckpt_deck_alloc(TR_CKPT_CTX *cx, int v)
{
  int     njr = cx->deck_njr[v];
  int64_t nc  = cx->deck_nc[v];
  float **row = malloc(sizeof(float*) * (njr > 0 ? njr : 1));
  float  *mem = malloc(sizeof(float)  * (nc  > 0 ? nc  : 1));
  int64_t off = 0;
  int     jp;
  CP9Bands_t *cp9b = cx->cm->cp9b;
  if (row == NULL || mem == NULL) cm_Fail("trckpt_deck_alloc OOM v=%d", v);
  row[0] = mem; /* ensure row[0]==mem even when njr==0 (so free(row[0]) is valid) */
  for (jp = 0; jp < njr; jp++) {
    int w = hd_max(cp9b, v, jp) - hd_min(cp9b, v, jp) + 1;
    row[jp] = mem + off;
    if (w < 0) w = 0;
    off += w;
  }
  cx->cur_bytes += nc * (int64_t)sizeof(float);
  if (cx->cur_bytes > cx->peak_bytes) cx->peak_bytes = cx->cur_bytes;
  return row;
}
static void
trckpt_deck_free(TR_CKPT_CTX *cx, int v, float **row)
{
  if (row == NULL) return;
  free(row[0]);
  free(row);
  cx->cur_bytes -= cx->deck_nc[v] * (int64_t)sizeof(float);
}
static void
trckpt_deck_init_impossible(TR_CKPT_CTX *cx, int v, float **row)
{
  if (cx->deck_nc[v] > 0) esl_vec_FSet(row[0], (int) cx->deck_nc[v], IMPOSSIBLE);
}
/* char deck (yshadow), same row layout as a float deck */
static char **
trckpt_cdeck_alloc(TR_CKPT_CTX *cx, int v)
{
  int     njr = cx->deck_njr[v];
  int64_t nc  = cx->deck_nc[v];
  char  **row = malloc(sizeof(char*) * (njr > 0 ? njr : 1));
  char   *mem = malloc(sizeof(char)  * (nc  > 0 ? nc  : 1));
  int64_t off = 0;
  int     jp;
  CP9Bands_t *cp9b = cx->cm->cp9b;
  if (row == NULL || mem == NULL) cm_Fail("trckpt_cdeck_alloc OOM v=%d", v);
  row[0] = mem;
  for (jp = 0; jp < njr; jp++) {
    int w = hd_max(cp9b, v, jp) - hd_min(cp9b, v, jp) + 1;
    row[jp] = mem + off;
    if (w < 0) w = 0;
    off += w;
  }
  cx->cur_bytes += nc * (int64_t)sizeof(char);
  if (cx->cur_bytes > cx->peak_bytes) cx->peak_bytes = cx->cur_bytes;
  return row;
}
static void
trckpt_cdeck_free(TR_CKPT_CTX *cx, int v, char **row)
{
  if (row == NULL) return;
  free(row[0]);
  free(row);
  cx->cur_bytes -= cx->deck_nc[v] * (int64_t)sizeof(char);
}

/* ---- R-L.3 EL (local-end) deck helpers, per marginal mode ------------- *
 * Mirrors the 028/R-L.2 non-trunc ckpt_el_* recipe (cm_dpalign.c), banding
 * the upper d-edge of the (non-banded-in-stock) EL-state decks to eldmax[r].
 * Per-mode row/col geometry (verified against cm_TrOutsideAlignHB / cm_Tr
 * OptAccAlignHB's own v->EL loops, cm_dpalign_trunc.c ~11262-11390 / ~8486-
 * 8867): mode J and R shift the row by sdr (r = v's j - sdr); mode L does
 * not shift the row (r = v's j).  The d-offset uses sd for J, sdl for L,
 * sdr for R -- i.e. each mode's OWN StateDelta variant, matching the mode's
 * emission geometry (J deletes sd, L-only deletes sdl, R-only deletes sdr). */
static void
trckpt_el_compute_dmax(TR_CKPT_CTX *cx, char mode, int *eldmax)
{
  CM_t *cm = cx->cm;
  CP9Bands_t *cp9b = cx->cm->cp9b;
  int   L = cx->L, M = cx->M;
  int   v, jp, r;
  int  *Xv = (mode == TRMODE_J) ? cx->Jv : (mode == TRMODE_L) ? cx->Lv : cx->Rv;
  int   fill = (mode == TRMODE_J) ? TRUE : (mode == TRMODE_L) ? cx->fill_L : cx->fill_R;
  for (r = 0; r <= L; r++) eldmax[r] = -1;
  if (! fill) return;
  for (v = 0; v < M; v++) {
    if (! Xv[v]) continue;
    if (! NOT_IMPOSSIBLE(cm->endsc[v])) continue;
    int sd  = StateDelta(cm->sttype[v]);
    int sdl = StateLeftDelta(cm->sttype[v]);
    int sdr = StateRightDelta(cm->sttype[v]);
    int dsh = (mode == TRMODE_J) ? sd : (mode == TRMODE_L) ? sdl : sdr;
    int rsh = (mode == TRMODE_L) ? 0  : sdr;
    int njr = cx->deck_njr[v];
    for (jp = 0; jp < njr; jp++) {
      int j_band = cx->jmin[v] + jp;   /* v's own j */
      r = j_band - rsh;                /* EL-row */
      if (r < 0 || r > L) continue;
      int dmax_here = hd_max(cp9b, v, jp) - dsh;
      if (dmax_here > r)        dmax_here = r;   /* d <= j on the EL diagonal */
      if (dmax_here > eldmax[r]) eldmax[r] = dmax_here;
    }
  }
}

/* Allocate a banded EL deck [0..L][0..eldmax[r]] (NULL rows where eldmax<0),
 * initialized to IMPOSSIBLE; account its cells in the working-set tracker. */
static float **
trckpt_el_deck_alloc(TR_CKPT_CTX *cx, int *eldmax)
{
  int     L = cx->L, r, d;
  float **deck = malloc(sizeof(float *) * (L+1));
  if (deck == NULL) cm_Fail("trckpt_el_deck_alloc OOM");
  for (r = 0; r <= L; r++) {
    if (eldmax[r] < 0) { deck[r] = NULL; continue; }
    int n = eldmax[r] + 1;
    deck[r] = malloc(sizeof(float) * n);
    if (deck[r] == NULL) cm_Fail("trckpt_el_deck_alloc OOM row %d", r);
    for (d = 0; d < n; d++) deck[r][d] = IMPOSSIBLE;
    cx->cur_bytes += (int64_t) n * (int64_t)sizeof(float);
  }
  if (cx->cur_bytes > cx->peak_bytes) cx->peak_bytes = cx->cur_bytes;
  return deck;
}
static void
trckpt_el_deck_free(TR_CKPT_CTX *cx, int *eldmax, float **deck)
{
  int L = cx->L, r;
  if (deck == NULL) return;
  for (r = 0; r <= L; r++) {
    if (deck[r] != NULL) { cx->cur_bytes -= (int64_t)(eldmax[r]+1) * (int64_t)sizeof(float); free(deck[r]); }
  }
  free(deck);
}

/* Precompute cx->el_esc[0..M-1] (J-mode all-deletes-to-E path score) +
 * cx->el_endsc, mirroring cm_InitializeOptAccShadowDZeroHB's have_el branch
 * (cm_dpalign.c:7817-7910, the SAME function stock cm_TrOptAccAlignHB calls
 * for its J-mode DZero init, cm_dpalign_trunc.c:7955-ish).  J-mode only: L/R
 * modes use a different d<2 boundary (USED_TRUNC_END), no EL-vs-delete
 * comparison.  Caller allocs cx->el_esc[M]. */
static void
trckpt_el_compute_esc(TR_CKPT_CTX *cx)
{
  CM_t *cm = cx->cm;
  int   M = cx->M, v;
  esl_vec_FSet(cx->el_esc, M, IMPOSSIBLE);
  v = 0; while (v < M && ! NOT_IMPOSSIBLE(cm->endsc[v])) v++;
  cx->el_endsc = (v < M) ? cm->endsc[v] : IMPOSSIBLE;
  for (v = M-1; v >= 0; v--) {
    if (! cx->Jv[v]) continue;
    if (cm->sttype[v] == E_st) { cx->el_esc[v] = 0.; }
    else {
      int y = cm->cfirst[v];
      while (StateDelta(cm->sttype[y]) != 0) y++;
      cx->el_esc[v] = cx->el_esc[y] + cm->tsc[v][y - cm->cfirst[v]];
    }
  }
}

/* Truncated Inside deck v (modes J/L/R), bps=0 global no-EL.  Mirrors
 * cm_TrInsideAlignHB recurrence + FLogsum order for E / IL,ML / IR,MR /
 * D,S.  Reads child decks from block stores (Jba/Lba/Rba) or checkpoint
 * seeds (Jck/Lck/Rck).  cx->fill_L / cx->fill_R are TRUE during Inside. */
static void
trckpt_tr_inside_deck(TR_CKPT_CTX *cx, int v,
                      float ***Jba, float ***Lba, float ***Rba,
                      float ***Jck, float ***Lck, float ***Rck)
{
#define JA(vv) (Jba[vv] ? Jba[vv] : (Jck ? Jck[vv] : NULL))
#define LA(vv) (Lba[vv] ? Lba[vv] : (Lck ? Lck[vv] : NULL))
#define RA(vv) (Rba[vv] ? Rba[vv] : (Rck ? Rck[vv] : NULL))
  CM_t *cm = cx->cm;
  ESL_DSQ *dsq = cx->dsq;
  int   *jmin = cx->jmin, *jmax = cx->jmax;
  CP9Bands_t *cp9b = cx->cm->cp9b;
  int   *Jv = cx->Jv, *Lv = cx->Lv, *Rv = cx->Rv;
  int    fill_L = cx->fill_L, fill_R = cx->fill_R;
  float **Jav = Jba[v];
  float **Lav = Lba[v];
  float **Rav = Rba[v];
  float const *esc_v = cm->oesc[v];
  float const *tsc_v = cm->tsc[v];
  float const *lmesc_v = cm->lmesc[v];  /* rung-4: marginal MP left  emit scores */
  float const *rmesc_v = cm->rmesc[v];  /* rung-4: marginal MP right emit scores */
  int sd  = StateDelta(cm->sttype[v]);
  int sdr = StateRightDelta(cm->sttype[v]);
  int sdl = StateLeftDelta(cm->sttype[v]);  /* rung-4: for MP (sdl=1) */
  int j, d, i, y, yoffset, jp_v, dp_v, jp_y, jp_y_sdr, dp_y, dp_y_sd, j_sdr;
  int dp_y_sdr, dp_y_sdl;                   /* rung-4: MP R/L child d-offsets */
  int yvalidA[MAXCONNECT], yvalid_ct, yvalid_idx;
  int do_J_v = Jv[v], do_L_v = (Lv[v] && fill_L), do_R_v = (Rv[v] && fill_R);
  int do_J_y, do_L_y, do_R_y;

  if (do_J_v) trckpt_deck_init_impossible(cx, v, Jav);
  if (do_L_v) trckpt_deck_init_impossible(cx, v, Lav);
  if (do_R_v) trckpt_deck_init_impossible(cx, v, Rav);

  /* R-L.3 EL: re-init this state's deck(s) if a local end from v is allowed,
   * per mode (J: sd, L: sdl, R: sdr).  Fixed ramp, no alpha[cm->M] deck read
   * (mirrors cm_TrInsideAlignHB:6432-6478, "fills the EL deck only for
   * completeness").  Placed before the per-state recurrence so children
   * FLogsum onto, and emissions add to, this EL base -- exactly as stock. */
  if (cx->have_el && NOT_IMPOSSIBLE(cm->endsc[v])) {
    if (do_J_v && Jv[cx->M]) {
      for (j = jmin[v]; j <= jmax[v]; j++) {
        jp_v = j - jmin[v];
        if (hd_min(cp9b, v, jp_v) >= sd) { d = hd_min(cp9b, v, jp_v); dp_v = 0; }
        else                      { d = sd; dp_v = sd - hd_min(cp9b, v, jp_v); }
        for (; d <= hd_max(cp9b, v, jp_v); dp_v++, d++)
          Jav[jp_v][dp_v] = cx->el_selfsc * (d - sd) + cm->endsc[v];
      }
    }
    if (do_L_v && Lv[cx->M]) {
      for (j = jmin[v]; j <= jmax[v]; j++) {
        jp_v = j - jmin[v];
        if (hd_min(cp9b, v, jp_v) >= sdl) { d = hd_min(cp9b, v, jp_v); dp_v = 0; }
        else                       { d = sdl; dp_v = sdl - hd_min(cp9b, v, jp_v); }
        for (; d <= hd_max(cp9b, v, jp_v); dp_v++, d++)
          Lav[jp_v][dp_v] = cx->el_selfsc * (d - sdl) + cm->endsc[v];
      }
    }
    if (do_R_v && Rv[cx->M]) {
      for (j = jmin[v]; j <= jmax[v]; j++) {
        jp_v = j - jmin[v];
        if (hd_min(cp9b, v, jp_v) >= sdr) { d = hd_min(cp9b, v, jp_v); dp_v = 0; }
        else                       { d = sdr; dp_v = sdr - hd_min(cp9b, v, jp_v); }
        for (; d <= hd_max(cp9b, v, jp_v); dp_v++, d++)
          Rav[jp_v][dp_v] = cx->el_selfsc * (d - sdr) + cm->endsc[v];
      }
    }
  }

  if (cm->sttype[v] == E_st) {
    for (j = jmin[v]; j <= jmax[v]; j++) { jp_v = j - jmin[v];
      if (do_J_v) Jav[jp_v][0] = 0.;
      if (do_L_v) Lav[jp_v][0] = 0.;
      if (do_R_v) Rav[jp_v][0] = 0.;
    }
    return;
  }
  if (StateIsDetached(cm, v)) return; /* leave IMPOSSIBLE */

  if (cm->sttype[v] == ML_st || cm->sttype[v] == MR_st) {
    /* ML and MR cannot self transit, so use the for y { for j { for d } }
     * order (as the stock HB kernels do): each cell sees its children in
     * the same order as in the for j { for d { for y } } order still used
     * for IL/IR, and the emission and floor are applied after all children,
     * so the result is identical (brief 26_0821-236). The J deck and the
     * deck in which v emits (L for ML, R for MR) use j-sdr and d-sd in y;
     * the deck in which v is silent uses j and d.
     */
    int    is_ml  = (cm->sttype[v] == ML_st) ? TRUE : FALSE;
    int    do_E_v = is_ml ? do_L_v : do_R_v, do_S_v = is_ml ? do_R_v : do_L_v, do_E_y, do_S_y;
    float **Eav   = is_ml ? Lav : Rav, **Sav = is_ml ? Rav : Lav;
    float **Jay, **Eay, **Say;
    float  tsc;
    int    jn, jx, dn, dx, dpn, dpx, hdn_v, hdx_v, hdn_y, hdx_y;
    for (yoffset = 0; yoffset < cm->cnum[v]; yoffset++) {
      y = cm->cfirst[v] + yoffset;
      tsc = tsc_v[yoffset];
      do_J_y = Jv[y];
      do_E_y = is_ml ? (Lv[y] && fill_L) : (Rv[y] && fill_R);
      do_S_y = is_ml ? (Rv[y] && fill_R) : (Lv[y] && fill_L);
      Jay = JA(y); Eay = is_ml ? LA(y) : RA(y); Say = is_ml ? RA(y) : LA(y);
      if ((do_J_v && do_J_y) || (do_E_v && do_E_y)) {
        jn = ESL_MAX(jmin[v], jmin[y] + sdr); jx = ESL_MIN(jmax[v], jmax[y] + sdr);
        for (j = jn; j <= jx; j++) {
          jp_v = j - jmin[v]; jp_y = j - jmin[y] - sdr;
          hdn_v = hd_min(cp9b, v, jp_v); hdx_v = hd_max(cp9b, v, jp_v);
          hdn_y = hd_min(cp9b, y, jp_y); hdx_y = hd_max(cp9b, y, jp_y);
          dn = ESL_MAX(hdn_v, hdn_y + sd); dx = ESL_MIN(hdx_v, hdx_y + sd);
          dpn = dn - hdn_v; dpx = dx - hdn_v; dp_y = dn - hdn_y - sd;
          for (dp_v = dpn; dp_v <= dpx; dp_v++, dp_y++) {
            if (do_J_v && do_J_y) { Jav[jp_v][dp_v] = FLogsum(Jav[jp_v][dp_v], Jay[jp_y][dp_y] + tsc); }
            if (do_E_v && do_E_y) { Eav[jp_v][dp_v] = FLogsum(Eav[jp_v][dp_v], Eay[jp_y][dp_y] + tsc); }
          }
        }
      }
      if (do_S_v && (do_J_y || do_S_y)) {
        jn = ESL_MAX(jmin[v], jmin[y]); jx = ESL_MIN(jmax[v], jmax[y]);
        for (j = jn; j <= jx; j++) {
          jp_v = j - jmin[v]; jp_y = j - jmin[y];
          hdn_v = hd_min(cp9b, v, jp_v); hdx_v = hd_max(cp9b, v, jp_v);
          hdn_y = hd_min(cp9b, y, jp_y); hdx_y = hd_max(cp9b, y, jp_y);
          dn = ESL_MAX(hdn_v, hdn_y); dx = ESL_MIN(hdx_v, hdx_y);
          dpn = dn - hdn_v; dpx = dx - hdn_v; dp_y = dn - hdn_y;
          for (dp_v = dpn; dp_v <= dpx; dp_v++, dp_y++) {
            if (do_J_y) { Sav[jp_v][dp_v] = FLogsum(Sav[jp_v][dp_v], Jay[jp_y][dp_y] + tsc); }
            if (do_S_y) { Sav[jp_v][dp_v] = FLogsum(Sav[jp_v][dp_v], Say[jp_y][dp_y] + tsc); }
          }
        }
      }
    }
    for (j = jmin[v]; j <= jmax[v]; j++) {
      jp_v = j - jmin[v]; hdn_v = hd_min(cp9b, v, jp_v); hdx_v = hd_max(cp9b, v, jp_v);
      i = j - hdn_v + 1;
      for (d = hdn_v, dp_v = 0; d <= hdx_v; d++, dp_v++, i--) {
        float esc = is_ml ? esc_v[dsq[i]] : esc_v[dsq[j]];
        if (do_J_v) { Jav[jp_v][dp_v] += esc; Jav[jp_v][dp_v] = ESL_MAX(Jav[jp_v][dp_v], IMPOSSIBLE); }
        if (do_E_v) {
          Eav[jp_v][dp_v] = (d >= 2) ? Eav[jp_v][dp_v] + esc : esc;
          Eav[jp_v][dp_v] = ESL_MAX(Eav[jp_v][dp_v], IMPOSSIBLE);
        }
        if (do_S_v) Sav[jp_v][dp_v] = ESL_MAX(Sav[jp_v][dp_v], IMPOSSIBLE);
      }
    }
    return;
  }

  if (cm->sttype[v] == IL_st) {
    /* IL states can self transit: in the J and L decks a cell (j,d)
     * depends on (j,d-1). As in cm_TrInsideAlignHB(): for each j, the
     * other children's terms go into term rows (for y { for d { } }),
     * then each cell's FLogsum()s are done in a serial pass over d in
     * the old order, with the self term at its place among the
     * children, so the result is identical to the old for j { for d {
     * for y { } } } order. The serial passes of up to ILIR_NROWS rows
     * are interleaved. The R deck has no self transition, so there each
     * child is FLogsum'd into the cells directly (brief 26_0821-249).
     */
    int    j0, nr, r, k, maxw, yself_idx, vhdn, vhdx, dn, dx, dpn, dpx;
    int    yhdnA[MAXCONNECT], yhdxA[MAXCONNECT];
    int    rhdn[ILIR_NROWS], rw[ILIR_NROWS], rself[ILIR_NROWS];
    int    rnJ[ILIR_NROWS], rnL[ILIR_NROWS], rsJ[ILIR_NROWS], rsL[ILIR_NROWS];
    float *rJ[ILIR_NROWS][MAXCONNECT], *rL[ILIR_NROWS][MAXCONNECT];
    int    rJn[ILIR_NROWS][MAXCONNECT], rJx[ILIR_NROWS][MAXCONNECT], rLn[ILIR_NROWS][MAXCONNECT], rLx[ILIR_NROWS][MAXCONNECT];
    float  tsc_self = 0., sc;
    float **Jay, **Lay, **Ray;
    int    maxdw;
    float *termA;

    trckpt_io_scratch(cx);
    maxdw = cx->io_maxdw;
    termA = cx->ioterm;
    for (j0 = jmin[v]; j0 <= jmax[v]; j0 += nr) {
      nr   = ESL_MIN(ILIR_NROWS, jmax[v] - j0 + 1);
      maxw = 0;
      for (r = 0; r < nr; r++) {
        j    = j0 + r;
        jp_v = j - jmin[v];
        yvalid_ct = 0; yself_idx = -1; j_sdr = j - sdr;
        vhdn = hd_min(cp9b, v, jp_v);
        vhdx = hd_max(cp9b, v, jp_v);
        rhdn[r] = vhdn;
        rw[r]   = vhdx - vhdn + 1;
        maxw    = ESL_MAX(maxw, rw[r]);
        for (y = cm->cfirst[v], yoffset = 0; y < (cm->cfirst[v] + cm->cnum[v]); y++, yoffset++)
          if ((j_sdr) >= jmin[y] && ((j_sdr) <= jmax[y])) {
            if (y == v) yself_idx = yvalid_ct;
            yhdnA[yvalid_ct] = hd_min(cp9b, y, j_sdr - jmin[y]); yhdxA[yvalid_ct] = hd_max(cp9b, y, j_sdr - jmin[y]); yvalidA[yvalid_ct++] = yoffset;
          }
        rself[r] = (yself_idx >= 0) ? TRUE : FALSE;
        if (yself_idx >= 0) tsc_self = tsc_v[yvalidA[yself_idx]];
        rnJ[r] = rnL[r] = rsJ[r] = rsL[r] = 0;
        for (yvalid_idx = 0; yvalid_idx < yvalid_ct; yvalid_idx++) {
          if (yvalid_idx == yself_idx) { rsJ[r] = rnJ[r]; rsL[r] = rnL[r]; continue; } /* the self term goes after rs{J,L}[r] terms */
          yoffset = yvalidA[yvalid_idx];
          y = cm->cfirst[v] + yoffset;
          do_J_y = Jv[y]; do_L_y = (Lv[y] && fill_L); do_R_y = (Rv[y] && fill_R);
          Jay = JA(y); Lay = LA(y); Ray = RA(y);
          jp_y_sdr = j - jmin[y] - sdr;
          /* J and L: vhdn <= d <= vhdx and yhdn <= d-sd <= yhdx */
          dn = ESL_MAX(vhdn, yhdnA[yvalid_idx] + sd);
          dx = ESL_MIN(vhdx, yhdxA[yvalid_idx] + sd);
          if (dn <= dx) {
            dpn = dn - vhdn; dpx = dx - vhdn; dp_y_sd = dn - sd - yhdnA[yvalid_idx];
            ESL_DASSERT1((dpx - dpn < maxdw && rnJ[r] + rnL[r] < 2 * MAXCONNECT));
            if (do_J_v && do_J_y) {
              k = r * 2 * MAXCONNECT + rnJ[r] + rnL[r];
              ilir_termrow(termA + (int64_t) k * maxdw + dpn, Jay[jp_y_sdr] + dp_y_sd, dpx-dpn+1, tsc_v[yoffset]);
              rJ[r][rnJ[r]] = termA + (int64_t) k * maxdw; rJn[r][rnJ[r]] = dpn; rJx[r][rnJ[r]] = dpx; rnJ[r]++;
            }
            if (do_L_v && do_L_y) {
              k = r * 2 * MAXCONNECT + rnJ[r] + rnL[r];
              ilir_termrow(termA + (int64_t) k * maxdw + dpn, Lay[jp_y_sdr] + dp_y_sd, dpx-dpn+1, tsc_v[yoffset]);
              rL[r][rnL[r]] = termA + (int64_t) k * maxdw; rLn[r][rnL[r]] = dpn; rLx[r][rnL[r]] = dpx; rnL[r]++;
            }
          }
          /* R: IL is silent in R mode, so d and dp_y, not d-sd */
          if (do_R_v && (do_J_y || do_R_y)) {
            dn = ESL_MAX(vhdn, yhdnA[yvalid_idx]);
            dx = ESL_MIN(vhdx, yhdxA[yvalid_idx]);
            if (dn <= dx) {
              dpn = dn - vhdn; dp_y = dn - yhdnA[yvalid_idx];
              if (do_J_y) ilir_rowlogsum(Rav[jp_v] + dpn, Jay[jp_y_sdr] + dp_y, dx-dn+1, tsc_v[yoffset]);
              if (do_R_y) ilir_rowlogsum(Rav[jp_v] + dpn, Ray[jp_y_sdr] + dp_y, dx-dn+1, tsc_v[yoffset]);
            }
          }
        }
        if (do_R_v) for (dp_v = 0; dp_v < rw[r]; dp_v++) Rav[jp_v][dp_v] = ESL_MAX(Rav[jp_v][dp_v], IMPOSSIBLE);
      }
      /* J and L: the serial passes over d of the nr rows, interleaved */
      if (do_J_v || do_L_v) {
        for (dp_v = 0; dp_v < maxw; dp_v++) {
          for (r = 0; r < nr; r++) {
            if (dp_v >= rw[r]) continue;
            j    = j0 + r;
            jp_v = j - jmin[v];
            d    = rhdn[r] + dp_v;
            i    = j - d + 1;
            if (do_J_v) {
              sc = Jav[jp_v][dp_v];
              for (k = 0; k < rnJ[r]; k++) {
                if (k == rsJ[r] && rself[r] && dp_v > 0) sc = FLogsum(sc, Jav[jp_v][dp_v-1] + tsc_self); /* d-sd is in v's band only if dp_v > 0 */
                if (dp_v >= rJn[r][k] && dp_v <= rJx[r][k]) sc = FLogsum(sc, rJ[r][k][dp_v]);
              }
              if (rsJ[r] == rnJ[r] && rself[r] && dp_v > 0) sc = FLogsum(sc, Jav[jp_v][dp_v-1] + tsc_self);
              sc += esc_v[dsq[i]];
              Jav[jp_v][dp_v] = ESL_MAX(sc, IMPOSSIBLE);
            }
            if (do_L_v) {
              sc = Lav[jp_v][dp_v];
              for (k = 0; k < rnL[r]; k++) {
                if (k == rsL[r] && rself[r] && dp_v > 0) sc = FLogsum(sc, Lav[jp_v][dp_v-1] + tsc_self);
                if (dp_v >= rLn[r][k] && dp_v <= rLx[r][k]) sc = FLogsum(sc, rL[r][k][dp_v]);
              }
              if (rsL[r] == rnL[r] && rself[r] && dp_v > 0) sc = FLogsum(sc, Lav[jp_v][dp_v-1] + tsc_self);
              sc = (d >= 2) ? sc + esc_v[dsq[i]] : esc_v[dsq[i]];
              Lav[jp_v][dp_v] = ESL_MAX(sc, IMPOSSIBLE);
            }
          }
        }
      }
    }
    return;
  }

  if (cm->sttype[v] == IR_st) {
    /* IR states can self transit, but a J or R cell (j,d) depends only
     * on (j-1,d-1), which is complete before we start on row j (IR
     * cannot self transit in L mode). So, as in cm_TrInsideAlignHB(),
     * for each j we FLogsum the children, v included, in ascending
     * order with the for y { for d { } } nesting, then add the
     * emission; each cell gets the same FLogsum()s in the same order
     * (brief 26_0821-249).
     */
    int    vhdn, vhdx, dn, dx, dpn;
    int    yhdnA[MAXCONNECT], yhdxA[MAXCONNECT];
    float **Jay, **Lay, **Ray;
    if (do_J_v || do_R_v) {
      for (j = jmin[v]; j <= jmax[v]; j++) {
        jp_v = j - jmin[v];
        yvalid_ct = 0; j_sdr = j - sdr;
        vhdn = hd_min(cp9b, v, jp_v);
        vhdx = hd_max(cp9b, v, jp_v);
        for (y = cm->cfirst[v], yoffset = 0; y < (cm->cfirst[v] + cm->cnum[v]); y++, yoffset++)
          if ((j_sdr) >= jmin[y] && ((j_sdr) <= jmax[y])) { yhdnA[yvalid_ct] = hd_min(cp9b, y, j_sdr - jmin[y]); yhdxA[yvalid_ct] = hd_max(cp9b, y, j_sdr - jmin[y]); yvalidA[yvalid_ct++] = yoffset; }
        for (yvalid_idx = 0; yvalid_idx < yvalid_ct; yvalid_idx++) {
          yoffset = yvalidA[yvalid_idx];
          y = cm->cfirst[v] + yoffset;
          do_J_y = Jv[y]; do_R_y = (Rv[y] && fill_R);
          Jay = JA(y); Ray = RA(y);
          jp_y_sdr = j - jmin[y] - sdr;
          dn = ESL_MAX(vhdn, yhdnA[yvalid_idx] + sd);
          dx = ESL_MIN(vhdx, yhdxA[yvalid_idx] + sd);
          if (dn > dx) continue;
          dpn = dn - vhdn; dp_y_sd = dn - sd - yhdnA[yvalid_idx];
          if (do_J_v && do_J_y) ilir_rowlogsum(Jav[jp_v] + dpn, Jay[jp_y_sdr] + dp_y_sd, dx-dn+1, tsc_v[yoffset]);
          if (do_R_v && do_R_y) ilir_rowlogsum(Rav[jp_v] + dpn, Ray[jp_y_sdr] + dp_y_sd, dx-dn+1, tsc_v[yoffset]);
        }
        for (d = vhdn, dp_v = 0; d <= vhdx; d++, dp_v++) {
          if (do_J_v) { Jav[jp_v][dp_v] += esc_v[dsq[j]]; Jav[jp_v][dp_v] = ESL_MAX(Jav[jp_v][dp_v], IMPOSSIBLE); }
          if (do_R_v) { Rav[jp_v][dp_v] = (d >= 2) ? Rav[jp_v][dp_v] + esc_v[dsq[j]] : esc_v[dsq[j]]; Rav[jp_v][dp_v] = ESL_MAX(Rav[jp_v][dp_v], IMPOSSIBLE); }
        }
      }
    }
    /* L separately (use j); no self transit in L mode */
    if (do_L_v) {
      for (j = jmin[v]; j <= jmax[v]; j++) {
        jp_v = j - jmin[v];
        yvalid_ct = 0;
        vhdn = hd_min(cp9b, v, jp_v);
        vhdx = hd_max(cp9b, v, jp_v);
        for (y = cm->cfirst[v], yoffset = 0; y < (cm->cfirst[v] + cm->cnum[v]); y++, yoffset++)
          if (j >= jmin[y] && j <= jmax[y]) { yhdnA[yvalid_ct] = hd_min(cp9b, y, j - jmin[y]); yhdxA[yvalid_ct] = hd_max(cp9b, y, j - jmin[y]); yvalidA[yvalid_ct++] = yoffset; }
        for (yvalid_idx = 0; yvalid_idx < yvalid_ct; yvalid_idx++) {
          yoffset = yvalidA[yvalid_idx];
          y = cm->cfirst[v] + yoffset;
          if (y == v) continue;
          do_L_y = (Lv[y] && fill_L); do_J_y = Jv[y];
          Jay = JA(y); Lay = LA(y);
          jp_y = j - jmin[y];
          dn = ESL_MAX(vhdn, yhdnA[yvalid_idx]);
          dx = ESL_MIN(vhdx, yhdxA[yvalid_idx]);
          if (dn > dx) continue;
          dpn = dn - vhdn; dp_y = dn - yhdnA[yvalid_idx];
          if (do_J_y) ilir_rowlogsum(Lav[jp_v] + dpn, Jay[jp_y] + dp_y, dx-dn+1, tsc_v[yoffset]);
          if (do_L_y) ilir_rowlogsum(Lav[jp_v] + dpn, Lay[jp_y] + dp_y, dx-dn+1, tsc_v[yoffset]);
        }
        for (dp_v = 0; dp_v <= vhdx - vhdn; dp_v++) Lav[jp_v][dp_v] = ESL_MAX(Lav[jp_v][dp_v], IMPOSSIBLE);
      }
    }
    return;
  }

  /* MP (rung-4: pair emitter; transcribed from cm_TrInsideAlignHB MP_st cell-for-cell).
   * sd=2, sdl=1, sdr=1.  J uses pair esc; L uses lmesc (left residue); R uses rmesc.   */
  if (cm->sttype[v] == MP_st) {
    int jn, jx, jpn, jpx, dn, dx, dpn, dpx;
    float tsc;
    for (y = cm->cfirst[v]; y < (cm->cfirst[v] + cm->cnum[v]); y++) {
      yoffset = y - cm->cfirst[v];
      do_J_y = Jv[y]; do_L_y = (Lv[y] && fill_L); do_R_y = (Rv[y] && fill_R);
      tsc = tsc_v[yoffset];
      /* J and R matrices use the j-sdr set of j values */
      jn = ESL_MAX(jmin[v], jmin[y] + sdr);
      jx = ESL_MIN(jmax[v], jmax[y] + sdr);
      jpn = jn - jmin[v]; jpx = jx - jmin[v];
      jp_y_sdr = jn - jmin[y] - sdr;
      if ((do_J_v && do_J_y) || (do_R_v && (do_J_y || do_R_y))) {
        for (jp_v = jpn; jp_v <= jpx; jp_v++, jp_y_sdr++) {
          if (do_J_v && do_J_y) {
            dn = ESL_MAX(hd_min(cp9b, v, jp_v), hd_min(cp9b, y, jp_y_sdr) + sd);
            dx = ESL_MIN(hd_max(cp9b, v, jp_v), hd_max(cp9b, y, jp_y_sdr) + sd);
            dpn = dn - hd_min(cp9b, v, jp_v); dpx = dx - hd_min(cp9b, v, jp_v);
            dp_y_sd = dn - hd_min(cp9b, y, jp_y_sdr) - sd;
            for (dp_v = dpn; dp_v <= dpx; dp_v++, dp_y_sd++)
              Jav[jp_v][dp_v] = FLogsum(Jav[jp_v][dp_v], JA(y)[jp_y_sdr][dp_y_sd] + tsc);
          }
          if (do_R_v && (do_R_y || do_J_y)) {
            dn = ESL_MAX(hd_min(cp9b, v, jp_v), hd_min(cp9b, y, jp_y_sdr) + sdr);
            dx = ESL_MIN(hd_max(cp9b, v, jp_v), hd_max(cp9b, y, jp_y_sdr) + sdr);
            dpn = dn - hd_min(cp9b, v, jp_v); dpx = dx - hd_min(cp9b, v, jp_v);
            dp_y_sdr = dn - hd_min(cp9b, y, jp_y_sdr) - sdr;
            for (dp_v = dpn; dp_v <= dpx; dp_v++, dp_y_sdr++) {
              if (do_J_y) Rav[jp_v][dp_v] = FLogsum(Rav[jp_v][dp_v], JA(y)[jp_y_sdr][dp_y_sdr] + tsc);
              if (do_R_y) Rav[jp_v][dp_v] = FLogsum(Rav[jp_v][dp_v], RA(y)[jp_y_sdr][dp_y_sdr] + tsc);
            }
          }
        }
      }
      /* L matrix uses the j set of j values (no sdr) */
      if (do_L_v && (do_L_y || do_J_y)) {
        jn = ESL_MAX(jmin[v], jmin[y]);
        jx = ESL_MIN(jmax[v], jmax[y]);
        jpn = jn - jmin[v]; jpx = jx - jmin[v];
        jp_y = jn - jmin[y];
        for (jp_v = jpn; jp_v <= jpx; jp_v++, jp_y++) {
          dn = ESL_MAX(hd_min(cp9b, v, jp_v), hd_min(cp9b, y, jp_y) + sdr);
          dx = ESL_MIN(hd_max(cp9b, v, jp_v), hd_max(cp9b, y, jp_y) + sdr);
          dpn = dn - hd_min(cp9b, v, jp_v); dpx = dx - hd_min(cp9b, v, jp_v);
          dp_y_sdl = dn - hd_min(cp9b, y, jp_y) - sdl;
          for (dp_v = dpn; dp_v <= dpx; dp_v++, dp_y_sdl++) {
            if (do_J_y) Lav[jp_v][dp_v] = FLogsum(Lav[jp_v][dp_v], JA(y)[jp_y][dp_y_sdl] + tsc);
            if (do_L_y) Lav[jp_v][dp_v] = FLogsum(Lav[jp_v][dp_v], LA(y)[jp_y][dp_y_sdl] + tsc);
          }
        }
      }
    }
    /* add emission scores */
    for (j = jmin[v]; j <= jmax[v]; j++) {
      jp_v = j - jmin[v];
      i    = j - hd_min(cp9b, v, jp_v) + 1;
      for (d = hd_min(cp9b, v, jp_v), dp_v = 0; d <= hd_max(cp9b, v, jp_v); d++, dp_v++) {
        if (d >= 2) {
          if (do_J_v) Jav[jp_v][dp_v] += esc_v[dsq[i]*cm->abc->Kp+dsq[j]];
          if (do_L_v) Lav[jp_v][dp_v] += lmesc_v[dsq[i]];
          if (do_R_v) Rav[jp_v][dp_v] += rmesc_v[dsq[j]];
        } else {
          if (do_J_v) Jav[jp_v][dp_v] = IMPOSSIBLE;
          if (do_L_v) Lav[jp_v][dp_v] = lmesc_v[dsq[i]];
          if (do_R_v) Rav[jp_v][dp_v] = rmesc_v[dsq[j]];
        }
        i--;
      }
    }
    /* ensure all cells >= IMPOSSIBLE */
    for (j = jmin[v]; j <= jmax[v]; j++) {
      jp_v = j - jmin[v];
      for (dp_v = 0; dp_v <= (hd_max(cp9b, v, jp_v) - hd_min(cp9b, v, jp_v)); dp_v++) {
        if (do_J_v) Jav[jp_v][dp_v] = ESL_MAX(Jav[jp_v][dp_v], IMPOSSIBLE);
        if (do_L_v) Lav[jp_v][dp_v] = ESL_MAX(Lav[jp_v][dp_v], IMPOSSIBLE);
        if (do_R_v) Rav[jp_v][dp_v] = ESL_MAX(Rav[jp_v][dp_v], IMPOSSIBLE);
      }
    }
    return;
  }

  if (cm->sttype[v] == B_st) return; /* rung-4: B handled by pin_tr_inside_B(), not here */

  /* D, S (not B, not E, not emitters) */
  {
    int jn, jx, jpn, jpx, dn, dx, dpn, dpx;
    float tsc;
    for (y = cm->cfirst[v]; y < (cm->cfirst[v] + cm->cnum[v]); y++) {
      yoffset = y - cm->cfirst[v];
      do_J_y = Jv[y]; do_L_y = (Lv[y] && fill_L); do_R_y = (Rv[y] && fill_R);
      tsc = tsc_v[yoffset];
      if ((do_J_v && do_J_y) || (do_L_v && do_L_y) || (do_R_v && do_R_y)) {
        jn = ESL_MAX(jmin[v], jmin[y] + sdr);
        jx = ESL_MIN(jmax[v], jmax[y] + sdr);
        jpn = jn - jmin[v]; jpx = jx - jmin[v];
        jp_y_sdr = jn - jmin[y] - sdr;
        for (jp_v = jpn; jp_v <= jpx; jp_v++, jp_y_sdr++) {
          dn = ESL_MAX(hd_min(cp9b, v, jp_v), hd_min(cp9b, y, jp_y_sdr) + sd);
          dx = ESL_MIN(hd_max(cp9b, v, jp_v), hd_max(cp9b, y, jp_y_sdr) + sd);
          dpn = dn - hd_min(cp9b, v, jp_v); dpx = dx - hd_min(cp9b, v, jp_v);
          dp_y_sd = dn - hd_min(cp9b, y, jp_y_sdr) - sd;
          for (dp_v = dpn; dp_v <= dpx; dp_v++, dp_y_sd++) {
            if (do_J_v && do_J_y) Jav[jp_v][dp_v] = FLogsum(Jav[jp_v][dp_v], JA(y)[jp_y_sdr][dp_y_sd] + tsc);
            if (do_L_v && do_L_y) Lav[jp_v][dp_v] = FLogsum(Lav[jp_v][dp_v], LA(y)[jp_y_sdr][dp_y_sd] + tsc);
            if (do_R_v && do_R_y) Rav[jp_v][dp_v] = FLogsum(Rav[jp_v][dp_v], RA(y)[jp_y_sdr][dp_y_sd] + tsc);
            if (dp_v == dpn && dn == 0) {
              if (do_L_v) Lav[jp_v][dp_v] = IMPOSSIBLE;
              if (do_R_v) Rav[jp_v][dp_v] = IMPOSSIBLE;
            }
          }
        }
      }
    }
  }
#undef JA
#undef LA
#undef RA
}

/* ROOT_S (v==0) contribution: fold alpha[v][L][L] + trpenalty into the
 * J0/L0/R0 accumulators.  Called once per emitting state v after its
 * Inside deck is filled (mirrors stock argmax-over-entry-states). */
static void
trckpt_tr_root_contrib(TR_CKPT_CTX *cx, int v, float **Jav, float **Lav, float **Rav,
                       float *J0, float *L0, float *R0)
{
  int   *jmin = cx->jmin, *jmax = cx->jmax;
  CP9Bands_t *cp9b = cx->cm->cp9b;
  int   *Jv = cx->Jv, *Lv = cx->Lv, *Rv = cx->Rv;
  int    fill_L = cx->fill_L, fill_R = cx->fill_R;
  int    L = cx->L;
  int do_J_v = Jv[v], do_L_v = (Lv[v] && fill_L), do_R_v = (Rv[v] && fill_R);
  if (L >= jmin[v] && L <= jmax[v]) {
    int jp_v = L - jmin[v];
    if (L >= hd_min(cp9b, v, jp_v) && L <= hd_max(cp9b, v, jp_v)) {
      int Lp = L - hd_min(cp9b, v, jp_v);
      float trp = cx->g_pty[v];
      if (NOT_IMPOSSIBLE(trp)) {
        if (do_J_v && Jv[0]) *J0 = FLogsum(*J0, Jav[jp_v][Lp] + trp);
        if (do_L_v && Lv[0]) *L0 = FLogsum(*L0, Lav[jp_v][Lp] + trp);
        if (do_R_v && Rv[0]) *R0 = FLogsum(*R0, Rav[jp_v][Lp] + trp);
      }
    }
  }
}

/* rung-4 (R4.2a): map a marginal mode (TRMODE_{J,L,R,T}) to the matching deck
 * array of a CM_TR_HB_MX.  Used by the pinned-B routines to read/write the
 * single pinned bifurcation term P_bmode[v] += P_lmode[y] + P_rmode[z].       */
static float ***
trckpt_mode_decks(char mode, float ***Jd, float ***Ld, float ***Rd, float ***Td)
{
  switch (mode) {
  case TRMODE_J: return Jd;
  case TRMODE_L: return Ld;
  case TRMODE_R: return Rd;
  case TRMODE_T: return Td;
  default:       return NULL;
  }
}

/* rung-4 (R4.2a): pinned Inside B-state v.  The trunc-D&C parse fixes a single
 * bifurcation configuration at v: (kind, k*, bmode, lmode, rmode).  The over-k
 * FLogsum collapses to ONE term, in ONE plane (bmode), reading the left child
 * y in plane <lmode> and the right child z in plane <rmode>.  Full-storage:
 * child decks read straight from the CM_TR_HB_MX deck arrays.
 *
 *   INTERIOR :  bmode_v[j][d] += lmode_y[j-k*][d-k*] + rmode_z[j][k*]
 *   LEFT_FULL:  bmode_v[j][d] += lmode_y[j][d]            (right child empty)
 *   RIGHT_FULL: bmode_v[j][d] += rmode_z[j][d]            (left  child empty)
 *
 * Band checks mirror cm_TrInsideAlignHB's B-state loop (and the rung-3 pinned
 * reference).  Unreached B states (kind==0): see the brief-26_0610-074 J-plane
 * forced-split exception below; L/R/T planes keep IMPOSSIBLE.                 */
static void
pin_tr_inside_B(TR_CKPT_CTX *cx, int v,
                float ***Jd, float ***Ld, float ***Rd, float ***Td,
                float ***Jck, float ***Lck, float ***Rck, float ***Tck)
{
  CM_t *cm = cx->cm;
  int   *jmin = cx->jmin, *jmax = cx->jmax;
  CP9Bands_t *cp9b = cx->cm->cp9b;
  int    y = cm->cfirst[v];   /* BEGL_S, left  subtree */
  int    z = cm->cnum[v];     /* BEGR_S, right subtree */
  int    do_J_v = cx->Jv[v], do_L_v = (cx->Lv[v] && cx->fill_L);
  int    do_R_v = (cx->Rv[v] && cx->fill_R), do_T_v = (cx->Tv[v] && cx->fill_T);
  int    kind = cx->bkind ? cx->bkind[v] : 0;
  int    j, d, k, jp_v, jp_y, jp_z, dp_v, dp_y, kp_z;

  /* init all valid planes of v to IMPOSSIBLE */
  if (do_J_v) trckpt_deck_init_impossible(cx, v, Jd[v]);
  if (do_L_v) trckpt_deck_init_impossible(cx, v, Ld[v]);
  if (do_R_v) trckpt_deck_init_impossible(cx, v, Rd[v]);
  if (do_T_v && Td) trckpt_deck_init_impossible(cx, v, Td[v]);

  if (kind == 0) {
    /* brief-26_0610-074: v sits inside an ancestor's structurally-EMPTY
     * LEFT_FULL/RIGHT_FULL branch (kind 2/3 collapses one whole child subtree
     * to d==0), so CYK's D&C parse never visited v and bmode/lmode/rmode are
     * undefined (065/067's "unpinned" case).  Stock's B-state combine
     * (cm_TrOptAccAlignHB, cm_dpalign_trunc.c ~9505-9608) has NO LEFT_FULL/
     * RIGHT_FULL alternate in the J-plane at all -- only L/R gain the extra
     * k==0/k==d degenerate forms -- so an unpinned B's J-plane value is
     * *always* the plain interior-sum-over-k form, with no mode ambiguity
     * (067 section 2g's mode x kind x k cross-product concern is therefore
     * moot for J).  Exactly mirroring rung-3's (065) d==0 forced-split
     * exception: if precisely one k satisfies the per-(j,d) band constraint,
     * the split is unambiguous and reconstructable without a CYK pin; compute
     * it.  L/R/T have no comparable single-form guarantee (they retain a
     * genuine LEFT_FULL/RIGHT_FULL alternative even when INTERIOR's k is
     * forced), so they stay masked IMPOSSIBLE. */
    if (do_J_v) {
      float **Jyy = (Jd[y] != NULL) ? Jd[y] : (Jck ? Jck[y] : NULL);
      float **Jzz = (Jd[z] != NULL) ? Jd[z] : (Jck ? Jck[z] : NULL);
      if (Jyy != NULL && Jzz != NULL) {
        float **Jbv = Jd[v];
        int jn = ESL_MAX(jmin[v], jmin[z]);
        int jx = ESL_MIN(jmax[v], jmax[z]);
        for (j = jn; j <= jx; j++) {
          jp_v = j - jmin[v]; jp_y = j - jmin[y]; jp_z = j - jmin[z];
          int kn = ESL_MAX(ESL_MAX(j - jmax[y], hd_min(cp9b, z, jp_z)), 0);
          int kx = ESL_MIN(jp_y, hd_max(cp9b, z, jp_z));
          for (d = hd_min(cp9b, v, jp_v); d <= hd_max(cp9b, v, jp_v); d++) {
            dp_v = d - hd_min(cp9b, v, jp_v);
            int kk, uniq_k = -1, n_valid = 0;
            for (kk = kn; kk <= kx; kk++) {
              if (kk > d) continue;
              if ((kk >= d - hd_max(cp9b, y, jp_y-kk)) && (kk <= d - hd_min(cp9b, y, jp_y-kk))) {
                n_valid++; uniq_k = kk;
                if (n_valid > 1) break;
              }
            }
            if (n_valid != 1) continue;
            k = uniq_k;
            kp_z = k - hd_min(cp9b, z, jp_z);
            dp_y = d - hd_min(cp9b, y, jp_y-k);
            Jbv[jp_v][dp_v] = FLogsum(Jbv[jp_v][dp_v], Jyy[jp_y-k][dp_y-k] + Jzz[jp_z][kp_z]);
          }
        }
      }
    }
    return;
  }

  {
    char  bmode = cx->bbmode[v], lmode = cx->blmode[v], rmode = cx->brmode[v];
    int   kstar = cx->kpin[v];
    float ***Pb = trckpt_mode_decks(bmode, Jd, Ld, Rd, Td);
    float ***Py = trckpt_mode_decks(lmode, Jd, Ld, Rd, Td);
    float ***Pz = trckpt_mode_decks(rmode, Jd, Ld, Rd, Td);
    /* R4.2b sqrt(M): the child roots may live in the retained checkpoint store
     * (Jck/...) rather than the recompute window (Jd/...); fall back per child. */
    float ***Pyck = trckpt_mode_decks(lmode, Jck, Lck, Rck, Tck);
    float ***Pzck = trckpt_mode_decks(rmode, Jck, Lck, Rck, Tck);
    if (Pb == NULL || Py == NULL) return;
    float **Pbv = Pb[v];
    float **Pyy = (Py[y] != NULL) ? Py[y] : (Pyck ? Pyck[y] : NULL); /* left  child */
    float **Pzz = (Pz != NULL && Pz[z] != NULL) ? Pz[z] : (Pzck ? Pzck[z] : NULL); /* right child */

    if (kind == 1) {  /* INTERIOR: single k=k*, reads y at [j-k*][d-k*], z at [j][k*] */
      int jn = ESL_MAX(jmin[v], jmin[z]);
      int jx = ESL_MIN(jmax[v], jmax[z]);
      for (j = jn; j <= jx; j++) {
        jp_v = j - jmin[v];
        jp_y = j - jmin[y];
        jp_z = j - jmin[z];
        int kn = ESL_MAX(ESL_MAX(j - jmax[y], hd_min(cp9b, z, jp_z)), 0);
        int kx = ESL_MIN(jp_y, hd_max(cp9b, z, jp_z));
        if (kstar < kn || kstar > kx) continue;
        k = kstar;
        for (d = hd_min(cp9b, v, jp_v); d <= hd_max(cp9b, v, jp_v); d++) {
          dp_v = d - hd_min(cp9b, v, jp_v);
          if (k > d) continue;
          if ((k >= d - hd_max(cp9b, y, jp_y-k)) && (k <= d - hd_min(cp9b, y, jp_y-k))) {
            kp_z = k - hd_min(cp9b, z, jp_z);
            dp_y = d - hd_min(cp9b, y, jp_y-k);
            Pbv[jp_v][dp_v] = FLogsum(Pbv[jp_v][dp_v],
                                      Pyy[jp_y-k][dp_y-k] + Pzz[jp_z][kp_z]);
          }
        }
      }
    }
    else if (kind == 2) {  /* LEFT_FULL: right child empty, left child spans full d */
      int jn = ESL_MAX(jmin[v], jmin[y]);
      int jx = ESL_MIN(jmax[v], jmax[y]);
      for (j = jn; j <= jx; j++) {
        jp_v = j - jmin[v];
        jp_y = j - jmin[y];
        int dn = ESL_MAX(hd_min(cp9b, v, jp_v), hd_min(cp9b, y, jp_y));
        int dx = ESL_MIN(hd_max(cp9b, v, jp_v), hd_max(cp9b, y, jp_y));
        for (d = dn; d <= dx; d++) {
          dp_v = d - hd_min(cp9b, v, jp_v);
          dp_y = d - hd_min(cp9b, y, jp_y);
          Pbv[jp_v][dp_v] = FLogsum(Pbv[jp_v][dp_v], Pyy[jp_y][dp_y]);
        }
      }
    }
    else if (kind == 3) {  /* RIGHT_FULL: left child empty, right child spans full d */
      int jn = ESL_MAX(jmin[v], jmin[z]);
      int jx = ESL_MIN(jmax[v], jmax[z]);
      for (j = jn; j <= jx; j++) {
        jp_v = j - jmin[v];
        jp_z = j - jmin[z];
        int dn = ESL_MAX(hd_min(cp9b, v, jp_v), hd_min(cp9b, z, jp_z));
        int dx = ESL_MIN(hd_max(cp9b, v, jp_v), hd_max(cp9b, z, jp_z));
        for (d = dn; d <= dx; d++) {
          dp_v = d - hd_min(cp9b, v, jp_v);
          int dp_z = d - hd_min(cp9b, z, jp_z);
          Pbv[jp_v][dp_v] = FLogsum(Pbv[jp_v][dp_v], Pzz[jp_z][dp_z]);
        }
      }
    }
  }
}

/* Truncated Outside deck v (modes J + resolved marginal), bps=0 global
 * no-EL.  Mirrors cm_TrOutsideAlignHB's non-BEGL/BEGR branch + FLogsum
 * order, plus the per-state truncated-begin initialization.  cx->preset_mode
 * = resolved mode.  Reads PARENT beta decks from window (Jbb/Lbb/Rbb). */
static void
trckpt_tr_outside_deck(TR_CKPT_CTX *cx, int v, float ***Jbb, float ***Lbb, float ***Rbb)
{
  CM_t *cm = cx->cm;
  ESL_DSQ *dsq = cx->dsq;
  int    L = cx->L;
  int   *jmin = cx->jmin, *jmax = cx->jmax;
  CP9Bands_t *cp9b = cx->cm->cp9b;
  int   *Jv = cx->Jv, *Lv = cx->Lv, *Rv = cx->Rv;
  int    fill_L = cx->fill_L, fill_R = cx->fill_R;
  float **Jbv = Jbb[v];
  float **Lbv = (Lbb ? Lbb[v] : NULL);
  float **Rbv = (Rbb ? Rbb[v] : NULL);
  int do_J_v = Jv[v], do_L_v = (Lv[v] && fill_L), do_R_v = (Rv[v] && fill_R);
  int j, d, i, y, voffset, jp_v, jp_y, dp_v, dp_y, sd, sdl, sdr;
  float escore;

  if (do_J_v) trckpt_deck_init_impossible(cx, v, Jbv);
  if (do_L_v) trckpt_deck_init_impossible(cx, v, Lbv);
  if (do_R_v) trckpt_deck_init_impossible(cx, v, Rbv);

  if (StateIsDetached(cm, v)) return;

  /* truncated-begin init: a full alignment in resolved mode is "outside" this cell */
  if (L >= jmin[v] && L <= jmax[v]) {
    jp_v = L - jmin[v];
    if (L >= hd_min(cp9b, v, jp_v) && L <= hd_max(cp9b, v, jp_v)) {
      int Lp = L - hd_min(cp9b, v, jp_v);
      float trp = cx->g_pty[v];
      if (NOT_IMPOSSIBLE(trp)) {
        if (cx->preset_mode == TRMODE_J && do_J_v) Jbv[jp_v][Lp] = trp;
        if (cx->preset_mode == TRMODE_L && do_L_v) Lbv[jp_v][Lp] = trp;
        if (cx->preset_mode == TRMODE_R && do_R_v) Rbv[jp_v][Lp] = trp;
      }
    }
  }

  if (cm->sttype[v] != IL_st && cm->sttype[v] != IR_st) {
    /* v cannot self transit, and its parents y are all finished
     * (y < v), so its cells are independent of each other and we use
     * the for y { for j { for d } } order, as cm_TrOutsideAlignHB()
     * does: for each parent y, one (j, d) loop per kind of
     * contribution, with the same expressions, conditions and parent
     * order as the old for j { for d { for y } } order; each cell gets
     * at most one term per parent, and the IMPOSSIBLE floor is applied
     * after all parents, so the result is identical (brief
     * 26_0821-249). BEGL_S/BEGR_S get no terms here (their parent B
     * is done by the caller).
     */
    int   *vhdnA, *vhdxA, hdn_v, hdx_v, hdn_y, hdx_y, jn, jx, dn, dx, jsh, dsh;
    float  tsc_yv;
    trckpt_io_bands(cx);
    vhdnA = cx->io_vhdn;
    vhdxA = cx->io_vhdx;
    for (jp_v = 0; jp_v <= jmax[v] - jmin[v]; jp_v++) { vhdnA[jp_v] = hd_min(cp9b, v, jp_v); vhdxA[jp_v] = hd_max(cp9b, v, jp_v); }

    for (y = cm->plast[v]; y > cm->plast[v] - cm->pnum[v]; y--) {
      if (y == 0) continue;
      voffset = v - cm->cfirst[y];
      sd  = StateDelta(cm->sttype[y]);
      sdl = StateLeftDelta(cm->sttype[y]);
      sdr = StateRightDelta(cm->sttype[y]);
      int do_J_y = Jv[y], do_L_y = (Lv[y] && fill_L), do_R_y = (Rv[y] && fill_R);
      if (! (do_J_y || do_L_y || do_R_y)) continue;
      tsc_yv = cm->tsc[y][voffset];
      switch (cm->sttype[y]) {
      case MP_st:
        /* J from J: j != L, d != j; y cell at j+sdr, d+sd */
        if (do_J_v && do_J_y) {
          jsh = sdr; dsh = sd;
          jn  = ESL_MAX(jmin[v], jmin[y] - jsh);
          jx  = ESL_MIN(ESL_MIN(jmax[v], jmax[y] - jsh), L-1);
          for (j = jx; j >= jn; j--) {
            jp_v = j - jmin[v]; jp_y = j + jsh - jmin[y];
            hdn_v = vhdnA[jp_v]; hdx_v = vhdxA[jp_v];
            hdn_y = hd_min(cp9b, y, jp_y); hdx_y = hd_max(cp9b, y, jp_y);
            dn = ESL_MAX(hdn_v, hdn_y - dsh); dx = ESL_MIN(hdx_v, hdx_y - dsh);
            for (d = dx; d >= dn; d--) {
              if (d == j) continue;
              i = j - d + 1;
              Jbv[jp_v][d-hdn_v] = FLogsum(Jbv[jp_v][d-hdn_v], Jbb[y][jp_y][d+dsh-hdn_y] + tsc_yv + cm->oesc[y][dsq[i-1]*cm->abc->Kp+dsq[j+1]]);
            }
          }
        }
        /* J and L from L: j == L, d != j; y cell at j, d+sdl */
        if (do_L_y && (do_J_v || do_L_v) && L >= jmin[v] && L <= jmax[v] && L >= jmin[y] && L <= jmax[y]) {
          j = L; jp_v = j - jmin[v]; jp_y = j - jmin[y];
          hdn_v = vhdnA[jp_v]; hdx_v = vhdxA[jp_v];
          hdn_y = hd_min(cp9b, y, jp_y); hdx_y = hd_max(cp9b, y, jp_y);
          dn = ESL_MAX(hdn_v, hdn_y - sdl); dx = ESL_MIN(hdx_v, hdx_y - sdl);
          for (d = dx; d >= dn; d--) {
            if (d == j) continue;
            i = j - d + 1;
            escore = cm->lmesc[y][dsq[i-1]];
            if (do_J_v) Jbv[jp_v][d-hdn_v] = FLogsum(Jbv[jp_v][d-hdn_v], Lbb[y][jp_y][d+sdl-hdn_y] + tsc_yv + escore);
            if (do_L_v) Lbv[jp_v][d-hdn_v] = FLogsum(Lbv[jp_v][d-hdn_v], Lbb[y][jp_y][d+sdl-hdn_y] + tsc_yv + escore);
          }
        }
        /* J and R from R: i == 1 (d == j), j != L; y cell at j+sdr, d+sdr */
        if (do_R_y && (do_J_v || do_R_v)) {
          jsh = sdr; dsh = sdr;
          jn  = ESL_MAX(jmin[v], jmin[y] - jsh);
          jx  = ESL_MIN(ESL_MIN(jmax[v], jmax[y] - jsh), L-1);
          for (j = jx; j >= jn; j--) {
            jp_v = j - jmin[v]; jp_y = j + jsh - jmin[y];
            hdn_v = vhdnA[jp_v]; hdx_v = vhdxA[jp_v];
            hdn_y = hd_min(cp9b, y, jp_y); hdx_y = hd_max(cp9b, y, jp_y);
            d = j;
            if (d >= hdn_v && d <= hdx_v && d >= hdn_y - dsh && d <= hdx_y - dsh) {
              escore = cm->rmesc[y][dsq[j+1]];
              if (do_J_v) Jbv[jp_v][d-hdn_v] = FLogsum(Jbv[jp_v][d-hdn_v], Rbb[y][jp_y][d+dsh-hdn_y] + tsc_yv + escore);
              if (do_R_v) Rbv[jp_v][d-hdn_v] = FLogsum(Rbv[jp_v][d-hdn_v], Rbb[y][jp_y][d+dsh-hdn_y] + tsc_yv + escore);
            }
          }
        }
        break;
      case ML_st:
      case IL_st:
        /* J from J, L from L: d != j; y cell at j, d+sdl */
        if ((do_J_v && do_J_y) || (do_L_v && do_L_y)) {
          jn = ESL_MAX(jmin[v], jmin[y]); jx = ESL_MIN(jmax[v], jmax[y]);
          for (j = jx; j >= jn; j--) {
            jp_v = j - jmin[v]; jp_y = j - jmin[y];
            hdn_v = vhdnA[jp_v]; hdx_v = vhdxA[jp_v];
            hdn_y = hd_min(cp9b, y, jp_y); hdx_y = hd_max(cp9b, y, jp_y);
            dn = ESL_MAX(hdn_v, hdn_y - sdl); dx = ESL_MIN(hdx_v, hdx_y - sdl);
            for (d = dx; d >= dn; d--) {
              if (d == j) continue;
              i = j - d + 1;
              escore = cm->oesc[y][dsq[i-1]];
              if (do_J_v && do_J_y) Jbv[jp_v][d-hdn_v] = FLogsum(Jbv[jp_v][d-hdn_v], Jbb[y][jp_y][d+sd-hdn_y] + tsc_yv + escore);
              if (do_L_v && do_L_y) Lbv[jp_v][d-hdn_v] = FLogsum(Lbv[jp_v][d-hdn_v], Lbb[y][jp_y][d+sd-hdn_y] + tsc_yv + escore);
            }
          }
        }
        /* J and R from R: i == 1 (d == j); y cell at j, d (v is not IL, so y != v) */
        if (do_R_y && (do_J_v || do_R_v)) {
          jn = ESL_MAX(jmin[v], jmin[y]); jx = ESL_MIN(jmax[v], jmax[y]);
          for (j = jx; j >= jn; j--) {
            jp_v = j - jmin[v]; jp_y = j - jmin[y];
            hdn_v = vhdnA[jp_v]; hdx_v = vhdxA[jp_v];
            hdn_y = hd_min(cp9b, y, jp_y); hdx_y = hd_max(cp9b, y, jp_y);
            d = j;
            if (d >= hdn_v && d <= hdx_v && d >= hdn_y && d <= hdx_y) {
              if (do_J_v) Jbv[jp_v][d-hdn_v] = FLogsum(Jbv[jp_v][d-hdn_v], Rbb[y][jp_y][d-hdn_y] + tsc_yv);
              if (do_R_v) Rbv[jp_v][d-hdn_v] = FLogsum(Rbv[jp_v][d-hdn_v], Rbb[y][jp_y][d-hdn_y] + tsc_yv);
            }
          }
        }
        break;
      case MR_st:
      case IR_st:
        /* J from J, R from R: j != L; y cell at j+sdr, d+sd */
        if ((do_J_v && do_J_y) || (do_R_v && do_R_y)) {
          jsh = sdr; dsh = sd;
          jn  = ESL_MAX(jmin[v], jmin[y] - jsh);
          jx  = ESL_MIN(ESL_MIN(jmax[v], jmax[y] - jsh), L-1);
          for (j = jx; j >= jn; j--) {
            jp_v = j - jmin[v]; jp_y = j + jsh - jmin[y];
            hdn_v = vhdnA[jp_v]; hdx_v = vhdxA[jp_v];
            hdn_y = hd_min(cp9b, y, jp_y); hdx_y = hd_max(cp9b, y, jp_y);
            dn = ESL_MAX(hdn_v, hdn_y - dsh); dx = ESL_MIN(hdx_v, hdx_y - dsh);
            escore = cm->oesc[y][dsq[j+1]];
            for (d = dx; d >= dn; d--) {
              if (do_J_v && do_J_y) Jbv[jp_v][d-hdn_v] = FLogsum(Jbv[jp_v][d-hdn_v], Jbb[y][jp_y][d+dsh-hdn_y] + tsc_yv + escore);
              if (do_R_v && do_R_y) Rbv[jp_v][d-hdn_v] = FLogsum(Rbv[jp_v][d-hdn_v], Rbb[y][jp_y][d+dsh-hdn_y] + tsc_yv + escore);
            }
          }
        }
        /* J and L from L: j == L; y cell at j, d (v is not IR, so y != v) */
        if (do_L_y && (do_J_v || do_L_v) && L >= jmin[v] && L <= jmax[v] && L >= jmin[y] && L <= jmax[y]) {
          j = L; jp_v = j - jmin[v]; jp_y = j - jmin[y];
          hdn_v = vhdnA[jp_v]; hdx_v = vhdxA[jp_v];
          hdn_y = hd_min(cp9b, y, jp_y); hdx_y = hd_max(cp9b, y, jp_y);
          dn = ESL_MAX(hdn_v, hdn_y); dx = ESL_MIN(hdx_v, hdx_y);
          for (d = dx; d >= dn; d--) {
            if (do_J_v) Jbv[jp_v][d-hdn_v] = FLogsum(Jbv[jp_v][d-hdn_v], Lbb[y][jp_y][d-hdn_y] + tsc_yv);
            if (do_L_v) Lbv[jp_v][d-hdn_v] = FLogsum(Lbv[jp_v][d-hdn_v], Lbb[y][jp_y][d-hdn_y] + tsc_yv);
          }
        }
        break;
      case S_st:
      case E_st:
      case D_st:
        /* J from J, L from L, R from R; y cell at j, d */
        jn = ESL_MAX(jmin[v], jmin[y]); jx = ESL_MIN(jmax[v], jmax[y]);
        for (j = jx; j >= jn; j--) {
          jp_v = j - jmin[v]; jp_y = j - jmin[y];
          hdn_v = vhdnA[jp_v]; hdx_v = vhdxA[jp_v];
          hdn_y = hd_min(cp9b, y, jp_y); hdx_y = hd_max(cp9b, y, jp_y);
          dn = ESL_MAX(hdn_v, hdn_y); dx = ESL_MIN(hdx_v, hdx_y);
          for (d = dx; d >= dn; d--) {
            if (do_J_v && do_J_y) Jbv[jp_v][d-hdn_v] = FLogsum(Jbv[jp_v][d-hdn_v], Jbb[y][jp_y][d-hdn_y] + tsc_yv);
            if (do_L_v && do_L_y) Lbv[jp_v][d-hdn_v] = FLogsum(Lbv[jp_v][d-hdn_v], Lbb[y][jp_y][d-hdn_y] + tsc_yv);
            if (do_R_v && do_R_y) Rbv[jp_v][d-hdn_v] = FLogsum(Rbv[jp_v][d-hdn_v], Rbb[y][jp_y][d-hdn_y] + tsc_yv);
          }
        }
        break;
      }
    }
    /* ensure all cells are >= IMPOSSIBLE */
    for (j = jmax[v]; j >= jmin[v]; j--) {
      jp_v = j - jmin[v];
      for (dp_v = vhdxA[jp_v] - vhdnA[jp_v]; dp_v >= 0; dp_v--) {
        if (do_J_v && Jbv[jp_v][dp_v] < IMPOSSIBLE) Jbv[jp_v][dp_v] = IMPOSSIBLE;
        if (do_L_v && Lbv[jp_v][dp_v] < IMPOSSIBLE) Lbv[jp_v][dp_v] = IMPOSSIBLE;
        if (do_R_v && Rbv[jp_v][dp_v] < IMPOSSIBLE) Rbv[jp_v][dp_v] = IMPOSSIBLE;
      }
    }
  }
  else {
    /* IL or IR: an IR cell (j,d) gets its self term from (j+1,d+1),
     * complete before row j, and an IL cell none in R mode; but in the
     * J and L decks an IL cell (j,d) needs (j,d+1). As in
     * cm_TrOutsideAlignHB(): for each j (descending), each parent's
     * contribution of each kind goes into a term row; for IR, and the
     * IL R deck, the term rows are FLogsum'd into the cells in parent
     * order; for the IL J and L decks, each cell's FLogsum()s are done
     * in a serial pass over d (descending) in the old order, with the
     * self term at its place among the parents. IL rows are
     * independent, so up to ILIR_NROWS rows are interleaved (brief
     * 26_0821-249).
     */
    int     is_il    = (cm->sttype[v] == IL_st) ? TRUE : FALSE;
    float   tsc_self = is_il ? cm->tsc[v][v - cm->cfirst[v]] : 0.;
    int     tpr, maxdw, jg, nr, r, k, maxw, dd, sv, vhdn, vhdx, in0, in1, h0n, h0x, h1n, h1x, on, ox;
    int     rhdn[ILIR_NROWS], rhdx[ILIR_NROWS], rself[ILIR_NROWS];
    int     rnJ[ILIR_NROWS], rnL[ILIR_NROWS], rsJ[ILIR_NROWS], rsL[ILIR_NROWS];
    float  *termA, *t, **opJ, **opL, **opR, sc, tsc;
    int    *opJn, *opJx, *opLn, *opLx, *opRn, *opRx;
    trckpt_io_scratch(cx);
    tpr   = cx->io_tpr;
    maxdw = cx->io_maxdw;
    termA = cx->ioterm;
    opJ   = cx->ioptr; opL = opJ + ILIR_NROWS * tpr; opR = opL + ILIR_NROWS * tpr;
    opJn  = cx->ioint; opJx = opJn + ILIR_NROWS * tpr; opLn = opJx + ILIR_NROWS * tpr; opLx = opLn + ILIR_NROWS * tpr;
    opRn  = opLx + ILIR_NROWS * tpr; opRx = opRn + tpr;
    for (jg = jmax[v]; jg >= jmin[v]; jg -= nr) {
      nr = is_il ? ESL_MIN(ILIR_NROWS, jg - jmin[v] + 1) : 1;
      for (r = 0; r < nr; r++) {
        j    = jg - r;
        jp_v = j - jmin[v];
        vhdn = hd_min(cp9b, v, jp_v);
        vhdx = hd_max(cp9b, v, jp_v);
        rhdn[r] = vhdn; rhdx[r] = vhdx;
        float **oJ  = opJ  + r * tpr, **oL  = opL  + r * tpr;
        int    *oJn = opJn + r * tpr,  *oJx = opJx + r * tpr, *oLn = opLn + r * tpr, *oLx = opLx + r * tpr;
        int     nt  = r * tpr, nJo = 0, nLo = 0, nRo = 0;
        rself[r] = FALSE; rsJ[r] = rsL[r] = 0;
        for (y = cm->plast[v]; y > cm->plast[v] - cm->pnum[v]; y--) {
          if (y == 0) continue;
          sd  = StateDelta(cm->sttype[y]);
          sdl = StateLeftDelta(cm->sttype[y]);
          sdr = StateRightDelta(cm->sttype[y]);
          int do_J_y = Jv[y], do_L_y = (Lv[y] && fill_L), do_R_y = (Rv[y] && fill_R);
          if (! (do_J_y || do_L_y || do_R_y)) continue;
          if (is_il && y == v) { rself[r] = TRUE; rsJ[r] = nJo; rsL[r] = nLo; continue; } /* the IL self term goes in the serial pass, after the rs{J,L}[r] terms so far */
          voffset = v - cm->cfirst[y];
          tsc     = cm->tsc[y][voffset];
          jp_y    = j - jmin[y];
          in0     = (j     >= jmin[y] && j     <= jmax[y]) ? TRUE : FALSE;
          in1     = (j+sdr >= jmin[y] && j+sdr <= jmax[y]) ? TRUE : FALSE;
          h0n     = in0 ? hd_min(cp9b, y, jp_y)     : 0; h0x = in0 ? hd_max(cp9b, y, jp_y)     : -1;
          h1n     = in1 ? hd_min(cp9b, y, jp_y+sdr) : 0; h1x = in1 ? hd_max(cp9b, y, jp_y+sdr) : -1;
          /* TRCKPT_IO_TERM(): a new term row t for d in [on,ox], fed to the J, L and/or R deck. A skipped
           * cell (d == j) holds -inf, which FLogsum() adds exactly as nothing (see FLogsum()). */
#define TRCKPT_IO_TERM(feedJ, feedL, feedR) do {                         \
            ESL_DASSERT1((on >= vhdn && ox <= vhdx && ox - on < maxdw && nt < (r+1) * tpr)); \
            t = termA + (int64_t) nt * maxdw; nt++;                         \
            if (feedJ) { oJ[nJo] = t; oJn[nJo] = on - vhdn; oJx[nJo] = ox - vhdn; nJo++; } \
            if (feedL) { oL[nLo] = t; oLn[nLo] = on - vhdn; oLx[nLo] = ox - vhdn; nLo++; } \
            if (feedR) { opR[nRo] = t; opRn[nRo] = on - vhdn; opRx[nRo] = ox - vhdn; nRo++; } \
          } while (0)
          switch (cm->sttype[y]) {
          case MP_st:
            if (j != L && do_J_v && do_J_y && in1) {
              on = ESL_MAX(vhdn, h1n - sd); ox = ESL_MIN(vhdx, h1x - sd);
              if (on <= ox) {
                TRCKPT_IO_TERM(TRUE, FALSE, FALSE);
                for (d = on; d <= ox; d++) { i = j-d+1; t[d-vhdn] = (d == j) ? -eslINFINITY : Jbb[y][jp_y+sdr][d-h1n+sd] + tsc + cm->oesc[y][dsq[i-1]*cm->abc->Kp+dsq[j+1]]; }
              }
            }
            if (j == L && do_L_y && in0 && (do_J_v || do_L_v)) {
              on = ESL_MAX(vhdn, h0n - sdl); ox = ESL_MIN(vhdx, h0x - sdl);
              if (on <= ox) {
                TRCKPT_IO_TERM(do_J_v, do_L_v, FALSE);
                for (d = on; d <= ox; d++) { i = j-d+1; t[d-vhdn] = (d == j) ? -eslINFINITY : Lbb[y][jp_y][d-h0n+sdl] + tsc + cm->lmesc[y][dsq[i-1]]; }
              }
            }
            if (j != L && do_R_y && in1 && (do_J_v || do_R_v) && j >= vhdn && j <= vhdx && j+sdr >= h1n && j+sdr <= h1x) {
              on = ox = j;
              TRCKPT_IO_TERM(do_J_v, FALSE, do_R_v);
              t[j-vhdn] = Rbb[y][jp_y+sdr][j-h1n+sdr] + tsc + cm->rmesc[y][dsq[j+1]];
            }
            break;
          case ML_st:
          case IL_st:
            if (in0) {
              on = ESL_MAX(vhdn, h0n - sdl); ox = ESL_MIN(vhdx, h0x - sdl);
              if (on <= ox && do_J_v && do_J_y) {
                TRCKPT_IO_TERM(TRUE, FALSE, FALSE);
                for (d = on; d <= ox; d++) { i = j-d+1; t[d-vhdn] = (d == j) ? -eslINFINITY : Jbb[y][jp_y][d-h0n+sd] + tsc + cm->oesc[y][dsq[i-1]]; }
              }
              if (on <= ox && do_L_v && do_L_y) {
                TRCKPT_IO_TERM(FALSE, TRUE, FALSE);
                for (d = on; d <= ox; d++) { i = j-d+1; t[d-vhdn] = (d == j) ? -eslINFINITY : Lbb[y][jp_y][d-h0n+sd] + tsc + cm->oesc[y][dsq[i-1]]; }
              }
            }
            if (v != y && do_R_y && in0 && (do_J_v || do_R_v) && j >= vhdn && j <= vhdx && j >= h0n && j <= h0x) {
              on = ox = j;
              TRCKPT_IO_TERM(do_J_v, FALSE, do_R_v);
              t[j-vhdn] = Rbb[y][jp_y][j-h0n] + tsc;
            }
            break;
          case MR_st:
          case IR_st:
            if (j != L && in1) {
              on = ESL_MAX(vhdn, h1n - sd); ox = ESL_MIN(vhdx, h1x - sd);
              if (on <= ox && do_J_v && do_J_y) {
                TRCKPT_IO_TERM(TRUE, FALSE, FALSE);
                for (d = on; d <= ox; d++) t[d-vhdn] = Jbb[y][jp_y+sdr][d-h1n+sd] + tsc + cm->oesc[y][dsq[j+1]];
              }
              if (on <= ox && do_R_v && do_R_y) {
                TRCKPT_IO_TERM(FALSE, FALSE, TRUE);
                for (d = on; d <= ox; d++) t[d-vhdn] = Rbb[y][jp_y+sdr][d-h1n+sd] + tsc + cm->oesc[y][dsq[j+1]];
              }
            }
            if (j == L && v != y && do_L_y && in0 && (do_J_v || do_L_v)) {
              on = ESL_MAX(vhdn, h0n); ox = ESL_MIN(vhdx, h0x);
              if (on <= ox) {
                TRCKPT_IO_TERM(do_J_v, do_L_v, FALSE);
                for (d = on; d <= ox; d++) t[d-vhdn] = Lbb[y][jp_y][d-h0n] + tsc;
              }
            }
            break;
          case S_st:
          case E_st:
          case D_st:
            if (in0) {
              on = ESL_MAX(vhdn, h0n); ox = ESL_MIN(vhdx, h0x);
              if (on <= ox && do_J_v && do_J_y) { TRCKPT_IO_TERM(TRUE, FALSE, FALSE); for (d = on; d <= ox; d++) t[d-vhdn] = Jbb[y][jp_y][d-h0n] + tsc; }
              if (on <= ox && do_L_v && do_L_y) { TRCKPT_IO_TERM(FALSE, TRUE, FALSE); for (d = on; d <= ox; d++) t[d-vhdn] = Lbb[y][jp_y][d-h0n] + tsc; }
              if (on <= ox && do_R_v && do_R_y) { TRCKPT_IO_TERM(FALSE, FALSE, TRUE); for (d = on; d <= ox; d++) t[d-vhdn] = Rbb[y][jp_y][d-h0n] + tsc; }
            }
            break;
          }
#undef TRCKPT_IO_TERM
        }
        /* the R deck (IL or IR), and the J and L decks of IR, have no self term from this row */
        if (do_R_v) for (k = 0; k < nRo; k++) for (dp_v = opRn[k]; dp_v <= opRx[k]; dp_v++) Rbv[jp_v][dp_v] = FLogsum(Rbv[jp_v][dp_v], opR[k][dp_v]);
        if (! is_il) {
          if (do_J_v) for (k = 0; k < nJo; k++) for (dp_v = oJn[k]; dp_v <= oJx[k]; dp_v++) Jbv[jp_v][dp_v] = FLogsum(Jbv[jp_v][dp_v], oJ[k][dp_v]);
          if (do_L_v) for (k = 0; k < nLo; k++) for (dp_v = oLn[k]; dp_v <= oLx[k]; dp_v++) Lbv[jp_v][dp_v] = FLogsum(Lbv[jp_v][dp_v], oL[k][dp_v]);
        }
        rnJ[r] = nJo; rnL[r] = nLo;
        /* ensure all cells are >= IMPOSSIBLE (IL J and L: in the serial pass below) */
        for (dp_v = vhdx - vhdn; dp_v >= 0; dp_v--) {
          if (do_J_v && ! is_il && Jbv[jp_v][dp_v] < IMPOSSIBLE) Jbv[jp_v][dp_v] = IMPOSSIBLE;
          if (do_L_v && ! is_il && Lbv[jp_v][dp_v] < IMPOSSIBLE) Lbv[jp_v][dp_v] = IMPOSSIBLE;
          if (do_R_v &&            Rbv[jp_v][dp_v] < IMPOSSIBLE) Rbv[jp_v][dp_v] = IMPOSSIBLE;
        }
      }
      /* IL J and L: the serial passes over d (descending) of the nr rows, interleaved */
      if (is_il && (do_J_v || do_L_v)) {
        maxw = 0;
        for (r = 0; r < nr; r++) maxw = ESL_MAX(maxw, rhdx[r] - rhdn[r] + 1);
        for (dd = 0; dd < maxw; dd++) {
          for (r = 0; r < nr; r++) {
            d = rhdx[r] - dd;
            if (d < rhdn[r]) continue;
            j    = jg - r;
            jp_v = j - jmin[v];
            dp_v = d - rhdn[r];
            i    = j - d + 1;
            sv   = (rself[r] && d != j && d+1 <= rhdx[r]) ? TRUE : FALSE; /* is the self cell (j,d+1) in v's band? */
            if (do_J_v) {
              float **oJ = opJ + r * tpr; int *oJn = opJn + r * tpr, *oJx = opJx + r * tpr;
              sc = Jbv[jp_v][dp_v];
              for (k = 0; k < rnJ[r]; k++) {
                if (k == rsJ[r] && sv) sc = FLogsum(sc, Jbv[jp_v][dp_v+1] + tsc_self + cm->oesc[v][dsq[i-1]]);
                if (dp_v >= oJn[k] && dp_v <= oJx[k]) sc = FLogsum(sc, oJ[k][dp_v]);
              }
              if (rsJ[r] == rnJ[r] && sv) sc = FLogsum(sc, Jbv[jp_v][dp_v+1] + tsc_self + cm->oesc[v][dsq[i-1]]);
              Jbv[jp_v][dp_v] = (sc < IMPOSSIBLE) ? IMPOSSIBLE : sc;
            }
            if (do_L_v) {
              float **oL = opL + r * tpr; int *oLn = opLn + r * tpr, *oLx = opLx + r * tpr;
              sc = Lbv[jp_v][dp_v];
              for (k = 0; k < rnL[r]; k++) {
                if (k == rsL[r] && sv) sc = FLogsum(sc, Lbv[jp_v][dp_v+1] + tsc_self + cm->oesc[v][dsq[i-1]]);
                if (dp_v >= oLn[k] && dp_v <= oLx[k]) sc = FLogsum(sc, oL[k][dp_v]);
              }
              if (rsL[r] == rnL[r] && sv) sc = FLogsum(sc, Lbv[jp_v][dp_v+1] + tsc_self + cm->oesc[v][dsq[i-1]]);
              Lbv[jp_v][dp_v] = (sc < IMPOSSIBLE) ? IMPOSSIBLE : sc;
            }
          }
        }
      }
    }
  }

  /* R-L.3 EL tail: deal with local-end transitions v->EL, per mode (J/L/R),
   * mirroring cm_TrOutsideAlignHB's v->EL block cell-for-cell (cm_dpalign_
   * trunc.c ~11262-11390).  The EL decks (cx->{J,L,R}elbeta) are banded on
   * the upper d-edge (trckpt_el_compute_dmax); the EL->EL self-transition +
   * posterior fold happen once, after the whole Step B sweep, in the caller
   * (mirrors R-L.2's non-trunc split). */
  if (cx->have_el && NOT_IMPOSSIBLE(cm->endsc[v])) {
    int sd_v  = StateDelta(cm->sttype[v]);
    int sdl_v = StateLeftDelta(cm->sttype[v]);
    int sdr_v = StateRightDelta(cm->sttype[v]);
    int emm   = Emitmode(cm->sttype[v]);
    float const *lmesc_v = cm->lmesc[v], *rmesc_v = cm->rmesc[v];
    int dn, dx, jn2, jx2;

    /* J mode */
    if (do_J_v && Jv[cx->M]) {
      jn2 = jmin[v] - sdr_v; jx2 = jmax[v] - sdr_v;
      /* R-L.5a fix: jn2 can go negative for right-emitting v (MP/MR/IR,
       * sdr_v>0) when jmin[v]==0 -- v's own band is HMM-approximate and
       * doesn't know a priori this recurrence needs j>=sdr_v; a negative
       * EL-row j is a structurally-impossible position (would require
       * indexing before residue 1), so skip it (equivalent to IMPOSSIBLE,
       * matching the eldmax "r<0 skip" guard trckpt_el_compute_dmax already
       * applies).  Never triggered by bps=0 (ML/IL/D/S/E have sdr_v==0). */
      if (jn2 < 0) jn2 = 0;
      for (j = jn2; j <= jx2; j++) {
        jp_v = j - jmin[v];
        dn = hd_min(cp9b, v, jp_v + sdr_v) - sd_v;
        dx = hd_max(cp9b, v, jp_v + sdr_v) - sd_v;
        /* R-L.5a fix: dn can also go negative (band-dependent, independent of
         * the jn2 clamp above) when hdmin[row] < sd_v; clamp -- dp_v/i are
         * both derived FROM dn so clamping before deriving them keeps the
         * Jbv[][] read alignment correct (dp_v(d) = d - hdmin[row] always). */
        if (dn < 0) dn = 0;
        i = j - dn + 1; dp_v = dn - hd_min(cp9b, v, jp_v + sdr_v);
        switch (emm) {
        case EMITPAIR:
          for (d = dn; d <= dx; d++, dp_v++, i--) {
            escore = cm->oesc[v][dsq[i-1]*cm->abc->Kp+dsq[j+1]];
            cx->Jelbeta[j][d] = FLogsum(cx->Jelbeta[j][d], (Jbv[jp_v+sdr_v][dp_v+sd_v] + cm->endsc[v] + escore));
          } break;
        case EMITLEFT:
          for (d = dn; d <= dx; d++, dp_v++, i--) {
            escore = cm->oesc[v][dsq[i-1]];
            cx->Jelbeta[j][d] = FLogsum(cx->Jelbeta[j][d], (Jbv[jp_v+sdr_v][dp_v+sd_v] + cm->endsc[v] + escore));
          } break;
        case EMITRIGHT:
          escore = cm->oesc[v][dsq[j+1]];
          for (d = dn; d <= dx; d++, dp_v++)
            cx->Jelbeta[j][d] = FLogsum(cx->Jelbeta[j][d], (Jbv[jp_v+sdr_v][dp_v+sd_v] + cm->endsc[v] + escore));
          break;
        case EMITNONE:
          for (d = dn; d <= dx; d++, dp_v++)
            cx->Jelbeta[j][d] = FLogsum(cx->Jelbeta[j][d], (Jbv[jp_v+sdr_v][dp_v+sd_v] + cm->endsc[v]));
          break;
        }
      }
    }

    /* L mode */
    if (do_L_v && Lv[cx->M]) {
      jn2 = jmin[v]; jx2 = jmax[v];
      for (j = jn2; j <= jx2; j++) {
        jp_v = j - jmin[v];
        dn = hd_min(cp9b, v, jp_v) - sdl_v;
        dx = hd_max(cp9b, v, jp_v) - sdl_v;
        /* R-L.5a fix: same dn<0 clamp as the J-mode block above. */
        if (dn < 0) dn = 0;
        i = j - dn + 1; dp_v = dn - hd_min(cp9b, v, jp_v);
        switch (emm) {
        case EMITPAIR:
          if (j == L) {
            for (d = dn; d <= dx; d++, dp_v++, i--) {
              escore = lmesc_v[dsq[i-1]];
              cx->Lelbeta[j][d] = FLogsum(cx->Lelbeta[j][d], (Lbv[jp_v][dp_v+sdl_v] + cm->endsc[v] + escore));
            }
          }
          break;
        case EMITLEFT:
          for (d = dn; d <= dx; d++, dp_v++, i--) {
            escore = cm->oesc[v][dsq[i-1]];
            cx->Lelbeta[j][d] = FLogsum(cx->Lelbeta[j][d], (Lbv[jp_v][dp_v+sdl_v] + cm->endsc[v] + escore));
          } break;
        case EMITRIGHT:
          if (j == L) {
            for (d = dn; d <= dx; d++, dp_v++)
              cx->Lelbeta[j][d] = FLogsum(cx->Lelbeta[j][d], (Lbv[jp_v][dp_v] + cm->endsc[v]));
          }
          break;
        case EMITNONE:
          for (d = dn; d <= dx; d++, dp_v++)
            cx->Lelbeta[j][d] = FLogsum(cx->Lelbeta[j][d], (Lbv[jp_v][dp_v] + cm->endsc[v]));
          break;
        }
      }
    }

    /* R mode */
    if (do_R_v && Rv[cx->M]) {
      jn2 = jmin[v] - sdr_v; jx2 = jmax[v] - sdr_v;
      /* R-L.5a fix: same jn2<0 clamp as the J-mode block above. */
      if (jn2 < 0) jn2 = 0;
      for (j = jn2; j <= jx2; j++) {
        jp_v = j - jmin[v];
        dn = hd_min(cp9b, v, jp_v + sdr_v) - sdr_v;
        dx = hd_max(cp9b, v, jp_v + sdr_v) - sdr_v;
        /* R-L.5a fix: same dn<0 clamp as the J-mode block above. */
        if (dn < 0) dn = 0;
        i = j - dn + 1; dp_v = dn - hd_min(cp9b, v, jp_v + sdr_v);
        switch (emm) {
        case EMITPAIR:
          for (d = dn; d <= dx; d++, dp_v++, i--) {
            if (i == 1) {
              escore = rmesc_v[dsq[j+1]];
              cx->Relbeta[j][d] = FLogsum(cx->Relbeta[j][d], (Rbv[jp_v+sdr_v][dp_v+sdr_v] + cm->endsc[v] + escore));
            }
          } break;
        case EMITLEFT:
          for (d = dn; d <= dx; d++, dp_v++, i--) {
            if (i == 1)
              cx->Relbeta[j][d] = FLogsum(cx->Relbeta[j][d], (Rbv[jp_v][dp_v] + cm->endsc[v]));
          } break;
        case EMITRIGHT:
          escore = cm->oesc[v][dsq[j+1]];
          for (d = dn; d <= dx; d++, dp_v++)
            cx->Relbeta[j][d] = FLogsum(cx->Relbeta[j][d], (Rbv[jp_v+sdr_v][dp_v+sdr_v] + cm->endsc[v] + escore));
          break;
        case EMITNONE:
          for (d = dn; d <= dx; d++, dp_v++)
            cx->Relbeta[j][d] = FLogsum(cx->Relbeta[j][d], (Rbv[jp_v+sdr_v][dp_v+sdr_v] + cm->endsc[v]));
          break;
        }
      }
    }
  }
}

/* rung-4 (R4.2a): pinned Outside for a BEGL_S/BEGR_S child v of a pinned
 * bifurcation.  The transpose of pin_tr_inside_B: the child's <child-mode>
 * beta gets the parent B's <bmode> beta + the sibling's <sib-mode> alpha, at
 * the single pinned k* (BEGL pins the k-loop = k*; BEGR pins its own d == k*
 * and sums the parent-d/left-frag loop).  Mode wiring (verified term-by-term
 * vs cm_TrOutsideAlignHB BEGL_S/BEGR_S A/B/C/D):
 *   BEGL child plane = lmode, parent = bmode, sibling(BEGR) = rmode
 *   BEGR child plane = rmode, parent = bmode, sibling(BEGL) = lmode
 * For bmode==T the parent beta is the begin scalar trpenalty (no Tbeta deck),
 * read only at the full-span cell (051/052 begin-scalar-degenerate T).        */
static void
pin_tr_outside_Bchild(TR_CKPT_CTX *cx, int v,
                      float ***Jb, float ***Lb, float ***Rb, float ***Tb,   /* OUTSIDE beta */
                      float ***Ja, float ***La, float ***Ra, float ***Ta)   /* INSIDE alpha */
{
  CM_t *cm = cx->cm;
  int   L = cx->L;
  int  *jmin = cx->jmin, *jmax = cx->jmax;
  CP9Bands_t *cp9b = cx->cm->cp9b;
  int   yB = cm->plast[v];        /* parent bifurcation B state */
  int   kind = cx->bkind ? cx->bkind[yB] : 0;
  int   do_J_v = cx->Jv[v], do_L_v = (cx->Lv[v] && cx->fill_L);
  int   do_R_v = (cx->Rv[v] && cx->fill_R);
  int   j, d, k, jp_v, dp_v;

  if (do_J_v) trckpt_deck_init_impossible(cx, v, Jb[v]);
  if (do_L_v) trckpt_deck_init_impossible(cx, v, Lb[v]);
  if (do_R_v) trckpt_deck_init_impossible(cx, v, Rb[v]);

  /* truncated-begin init (parity with the deck; g_pty is IMPOSSIBLE for S
   * states so this is normally a no-op, but keep it for exactness)            */
  if (L >= jmin[v] && L <= jmax[v]) {
    int jp = L - jmin[v];
    if (L >= hd_min(cp9b, v, jp) && L <= hd_max(cp9b, v, jp)) {
      int Lp = L - hd_min(cp9b, v, jp);
      float trpv = cx->g_pty[v];
      if (NOT_IMPOSSIBLE(trpv)) {
        if (cx->preset_mode == TRMODE_J && do_J_v) Jb[v][jp][Lp] = trpv;
        if (cx->preset_mode == TRMODE_L && do_L_v) Lb[v][jp][Lp] = trpv;
        if (cx->preset_mode == TRMODE_R && do_R_v) Rb[v][jp][Lp] = trpv;
      }
    }
  }

  if (kind != 0) {
    char  bmode = cx->bbmode[yB], lmode = cx->blmode[yB], rmode = cx->brmode[yB];
    int   kstar = cx->kpin[yB];
    float trp   = cx->g_pty[yB];
    float ***Pb = trckpt_mode_decks(bmode, Jb, Lb, Rb, Tb); /* parent BETA plane (NULL if T) */

    if (cm->stid[v] == BEGL_S) {
      int z = cm->cnum[yB];                                  /* right sibling = BEGR */
      float ***Pc = trckpt_mode_decks(lmode, Jb, Lb, Rb, Tb); /* child BETA plane    */
      float ***Ps = trckpt_mode_decks(rmode, Ja, La, Ra, Ta); /* sibling ALPHA plane */
      if (Pc != NULL) {
        float **Pcv = Pc[v];
        if (kind == 1) {                                     /* INTERIOR, k=kstar */
          for (j = jmax[v]; j >= jmin[v]; j--) {
            jp_v = j - jmin[v];
            int jp_y = j - jmin[yB];
            int jp_z = j - jmin[z];
            k = kstar;
            if (j+k < jmin[yB] || j+k > jmax[yB]) continue;
            if (j+k < jmin[z]  || j+k > jmax[z])  continue;
            for (d = hd_max(cp9b, v, jp_v); d >= hd_min(cp9b, v, jp_v); d--) {
              dp_v = d - hd_min(cp9b, v, jp_v);
              if (k < (hd_min(cp9b, yB, jp_y+k) - d) || k > (hd_max(cp9b, yB, jp_y+k) - d)) continue;
              if (k < (hd_min(cp9b, z, jp_z+k))      || k > (hd_max(cp9b, z, jp_z+k)))      continue;
              int kp_z = k - hd_min(cp9b, z, jp_z+k);
              int dp_y = d - hd_min(cp9b, yB, jp_y+k);
              float src;
              if (bmode == TRMODE_T) { if (!(d == j && (j+k) == L)) continue; src = trp; }
              else                   { if (Pb == NULL) continue; src = Pb[yB][jp_y+k][dp_y+k]; }
              float sib = (Ps ? Ps[z][jp_z+k][kp_z] : IMPOSSIBLE);
              Pcv[jp_v][dp_v] = FLogsum(Pcv[jp_v][dp_v], src + sib);
            }
          }
        }
        else if (kind == 2) {                                /* LEFT_FULL (entire seq left, k==0) */
          int jn = ESL_MAX(jmin[v], jmin[yB]);
          int jx = ESL_MIN(jmax[v], jmax[yB]);
          for (j = jx; j >= jn; j--) {
            jp_v = j - jmin[v];
            int jp_y = j - jmin[yB];
            int dn = ESL_MAX(hd_min(cp9b, v, jp_v), hd_min(cp9b, yB, jp_y));
            int dx = ESL_MIN(hd_max(cp9b, v, jp_v), hd_max(cp9b, yB, jp_y));
            for (d = dx; d >= dn; d--) {
              dp_v = d - hd_min(cp9b, v, jp_v);
              int dp_y = d - hd_min(cp9b, yB, jp_y);
              if (bmode == TRMODE_T || Pb == NULL) continue;
              Pcv[jp_v][dp_v] = FLogsum(Pcv[jp_v][dp_v], Pb[yB][jp_y][dp_y]);
            }
          }
        }
        /* kind==3 RIGHT_FULL: left child empty -> BEGL child unused */
      }
    }
    else if (cm->stid[v] == BEGR_S) {
      int z = cm->cfirst[yB];                                /* left sibling = BEGL */
      float ***Pc = trckpt_mode_decks(rmode, Jb, Lb, Rb, Tb); /* child BETA plane    */
      float ***Ps = trckpt_mode_decks(lmode, Ja, La, Ra, Ta); /* sibling ALPHA plane */
      if (Pc != NULL) {
        float **Pcv = Pc[v];
        if (kind == 1) {                                     /* INTERIOR: child d==k*, sum left-frag k */
          int jn = ESL_MAX(jmin[v], jmin[yB]);
          int jx = ESL_MIN(jmax[v], jmax[yB]);
          for (j = jx; j >= jn; j--) {
            jp_v = j - jmin[v];
            int jp_y = j - jmin[yB];
            int jp_z = j - jmin[z];
            d = kstar;
            if (d < ESL_MAX(hd_min(cp9b, v, jp_v), j - jmax[z]) || d > ESL_MIN(hd_max(cp9b, v, jp_v), jp_z)) continue;
            dp_v = d - hd_min(cp9b, v, jp_v);
            int i = j - d + 1;
            int kmin = ESL_MAX((hd_min(cp9b, yB, jp_y)-d), (hd_min(cp9b, z, jp_z-d)));
            int kmax = ESL_MIN((hd_max(cp9b, yB, jp_y)-d), (hd_max(cp9b, z, jp_z-d)));
            for (k = kmin; k <= kmax; k++) {
              int kp_z = k - hd_min(cp9b, z, jp_z-d);
              int dp_y = d - hd_min(cp9b, yB, jp_y);
              float src;
              if (bmode == TRMODE_T) { if (!(k == (i-1) && j == L)) continue; src = trp; }
              else                   { if (Pb == NULL) continue; src = Pb[yB][jp_y][dp_y+k]; }
              float sib = (Ps ? Ps[z][jp_z-d][kp_z] : IMPOSSIBLE);
              Pcv[jp_v][dp_v] = FLogsum(Pcv[jp_v][dp_v], src + sib);
            }
          }
        }
        else if (kind == 3) {                                /* RIGHT_FULL (entire seq right, k==0) */
          for (j = jmax[v]; j >= jmin[v]; j--) {
            if (j < jmin[yB] || j > jmax[yB]) continue;
            jp_v = j - jmin[v];
            int jp_y = j - jmin[yB];
            int dn = ESL_MAX(hd_min(cp9b, v, jp_v), hd_min(cp9b, yB, jp_y));
            int dx = ESL_MIN(hd_max(cp9b, v, jp_v), hd_max(cp9b, yB, jp_y));
            for (d = dx; d >= dn; d--) {
              dp_v = d - hd_min(cp9b, v, jp_v);
              int dp_y = d - hd_min(cp9b, yB, jp_y);
              if (bmode == TRMODE_T || Pb == NULL) continue;
              Pcv[jp_v][dp_v] = FLogsum(Pcv[jp_v][dp_v], Pb[yB][jp_y][dp_y]);
            }
          }
        }
        /* kind==2 LEFT_FULL: right child empty -> BEGR child unused */
      }
    }
  }

  /* floor to IMPOSSIBLE */
  for (j = jmin[v]; j <= jmax[v]; j++) {
    jp_v = j - jmin[v];
    for (dp_v = 0; dp_v <= (hd_max(cp9b, v, jp_v) - hd_min(cp9b, v, jp_v)); dp_v++) {
      if (do_J_v && Jb[v][jp_v][dp_v] < IMPOSSIBLE) Jb[v][jp_v][dp_v] = IMPOSSIBLE;
      if (do_L_v && Lb[v][jp_v][dp_v] < IMPOSSIBLE) Lb[v][jp_v][dp_v] = IMPOSSIBLE;
      if (do_R_v && Rb[v][jp_v][dp_v] < IMPOSSIBLE) Rb[v][jp_v][dp_v] = IMPOSSIBLE;
    }
  }
}

/* Truncated OptAcc deck v (modes J + resolved marginal), bps=0 global
 * no-EL.  Mirrors cm_TrOptAccAlignHB recurrence + FLogsum/max order +
 * shadow encoding for IL/ML, IR/MR, D/S.  have_el=FALSE.  Reads emit decks
 * (cx->Jl_pp/Ll_pp/Jr_pp/Rr_pp) and child OA decks from store (Joa/Loa/Roa)
 * or seeds (Jck/Lck/Rck); writes OA alpha into [v] and (if shadow decks
 * non-NULL) the per-state shadows Jshv/Lshv/Rshv. */
static void
trckpt_tr_optacc_deck(TR_CKPT_CTX *cx, int v,
                      float ***Joa, float ***Loa, float ***Roa,
                      float ***Jck, float ***Lck, float ***Rck,
                      char **Jshv, char **Lshv, char **Rshv)
{
#define JOA(vv) (Joa[vv] ? Joa[vv] : (Jck ? Jck[vv] : NULL))
#define LOA(vv) (Loa[vv] ? Loa[vv] : (Lck ? Lck[vv] : NULL))
#define ROA(vv) (Roa[vv] ? Roa[vv] : (Rck ? Rck[vv] : NULL))
  CM_t *cm = cx->cm;
  int   *jmin = cx->jmin, *jmax = cx->jmax, *imin = cx->imin;
  CP9Bands_t *cp9b = cx->cm->cp9b;
  int   *Jv = cx->Jv, *Lv = cx->Lv, *Rv = cx->Rv;
  int    fill_L = cx->fill_L, fill_R = cx->fill_R;
  float **Jl_pp = cx->Jl_pp, **Ll_pp = cx->Ll_pp, **Jr_pp = cx->Jr_pp, **Rr_pp = cx->Rr_pp;
  float **Jav = Joa[v];
  float **Lav = (Loa ? Loa[v] : NULL);
  float **Rav = (Roa ? Roa[v] : NULL);
  int sd  = StateDelta(cm->sttype[v]);
  int sdr = StateRightDelta(cm->sttype[v]);
  int sdl = StateLeftDelta(cm->sttype[v]);   /* rung-4 R4.3: MP left delta (sdl=1) */
  int nins_v = NumReachableInserts(cm->stid[v]);
  int do_J_v = Jv[v], do_L_v = (Lv[v] && fill_L), do_R_v = (Rv[v] && fill_R);
  int do_J_y, do_L_y, do_R_y;
  int j, d, i, y, yoffset, yctr, jp_v, jp_y, ip_v, dp_v, dp_y, dp_y_sd, j_sdr;
  int yvalidA[MAXCONNECT], yvalid_ct, yvalid_idx;
  float sc;

  if (do_J_v) trckpt_deck_init_impossible(cx, v, Jav);
  if (do_L_v) trckpt_deck_init_impossible(cx, v, Lav);
  if (do_R_v) trckpt_deck_init_impossible(cx, v, Rav);
  if (Jshv && cx->deck_nc[v] > 0) memset(Jshv[0], (int)((char)USED_EL), (size_t)cx->deck_nc[v]);
  if (Lshv && cx->deck_nc[v] > 0) memset(Lshv[0], (int)((char)USED_EL), (size_t)cx->deck_nc[v]);
  if (Rshv && cx->deck_nc[v] > 0) memset(Rshv[0], (int)((char)USED_EL), (size_t)cx->deck_nc[v]);

  if (cm->sttype[v] == E_st) return; /* cells remain IMPOSSIBLE */

  /* DZero Jyshadow init: route d==sd cell to the unique StateDelta==0 child,
   * OR to USED_EL if a local end beats the all-deletes path (R-L.3 have_el
   * branch, mirroring cm_InitializeOptAccShadowDZeroHB:7876-7887 -- the SAME
   * function stock cm_TrOptAccAlignHB's J-mode DZero init calls). */
  if (Jshv && Jv[v] && cm->sttype[v] != B_st) {
    int yy = cm->cfirst[v];
    while (StateDelta(cm->sttype[yy]) != 0) yy++;
    int yoff = yy - cm->cfirst[v];
    if (cx->have_el && cx->el_endsc > cx->el_esc[v]) yoff = (int) USED_EL;
    for (j = ESL_MAX(sd, jmin[v]); j <= jmax[v]; j++) {
      jp_v = j - jmin[v];
      if (hd_min(cp9b, v, jp_v) <= hd_max(cp9b, v, jp_v)) {
        if ((j - sdr) >= jmin[yy] && (j - sdr) <= jmax[yy]) {
          int jp_y2 = j - sdr - jmin[yy];
          if (sd >= hd_min(cp9b, v, jp_v) && sd <= hd_max(cp9b, v, jp_v) &&
              0  >= hd_min(cp9b, yy, jp_y2) && 0 <= hd_max(cp9b, yy, jp_y2)) {
            dp_v = sd - hd_min(cp9b, v, jp_v);
            Jshv[jp_v][dp_v] = (char) yoff;
          }
        }
      }
    }
  }

  /* R-L.3 EL: re-init this state's OA deck(s) from the EL prefix-sum
   * (substitute, don't omit -- R-L.2's 051/053 precedent), per mode (J: sd,
   * L: sdl, R: sdr).  {J,L,R}av[v][j][d] = el{J,L,R}alpha[j-shift][d-shift];
   * yshadow stays USED_EL (memset above).  Mirrors cm_TrOptAccAlignHB's
   * per-mode read of {Jl,Ll,Rr}_pp[cm->M] via the elalpha-substitute pattern
   * (R-L.2 non-trunc port, cm_dpalign.c:1551-1563), 3x. */
  /* R-L.5a fix: j-sdr/d-sd(l/r) can go negative for right-emitting v (MP/MR/IR)
   * near v's own band edge (jmin[v]/hdmin[v] are HMM-approximate and don't
   * know a priori this substitute needs j>=sdr, d>=sd) -- a negative
   * elalpha index is a structurally-impossible EL-escape position, so skip
   * it (Jav/Lav/Rav cell stays IMPOSSIBLE from the init above, which is
   * correct: no such alignment exists).  Never triggered by bps=0
   * (ML/IL/D/S/E have sdr==sdl==0, sd<=1). */
  if (cx->have_el && NOT_IMPOSSIBLE(cm->endsc[v])) {
    if (do_J_v && Jv[cx->M]) {
      for (j = jmin[v]; j <= jmax[v]; j++) {
        if (j - sdr < 0) continue;
        jp_v = j - jmin[v];
        for (d = hd_min(cp9b, v, jp_v); d <= hd_max(cp9b, v, jp_v); d++) {
          if (d - sd < 0) continue;
          dp_v = d - hd_min(cp9b, v, jp_v);
          Jav[jp_v][dp_v] = cx->Jelalpha[j-sdr][d-sd];
        }
      }
    }
    if (do_L_v && Lv[cx->M]) {
      for (j = jmin[v]; j <= jmax[v]; j++) {
        jp_v = j - jmin[v];
        for (d = hd_min(cp9b, v, jp_v); d <= hd_max(cp9b, v, jp_v); d++) {
          if (d - sdl < 0) continue;
          dp_v = d - hd_min(cp9b, v, jp_v);
          Lav[jp_v][dp_v] = cx->Lelalpha[j][d-sdl];
        }
      }
    }
    if (do_R_v && Rv[cx->M]) {
      for (j = jmin[v]; j <= jmax[v]; j++) {
        if (j - sdr < 0) continue;
        jp_v = j - jmin[v];
        for (d = hd_min(cp9b, v, jp_v); d <= hd_max(cp9b, v, jp_v); d++) {
          if (d - sdr < 0) continue;
          dp_v = d - hd_min(cp9b, v, jp_v);
          Rav[jp_v][dp_v] = cx->Relalpha[j-sdr][d-sdr];
        }
      }
    }
  }

  if (StateIsDetached(cm, v)) return;

  if (cm->sttype[v] == ML_st || cm->sttype[v] == MR_st) {
    /* ML and MR cannot self transit, so use the for y { for j { for d } }
     * order (as the stock HB kernels do): each cell sees its children in
     * the same order as in the for j { for d { for y } } order still used
     * for IL/IR, and the emission and floor are applied after all children,
     * so the result is identical (brief 26_0821-236). The J deck and the
     * deck in which v emits (L for ML, R for MR) use j-sdr and d-sd in y;
     * the deck in which v is silent uses j and d.
     */
    int    is_ml  = (cm->sttype[v] == ML_st) ? TRUE : FALSE;
    int    do_E_v = is_ml ? do_L_v : do_R_v, do_S_v = is_ml ? do_R_v : do_L_v, do_E_y, do_S_y;
    float **Eav   = is_ml ? Lav : Rav, **Sav = is_ml ? Rav : Lav;
    float **Jay, **Eay, **Say;
    char  **Esh   = is_ml ? Lshv : Rshv, **Ssh = is_ml ? Rshv : Lshv;
    char    E_off = is_ml ? TRMODE_L_OFFSET : TRMODE_R_OFFSET, S_off = is_ml ? TRMODE_R_OFFSET : TRMODE_L_OFFSET;
    int    jn, jx, dn, dx, dpn, dpx, hdn_v, hdx_v, hdn_y, hdx_y;
    for (yctr = 0; yctr < cm->cnum[v]; yctr++) {
      yoffset = (yctr + nins_v) % cm->cnum[v]; /* consensus child first, as above */
      y = cm->cfirst[v] + yoffset;
      do_J_y = Jv[y];
      do_E_y = is_ml ? (Lv[y] && fill_L) : (Rv[y] && fill_R);
      do_S_y = is_ml ? (Rv[y] && fill_R) : (Lv[y] && fill_L);
      Jay = JOA(y); Eay = is_ml ? LOA(y) : ROA(y); Say = is_ml ? ROA(y) : LOA(y);
      if ((do_J_v && do_J_y) || (do_E_v && do_E_y)) {
        jn = ESL_MAX(jmin[v], jmin[y] + sdr); jx = ESL_MIN(jmax[v], jmax[y] + sdr);
        for (j = jn; j <= jx; j++) {
          jp_v = j - jmin[v]; jp_y = j - jmin[y] - sdr;
          hdn_v = hd_min(cp9b, v, jp_v); hdx_v = hd_max(cp9b, v, jp_v);
          hdn_y = hd_min(cp9b, y, jp_y); hdx_y = hd_max(cp9b, y, jp_y);
          dn = ESL_MAX(hdn_v, hdn_y + sd); dx = ESL_MIN(hdx_v, hdx_y + sd);
          dpn = dn - hdn_v; dpx = dx - hdn_v; dp_y = dn - hdn_y - sd;
          for (dp_v = dpn; dp_v <= dpx; dp_v++, dp_y++) {
            if (do_J_v && do_J_y) { if ((sc = Jay[jp_y][dp_y]) > Jav[jp_v][dp_v]) { Jav[jp_v][dp_v] = sc; if (Jshv) Jshv[jp_v][dp_v] = (char) (yoffset + TRMODE_J_OFFSET); } }
            if (do_E_v && do_E_y) { if ((sc = Eay[jp_y][dp_y]) > Eav[jp_v][dp_v]) { Eav[jp_v][dp_v] = sc; if (Esh) Esh[jp_v][dp_v] = (char) (yoffset + E_off); } }
          }
        }
      }
      if (do_S_v && (do_J_y || do_S_y)) {
        jn = ESL_MAX(jmin[v], jmin[y]); jx = ESL_MIN(jmax[v], jmax[y]);
        for (j = jn; j <= jx; j++) {
          jp_v = j - jmin[v]; jp_y = j - jmin[y];
          hdn_v = hd_min(cp9b, v, jp_v); hdx_v = hd_max(cp9b, v, jp_v);
          hdn_y = hd_min(cp9b, y, jp_y); hdx_y = hd_max(cp9b, y, jp_y);
          dn = ESL_MAX(hdn_v, hdn_y); dx = ESL_MIN(hdx_v, hdx_y);
          dpn = dn - hdn_v; dpx = dx - hdn_v; dp_y = dn - hdn_y;
          for (dp_v = dpn; dp_v <= dpx; dp_v++, dp_y++) {
            if (do_J_y) { if ((sc = Jay[jp_y][dp_y]) > Sav[jp_v][dp_v]) { Sav[jp_v][dp_v] = sc; if (Ssh) Ssh[jp_v][dp_v] = (char) (yoffset + TRMODE_J_OFFSET); } }
            if (do_S_y) { if ((sc = Say[jp_y][dp_y]) > Sav[jp_v][dp_v]) { Sav[jp_v][dp_v] = sc; if (Ssh) Ssh[jp_v][dp_v] = (char) (yoffset + S_off); } }
          }
        }
      }
    }
    for (j = jmin[v]; j <= jmax[v]; j++) {
      jp_v = j - jmin[v]; hdn_v = hd_min(cp9b, v, jp_v); hdx_v = hd_max(cp9b, v, jp_v);
      i = j - hdn_v + 1;
      for (d = hdn_v, dp_v = 0; d <= hdx_v; d++, dp_v++, i--) {
        float Jpp, Epp;
        if (is_ml && (do_J_v || do_E_v)) ip_v = i - imin[v];
        if (do_J_v) {
          Jpp = is_ml ? Jl_pp[v][ip_v] : Jr_pp[v][jp_v];
          Jav[jp_v][dp_v] = FLogsum(Jav[jp_v][dp_v], Jpp);
          Jav[jp_v][dp_v] = ESL_MAX(Jav[jp_v][dp_v], IMPOSSIBLE);
          if ((! cx->have_el) && Jshv && Jshv[jp_v][dp_v] == (char)USED_EL && d > sd) Jav[jp_v][dp_v] = IMPOSSIBLE;
        }
        if (do_E_v) {
          Epp = is_ml ? Ll_pp[v][ip_v] : Rr_pp[v][jp_v];
          if (d >= 2) {
            Eav[jp_v][dp_v] = FLogsum(Eav[jp_v][dp_v], Epp);
            if ((! cx->have_el) && Esh && Esh[jp_v][dp_v] == (char)USED_EL) Eav[jp_v][dp_v] = IMPOSSIBLE;
          } else {
            Eav[jp_v][dp_v] = Epp;
            if (Esh) Esh[jp_v][dp_v] = USED_TRUNC_END;
          }
          Eav[jp_v][dp_v] = ESL_MAX(Eav[jp_v][dp_v], IMPOSSIBLE);
        }
        if (do_S_v) Sav[jp_v][dp_v] = ESL_MAX(Sav[jp_v][dp_v], IMPOSSIBLE);
      }
    }
    return;
  }

  if (cm->sttype[v] == IL_st) { /* ML: see above */
    /* IL self transits: in the J and L decks cell (j,d) reads (j,d-1).
     * For each j, visit the children y with an inner d loop; children
     * before v itself are max'ed into the cells, children after v into
     * scratch rows, and a serial pass over d then compares each cell with
     * the self transition and the scratch row, in the old child order,
     * before the emission and floor. Identical to the old j-d-y order
     * (brief 26_0821-240), as in cm_TrOptAccAlignHB(). */
    if (do_J_v || do_L_v || do_R_v) {
      int    yhdnA[MAXCONNECT], yhdxA[MAXCONNECT], yself_idx, have_after, is_after, vhdn, vhdx, dn, dx, dpn;
      float *JsA, *LsA; char *JshA, *LshA;
      if (cx->ilsc == NULL) { cx->ilsc = malloc(sizeof(float) * 2 * (cx->L+1)); cx->ilsh = malloc(sizeof(char) * 2 * (cx->L+1)); cx->cur_bytes += (int64_t) 2 * (cx->L+1) * (sizeof(float) + sizeof(char)); if (cx->cur_bytes > cx->peak_bytes) cx->peak_bytes = cx->cur_bytes; }
      if (cx->ilsc == NULL || cx->ilsh == NULL) cm_Fail("trckpt_tr_optacc_deck OOM v=%d", v);
      JsA = cx->ilsc; LsA = cx->ilsc + (cx->L+1); JshA = cx->ilsh; LshA = cx->ilsh + (cx->L+1);
      for (j = jmin[v]; j <= jmax[v]; j++) {
        jp_v = j - jmin[v];
        vhdn = hd_min(cp9b, v, jp_v); vhdx = hd_max(cp9b, v, jp_v);
        yvalid_ct = 0; yself_idx = -1;
        for (yctr = 0; yctr < cm->cnum[v]; yctr++) {
          yoffset = (yctr + nins_v) % cm->cnum[v];
          y = cm->cfirst[v] + yoffset;
          if (j >= jmin[y] && j <= jmax[y]) {
            if (y == v) yself_idx = yvalid_ct;
            yhdnA[yvalid_ct] = hd_min(cp9b, y, j - jmin[y]); yhdxA[yvalid_ct] = hd_max(cp9b, y, j - jmin[y]); yvalidA[yvalid_ct++] = yoffset;
          }
        }
        have_after = (yself_idx >= 0 && yself_idx < yvalid_ct-1);
        if (do_J_v || do_L_v) {
          if (have_after && do_J_v) for (dp_v = 0; dp_v <= vhdx - vhdn; dp_v++) JsA[dp_v] = -eslINFINITY;
        if (have_after && do_L_v) for (dp_v = 0; dp_v <= vhdx - vhdn; dp_v++) LsA[dp_v] = -eslINFINITY;
          for (yvalid_idx = 0; yvalid_idx < yvalid_ct; yvalid_idx++) {
            if (yvalid_idx == yself_idx) continue;
            yoffset = yvalidA[yvalid_idx]; y = cm->cfirst[v] + yoffset;
            jp_y = j - jmin[y]; do_J_y = Jv[y]; do_L_y = (Lv[y] && fill_L);
            dn = ESL_MAX(vhdn, yhdnA[yvalid_idx] + sd); dx = ESL_MIN(vhdx, yhdxA[yvalid_idx] + sd);
            if (dn > dx) continue;
            dpn = dn - vhdn; dp_y_sd = dn - sd - yhdnA[yvalid_idx];
            ESL_DASSERT1((dn >= vhdn && dx <= vhdx && dn - sd >= yhdnA[yvalid_idx] && dx - sd <= yhdxA[yvalid_idx])); /* the row segment lies in both bands */
            is_after = (yself_idx >= 0 && yvalid_idx > yself_idx);
            if (do_J_v && do_J_y) ilir_rowmax(is_after ? JsA + dpn : Jav[jp_v] + dpn, is_after ? (Jshv ? JshA + dpn : NULL) : (Jshv ? Jshv[jp_v] + dpn : NULL), JOA(y)[jp_y] + dp_y_sd, dx-dn+1, yoffset + TRMODE_J_OFFSET);
            if (do_L_v && do_L_y) ilir_rowmax(is_after ? LsA + dpn : Lav[jp_v] + dpn, is_after ? (Lshv ? LshA + dpn : NULL) : (Lshv ? Lshv[jp_v] + dpn : NULL), LOA(y)[jp_y] + dp_y_sd, dx-dn+1, yoffset + TRMODE_L_OFFSET);
          }
          i = j - vhdn + 1;
          for (d = vhdn, dp_v = 0; d <= vhdx; d++, dp_v++, i--) {
            ip_v = i - imin[v];
            if (do_J_v) {
              if (yself_idx >= 0 && dp_v > 0 && (sc = Jav[jp_v][dp_v-1]) > Jav[jp_v][dp_v]) { Jav[jp_v][dp_v] = sc; if (Jshv) Jshv[jp_v][dp_v] = yvalidA[yself_idx] + TRMODE_J_OFFSET; }
              if (have_after && JsA[dp_v] > Jav[jp_v][dp_v]) { Jav[jp_v][dp_v] = JsA[dp_v]; if (Jshv) Jshv[jp_v][dp_v] = JshA[dp_v]; }
              Jav[jp_v][dp_v] = FLogsum(Jav[jp_v][dp_v], Jl_pp[v][ip_v]);
              Jav[jp_v][dp_v] = ESL_MAX(Jav[jp_v][dp_v], IMPOSSIBLE);
              if ((! cx->have_el) && Jshv && Jshv[jp_v][dp_v] == (char)USED_EL && d > sd) Jav[jp_v][dp_v] = IMPOSSIBLE;
            }
            if (do_L_v) {
              if (yself_idx >= 0 && dp_v > 0 && (sc = Lav[jp_v][dp_v-1]) > Lav[jp_v][dp_v]) { Lav[jp_v][dp_v] = sc; if (Lshv) Lshv[jp_v][dp_v] = yvalidA[yself_idx] + TRMODE_L_OFFSET; }
              if (have_after && LsA[dp_v] > Lav[jp_v][dp_v]) { Lav[jp_v][dp_v] = LsA[dp_v]; if (Lshv) Lshv[jp_v][dp_v] = LshA[dp_v]; }
              if (d >= 2) {
                Lav[jp_v][dp_v] = FLogsum(Lav[jp_v][dp_v], Ll_pp[v][ip_v]);
                if ((! cx->have_el) && Lshv && Lshv[jp_v][dp_v] == (char)USED_EL) Lav[jp_v][dp_v] = IMPOSSIBLE;
              } else {
                Lav[jp_v][dp_v] = Ll_pp[v][ip_v];
                if (Lshv) Lshv[jp_v][dp_v] = USED_TRUNC_END;
              }
              Lav[jp_v][dp_v] = ESL_MAX(Lav[jp_v][dp_v], IMPOSSIBLE);
            }
          }
        }
        if (do_R_v) { /* IL cannot self transit in R mode */
          for (yvalid_idx = 0; yvalid_idx < yvalid_ct; yvalid_idx++) {
            if (yvalid_idx == yself_idx) continue;
            yoffset = yvalidA[yvalid_idx]; y = cm->cfirst[v] + yoffset;
            jp_y = j - jmin[y]; do_J_y = Jv[y]; do_R_y = (Rv[y] && fill_R);
            dn = ESL_MAX(vhdn, yhdnA[yvalid_idx]); dx = ESL_MIN(vhdx, yhdxA[yvalid_idx]);
            if (dn > dx) continue;
            dpn = dn - vhdn; dp_y = dn - yhdnA[yvalid_idx];
            ESL_DASSERT1((dn >= vhdn && dx <= vhdx && dn >= yhdnA[yvalid_idx] && dx <= yhdxA[yvalid_idx])); /* the row segment lies in both bands */
            if (do_J_y) ilir_rowmax(Rav[jp_v] + dpn, Rshv ? Rshv[jp_v] + dpn : NULL, JOA(y)[jp_y] + dp_y, dx-dn+1, yoffset + TRMODE_J_OFFSET);
            if (do_R_y) ilir_rowmax(Rav[jp_v] + dpn, Rshv ? Rshv[jp_v] + dpn : NULL, ROA(y)[jp_y] + dp_y, dx-dn+1, yoffset + TRMODE_R_OFFSET);
          }
          for (dp_v = 0; dp_v <= vhdx - vhdn; dp_v++) Rav[jp_v][dp_v] = ESL_MAX(Rav[jp_v][dp_v], IMPOSSIBLE);
        }
      }
    }
    return;
  }

  if (cm->sttype[v] == IR_st) { /* MR: see above */
    /* IR self transits, but cell (j,d) reads (j-1,d-1), complete before
     * row j: for each j, visit the children y (v included) in the old
     * order with an inner d loop, then the emission and floor (brief
     * 26_0821-240). */
    if (do_J_v || do_L_v || do_R_v) {
      int yhdnA[MAXCONNECT], yhdxA[MAXCONNECT], vhdn, vhdx, dn, dx, dpn;
      for (j = jmin[v]; j <= jmax[v]; j++) {
        jp_v = j - jmin[v]; j_sdr = j - sdr;
        vhdn = hd_min(cp9b, v, jp_v); vhdx = hd_max(cp9b, v, jp_v);
        if (do_J_v || do_R_v) {
          /* J/R yvalid (j_sdr) */
          yvalid_ct = 0;
          for (yctr = 0; yctr < cm->cnum[v]; yctr++) {
            yoffset = (yctr + nins_v) % cm->cnum[v]; y = cm->cfirst[v] + yoffset;
            if ((j_sdr) >= jmin[y] && (j_sdr) <= jmax[y]) { yhdnA[yvalid_ct] = hd_min(cp9b, y, j_sdr - jmin[y]); yhdxA[yvalid_ct] = hd_max(cp9b, y, j_sdr - jmin[y]); yvalidA[yvalid_ct++] = yoffset; }
          }
          for (yvalid_idx = 0; yvalid_idx < yvalid_ct; yvalid_idx++) {
            yoffset = yvalidA[yvalid_idx]; y = cm->cfirst[v] + yoffset;
            int jp_y_sdr = j - jmin[y] - sdr; do_J_y = Jv[y]; do_R_y = (Rv[y] && fill_R);
            dn = ESL_MAX(vhdn, yhdnA[yvalid_idx] + sd); dx = ESL_MIN(vhdx, yhdxA[yvalid_idx] + sd);
            if (dn > dx) continue;
            dpn = dn - vhdn; dp_y_sd = dn - sd - yhdnA[yvalid_idx];
            ESL_DASSERT1((dn >= vhdn && dx <= vhdx && dn - sd >= yhdnA[yvalid_idx] && dx - sd <= yhdxA[yvalid_idx])); /* the row segment lies in both bands */
            if (do_J_v && do_J_y) ilir_rowmax(Jav[jp_v] + dpn, Jshv ? Jshv[jp_v] + dpn : NULL, JOA(y)[jp_y_sdr] + dp_y_sd, dx-dn+1, yoffset + TRMODE_J_OFFSET);
            if (do_R_v && do_R_y) ilir_rowmax(Rav[jp_v] + dpn, Rshv ? Rshv[jp_v] + dpn : NULL, ROA(y)[jp_y_sdr] + dp_y_sd, dx-dn+1, yoffset + TRMODE_R_OFFSET);
          }
          for (d = vhdn, dp_v = 0; d <= vhdx; d++, dp_v++) {
            if (do_J_v) {
              Jav[jp_v][dp_v] = FLogsum(Jav[jp_v][dp_v], Jr_pp[v][jp_v]);
              Jav[jp_v][dp_v] = ESL_MAX(Jav[jp_v][dp_v], IMPOSSIBLE);
              if ((! cx->have_el) && Jshv && Jshv[jp_v][dp_v] == (char)USED_EL && d > sd) Jav[jp_v][dp_v] = IMPOSSIBLE;
            }
            if (do_R_v) {
              if (d >= 2) {
                Rav[jp_v][dp_v] = FLogsum(Rav[jp_v][dp_v], Rr_pp[v][jp_v]);
                if ((! cx->have_el) && Rshv && Rshv[jp_v][dp_v] == (char)USED_EL) Rav[jp_v][dp_v] = IMPOSSIBLE;
              } else {
                Rav[jp_v][dp_v] = Rr_pp[v][jp_v];
                if (Rshv) Rshv[jp_v][dp_v] = USED_TRUNC_END;
              }
              Rav[jp_v][dp_v] = ESL_MAX(Rav[jp_v][dp_v], IMPOSSIBLE);
            }
          }
        }
        if (do_L_v) {
          /* L yvalid (j); IR cannot self transit in L mode */
          yvalid_ct = 0;
          for (yctr = 0; yctr < cm->cnum[v]; yctr++) {
            yoffset = (yctr + nins_v) % cm->cnum[v]; y = cm->cfirst[v] + yoffset;
            if (j >= jmin[y] && j <= jmax[y]) { yhdnA[yvalid_ct] = hd_min(cp9b, y, j - jmin[y]); yhdxA[yvalid_ct] = hd_max(cp9b, y, j - jmin[y]); yvalidA[yvalid_ct++] = yoffset; }
          }
          for (yvalid_idx = 0; yvalid_idx < yvalid_ct; yvalid_idx++) {
            yoffset = yvalidA[yvalid_idx]; y = cm->cfirst[v] + yoffset;
            if (y == v) continue;
            jp_y = j - jmin[y]; do_J_y = Jv[y]; do_L_y = (Lv[y] && fill_L);
            dn = ESL_MAX(vhdn, yhdnA[yvalid_idx]); dx = ESL_MIN(vhdx, yhdxA[yvalid_idx]);
            if (dn > dx) continue;
            dpn = dn - vhdn; dp_y = dn - yhdnA[yvalid_idx];
            ESL_DASSERT1((dn >= vhdn && dx <= vhdx && dn >= yhdnA[yvalid_idx] && dx <= yhdxA[yvalid_idx])); /* the row segment lies in both bands */
            if (do_J_y) ilir_rowmax(Lav[jp_v] + dpn, Lshv ? Lshv[jp_v] + dpn : NULL, JOA(y)[jp_y] + dp_y, dx-dn+1, yoffset + TRMODE_J_OFFSET);
            if (do_L_y) ilir_rowmax(Lav[jp_v] + dpn, Lshv ? Lshv[jp_v] + dpn : NULL, LOA(y)[jp_y] + dp_y, dx-dn+1, yoffset + TRMODE_L_OFFSET);
          }
          for (dp_v = 0; dp_v <= vhdx - vhdn; dp_v++) Lav[jp_v][dp_v] = ESL_MAX(Lav[jp_v][dp_v], IMPOSSIBLE);
        }
      }
    }
    return;
  }

  /* MP (rung-4 R4.3): pair-emitter OptAcc.  Transcribed cell-for-cell from
   * cm_TrOptAccAlignHB's MP_st block (max over children + yshadow record;
   * emission folds the emit_mx posterior -- J: pair, L: left, R: right).
   * sd=2, sdl=1, sdr=1.  B-state OA is handled by pin_tr_optacc_B(), not here. */
  if (cm->sttype[v] == MP_st) {
    int jn, jx, jpn, jpx, dn, dx, dpn, dpx, dp_y_sdl, dp_y_sdr;
    if (do_J_v || do_L_v || do_R_v) {
      for (yctr = 0; yctr < cm->cnum[v]; yctr++) {
        yoffset = (yctr + nins_v) % cm->cnum[v]; y = cm->cfirst[v] + yoffset;
        do_J_y = Jv[y]; do_L_y = (Lv[y] && fill_L); do_R_y = (Rv[y] && fill_R);
        /* J: j-sdr, d-sd; reads J child only */
        if (do_J_v && do_J_y) {
          jn = ESL_MAX(jmin[v], jmin[y]+sdr); jx = ESL_MIN(jmax[v], jmax[y]+sdr);
          jpn = jn-jmin[v]; jpx = jx-jmin[v]; jp_y = jn-jmin[y]-sdr;
          for (jp_v=jpn; jp_v<=jpx; jp_v++, jp_y++) {
            dn = ESL_MAX(hd_min(cp9b, v, jp_v), hd_min(cp9b, y, jp_y)+sd);
            dx = ESL_MIN(hd_max(cp9b, v, jp_v), hd_max(cp9b, y, jp_y)+sd);
            dpn = dn-hd_min(cp9b, v, jp_v); dpx = dx-hd_min(cp9b, v, jp_v); dp_y_sd = dn-hd_min(cp9b, y, jp_y)-sd;
            for (dp_v=dpn; dp_v<=dpx; dp_v++, dp_y_sd++)
              if ((sc=JOA(y)[jp_y][dp_y_sd]) > Jav[jp_v][dp_v]) { Jav[jp_v][dp_v]=sc; if(Jshv) Jshv[jp_v][dp_v]=yoffset+TRMODE_J_OFFSET; }
          }
        }
        /* L: j (no sdr), d-sdl; reads J and L child */
        if (do_L_v && (do_J_y || do_L_y)) {
          jn = ESL_MAX(jmin[v], jmin[y]); jx = ESL_MIN(jmax[v], jmax[y]);
          jpn = jn-jmin[v]; jpx = jx-jmin[v]; jp_y = jn-jmin[y];
          for (jp_v=jpn; jp_v<=jpx; jp_v++, jp_y++) {
            dn = ESL_MAX(hd_min(cp9b, v, jp_v), hd_min(cp9b, y, jp_y)+sdl);
            dx = ESL_MIN(hd_max(cp9b, v, jp_v), hd_max(cp9b, y, jp_y)+sdl);
            dpn = dn-hd_min(cp9b, v, jp_v); dpx = dx-hd_min(cp9b, v, jp_v);
            if (do_J_y) { dp_y_sdl = dn-hd_min(cp9b, y, jp_y)-sdl;
              for (dp_v=dpn; dp_v<=dpx; dp_v++, dp_y_sdl++)
                if ((sc=JOA(y)[jp_y][dp_y_sdl]) > Lav[jp_v][dp_v]) { Lav[jp_v][dp_v]=sc; if(Lshv) Lshv[jp_v][dp_v]=yoffset+TRMODE_J_OFFSET; } }
            if (do_L_y) { dp_y_sdl = dn-hd_min(cp9b, y, jp_y)-sdl;
              for (dp_v=dpn; dp_v<=dpx; dp_v++, dp_y_sdl++)
                if ((sc=LOA(y)[jp_y][dp_y_sdl]) > Lav[jp_v][dp_v]) { Lav[jp_v][dp_v]=sc; if(Lshv) Lshv[jp_v][dp_v]=yoffset+TRMODE_L_OFFSET; } }
          }
        }
        /* R: j-sdr, d-sdr; reads J and R child */
        if (do_R_v && (do_J_y || do_R_y)) {
          jn = ESL_MAX(jmin[v], jmin[y]+sdr); jx = ESL_MIN(jmax[v], jmax[y]+sdr);
          jpn = jn-jmin[v]; jpx = jx-jmin[v]; jp_y = jn-jmin[y]-sdr;
          for (jp_v=jpn; jp_v<=jpx; jp_v++, jp_y++) {
            dn = ESL_MAX(hd_min(cp9b, v, jp_v), hd_min(cp9b, y, jp_y)+sdr);
            dx = ESL_MIN(hd_max(cp9b, v, jp_v), hd_max(cp9b, y, jp_y)+sdr);
            dpn = dn-hd_min(cp9b, v, jp_v); dpx = dx-hd_min(cp9b, v, jp_v);
            if (do_J_y) { dp_y_sdr = dn-hd_min(cp9b, y, jp_y)-sdr;
              for (dp_v=dpn; dp_v<=dpx; dp_v++, dp_y_sdr++)
                if ((sc=JOA(y)[jp_y][dp_y_sdr]) > Rav[jp_v][dp_v]) { Rav[jp_v][dp_v]=sc; if(Rshv) Rshv[jp_v][dp_v]=yoffset+TRMODE_J_OFFSET; } }
            if (do_R_y) { dp_y_sdr = dn-hd_min(cp9b, y, jp_y)-sdr;
              for (dp_v=dpn; dp_v<=dpx; dp_v++, dp_y_sdr++)
                if ((sc=ROA(y)[jp_y][dp_y_sdr]) > Rav[jp_v][dp_v]) { Rav[jp_v][dp_v]=sc; if(Rshv) Rshv[jp_v][dp_v]=yoffset+TRMODE_R_OFFSET; } }
          }
        }
      }
    }
    /* emission posterior + d<2 marginal/truncation-end handling */
    if (do_J_v) for (j=jmin[v]; j<=jmax[v]; j++) { jp_v=j-jmin[v]; i=j-hd_min(cp9b, v, jp_v)+1; ip_v=i-imin[v];
      for (d=hd_min(cp9b, v, jp_v), dp_v=0; d<=hd_max(cp9b, v, jp_v); d++, dp_v++, ip_v--) {
        if (d>=2) Jav[jp_v][dp_v] = FLogsum(Jav[jp_v][dp_v], FLogsum(Jl_pp[v][ip_v], Jr_pp[v][jp_v]));
        else      Jav[jp_v][dp_v] = IMPOSSIBLE; } }
    if (do_L_v) for (j=jmin[v]; j<=jmax[v]; j++) { jp_v=j-jmin[v]; i=j-hd_min(cp9b, v, jp_v)+1; ip_v=i-imin[v];
      for (d=hd_min(cp9b, v, jp_v), dp_v=0; d<=hd_max(cp9b, v, jp_v); d++, dp_v++, ip_v--) {
        if (d>=2) Lav[jp_v][dp_v] = FLogsum(Lav[jp_v][dp_v], Ll_pp[v][ip_v]);
        else { Lav[jp_v][dp_v] = Ll_pp[v][ip_v]; if (Lshv) Lshv[jp_v][dp_v]=USED_TRUNC_END; } } }
    if (do_R_v) for (j=jmin[v]; j<=jmax[v]; j++) { jp_v=j-jmin[v];
      for (d=hd_min(cp9b, v, jp_v), dp_v=0; d<=hd_max(cp9b, v, jp_v); d++, dp_v++) {
        if (d>=2) Rav[jp_v][dp_v] = FLogsum(Rav[jp_v][dp_v], Rr_pp[v][jp_v]);
        else { Rav[jp_v][dp_v] = Rr_pp[v][jp_v]; if (Rshv) Rshv[jp_v][dp_v]=USED_TRUNC_END; } } }
    /* ensure >= IMPOSSIBLE + (have_el FALSE in -g) USED_EL disallow */
    if (do_J_v) for (j=jmin[v];j<=jmax[v];j++){ jp_v=j-jmin[v]; d=hd_min(cp9b, v, jp_v);
      for(dp_v=0;dp_v<=hd_max(cp9b, v, jp_v)-hd_min(cp9b, v, jp_v);dp_v++,d++){ Jav[jp_v][dp_v]=ESL_MAX(Jav[jp_v][dp_v],IMPOSSIBLE);
        if((! cx->have_el) && Jshv && Jshv[jp_v][dp_v]==(char)USED_EL && d>sd)  Jav[jp_v][dp_v]=IMPOSSIBLE; } }
    if (do_L_v) for (j=jmin[v];j<=jmax[v];j++){ jp_v=j-jmin[v]; d=hd_min(cp9b, v, jp_v);
      for(dp_v=0;dp_v<=hd_max(cp9b, v, jp_v)-hd_min(cp9b, v, jp_v);dp_v++,d++){ Lav[jp_v][dp_v]=ESL_MAX(Lav[jp_v][dp_v],IMPOSSIBLE);
        if((! cx->have_el) && Lshv && Lshv[jp_v][dp_v]==(char)USED_EL && d>sdl) Lav[jp_v][dp_v]=IMPOSSIBLE; } }
    if (do_R_v) for (j=jmin[v];j<=jmax[v];j++){ jp_v=j-jmin[v]; d=hd_min(cp9b, v, jp_v);
      for(dp_v=0;dp_v<=hd_max(cp9b, v, jp_v)-hd_min(cp9b, v, jp_v);dp_v++,d++){ Rav[jp_v][dp_v]=ESL_MAX(Rav[jp_v][dp_v],IMPOSSIBLE);
        if((! cx->have_el) && Rshv && Rshv[jp_v][dp_v]==(char)USED_EL && d>sdr) Rav[jp_v][dp_v]=IMPOSSIBLE; } }
    return;
  }

  if (cm->sttype[v] == B_st) return; /* rung-4: B handled by pin_tr_optacc_B(), not here */

  /* D, S */
  {
    int jn, jx, jpn, jpx, dn, dx, dpn, dpx;
    if (do_J_v || do_L_v || do_R_v) {
      for (yctr = 0; yctr < cm->cnum[v]; yctr++) {
        yoffset = (yctr + nins_v) % cm->cnum[v]; y = cm->cfirst[v] + yoffset;
        do_J_y = Jv[y]; do_L_y = (Lv[y] && fill_L); do_R_y = (Rv[y] && fill_R);
        if (do_J_v && do_J_y) {
          jn = ESL_MAX(jmin[v], jmin[y]); jx = ESL_MIN(jmax[v], jmax[y]);
          jpn = jn - jmin[v]; jpx = jx - jmin[v]; jp_y = jn - jmin[y];
          for (jp_v = jpn; jp_v <= jpx; jp_v++, jp_y++) {
            dn = ESL_MAX(hd_min(cp9b, v, jp_v), hd_min(cp9b, y, jp_y)); dx = ESL_MIN(hd_max(cp9b, v, jp_v), hd_max(cp9b, y, jp_y));
            dpn = dn - hd_min(cp9b, v, jp_v); dpx = dx - hd_min(cp9b, v, jp_v); dp_y = dn - hd_min(cp9b, y, jp_y);
            for (dp_v = dpn; dp_v <= dpx; dp_v++, dp_y++) {
              if ((sc = JOA(y)[jp_y][dp_y]) > Jav[jp_v][dp_v]) { Jav[jp_v][dp_v]=sc; if(Jshv) Jshv[jp_v][dp_v]=yoffset+TRMODE_J_OFFSET; }
            }
          }
        }
        if (do_L_v && do_L_y) {
          jn = ESL_MAX(jmin[v], jmin[y]); jx = ESL_MIN(jmax[v], jmax[y]);
          jpn = jn - jmin[v]; jpx = jx - jmin[v]; jp_y = jn - jmin[y];
          for (jp_v = jpn; jp_v <= jpx; jp_v++, jp_y++) {
            dn = ESL_MAX(hd_min(cp9b, v, jp_v), hd_min(cp9b, y, jp_y)); dx = ESL_MIN(hd_max(cp9b, v, jp_v), hd_max(cp9b, y, jp_y));
            dpn = dn - hd_min(cp9b, v, jp_v); dpx = dx - hd_min(cp9b, v, jp_v); dp_y = dn - hd_min(cp9b, y, jp_y);
            for (dp_v = dpn; dp_v <= dpx; dp_v++, dp_y++) {
              if ((sc = LOA(y)[jp_y][dp_y]) > Lav[jp_v][dp_v]) { Lav[jp_v][dp_v]=sc; if(Lshv) Lshv[jp_v][dp_v]=yoffset+TRMODE_L_OFFSET; }
            }
          }
        }
        if (do_L_v) {
          for (jp_v = 0; jp_v <= (jmax[v]-jmin[v]); jp_v++) {
            if (hd_min(cp9b, v, jp_v) == 0) { Lav[jp_v][0] = IMPOSSIBLE; if (cm->sttype[v]==S_st && Lshv) Lshv[jp_v][0] = USED_TRUNC_END; }
          }
        }
        if (do_R_v && do_R_y) {
          jn = ESL_MAX(jmin[v], jmin[y]); jx = ESL_MIN(jmax[v], jmax[y]);
          jpn = jn - jmin[v]; jpx = jx - jmin[v]; jp_y = jn - jmin[y];
          for (jp_v = jpn; jp_v <= jpx; jp_v++, jp_y++) {
            dn = ESL_MAX(hd_min(cp9b, v, jp_v), hd_min(cp9b, y, jp_y)); dx = ESL_MIN(hd_max(cp9b, v, jp_v), hd_max(cp9b, y, jp_y));
            dpn = dn - hd_min(cp9b, v, jp_v); dpx = dx - hd_min(cp9b, v, jp_v); dp_y = dn - hd_min(cp9b, y, jp_y);
            for (dp_v = dpn; dp_v <= dpx; dp_v++, dp_y++) {
              if ((sc = ROA(y)[jp_y][dp_y]) > Rav[jp_v][dp_v]) { Rav[jp_v][dp_v]=sc; if(Rshv) Rshv[jp_v][dp_v]=yoffset+TRMODE_R_OFFSET; }
            }
          }
        }
        if (do_R_v) {
          for (jp_v = 0; jp_v <= (jmax[v]-jmin[v]); jp_v++) {
            if (hd_min(cp9b, v, jp_v) == 0) { Rav[jp_v][0] = IMPOSSIBLE; if (cm->sttype[v]==S_st && Rshv) Rshv[jp_v][0] = USED_TRUNC_END; }
          }
        }
      }
    }
  }
#undef JOA
#undef LOA
#undef ROA
}

/* rung-4 (R4.3): pinned OptAcc B-state v.  The OA analogue of pin_tr_inside_B:
 * the trunc-D&C parse fixes (kind,k*,bmode,lmode,rmode); the over-k max collapses
 * to ONE k, in ONE plane (bmode), reading the left child y in plane <lmode> and
 * the right child z in plane <rmode>.  OptAcc accumulates posterior MASS, so the
 * combine is FLogsum (sum of the two subtree OA values), not a +tsc product:
 *
 *   INTERIOR :  OA_bmode_v[j][d] = max(., FLogsum(OA_lmode_y[j-k*][d-k*], OA_rmode_z[j][k*]))
 *               guarded by NOT_IMPOSSIBLE on both subtrees (mirrors the oracle's
 *               i15 length-0 validity guard; for INTERIOR 0<k*<d so the
 *               d==k/k==0 escapes never apply, leaving the both-NOT_IMPOSSIBLE form)
 *   LEFT_FULL :  OA_bmode_v[j][d] = max(., OA_lmode_y[j][d])  (right empty, k=0)
 *   RIGHT_FULL:  OA_bmode_v[j][d] = max(., OA_rmode_z[j][d])  (left  empty, k=d)
 *
 * NO kshadow / yshadow is written: the pinned-tree traceback splits at kpin[v]
 * and reads child modes from blmode/brmode (pin-B obviates the OA-voutside, 030).
 * sqrt(M): child roots may live in the retained store (Jck/...) -- fall back per
 * child, exactly as pin_tr_inside_B.  Unreached B (kind==0) keeps planes IMPOSSIBLE. */
static void
pin_tr_optacc_B(TR_CKPT_CTX *cx, int v,
                float ***Jd, float ***Ld, float ***Rd, float ***Td,
                float ***Jck, float ***Lck, float ***Rck, float ***Tck)
{
  CM_t *cm = cx->cm;
  int   *jmin = cx->jmin, *jmax = cx->jmax;
  CP9Bands_t *cp9b = cx->cm->cp9b;
  int    y = cm->cfirst[v];   /* BEGL_S, left  subtree */
  int    z = cm->cnum[v];     /* BEGR_S, right subtree */
  int    do_J_v = cx->Jv[v], do_L_v = (cx->Lv[v] && cx->fill_L);
  int    do_R_v = (cx->Rv[v] && cx->fill_R), do_T_v = (cx->Tv[v] && cx->fill_T);
  int    kind = cx->bkind ? cx->bkind[v] : 0;
  int    j, d, k, jp_v, jp_y, jp_z, dp_v, dp_y, kp_z;
  float  sc;

  if (do_J_v) trckpt_deck_init_impossible(cx, v, Jd[v]);
  if (do_L_v) trckpt_deck_init_impossible(cx, v, Ld[v]);
  if (do_R_v) trckpt_deck_init_impossible(cx, v, Rd[v]);
  if (do_T_v && Td) trckpt_deck_init_impossible(cx, v, Td[v]);

  if (kind == 0) {
    /* brief-26_0610-074: OA-side analogue of pin_tr_inside_B's kind==0
     * J-plane forced-split exception (see that function's comment for the
     * full argument: J-plane has no LEFT_FULL/RIGHT_FULL alternate, so an
     * unpinned B's J-plane split is either forced-unique or genuinely
     * unreachable by any legal traceback -- never an untracked ambiguous
     * choice).  OA form mirrors rung-3's (065) ckpt_optacc_deck B_st fix:
     * FLogsum the two subtree OA values, guarded by NOT_IMPOSSIBLE with the
     * d==k / k==0 zero-length escapes (both can apply at once when d==0). */
    if (do_J_v) {
      float **Jyy = (Jd[y] != NULL) ? Jd[y] : (Jck ? Jck[y] : NULL);
      float **Jzz = (Jd[z] != NULL) ? Jd[z] : (Jck ? Jck[z] : NULL);
      if (Jyy != NULL && Jzz != NULL) {
        float **Jbv = Jd[v];
        int jn = ESL_MAX(jmin[v], jmin[z]);
        int jx = ESL_MIN(jmax[v], jmax[z]);
        for (j = jn; j <= jx; j++) {
          jp_v = j - jmin[v]; jp_y = j - jmin[y]; jp_z = j - jmin[z];
          int kn = ESL_MAX(ESL_MAX(j - jmax[y], hd_min(cp9b, z, jp_z)), 0);
          int kx = ESL_MIN(jp_y, hd_max(cp9b, z, jp_z));
          for (d = hd_min(cp9b, v, jp_v); d <= hd_max(cp9b, v, jp_v); d++) {
            dp_v = d - hd_min(cp9b, v, jp_v);
            int kk, uniq_k = -1, n_valid = 0;
            for (kk = kn; kk <= kx; kk++) {
              if (kk > d) continue;
              if ((kk >= d - hd_max(cp9b, y, jp_y-kk)) && (kk <= d - hd_min(cp9b, y, jp_y-kk))) {
                n_valid++; uniq_k = kk;
                if (n_valid > 1) break;
              }
            }
            if (n_valid != 1) continue;
            k = uniq_k;
            kp_z = k - hd_min(cp9b, z, jp_z);
            dp_y = d - hd_min(cp9b, y, jp_y-k);
            if ((sc = FLogsum(Jyy[jp_y-k][dp_y-k], Jzz[jp_z][kp_z])) > Jbv[jp_v][dp_v]) {
              if (((d == k) || NOT_IMPOSSIBLE(Jyy[jp_y-k][dp_y-k])) &&
                  ((k == 0) || NOT_IMPOSSIBLE(Jzz[jp_z][kp_z]))) {
                Jbv[jp_v][dp_v] = sc;
              }
            }
          }
        }
      }
    }
    return;
  }

  {
    char  bmode = cx->bbmode[v], lmode = cx->blmode[v], rmode = cx->brmode[v];
    int   kstar = cx->kpin[v];
    float ***Pb = trckpt_mode_decks(bmode, Jd, Ld, Rd, Td);
    float ***Py = trckpt_mode_decks(lmode, Jd, Ld, Rd, Td);
    float ***Pz = trckpt_mode_decks(rmode, Jd, Ld, Rd, Td);
    float ***Pyck = trckpt_mode_decks(lmode, Jck, Lck, Rck, Tck);
    float ***Pzck = trckpt_mode_decks(rmode, Jck, Lck, Rck, Tck);
    if (Pb == NULL || Py == NULL) return;
    float **Pbv = Pb[v];
    float **Pyy = (Py[y] != NULL) ? Py[y] : (Pyck ? Pyck[y] : NULL);
    float **Pzz = (Pz != NULL && Pz[z] != NULL) ? Pz[z] : (Pzck ? Pzck[z] : NULL);

    if (kind == 1) {  /* INTERIOR */
      int jn = ESL_MAX(jmin[v], jmin[z]);
      int jx = ESL_MIN(jmax[v], jmax[z]);
      for (j = jn; j <= jx; j++) {
        jp_v = j - jmin[v]; jp_y = j - jmin[y]; jp_z = j - jmin[z];
        int kn = ESL_MAX(ESL_MAX(j - jmax[y], hd_min(cp9b, z, jp_z)), 0);
        int kx = ESL_MIN(jp_y, hd_max(cp9b, z, jp_z));
        if (kstar < kn || kstar > kx) continue;
        k = kstar;
        for (d = hd_min(cp9b, v, jp_v); d <= hd_max(cp9b, v, jp_v); d++) {
          dp_v = d - hd_min(cp9b, v, jp_v);
          if (k > d) continue;
          if ((k >= d - hd_max(cp9b, y, jp_y-k)) && (k <= d - hd_min(cp9b, y, jp_y-k))) {
            kp_z = k - hd_min(cp9b, z, jp_z);
            dp_y = d - hd_min(cp9b, y, jp_y-k);
            if (NOT_IMPOSSIBLE(Pyy[jp_y-k][dp_y-k]) && NOT_IMPOSSIBLE(Pzz[jp_z][kp_z])) {
              sc = FLogsum(Pyy[jp_y-k][dp_y-k], Pzz[jp_z][kp_z]);
              if (sc > Pbv[jp_v][dp_v]) Pbv[jp_v][dp_v] = sc;
            }
          }
        }
      }
    }
    else if (kind == 2) {  /* LEFT_FULL: right child empty */
      int jn = ESL_MAX(jmin[v], jmin[y]);
      int jx = ESL_MIN(jmax[v], jmax[y]);
      for (j = jn; j <= jx; j++) {
        jp_v = j - jmin[v]; jp_y = j - jmin[y];
        int dn = ESL_MAX(hd_min(cp9b, v, jp_v), hd_min(cp9b, y, jp_y));
        int dx = ESL_MIN(hd_max(cp9b, v, jp_v), hd_max(cp9b, y, jp_y));
        for (d = dn; d <= dx; d++) {
          dp_v = d - hd_min(cp9b, v, jp_v); dp_y = d - hd_min(cp9b, y, jp_y);
          if ((sc = Pyy[jp_y][dp_y]) > Pbv[jp_v][dp_v]) Pbv[jp_v][dp_v] = sc;
        }
      }
    }
    else if (kind == 3) {  /* RIGHT_FULL: left child empty */
      int jn = ESL_MAX(jmin[v], jmin[z]);
      int jx = ESL_MIN(jmax[v], jmax[z]);
      for (j = jn; j <= jx; j++) {
        jp_v = j - jmin[v]; jp_z = j - jmin[z];
        int dn = ESL_MAX(hd_min(cp9b, v, jp_v), hd_min(cp9b, z, jp_z));
        int dx = ESL_MIN(hd_max(cp9b, v, jp_v), hd_max(cp9b, z, jp_z));
        for (d = dn; d <= dx; d++) {
          dp_v = d - hd_min(cp9b, v, jp_v); int dp_z = d - hd_min(cp9b, z, jp_z);
          if ((sc = Pzz[jp_z][dp_z]) > Pbv[jp_v][dp_v]) Pbv[jp_v][dp_v] = sc;
        }
      }
    }
  }
}

/* Function: cm_CheckptTrAlignHB_Qualifies()
 * Purpose:  Return TRUE iff <cm> is a pure left-emitting MATL chain
 *           (0 B_st, no MP/MR, only S/IL/IR/ML/D/E).  These are the
 *           conditions (bps=0) under which the checkpointed truncated engines
 *           (cm_CheckptTrAlignHB) reproduce the stock cm_TrAlignHB OptAcc
 *           path byte-for-byte: marginal modes are J/L/R only (T is written
 *           only at B states; bps=0 has none).  Local begins/ends are
 *           supported (R-L.3), inherited for free by delegating to the
 *           non-truncated gate cm_CheckptAlignHB_Qualifies(); the caller
 *           (DispatchSqAlignment) falls back to the stock path when FALSE.
 */
int
cm_CheckptTrAlignHB_Qualifies(CM_t *cm)
{
  return cm_CheckptAlignHB_Qualifies(cm);
}

/* Function: cm_CheckptTrOptAccAlignHB_Qualifies()
 * Purpose:  Return TRUE iff <cm> has >= 1 BIFURCATION (B_st) and its state set
 *           is the supported rung-4 surface (S/IL/IR/ML/MR/MP/D/E/B). These
 *           are the conditions under which the rung-4 TRUNCATED pipeline
 *           (cm_CheckptTrCYKAlignHB pass 1 + cm_CheckptTrPostAlignHB +
 *           cm_CheckptTrOptAccAlignHB + the pinned-tree traceback) reproduces
 *           the stock cm_TrAlignHB OptAcc path's alignment (modulo the
 *           brief-26_0610-032 accuracy-neutral pin-B flips) across marginal
 *           modes J/L/R/T, with a sqrt(M) per-mode working set. Local begins/
 *           ends are supported (R-L.5a/5b: the rung-4 engine consumes
 *           CMH_LOCAL_BEGIN/CMH_LOCAL_END), so this gate does NOT reject
 *           local CMs. bps=0 CMs return FALSE here (they use the fused
 *           cm_CheckptTrAlignHB instead).
 *
 *           Brief 26_0610-080 correction: originally required only >= 1 of
 *           B/MP/MR (any base pair), not specifically a bifurcation. That
 *           admitted CMs with bps>0 but bifs=0 (single-hairpin/multi-helix
 *           structures with no branch point in the guide tree, e.g. rmark4's
 *           mir-122: bps=18, bifs=0) into do_trckpt_r4 -- which then hard-fails
 *           in cm_CheckptTrCYKAlignHB()'s own precondition check ("CM has no
 *           bifurcations (bps=0); use cm_CheckptTrAlignHB instead", a check
 *           that counts B_st specifically). The pre-080 ncand-loop dispatch
 *           tolerated this (TrCYKDivideAndConquerHB degrades gracefully to a
 *           bifurcation-free base case), but cm_CheckptTrCYKAlignHB's
 *           chain-root checkpointing scheme is architecturally built around
 *           bifurcation boundaries and was only ever validated (078/079) on
 *           CMs with >= 1 real bifurcation (5S_rRNA bifs=1, tRNA bifs=2, LSU
 *           bifs=71) -- never on a bifs=0-but-bps>0 shape. Tightening the gate
 *           to bifs>=1 routes that shape to the always-correct stock
 *           cm_TrAlignHB fallback instead (full-cube memory, no checkpointed
 *           saving for this shape, but correct) -- found via an 84-family
 *           rmark4 sample re-run (18/85 families hit this), not a hypothetical.
 *
 *           Deliberately SEPARATE from (and NOT delegating to)
 *           cm_CheckptTrAlignHB_Qualifies(), which delegates to the bps=0
 *           cm_CheckptAlignHB_Qualifies(). Relaxing that base gate to admit
 *           B/MP/MR would mis-route truncated bps>0 --ckpt into the bps=0
 *           truncated engine; the separate gate routes bifurcated truncated
 *           --ckpt to the rung-4 engine while leaving the bps=0 and
 *           non-truncated gates untouched. */
int
cm_CheckptTrOptAccAlignHB_Qualifies(CM_t *cm)
{
  int v, has_bif = FALSE;
  for (v = 0; v < cm->M; v++) {
    int st = cm->sttype[v];
    if (st == B_st) has_bif = TRUE;
    if (! (st==S_st || st==IL_st || st==IR_st || st==ML_st || st==MR_st ||
           st==MP_st || st==D_st || st==E_st || st==B_st)) return FALSE;
  }
  return has_bif;
}

/* Function: cm_CheckptTrAlignHB()
 * Incept:   Brief 26_0610-029 (library port of driver 027 ckpttr_drv.c)
 *
 * Purpose:  Checkpointed (sqrt(M)-memory) HMM-banded optimal-accuracy
 *           TRUNCATED alignment for a global, pure-MATL-chain (bps=0) CM.
 *           Drop-in replacement for the do_optacc=TRUE path of
 *           cm_TrAlignHB(), producing byte-identical Inside score, resolved
 *           marginal mode, per-residue PPs, parsetree and avg PP, but with a
 *           sqrt(M) per-mode CM-DP working set instead of full HMM-banded
 *           J/L/R cubes.
 *
 *           Pipeline (each step byte-exact vs its stock counterpart):
 *             A : checkpointed truncated Inside (J/L/R) -> resolve winning
 *                 mode = argmax{J,L,R}alpha[0][L][L], sqrt(M) per-mode seeds
 *             B : checkpointed truncated Outside (resolved mode + J) + fused
 *                 posterior -> emit_mx Jl/Ll/Jr/Rr decks
 *             OA: checkpointed truncated OptAcc max-DP -> sqrt(M) OA seeds
 *             TB: checkpointed mode-aware OptAcc traceback -> parsetree
 *           Then cm_TrPostCodeHB() reads emit_mx for the PP string / avg PP.
 *
 *           cm->cp9b must already hold valid truncated bands for <dsq>,<L>
 *           (the caller, DispatchSqAlignment, derives them).  Engagement
 *           must be gated by cm_CheckptTrAlignHB_Qualifies(); behavior is
 *           undefined otherwise.  T mode must be inactive (asserted).
 *
 *           Does NOT touch cm->trhb_mx / trhb_omx / trhb_shmx.  Grows + fills
 *           the passed <emit_mx> (the deliverable).
 *
 * Args:     cm          - the covariance model (pure MATL chain, global)
 *           errbuf      - for error messages
 *           dsq         - digitized sequence 1..L
 *           L           - length of dsq
 *           size_limit  - max Mb for emit_mx (passed to cm_tr_hb_emit_mx_GrowTo)
 *           preset_mode - pre-determined mode, or TRMODE_UNKNOWN to resolve
 *           pass_idx    - pipeline pass index (selects truncation penalty)
 *           emit_mx     - truncated emit matrix, grown + filled here
 *           ret_ppstr   - RETURN: PP code string (NULL if not wanted)
 *           ret_tr      - RETURN: parsetree (NULL if not wanted)
 *           ret_mode    - RETURN: resolved alignment mode (NULL if not wanted)
 *           ret_avgpp   - RETURN: avg PP of emitted residues
 *           ret_sc      - RETURN: alignment score in bits (Inside score Z)
 *
 * Returns:  <eslOK> on success.
 * Throws:   <eslEINCOMPAT> on contract violation; <eslERANGE> if emit_mx
 *           exceeds size_limit.
 */
int
cm_CheckptTrAlignHB(CM_t *cm, char *errbuf, ESL_DSQ *dsq, int L, float size_limit,
                    char preset_mode, int pass_idx, CM_TR_HB_EMIT_MX *emit_mx,
                    char **ret_ppstr, Parsetree_t **ret_tr, char *ret_mode,
                    float *ret_avgpp, float *ret_sc)
{
  int      status;
  TR_CKPT_CTX cx;
  int      M = cm->M;
  int      v, k;
  int      pty_idx;
  float    Z_ckpt = 0.;
  float    sc_ckpt = 0.;          /* reported score: Z_ckpt, or for a chosen J mode the J sum with the full-length bonus */
  float    fl_bonus = cm_tr_FullLengthBonus(cm, preset_mode); /* full-length bonus in the mode choice (0. if mode is preset) */
  float    Jfl = IMPOSSIBLE, Jo = IMPOSSIBLE; /* J root sums over full-length entries / all other J entries (only if fl_bonus != 0.) */
  char     mode_ckpt = TRMODE_UNKNOWN;
  Parsetree_t *tr = NULL;
  char    *ppstr = NULL;
  float    avgpp = 0.;
  float ***JA = NULL, ***LA = NULL, ***RA = NULL;
  float ***Jba = NULL, ***Lba = NULL, ***Rba = NULL;
  float ***Jbb = NULL, ***Lbb = NULL, ***Rbb = NULL;
  float ***JAoa = NULL, ***LAoa = NULL, ***RAoa = NULL;
  float ***tJa = NULL, ***tLa = NULL, ***tRa = NULL;
  char  ***tJs = NULL, ***tLs = NULL, ***tRs = NULL;

  /* contract: optacc requires emit_mx + truncation penalties */
  if (emit_mx == NULL) ESL_FAIL(eslEINCOMPAT, errbuf, "cm_CheckptTrAlignHB(): emit_mx is NULL");
  if (cm->trp == NULL) ESL_FAIL(eslEINCOMPAT, errbuf, "cm_CheckptTrAlignHB(): cm->trp (truncation penalties) is NULL");
  if ((pty_idx = cm_tr_penalties_IdxForPass(pass_idx)) == -1) ESL_FAIL(eslEINCOMPAT, errbuf, "cm_CheckptTrAlignHB(): bad pass_idx %d", pass_idx);

  /* per-call context from cm->cp9b bands */
  cx.cm    = cm;
  cx.dsq   = dsq;
  cx.L     = L;
  cx.M     = M;
  cx.jmin  = cm->cp9b->jmin;  cx.jmax  = cm->cp9b->jmax;
  cx.imin  = cm->cp9b->imin;  cx.imax  = cm->cp9b->imax;
  cx.hdmin = cm->cp9b->hdmin; cx.hdmax = cm->cp9b->hdmax;
  CP9Bands_t *cp9b = cm->cp9b;
  cx.Jv    = cm->cp9b->Jvalid; cx.Lv = cm->cp9b->Lvalid; cx.Rv = cm->cp9b->Rvalid;
  /* R-L.3 STEP 0: the truncated-begin SCAN (trckpt_tr_root_contrib / the
   * Outside seed in trckpt_tr_outside_deck / the OA root-scan below, ALL of
   * which read cx.g_pty) is already present and unconditionally exercised
   * (truncation requires a "truncated begin" out of ROOT_S even in global
   * mode) -- the ONLY thing local mode changes is WHICH penalty table is
   * read, mirroring the stock oracle's ternary verbatim (e.g. cm_TrInside
   * AlignHB, cm_dpalign_trunc.c:7040 pre-edit / cm_TrOutsideAlignHB:10881).
   * Since cx.g_pty is a single per-call scalar read by all 3 passes within
   * THIS function's own cx instance, one conditional assignment here is the
   * entire begin-table-selection fix; no other CMH_LOCAL_BEGIN-gated logic
   * exists elsewhere in this file (verified: every CMH_LOCAL_BEGIN hit in
   * cm_dpalign_trunc.c is this same ternary, at :234,541,4612,5673,6175,
   * 7040,9060,9596,10398,10881 -- no other behavior is gated on it). */
  cx.g_pty = (cm->flags & CMH_LOCAL_BEGIN) ? cm->trp->l_ptyAA[pty_idx] : cm->trp->g_ptyAA[pty_idx];
  cx.preset_mode = TRMODE_UNKNOWN;
  cx.fill_L = TRUE; cx.fill_R = TRUE;   /* Inside fills all valid modes */
  cx.Jl_pp = cx.Ll_pp = cx.Jr_pp = cx.Rr_pp = NULL;
  cx.cur_bytes = cx.peak_bytes = 0;
  cx.deck_nc = NULL; cx.deck_njr = NULL; cx.ilsc = NULL; cx.ilsh = NULL; cx.ioterm = NULL; cx.ioptr = NULL; cx.ioint = NULL; cx.io_vhdn = NULL; cx.io_vhdx = NULL; cx.io_bytes = 0;
  /* R-L.3 EL: have_el/el_selfsc are cheap scalars; the data-dependent EL
   * decks/dmax arrays are allocated lazily in Step B/OA below (need L, M). */
  cx.have_el   = (cm->flags & CMH_LOCAL_END) ? TRUE : FALSE;
  cx.el_selfsc = cm->el_selfsc;
  cx.el_esc = NULL; cx.el_endsc = IMPOSSIBLE;
  cx.Jeldmax = cx.Leldmax = cx.Reldmax = NULL;
  cx.Jelbeta = cx.Lelbeta = cx.Relbeta = NULL;
  cx.Jelalpha = cx.Lelalpha = cx.Relalpha = NULL;

  /* T must be provably inactive at bps=0 (gate guarantees; assert here) */
  for (v = 0; v <= M; v++) {
    if (cm->cp9b->Tvalid[v]) ESL_FAIL(eslEINCOMPAT, errbuf, "cm_CheckptTrAlignHB(): Tvalid set at v=%d (expected 0 at bps=0)", v);
  }

  /* ROOT_S band sanity */
  if (cx.jmin[0] > L || cx.jmax[0] < L) ESL_FAIL(eslEINCOMPAT, errbuf, "cm_CheckptTrAlignHB(): L (%d) outside ROOT_S j band [%d..%d]", L, cx.jmin[0], cx.jmax[0]);
  int jp_0 = L - cx.jmin[0];
  if (hd_min(cp9b, 0, jp_0) > L || hd_max(cp9b, 0, jp_0) < L) ESL_FAIL(eslEINCOMPAT, errbuf, "cm_CheckptTrAlignHB(): L (%d) outside ROOT_S d band [%d..%d]", L, hd_min(cp9b, 0, jp_0), hd_max(cp9b, 0, jp_0));

  /* deck geometry + child/parent reach */
  ESL_ALLOC(cx.deck_nc,  sizeof(int64_t) * M);
  ESL_ALLOC(cx.deck_njr, sizeof(int)     * M);
  int Delta = 0, Delta_p = 0;
  for (v = 0; v < M; v++) {
    int njr = cx.jmax[v] - cx.jmin[v] + 1; if (njr < 0) njr = 0;
    cx.deck_njr[v] = njr;
    int64_t nc = 0; int jp;
    for (jp = 0; jp < njr; jp++) { int w = hd_max(cp9b, v, jp)-hd_min(cp9b, v, jp)+1; if (w>0) nc += w; }
    cx.deck_nc[v] = nc;
    if (cm->sttype[v] != E_st) {
      int ymax = cm->cfirst[v] + cm->cnum[v] - 1;
      if (ymax - v > Delta) Delta = ymax - v;
    }
    if (cm->pnum[v] > 0) {
      int ymin_par = cm->plast[v] - cm->pnum[v] + 1;
      if (v - ymin_par > Delta_p) Delta_p = v - ymin_par;
    }
  }
  int B = (int) (sqrt((double)M) + 0.5); if (B < 1) B = 1;

  /* R-L.3 EL: J-mode DZero (d==0 shadow init) all-deletes-to-E vs EL compare,
   * mirrors cm_InitializeOptAccShadowDZeroHB (the SAME function stock's J-mode
   * DZero init calls; L/R modes use USED_TRUNC_END at their own d<2 boundary,
   * no EL-vs-delete comparison needed there). */
  if (cx.have_el) {
    ESL_ALLOC(cx.el_esc, sizeof(float) * M);
    trckpt_el_compute_esc(&cx);
  }

  /* ============================================================= */
  /* STEP A: checkpointed truncated Inside (3-mode) -> resolve mode */
  /* ============================================================= */
  ESL_ALLOC(JA, sizeof(float**) * M); ESL_ALLOC(LA, sizeof(float**) * M); ESL_ALLOC(RA, sizeof(float**) * M);
  for (v = 0; v < M; v++) { JA[v] = LA[v] = RA[v] = NULL; }
  float J0 = IMPOSSIBLE, L0 = IMPOSSIBLE, R0 = IMPOSSIBLE;
  for (v = M-1; v >= 1; v--) {
    if (cx.Jv[v])               JA[v] = trckpt_deck_alloc(&cx, v);
    if (cx.Lv[v] && cx.fill_L)  LA[v] = trckpt_deck_alloc(&cx, v);
    if (cx.Rv[v] && cx.fill_R)  RA[v] = trckpt_deck_alloc(&cx, v);
    trckpt_tr_inside_deck(&cx, v, JA, LA, RA, NULL, NULL, NULL);
    trckpt_tr_root_contrib(&cx, v, JA[v], LA[v], RA[v], &J0, &L0, &R0);
    if (fl_bonus != 0.) { /* split the J root sum for the mode choice below; L/R contributions discarded */
      float dL = IMPOSSIBLE, dR = IMPOSSIBLE;
      trckpt_tr_root_contrib(&cx, v, JA[v], LA[v], RA[v], cm_tr_IsFullLengthEntry(cm, v) ? &Jfl : &Jo, &dL, &dR);
    }
    int y = v + Delta;
    if (y < M) {
      int keep = ((y % B) < Delta);
      if (!keep) {
        if (JA[y]) { trckpt_deck_free(&cx, y, JA[y]); JA[y] = NULL; }
        if (LA[y]) { trckpt_deck_free(&cx, y, LA[y]); LA[y] = NULL; }
        if (RA[y]) { trckpt_deck_free(&cx, y, RA[y]); RA[y] = NULL; }
      }
    }
  }
  /* resolve winning mode (mirror stock argmax J,L,R) */
  {
    float best = IMPOSSIBLE;
    /* J's score includes the full-length bonus, see cm_tr_FullLengthBonus() */
    float Jsc  = (fl_bonus != 0.) ? FLogsum(Jfl + fl_bonus, Jo) : J0;
    if (cx.Jv[0]             && Jsc > best) { best = Jsc; mode_ckpt = TRMODE_J; }
    if (cx.Lv[0] && cx.fill_L && L0 > best) { best = L0; mode_ckpt = TRMODE_L; }
    if (cx.Rv[0] && cx.fill_R && R0 > best) { best = R0; mode_ckpt = TRMODE_R; }
    /* preset_mode (if given) overrides which mode's score is the result, mirroring
     * stock cm_TrInsideAlignHB: mode==preset_mode unless preset_mode==UNKNOWN. */
    if (preset_mode != TRMODE_UNKNOWN) mode_ckpt = preset_mode;
    Z_ckpt = (mode_ckpt==TRMODE_J) ? J0 : (mode_ckpt==TRMODE_L) ? L0 : R0; /* posteriors are normalized by the design sum */
    sc_ckpt = (mode_ckpt==TRMODE_J) ? Jsc : Z_ckpt;
  }
  if (mode_ckpt == TRMODE_UNKNOWN) ESL_XFAIL(eslEAMBIGUOUS, errbuf, "cm_CheckptTrAlignHB() no valid parsetree found");

  /* resolve fill flags from winning mode; drop unneeded-mode Inside seeds */
  cx.preset_mode = mode_ckpt;
  cx.fill_L = (mode_ckpt == TRMODE_L) ? TRUE : FALSE;
  cx.fill_R = (mode_ckpt == TRMODE_R) ? TRUE : FALSE;
  for (v = 0; v < M; v++) {
    if (!cx.fill_L && LA[v]) { trckpt_deck_free(&cx, v, LA[v]); LA[v] = NULL; }
    if (!cx.fill_R && RA[v]) { trckpt_deck_free(&cx, v, RA[v]); RA[v] = NULL; }
  }

  /* ============================================================= */
  /* STEP B: checkpointed Outside + fused posterior -> emit_mx      */
  /* ============================================================= */
  if ((status = cm_tr_hb_emit_mx_GrowTo(cm, emit_mx, errbuf, cm->cp9b, L, size_limit)) != eslOK) goto ERROR;
  /* init only the modes we fill (mirror cm_TrEmitterPosteriorHB step 0) */
  esl_vec_FSet(emit_mx->Jl_pp_mem, emit_mx->l_ncells_valid, IMPOSSIBLE);
  if (cx.fill_L) esl_vec_FSet(emit_mx->Ll_pp_mem, emit_mx->l_ncells_valid, IMPOSSIBLE);
  esl_vec_FSet(emit_mx->Jr_pp_mem, emit_mx->r_ncells_valid, IMPOSSIBLE);
  if (cx.fill_R) esl_vec_FSet(emit_mx->Rr_pp_mem, emit_mx->r_ncells_valid, IMPOSSIBLE);
  cx.Jl_pp = emit_mx->Jl_pp; cx.Ll_pp = emit_mx->Ll_pp;
  cx.Jr_pp = emit_mx->Jr_pp; cx.Rr_pp = emit_mx->Rr_pp;

  /* R-L.3 EL: allocate the banded Outside EL decks (persist across the whole
   * Step B sweep, accumulating v->EL contributions from every local-end
   * state in every mode we fill; trckpt_tr_outside_deck's EL tail writes
   * into these).  J is always filled; L/R only if that's the resolved mode. */
  if (cx.have_el) {
    ESL_ALLOC(cx.Jeldmax, sizeof(int) * (L+1));
    trckpt_el_compute_dmax(&cx, TRMODE_J, cx.Jeldmax);
    cx.Jelbeta = trckpt_el_deck_alloc(&cx, cx.Jeldmax);
    if (cx.fill_L) {
      ESL_ALLOC(cx.Leldmax, sizeof(int) * (L+1));
      trckpt_el_compute_dmax(&cx, TRMODE_L, cx.Leldmax);
      cx.Lelbeta = trckpt_el_deck_alloc(&cx, cx.Leldmax);
    }
    if (cx.fill_R) {
      ESL_ALLOC(cx.Reldmax, sizeof(int) * (L+1));
      trckpt_el_compute_dmax(&cx, TRMODE_R, cx.Reldmax);
      cx.Relbeta = trckpt_el_deck_alloc(&cx, cx.Reldmax);
    }
  }

  ESL_ALLOC(Jba, sizeof(float**) * M); ESL_ALLOC(Lba, sizeof(float**) * M); ESL_ALLOC(Rba, sizeof(float**) * M);
  ESL_ALLOC(Jbb, sizeof(float**) * M); ESL_ALLOC(Lbb, sizeof(float**) * M); ESL_ALLOC(Rbb, sizeof(float**) * M);
  for (v = 0; v < M; v++) { Jba[v]=Lba[v]=Rba[v]=Jbb[v]=Lbb[v]=Rbb[v]=NULL; }

  int nblocks = (M + B - 1) / B;
  for (k = 0; k < nblocks; k++) {
    int lo = k * B;
    int hi = ESL_MIN((k+1)*B - 1, M-1);
    /* recompute inside decks for this block (hi..lo) */
    for (v = hi; v >= lo; v--) {
      if (v == 0) continue;
      if (cx.Jv[v])               Jba[v] = trckpt_deck_alloc(&cx, v);
      if (cx.Lv[v] && cx.fill_L)  Lba[v] = trckpt_deck_alloc(&cx, v);
      if (cx.Rv[v] && cx.fill_R)  Rba[v] = trckpt_deck_alloc(&cx, v);
      trckpt_tr_inside_deck(&cx, v, Jba, Lba, Rba, JA, LA, RA);
    }
    /* outside + posterior fold for this block (lo..hi) */
    for (v = lo; v <= hi; v++) {
      if (v == 0) continue;
      int st = cm->sttype[v];
      if (cx.Jv[v])               Jbb[v] = trckpt_deck_alloc(&cx, v);
      if (cx.Lv[v] && cx.fill_L)  Lbb[v] = trckpt_deck_alloc(&cx, v);
      if (cx.Rv[v] && cx.fill_R)  Rbb[v] = trckpt_deck_alloc(&cx, v);
      trckpt_tr_outside_deck(&cx, v, Jbb, Lbb, Rbb);
      if (st==ML_st || st==IL_st) {
        int j;
        for (j = cx.jmin[v]; j <= cx.jmax[v]; j++) {
          int jp = j - cx.jmin[v];
          int d;
          for (d = hd_min(cp9b, v, jp); d <= hd_max(cp9b, v, jp); d++) {
            int dp = d - hd_min(cp9b, v, jp);
            int i = j - d + 1, ip = i - cx.imin[v];
            if (cx.Jv[v])               emit_mx->Jl_pp[v][ip] = FLogsum(emit_mx->Jl_pp[v][ip], Jba[v][jp][dp] + Jbb[v][jp][dp] - Z_ckpt);
            if (cx.Lv[v] && cx.fill_L)  emit_mx->Ll_pp[v][ip] = FLogsum(emit_mx->Ll_pp[v][ip], Lba[v][jp][dp] + Lbb[v][jp][dp] - Z_ckpt);
          }
        }
      }
      if (st==IR_st) {
        int j;
        for (j = cx.jmin[v]; j <= cx.jmax[v]; j++) {
          int jp = j - cx.jmin[v];
          int d;
          if (cx.Jv[v]) {
            emit_mx->Jr_pp[v][jp] = IMPOSSIBLE; /* no peel: on an empty d-band row (hd_min > hd_max) [jp][0] is the next row's first cell */
            for (d = hd_min(cp9b, v, jp); d <= hd_max(cp9b, v, jp); d++) { int dp=d-hd_min(cp9b, v, jp);
              emit_mx->Jr_pp[v][jp] = FLogsum(emit_mx->Jr_pp[v][jp], Jba[v][jp][dp] + Jbb[v][jp][dp] - Z_ckpt); }
          }
          if (cx.Rv[v] && cx.fill_R) {
            emit_mx->Rr_pp[v][jp] = IMPOSSIBLE; /* no peel: on an empty d-band row (hd_min > hd_max) [jp][0] is the next row's first cell */
            for (d = hd_min(cp9b, v, jp); d <= hd_max(cp9b, v, jp); d++) { int dp=d-hd_min(cp9b, v, jp);
              emit_mx->Rr_pp[v][jp] = FLogsum(emit_mx->Rr_pp[v][jp], Rba[v][jp][dp] + Rbb[v][jp][dp] - Z_ckpt); }
          }
        }
      }
      /* free this state's inside deck (no longer needed) */
      if (Jba[v]) { trckpt_deck_free(&cx, v, Jba[v]); Jba[v]=NULL; }
      if (Lba[v]) { trckpt_deck_free(&cx, v, Lba[v]); Lba[v]=NULL; }
      if (Rba[v]) { trckpt_deck_free(&cx, v, Rba[v]); Rba[v]=NULL; }
      /* free outside decks that fall out of the parent window */
      int old = v - Delta_p - 1;
      if (old >= 0) {
        if (Jbb[old]) { trckpt_deck_free(&cx, old, Jbb[old]); Jbb[old]=NULL; }
        if (Lbb[old]) { trckpt_deck_free(&cx, old, Lbb[old]); Lbb[old]=NULL; }
        if (Rbb[old]) { trckpt_deck_free(&cx, old, Rbb[old]); Rbb[old]=NULL; }
      }
    }
  }
  trckpt_io_free(&cx); /* the IL/IR scratch is not used after the last Inside/Outside deck */
  for (v = 0; v < M; v++) {
    if (Jbb[v]) { trckpt_deck_free(&cx, v, Jbb[v]); Jbb[v]=NULL; }
    if (Lbb[v]) { trckpt_deck_free(&cx, v, Lbb[v]); Lbb[v]=NULL; }
    if (Rbb[v]) { trckpt_deck_free(&cx, v, Rbb[v]); Rbb[v]=NULL; }
  }

  /* R-L.3 EmitterPosterior step 1 (EL), per mode: the EL->EL self-transition
   * over the accumulated el{J,L,R}beta, then fold into {Jl,Ll,Rr}_pp[cm->M]
   * (1-D).  Mirrors cm_TrOutsideAlignHB's EL->EL tail (:11397-11419) +
   * cm_TrEmitterPosteriorHB's EL fold (:12202-12227), and R-L.2's non-trunc
   * port (cm_dpalign.c:1962-1986) transcribed 3x.  post = el_selfsc*d +
   * el{J,L,R}beta[j][d] - Z_ckpt; cells d>eldmax[j] are IMPOSSIBLE (skipped,
   * byte-exact: FLogsum(x,IMPOSSIBLE)==x). */
  if (cx.have_el) {
    int j, d;
    if (cx.Jv[M]) {
      for (j = L; j >= 1; j--) {
        if (cx.Jeldmax[j] < 1) continue;
        for (d = cx.Jeldmax[j]-1; d >= 0; d--)
          cx.Jelbeta[j][d] = FLogsum(cx.Jelbeta[j][d], (cx.Jelbeta[j][d+1] + cx.el_selfsc));
      }
      for (j = 1; j <= L; j++) {
        int dx = (cx.Jeldmax[j] < j) ? cx.Jeldmax[j] : j;
        int i = j;
        for (d = 1; d <= dx; d++, i--)
          emit_mx->Jl_pp[M][i] = FLogsum(emit_mx->Jl_pp[M][i], (cx.el_selfsc * d) + cx.Jelbeta[j][d] - Z_ckpt);
      }
    }
    trckpt_el_deck_free(&cx, cx.Jeldmax, cx.Jelbeta); cx.Jelbeta = NULL;
    if (cx.fill_L && cx.Lv[M]) {
      for (j = L; j >= 1; j--) {
        if (cx.Leldmax[j] < 1) continue;
        for (d = cx.Leldmax[j]-1; d >= 0; d--)
          cx.Lelbeta[j][d] = FLogsum(cx.Lelbeta[j][d], (cx.Lelbeta[j][d+1] + cx.el_selfsc));
      }
      for (j = 1; j <= L; j++) {
        int dx = (cx.Leldmax[j] < j) ? cx.Leldmax[j] : j;
        int i = j;
        for (d = 1; d <= dx; d++, i--)
          emit_mx->Ll_pp[M][i] = FLogsum(emit_mx->Ll_pp[M][i], (cx.el_selfsc * d) + cx.Lelbeta[j][d] - Z_ckpt);
      }
    }
    if (cx.Lelbeta) { trckpt_el_deck_free(&cx, cx.Leldmax, cx.Lelbeta); cx.Lelbeta = NULL; }
    if (cx.fill_R && cx.Rv[M]) {
      for (j = L; j >= 1; j--) {
        if (cx.Reldmax[j] < 1) continue;
        for (d = cx.Reldmax[j]-1; d >= 0; d--)
          cx.Relbeta[j][d] = FLogsum(cx.Relbeta[j][d], (cx.Relbeta[j][d+1] + cx.el_selfsc));
      }
      for (j = 1; j <= L; j++) {
        int dx = (cx.Reldmax[j] < j) ? cx.Reldmax[j] : j;
        int i = j;
        for (d = 1; d <= dx; d++, i--)
          emit_mx->Rr_pp[M][i] = FLogsum(emit_mx->Rr_pp[M][i], (cx.el_selfsc * d) + cx.Relbeta[j][d] - Z_ckpt);
      }
    }
    if (cx.Relbeta) { trckpt_el_deck_free(&cx, cx.Reldmax, cx.Relbeta); cx.Relbeta = NULL; }
  }

  /* EmitterPosterior step 2: normalize (mirror stock order exactly: per v,
   * Jl, Ll, Jr, Rr, THEN EL last -- cm_TrEmitterPosteriorHB:12238-12290). */
  esl_vec_FSet(emit_mx->sum, (L+1), IMPOSSIBLE);
  for (v = 0; v < M; v++) {
    if (emit_mx->Jl_pp[v] && cx.Jv[v])             { int in=ESL_MAX(cx.imin[v],1), ix=ESL_MIN(cx.imax[v],L); int i; for(i=in;i<=ix;i++){int ip=i-cx.imin[v]; emit_mx->sum[i]=FLogsum(emit_mx->sum[i],emit_mx->Jl_pp[v][ip]);} }
    if (emit_mx->Ll_pp[v] && cx.Lv[v] && cx.fill_L) { int in=ESL_MAX(cx.imin[v],1), ix=ESL_MIN(cx.imax[v],L); int i; for(i=in;i<=ix;i++){int ip=i-cx.imin[v]; emit_mx->sum[i]=FLogsum(emit_mx->sum[i],emit_mx->Ll_pp[v][ip]);} }
    if (emit_mx->Jr_pp[v] && cx.Jv[v])             { int jn=ESL_MAX(cx.jmin[v],1), jx=ESL_MIN(cx.jmax[v],L); int j; for(j=jn;j<=jx;j++){int jp=j-cx.jmin[v]; emit_mx->sum[j]=FLogsum(emit_mx->sum[j],emit_mx->Jr_pp[v][jp]);} }
    if (emit_mx->Rr_pp[v] && cx.Rv[v] && cx.fill_R) { int jn=ESL_MAX(cx.jmin[v],1), jx=ESL_MIN(cx.jmax[v],L); int j; for(j=jn;j<=jx;j++){int jp=j-cx.jmin[v]; emit_mx->sum[j]=FLogsum(emit_mx->sum[j],emit_mx->Rr_pp[v][jp]);} }
  }
  if (cx.have_el) {
    int i;
    if (cx.Jv[M])            for (i = 1; i <= L; i++) emit_mx->sum[i] = FLogsum(emit_mx->sum[i], emit_mx->Jl_pp[M][i]);
    if (cx.fill_L && cx.Lv[M]) for (i = 1; i <= L; i++) emit_mx->sum[i] = FLogsum(emit_mx->sum[i], emit_mx->Ll_pp[M][i]);
    if (cx.fill_R && cx.Rv[M]) for (i = 1; i <= L; i++) emit_mx->sum[i] = FLogsum(emit_mx->sum[i], emit_mx->Rr_pp[M][i]);
  }
  for (v = 0; v < M; v++) {
    if (emit_mx->Jl_pp[v] && cx.Jv[v])             { int in=ESL_MAX(cx.imin[v],1), ix=ESL_MIN(cx.imax[v],L); int i; for(i=in;i<=ix;i++){int ip=i-cx.imin[v]; emit_mx->Jl_pp[v][ip]-=emit_mx->sum[i];} }
    if (emit_mx->Ll_pp[v] && cx.Lv[v] && cx.fill_L) { int in=ESL_MAX(cx.imin[v],1), ix=ESL_MIN(cx.imax[v],L); int i; for(i=in;i<=ix;i++){int ip=i-cx.imin[v]; emit_mx->Ll_pp[v][ip]-=emit_mx->sum[i];} }
    if (emit_mx->Jr_pp[v] && cx.Jv[v])             { int jn=ESL_MAX(cx.jmin[v],1), jx=ESL_MIN(cx.jmax[v],L); int j; for(j=jn;j<=jx;j++){int jp=j-cx.jmin[v]; emit_mx->Jr_pp[v][jp]-=emit_mx->sum[j];} }
    if (emit_mx->Rr_pp[v] && cx.Rv[v] && cx.fill_R) { int jn=ESL_MAX(cx.jmin[v],1), jx=ESL_MIN(cx.jmax[v],L); int j; for(j=jn;j<=jx;j++){int jp=j-cx.jmin[v]; emit_mx->Rr_pp[v][jp]-=emit_mx->sum[j];} }
  }
  if (cx.have_el) {
    int i;
    if (cx.Jv[M])            for (i = 1; i <= L; i++) emit_mx->Jl_pp[M][i] -= emit_mx->sum[i];
    if (cx.fill_L && cx.Lv[M]) for (i = 1; i <= L; i++) emit_mx->Ll_pp[M][i] -= emit_mx->sum[i];
    if (cx.fill_R && cx.Rv[M]) for (i = 1; i <= L; i++) emit_mx->Rr_pp[M][i] -= emit_mx->sum[i];
  }

  /* R-L.3: build the OptAcc EL prefix-sum decks el{J,L,R}alpha from the
   * (normalized) 1-D {Jl,Ll,Rr}_pp[cm->M] (mirror cm_TrOptAccAlignHB's read
   * pattern at cm_dpalign_trunc.c ~7963-7977 + R-L.2's non-trunc port,
   * cm_dpalign.c:2008-2022).  Persists through Step OA + Step TB (read by
   * trckpt_tr_optacc_deck's EL re-init). */
  if (cx.have_el) {
    int j, d;
    if (cx.Jv[M]) {
      cx.Jelalpha = trckpt_el_deck_alloc(&cx, cx.Jeldmax);
      for (j = 0; j <= L; j++) {
        if (cx.Jeldmax[j] < 0) continue;
        int i = j;
        cx.Jelalpha[j][0] = emit_mx->Jl_pp[M][0];
        for (d = 1; d <= cx.Jeldmax[j]; d++) cx.Jelalpha[j][d] = FLogsum(cx.Jelalpha[j][d-1], emit_mx->Jl_pp[M][i--]);
      }
    }
    if (cx.fill_L && cx.Lv[M]) {
      cx.Lelalpha = trckpt_el_deck_alloc(&cx, cx.Leldmax);
      for (j = 0; j <= L; j++) {
        if (cx.Leldmax[j] < 0) continue;
        int i = j;
        cx.Lelalpha[j][0] = emit_mx->Ll_pp[M][0];
        for (d = 1; d <= cx.Leldmax[j]; d++) cx.Lelalpha[j][d] = FLogsum(cx.Lelalpha[j][d-1], emit_mx->Ll_pp[M][i--]);
      }
    }
    if (cx.fill_R && cx.Rv[M]) {
      cx.Relalpha = trckpt_el_deck_alloc(&cx, cx.Reldmax);
      for (j = 0; j <= L; j++) {
        if (cx.Reldmax[j] < 0) continue;
        int i = j;
        cx.Relalpha[j][0] = emit_mx->Rr_pp[M][0];
        for (d = 1; d <= cx.Reldmax[j]; d++) cx.Relalpha[j][d] = FLogsum(cx.Relalpha[j][d-1], emit_mx->Rr_pp[M][i--]);
      }
    }
  }

  /* inside seeds no longer needed -> free before OA phase */
  for (v = 0; v < M; v++) {
    if (JA[v]) { trckpt_deck_free(&cx, v, JA[v]); JA[v]=NULL; }
    if (LA[v]) { trckpt_deck_free(&cx, v, LA[v]); LA[v]=NULL; }
    if (RA[v]) { trckpt_deck_free(&cx, v, RA[v]); RA[v]=NULL; }
  }

  /* ============================================================= */
  /* STEP OA: checkpointed truncated OptAcc -> OA seeds + entry b   */
  /* ============================================================= */
  ESL_ALLOC(JAoa, sizeof(float**) * M); ESL_ALLOC(LAoa, sizeof(float**) * M); ESL_ALLOC(RAoa, sizeof(float**) * M);
  for (v = 0; v < M; v++) { JAoa[v]=LAoa[v]=RAoa[v]=NULL; }
  float oaJ0 = IMPOSSIBLE, oaL0 = IMPOSSIBLE, oaR0 = IMPOSSIBLE; int b = 0;
  for (v = M-1; v >= 1; v--) {
    if (cx.Jv[v])               JAoa[v] = trckpt_deck_alloc(&cx, v);
    if (cx.Lv[v] && cx.fill_L)  LAoa[v] = trckpt_deck_alloc(&cx, v);
    if (cx.Rv[v] && cx.fill_R)  RAoa[v] = trckpt_deck_alloc(&cx, v);
    char **Jshv = (cx.Jv[v])              ? trckpt_cdeck_alloc(&cx, v) : NULL;
    char **Lshv = (cx.Lv[v] && cx.fill_L) ? trckpt_cdeck_alloc(&cx, v) : NULL;
    char **Rshv = (cx.Rv[v] && cx.fill_R) ? trckpt_cdeck_alloc(&cx, v) : NULL;
    trckpt_tr_optacc_deck(&cx, v, JAoa, LAoa, RAoa, NULL, NULL, NULL, Jshv, Lshv, Rshv);
    /* root resolution (resolved mode), track best entry state b */
    if (L >= cx.jmin[v] && L <= cx.jmax[v]) {
      int jp_v = L - cx.jmin[v];
      if (L >= hd_min(cp9b, v, jp_v) && L <= hd_max(cp9b, v, jp_v)) {
        int Lp = L - hd_min(cp9b, v, jp_v);
        if (NOT_IMPOSSIBLE(cx.g_pty[v])) {
          if (mode_ckpt == TRMODE_J && cx.Jv[v]              && JAoa[v][jp_v][Lp] > oaJ0) { oaJ0 = JAoa[v][jp_v][Lp]; b = v; }
          if (mode_ckpt == TRMODE_L && cx.Lv[v] && cx.fill_L && LAoa[v][jp_v][Lp] > oaL0) { oaL0 = LAoa[v][jp_v][Lp]; b = v; }
          if (mode_ckpt == TRMODE_R && cx.Rv[v] && cx.fill_R && RAoa[v][jp_v][Lp] > oaR0) { oaR0 = RAoa[v][jp_v][Lp]; b = v; }
        }
      }
    }
    if (Jshv) trckpt_cdeck_free(&cx, v, Jshv);
    if (Lshv) trckpt_cdeck_free(&cx, v, Lshv);
    if (Rshv) trckpt_cdeck_free(&cx, v, Rshv);
    int y = v + Delta;
    if (y < M) {
      int keep = ((y % B) < Delta);
      if (!keep) {
        if (JAoa[y]) { trckpt_deck_free(&cx, y, JAoa[y]); JAoa[y]=NULL; }
        if (LAoa[y]) { trckpt_deck_free(&cx, y, LAoa[y]); LAoa[y]=NULL; }
        if (RAoa[y]) { trckpt_deck_free(&cx, y, RAoa[y]); RAoa[y]=NULL; }
      }
    }
  }

  /* ============================================================= */
  /* STEP TB: checkpointed mode-aware traceback (block-recompute)   */
  /* ============================================================= */
  ESL_ALLOC(tJa, sizeof(float**) * M); ESL_ALLOC(tLa, sizeof(float**) * M); ESL_ALLOC(tRa, sizeof(float**) * M);
  ESL_ALLOC(tJs, sizeof(char**)  * M); ESL_ALLOC(tLs, sizeof(char**)  * M); ESL_ALLOC(tRs, sizeof(char**)  * M);
  for (v = 0; v < M; v++) { tJa[v]=tLa[v]=tRa[v]=NULL; tJs[v]=tLs[v]=tRs[v]=NULL; }
  {
    int cur_blk = -1, blk_lo = 0, blk_hi = -1;
    tr = CreateParsetree(100);
    /* brief 26_0821-166: the truncation fields the stock cm_tr_alignT_hb() sets. Without
     * them ParsetreeScore() scored this parse as a standard one (local begin score, no
     * truncation penalty), so it could exceed the Inside total. */
    tr->is_std    = FALSE;
    tr->pass_idx  = pass_idx;
    tr->trpenalty = cx.g_pty[b];
    InsertTraceNodewithMode(tr, -1, TRACE_LEFT_CHILD, 1, L, 0, mode_ckpt);
    int i = 1, j = L, d = L, y; char mode = mode_ckpt, nxtmode = mode_ckpt;
    v = 0;
    while (1) {
      if (cm->sttype[v] == E_st || cm->sttype[v] == EL_st) break;
      int yoffset;
      if (v != 0) {
        int blk = v / B;
        if (blk != cur_blk) {
          int w;
          for (w = blk_lo; w <= blk_hi; w++) {
            if (tJa[w]) { trckpt_deck_free(&cx,w,tJa[w]); tJa[w]=NULL; } if (tLa[w]) { trckpt_deck_free(&cx,w,tLa[w]); tLa[w]=NULL; } if (tRa[w]) { trckpt_deck_free(&cx,w,tRa[w]); tRa[w]=NULL; }
            if (tJs[w]) { trckpt_cdeck_free(&cx,w,tJs[w]); tJs[w]=NULL; } if (tLs[w]) { trckpt_cdeck_free(&cx,w,tLs[w]); tLs[w]=NULL; } if (tRs[w]) { trckpt_cdeck_free(&cx,w,tRs[w]); tRs[w]=NULL; }
          }
          cur_blk = blk; blk_lo = blk * B; blk_hi = ESL_MIN((blk+1)*B - 1, M-1);
          for (w = blk_hi; w >= blk_lo; w--) {
            if (w == 0) continue;
            if (cx.Jv[w])               { tJa[w] = trckpt_deck_alloc(&cx, w); tJs[w] = trckpt_cdeck_alloc(&cx, w); }
            if (cx.Lv[w] && cx.fill_L)  { tLa[w] = trckpt_deck_alloc(&cx, w); tLs[w] = trckpt_cdeck_alloc(&cx, w); }
            if (cx.Rv[w] && cx.fill_R)  { tRa[w] = trckpt_deck_alloc(&cx, w); tRs[w] = trckpt_cdeck_alloc(&cx, w); }
            trckpt_tr_optacc_deck(&cx, w, tJa, tLa, tRa, JAoa, LAoa, RAoa, tJs[w], tLs[w], tRs[w]);
          }
        }
        int jp_v = j - cx.jmin[v], dp_v = d - hd_min(cp9b, v, jp_v);
        yoffset = (mode==TRMODE_J) ? tJs[v][jp_v][dp_v] : (mode==TRMODE_L) ? tLs[v][jp_v][dp_v] : tRs[v][jp_v][dp_v];
      } else {
        yoffset = USED_TRUNC_BEGIN; /* root */
      }
      /* decode nxtmode / correct yoffset */
      if      (yoffset == USED_TRUNC_BEGIN) { nxtmode = mode; }
      else if (yoffset == USED_TRUNC_END)   { }
      else if (yoffset == USED_EL)          { }
      else if (yoffset >= TRMODE_R_OFFSET)  { nxtmode = TRMODE_R; yoffset -= TRMODE_R_OFFSET; }
      else if (yoffset >= TRMODE_L_OFFSET)  { nxtmode = TRMODE_L; yoffset -= TRMODE_L_OFFSET; }
      else                                  { nxtmode = TRMODE_J; yoffset -= TRMODE_J_OFFSET; }
      /* emit residues per current mode + state type */
      switch (cm->sttype[v]) {
      case D_st: break;
      case ML_st: if (mode==TRMODE_J) i++; if (mode==TRMODE_L && d>0) i++; break;
      case IL_st: if (mode==TRMODE_J) i++; if (mode==TRMODE_L && d>0) i++; break;
      case MR_st: if (mode==TRMODE_J) j--; if (mode==TRMODE_R && d>0) j--; break;
      case IR_st: if (mode==TRMODE_J) j--; if (mode==TRMODE_R && d>0) j--; break;
      case S_st: break;
      default: ESL_XFAIL(eslEINCOMPAT, errbuf, "cm_CheckptTrAlignHB(): bogus state type in traceback v=%d", v);
      }
      d = j - i + 1;
      if (yoffset == USED_EL || yoffset == USED_TRUNC_END) {
        if (yoffset == USED_EL) InsertTraceNodewithMode(tr, tr->n-1, TRACE_LEFT_CHILD, i, j, cm->M, mode);
        v = cm->M;
      } else if (yoffset == USED_TRUNC_BEGIN) {
        InsertTraceNodewithMode(tr, tr->n-1, TRACE_LEFT_CHILD, i, j, b, mode);
        v = b;
      } else {
        mode = nxtmode;
        y = cm->cfirst[v] + yoffset;
        InsertTraceNodewithMode(tr, tr->n-1, TRACE_LEFT_CHILD, i, j, y, mode);
        v = y;
      }
    }
    {
      int w;
      for (w = blk_lo; w <= blk_hi; w++) {
        if (tJa[w]) { trckpt_deck_free(&cx,w,tJa[w]); tJa[w]=NULL; } if (tLa[w]) { trckpt_deck_free(&cx,w,tLa[w]); tLa[w]=NULL; } if (tRa[w]) { trckpt_deck_free(&cx,w,tRa[w]); tRa[w]=NULL; }
        if (tJs[w]) { trckpt_cdeck_free(&cx,w,tJs[w]); tJs[w]=NULL; } if (tLs[w]) { trckpt_cdeck_free(&cx,w,tLs[w]); tLs[w]=NULL; } if (tRs[w]) { trckpt_cdeck_free(&cx,w,tRs[w]); tRs[w]=NULL; }
      }
    }
  }

  /* per-residue PP string + avg PP from the emit matrix */
  if ((status = cm_TrPostCodeHB(cm, errbuf, L, emit_mx, tr, (ret_ppstr != NULL) ? &ppstr : NULL, &avgpp)) != eslOK) goto ERROR;


  /* free seed stores + scratch */
  for (v = 0; v < M; v++) { if (JAoa[v]) trckpt_deck_free(&cx, v, JAoa[v]); if (LAoa[v]) trckpt_deck_free(&cx, v, LAoa[v]); if (RAoa[v]) trckpt_deck_free(&cx, v, RAoa[v]); }
  free(JA); free(LA); free(RA); free(Jba); free(Lba); free(Rba); free(Jbb); free(Lbb); free(Rbb);
  free(JAoa); free(LAoa); free(RAoa); free(tJa); free(tLa); free(tRa); free(tJs); free(tLs); free(tRs);
  free(cx.deck_nc); free(cx.deck_njr); free(cx.ilsc); free(cx.ilsh); cx.ilsc = NULL; cx.ilsh = NULL; trckpt_io_free(&cx);
  /* R-L.3 EL scratch: elbeta decks are freed right after their Step-B fold;
   * elalpha decks + el_esc + eldmax arrays live through Step OA/TB and are
   * freed here. */
  if (cx.Jelalpha) trckpt_el_deck_free(&cx, cx.Jeldmax, cx.Jelalpha);
  if (cx.Lelalpha) trckpt_el_deck_free(&cx, cx.Leldmax, cx.Lelalpha);
  if (cx.Relalpha) trckpt_el_deck_free(&cx, cx.Reldmax, cx.Relalpha);
  if (cx.el_esc)   free(cx.el_esc);
  if (cx.Jeldmax)  free(cx.Jeldmax);
  if (cx.Leldmax)  free(cx.Leldmax);
  if (cx.Reldmax)  free(cx.Reldmax);

  if (ret_ppstr != NULL) *ret_ppstr = ppstr; else free(ppstr);
  if (ret_tr    != NULL) *ret_tr    = tr;    else FreeParsetree(tr);
  if (ret_mode  != NULL) *ret_mode  = mode_ckpt;
  if (ret_avgpp != NULL) *ret_avgpp = avgpp;
  if (ret_sc    != NULL) *ret_sc    = sc_ckpt;
  return eslOK;

 ERROR:
  if (JA)   { for (v = 0; v < M; v++) if (JA[v])   trckpt_deck_free(&cx, v, JA[v]);   free(JA); }
  if (LA)   { for (v = 0; v < M; v++) if (LA[v])   trckpt_deck_free(&cx, v, LA[v]);   free(LA); }
  if (RA)   { for (v = 0; v < M; v++) if (RA[v])   trckpt_deck_free(&cx, v, RA[v]);   free(RA); }
  if (Jba)  { for (v = 0; v < M; v++) if (Jba[v])  trckpt_deck_free(&cx, v, Jba[v]);  free(Jba); }
  if (Lba)  { for (v = 0; v < M; v++) if (Lba[v])  trckpt_deck_free(&cx, v, Lba[v]);  free(Lba); }
  if (Rba)  { for (v = 0; v < M; v++) if (Rba[v])  trckpt_deck_free(&cx, v, Rba[v]);  free(Rba); }
  if (Jbb)  { for (v = 0; v < M; v++) if (Jbb[v])  trckpt_deck_free(&cx, v, Jbb[v]);  free(Jbb); }
  if (Lbb)  { for (v = 0; v < M; v++) if (Lbb[v])  trckpt_deck_free(&cx, v, Lbb[v]);  free(Lbb); }
  if (Rbb)  { for (v = 0; v < M; v++) if (Rbb[v])  trckpt_deck_free(&cx, v, Rbb[v]);  free(Rbb); }
  if (JAoa) { for (v = 0; v < M; v++) if (JAoa[v]) trckpt_deck_free(&cx, v, JAoa[v]); free(JAoa); }
  if (LAoa) { for (v = 0; v < M; v++) if (LAoa[v]) trckpt_deck_free(&cx, v, LAoa[v]); free(LAoa); }
  if (RAoa) { for (v = 0; v < M; v++) if (RAoa[v]) trckpt_deck_free(&cx, v, RAoa[v]); free(RAoa); }
  if (tJa)  { for (v = 0; v < M; v++) if (tJa[v])  trckpt_deck_free(&cx, v, tJa[v]);  free(tJa); }
  if (tLa)  { for (v = 0; v < M; v++) if (tLa[v])  trckpt_deck_free(&cx, v, tLa[v]);  free(tLa); }
  if (tRa)  { for (v = 0; v < M; v++) if (tRa[v])  trckpt_deck_free(&cx, v, tRa[v]);  free(tRa); }
  if (tJs)  { for (v = 0; v < M; v++) if (tJs[v])  trckpt_cdeck_free(&cx, v, tJs[v]); free(tJs); }
  if (tLs)  { for (v = 0; v < M; v++) if (tLs[v])  trckpt_cdeck_free(&cx, v, tLs[v]); free(tLs); }
  if (tRs)  { for (v = 0; v < M; v++) if (tRs[v])  trckpt_cdeck_free(&cx, v, tRs[v]); free(tRs); }
  if (cx.deck_nc)  free(cx.deck_nc);
  if (cx.ilsc) free(cx.ilsc);
  trckpt_io_free(&cx);
  if (cx.ilsh) free(cx.ilsh);
  if (cx.deck_njr) free(cx.deck_njr);
  if (cx.Jelbeta)  trckpt_el_deck_free(&cx, cx.Jeldmax, cx.Jelbeta);
  if (cx.Lelbeta)  trckpt_el_deck_free(&cx, cx.Leldmax, cx.Lelbeta);
  if (cx.Relbeta)  trckpt_el_deck_free(&cx, cx.Reldmax, cx.Relbeta);
  if (cx.Jelalpha) trckpt_el_deck_free(&cx, cx.Jeldmax, cx.Jelalpha);
  if (cx.Lelalpha) trckpt_el_deck_free(&cx, cx.Leldmax, cx.Lelalpha);
  if (cx.Relalpha) trckpt_el_deck_free(&cx, cx.Reldmax, cx.Relalpha);
  if (cx.el_esc)   free(cx.el_esc);
  if (cx.Jeldmax)  free(cx.Jeldmax);
  if (cx.Leldmax)  free(cx.Leldmax);
  if (cx.Reldmax)  free(cx.Reldmax);
  if (tr)    FreeParsetree(tr);
  if (ppstr) free(ppstr);
  return status;
}

/*****************************************************************
 * Brief 26_0610-078 R2: checkpointed, COMBINED-MODE (J/L/R/T)
 * bifurcation (k*)-DISCOVERING truncated CYK max-DP, structured (bps>0).
 * GLOBAL/non-truncated-local/no-EL only (same scope decision as R1; see
 * brief 26_0610-078's summary "flagged for Eric" section).
 *
 * Replaces cm_alndata.c's do_trckpt_r4 ncand-loop (which calls
 * TrCYKDivideAndConquerHB once per root-valid mode, brief 26_0610-076's measured
 * 6.6x-21.6x D&C penalty) with ONE combined sweep that resolves the mode
 * AND discovers every bifurcation k* (pin), extending R1's k-search
 * (cm_dpalign.c's ckpt_cyk_bsearch/cm_CheckptCYKAlignHB) to the
 * truncated/marginal-mode-combined case.
 *
 * Skeleton: the non-B per-state recurrence and checkpointing/retention
 * shape are transcribed from trckpt_tr_inside_deck/trckpt_tr_root_contrib
 * (this file, ~1451-1782 -- the EXISTING bps=0 checkpointed truncated
 * INSIDE engine), swapping FLogsum/sum for CYK/max (mirrors how
 * cm_TrCYKInsideAlignHB's non-B recursion differs from cm_TrInsideAlignHB
 * for the same case) and adding yshadow tracking (Inside doesn't need it,
 * CYK traceback does).  The B_st k+mode-search (ckpt_trcyk_bcell) is
 * transcribed verbatim from cm_TrCYKInsideAlignHB's B_st recursion
 * (cm_dpalign_trunc.c ~6419-6598): main k-loop (J+J->J, J+L->L, R+J->R,
 * R+L->T) plus the two k=0/k=d special-case loops (L-only, R-only).  Every
 * mode-transition candidate is gated by the SAME cp9b->{J,L,R,T}valid
 * checks the oracle uses (do_J_y/do_L_y/... computed identically) -- the
 * 069/070/075 lesson (an unguarded classical-mode deck read winning a
 * candidate scan by default) applied to this new k-search, not just
 * inherited from the transcription source.
 *
 * Because B-state children (BEGL_S/BEGR_S) are chain roots and thus never
 * freed (ckpt_is_trchain_root), no B-state kshadow/childmode is persisted --
 * ckpt_trcyk_bcell is simply re-run at traceback time against the still-
 * resident per-mode stores, exactly mirroring R1's principle.
 *
 * Traceback mode-transition decode rules (which child inherits which
 * marginal mode across a B_st) are transcribed verbatim from the EXISTING
 * production truncated traceback cm_tr_alignT_hb's B_st branch (this file,
 * ~603-646): J stays J; L's right child is always L (left child mode
 * varies, from ckpt_trcyk_bcell's Lchildmode); R's left child is always R
 * (right child mode varies, from Rchildmode); T's left child is always R,
 * right child always L.
 *****************************************************************/

/* is v a chain-root START state (survives from fill to traceback,
 * permanently -- a parent B reads its child roots; the traceback
 * block-recompute reads them too)?  Mirrors cm_dpalign.c's
 * ckpt_is_chain_root() (duplicated here, file-static there too). */
static int
ckpt_is_trchain_root(CM_t *cm, int v)
{
  int s = cm->stid[v];
  return (s == ROOT_S || s == BEGL_S || s == BEGR_S);
}

/* CYK deck v: mirrors trckpt_tr_inside_deck's checkpointing SHAPE (deck
 * access via JA()/LA()/RA() cy-then-ck fallback macros, do_{J,L,R}_v/y
 * gating, StateIsDetached, d>=2 USED_TRUNC_END boundary) but with
 * cm_TrCYKInsideAlignHB's CYK/max recurrence (real tsc_v/esc_v/lmesc_v/
 * rmesc_v, not posteriors) and yshadow tracking added (Jysh/Lysh/Rysh,
 * yoffset+TRMODE_{J,L,R}_OFFSET encoding, NULL-able -- non-B states only,
 * B states need no shadow, see file header comment).  Not called for B_st
 * (caller uses ckpt_trcyk_bcell instead) or E_st (trivial, handled inline
 * by the caller loop). */
static void
ckpt_trcyk_deck(TR_CKPT_CTX *cx, int v,
                float ***Jba, float ***Lba, float ***Rba,
                float ***Jck, float ***Lck, float ***Rck,
                char **Jysh, char **Lysh, char **Rysh)
{
#define JA(vv) (Jba[vv] ? Jba[vv] : (Jck ? Jck[vv] : NULL))
#define LA(vv) (Lba[vv] ? Lba[vv] : (Lck ? Lck[vv] : NULL))
#define RA(vv) (Rba[vv] ? Rba[vv] : (Rck ? Rck[vv] : NULL))
  CM_t *cm = cx->cm;
  ESL_DSQ *dsq = cx->dsq;
  int   *jmin = cx->jmin, *jmax = cx->jmax;
  CP9Bands_t *cp9b = cx->cm->cp9b;
  int   *Jv = cx->Jv, *Lv = cx->Lv, *Rv = cx->Rv;
  int    fill_L = cx->fill_L, fill_R = cx->fill_R;
  float **Jav = Jba[v];
  float **Lav = Lba[v];
  float **Rav = Rba[v];
  float const *esc_v = cm->oesc[v];
  float const *tsc_v = cm->tsc[v];
  float const *lmesc_v = cm->lmesc[v];
  float const *rmesc_v = cm->rmesc[v];
  int sd  = StateDelta(cm->sttype[v]);
  int sdr = StateRightDelta(cm->sttype[v]);
  int sdl = StateLeftDelta(cm->sttype[v]);
  int j, d, i, y, yoffset, jp_v, dp_v, jp_y, jp_y_sdr, dp_y, dp_y_sd, j_sdr;
  int dp_y_sdr, dp_y_sdl;
  int yvalidA[MAXCONNECT], yvalid_ct, yvalid_idx;
  float sc;
  int do_J_v = Jv[v], do_L_v = (Lv[v] && fill_L), do_R_v = (Rv[v] && fill_R);
  int do_J_y, do_L_y, do_R_y;

  if (do_J_v) trckpt_deck_init_impossible(cx, v, Jav);
  if (do_L_v) trckpt_deck_init_impossible(cx, v, Lav);
  if (do_R_v) trckpt_deck_init_impossible(cx, v, Rav);

  /* brief 26_0610-079 (R2-L): EL on-the-fly ramp -- mirrors trckpt_tr_inside_deck's
   * R-L.3 EL reinit (this file, ~1489-1517) but MAX-DP: value = ramp directly (not
   * an FLogsum accumulation base) and shadow tagged USED_EL so the transition loops
   * below can override both value and shadow if a real child beats it (mirrors
   * cm_TrCYKInsideAlignHB's HB EL reinit, ~6872-6926, which does the same comparison
   * against a materialized EL deck at v=cm->M -- brief 26_0610-060's "EL info is 1-D,
   * on-the-fly ramp, FREE" finding lets us recompute the ramp value directly instead,
   * exactly as the checkpointed Inside engine already does).  Placed BEFORE the
   * per-state recurrence so a real child transition can beat (and shadow-overwrite)
   * this EL default, never the reverse.  Gated on Xv[cx->M] (cp9b->{J,L,R}valid[cm->M],
   * the EL pseudo-state's own band validity), matching the 079 gating discipline. */
  if (cx->have_el && NOT_IMPOSSIBLE(cm->endsc[v])) {
    if (do_J_v && Jv[cx->M]) {
      for (j = jmin[v]; j <= jmax[v]; j++) {
        jp_v = j - jmin[v];
        if (hd_min(cp9b, v, jp_v) >= sd) { d = hd_min(cp9b, v, jp_v); dp_v = 0; }
        else                      { d = sd; dp_v = sd - hd_min(cp9b, v, jp_v); }
        for (; d <= hd_max(cp9b, v, jp_v); dp_v++, d++) {
          Jav[jp_v][dp_v] = cx->el_selfsc * (d - sd) + cm->endsc[v];
          if (Jysh) Jysh[jp_v][dp_v] = (char) USED_EL;
        }
      }
    }
    if (do_L_v && Lv[cx->M]) {
      for (j = jmin[v]; j <= jmax[v]; j++) {
        jp_v = j - jmin[v];
        if (hd_min(cp9b, v, jp_v) >= sdl) { d = hd_min(cp9b, v, jp_v); dp_v = 0; }
        else                       { d = sdl; dp_v = sdl - hd_min(cp9b, v, jp_v); }
        for (; d <= hd_max(cp9b, v, jp_v); dp_v++, d++) {
          Lav[jp_v][dp_v] = cx->el_selfsc * (d - sdl) + cm->endsc[v];
          if (Lysh) Lysh[jp_v][dp_v] = (char) USED_EL;
        }
      }
    }
    if (do_R_v && Rv[cx->M]) {
      for (j = jmin[v]; j <= jmax[v]; j++) {
        jp_v = j - jmin[v];
        if (hd_min(cp9b, v, jp_v) >= sdr) { d = hd_min(cp9b, v, jp_v); dp_v = 0; }
        else                       { d = sdr; dp_v = sdr - hd_min(cp9b, v, jp_v); }
        for (; d <= hd_max(cp9b, v, jp_v); dp_v++, d++) {
          Rav[jp_v][dp_v] = cx->el_selfsc * (d - sdr) + cm->endsc[v];
          if (Rysh) Rysh[jp_v][dp_v] = (char) USED_EL;
        }
      }
    }
  }

  if (StateIsDetached(cm, v)) return; /* leave IMPOSSIBLE */

  if (cm->sttype[v] == ML_st || cm->sttype[v] == MR_st) {
    /* ML and MR cannot self transit, so use the for y { for j { for d } }
     * order (as the stock HB kernels do): each cell sees its children in
     * the same order as in the for j { for d { for y } } order still used
     * for IL/IR, and the emission and floor are applied after all children,
     * so the result is identical (brief 26_0821-236). The J deck and the
     * deck in which v emits (L for ML, R for MR) use j-sdr and d-sd in y;
     * the deck in which v is silent uses j and d.
     */
    int    is_ml  = (cm->sttype[v] == ML_st) ? TRUE : FALSE;
    int    do_E_v = is_ml ? do_L_v : do_R_v, do_S_v = is_ml ? do_R_v : do_L_v, do_E_y, do_S_y;
    float **Eav   = is_ml ? Lav : Rav, **Sav = is_ml ? Rav : Lav;
    float **Jay, **Eay, **Say;
    char  **Esh   = is_ml ? Lysh : Rysh, **Ssh = is_ml ? Rysh : Lysh;
    char    E_off = is_ml ? TRMODE_L_OFFSET : TRMODE_R_OFFSET, S_off = is_ml ? TRMODE_R_OFFSET : TRMODE_L_OFFSET;
    float  tsc;
    int    jn, jx, dn, dx, dpn, dpx, hdn_v, hdx_v, hdn_y, hdx_y;
    for (yoffset = 0; yoffset < cm->cnum[v]; yoffset++) {
      y = cm->cfirst[v] + yoffset;
      tsc = tsc_v[yoffset];
      do_J_y = Jv[y];
      do_E_y = is_ml ? (Lv[y] && fill_L) : (Rv[y] && fill_R);
      do_S_y = is_ml ? (Rv[y] && fill_R) : (Lv[y] && fill_L);
      Jay = JA(y); Eay = is_ml ? LA(y) : RA(y); Say = is_ml ? RA(y) : LA(y);
      if ((do_J_v && do_J_y) || (do_E_v && do_E_y)) {
        jn = ESL_MAX(jmin[v], jmin[y] + sdr); jx = ESL_MIN(jmax[v], jmax[y] + sdr);
        for (j = jn; j <= jx; j++) {
          jp_v = j - jmin[v]; jp_y = j - jmin[y] - sdr;
          hdn_v = hd_min(cp9b, v, jp_v); hdx_v = hd_max(cp9b, v, jp_v);
          hdn_y = hd_min(cp9b, y, jp_y); hdx_y = hd_max(cp9b, y, jp_y);
          dn = ESL_MAX(hdn_v, hdn_y + sd); dx = ESL_MIN(hdx_v, hdx_y + sd);
          dpn = dn - hdn_v; dpx = dx - hdn_v; dp_y = dn - hdn_y - sd;
          for (dp_v = dpn; dp_v <= dpx; dp_v++, dp_y++) {
            if (do_J_v && do_J_y) { if ((sc = Jay[jp_y][dp_y] + tsc) > Jav[jp_v][dp_v]) { Jav[jp_v][dp_v] = sc; if (Jysh) Jysh[jp_v][dp_v] = (char) (yoffset + TRMODE_J_OFFSET); } }
            if (do_E_v && do_E_y) { if ((sc = Eay[jp_y][dp_y] + tsc) > Eav[jp_v][dp_v]) { Eav[jp_v][dp_v] = sc; if (Esh) Esh[jp_v][dp_v] = (char) (yoffset + E_off); } }
          }
        }
      }
      if (do_S_v && (do_J_y || do_S_y)) {
        jn = ESL_MAX(jmin[v], jmin[y]); jx = ESL_MIN(jmax[v], jmax[y]);
        for (j = jn; j <= jx; j++) {
          jp_v = j - jmin[v]; jp_y = j - jmin[y];
          hdn_v = hd_min(cp9b, v, jp_v); hdx_v = hd_max(cp9b, v, jp_v);
          hdn_y = hd_min(cp9b, y, jp_y); hdx_y = hd_max(cp9b, y, jp_y);
          dn = ESL_MAX(hdn_v, hdn_y); dx = ESL_MIN(hdx_v, hdx_y);
          dpn = dn - hdn_v; dpx = dx - hdn_v; dp_y = dn - hdn_y;
          for (dp_v = dpn; dp_v <= dpx; dp_v++, dp_y++) {
            if (do_J_y) { if ((sc = Jay[jp_y][dp_y] + tsc) > Sav[jp_v][dp_v]) { Sav[jp_v][dp_v] = sc; if (Ssh) Ssh[jp_v][dp_v] = (char) (yoffset + TRMODE_J_OFFSET); } }
            if (do_S_y) { if ((sc = Say[jp_y][dp_y] + tsc) > Sav[jp_v][dp_v]) { Sav[jp_v][dp_v] = sc; if (Ssh) Ssh[jp_v][dp_v] = (char) (yoffset + S_off); } }
          }
        }
      }
    }
    for (j = jmin[v]; j <= jmax[v]; j++) {
      jp_v = j - jmin[v]; hdn_v = hd_min(cp9b, v, jp_v); hdx_v = hd_max(cp9b, v, jp_v);
      i = j - hdn_v + 1;
      for (d = hdn_v, dp_v = 0; d <= hdx_v; d++, dp_v++, i--) {
        float esc = is_ml ? esc_v[dsq[i]] : esc_v[dsq[j]];
        if (do_J_v) { Jav[jp_v][dp_v] += esc; Jav[jp_v][dp_v] = ESL_MAX(Jav[jp_v][dp_v], IMPOSSIBLE); }
        if (do_E_v) {
          if (d >= 2) { Eav[jp_v][dp_v] += esc; }
          else        { Eav[jp_v][dp_v] = esc; if (Esh) Esh[jp_v][dp_v] = (char) USED_TRUNC_END; }
          Eav[jp_v][dp_v] = ESL_MAX(Eav[jp_v][dp_v], IMPOSSIBLE);
        }
        if (do_S_v) Sav[jp_v][dp_v] = ESL_MAX(Sav[jp_v][dp_v], IMPOSSIBLE);
      }
    }
    return;
  }

  if (cm->sttype[v] == IL_st) { /* ML: see above */
    /* IL self transits: in the J and L decks cell (j,d) reads (j,d-1).
     * For each j, visit the children y with an inner d loop; v is its
     * own first child, so the others are max'ed into scratch rows, and a
     * serial pass over d then compares each cell with the self
     * transition and the scratch row before the emission and floor.
     * Identical to the old j-d-y order (brief 26_0821-240), as in
     * cm_TrCYKInsideAlignHB(). */
    int    yhdnA[MAXCONNECT], yhdxA[MAXCONNECT], yself_idx, have_after, is_after, vhdn, vhdx, dn, dx, dpn;
    float *JsA, *LsA; char *JshA, *LshA;
    if (cx->ilsc == NULL) { cx->ilsc = malloc(sizeof(float) * 2 * (cx->L+1)); cx->ilsh = malloc(sizeof(char) * 2 * (cx->L+1)); cx->cur_bytes += (int64_t) 2 * (cx->L+1) * (sizeof(float) + sizeof(char)); if (cx->cur_bytes > cx->peak_bytes) cx->peak_bytes = cx->cur_bytes; }
    if (cx->ilsc == NULL || cx->ilsh == NULL) cm_Fail("ckpt_trcyk_deck OOM v=%d", v);
    JsA = cx->ilsc; LsA = cx->ilsc + (cx->L+1); JshA = cx->ilsh; LshA = cx->ilsh + (cx->L+1);
    for (j = jmin[v]; j <= jmax[v]; j++) {
      jp_v = j - jmin[v];
      vhdn = hd_min(cp9b, v, jp_v); vhdx = hd_max(cp9b, v, jp_v);
      yvalid_ct = 0; yself_idx = -1; j_sdr = j - sdr;
      for (y = cm->cfirst[v], yoffset = 0; y < (cm->cfirst[v] + cm->cnum[v]); y++, yoffset++) {
        if ((j_sdr) >= jmin[y] && ((j_sdr) <= jmax[y])) {
          if (y == v) yself_idx = yvalid_ct;
          yhdnA[yvalid_ct] = hd_min(cp9b, y, j_sdr - jmin[y]); yhdxA[yvalid_ct] = hd_max(cp9b, y, j_sdr - jmin[y]); yvalidA[yvalid_ct++] = yoffset;
        }
      }
      have_after = (yself_idx >= 0 && yself_idx < yvalid_ct-1);
      if (do_J_v || do_L_v) {
        if (have_after && do_J_v) for (dp_v = 0; dp_v <= vhdx - vhdn; dp_v++) JsA[dp_v] = -eslINFINITY;
        if (have_after && do_L_v) for (dp_v = 0; dp_v <= vhdx - vhdn; dp_v++) LsA[dp_v] = -eslINFINITY;
        for (yvalid_idx = 0; yvalid_idx < yvalid_ct; yvalid_idx++) {
          if (yvalid_idx == yself_idx) continue;
          yoffset = yvalidA[yvalid_idx]; y = cm->cfirst[v] + yoffset;
          do_J_y = Jv[y]; do_L_y = (Lv[y] && fill_L);
          jp_y_sdr = j - jmin[y] - sdr;
          dn = ESL_MAX(vhdn, yhdnA[yvalid_idx] + sd); dx = ESL_MIN(vhdx, yhdxA[yvalid_idx] + sd);
          if (dn > dx) continue;
          dpn = dn - vhdn; dp_y_sd = dn - sd - yhdnA[yvalid_idx];
          ESL_DASSERT1((dn >= vhdn && dx <= vhdx && dn - sd >= yhdnA[yvalid_idx] && dx - sd <= yhdxA[yvalid_idx])); /* the row segment lies in both bands */
          is_after = (yself_idx >= 0 && yvalid_idx > yself_idx);
          if (do_J_v && do_J_y) ilir_rowmax_tsc(is_after ? JsA + dpn : Jav[jp_v] + dpn, is_after ? (Jysh ? JshA + dpn : NULL) : (Jysh ? Jysh[jp_v] + dpn : NULL), JA(y)[jp_y_sdr] + dp_y_sd, dx-dn+1, tsc_v[yoffset], yoffset + TRMODE_J_OFFSET);
          if (do_L_v && do_L_y) ilir_rowmax_tsc(is_after ? LsA + dpn : Lav[jp_v] + dpn, is_after ? (Lysh ? LshA + dpn : NULL) : (Lysh ? Lysh[jp_v] + dpn : NULL), LA(y)[jp_y_sdr] + dp_y_sd, dx-dn+1, tsc_v[yoffset], yoffset + TRMODE_L_OFFSET);
        }
        for (d = vhdn, dp_v = 0; d <= vhdx; d++, dp_v++) {
          i = j - d + 1;
          if (do_J_v) {
            if (yself_idx >= 0 && dp_v > 0 && (sc = Jav[jp_v][dp_v-1] + tsc_v[yvalidA[yself_idx]]) > Jav[jp_v][dp_v]) { Jav[jp_v][dp_v] = sc; if (Jysh) Jysh[jp_v][dp_v] = (char) (yvalidA[yself_idx] + TRMODE_J_OFFSET); }
            if (have_after && JsA[dp_v] > Jav[jp_v][dp_v]) { Jav[jp_v][dp_v] = JsA[dp_v]; if (Jysh) Jysh[jp_v][dp_v] = JshA[dp_v]; }
            Jav[jp_v][dp_v] += esc_v[dsq[i]]; Jav[jp_v][dp_v] = ESL_MAX(Jav[jp_v][dp_v], IMPOSSIBLE);
          }
          if (do_L_v) {
            if (yself_idx >= 0 && dp_v > 0 && (sc = Lav[jp_v][dp_v-1] + tsc_v[yvalidA[yself_idx]]) > Lav[jp_v][dp_v]) { Lav[jp_v][dp_v] = sc; if (Lysh) Lysh[jp_v][dp_v] = (char) (yvalidA[yself_idx] + TRMODE_L_OFFSET); }
            if (have_after && LsA[dp_v] > Lav[jp_v][dp_v]) { Lav[jp_v][dp_v] = LsA[dp_v]; if (Lysh) Lysh[jp_v][dp_v] = LshA[dp_v]; }
            if (d >= 2) { Lav[jp_v][dp_v] += esc_v[dsq[i]]; }
            else        { Lav[jp_v][dp_v] = esc_v[dsq[i]]; if (Lysh) Lysh[jp_v][dp_v] = (char) USED_TRUNC_END; }
            Lav[jp_v][dp_v] = ESL_MAX(Lav[jp_v][dp_v], IMPOSSIBLE);
          }
        }
      }
      if (do_R_v) { /* IL cannot self transit in R mode */
        for (yvalid_idx = 0; yvalid_idx < yvalid_ct; yvalid_idx++) {
          if (yvalid_idx == yself_idx) continue;
          yoffset = yvalidA[yvalid_idx]; y = cm->cfirst[v] + yoffset;
          do_R_y = (Rv[y] && fill_R); do_J_y = Jv[y];
          jp_y_sdr = j - jmin[y] - sdr;
          dn = ESL_MAX(vhdn, yhdnA[yvalid_idx]); dx = ESL_MIN(vhdx, yhdxA[yvalid_idx]);
          if (dn > dx) continue;
          dpn = dn - vhdn; dp_y = dn - yhdnA[yvalid_idx];
          ESL_DASSERT1((dn >= vhdn && dx <= vhdx && dn >= yhdnA[yvalid_idx] && dx <= yhdxA[yvalid_idx])); /* the row segment lies in both bands */
          if (do_J_y) ilir_rowmax_tsc(Rav[jp_v] + dpn, Rysh ? Rysh[jp_v] + dpn : NULL, JA(y)[jp_y_sdr] + dp_y, dx-dn+1, tsc_v[yoffset], yoffset + TRMODE_J_OFFSET);
          if (do_R_y) ilir_rowmax_tsc(Rav[jp_v] + dpn, Rysh ? Rysh[jp_v] + dpn : NULL, RA(y)[jp_y_sdr] + dp_y, dx-dn+1, tsc_v[yoffset], yoffset + TRMODE_R_OFFSET);
        }
        for (dp_v = 0; dp_v <= vhdx - vhdn; dp_v++) Rav[jp_v][dp_v] = ESL_MAX(Rav[jp_v][dp_v], IMPOSSIBLE);
      }
    }
    return;
  }

  if (cm->sttype[v] == IR_st) { /* MR: see above */
    /* IR self transits, but cell (j,d) reads (j-1,d-1), complete before
     * row j: for each j, visit the children y (v included) in ascending
     * order with an inner d loop, then the emission and floor (brief
     * 26_0821-240). */
    int yhdnA[MAXCONNECT], yhdxA[MAXCONNECT], vhdn, vhdx, dn, dx, dpn;
    if (do_J_v || do_R_v) {
      for (j = jmin[v]; j <= jmax[v]; j++) {
        jp_v = j - jmin[v];
        vhdn = hd_min(cp9b, v, jp_v); vhdx = hd_max(cp9b, v, jp_v);
        yvalid_ct = 0; j_sdr = j - sdr;
        for (y = cm->cfirst[v], yoffset = 0; y < (cm->cfirst[v] + cm->cnum[v]); y++, yoffset++)
          if ((j_sdr) >= jmin[y] && ((j_sdr) <= jmax[y])) { yhdnA[yvalid_ct] = hd_min(cp9b, y, j_sdr - jmin[y]); yhdxA[yvalid_ct] = hd_max(cp9b, y, j_sdr - jmin[y]); yvalidA[yvalid_ct++] = yoffset; }
        for (yvalid_idx = 0; yvalid_idx < yvalid_ct; yvalid_idx++) {
          yoffset = yvalidA[yvalid_idx]; y = cm->cfirst[v] + yoffset;
          do_J_y = Jv[y]; do_R_y = (Rv[y] && fill_R);
          jp_y_sdr = j - jmin[y] - sdr;
          dn = ESL_MAX(vhdn, yhdnA[yvalid_idx] + sd); dx = ESL_MIN(vhdx, yhdxA[yvalid_idx] + sd);
          if (dn > dx) continue;
          dpn = dn - vhdn; dp_y_sd = dn - sd - yhdnA[yvalid_idx];
          ESL_DASSERT1((dn >= vhdn && dx <= vhdx && dn - sd >= yhdnA[yvalid_idx] && dx - sd <= yhdxA[yvalid_idx])); /* the row segment lies in both bands */
          if (do_J_v && do_J_y) ilir_rowmax_tsc(Jav[jp_v] + dpn, Jysh ? Jysh[jp_v] + dpn : NULL, JA(y)[jp_y_sdr] + dp_y_sd, dx-dn+1, tsc_v[yoffset], yoffset + TRMODE_J_OFFSET);
          if (do_R_v && do_R_y) ilir_rowmax_tsc(Rav[jp_v] + dpn, Rysh ? Rysh[jp_v] + dpn : NULL, RA(y)[jp_y_sdr] + dp_y_sd, dx-dn+1, tsc_v[yoffset], yoffset + TRMODE_R_OFFSET);
        }
        for (d = vhdn, dp_v = 0; d <= vhdx; d++, dp_v++) {
          if (do_J_v) { Jav[jp_v][dp_v] += esc_v[dsq[j]]; Jav[jp_v][dp_v] = ESL_MAX(Jav[jp_v][dp_v], IMPOSSIBLE); }
          if (do_R_v) {
            if (d >= 2) { Rav[jp_v][dp_v] += esc_v[dsq[j]]; }
            else        { Rav[jp_v][dp_v] = esc_v[dsq[j]]; if (Rysh) Rysh[jp_v][dp_v] = (char) USED_TRUNC_END; }
            Rav[jp_v][dp_v] = ESL_MAX(Rav[jp_v][dp_v], IMPOSSIBLE);
          }
        }
      }
    }
    if (do_L_v) { /* IR cannot self transit in L mode */
      for (j = jmin[v]; j <= jmax[v]; j++) {
        jp_v = j - jmin[v];
        vhdn = hd_min(cp9b, v, jp_v); vhdx = hd_max(cp9b, v, jp_v);
        yvalid_ct = 0;
        for (y = cm->cfirst[v], yoffset = 0; y < (cm->cfirst[v] + cm->cnum[v]); y++, yoffset++)
          if (j >= jmin[y] && j <= jmax[y]) { yhdnA[yvalid_ct] = hd_min(cp9b, y, j - jmin[y]); yhdxA[yvalid_ct] = hd_max(cp9b, y, j - jmin[y]); yvalidA[yvalid_ct++] = yoffset; }
        for (yvalid_idx = 0; yvalid_idx < yvalid_ct; yvalid_idx++) {
          yoffset = yvalidA[yvalid_idx]; y = cm->cfirst[v] + yoffset;
          if (y == v) continue;
          do_L_y = (Lv[y] && fill_L); do_J_y = Jv[y];
          jp_y = j - jmin[y];
          dn = ESL_MAX(vhdn, yhdnA[yvalid_idx]); dx = ESL_MIN(vhdx, yhdxA[yvalid_idx]);
          if (dn > dx) continue;
          dpn = dn - vhdn; dp_y = dn - yhdnA[yvalid_idx];
          ESL_DASSERT1((dn >= vhdn && dx <= vhdx && dn >= yhdnA[yvalid_idx] && dx <= yhdxA[yvalid_idx])); /* the row segment lies in both bands */
          if (do_J_y) ilir_rowmax_tsc(Lav[jp_v] + dpn, Lysh ? Lysh[jp_v] + dpn : NULL, JA(y)[jp_y] + dp_y, dx-dn+1, tsc_v[yoffset], yoffset + TRMODE_J_OFFSET);
          if (do_L_y) ilir_rowmax_tsc(Lav[jp_v] + dpn, Lysh ? Lysh[jp_v] + dpn : NULL, LA(y)[jp_y] + dp_y, dx-dn+1, tsc_v[yoffset], yoffset + TRMODE_L_OFFSET);
        }
        for (dp_v = 0; dp_v <= vhdx - vhdn; dp_v++) Lav[jp_v][dp_v] = ESL_MAX(Lav[jp_v][dp_v], IMPOSSIBLE);
      }
    }
    return;
  }

  if (cm->sttype[v] == MP_st) {
    int jn, jx, jpn, jpx, dn, dx, dpn, dpx;
    float tsc;
    for (y = cm->cfirst[v]; y < (cm->cfirst[v] + cm->cnum[v]); y++) {
      yoffset = y - cm->cfirst[v];
      do_J_y = Jv[y]; do_L_y = (Lv[y] && fill_L); do_R_y = (Rv[y] && fill_R);
      tsc = tsc_v[yoffset];
      jn = ESL_MAX(jmin[v], jmin[y] + sdr);
      jx = ESL_MIN(jmax[v], jmax[y] + sdr);
      jpn = jn - jmin[v]; jpx = jx - jmin[v];
      jp_y_sdr = jn - jmin[y] - sdr;
      if ((do_J_v && do_J_y) || (do_R_v && (do_J_y || do_R_y))) {
        for (jp_v = jpn; jp_v <= jpx; jp_v++, jp_y_sdr++) {
          if (do_J_v && do_J_y) {
            dn = ESL_MAX(hd_min(cp9b, v, jp_v), hd_min(cp9b, y, jp_y_sdr) + sd);
            dx = ESL_MIN(hd_max(cp9b, v, jp_v), hd_max(cp9b, y, jp_y_sdr) + sd);
            dpn = dn - hd_min(cp9b, v, jp_v); dpx = dx - hd_min(cp9b, v, jp_v);
            dp_y_sd = dn - hd_min(cp9b, y, jp_y_sdr) - sd;
            for (dp_v = dpn; dp_v <= dpx; dp_v++, dp_y_sd++)
              if ((sc = JA(y)[jp_y_sdr][dp_y_sd] + tsc) > Jav[jp_v][dp_v]) {
                Jav[jp_v][dp_v] = sc; if (Jysh) Jysh[jp_v][dp_v] = (char) (yoffset + TRMODE_J_OFFSET);
              }
          }
          if (do_R_v && (do_R_y || do_J_y)) {
            dn = ESL_MAX(hd_min(cp9b, v, jp_v), hd_min(cp9b, y, jp_y_sdr) + sdr);
            dx = ESL_MIN(hd_max(cp9b, v, jp_v), hd_max(cp9b, y, jp_y_sdr) + sdr);
            dpn = dn - hd_min(cp9b, v, jp_v); dpx = dx - hd_min(cp9b, v, jp_v);
            dp_y_sdr = dn - hd_min(cp9b, y, jp_y_sdr) - sdr;
            for (dp_v = dpn; dp_v <= dpx; dp_v++, dp_y_sdr++) {
              if (do_J_y && (sc = JA(y)[jp_y_sdr][dp_y_sdr] + tsc) > Rav[jp_v][dp_v]) {
                Rav[jp_v][dp_v] = sc; if (Rysh) Rysh[jp_v][dp_v] = (char) (yoffset + TRMODE_J_OFFSET);
              }
              if (do_R_y && (sc = RA(y)[jp_y_sdr][dp_y_sdr] + tsc) > Rav[jp_v][dp_v]) {
                Rav[jp_v][dp_v] = sc; if (Rysh) Rysh[jp_v][dp_v] = (char) (yoffset + TRMODE_R_OFFSET);
              }
            }
          }
        }
      }
      if (do_L_v && (do_L_y || do_J_y)) {
        jn = ESL_MAX(jmin[v], jmin[y]);
        jx = ESL_MIN(jmax[v], jmax[y]);
        jpn = jn - jmin[v]; jpx = jx - jmin[v];
        jp_y = jn - jmin[y];
        for (jp_v = jpn; jp_v <= jpx; jp_v++, jp_y++) {
          dn = ESL_MAX(hd_min(cp9b, v, jp_v), hd_min(cp9b, y, jp_y) + sdl);
          dx = ESL_MIN(hd_max(cp9b, v, jp_v), hd_max(cp9b, y, jp_y) + sdl);
          dpn = dn - hd_min(cp9b, v, jp_v); dpx = dx - hd_min(cp9b, v, jp_v);
          dp_y_sdl = dn - hd_min(cp9b, y, jp_y) - sdl;
          for (dp_v = dpn; dp_v <= dpx; dp_v++, dp_y_sdl++) {
            if (do_J_y && (sc = JA(y)[jp_y][dp_y_sdl] + tsc) > Lav[jp_v][dp_v]) {
              Lav[jp_v][dp_v] = sc; if (Lysh) Lysh[jp_v][dp_v] = (char) (yoffset + TRMODE_J_OFFSET);
            }
            if (do_L_y && (sc = LA(y)[jp_y][dp_y_sdl] + tsc) > Lav[jp_v][dp_v]) {
              Lav[jp_v][dp_v] = sc; if (Lysh) Lysh[jp_v][dp_v] = (char) (yoffset + TRMODE_L_OFFSET);
            }
          }
        }
      }
    }
    for (j = jmin[v]; j <= jmax[v]; j++) {
      jp_v = j - jmin[v];
      i    = j - hd_min(cp9b, v, jp_v) + 1;
      for (d = hd_min(cp9b, v, jp_v), dp_v = 0; d <= hd_max(cp9b, v, jp_v); d++, dp_v++) {
        if (d >= 2) {
          if (do_J_v) Jav[jp_v][dp_v] += esc_v[dsq[i]*cm->abc->Kp+dsq[j]];
          if (do_L_v) Lav[jp_v][dp_v] += lmesc_v[dsq[i]];
          if (do_R_v) Rav[jp_v][dp_v] += rmesc_v[dsq[j]];
        } else {
          if (do_J_v) { Jav[jp_v][dp_v] = IMPOSSIBLE; }
          if (do_L_v) { Lav[jp_v][dp_v] = lmesc_v[dsq[i]]; if (Lysh) Lysh[jp_v][dp_v] = (char) USED_TRUNC_END; }
          if (do_R_v) { Rav[jp_v][dp_v] = rmesc_v[dsq[j]]; if (Rysh) Rysh[jp_v][dp_v] = (char) USED_TRUNC_END; }
        }
        i--;
      }
    }
    for (j = jmin[v]; j <= jmax[v]; j++) {
      jp_v = j - jmin[v];
      for (dp_v = 0; dp_v <= (hd_max(cp9b, v, jp_v) - hd_min(cp9b, v, jp_v)); dp_v++) {
        if (do_J_v) Jav[jp_v][dp_v] = ESL_MAX(Jav[jp_v][dp_v], IMPOSSIBLE);
        if (do_L_v) Lav[jp_v][dp_v] = ESL_MAX(Lav[jp_v][dp_v], IMPOSSIBLE);
        if (do_R_v) Rav[jp_v][dp_v] = ESL_MAX(Rav[jp_v][dp_v], IMPOSSIBLE);
      }
    }
    return;
  }

  /* D, S (not B, not E, not emitters) */
  {
    int jn, jx, jpn, jpx, dn, dx, dpn, dpx;
    float tsc;
    for (y = cm->cfirst[v]; y < (cm->cfirst[v] + cm->cnum[v]); y++) {
      yoffset = y - cm->cfirst[v];
      do_J_y = Jv[y]; do_L_y = (Lv[y] && fill_L); do_R_y = (Rv[y] && fill_R);
      tsc = tsc_v[yoffset];
      if ((do_J_v && do_J_y) || (do_L_v && do_L_y) || (do_R_v && do_R_y)) {
        jn = ESL_MAX(jmin[v], jmin[y] + sdr);
        jx = ESL_MIN(jmax[v], jmax[y] + sdr);
        jpn = jn - jmin[v]; jpx = jx - jmin[v];
        jp_y_sdr = jn - jmin[y] - sdr;
        for (jp_v = jpn; jp_v <= jpx; jp_v++, jp_y_sdr++) {
          dn = ESL_MAX(hd_min(cp9b, v, jp_v), hd_min(cp9b, y, jp_y_sdr) + sd);
          dx = ESL_MIN(hd_max(cp9b, v, jp_v), hd_max(cp9b, y, jp_y_sdr) + sd);
          dpn = dn - hd_min(cp9b, v, jp_v); dpx = dx - hd_min(cp9b, v, jp_v);
          dp_y_sd = dn - hd_min(cp9b, y, jp_y_sdr) - sd;
          for (dp_v = dpn; dp_v <= dpx; dp_v++, dp_y_sd++) {
            if (do_J_v && do_J_y && (sc = JA(y)[jp_y_sdr][dp_y_sd] + tsc) > Jav[jp_v][dp_v]) {
              Jav[jp_v][dp_v] = sc; if (Jysh) Jysh[jp_v][dp_v] = (char) (yoffset + TRMODE_J_OFFSET);
            }
            if (do_L_v && do_L_y && (sc = LA(y)[jp_y_sdr][dp_y_sd] + tsc) > Lav[jp_v][dp_v]) {
              Lav[jp_v][dp_v] = sc; if (Lysh) Lysh[jp_v][dp_v] = (char) (yoffset + TRMODE_L_OFFSET);
            }
            if (do_R_v && do_R_y && (sc = RA(y)[jp_y_sdr][dp_y_sd] + tsc) > Rav[jp_v][dp_v]) {
              Rav[jp_v][dp_v] = sc; if (Rysh) Rysh[jp_v][dp_v] = (char) (yoffset + TRMODE_R_OFFSET);
            }
            if (dp_v == dpn && dn == 0) {
              if (do_L_v) Lav[jp_v][dp_v] = IMPOSSIBLE;
              if (do_R_v) Rav[jp_v][dp_v] = IMPOSSIBLE;
              if (cm->sttype[v] == S_st) {
                if (do_L_v && Lysh) Lysh[jp_v][dp_v] = (char) USED_TRUNC_END;
                if (do_R_v && Rysh) Rysh[jp_v][dp_v] = (char) USED_TRUNC_END;
              }
            }
          }
        }
      }
    }
  }
#undef JA
#undef LA
#undef RA
}

/* B_st combine for ONE cell (v,j,d): computes Jalpha/Lalpha/Ralpha/Talpha[v][j][d]
 * by transcribing the SAME 3 branches cm_TrCYKInsideAlignHB's B_st recursion
 * uses (cm_dpalign_trunc.c ~6436-6598): (1) the main k-loop combining
 * J+J->J, J+L->L, R+J->R, R+L->T; (2) the k==0 L-only special case (right
 * child empty); (3) the k==d R-only special case (left child empty).  Every
 * combine is gated by the SAME do_{J,L,R}_y/do_{J,L,R}_z cp9b-validity
 * flags the oracle computes (passed in by the caller) -- the 069/070/075
 * lesson (never let an unguarded classical-mode deck read win a candidate
 * scan by default) applied here, not just inherited via transcription.
 *
 * B-state children (y=BEGL_S, z=BEGR_S) are always chain roots -- always
 * resident in JCY/LCY/RCY (no ck[] fallback needed, unlike non-B states).
 *
 * *ret_Lchildmode / *ret_Rchildmode: mode of the VARYING child (left for an
 * L-target win, right for an R-target win) -- meaningless/unset for J/T
 * (both children's modes are fixed for those targets, per the oracle). */
static void
ckpt_trcyk_bcell(CM_t *cm, int *jmin, int *jmax, CP9Bands_t *cp9b,
                  float ***JCY, float ***LCY, float ***RCY, float ***TCY,
                  int v, int y, int z, int j, int d,
                  int do_J_v, int do_L_v, int do_R_v, int do_T_v,
                  int do_J_y, int do_L_y, int do_R_y,
                  int do_J_z, int do_L_z, int do_R_z,
                  float *ret_Jsc, int *ret_Jk,
                  float *ret_Lsc, int *ret_Lk, char *ret_Lchildmode,
                  float *ret_Rsc, int *ret_Rk, char *ret_Rchildmode,
                  float *ret_Tsc, int *ret_Tk)
{
  float Jsc = IMPOSSIBLE, Lsc = IMPOSSIBLE, Rsc = IMPOSSIBLE, Tsc = IMPOSSIBLE;
  int   Jk = -1, Lk = -1, Rk = -1, Tk = -1;
  char  Lcm = TRMODE_UNKNOWN, Rcm = TRMODE_UNKNOWN;
  float sc;

  /* (1) main k-loop: j is v's/z's SHARED coordinate (z spans up to v's own j);
   * y's own j-coordinate is j-k (varies with k), so y's band is enforced
   * entirely through the kn/kx bounds below (jp_y=j-jmin[y] can legitimately
   * be huge/negative here -- only j-k, not j itself, must land in y's band),
   * EXACTLY mirroring cm_TrCYKInsideAlignHB's B_st main loop (only checks j
   * against v's and z's bands, never y's, ~6435-6437).  A prior version of
   * this function incorrectly also gated on j within y's OWN band, which
   * silently zeroed the entire main k-loop whenever y's (left child, earlier
   * sequence positions) band didn't overlap v's/z's (right-edge) j range --
   * true by construction for essentially every real bifurcation. */
  if (j >= jmin[z] && j <= jmax[z]) {
    int jp_y = j - jmin[y], jp_z = j - jmin[z];
    int kn = ESL_MAX(ESL_MAX(j-jmax[y], hd_min(cp9b, z, jp_z)), 0);
    int kx = ESL_MIN(jp_y, hd_max(cp9b, z, jp_z));
    int k;
    for (k = kn; k <= kx; k++) {
      if ((k >= d - hd_max(cp9b, y, jp_y-k)) && (k <= d - hd_min(cp9b, y, jp_y-k))) {
        int kp_z = k - hd_min(cp9b, z, jp_z);
        int dp_y = d - hd_min(cp9b, y, jp_y-k);
        if (do_J_v && do_J_y && do_J_z) {
          sc = JCY[y][jp_y-k][dp_y-k] + JCY[z][jp_z][kp_z];
          if (sc > Jsc) { Jsc = sc; Jk = k; }
        }
        if (do_L_v && do_J_y && do_L_z) {
          sc = JCY[y][jp_y-k][dp_y-k] + LCY[z][jp_z][kp_z];
          if (sc > Lsc) { Lsc = sc; Lk = k; Lcm = TRMODE_J; }
        }
        if (do_R_v && do_R_y && do_J_z) {
          sc = RCY[y][jp_y-k][dp_y-k] + JCY[z][jp_z][kp_z];
          if (sc > Rsc) { Rsc = sc; Rk = k; Rcm = TRMODE_J; }
        }
        if (k != 0 && k != d && do_T_v && do_R_y && do_L_z) {
          sc = RCY[y][jp_y-k][dp_y-k] + LCY[z][jp_z][kp_z];
          if (sc > Tsc) { Tsc = sc; Tk = k; }
        }
      }
    }
  }
  /* (2) L-only special case (k==0, right child empty): j,d within v's AND y's bands */
  if (do_L_v && (do_J_y || do_L_y) && j >= jmin[y] && j <= jmax[y]) {
    int jp_y = j - jmin[y];
    if (d >= hd_min(cp9b, y, jp_y) && d <= hd_max(cp9b, y, jp_y)) {
      int dp_y = d - hd_min(cp9b, y, jp_y);
      if (do_J_y && (sc = JCY[y][jp_y][dp_y]) > Lsc) { Lsc = sc; Lk = 0; Lcm = TRMODE_J; }
      if (do_L_y && (sc = LCY[y][jp_y][dp_y]) > Lsc) { Lsc = sc; Lk = 0; Lcm = TRMODE_L; }
    }
  }
  /* (3) R-only special case (k==d, left child empty): j,d within v's AND z's bands */
  if (do_R_v && (do_J_z || do_R_z) && j >= jmin[z] && j <= jmax[z]) {
    int jp_z = j - jmin[z];
    if (d >= hd_min(cp9b, z, jp_z) && d <= hd_max(cp9b, z, jp_z)) {
      int dp_z = d - hd_min(cp9b, z, jp_z);
      if (do_J_z && (sc = JCY[z][jp_z][dp_z]) > Rsc) { Rsc = sc; Rk = d; Rcm = TRMODE_J; }
      if (do_R_z && (sc = RCY[z][jp_z][dp_z]) > Rsc) { Rsc = sc; Rk = d; Rcm = TRMODE_R; }
    }
  }

  if (ret_Jsc) *ret_Jsc = Jsc; if (ret_Jk) *ret_Jk = Jk;
  if (ret_Lsc) *ret_Lsc = Lsc; if (ret_Lk) *ret_Lk = Lk; if (ret_Lchildmode) *ret_Lchildmode = Lcm;
  if (ret_Rsc) *ret_Rsc = Rsc; if (ret_Rk) *ret_Rk = Rk; if (ret_Rchildmode) *ret_Rchildmode = Rcm;
  if (ret_Tsc) *ret_Tsc = Tsc; if (ret_Tk) *ret_Tk = Tk;
}

/* Fill B-state v's WHOLE deck (all valid (j,d)) via ckpt_trcyk_bcell.
 * Children (y=BEGL_S, z=BEGR_S) are ALWAYS read from the GLOBAL retained
 * store (JCYstore/LCYstore/RCYstore/TCYstore) -- they are chain roots
 * (ckpt_is_trchain_root), permanently resident regardless of whether this
 * call is the initial forward-sweep fill (Jout/Lout/Rout/Tout ==
 * JCYstore[v]/... themselves) or a traceback block-recompute (Jout/Lout/
 * Rout point into a block-local array instead) -- v's OWN deck is NOT a
 * chain root and DOES get freed by the Delta-window scheme like any other
 * non-chain-root state, so a later block-recompute needing v's output as
 * some OTHER state's child input must re-derive it exactly this way. */
static void
ckpt_trcyk_bstate_filldeck(TR_CKPT_CTX *cx, int v,
                            float ***JCYstore, float ***LCYstore, float ***RCYstore, float ***TCYstore,
                            float **Jout, float **Lout, float **Rout, float **Tout)
{
  CM_t *cm = cx->cm;
  int *jmin = cx->jmin, *jmax = cx->jmax;
  CP9Bands_t *cp9b = cx->cm->cp9b;
  int *Jv = cx->Jv, *Lv = cx->Lv, *Rv = cx->Rv, *Tv = cx->Tv;
  int fill_L = cx->fill_L, fill_R = cx->fill_R, fill_T = cx->fill_T;
  int yy = cm->cfirst[v], zz = cm->cnum[v];
  int do_Jv = Jv[v], do_Lv = (Lv[v] && fill_L), do_Rv = (Rv[v] && fill_R);
  /* T is never read as another state's "child" (only the ROOT-accumulate and
   * a direct T-mode traceback visit to THIS B state ever need it, both of
   * which read T fresh via ckpt_trcyk_bcell directly, not through this
   * filldeck's stored output) -- callers that don't need it (e.g. the
   * traceback block-recompute reload, which only needs J/L/R for OTHER
   * states' child reads) pass Tout=NULL, so skip T entirely then. */
  int do_Tv = (Tv[v] && fill_T && Tout != NULL);
  int doJy = Jv[yy], doLy = (Lv[yy] && fill_L), doRy = (Rv[yy] && fill_R);
  int doJz = Jv[zz], doLz = (Lv[zz] && fill_L), doRz = (Rv[zz] && fill_R);
  int j, d, jp_v, dp_v;

  if (do_Jv) trckpt_deck_init_impossible(cx, v, Jout);
  if (do_Lv) trckpt_deck_init_impossible(cx, v, Lout);
  if (do_Rv) trckpt_deck_init_impossible(cx, v, Rout);
  if (do_Tv) trckpt_deck_init_impossible(cx, v, Tout);

  for (j = jmin[v]; j <= jmax[v]; j++) {
    jp_v = j - jmin[v];
    for (d = hd_min(cp9b, v, jp_v); d <= hd_max(cp9b, v, jp_v); d++) {
      dp_v = d - hd_min(cp9b, v, jp_v);
      float Jsc, Lsc, Rsc, Tsc; int Jk, Lk, Rk, Tk; char lcm, rcm;
      ckpt_trcyk_bcell(cm, jmin, jmax, cp9b, JCYstore, LCYstore, RCYstore, TCYstore,
                        v, yy, zz, j, d, do_Jv, do_Lv, do_Rv, do_Tv,
                        doJy, doLy, doRy, doJz, doLz, doRz,
                        do_Jv ? &Jsc : NULL, do_Jv ? &Jk : NULL,
                        do_Lv ? &Lsc : NULL, do_Lv ? &Lk : NULL, do_Lv ? &lcm : NULL,
                        do_Rv ? &Rsc : NULL, do_Rv ? &Rk : NULL, do_Rv ? &rcm : NULL,
                        do_Tv ? &Tsc : NULL, do_Tv ? &Tk : NULL);
      if (do_Jv) Jout[jp_v][dp_v] = Jsc;
      if (do_Lv) Lout[jp_v][dp_v] = Lsc;
      if (do_Rv) Rout[jp_v][dp_v] = Rsc;
      if (do_Tv) Tout[jp_v][dp_v] = Tsc;
    }
  }
}

/* checkpointed fetch: block-recompute the CYK deck(s) + yshadow for v's
 * block, reading children from the retained per-mode stores.  Mirrors
 * cm_dpalign.c's ckpt_cyk_ysh_fetch, generalized to 3 shadow planes (J/L/R).
 * B states within the block are recomputed too (ckpt_trcyk_bstate_filldeck,
 * reading its own children from the GLOBAL store, never the block-local
 * array) -- they are NOT chain roots and so DO get freed by the forward
 * sweep's Delta-window like any other state; skipping them here would leave
 * a non-B sibling's JA(B-child) read dangling on a freed/never-filled deck.
 * E states are trivial (alpha=0) and also recomputed inline, for the same
 * reason (a non-B ancestor could read an E-state child, though rare). */
typedef struct {
  TR_CKPT_CTX *cx; int M, B;
  float ***JCYstore, ***LCYstore, ***RCYstore, ***TCYstore;
  float ***tJa, ***tLa, ***tRa; char ***tJs, ***tLs, ***tRs;
  int cur_blk, blk_lo, blk_hi;
} ckpt_trcyk_ysh_ctx;

static void
ckpt_trcyk_ysh_reload(ckpt_trcyk_ysh_ctx *c, int v)
{
  int blk = v / c->B;
  if (blk == c->cur_blk) return;
  int w;
  for (w = c->blk_lo; w <= c->blk_hi; w++) {
    if (c->tJa[w]) { trckpt_deck_free(c->cx, w, c->tJa[w]); c->tJa[w] = NULL; }
    if (c->tLa[w]) { trckpt_deck_free(c->cx, w, c->tLa[w]); c->tLa[w] = NULL; }
    if (c->tRa[w]) { trckpt_deck_free(c->cx, w, c->tRa[w]); c->tRa[w] = NULL; }
    if (c->tJs[w]) { trckpt_cdeck_free(c->cx, w, c->tJs[w]); c->tJs[w] = NULL; }
    if (c->tLs[w]) { trckpt_cdeck_free(c->cx, w, c->tLs[w]); c->tLs[w] = NULL; }
    if (c->tRs[w]) { trckpt_cdeck_free(c->cx, w, c->tRs[w]); c->tRs[w] = NULL; }
  }
  c->cur_blk = blk; c->blk_lo = blk * c->B; c->blk_hi = ESL_MIN((blk+1)*c->B - 1, c->M-1);
  for (w = c->blk_hi; w >= c->blk_lo; w--) {
    CM_t *cm = c->cx->cm;
    /* chain-root (ROOT_S/BEGL_S/BEGR_S) alpha is already permanently resident
     * in the global store, but its OWN yshadow (one step further down, into
     * ITS child) was never persisted -- recompute uniformly like any other
     * non-B state rather than special-casing; the small redundant alpha
     * recompute for chain roots is harmless (same recurrence, same answer). */
    int do_Jw = c->cx->Jv[w], do_Lw = (c->cx->Lv[w] && c->cx->fill_L), do_Rw = (c->cx->Rv[w] && c->cx->fill_R);
    if (do_Jw) c->tJa[w] = trckpt_deck_alloc(c->cx, w);
    if (do_Lw) c->tLa[w] = trckpt_deck_alloc(c->cx, w);
    if (do_Rw) c->tRa[w] = trckpt_deck_alloc(c->cx, w);
    if (cm->sttype[w] == E_st) {
      int j, jp_v;
      for (j = c->cx->jmin[w]; j <= c->cx->jmax[w]; j++) {
        jp_v = j - c->cx->jmin[w];
        if (do_Jw) c->tJa[w][jp_v][0] = 0.;
        if (do_Lw) c->tLa[w][jp_v][0] = 0.;
        if (do_Rw) c->tRa[w][jp_v][0] = 0.;
      }
    }
    else if (cm->sttype[w] == B_st) {
      ckpt_trcyk_bstate_filldeck(c->cx, w, c->JCYstore, c->LCYstore, c->RCYstore, c->TCYstore,
                                  c->tJa[w], c->tLa[w], c->tRa[w], NULL);
    }
    else {
      if (do_Jw) c->tJs[w] = trckpt_cdeck_alloc(c->cx, w);
      if (do_Lw) c->tLs[w] = trckpt_cdeck_alloc(c->cx, w);
      if (do_Rw) c->tRs[w] = trckpt_cdeck_alloc(c->cx, w);
      ckpt_trcyk_deck(c->cx, w, c->tJa, c->tLa, c->tRa, c->JCYstore, c->LCYstore, c->RCYstore,
                       c->tJs[w], c->tLs[w], c->tRs[w]);
    }
  }
}

static char
ckpt_trcyk_ysh_fetch(void *p, int v, char mode, int jp_v, int dp_v)
{
  ckpt_trcyk_ysh_ctx *c = (ckpt_trcyk_ysh_ctx *) p;
  ckpt_trcyk_ysh_reload(c, v);
  char **Js = c->tJs[v];
  char **Ls = c->tLs[v];
  char **Rs = c->tRs[v];
  if      (mode == TRMODE_J) return Js[jp_v][dp_v];
  else if (mode == TRMODE_L) return Ls[jp_v][dp_v];
  else if (mode == TRMODE_R) return Rs[jp_v][dp_v];
  cm_Fail("ckpt_trcyk_ysh_fetch: bogus mode %d for non-B state v=%d", (int) mode, v);
  return 0;
}

/* Checkpointed truncated CYK traceback.  Mirrors the EXISTING production
 * truncated traceback cm_tr_alignT_hb's descent + bifurcation stack (this
 * file, ~472-760) as closely as possible: the B_st mode-transition decode
 * rules (~603-646), the mode-aware i/j update rules per state type
 * (~710-738, transcribed verbatim -- e.g. an MR_st visited under
 * TRMODE_L does NOT advance j, since the L-mode fill for IR/MR states is a
 * pure pass-through with no emission added), the allow_S_trunc_end d==0
 * band-edge special case for BEGL_S/BEGR_S (~557-591, genuinely reachable
 * in GLOBAL truncated mode whenever a bifurcation's k lands at 0 or d and
 * the corresponding start state's own band doesn't cover d==0 -- NOT
 * exclusive to local config), and the USED_TRUNC_END routing (~741-752:
 * no trace node inserted, v jumps to cm->M/EL and falls into the SAME
 * pop-and-attach-right-child logic as E_st).  Differs only in: (a) a B_st's
 * k and the VARYING child's mode come from ckpt_trcyk_bcell() (live search
 * against the retained *CYstore decks) instead of a stored kshadow/Lkmode/
 * Rkmode, and (b) no USED_TRUNC_BEGIN root-reduction table walk (handled by
 * the caller, which passes in the already-resolved root entry mode).  brief
 * 26_0610-079 (R2-L): USED_EL is now a real, reachable yoffset (CMH_LOCAL_END
 * on) -- handled identically to production (mirrors cm_tr_alignT_hb ~741-752
 * and trckpt_tr_optacc_traceback ~5513-5514): a trace node IS inserted (into
 * cm->M), unlike USED_TRUNC_END which inserts none, but both then jump v to
 * cm->M and fall into the same pop-and-attach-right-child E_st/EL_st logic. */
static int
ckpt_trcyk_traceback(CM_t *cm, char *errbuf, int L, char resolved_mode, int b,
                      float ***JCYstore, float ***LCYstore, float ***RCYstore, float ***TCYstore,
                      int *jmin, int *jmax,
                      char (*fetch)(void *ctx, int v, char mode, int jp_v, int dp_v),
                      void *fctx, Parsetree_t **ret_tr)
{
  int status;
  Parsetree_t *tr = NULL;
  ESL_STACK *pda_i = NULL, *pda_c = NULL;
  int v = 0, i = 1, j = L, d = L, k, y, yoffset, bifparent;
  int jp_v = 0, dp_v = 0, allow_S_trunc_end;
  char mode = resolved_mode, prvmode, nxtmode;
  CP9Bands_t *cp9b = cm->cp9b;

  tr = CreateParsetree(100);
  if (tr == NULL) { status = eslEMEM; goto ERROR; }
  tr->is_std = FALSE;
  InsertTraceNodewithMode(tr, -1, TRACE_LEFT_CHILD, 1, L, 0, mode);
  pda_i = esl_stack_ICreate();
  pda_c = esl_stack_CCreate();
  if (pda_i == NULL || pda_c == NULL) { status = eslEMEM; goto ERROR; }

  while (1) {
    if ((cm->stid[v] == BEGL_S || cm->stid[v] == BEGR_S) && d == 0 &&
        ((mode == TRMODE_J && (! cp9b->Jvalid[v])) ||
         (mode == TRMODE_L && (! cp9b->Lvalid[v])) ||
         (mode == TRMODE_R && (! cp9b->Rvalid[v])) ||
         (j < jmin[v] || j > jmax[v]) ||
         (d < hd_min(cp9b, v, j-jmin[v]) || d > hd_max(cp9b, v, j-jmin[v])))) {
      allow_S_trunc_end = TRUE;
    }
    else if (cm->sttype[v] != EL_st) {
      jp_v = j - jmin[v];
      dp_v = d - hd_min(cp9b, v, jp_v);
      allow_S_trunc_end = FALSE;
    }
    else allow_S_trunc_end = FALSE;

    if (cm->sttype[v] == B_st) {
      int yy = cm->cfirst[v], zz = cm->cnum[v];
      char lchildmode = TRMODE_UNKNOWN, rchildmode = TRMODE_UNKNOWN;
      float sc; int kk = -1;
      int do_J_v=(mode==TRMODE_J), do_L_v=(mode==TRMODE_L), do_R_v=(mode==TRMODE_R), do_T_v=(mode==TRMODE_T);
      ckpt_trcyk_bcell(cm, jmin, jmax, cp9b, JCYstore, LCYstore, RCYstore, TCYstore,
                        v, yy, zz, j, d,
                        do_J_v, do_L_v, do_R_v, do_T_v,
                        cp9b->Jvalid[yy], cp9b->Lvalid[yy], cp9b->Rvalid[yy],
                        cp9b->Jvalid[zz], cp9b->Lvalid[zz], cp9b->Rvalid[zz],
                        (mode==TRMODE_J)?&sc:NULL, (mode==TRMODE_J)?&kk:NULL,
                        (mode==TRMODE_L)?&sc:NULL, (mode==TRMODE_L)?&kk:NULL, (mode==TRMODE_L)?&lchildmode:NULL,
                        (mode==TRMODE_R)?&sc:NULL, (mode==TRMODE_R)?&kk:NULL, (mode==TRMODE_R)?&rchildmode:NULL,
                        (mode==TRMODE_T)?&sc:NULL, (mode==TRMODE_T)?&kk:NULL);
      if (kk < 0) ESL_XFAIL(eslEINCOMPAT, errbuf, "ckpt_trcyk_traceback: B state v=%d mode=%d: no valid k (band inconsistency)", v, (int) mode);
      k = kk;

      prvmode = mode;
      if      (mode == TRMODE_J) ; /* right child stays J */
      else if (mode == TRMODE_L) mode = TRMODE_L; /* right child always L */
      else if (mode == TRMODE_R) mode = rchildmode; /* right child mode varies */
      else if (mode == TRMODE_T) mode = TRMODE_L; /* right child always L */

      if ((status = esl_stack_CPush(pda_c, mode)) != eslOK) goto ERROR;
      if ((status = esl_stack_IPush(pda_i, j))    != eslOK) goto ERROR;
      if ((status = esl_stack_IPush(pda_i, k))    != eslOK) goto ERROR;
      if ((status = esl_stack_IPush(pda_i, tr->n-1)) != eslOK) goto ERROR;

      if      (prvmode == TRMODE_J) mode = TRMODE_J;
      else if (prvmode == TRMODE_L) mode = lchildmode; /* left child mode varies */
      else if (prvmode == TRMODE_R) mode = TRMODE_R; /* left child always R */
      else if (prvmode == TRMODE_T) mode = TRMODE_R; /* left child always R */

      j = j - k;
      d = d - k;
      i = j - d + 1;
      y = yy;
      InsertTraceNodewithMode(tr, tr->n-1, TRACE_LEFT_CHILD, i, j, y, mode);
      v = y;
    }
    else if (cm->sttype[v] == E_st || cm->sttype[v] == EL_st) {
      if (esl_stack_IPop(pda_i, &bifparent) == eslEOD) break;
      esl_stack_IPop(pda_i, &d);
      esl_stack_IPop(pda_i, &j);
      esl_stack_CPop(pda_c, &mode);
      v = tr->state[bifparent];
      y = cm->cnum[v];
      i = j - d + 1;
      InsertTraceNodewithMode(tr, bifparent, TRACE_RIGHT_CHILD, i, j, y, mode);
      v = y;
    }
    else if (v == 0) {
      /* ROOT_S: all valid truncated alignments enter via a truncated begin --
       * mirrors cm_TrCYKInsideAlignHB's unconditional Jyshadow[0]/Lyshadow[0]/
       * Ryshadow[0][jp_0][Lp_0] = USED_TRUNC_BEGIN (this file, ~6663-6666) and
       * cm_tr_alignT_hb's v==0 special case (~753-757) -- no real yshadow deck
       * for v=0 is ever materialized here (ROOT_S is excluded from the main
       * sweep, see the wrapper), so this is not a lookup, it is what the
       * stored value would unconditionally be. */
      InsertTraceNodewithMode(tr, tr->n-1, TRACE_LEFT_CHILD, i, j, b, mode);
      v = b;
      continue;
    }
    else {
      if (allow_S_trunc_end) {
        yoffset = USED_TRUNC_END; /* next mode irrelevant */
      }
      else {
        char ysh = fetch(fctx, v, mode, jp_v, dp_v);
        yoffset = (int) (unsigned char) ysh;
      }
      if (yoffset == USED_TRUNC_END) { nxtmode = mode; /* irrelevant, v is about to become EL */ }
      else if (yoffset == USED_EL)   { nxtmode = mode; /* irrelevant, v is about to become EL */ }
      else if (yoffset >= TRMODE_R_OFFSET) { nxtmode = TRMODE_R; yoffset -= TRMODE_R_OFFSET; }
      else if (yoffset >= TRMODE_L_OFFSET) { nxtmode = TRMODE_L; yoffset -= TRMODE_L_OFFSET; }
      else                                 { nxtmode = TRMODE_J; yoffset -= TRMODE_J_OFFSET; }

      switch (cm->sttype[v]) {
      case D_st: break;
      case MP_st:
        if (mode == TRMODE_J)          i++;
        if (mode == TRMODE_L && d > 0) i++;
        if (mode == TRMODE_J)          j--;
        if (mode == TRMODE_R && d > 0) j--;
        break;
      case ML_st:
        if (mode == TRMODE_J)          i++;
        if (mode == TRMODE_L && d > 0) i++;
        break;
      case MR_st:
        if (mode == TRMODE_J)          j--;
        if (mode == TRMODE_R && d > 0) j--;
        break;
      case IL_st:
        if (mode == TRMODE_J)          i++;
        if (mode == TRMODE_L && d > 0) i++;
        break;
      case IR_st:
        if (mode == TRMODE_J)          j--;
        if (mode == TRMODE_R && d > 0) j--;
        break;
      case S_st: break;
      default: ESL_XFAIL(eslEINVAL, errbuf, "ckpt_trcyk_traceback: bogus state type v=%d", v);
      }
      d = j - i + 1;

      if (yoffset == USED_EL || yoffset == USED_TRUNC_END) {
        /* brief 26_0610-079 (R2-L): a real local end -- unlike USED_TRUNC_END,
         * this DOES need a trace node (mirrors cm_tr_alignT_hb ~741-751 and
         * trckpt_tr_optacc_traceback ~5513-5514: USED_EL inserts a node into
         * cm->M, USED_TRUNC_END does not). */
        if (yoffset == USED_EL) InsertTraceNodewithMode(tr, tr->n-1, TRACE_LEFT_CHILD, i, j, cm->M, mode);
        v = cm->M; /* act like EL: next iteration's E_st||EL_st branch pops the stack */
      }
      else {
        mode = nxtmode;
        y = cm->cfirst[v] + yoffset;
        InsertTraceNodewithMode(tr, tr->n-1, TRACE_LEFT_CHILD, i, j, y, mode);
        v = y;
      }
    }
  }
  esl_stack_Destroy(pda_i); esl_stack_Destroy(pda_c);
  *ret_tr = tr;
  return eslOK;

 ERROR:
  if (pda_i) esl_stack_Destroy(pda_i);
  if (pda_c) esl_stack_Destroy(pda_c);
  if (tr) FreeParsetree(tr);
  return status;
}

/* Function: cm_CheckptTrCYKAlignHB()
 * Incept:   Brief 26_0610-078 R2; local (EL + local begin) support added by
 *           brief 26_0610-079 (R2-L).
 *
 * Purpose:  sqrt(M)-memory checkpointed, COMBINED-MODE (J/L/R/T) truncated
 *           CYK max-DP, discovering its OWN marginal mode AND every
 *           bifurcation k* (pin) (no externally-supplied kpin[]/preset mode,
 *           unlike the rung-4 PINNED engines above) via ckpt_trcyk_bcell().
 *           Structured (bps>0) only.  Local-begin and EL (local end) are both
 *           supported (R2-L): local-begin needed no new code (R2's ROOT_S
 *           truncated-begin candidate scan already selects the local- vs
 *           global-begin penalty table live off CMH_LOCAL_BEGIN, unconditionally
 *           scanning every entry state); EL is a per-state on-the-fly ramp in
 *           ckpt_trcyk_deck(), gated live off CMH_LOCAL_END, with matching
 *           USED_EL traceback support in ckpt_trcyk_traceback().
 *
 *           Replaces cm_alndata.c's do_trckpt_r4 ncand-loop (which pays
 *           TrCYKDivideAndConquerHB's D&C penalty once per root-valid mode,
 *           brief 26_0610-076's measured 6.6x-21.6x) with ONE combined sweep.
 *
 *           STEP CYK: checkpointed combined-mode CYK max-DP (descending
 *                     sweep, J/L/R/T decks, chain-root retention identical
 *                     to R1/rung-3's scheme) -> {J,L,R,T}CYstore = {chain
 *                     roots} + {sqrt(M) seeds}, plus a running ROOT_S
 *                     truncated-begin reduction (max over entry states v,
 *                     mirrors cm_TrCYKInsideAlignHB's Jb/Lb/Rb/Tb).
 *           STEP TB : traceback (ckpt_trcyk_traceback) with non-B yshadow
 *                     block-recomputed on demand (ckpt_trcyk_ysh_fetch) and
 *                     B-state k/child-mode found by re-running
 *                     ckpt_trcyk_bcell against the still-resident stores.
 *
 *           <fl_bonus> is the full-length bonus for the mode choice
 *           (cm_tr_FullLengthBonus(); 0. if the caller's mode is preset):
 *           the best J parse is max(best full-length entry + fl_bonus,
 *           best other J entry), and a J-mode *ret_sc includes it.
 *
 * Returns:  <eslOK> on success; *ret_tr = discovered parsetree,
 *           *ret_mode = resolved marginal mode, *ret_sc = CYK score.
 */
int
cm_CheckptTrCYKAlignHB(CM_t *cm, char *errbuf, ESL_DSQ *dsq, int L, float size_limit,
                       int pass_idx, float fl_bonus, Parsetree_t **ret_tr, char *ret_mode, float *ret_sc)
{
  int      status;
  TR_CKPT_CTX cx;
  CP9Bands_t *cp9b = cm->cp9b;
  int      M = cm->M;
  int      v, pty_idx;
  float ***JCY = NULL, ***LCY = NULL, ***RCY = NULL, ***TCY = NULL;
  float ***tJa = NULL, ***tLa = NULL, ***tRa = NULL;
  char  ***tJs = NULL, ***tLs = NULL, ***tRs = NULL;
  Parsetree_t *tr = NULL;
  ckpt_trcyk_ysh_ctx fctx;

  { int nb = 0; for (v = 0; v < M; v++) if (cm->sttype[v] == B_st) nb++;
    if (nb < 1) ESL_FAIL(eslEINCOMPAT, errbuf, "cm_CheckptTrCYKAlignHB(): CM has no bifurcations (bps=0); use cm_CheckptTrAlignHB instead"); }
  if (cm->trp == NULL) ESL_FAIL(eslEINCOMPAT, errbuf, "cm_CheckptTrCYKAlignHB(): cm->trp (truncation penalties) is NULL");
  if ((pty_idx = cm_tr_penalties_IdxForPass(pass_idx)) == -1) ESL_FAIL(eslEINCOMPAT, errbuf, "cm_CheckptTrCYKAlignHB(): bad pass_idx %d", pass_idx);

  cx.cm = cm; cx.dsq = dsq; cx.L = L; cx.M = M;
  cx.jmin = cm->cp9b->jmin; cx.jmax = cm->cp9b->jmax;
  cx.imin = cm->cp9b->imin; cx.imax = cm->cp9b->imax;
  cx.hdmin = cm->cp9b->hdmin; cx.hdmax = cm->cp9b->hdmax;
  cx.Jv = cm->cp9b->Jvalid; cx.Lv = cm->cp9b->Lvalid; cx.Rv = cm->cp9b->Rvalid; cx.Tv = cm->cp9b->Tvalid;
  cx.g_pty = (cm->flags & CMH_LOCAL_BEGIN) ? cm->trp->l_ptyAA[pty_idx] : cm->trp->g_ptyAA[pty_idx];
  cx.preset_mode = TRMODE_UNKNOWN;
  cx.fill_L = TRUE; cx.fill_R = TRUE; cx.fill_T = TRUE;
  cx.bkind = NULL; cx.kpin = NULL; cx.bbmode = cx.blmode = cx.brmode = NULL;
  cx.Jl_pp = cx.Ll_pp = cx.Jr_pp = cx.Rr_pp = NULL;
  cx.cur_bytes = cx.peak_bytes = 0;
  cx.deck_nc = NULL; cx.deck_njr = NULL; cx.ilsc = NULL; cx.ilsh = NULL; cx.ioterm = NULL; cx.ioptr = NULL; cx.ioint = NULL; cx.io_vhdn = NULL; cx.io_vhdx = NULL; cx.io_bytes = 0;
  /* brief 26_0610-079 (R2-L): was hardcoded FALSE (R2 was GLOBAL-only); now
   * live-wired like every other rung-4 checkpointed engine (mirror
   * cm_CheckptTrPostAlignHB/cm_CheckptTrOptAccAlignHB's R-L.5a setup). */
  cx.have_el = (cm->flags & CMH_LOCAL_END) ? TRUE : FALSE;
  cx.el_selfsc = cm->el_selfsc; cx.el_esc = NULL; cx.el_endsc = IMPOSSIBLE;
  cx.Jeldmax = cx.Leldmax = cx.Reldmax = NULL;
  cx.Jelbeta = cx.Lelbeta = cx.Relbeta = NULL;
  cx.Jelalpha = cx.Lelalpha = cx.Relalpha = NULL;

  if (cx.jmin[0] > L || cx.jmax[0] < L) ESL_FAIL(eslEINCOMPAT, errbuf, "cm_CheckptTrCYKAlignHB(): L outside ROOT_S j band");
  int jp_0 = L - cx.jmin[0];
  if (hd_min(cp9b, 0, jp_0) > L || hd_max(cp9b, 0, jp_0) < L) ESL_FAIL(eslEINCOMPAT, errbuf, "cm_CheckptTrCYKAlignHB(): L outside ROOT_S d band");

  ESL_ALLOC(cx.deck_nc,  sizeof(int64_t) * M);
  ESL_ALLOC(cx.deck_njr, sizeof(int)     * M);
  int Delta = 0;
  for (v = 0; v < M; v++) {
    int njr = cx.jmax[v] - cx.jmin[v] + 1; if (njr < 0) njr = 0;
    cx.deck_njr[v] = njr;
    int64_t nc = 0; int jp;
    for (jp = 0; jp < njr; jp++) { int w = hd_max(cp9b, v, jp)-hd_min(cp9b, v, jp)+1; if (w>0) nc += w; }
    cx.deck_nc[v] = nc;
    /* max forward reach; B_st excluded (bifurcation children are chain
     * roots, permanently retained -- not windowed by Delta), matching
     * R1's cm_CheckptCYKAlignHB and rung-3/rung-4's own established scheme. */
    if (cm->sttype[v] != E_st && cm->sttype[v] != B_st) {
      int ymax = cm->cfirst[v] + cm->cnum[v] - 1;
      if (ymax - v > Delta) Delta = ymax - v;
    }
  }
  int B = (int) (sqrt((double)M) + 0.5); if (B < 1) B = 1;

  ESL_ALLOC(JCY, sizeof(float**) * M); ESL_ALLOC(LCY, sizeof(float**) * M);
  ESL_ALLOC(RCY, sizeof(float**) * M); ESL_ALLOC(TCY, sizeof(float**) * M);
  for (v = 0; v < M; v++) { JCY[v] = LCY[v] = RCY[v] = TCY[v] = NULL; }

  /* ============================================================= */
  /* STEP CYK: checkpointed combined-mode CYK max-DP -> roots + seeds      */
  /* ============================================================= */
  float J0 = IMPOSSIBLE, L0 = IMPOSSIBLE, R0 = IMPOSSIBLE, T0 = IMPOSSIBLE;
  int   Jb = -1, Lb = -1, Rb = -1, Tb = -1;
  float Jfl = IMPOSSIBLE, Jo = IMPOSSIBLE; /* best J root scores over full-length entries / all other J entries (only if fl_bonus != 0.) */
  int   Jflb = -1, Job = -1;               /* entry states of those */
  for (v = M-1; v >= 1; v--) {
    int do_Jv = cx.Jv[v], do_Lv = (cx.Lv[v] && cx.fill_L), do_Rv = (cx.Rv[v] && cx.fill_R), do_Tv = (cx.Tv[v] && cx.fill_T);
    if (do_Jv) JCY[v] = trckpt_deck_alloc(&cx, v);
    if (do_Lv) LCY[v] = trckpt_deck_alloc(&cx, v);
    if (do_Rv) RCY[v] = trckpt_deck_alloc(&cx, v);
    if (do_Tv) TCY[v] = trckpt_deck_alloc(&cx, v);

    if (cm->sttype[v] == E_st) {
      int j, jp_v;
      for (j = cx.jmin[v]; j <= cx.jmax[v]; j++) {
        jp_v = j - cx.jmin[v];
        if (do_Jv) JCY[v][jp_v][0] = 0.;
        if (do_Lv) LCY[v][jp_v][0] = 0.;
        if (do_Rv) RCY[v][jp_v][0] = 0.;
      }
    }
    else if (cm->sttype[v] == B_st) {
      ckpt_trcyk_bstate_filldeck(&cx, v, JCY, LCY, RCY, TCY, JCY[v], LCY[v], RCY[v], TCY[v]);
    }
    else {
      ckpt_trcyk_deck(&cx, v, JCY, LCY, RCY, NULL, NULL, NULL, NULL, NULL, NULL);
    }
    /* ROOT_S truncated-begin reduction: max over all entry states v,
     * mirrors cm_TrCYKInsideAlignHB ~6612-6659 (max, tracks the argmax
     * entry state Jb/Lb/Rb/Tb -- CYK picks ONE best entry, unlike Inside's
     * trckpt_tr_root_contrib which FLogsum-sums evidence over all of them). */
    if (L >= cx.jmin[v] && L <= cx.jmax[v]) {
      int jp_v = L - cx.jmin[v];
      if (L >= hd_min(cp9b, v, jp_v) && L <= hd_max(cp9b, v, jp_v)) {
        int Lp = L - hd_min(cp9b, v, jp_v);
        float trp = cx.g_pty[v];
        if (NOT_IMPOSSIBLE(trp)) {
          float sc;
          if (do_Jv && cx.Jv[0]) { sc = JCY[v][jp_v][Lp] + trp; if (sc > J0) { J0 = sc; Jb = v; }
            if (fl_bonus != 0.) { /* best full-length and best other J entry, for the mode choice below */
              if (cm_tr_IsFullLengthEntry(cm, v)) { if (sc > Jfl) { Jfl = sc; Jflb = v; } }
              else                                { if (sc > Jo)  { Jo  = sc; Job  = v; } }
            }
          }
          if (do_Lv && cx.Lv[0]) { sc = LCY[v][jp_v][Lp] + trp; if (sc > L0) { L0 = sc; Lb = v; } }
          if (do_Rv && cx.Rv[0]) { sc = RCY[v][jp_v][Lp] + trp; if (sc > R0) { R0 = sc; Rb = v; } }
          if (do_Tv && cx.Tv[0]) { sc = TCY[v][jp_v][Lp] + trp; if (sc > T0) { T0 = sc; Tb = v; } }
        }
      }
    }

    /* retention: free non-chain-root decks once Delta-stale, exactly R1's scheme */
    int y = v + Delta;
    if (y < M && ! ckpt_is_trchain_root(cm, y)) {
      if ((y % B) < Delta) { /* retain checkpoint seed */ }
      else {
        if (JCY[y]) { trckpt_deck_free(&cx, y, JCY[y]); JCY[y] = NULL; }
        if (LCY[y]) { trckpt_deck_free(&cx, y, LCY[y]); LCY[y] = NULL; }
        if (RCY[y]) { trckpt_deck_free(&cx, y, RCY[y]); RCY[y] = NULL; }
        if (TCY[y]) { trckpt_deck_free(&cx, y, TCY[y]); TCY[y] = NULL; }
      }
    }
  }

  /* resolve marginal mode: argmax over {J,L,R,T}0 (mirrors cm_TrCYKInsideAlignHB ~6689-6712) */
  char mode = TRMODE_UNKNOWN; float sc = IMPOSSIBLE; int b = -1;
  if (fl_bonus != 0.) { /* J's best parse includes the full-length bonus, see cm_tr_FullLengthBonus() */
    if (NOT_IMPOSSIBLE(Jfl) && Jfl + fl_bonus >= Jo) { J0 = Jfl + fl_bonus; Jb = Jflb; }
    else                                             { J0 = Jo;             Jb = Job;  }
  }
  if (cx.Jv[0] && J0 > sc)               { sc = J0; mode = TRMODE_J; b = Jb; }
  if (cx.fill_L && cx.Lv[0] && L0 > sc)  { sc = L0; mode = TRMODE_L; b = Lb; }
  if (cx.fill_R && cx.Rv[0] && R0 > sc)  { sc = R0; mode = TRMODE_R; b = Rb; }
  if (cx.fill_T && cx.Tv[0] && T0 > sc)  { sc = T0; mode = TRMODE_T; b = Tb; }
  if (mode == TRMODE_UNKNOWN || b < 0) {
    ESL_XFAIL(eslEINCOMPAT, errbuf, "cm_CheckptTrCYKAlignHB(): no root-valid truncation mode for L=%d", L);
  }

  /* ============================================================= */
  /* STEP TB: traceback (block-recompute yshadow, live B-state k/mode search) */
  /* ============================================================= */
  ESL_ALLOC(tJa, sizeof(float**) * M); ESL_ALLOC(tLa, sizeof(float**) * M); ESL_ALLOC(tRa, sizeof(float**) * M);
  ESL_ALLOC(tJs, sizeof(char**)  * M); ESL_ALLOC(tLs, sizeof(char**)  * M); ESL_ALLOC(tRs, sizeof(char**)  * M);
  for (v = 0; v < M; v++) { tJa[v]=tLa[v]=tRa[v]=NULL; tJs[v]=tLs[v]=tRs[v]=NULL; }
  fctx.cx = &cx; fctx.M = M; fctx.B = B;
  fctx.JCYstore = JCY; fctx.LCYstore = LCY; fctx.RCYstore = RCY; fctx.TCYstore = TCY;
  fctx.tJa = tJa; fctx.tLa = tLa; fctx.tRa = tRa; fctx.tJs = tJs; fctx.tLs = tLs; fctx.tRs = tRs;
  fctx.cur_blk = -1; fctx.blk_lo = 0; fctx.blk_hi = -1;

  if ((status = ckpt_trcyk_traceback(cm, errbuf, L, mode, b, JCY, LCY, RCY, TCY,
                                     cx.jmin, cx.jmax,
                                     ckpt_trcyk_ysh_fetch, &fctx, &tr)) != eslOK) goto ERROR;
  /* brief 26_0821-166: truncated begin penalty and pass, as cm_tr_alignT_hb() sets them */
  tr->pass_idx  = pass_idx;
  tr->trpenalty = cx.g_pty[b];

  { int w; for (w = fctx.blk_lo; w <= fctx.blk_hi; w++) {
      if (tJa[w]) { trckpt_deck_free(&cx, w, tJa[w]); tJa[w] = NULL; }
      if (tLa[w]) { trckpt_deck_free(&cx, w, tLa[w]); tLa[w] = NULL; }
      if (tRa[w]) { trckpt_deck_free(&cx, w, tRa[w]); tRa[w] = NULL; }
      if (tJs[w]) { trckpt_cdeck_free(&cx, w, tJs[w]); tJs[w] = NULL; }
      if (tLs[w]) { trckpt_cdeck_free(&cx, w, tLs[w]); tLs[w] = NULL; }
      if (tRs[w]) { trckpt_cdeck_free(&cx, w, tRs[w]); tRs[w] = NULL; } } }


  for (v = 0; v < M; v++) {
    if (JCY[v]) trckpt_deck_free(&cx, v, JCY[v]);
    if (LCY[v]) trckpt_deck_free(&cx, v, LCY[v]);
    if (RCY[v]) trckpt_deck_free(&cx, v, RCY[v]);
    if (TCY[v]) trckpt_deck_free(&cx, v, TCY[v]);
  }
  free(JCY); free(LCY); free(RCY); free(TCY);
  free(tJa); free(tLa); free(tRa); free(tJs); free(tLs); free(tRs);
  free(cx.deck_nc); free(cx.deck_njr); free(cx.ilsc); free(cx.ilsh); cx.ilsc = NULL; cx.ilsh = NULL; trckpt_io_free(&cx);

  if (ret_tr   != NULL) *ret_tr   = tr; else FreeParsetree(tr);
  if (ret_mode != NULL) *ret_mode = mode;
  if (ret_sc   != NULL) *ret_sc   = sc;
  return eslOK;

 ERROR:
  if (JCY) { for (v = 0; v < M; v++) if (JCY[v]) trckpt_deck_free(&cx, v, JCY[v]); free(JCY); }
  if (LCY) { for (v = 0; v < M; v++) if (LCY[v]) trckpt_deck_free(&cx, v, LCY[v]); free(LCY); }
  if (RCY) { for (v = 0; v < M; v++) if (RCY[v]) trckpt_deck_free(&cx, v, RCY[v]); free(RCY); }
  if (TCY) { for (v = 0; v < M; v++) if (TCY[v]) trckpt_deck_free(&cx, v, TCY[v]); free(TCY); }
  if (tJa) { for (v = 0; v < M; v++) if (tJa[v]) trckpt_deck_free(&cx, v, tJa[v]); free(tJa); }
  if (tLa) { for (v = 0; v < M; v++) if (tLa[v]) trckpt_deck_free(&cx, v, tLa[v]); free(tLa); }
  if (tRa) { for (v = 0; v < M; v++) if (tRa[v]) trckpt_deck_free(&cx, v, tRa[v]); free(tRa); }
  if (tJs) { for (v = 0; v < M; v++) if (tJs[v]) trckpt_cdeck_free(&cx, v, tJs[v]); free(tJs); }
  if (tLs) { for (v = 0; v < M; v++) if (tLs[v]) trckpt_cdeck_free(&cx, v, tLs[v]); free(tLs); }
  if (tRs) { for (v = 0; v < M; v++) if (tRs[v]) trckpt_cdeck_free(&cx, v, tRs[v]); free(tRs); }
  if (cx.deck_nc)  free(cx.deck_nc);
  if (cx.ilsc) free(cx.ilsc);
  trckpt_io_free(&cx);
  if (cx.ilsh) free(cx.ilsh);
  if (cx.deck_njr) free(cx.deck_njr);
  if (tr) FreeParsetree(tr);
  return status;
}

/* Function: cm_PinTrPostAlignHB()
 *           EPN 2026 [brief 26_0610-053, rung R4.2a]
 *
 * Purpose:  Full-storage PINNED truncated structured (bps>0) posterior.  The
 *           trunc-D&C parse supplies, per B state v, the single bifurcation
 *           configuration (bkind/kpin/bbmode/blmode/brmode); this collapses
 *           every B-combine to a single term, which is what dissolves the
 *           4-mode cube into a tree of <=2-mode chains.  Runs the per-mode
 *           (J/L/R, plus the begin-scalar T at the root bifurcation) Inside and
 *           Outside deck recurrences into two full CM_TR_HB_MX, then the STOCK
 *           cm_TrPosteriorHB + cm_TrEmitterPosteriorHB -> emit_mx + Z.
 *
 *           This is the truncated analogue of rung-3's cm_PinPostAlignHB
 *           (brief 26_0610-037).  The deck recurrences are the ones brief R4.2b wraps
 *           in sqrt(M).  Byte-exact gate: emit_mx + Z vs a non-checkpointed
 *           PINNED monolithic reference consuming the SAME pins.
 *
 *           Global, no local ends (gates run -g).  cm->cp9b must hold valid
 *           truncated bands.  preset_mode is the D&C parse's resolved mode.
 *
 * Returns:  <eslOK> on success; fills <emit_mx>, *ret_sc = Inside Z (bits),
 *           *ret_mode = preset_mode.
 */
int
cm_PinTrPostAlignHB(CM_t *cm, char *errbuf, ESL_DSQ *dsq, int L, float size_limit,
                    char preset_mode, int pass_idx, CM_TR_HB_EMIT_MX *emit_mx,
                    int *bkind, int *kpin, char *bbmode, char *blmode, char *brmode,
                    float *ret_sc, char *ret_mode)
{
  int      status;
  TR_CKPT_CTX cx;
  CP9Bands_t *cp9b = cm->cp9b;
  int      M = cm->M;
  int      v, pty_idx;
  int      fill_L, fill_R, fill_T;
  CM_TR_HB_MX *imx = NULL, *omx = NULL;
  float    J0 = IMPOSSIBLE, L0 = IMPOSSIBLE, R0 = IMPOSSIBLE, T0 = IMPOSSIBLE;
  float    Z;

  if (emit_mx == NULL) ESL_FAIL(eslEINCOMPAT, errbuf, "cm_PinTrPostAlignHB(): emit_mx is NULL");
  if (cm->trp == NULL) ESL_FAIL(eslEINCOMPAT, errbuf, "cm_PinTrPostAlignHB(): cm->trp is NULL");
  if ((pty_idx = cm_tr_penalties_IdxForPass(pass_idx)) == -1) ESL_FAIL(eslEINCOMPAT, errbuf, "cm_PinTrPostAlignHB(): bad pass_idx %d", pass_idx);
  if (preset_mode != TRMODE_J && preset_mode != TRMODE_L && preset_mode != TRMODE_R && preset_mode != TRMODE_T)
    ESL_FAIL(eslEINCOMPAT, errbuf, "cm_PinTrPostAlignHB(): preset_mode must be resolved (J/L/R/T)");
  if ((status = cm_TrFillFromMode(preset_mode, &fill_L, &fill_R, &fill_T)) != eslOK) return status;

  /* per-call context */
  cx.cm = cm; cx.dsq = dsq; cx.L = L; cx.M = M;
  cx.jmin = cm->cp9b->jmin;  cx.jmax = cm->cp9b->jmax;
  cx.imin = cm->cp9b->imin;  cx.imax = cm->cp9b->imax;
  cx.hdmin = cm->cp9b->hdmin; cx.hdmax = cm->cp9b->hdmax;
  cx.Jv = cm->cp9b->Jvalid; cx.Lv = cm->cp9b->Lvalid; cx.Rv = cm->cp9b->Rvalid; cx.Tv = cm->cp9b->Tvalid;
  /* R-L.5a: select the local- vs global-begin truncation penalty table
   * (mirror cm_CheckptTrAlignHB:2954) -- was unconditionally g_ptyAA. */
  cx.g_pty = (cm->flags & CMH_LOCAL_BEGIN) ? cm->trp->l_ptyAA[pty_idx] : cm->trp->g_ptyAA[pty_idx];
  cx.preset_mode = preset_mode;
  cx.fill_L = fill_L; cx.fill_R = fill_R; cx.fill_T = fill_T;
  cx.Jl_pp = cx.Ll_pp = cx.Jr_pp = cx.Rr_pp = NULL;
  cx.cur_bytes = cx.peak_bytes = 0;
  cx.deck_nc = NULL; cx.deck_njr = NULL; cx.ilsc = NULL; cx.ilsh = NULL; cx.ioterm = NULL; cx.ioptr = NULL; cx.ioint = NULL; cx.io_vhdn = NULL; cx.io_vhdx = NULL; cx.io_bytes = 0;
  cx.bkind = bkind; cx.kpin = kpin; cx.bbmode = bbmode; cx.blmode = blmode; cx.brmode = brmode;
  /* R-L.5a: EL fields were previously left completely uninitialized (undefined-
   * behavior risk: trckpt_tr_inside_deck/trckpt_tr_outside_deck read cx->have_el
   * unconditionally).  Defensive init + real wiring, mirrors cm_PinPostAlignHB's
   * (rung-3 non-trunc) EL setup (cm_dpalign.c:2253-2257). */
  cx.have_el   = (cm->flags & CMH_LOCAL_END) ? TRUE : FALSE;
  cx.el_selfsc = cm->el_selfsc;
  cx.el_esc = NULL; cx.el_endsc = IMPOSSIBLE;
  cx.Jeldmax = cx.Leldmax = cx.Reldmax = NULL;
  cx.Jelbeta = cx.Lelbeta = cx.Relbeta = NULL;
  cx.Jelalpha = cx.Lelalpha = cx.Relalpha = NULL;

  if (cx.jmin[0] > L || cx.jmax[0] < L) ESL_FAIL(eslEINCOMPAT, errbuf, "cm_PinTrPostAlignHB(): L (%d) outside ROOT_S j band [%d..%d]", L, cx.jmin[0], cx.jmax[0]);
  int jp_0 = L - cx.jmin[0];
  if (hd_min(cp9b, 0, jp_0) > L || hd_max(cp9b, 0, jp_0) < L) ESL_FAIL(eslEINCOMPAT, errbuf, "cm_PinTrPostAlignHB(): L (%d) outside ROOT_S d band", L);
  int Lp_0 = L - hd_min(cp9b, 0, jp_0);

  /* deck geometry (used by trckpt_deck_init_impossible) */
  ESL_ALLOC(cx.deck_nc,  sizeof(int64_t) * M);
  ESL_ALLOC(cx.deck_njr, sizeof(int)     * M);
  for (v = 0; v < M; v++) {
    int njr = cx.jmax[v] - cx.jmin[v] + 1; if (njr < 0) njr = 0;
    cx.deck_njr[v] = njr;
    int64_t nc = 0; int jp;
    for (jp = 0; jp < njr; jp++) { int w = hd_max(cp9b, v, jp)-hd_min(cp9b, v, jp)+1; if (w>0) nc += w; }
    cx.deck_nc[v] = nc;
  }

  /* full-storage matrices: Inside (imx) + Outside/Posterior (omx) */
  imx = cm_tr_hb_mx_Create(cm);
  omx = cm_tr_hb_mx_Create(cm);
  if (imx != NULL) imx->el_full = TRUE; /* filled as full EL triangles below */
  if (omx != NULL) omx->el_full = TRUE;
if (imx == NULL || omx == NULL) ESL_FAIL(eslEMEM, errbuf, "cm_PinTrPostAlignHB(): matrix create failed");
  if ((status = cm_tr_hb_mx_GrowTo(cm, imx, errbuf, cm->cp9b, L, size_limit)) != eslOK) goto ERROR;
  if ((status = cm_tr_hb_mx_GrowTo(cm, omx, errbuf, cm->cp9b, L, size_limit)) != eslOK) goto ERROR;

  /* ---- INSIDE into imx ---- */
  if (imx->Jncells_valid > 0)           esl_vec_FSet(imx->Jdp_mem, imx->Jncells_valid, IMPOSSIBLE);
  if (imx->Lncells_valid > 0 && fill_L) esl_vec_FSet(imx->Ldp_mem, imx->Lncells_valid, IMPOSSIBLE);
  if (imx->Rncells_valid > 0 && fill_R) esl_vec_FSet(imx->Rdp_mem, imx->Rncells_valid, IMPOSSIBLE);
  if (imx->Tncells_valid > 0 && fill_T) esl_vec_FSet(imx->Tdp_mem, imx->Tncells_valid, IMPOSSIBLE);
  for (v = M-1; v >= 1; v--) {
    if (cm->sttype[v] == B_st) pin_tr_inside_B(&cx, v, imx->Jdp, imx->Ldp, imx->Rdp, imx->Tdp, NULL, NULL, NULL, NULL);
    else                       trckpt_tr_inside_deck(&cx, v, imx->Jdp, imx->Ldp, imx->Rdp, NULL, NULL, NULL);
    /* fold ROOT_S truncated begin: J/L/R for all v; T only for B states */
    trckpt_tr_root_contrib(&cx, v, imx->Jdp[v], imx->Ldp[v], imx->Rdp[v], &J0, &L0, &R0);
    if (cm->sttype[v] == B_st && fill_T && cx.Tv[v] && cx.Tv[0]) {
      if (L >= cx.jmin[v] && L <= cx.jmax[v]) {
        int jpv = L - cx.jmin[v];
        if (L >= hd_min(cp9b, v, jpv) && L <= hd_max(cp9b, v, jpv)) {
          int Lpv = L - hd_min(cp9b, v, jpv);
          float trp = cx.g_pty[v];
          if (NOT_IMPOSSIBLE(trp)) T0 = FLogsum(T0, imx->Tdp[v][jpv][Lpv] + trp);
        }
      }
    }
  }
  /* deposit ROOT_S accumulators */
  if (cx.Jv[0])            imx->Jdp[0][jp_0][Lp_0] = J0;
  if (cx.Lv[0] && fill_L)  imx->Ldp[0][jp_0][Lp_0] = L0;
  if (cx.Rv[0] && fill_R)  imx->Rdp[0][jp_0][Lp_0] = R0;
  if (cx.Tv[0] && fill_T)  imx->Tdp[0][jp_0][Lp_0] = T0;
  Z = (preset_mode==TRMODE_J) ? J0 : (preset_mode==TRMODE_L) ? L0 : (preset_mode==TRMODE_R) ? R0 : T0;

  /* R-L.5a: materialize the real (unbanded) Inside EL deck imx->{J,L,R}dp[cm->M],
   * mirrors cm_PinPostAlignHB:2291-2299 (rung-3 non-trunc) -- cm_TrPosteriorHB()
   * reads this deck directly, so it must be real, not the checkpointed engine's
   * elbeta/elalpha side-channel shortcut.  The v->EL escape-then-self-loop score
   * is mode-independent (el_selfsc*d); per-mode only in which deck needs it. */
  if (cx.have_el) {
    int j, d;
    if (cx.Jv[M])            for (j = 0; j <= L; j++) for (d = 0; d <= j; d++) imx->Jdp[M][j][d] = cx.el_selfsc * d;
    if (fill_L && cx.Lv[M])  for (j = 0; j <= L; j++) for (d = 0; d <= j; d++) imx->Ldp[M][j][d] = cx.el_selfsc * d;
    if (fill_R && cx.Rv[M])  for (j = 0; j <= L; j++) for (d = 0; d <= j; d++) imx->Rdp[M][j][d] = cx.el_selfsc * d;
  }

  /* ---- OUTSIDE into omx ---- */
  if (omx->Jncells_valid > 0)           esl_vec_FSet(omx->Jdp_mem, omx->Jncells_valid, IMPOSSIBLE);
  if (omx->Lncells_valid > 0 && fill_L) esl_vec_FSet(omx->Ldp_mem, omx->Lncells_valid, IMPOSSIBLE);
  if (omx->Rncells_valid > 0 && fill_R) esl_vec_FSet(omx->Rdp_mem, omx->Rncells_valid, IMPOSSIBLE);
  if (omx->Tncells_valid > 0 && fill_T) esl_vec_FSet(omx->Tdp_mem, omx->Tncells_valid, IMPOSSIBLE);
  /* ROOT_S seed: a full alignment in the resolved mode is outside ROOT_S[L][L] */
  if      (preset_mode == TRMODE_J && cx.Jv[0]) omx->Jdp[0][jp_0][Lp_0] = 0.;
  else if (preset_mode == TRMODE_L && cx.Lv[0]) omx->Ldp[0][jp_0][Lp_0] = 0.;
  else if (preset_mode == TRMODE_R && cx.Rv[0]) omx->Rdp[0][jp_0][Lp_0] = 0.;
  else if (preset_mode == TRMODE_T && cx.Tv[0]) omx->Tdp[0][jp_0][Lp_0] = 0.;
  /* R-L.5a: allocate the banded Outside EL accumulator decks BEFORE the sweep --
   * trckpt_tr_outside_deck / pin_tr_outside_Bchild write v->EL contributions
   * into these unconditionally whenever cx->have_el (mirror cm_CheckptTrAlignHB's
   * Step B setup, cm_dpalign_trunc.c:3076-3094). */
  if (cx.have_el) {
    if (cx.Jv[M]) {
      ESL_ALLOC(cx.Jeldmax, sizeof(int) * (L+1));
      trckpt_el_compute_dmax(&cx, TRMODE_J, cx.Jeldmax);
      cx.Jelbeta = trckpt_el_deck_alloc(&cx, cx.Jeldmax);
    }
    if (fill_L && cx.Lv[M]) {
      ESL_ALLOC(cx.Leldmax, sizeof(int) * (L+1));
      trckpt_el_compute_dmax(&cx, TRMODE_L, cx.Leldmax);
      cx.Lelbeta = trckpt_el_deck_alloc(&cx, cx.Leldmax);
    }
    if (fill_R && cx.Rv[M]) {
      ESL_ALLOC(cx.Reldmax, sizeof(int) * (L+1));
      trckpt_el_compute_dmax(&cx, TRMODE_R, cx.Reldmax);
      cx.Relbeta = trckpt_el_deck_alloc(&cx, cx.Reldmax);
    }
  }
  for (v = 1; v < M; v++) {
    if (cm->stid[v] == BEGL_S || cm->stid[v] == BEGR_S)
      pin_tr_outside_Bchild(&cx, v, omx->Jdp, omx->Ldp, omx->Rdp, omx->Tdp,
                                    imx->Jdp, imx->Ldp, imx->Rdp, imx->Tdp);
    else
      trckpt_tr_outside_deck(&cx, v, omx->Jdp, omx->Ldp, omx->Rdp);
  }
  trckpt_io_free(&cx); /* the IL/IR scratch is not used after the last Inside/Outside deck */
  /* R-L.5a: EL self-transition, then materialize the real Outside EL deck
   * omx->{J,L,R}dp[cm->M] from the accumulated elbeta (mirror cm_PinPostAlignHB:
   * 2313-2325, 3x per mode).  omx->{J,L,R}dp_mem was already IMPOSSIBLE-filled
   * above (includes the M-deck cells), so only banded cells need writing. */
  if (cx.have_el) {
    int j, d;
    if (cx.Jelbeta) {
      for (j = L; j >= 1; j--) {
        if (cx.Jeldmax[j] < 1) continue;
        for (d = cx.Jeldmax[j]-1; d >= 0; d--)
          cx.Jelbeta[j][d] = FLogsum(cx.Jelbeta[j][d], (cx.Jelbeta[j][d+1] + cx.el_selfsc));
      }
      for (j = 0; j <= L; j++) if (cx.Jeldmax[j] >= 0) for (d = 0; d <= cx.Jeldmax[j]; d++) omx->Jdp[M][j][d] = cx.Jelbeta[j][d];
      trckpt_el_deck_free(&cx, cx.Jeldmax, cx.Jelbeta); cx.Jelbeta = NULL;
    }
    if (cx.Lelbeta) {
      for (j = L; j >= 1; j--) {
        if (cx.Leldmax[j] < 1) continue;
        for (d = cx.Leldmax[j]-1; d >= 0; d--)
          cx.Lelbeta[j][d] = FLogsum(cx.Lelbeta[j][d], (cx.Lelbeta[j][d+1] + cx.el_selfsc));
      }
      for (j = 0; j <= L; j++) if (cx.Leldmax[j] >= 0) for (d = 0; d <= cx.Leldmax[j]; d++) omx->Ldp[M][j][d] = cx.Lelbeta[j][d];
      trckpt_el_deck_free(&cx, cx.Leldmax, cx.Lelbeta); cx.Lelbeta = NULL;
    }
    if (cx.Relbeta) {
      for (j = L; j >= 1; j--) {
        if (cx.Reldmax[j] < 1) continue;
        for (d = cx.Reldmax[j]-1; d >= 0; d--)
          cx.Relbeta[j][d] = FLogsum(cx.Relbeta[j][d], (cx.Relbeta[j][d+1] + cx.el_selfsc));
      }
      for (j = 0; j <= L; j++) if (cx.Reldmax[j] >= 0) for (d = 0; d <= cx.Reldmax[j]; d++) omx->Rdp[M][j][d] = cx.Relbeta[j][d];
      trckpt_el_deck_free(&cx, cx.Reldmax, cx.Relbeta); cx.Relbeta = NULL;
    }
  }

  /* ---- stock Posterior + Emitter ---- */
  if ((status = cm_TrPosteriorHB(cm, errbuf, L, size_limit, preset_mode, imx, omx, omx)) != eslOK) goto ERROR;
  if ((status = cm_TrEmitterPosteriorHB(cm, errbuf, L, size_limit, preset_mode, FALSE, omx, emit_mx)) != eslOK) goto ERROR;

  if (ret_sc)   *ret_sc   = Z;
  if (ret_mode) *ret_mode = preset_mode;

  cm_tr_hb_mx_Destroy(imx);
  cm_tr_hb_mx_Destroy(omx);
  if (cx.deck_nc)  free(cx.deck_nc);
  if (cx.ilsc) free(cx.ilsc);
  trckpt_io_free(&cx);
  if (cx.ilsh) free(cx.ilsh);
  if (cx.deck_njr) free(cx.deck_njr);
  if (cx.Jeldmax)  free(cx.Jeldmax);
  if (cx.Leldmax)  free(cx.Leldmax);
  if (cx.Reldmax)  free(cx.Reldmax);
  return eslOK;

 ERROR:
  if (imx) cm_tr_hb_mx_Destroy(imx);
  if (omx) cm_tr_hb_mx_Destroy(omx);
  if (cx.deck_nc)  free(cx.deck_nc);
  if (cx.ilsc) free(cx.ilsc);
  trckpt_io_free(&cx);
  if (cx.ilsh) free(cx.ilsh);
  if (cx.deck_njr) free(cx.deck_njr);
  if (cx.Jelbeta)  trckpt_el_deck_free(&cx, cx.Jeldmax, cx.Jelbeta);
  if (cx.Lelbeta)  trckpt_el_deck_free(&cx, cx.Leldmax, cx.Lelbeta);
  if (cx.Relbeta)  trckpt_el_deck_free(&cx, cx.Reldmax, cx.Relbeta);
  if (cx.Jeldmax)  free(cx.Jeldmax);
  if (cx.Leldmax)  free(cx.Leldmax);
  if (cx.Reldmax)  free(cx.Reldmax);
  return status;
}

/* Function: cm_CheckptTrPostAlignHB()
 *           EPN 2026 [brief 26_0610-054, rung R4.2b]
 *
 * Purpose:  sqrt(M)-memory PINNED truncated structured (bps>0) posterior -- the
 *           R4.2b memory deliverable.  Same result (Z + every emit_mx cell) as
 *           the full-storage cm_PinTrPostAlignHB() (R4.2a), but with a
 *           sqrt(M)-bounded CM-DP working set per bifurcation-free chain
 *           (tree-of-chains), instead of two full CM_TR_HB_MX.
 *
 *           This is the truncated analogue of rung-3's cm_CheckptPostAlignHB()
 *           (brief 26_0610-038, "global two-pass" tree-of-chains).  The bps=0 truncated
 *           checkpoint scaffolding (cm_CheckptTrAlignHB, 3-mode STEP A/B) is
 *           merged with 038's bifurcation machinery:
 *
 *             STEP A : checkpointed truncated Inside (descending) -> J0/L0/R0/T0
 *                      root accumulators + Z + per-mode sqrt(M) seed decks +
 *                      retained chain roots.  B states use pin_tr_inside_B()
 *                      reading their child roots; the begin-scalar T fold is
 *                      done at each B (the B's T plane is transient).  Delta
 *                      (child reach) EXCLUDES B and E (037 §9).
 *             STEP B : checkpointed Outside (ascending block sweep) + per-mode
 *                      fused posterior into emit_mx.  BEGL_S/BEGR_S use
 *                      pin_tr_outside_Bchild() (parent B-beta + sibling Inside
 *                      root); Delta_p (parent reach) EXCLUDES BEGL_S/BEGR_S
 *                      (their parent is a far B); B-betas are not auto-freed by
 *                      the linear rule; bounded co-floor reclaim keyed on the
 *                      higher-indexed sibling (the model does NOT guarantee
 *                      BEGL<BEGR) frees parent B-beta + both child Inside roots
 *                      (caps the co-floor at O(tree depth)).  The fused fold is
 *                      the inline per-mode form of cm_TrEmitterPosteriorHB step
 *                      1 (leftwise MP/ML/IL -> J/Ll_pp; rightwise MP/MR/IR ->
 *                      J/Rr_pp), then steps 2 (normalize) + 3 (MATP merge).
 *
 *           Byte-exact vs cm_PinTrPostAlignHB() by construction: identical deck
 *           recurrences (trckpt_tr_inside_deck / trckpt_tr_outside_deck /
 *           pin_tr_inside_B / pin_tr_outside_Bchild) and identical FLogsum /
 *           normalization order; only deck STORAGE differs (allocation-only).
 *           Modes filled globally per cm_TrFillFromMode(preset_mode), exactly
 *           as R4.2a (J: J only; L: J+L; R: J+R; T: J+L+R + T at B states).
 *
 *           GLOBAL, no local ends (gates run -g).  cm->cp9b must hold valid
 *           truncated bands.  preset_mode is the D&C parse's resolved mode.
 *
 *           <fl_bonus> is the full-length bonus the caller used to choose
 *           <preset_mode> (cm_tr_FullLengthBonus(); 0. if the mode was not
 *           chosen here): for J mode *ret_sc is then logsum(JFL + fl_bonus,
 *           JO) over full-length / other entries. Posteriors use Z.
 *
 * Returns:  <eslOK> on success; fills <emit_mx>, *ret_sc = Inside Z (bits),
 *           *ret_mode = preset_mode.
 */
int
cm_CheckptTrPostAlignHB(CM_t *cm, char *errbuf, ESL_DSQ *dsq, int L, float size_limit,
                        char preset_mode, int pass_idx, CM_TR_HB_EMIT_MX *emit_mx,
                        int *bkind, int *kpin, char *bbmode, char *blmode, char *brmode,
                        float fl_bonus, float *ret_sc, char *ret_mode)
{
  int      status;
  TR_CKPT_CTX cx;
  CP9Bands_t *cp9b = cm->cp9b;
  int      M = cm->M;
  int      v, k;
  int      pty_idx;
  int      fill_L, fill_R, fill_T;
  float    J0 = IMPOSSIBLE, L0 = IMPOSSIBLE, R0 = IMPOSSIBLE, T0 = IMPOSSIBLE;
  float    Z;
  float    Jfl = IMPOSSIBLE, Jo = IMPOSSIBLE; /* J root sums over full-length entries / all other J entries (only if fl_bonus != 0.) */
  float ***JA = NULL, ***LA = NULL, ***RA = NULL, ***TAtmp = NULL;
  float ***Jba = NULL, ***Lba = NULL, ***Rba = NULL;
  float ***Jbb = NULL, ***Lbb = NULL, ***Rbb = NULL;

  if (emit_mx == NULL) ESL_FAIL(eslEINCOMPAT, errbuf, "cm_CheckptTrPostAlignHB(): emit_mx is NULL");
  if (cm->trp == NULL) ESL_FAIL(eslEINCOMPAT, errbuf, "cm_CheckptTrPostAlignHB(): cm->trp is NULL");
  if ((pty_idx = cm_tr_penalties_IdxForPass(pass_idx)) == -1) ESL_FAIL(eslEINCOMPAT, errbuf, "cm_CheckptTrPostAlignHB(): bad pass_idx %d", pass_idx);
  if (preset_mode != TRMODE_J && preset_mode != TRMODE_L && preset_mode != TRMODE_R && preset_mode != TRMODE_T)
    ESL_FAIL(eslEINCOMPAT, errbuf, "cm_CheckptTrPostAlignHB(): preset_mode must be resolved (J/L/R/T)");
  if ((status = cm_TrFillFromMode(preset_mode, &fill_L, &fill_R, &fill_T)) != eslOK) return status;

  /* per-call context (mirror cm_PinTrPostAlignHB) */
  cx.cm = cm; cx.dsq = dsq; cx.L = L; cx.M = M;
  cx.jmin = cm->cp9b->jmin;  cx.jmax = cm->cp9b->jmax;
  cx.imin = cm->cp9b->imin;  cx.imax = cm->cp9b->imax;
  cx.hdmin = cm->cp9b->hdmin; cx.hdmax = cm->cp9b->hdmax;
  cx.Jv = cm->cp9b->Jvalid; cx.Lv = cm->cp9b->Lvalid; cx.Rv = cm->cp9b->Rvalid; cx.Tv = cm->cp9b->Tvalid;
  /* R-L.5a: select the local- vs global-begin truncation penalty table
   * (mirror cm_CheckptTrAlignHB:2954) -- was unconditionally g_ptyAA. */
  cx.g_pty = (cm->flags & CMH_LOCAL_BEGIN) ? cm->trp->l_ptyAA[pty_idx] : cm->trp->g_ptyAA[pty_idx];
  cx.preset_mode = preset_mode;
  cx.fill_L = fill_L; cx.fill_R = fill_R; cx.fill_T = fill_T;
  cx.Jl_pp = cx.Ll_pp = cx.Jr_pp = cx.Rr_pp = NULL;
  cx.cur_bytes = cx.peak_bytes = 0;
  cx.deck_nc = NULL; cx.deck_njr = NULL; cx.ilsc = NULL; cx.ilsh = NULL; cx.ioterm = NULL; cx.ioptr = NULL; cx.ioint = NULL; cx.io_vhdn = NULL; cx.io_vhdx = NULL; cx.io_bytes = 0;
  cx.bkind = bkind; cx.kpin = kpin; cx.bbmode = bbmode; cx.blmode = blmode; cx.brmode = brmode;
  /* R-L.5a: EL fields were previously left completely uninitialized (undefined-
   * behavior risk: trckpt_tr_inside_deck/trckpt_tr_outside_deck read cx->have_el
   * unconditionally).  Defensive init + real wiring, mirrors cm_CheckptTrAlignHB's
   * setup (cm_dpalign_trunc.c:2960-2967). */
  cx.have_el   = (cm->flags & CMH_LOCAL_END) ? TRUE : FALSE;
  cx.el_selfsc = cm->el_selfsc;
  cx.el_esc = NULL; cx.el_endsc = IMPOSSIBLE;
  cx.Jeldmax = cx.Leldmax = cx.Reldmax = NULL;
  cx.Jelbeta = cx.Lelbeta = cx.Relbeta = NULL;
  cx.Jelalpha = cx.Lelalpha = cx.Relalpha = NULL;

  if (cx.jmin[0] > L || cx.jmax[0] < L) ESL_FAIL(eslEINCOMPAT, errbuf, "cm_CheckptTrPostAlignHB(): L (%d) outside ROOT_S j band [%d..%d]", L, cx.jmin[0], cx.jmax[0]);
  int jp_0 = L - cx.jmin[0];
  if (hd_min(cp9b, 0, jp_0) > L || hd_max(cp9b, 0, jp_0) < L) ESL_FAIL(eslEINCOMPAT, errbuf, "cm_CheckptTrPostAlignHB(): L (%d) outside ROOT_S d band", L);

  /* deck geometry + linear child/parent reach (B-aware, per 038) */
  ESL_ALLOC(cx.deck_nc,  sizeof(int64_t) * M);
  ESL_ALLOC(cx.deck_njr, sizeof(int)     * M);
  int Delta = 0, Delta_p = 0;
  for (v = 0; v < M; v++) {
    int njr = cx.jmax[v] - cx.jmin[v] + 1; if (njr < 0) njr = 0;
    cx.deck_njr[v] = njr;
    int64_t nc = 0; int jp;
    for (jp = 0; jp < njr; jp++) { int w = hd_max(cp9b, v, jp)-hd_min(cp9b, v, jp)+1; if (w>0) nc += w; }
    cx.deck_nc[v] = nc;
    /* child reach: skip B (cnum[B] = BEGR index, not a count) and E */
    if (cm->sttype[v] != E_st && cm->sttype[v] != B_st) {
      int ymax = cm->cfirst[v] + cm->cnum[v] - 1;
      if (ymax - v > Delta) Delta = ymax - v;
    }
    /* parent reach: skip B-parent edges (only BEGL_S/BEGR_S have a B parent) */
    if (cm->pnum[v] > 0 && cm->stid[v] != BEGL_S && cm->stid[v] != BEGR_S) {
      int ymin_par = cm->plast[v] - cm->pnum[v] + 1;
      if (v - ymin_par > Delta_p) Delta_p = v - ymin_par;
    }
  }
  int B = (int) (sqrt((double)M) + 0.5); if (B < 1) B = 1;

  /* ============================================================= */
  /* STEP A: checkpointed truncated Inside -> J0/L0/R0/T0 + seeds  */
  /* ============================================================= */
  ESL_ALLOC(JA,    sizeof(float**) * M); ESL_ALLOC(LA,    sizeof(float**) * M);
  ESL_ALLOC(RA,    sizeof(float**) * M); ESL_ALLOC(TAtmp, sizeof(float**) * M);
  for (v = 0; v < M; v++) { JA[v] = LA[v] = RA[v] = TAtmp[v] = NULL; }
  for (v = M-1; v >= 1; v--) {
    if (cx.Jv[v])               JA[v] = trckpt_deck_alloc(&cx, v);
    if (cx.Lv[v] && fill_L)     LA[v] = trckpt_deck_alloc(&cx, v);
    if (cx.Rv[v] && fill_R)     RA[v] = trckpt_deck_alloc(&cx, v);
    if (cm->sttype[v] == B_st) {
      if (cx.Tv[v] && fill_T)   TAtmp[v] = trckpt_deck_alloc(&cx, v);
      pin_tr_inside_B(&cx, v, JA, LA, RA, TAtmp, NULL, NULL, NULL, NULL);
    } else {
      trckpt_tr_inside_deck(&cx, v, JA, LA, RA, NULL, NULL, NULL);
    }
    /* fold ROOT_S truncated begin: J/L/R for all v; T only for B states */
    trckpt_tr_root_contrib(&cx, v, JA[v], LA[v], RA[v], &J0, &L0, &R0);
    if (fl_bonus != 0. && preset_mode == TRMODE_J) { /* split the J root sum for the reported score; L/R contributions discarded */
      float dL = IMPOSSIBLE, dR = IMPOSSIBLE;
      trckpt_tr_root_contrib(&cx, v, JA[v], LA[v], RA[v], cm_tr_IsFullLengthEntry(cm, v) ? &Jfl : &Jo, &dL, &dR);
    }
    if (cm->sttype[v] == B_st && fill_T && cx.Tv[v] && cx.Tv[0]) {
      if (L >= cx.jmin[v] && L <= cx.jmax[v]) {
        int jpv = L - cx.jmin[v];
        if (L >= hd_min(cp9b, v, jpv) && L <= hd_max(cp9b, v, jpv)) {
          int Lpv = L - hd_min(cp9b, v, jpv);
          float trp = cx.g_pty[v];
          if (NOT_IMPOSSIBLE(trp)) T0 = FLogsum(T0, TAtmp[v][jpv][Lpv] + trp);
        }
      }
    }
    /* the B T-plane is consumed by the T0 fold only -> free immediately */
    if (TAtmp[v]) { trckpt_deck_free(&cx, v, TAtmp[v]); TAtmp[v] = NULL; }
    /* linear reclaim: free index y=v+Delta unless chain root or checkpoint seed */
    int y = v + Delta;
    if (y < M) {
      int is_root = (cm->stid[y] == ROOT_S || cm->stid[y] == BEGL_S || cm->stid[y] == BEGR_S);
      if (! is_root) {
        int keep = ((y % B) < Delta);
        if (! keep) {
          if (JA[y]) { trckpt_deck_free(&cx, y, JA[y]); JA[y] = NULL; }
          if (LA[y]) { trckpt_deck_free(&cx, y, LA[y]); LA[y] = NULL; }
          if (RA[y]) { trckpt_deck_free(&cx, y, RA[y]); RA[y] = NULL; }
        }
      }
    }
  }
  Z = (preset_mode==TRMODE_J) ? J0 : (preset_mode==TRMODE_L) ? L0 : (preset_mode==TRMODE_R) ? R0 : T0;

  /* ============================================================= */
  /* STEP B: checkpointed Outside + per-mode fused posterior        */
  /* ============================================================= */
  if ((status = cm_tr_hb_emit_mx_GrowTo(cm, emit_mx, errbuf, cm->cp9b, L, size_limit)) != eslOK) goto ERROR;
  esl_vec_FSet(emit_mx->Jl_pp_mem, emit_mx->l_ncells_valid, IMPOSSIBLE);
  if (fill_L) esl_vec_FSet(emit_mx->Ll_pp_mem, emit_mx->l_ncells_valid, IMPOSSIBLE);
  esl_vec_FSet(emit_mx->Jr_pp_mem, emit_mx->r_ncells_valid, IMPOSSIBLE);
  if (fill_R) esl_vec_FSet(emit_mx->Rr_pp_mem, emit_mx->r_ncells_valid, IMPOSSIBLE);
  cx.Jl_pp = emit_mx->Jl_pp; cx.Ll_pp = emit_mx->Ll_pp;
  cx.Jr_pp = emit_mx->Jr_pp; cx.Rr_pp = emit_mx->Rr_pp;

  /* R-L.5a: allocate the banded Outside EL accumulator decks BEFORE the block
   * sweep -- trckpt_tr_outside_deck / pin_tr_outside_Bchild write v->EL
   * contributions into these unconditionally whenever cx->have_el (mirror
   * cm_CheckptTrAlignHB's Step B setup, cm_dpalign_trunc.c:3076-3094); they
   * persist across every block (accumulating over the WHOLE v=1..M-1 sweep). */
  if (cx.have_el) {
    if (cx.Jv[M]) {
      ESL_ALLOC(cx.Jeldmax, sizeof(int) * (L+1));
      trckpt_el_compute_dmax(&cx, TRMODE_J, cx.Jeldmax);
      cx.Jelbeta = trckpt_el_deck_alloc(&cx, cx.Jeldmax);
    }
    if (fill_L && cx.Lv[M]) {
      ESL_ALLOC(cx.Leldmax, sizeof(int) * (L+1));
      trckpt_el_compute_dmax(&cx, TRMODE_L, cx.Leldmax);
      cx.Lelbeta = trckpt_el_deck_alloc(&cx, cx.Leldmax);
    }
    if (fill_R && cx.Rv[M]) {
      ESL_ALLOC(cx.Reldmax, sizeof(int) * (L+1));
      trckpt_el_compute_dmax(&cx, TRMODE_R, cx.Reldmax);
      cx.Relbeta = trckpt_el_deck_alloc(&cx, cx.Reldmax);
    }
  }

  ESL_ALLOC(Jba, sizeof(float**) * M); ESL_ALLOC(Lba, sizeof(float**) * M); ESL_ALLOC(Rba, sizeof(float**) * M);
  ESL_ALLOC(Jbb, sizeof(float**) * M); ESL_ALLOC(Lbb, sizeof(float**) * M); ESL_ALLOC(Rbb, sizeof(float**) * M);
  for (v = 0; v < M; v++) { Jba[v]=Lba[v]=Rba[v]=Jbb[v]=Lbb[v]=Rbb[v]=NULL; }

  int nblocks = (M + B - 1) / B;
  for (k = 0; k < nblocks; k++) {
    int lo = k * B;
    int hi = ESL_MIN((k+1)*B - 1, M-1);
    /* recompute inside alpha for [lo..hi], descending; children in-block (Jba)
     * or retained roots/seeds (JA).  B reads its child roots from JA.          */
    for (v = hi; v >= lo; v--) {
      if (v == 0) continue;
      if (cx.Jv[v])           Jba[v] = trckpt_deck_alloc(&cx, v);
      if (cx.Lv[v] && fill_L) Lba[v] = trckpt_deck_alloc(&cx, v);
      if (cx.Rv[v] && fill_R) Rba[v] = trckpt_deck_alloc(&cx, v);
      if (cm->sttype[v] == B_st) pin_tr_inside_B(&cx, v, Jba, Lba, Rba, NULL, JA, LA, RA, NULL);
      else                       trckpt_tr_inside_deck(&cx, v, Jba, Lba, Rba, JA, LA, RA);
    }
    /* outside ascending; fold posterior; free alpha + spent betas/roots as we go */
    for (v = lo; v <= hi; v++) {
      if (v == 0) continue;
      int st = cm->sttype[v];
      if (cx.Jv[v])           Jbb[v] = trckpt_deck_alloc(&cx, v);
      if (cx.Lv[v] && fill_L) Lbb[v] = trckpt_deck_alloc(&cx, v);
      if (cx.Rv[v] && fill_R) Rbb[v] = trckpt_deck_alloc(&cx, v);
      if (cm->stid[v] == BEGL_S || cm->stid[v] == BEGR_S)
        pin_tr_outside_Bchild(&cx, v, Jbb, Lbb, Rbb, NULL, JA, LA, RA, NULL);
      else
        trckpt_tr_outside_deck(&cx, v, Jbb, Lbb, Rbb);

      /* --- per-mode fused posterior (mirror cm_TrEmitterPosteriorHB step 1) --- */
      if (st==MP_st || st==ML_st || st==IL_st) { /* leftwise emitter -> Jl_pp/Ll_pp */
        int j;
        for (j = cx.jmin[v]; j <= cx.jmax[v]; j++) {
          int jp = j - cx.jmin[v]; int d;
          for (d = hd_min(cp9b, v, jp); d <= hd_max(cp9b, v, jp); d++) {
            int dp = d - hd_min(cp9b, v, jp);
            int i  = j - d + 1;
            int ip = i - cx.imin[v];
            if (cx.Jv[v])           emit_mx->Jl_pp[v][ip] = FLogsum(emit_mx->Jl_pp[v][ip], Jba[v][jp][dp] + Jbb[v][jp][dp] - Z);
            if (cx.Lv[v] && fill_L) emit_mx->Ll_pp[v][ip] = FLogsum(emit_mx->Ll_pp[v][ip], Lba[v][jp][dp] + Lbb[v][jp][dp] - Z);
          }
        }
      }
      if (st==MP_st || st==MR_st || st==IR_st) { /* rightwise emitter -> Jr_pp/Rr_pp */
        int j;
        for (j = cx.jmin[v]; j <= cx.jmax[v]; j++) {
          int jp = j - cx.jmin[v]; int d;
          if (cx.Jv[v]) {
            emit_mx->Jr_pp[v][jp] = IMPOSSIBLE; /* no peel: on an empty d-band row (hd_min > hd_max) [jp][0] is the next row's first cell */
            for (d = hd_min(cp9b, v, jp); d <= hd_max(cp9b, v, jp); d++) { int dp=d-hd_min(cp9b, v, jp);
              emit_mx->Jr_pp[v][jp] = FLogsum(emit_mx->Jr_pp[v][jp], Jba[v][jp][dp] + Jbb[v][jp][dp] - Z); }
          }
          if (cx.Rv[v] && fill_R) {
            emit_mx->Rr_pp[v][jp] = IMPOSSIBLE; /* no peel: on an empty d-band row (hd_min > hd_max) [jp][0] is the next row's first cell */
            for (d = hd_min(cp9b, v, jp); d <= hd_max(cp9b, v, jp); d++) { int dp=d-hd_min(cp9b, v, jp);
              emit_mx->Rr_pp[v][jp] = FLogsum(emit_mx->Rr_pp[v][jp], Rba[v][jp][dp] + Rbb[v][jp][dp] - Z); }
          }
        }
      }

      /* free this state's recomputed alpha */
      if (Jba[v]) { trckpt_deck_free(&cx, v, Jba[v]); Jba[v]=NULL; }
      if (Lba[v]) { trckpt_deck_free(&cx, v, Lba[v]); Lba[v]=NULL; }
      if (Rba[v]) { trckpt_deck_free(&cx, v, Rba[v]); Rba[v]=NULL; }
      /* free a non-B beta now out of linear parent reach */
      int old = v - Delta_p - 1;
      if (old >= 0 && cm->sttype[old] != B_st) {
        if (Jbb[old]) { trckpt_deck_free(&cx, old, Jbb[old]); Jbb[old]=NULL; }
        if (Lbb[old]) { trckpt_deck_free(&cx, old, Lbb[old]); Lbb[old]=NULL; }
        if (Rbb[old]) { trckpt_deck_free(&cx, old, Rbb[old]); Rbb[old]=NULL; }
      }
      /* bounded co-floor reclaim: once BOTH child chains of a bifurcation have
       * had their root-state Outside computed, the parent B-beta + both child
       * Inside roots have had their last read.  Trigger on the higher-indexed
       * sibling (the model does NOT guarantee BEGL<BEGR -- 038 gotcha). */
      if (cm->stid[v] == BEGL_S || cm->stid[v] == BEGR_S) {
        int yB   = cm->plast[v];   /* parent bifurcation               */
        int begl = cm->cfirst[yB]; /* left  child Inside root          */
        int begr = cm->cnum[yB];   /* right child Inside root (cnum=idx)*/
        int second = (begl > begr) ? begl : begr;
        if (v == second) {
          if (Jbb[yB])   { trckpt_deck_free(&cx, yB,   Jbb[yB]);   Jbb[yB]=NULL; }
          if (Lbb[yB])   { trckpt_deck_free(&cx, yB,   Lbb[yB]);   Lbb[yB]=NULL; }
          if (Rbb[yB])   { trckpt_deck_free(&cx, yB,   Rbb[yB]);   Rbb[yB]=NULL; }
          if (JA[begl])  { trckpt_deck_free(&cx, begl, JA[begl]);  JA[begl]=NULL; }
          if (LA[begl])  { trckpt_deck_free(&cx, begl, LA[begl]);  LA[begl]=NULL; }
          if (RA[begl])  { trckpt_deck_free(&cx, begl, RA[begl]);  RA[begl]=NULL; }
          if (JA[begr])  { trckpt_deck_free(&cx, begr, JA[begr]);  JA[begr]=NULL; }
          if (LA[begr])  { trckpt_deck_free(&cx, begr, LA[begr]);  LA[begr]=NULL; }
          if (RA[begr])  { trckpt_deck_free(&cx, begr, RA[begr]);  RA[begr]=NULL; }
        }
      }
    }
  }
  trckpt_io_free(&cx); /* the IL/IR scratch is not used after the last Inside/Outside deck */
  for (v = 0; v < M; v++) {
    if (Jbb[v]) { trckpt_deck_free(&cx, v, Jbb[v]); Jbb[v]=NULL; }
    if (Lbb[v]) { trckpt_deck_free(&cx, v, Lbb[v]); Lbb[v]=NULL; }
    if (Rbb[v]) { trckpt_deck_free(&cx, v, Rbb[v]); Rbb[v]=NULL; }
  }

  /* R-L.5a EmitterPosterior step 1 (EL), per mode: the EL->EL self-transition
   * over the accumulated el{J,L,R}beta, then fold into {Jl,Ll,Rr}_pp[cm->M]
   * (1-D).  Mirrors cm_CheckptTrAlignHB's Step-B EL tail (cm_dpalign_trunc.c
   * ~3176-3220) exactly. */
  if (cx.have_el) {
    int j, d;
    if (cx.Jv[M]) {
      for (j = L; j >= 1; j--) {
        if (cx.Jeldmax[j] < 1) continue;
        for (d = cx.Jeldmax[j]-1; d >= 0; d--)
          cx.Jelbeta[j][d] = FLogsum(cx.Jelbeta[j][d], (cx.Jelbeta[j][d+1] + cx.el_selfsc));
      }
      for (j = 1; j <= L; j++) {
        int dx = (cx.Jeldmax[j] < j) ? cx.Jeldmax[j] : j;
        int i = j;
        for (d = 1; d <= dx; d++, i--)
          emit_mx->Jl_pp[M][i] = FLogsum(emit_mx->Jl_pp[M][i], (cx.el_selfsc * d) + cx.Jelbeta[j][d] - Z);
      }
    }
    if (cx.Jelbeta) { trckpt_el_deck_free(&cx, cx.Jeldmax, cx.Jelbeta); cx.Jelbeta = NULL; }
    if (fill_L && cx.Lv[M]) {
      for (j = L; j >= 1; j--) {
        if (cx.Leldmax[j] < 1) continue;
        for (d = cx.Leldmax[j]-1; d >= 0; d--)
          cx.Lelbeta[j][d] = FLogsum(cx.Lelbeta[j][d], (cx.Lelbeta[j][d+1] + cx.el_selfsc));
      }
      for (j = 1; j <= L; j++) {
        int dx = (cx.Leldmax[j] < j) ? cx.Leldmax[j] : j;
        int i = j;
        for (d = 1; d <= dx; d++, i--)
          emit_mx->Ll_pp[M][i] = FLogsum(emit_mx->Ll_pp[M][i], (cx.el_selfsc * d) + cx.Lelbeta[j][d] - Z);
      }
    }
    if (cx.Lelbeta) { trckpt_el_deck_free(&cx, cx.Leldmax, cx.Lelbeta); cx.Lelbeta = NULL; }
    if (fill_R && cx.Rv[M]) {
      for (j = L; j >= 1; j--) {
        if (cx.Reldmax[j] < 1) continue;
        for (d = cx.Reldmax[j]-1; d >= 0; d--)
          cx.Relbeta[j][d] = FLogsum(cx.Relbeta[j][d], (cx.Relbeta[j][d+1] + cx.el_selfsc));
      }
      for (j = 1; j <= L; j++) {
        int dx = (cx.Reldmax[j] < j) ? cx.Reldmax[j] : j;
        int i = j;
        for (d = 1; d <= dx; d++, i--)
          emit_mx->Rr_pp[M][i] = FLogsum(emit_mx->Rr_pp[M][i], (cx.el_selfsc * d) + cx.Relbeta[j][d] - Z);
      }
    }
    if (cx.Relbeta) { trckpt_el_deck_free(&cx, cx.Reldmax, cx.Relbeta); cx.Relbeta = NULL; }
  }

  /* EmitterPosterior step 2: sum + normalize (mirror stock order: per v, Jl, Ll,
   * Jr, Rr, THEN EL last -- cm_TrEmitterPosteriorHB:12238-12290). */
  esl_vec_FSet(emit_mx->sum, (L+1), IMPOSSIBLE);
  for (v = 0; v < M; v++) {
    if (emit_mx->Jl_pp[v] && cx.Jv[v])             { int in=ESL_MAX(cx.imin[v],1), ix=ESL_MIN(cx.imax[v],L); int i; for(i=in;i<=ix;i++){int ip=i-cx.imin[v]; emit_mx->sum[i]=FLogsum(emit_mx->sum[i],emit_mx->Jl_pp[v][ip]);} }
    if (emit_mx->Ll_pp[v] && cx.Lv[v] && fill_L)   { int in=ESL_MAX(cx.imin[v],1), ix=ESL_MIN(cx.imax[v],L); int i; for(i=in;i<=ix;i++){int ip=i-cx.imin[v]; emit_mx->sum[i]=FLogsum(emit_mx->sum[i],emit_mx->Ll_pp[v][ip]);} }
    if (emit_mx->Jr_pp[v] && cx.Jv[v])             { int jn=ESL_MAX(cx.jmin[v],1), jx=ESL_MIN(cx.jmax[v],L); int j; for(j=jn;j<=jx;j++){int jp=j-cx.jmin[v]; emit_mx->sum[j]=FLogsum(emit_mx->sum[j],emit_mx->Jr_pp[v][jp]);} }
    if (emit_mx->Rr_pp[v] && cx.Rv[v] && fill_R)   { int jn=ESL_MAX(cx.jmin[v],1), jx=ESL_MIN(cx.jmax[v],L); int j; for(j=jn;j<=jx;j++){int jp=j-cx.jmin[v]; emit_mx->sum[j]=FLogsum(emit_mx->sum[j],emit_mx->Rr_pp[v][jp]);} }
  }
  if (cx.have_el) {
    int i;
    if (cx.Jv[M])           for (i = 1; i <= L; i++) emit_mx->sum[i] = FLogsum(emit_mx->sum[i], emit_mx->Jl_pp[M][i]);
    if (fill_L && cx.Lv[M]) for (i = 1; i <= L; i++) emit_mx->sum[i] = FLogsum(emit_mx->sum[i], emit_mx->Ll_pp[M][i]);
    if (fill_R && cx.Rv[M]) for (i = 1; i <= L; i++) emit_mx->sum[i] = FLogsum(emit_mx->sum[i], emit_mx->Rr_pp[M][i]);
  }
  for (v = 0; v < M; v++) {
    if (emit_mx->Jl_pp[v] && cx.Jv[v])             { int in=ESL_MAX(cx.imin[v],1), ix=ESL_MIN(cx.imax[v],L); int i; for(i=in;i<=ix;i++){int ip=i-cx.imin[v]; emit_mx->Jl_pp[v][ip]-=emit_mx->sum[i];} }
    if (emit_mx->Ll_pp[v] && cx.Lv[v] && fill_L)   { int in=ESL_MAX(cx.imin[v],1), ix=ESL_MIN(cx.imax[v],L); int i; for(i=in;i<=ix;i++){int ip=i-cx.imin[v]; emit_mx->Ll_pp[v][ip]-=emit_mx->sum[i];} }
    if (emit_mx->Jr_pp[v] && cx.Jv[v])             { int jn=ESL_MAX(cx.jmin[v],1), jx=ESL_MIN(cx.jmax[v],L); int j; for(j=jn;j<=jx;j++){int jp=j-cx.jmin[v]; emit_mx->Jr_pp[v][jp]-=emit_mx->sum[j];} }
    if (emit_mx->Rr_pp[v] && cx.Rv[v] && fill_R)   { int jn=ESL_MAX(cx.jmin[v],1), jx=ESL_MIN(cx.jmax[v],L); int j; for(j=jn;j<=jx;j++){int jp=j-cx.jmin[v]; emit_mx->Rr_pp[v][jp]-=emit_mx->sum[j];} }
  }
  if (cx.have_el) {
    int i;
    if (cx.Jv[M])           for (i = 1; i <= L; i++) emit_mx->Jl_pp[M][i] -= emit_mx->sum[i];
    if (fill_L && cx.Lv[M]) for (i = 1; i <= L; i++) emit_mx->Ll_pp[M][i] -= emit_mx->sum[i];
    if (fill_R && cx.Rv[M]) for (i = 1; i <= L; i++) emit_mx->Rr_pp[M][i] -= emit_mx->sum[i];
  }

  /* EmitterPosterior step 3: combine MATP_MP(v)/MATP_ML(v+1) l_pp and
   * MATP_MP(v)/MATP_MR(v+2) r_pp in the same node (mirror stock exactly). */
  for (v = 0; v < M; v++) {
    if (cm->sttype[v] == MP_st) {
      if (cx.Jv[v] && cx.imax[v] >= 1 && cx.imax[v+1] >= 1) {
        int in = ESL_MAX(cx.imin[v], cx.imin[v+1]);
        int ix = ESL_MIN(cx.imax[v], cx.imax[v+1]); int i;
        for (i = in; i <= ix; i++) {
          int ip_v = i - cx.imin[v], ip_v2 = i - cx.imin[v+1];
          emit_mx->Jl_pp[v][ip_v]    = FLogsum(emit_mx->Jl_pp[v][ip_v], emit_mx->Jl_pp[v+1][ip_v2]);
          emit_mx->Jl_pp[v+1][ip_v2] = emit_mx->Jl_pp[v][ip_v];
        }
      }
      if (cx.Lv[v] && fill_L && cx.imax[v] >= 1 && cx.imax[v+1] >= 1) {
        int in = ESL_MAX(cx.imin[v], cx.imin[v+1]);
        int ix = ESL_MIN(cx.imax[v], cx.imax[v+1]); int i;
        for (i = in; i <= ix; i++) {
          int ip_v = i - cx.imin[v], ip_v2 = i - cx.imin[v+1];
          emit_mx->Ll_pp[v][ip_v]    = FLogsum(emit_mx->Ll_pp[v][ip_v], emit_mx->Ll_pp[v+1][ip_v2]);
          emit_mx->Ll_pp[v+1][ip_v2] = emit_mx->Ll_pp[v][ip_v];
        }
      }
      if (cx.Jv[v] && cx.jmax[v] >= 1 && cx.jmax[v+2] >= 1) {
        int jn = ESL_MAX(cx.jmin[v], cx.jmin[v+2]);
        int jx = ESL_MIN(cx.jmax[v], cx.jmax[v+2]); int j;
        for (j = jn; j <= jx; j++) {
          int jp_v = j - cx.jmin[v], jp_v2 = j - cx.jmin[v+2];
          emit_mx->Jr_pp[v][jp_v]    = FLogsum(emit_mx->Jr_pp[v][jp_v], emit_mx->Jr_pp[v+2][jp_v2]);
          emit_mx->Jr_pp[v+2][jp_v2] = emit_mx->Jr_pp[v][jp_v];
        }
      }
      if (cx.Rv[v] && fill_R && cx.jmax[v] >= 1 && cx.jmax[v+2] >= 1) {
        int jn = ESL_MAX(cx.jmin[v], cx.jmin[v+2]);
        int jx = ESL_MIN(cx.jmax[v], cx.jmax[v+2]); int j;
        for (j = jn; j <= jx; j++) {
          int jp_v = j - cx.jmin[v], jp_v2 = j - cx.jmin[v+2];
          emit_mx->Rr_pp[v][jp_v]    = FLogsum(emit_mx->Rr_pp[v][jp_v], emit_mx->Rr_pp[v+2][jp_v2]);
          emit_mx->Rr_pp[v+2][jp_v2] = emit_mx->Rr_pp[v][jp_v];
        }
      }
    }
  }


  for (v = 0; v < M; v++) { if (JA[v]) trckpt_deck_free(&cx, v, JA[v]); if (LA[v]) trckpt_deck_free(&cx, v, LA[v]); if (RA[v]) trckpt_deck_free(&cx, v, RA[v]); }
  free(JA); free(LA); free(RA); free(TAtmp);
  free(Jba); free(Lba); free(Rba); free(Jbb); free(Lbb); free(Rbb);
  free(cx.deck_nc); free(cx.deck_njr); free(cx.ilsc); free(cx.ilsh); cx.ilsc = NULL; cx.ilsh = NULL; trckpt_io_free(&cx);
  if (cx.Jeldmax) free(cx.Jeldmax);
  if (cx.Leldmax) free(cx.Leldmax);
  if (cx.Reldmax) free(cx.Reldmax);
  if (ret_sc)   *ret_sc   = (fl_bonus != 0. && preset_mode == TRMODE_J) ? FLogsum(Jfl + fl_bonus, Jo) : Z; /* see cm_tr_FullLengthBonus() */
  if (ret_mode) *ret_mode = preset_mode;
  return eslOK;

 ERROR:
  if (JA)    { for (v = 0; v < M; v++) if (JA[v])    trckpt_deck_free(&cx, v, JA[v]);    free(JA); }
  if (LA)    { for (v = 0; v < M; v++) if (LA[v])    trckpt_deck_free(&cx, v, LA[v]);    free(LA); }
  if (RA)    { for (v = 0; v < M; v++) if (RA[v])    trckpt_deck_free(&cx, v, RA[v]);    free(RA); }
  if (TAtmp) { for (v = 0; v < M; v++) if (TAtmp[v]) trckpt_deck_free(&cx, v, TAtmp[v]); free(TAtmp); }
  if (Jba)   { for (v = 0; v < M; v++) if (Jba[v])   trckpt_deck_free(&cx, v, Jba[v]);   free(Jba); }
  if (Lba)   { for (v = 0; v < M; v++) if (Lba[v])   trckpt_deck_free(&cx, v, Lba[v]);   free(Lba); }
  if (Rba)   { for (v = 0; v < M; v++) if (Rba[v])   trckpt_deck_free(&cx, v, Rba[v]);   free(Rba); }
  if (Jbb)   { for (v = 0; v < M; v++) if (Jbb[v])   trckpt_deck_free(&cx, v, Jbb[v]);   free(Jbb); }
  if (Lbb)   { for (v = 0; v < M; v++) if (Lbb[v])   trckpt_deck_free(&cx, v, Lbb[v]);   free(Lbb); }
  if (Rbb)   { for (v = 0; v < M; v++) if (Rbb[v])   trckpt_deck_free(&cx, v, Rbb[v]);   free(Rbb); }
  if (cx.deck_nc)  free(cx.deck_nc);
  if (cx.ilsc) free(cx.ilsc);
  trckpt_io_free(&cx);
  if (cx.ilsh) free(cx.ilsh);
  if (cx.deck_njr) free(cx.deck_njr);
  if (cx.Jelbeta)  trckpt_el_deck_free(&cx, cx.Jeldmax, cx.Jelbeta);
  if (cx.Lelbeta)  trckpt_el_deck_free(&cx, cx.Leldmax, cx.Lelbeta);
  if (cx.Relbeta)  trckpt_el_deck_free(&cx, cx.Reldmax, cx.Relbeta);
  if (cx.Jeldmax)  free(cx.Jeldmax);
  if (cx.Leldmax)  free(cx.Leldmax);
  if (cx.Reldmax)  free(cx.Reldmax);
  return status;
}

/* ===================================================================== *
 * rung-4 R4.3: PINNED truncated STRUCTURED OptAcc + pinned-tree traceback
 * ===================================================================== */

/* mode-aware yshadow fetch callback: returns the J/L/R yshadow char for
 * (v, mode, jp_v, dp_v).  Two implementations: full-storage (pin) reads the
 * resident shadow planes; sqrt(M) (ckpt) block-recomputes the OA deck+yshadow. */
typedef char (*tr_ysh_fetch_fn)(void *ctx, int v, char mode, int jp_v, int dp_v);

typedef struct { char ***Jsh, ***Lsh, ***Rsh; } tr_pin_ysh_ctx;
static char
tr_pin_ysh_fetch(void *p, int v, char mode, int jp_v, int dp_v)
{
  tr_pin_ysh_ctx *c = (tr_pin_ysh_ctx *) p;
  char ***sh = (mode==TRMODE_J) ? c->Jsh : (mode==TRMODE_L) ? c->Lsh : c->Rsh;
  return sh[v][jp_v][dp_v];
}

typedef struct {
  TR_CKPT_CTX *cx; int M, B;
  float ***JAoa, ***LAoa, ***RAoa;  /* retained OA roots + sqrt(M) seeds */
  float ***tJa, ***tLa, ***tRa;     /* recompute-window OA decks         */
  char  ***tJs, ***tLs, ***tRs;     /* recompute-window yshadows         */
  int cur_blk, blk_lo, blk_hi;
} tr_ckpt_ysh_ctx;
static char
tr_ckpt_ysh_fetch(void *p, int v, char mode, int jp_v, int dp_v)
{
  tr_ckpt_ysh_ctx *c = (tr_ckpt_ysh_ctx *) p;
  TR_CKPT_CTX *cx = c->cx;
  CM_t *cm = cx->cm;
  int blk = v / c->B;
  if (blk != c->cur_blk) {
    int w;
    for (w = c->blk_lo; w <= c->blk_hi; w++) {
      if (c->tJa[w]) { trckpt_deck_free(cx,w,c->tJa[w]); c->tJa[w]=NULL; }
      if (c->tLa[w]) { trckpt_deck_free(cx,w,c->tLa[w]); c->tLa[w]=NULL; }
      if (c->tRa[w]) { trckpt_deck_free(cx,w,c->tRa[w]); c->tRa[w]=NULL; }
      if (c->tJs[w]) { trckpt_cdeck_free(cx,w,c->tJs[w]); c->tJs[w]=NULL; }
      if (c->tLs[w]) { trckpt_cdeck_free(cx,w,c->tLs[w]); c->tLs[w]=NULL; }
      if (c->tRs[w]) { trckpt_cdeck_free(cx,w,c->tRs[w]); c->tRs[w]=NULL; }
    }
    c->cur_blk = blk; c->blk_lo = blk * c->B; c->blk_hi = ESL_MIN((blk+1)*c->B - 1, c->M-1);
    for (w = c->blk_hi; w >= c->blk_lo; w--) {
      if (w == 0) continue;
      if (cx->Jv[w])              c->tJa[w] = trckpt_deck_alloc(cx, w);
      if (cx->Lv[w] && cx->fill_L) c->tLa[w] = trckpt_deck_alloc(cx, w);
      if (cx->Rv[w] && cx->fill_R) c->tRa[w] = trckpt_deck_alloc(cx, w);
      if (cm->sttype[w] == B_st) {
        /* recompute B's OA value (J/L/R bmode plane) reading child roots from
         * the retained store; the entry-B's T plane is not needed in traceback. */
        pin_tr_optacc_B(cx, w, c->tJa, c->tLa, c->tRa, NULL,
                                c->JAoa, c->LAoa, c->RAoa, NULL);
      } else {
        if (cx->Jv[w])               c->tJs[w] = trckpt_cdeck_alloc(cx, w);
        if (cx->Lv[w] && cx->fill_L) c->tLs[w] = trckpt_cdeck_alloc(cx, w);
        if (cx->Rv[w] && cx->fill_R) c->tRs[w] = trckpt_cdeck_alloc(cx, w);
        trckpt_tr_optacc_deck(cx, w, c->tJa, c->tLa, c->tRa,
                              c->JAoa, c->LAoa, c->RAoa, c->tJs[w], c->tLs[w], c->tRs[w]);
      }
    }
  }
  { char ***sh = (mode==TRMODE_J) ? c->tJs : (mode==TRMODE_L) ? c->tLs : c->tRs;
    return sh[v][jp_v][dp_v]; }
}

/* Shared mode-aware pinned-tree OptAcc traceback.  Merges cm_tr_alignT_hb's
 * bifurcation stack + d==0 BEGL/BEGR special case (pinned: B splits at kpin[v],
 * child modes from blmode/brmode -- T->{R-left, L-right}) with the per-mode
 * yshadow descent (mode/nxtmode, TRMODE offsets, mode-aware i/j/d updates).
 * yshadow obtained via <fetch>.  GLOBAL, do_optacc.  pin-B obviates the
 * OA-voutside: a B reads only kpin[v] + the pinned child modes (030 Q3.3). */
static int
trckpt_tr_optacc_traceback(CM_t *cm, char *errbuf, int L, char preset_mode, int b, int pass_idx,
                           int *bkind, int *kpin, char *blmode, char *brmode,
                           int *jmin, int *jmax,
                           tr_ysh_fetch_fn fetch, void *fctx, Parsetree_t **ret_tr)
{
  int status;
  Parsetree_t *tr = NULL;
  ESL_STACK *pda_i = NULL, *pda_c = NULL;
  int v, i, j, d, k, y, yoffset, bifparent;
  int jp_v = 0, dp_v = 0;
  int pty_idx;
  char mode, nxtmode;
  int allow_S_trunc_end, allow_S_local_end;
  CP9Bands_t *cp9b = cm->cp9b;

  tr = CreateParsetree(100);
  if (tr == NULL) { status = eslEMEM; goto ERROR; }
  tr->is_std = FALSE; /* lower is_std flag, now we'll know this parsetree was created by a truncated (non-standard) alignment function */
  tr->pass_idx = pass_idx; /* brief 26_0610-089: sibling tracebacks also set pass_idx alongside is_std; was missing here, stuck at CreateParsetree()'s PLI_PASS_STD_ANY default */
  /* brief 26_0821-166: and the truncation penalty of the begin into <b>, which was left at
   * CreateParsetree()'s 0., so ParsetreeScore() scored the parse above the Inside total */
  if ((pty_idx = cm_tr_penalties_IdxForPass(pass_idx)) == -1) ESL_XFAIL(eslEINCOMPAT, errbuf, "trckpt_tr_optacc_traceback(): bad pass_idx %d", pass_idx);
  tr->trpenalty = (cm->flags & CMH_LOCAL_BEGIN) ? cm->trp->l_ptyAA[pty_idx][b] : cm->trp->g_ptyAA[pty_idx][b];
  InsertTraceNodewithMode(tr, -1, TRACE_LEFT_CHILD, 1, L, 0, preset_mode);
  pda_i = esl_stack_ICreate();
  pda_c = esl_stack_CCreate();
  if (pda_i == NULL || pda_c == NULL) { status = eslEMEM; goto ERROR; }
  v = 0; i = 1; j = d = L; mode = preset_mode; nxtmode = preset_mode;

  while (1) {
    allow_S_trunc_end = FALSE; allow_S_local_end = FALSE;
    if ((cm->stid[v] == BEGL_S || cm->stid[v] == BEGR_S) && d == 0 &&
        ((mode == TRMODE_J && (! cp9b->Jvalid[v])) ||
         (mode == TRMODE_L && (! cp9b->Lvalid[v])) ||
         (mode == TRMODE_R && (! cp9b->Rvalid[v])) ||
         (j < jmin[v]             || j > jmax[v]) ||
         (d < hd_min(cp9b, v, j-jmin[v]) || d > hd_max(cp9b, v, j-jmin[v])))) {
      if ((cm->stid[v] == BEGL_S && mode == TRMODE_R) || (cm->stid[v] == BEGR_S && mode == TRMODE_L))
        allow_S_trunc_end = TRUE;
      else
        allow_S_local_end = TRUE; /* do_optacc */
    }
    else if (cm->sttype[v] != EL_st) {
      jp_v = j - jmin[v];
      dp_v = d - hd_min(cp9b, v, jp_v);
    }

    if (cm->sttype[v] == B_st) {
      int kind = (bkind != NULL) ? bkind[v] : 0;
      int k_forced = -1;
      if (kind == 0 && mode == TRMODE_J) {
        /* brief-26_0610-074: re-derive a forced/unique J-plane split for an
         * unpinned B state exactly as pin_tr_inside_B/pin_tr_optacc_B do (see
         * those functions' comments for the full argument -- J-plane has no
         * LEFT_FULL/RIGHT_FULL alternate, so no mode-cross-product ambiguity
         * for this plane).  Purely a band-geometry re-check (mirrors rung-3's
         * 065 ckpt_optacc_traceback fix): no deck/value lookup needed, since
         * the deck computed the SAME unique k the SAME way.
         *
         * brief-26_0610-095: the outer guard must match the deck's fill
         * (pin_tr_optacc_B kind==0, ~2865) EXACTLY -- the fill intersects only
         * v's and z's (RIGHT child's) j-bands; the LEFT child y is reached at
         * j-k, not j, and the [kn2,kx2] k-window (kn2 >= j-jmax[yy],
         * kx2 <= j-jmin[yy]) already forces j-kk in [jmin[yy],jmax[yy]] for
         * every kk it visits, so hd_min/hd_max(yy, jp_yy-kk) is always in
         * bounds.  The old guard ALSO required the B state's own j in yy's
         * band, which is wrong: a bifurcation whose left child ends far short
         * of j (here yy band=[56,56] while j=113, split k=57 -> left ends at
         * 56) is perfectly legal and IS filled by the deck, but the spurious
         * guard skipped its re-derivation -> false "B state not pinned".  With
         * tight kmerchain-derived bands (brief 26_0610-094's ar45-sample26_full) this
         * geometry is common; CP9/direct-p7ibv bands were wide enough that
         * j happened to fall in yy's band too, hiding the bug until now. */
        int zz = cm->cnum[v], yy = cm->cfirst[v];
        if (j >= jmin[zz] && j <= jmax[zz]) {
          int jp_yy = j - jmin[yy], jp_zz = j - jmin[zz];
          int kn2 = ESL_MAX(ESL_MAX(j - jmax[yy], hd_min(cp9b, zz, jp_zz)), 0);
          int kx2 = ESL_MIN(jp_yy, hd_max(cp9b, zz, jp_zz));
          int kk, uniq_k = -1, n_valid = 0;
          for (kk = kn2; kk <= kx2; kk++) {
            if (kk > d) continue;
            if ((kk >= d - hd_max(cp9b, yy, jp_yy-kk)) && (kk <= d - hd_min(cp9b, yy, jp_yy-kk))) {
              n_valid++; uniq_k = kk;
              if (n_valid > 1) break;
            }
          }
          if (n_valid == 1) k_forced = uniq_k;
        }
      }
      if (kind == 0 && k_forced < 0) ESL_XFAIL(eslEINCOMPAT, errbuf, "trckpt_tr_optacc_traceback: B state v=%d not pinned", v);
      /* INTERIOR/LEFT_FULL use kpin[v] (kstar or 0); RIGHT_FULL: left child empty -> k=d */
      k = (k_forced >= 0) ? k_forced : (kind == 3) ? d : kpin[v];
      /* push the right child (BEGR) for later; descend left (BEGL) now */
      mode = (k_forced >= 0) ? TRMODE_J : brmode[v];
      if ((status = esl_stack_CPush(pda_c, mode))    != eslOK) goto ERROR;
      if ((status = esl_stack_IPush(pda_i, j))       != eslOK) goto ERROR;
      if ((status = esl_stack_IPush(pda_i, k))       != eslOK) goto ERROR;
      if ((status = esl_stack_IPush(pda_i, tr->n-1)) != eslOK) goto ERROR;
      mode = (k_forced >= 0) ? TRMODE_J : blmode[v];
      j = j - k; d = d - k; i = j - d + 1;
      y = cm->cfirst[v];
      InsertTraceNodewithMode(tr, tr->n-1, TRACE_LEFT_CHILD, i, j, y, mode);
      v = y;
    }
    else if (cm->sttype[v] == E_st || cm->sttype[v] == EL_st) {
      if (esl_stack_IPop(pda_i, &bifparent) == eslEOD) break;
      esl_stack_IPop(pda_i, &d);
      esl_stack_IPop(pda_i, &j);
      esl_stack_CPop(pda_c, &mode);
      v = tr->state[bifparent];
      y = cm->cnum[v];
      i = j - d + 1;
      InsertTraceNodewithMode(tr, bifparent, TRACE_RIGHT_CHILD, i, j, y, mode);
      v = y;
    }
    else {
      if      (allow_S_trunc_end) yoffset = USED_TRUNC_END;
      else if (allow_S_local_end) yoffset = USED_EL;
      else if (v == 0)            yoffset = USED_TRUNC_BEGIN;
      else                        yoffset = fetch(fctx, v, mode, jp_v, dp_v);
      if      (yoffset == USED_TRUNC_BEGIN) { nxtmode = mode; }
      else if (yoffset == USED_TRUNC_END)   { }
      else if (yoffset == USED_EL)          { }
      else if (yoffset >= TRMODE_R_OFFSET)  { nxtmode = TRMODE_R; yoffset -= TRMODE_R_OFFSET; }
      else if (yoffset >= TRMODE_L_OFFSET)  { nxtmode = TRMODE_L; yoffset -= TRMODE_L_OFFSET; }
      else                                  { nxtmode = TRMODE_J; yoffset -= TRMODE_J_OFFSET; }
      switch (cm->sttype[v]) {
      case D_st:  break;
      case MP_st: if (mode==TRMODE_J) i++; if (mode==TRMODE_L && d>0) i++; if (mode==TRMODE_J) j--; if (mode==TRMODE_R && d>0) j--; break;
      case ML_st: if (mode==TRMODE_J) i++; if (mode==TRMODE_L && d>0) i++; break;
      case MR_st: if (mode==TRMODE_J) j--; if (mode==TRMODE_R && d>0) j--; break;
      case IL_st: if (mode==TRMODE_J) i++; if (mode==TRMODE_L && d>0) i++; break;
      case IR_st: if (mode==TRMODE_J) j--; if (mode==TRMODE_R && d>0) j--; break;
      case S_st:  break;
      default: ESL_XFAIL(eslEINVAL, errbuf, "trckpt_tr_optacc_traceback: bogus state type v=%d", v);
      }
      d = j - i + 1;
      if (yoffset == USED_EL || yoffset == USED_TRUNC_END) {
        if (yoffset == USED_EL) InsertTraceNodewithMode(tr, tr->n-1, TRACE_LEFT_CHILD, i, j, cm->M, mode);
        v = cm->M;
      } else if (yoffset == USED_TRUNC_BEGIN) {
        InsertTraceNodewithMode(tr, tr->n-1, TRACE_LEFT_CHILD, i, j, b, mode);
        v = b;
      } else {
        mode = nxtmode;
        y = cm->cfirst[v] + yoffset;
        InsertTraceNodewithMode(tr, tr->n-1, TRACE_LEFT_CHILD, i, j, y, mode);
        v = y;
      }
    }
  }
  esl_stack_Destroy(pda_i);
  esl_stack_Destroy(pda_c);
  *ret_tr = tr;
  return eslOK;

 ERROR:
  if (pda_i) esl_stack_Destroy(pda_i);
  if (pda_c) esl_stack_Destroy(pda_c);
  if (tr)    FreeParsetree(tr);
  return status;
}

/* Function: cm_PinTrOptAccAlignHB()
 *           EPN 2026 [brief 26_0610-055, rung R4.3]
 *
 * Purpose:  Full-storage PINNED truncated structured (bps>0) OptAcc + pinned-tree
 *           traceback (the byte-exact correctness anchor for the sqrt(M) wrap).
 *           Runs the per-mode (J/L/R, plus the begin-scalar T at the entry
 *           bifurcation) OptAcc max-DP (trckpt_tr_optacc_deck for non-B,
 *           pin_tr_optacc_B for B) into full per-state decks reading the pre-filled
 *           <emit_mx> posterior, resolves the entry state b + score in the resolved
 *           mode, then the mode-aware pinned-tree traceback -> parsetree + per-residue
 *           PP (via cm_TrPostCodeHB).  The truncated analogue of rung-3's
 *           cm_PinOptAccAlignHB (brief 26_0610-039).  GLOBAL, no local ends.
 *
 * Returns:  <eslOK> on success; *ret_tr parsetree, *ret_ppstr PP string,
 *           *ret_mode = preset_mode, *ret_avgpp avg PP, *ret_pp OA score (avg PP).
 */
int
cm_PinTrOptAccAlignHB(CM_t *cm, char *errbuf, ESL_DSQ *dsq, int L, float size_limit,
                      char preset_mode, int pass_idx, CM_TR_HB_EMIT_MX *emit_mx,
                      int *bkind, int *kpin, char *bbmode, char *blmode, char *brmode,
                      char **ret_ppstr, Parsetree_t **ret_tr, char *ret_mode,
                      float *ret_avgpp, float *ret_pp)
{
  int      status;
  TR_CKPT_CTX cx;
  CP9Bands_t *cp9b = cm->cp9b;
  int      M = cm->M;
  int      v, pty_idx, fill_L, fill_R, fill_T;
  float ***Joa=NULL, ***Loa=NULL, ***Roa=NULL, ***Toa=NULL;
  char  ***Jsh=NULL, ***Lsh=NULL, ***Rsh=NULL;
  Parsetree_t *tr = NULL;
  char    *ppstr = NULL;
  float    avgpp = 0., pp = 0.;
  float    oaJ0=IMPOSSIBLE, oaL0=IMPOSSIBLE, oaR0=IMPOSSIBLE, oaT0=IMPOSSIBLE;
  int      b = 0;
  tr_pin_ysh_ctx fctx;

  if (emit_mx == NULL) ESL_FAIL(eslEINCOMPAT, errbuf, "cm_PinTrOptAccAlignHB(): emit_mx is NULL");
  if ((pty_idx = cm_tr_penalties_IdxForPass(pass_idx)) == -1) ESL_FAIL(eslEINCOMPAT, errbuf, "cm_PinTrOptAccAlignHB(): bad pass_idx %d", pass_idx);
  if (preset_mode != TRMODE_J && preset_mode != TRMODE_L && preset_mode != TRMODE_R && preset_mode != TRMODE_T)
    ESL_FAIL(eslEINCOMPAT, errbuf, "cm_PinTrOptAccAlignHB(): preset_mode must be resolved (J/L/R/T)");
  if ((status = cm_TrFillFromMode(preset_mode, &fill_L, &fill_R, &fill_T)) != eslOK) return status;

  cx.cm = cm; cx.dsq = dsq; cx.L = L; cx.M = M;
  cx.jmin = cm->cp9b->jmin;  cx.jmax = cm->cp9b->jmax;
  cx.imin = cm->cp9b->imin;  cx.imax = cm->cp9b->imax;
  cx.hdmin = cm->cp9b->hdmin; cx.hdmax = cm->cp9b->hdmax;
  cx.Jv = cm->cp9b->Jvalid; cx.Lv = cm->cp9b->Lvalid; cx.Rv = cm->cp9b->Rvalid; cx.Tv = cm->cp9b->Tvalid;
  /* R-L.5a: select the local- vs global-begin truncation penalty table
   * (mirror cm_CheckptTrAlignHB:2954) -- was unconditionally g_ptyAA. */
  cx.g_pty = (cm->flags & CMH_LOCAL_BEGIN) ? cm->trp->l_ptyAA[pty_idx] : cm->trp->g_ptyAA[pty_idx];
  cx.preset_mode = preset_mode;
  cx.fill_L = fill_L; cx.fill_R = fill_R; cx.fill_T = fill_T;
  cx.Jl_pp = emit_mx->Jl_pp; cx.Ll_pp = emit_mx->Ll_pp; cx.Jr_pp = emit_mx->Jr_pp; cx.Rr_pp = emit_mx->Rr_pp;
  cx.cur_bytes = cx.peak_bytes = 0;
  cx.deck_nc = NULL; cx.deck_njr = NULL; cx.ilsc = NULL; cx.ilsh = NULL; cx.ioterm = NULL; cx.ioptr = NULL; cx.ioint = NULL; cx.io_vhdn = NULL; cx.io_vhdx = NULL; cx.io_bytes = 0;
  cx.bkind = bkind; cx.kpin = kpin; cx.bbmode = bbmode; cx.blmode = blmode; cx.brmode = brmode;
  /* R-L.5a: EL fields were previously left completely uninitialized (undefined-
   * behavior risk: trckpt_tr_optacc_deck reads cx->have_el/cx->el_endsc/
   * cx->el_esc unconditionally).  Defensive init + real wiring, mirrors
   * cm_PinOptAccAlignHB's (rung-3 non-trunc) EL setup (cm_dpalign.c:2876-2883). */
  cx.have_el   = (cm->flags & CMH_LOCAL_END) ? TRUE : FALSE;
  cx.el_selfsc = cm->el_selfsc;
  cx.el_esc = NULL; cx.el_endsc = IMPOSSIBLE;
  cx.Jeldmax = cx.Leldmax = cx.Reldmax = NULL;
  cx.Jelbeta = cx.Lelbeta = cx.Relbeta = NULL;
  cx.Jelalpha = cx.Lelalpha = cx.Relalpha = NULL;

  if (cx.jmin[0] > L || cx.jmax[0] < L) ESL_FAIL(eslEINCOMPAT, errbuf, "cm_PinTrOptAccAlignHB(): L outside ROOT_S j band");
  int jp_0 = L - cx.jmin[0];
  if (hd_min(cp9b, 0, jp_0) > L || hd_max(cp9b, 0, jp_0) < L) ESL_FAIL(eslEINCOMPAT, errbuf, "cm_PinTrOptAccAlignHB(): L outside ROOT_S d band");

  ESL_ALLOC(cx.deck_nc,  sizeof(int64_t) * M);
  ESL_ALLOC(cx.deck_njr, sizeof(int)     * M);
  for (v = 0; v < M; v++) {
    int njr = cx.jmax[v] - cx.jmin[v] + 1; if (njr < 0) njr = 0;
    cx.deck_njr[v] = njr;
    int64_t nc = 0; int jp;
    for (jp = 0; jp < njr; jp++) { int w = hd_max(cp9b, v, jp)-hd_min(cp9b, v, jp)+1; if (w>0) nc += w; }
    cx.deck_nc[v] = nc;
  }

  /* R-L.5a: OptAcc EL prefix-sum decks el{J,L,R}alpha, built from the
   * (normalized) 1-D {Jl,Ll,Rr}_pp[cm->M] the preceding Post pass filled --
   * mirrors cm_CheckptTrAlignHB:3255-3284 exactly, 3x per mode. */
  if (cx.have_el) {
    ESL_ALLOC(cx.el_esc, sizeof(float) * M);
    trckpt_el_compute_esc(&cx);
    int j, d;
    if (cx.Jv[M]) {
      ESL_ALLOC(cx.Jeldmax, sizeof(int) * (L+1));
      trckpt_el_compute_dmax(&cx, TRMODE_J, cx.Jeldmax);
      cx.Jelalpha = trckpt_el_deck_alloc(&cx, cx.Jeldmax);
      for (j = 0; j <= L; j++) {
        if (cx.Jeldmax[j] < 0) continue;
        int i = j;
        cx.Jelalpha[j][0] = cx.Jl_pp[M][0];
        for (d = 1; d <= cx.Jeldmax[j]; d++) cx.Jelalpha[j][d] = FLogsum(cx.Jelalpha[j][d-1], cx.Jl_pp[M][i--]);
      }
    }
    if (fill_L && cx.Lv[M]) {
      ESL_ALLOC(cx.Leldmax, sizeof(int) * (L+1));
      trckpt_el_compute_dmax(&cx, TRMODE_L, cx.Leldmax);
      cx.Lelalpha = trckpt_el_deck_alloc(&cx, cx.Leldmax);
      for (j = 0; j <= L; j++) {
        if (cx.Leldmax[j] < 0) continue;
        int i = j;
        cx.Lelalpha[j][0] = cx.Ll_pp[M][0];
        for (d = 1; d <= cx.Leldmax[j]; d++) cx.Lelalpha[j][d] = FLogsum(cx.Lelalpha[j][d-1], cx.Ll_pp[M][i--]);
      }
    }
    if (fill_R && cx.Rv[M]) {
      ESL_ALLOC(cx.Reldmax, sizeof(int) * (L+1));
      trckpt_el_compute_dmax(&cx, TRMODE_R, cx.Reldmax);
      cx.Relalpha = trckpt_el_deck_alloc(&cx, cx.Reldmax);
      for (j = 0; j <= L; j++) {
        if (cx.Reldmax[j] < 0) continue;
        int i = j;
        cx.Relalpha[j][0] = cx.Rr_pp[M][0];
        for (d = 1; d <= cx.Reldmax[j]; d++) cx.Relalpha[j][d] = FLogsum(cx.Relalpha[j][d-1], cx.Rr_pp[M][i--]);
      }
    }
  }

  ESL_ALLOC(Joa, sizeof(float**) * M); ESL_ALLOC(Loa, sizeof(float**) * M);
  ESL_ALLOC(Roa, sizeof(float**) * M); ESL_ALLOC(Toa, sizeof(float**) * M);
  ESL_ALLOC(Jsh, sizeof(char**)  * M); ESL_ALLOC(Lsh, sizeof(char**)  * M); ESL_ALLOC(Rsh, sizeof(char**) * M);
  for (v = 0; v < M; v++) { Joa[v]=Loa[v]=Roa[v]=Toa[v]=NULL; Jsh[v]=Lsh[v]=Rsh[v]=NULL; }

  for (v = M-1; v >= 1; v--) {
    if (cx.Jv[v])              Joa[v] = trckpt_deck_alloc(&cx, v);
    if (cx.Lv[v] && fill_L)    Loa[v] = trckpt_deck_alloc(&cx, v);
    if (cx.Rv[v] && fill_R)    Roa[v] = trckpt_deck_alloc(&cx, v);
    if (cm->sttype[v] == B_st) {
      if (cx.Tv[v] && fill_T)  Toa[v] = trckpt_deck_alloc(&cx, v);
      pin_tr_optacc_B(&cx, v, Joa, Loa, Roa, Toa, NULL, NULL, NULL, NULL);
      /* T-mode entry resolution from the (transient) B T-plane */
      if (preset_mode == TRMODE_T && fill_T && Toa[v] && L >= cx.jmin[v] && L <= cx.jmax[v]) {
        int jpv = L - cx.jmin[v];
        if (L >= hd_min(cp9b, v, jpv) && L <= hd_max(cp9b, v, jpv) && NOT_IMPOSSIBLE(cx.g_pty[v])) {
          int Lpv = L - hd_min(cp9b, v, jpv);
          if (Toa[v][jpv][Lpv] > oaT0) { oaT0 = Toa[v][jpv][Lpv]; b = v; }
        }
      }
      if (Toa[v]) { trckpt_deck_free(&cx, v, Toa[v]); Toa[v] = NULL; }
    } else {
      if (cx.Jv[v])            Jsh[v] = trckpt_cdeck_alloc(&cx, v);
      if (cx.Lv[v] && fill_L)  Lsh[v] = trckpt_cdeck_alloc(&cx, v);
      if (cx.Rv[v] && fill_R)  Rsh[v] = trckpt_cdeck_alloc(&cx, v);
      trckpt_tr_optacc_deck(&cx, v, Joa, Loa, Roa, NULL, NULL, NULL, Jsh[v], Lsh[v], Rsh[v]);
    }
    /* J/L/R entry resolution (only the preset_mode branch fires) */
    if (L >= cx.jmin[v] && L <= cx.jmax[v]) {
      int jpv = L - cx.jmin[v];
      if (L >= hd_min(cp9b, v, jpv) && L <= hd_max(cp9b, v, jpv) && NOT_IMPOSSIBLE(cx.g_pty[v])) {
        int Lpv = L - hd_min(cp9b, v, jpv);
        if (preset_mode==TRMODE_J && cx.Jv[v]           && Joa[v][jpv][Lpv] > oaJ0) { oaJ0=Joa[v][jpv][Lpv]; b=v; }
        if (preset_mode==TRMODE_L && cx.Lv[v] && fill_L && Loa[v][jpv][Lpv] > oaL0) { oaL0=Loa[v][jpv][Lpv]; b=v; }
        if (preset_mode==TRMODE_R && cx.Rv[v] && fill_R && Roa[v][jpv][Lpv] > oaR0) { oaR0=Roa[v][jpv][Lpv]; b=v; }
      }
    }
  }
  { float best = (preset_mode==TRMODE_J)?oaJ0 : (preset_mode==TRMODE_L)?oaL0 : (preset_mode==TRMODE_R)?oaR0 : oaT0;
    pp = sreEXP2(best) / (float) L; }

  fctx.Jsh = Jsh; fctx.Lsh = Lsh; fctx.Rsh = Rsh;
  if ((status = trckpt_tr_optacc_traceback(cm, errbuf, L, preset_mode, b, pass_idx, bkind, kpin, blmode, brmode,
                                           cx.jmin, cx.jmax,
                                           tr_pin_ysh_fetch, &fctx, &tr)) != eslOK) goto ERROR;

  if ((status = cm_TrPostCodeHB(cm, errbuf, L, emit_mx, tr, (ret_ppstr != NULL) ? &ppstr : NULL, &avgpp)) != eslOK) goto ERROR;


  for (v = 0; v < M; v++) {
    if (Joa[v]) trckpt_deck_free(&cx, v, Joa[v]);
    if (Loa[v]) trckpt_deck_free(&cx, v, Loa[v]);
    if (Roa[v]) trckpt_deck_free(&cx, v, Roa[v]);
    if (Toa[v]) trckpt_deck_free(&cx, v, Toa[v]);
    if (Jsh[v]) trckpt_cdeck_free(&cx, v, Jsh[v]);
    if (Lsh[v]) trckpt_cdeck_free(&cx, v, Lsh[v]);
    if (Rsh[v]) trckpt_cdeck_free(&cx, v, Rsh[v]);
  }
  free(Joa); free(Loa); free(Roa); free(Toa); free(Jsh); free(Lsh); free(Rsh);
  free(cx.deck_nc); free(cx.deck_njr); free(cx.ilsc); free(cx.ilsh); cx.ilsc = NULL; cx.ilsh = NULL; trckpt_io_free(&cx);
  if (cx.Jelalpha) trckpt_el_deck_free(&cx, cx.Jeldmax, cx.Jelalpha);
  if (cx.Lelalpha) trckpt_el_deck_free(&cx, cx.Leldmax, cx.Lelalpha);
  if (cx.Relalpha) trckpt_el_deck_free(&cx, cx.Reldmax, cx.Relalpha);
  if (cx.el_esc)   free(cx.el_esc);
  if (cx.Jeldmax)  free(cx.Jeldmax);
  if (cx.Leldmax)  free(cx.Leldmax);
  if (cx.Reldmax)  free(cx.Reldmax);

  if (ret_ppstr != NULL) *ret_ppstr = ppstr; else free(ppstr);
  if (ret_tr    != NULL) *ret_tr    = tr;    else FreeParsetree(tr);
  if (ret_mode  != NULL) *ret_mode  = preset_mode;
  if (ret_avgpp != NULL) *ret_avgpp = avgpp;
  if (ret_pp    != NULL) *ret_pp    = pp;
  return eslOK;

 ERROR:
  if (Joa) { for (v=0;v<M;v++) if (Joa[v]) trckpt_deck_free(&cx,v,Joa[v]); free(Joa); }
  if (Loa) { for (v=0;v<M;v++) if (Loa[v]) trckpt_deck_free(&cx,v,Loa[v]); free(Loa); }
  if (Roa) { for (v=0;v<M;v++) if (Roa[v]) trckpt_deck_free(&cx,v,Roa[v]); free(Roa); }
  if (Toa) { for (v=0;v<M;v++) if (Toa[v]) trckpt_deck_free(&cx,v,Toa[v]); free(Toa); }
  if (Jsh) { for (v=0;v<M;v++) if (Jsh[v]) trckpt_cdeck_free(&cx,v,Jsh[v]); free(Jsh); }
  if (Lsh) { for (v=0;v<M;v++) if (Lsh[v]) trckpt_cdeck_free(&cx,v,Lsh[v]); free(Lsh); }
  if (Rsh) { for (v=0;v<M;v++) if (Rsh[v]) trckpt_cdeck_free(&cx,v,Rsh[v]); free(Rsh); }
  if (cx.deck_nc)  free(cx.deck_nc);
  if (cx.ilsc) free(cx.ilsc);
  trckpt_io_free(&cx);
  if (cx.ilsh) free(cx.ilsh);
  if (cx.deck_njr) free(cx.deck_njr);
  if (cx.Jelalpha) trckpt_el_deck_free(&cx, cx.Jeldmax, cx.Jelalpha);
  if (cx.Lelalpha) trckpt_el_deck_free(&cx, cx.Leldmax, cx.Lelalpha);
  if (cx.Relalpha) trckpt_el_deck_free(&cx, cx.Reldmax, cx.Relalpha);
  if (cx.el_esc)   free(cx.el_esc);
  if (cx.Jeldmax)  free(cx.Jeldmax);
  if (cx.Leldmax)  free(cx.Leldmax);
  if (cx.Reldmax)  free(cx.Reldmax);
  if (tr)    FreeParsetree(tr);
  if (ppstr) free(ppstr);
  return status;
}

/* Function: cm_CheckptTrOptAccAlignHB()
 *           EPN 2026 [brief 26_0610-055, rung R4.3]
 *
 * Purpose:  sqrt(M)-memory PINNED truncated structured (bps>0) OptAcc + pinned-tree
 *           traceback.  Same parsetree + PP + OA score as cm_PinTrOptAccAlignHB but
 *           with a sqrt(M)-bounded OA working set per bifurcation-free chain.
 *
 *             STEP OA : checkpointed OA max-DP (descending), B via pin_tr_optacc_B
 *                       reading child roots from the retained store; chain roots
 *                       (ROOT_S/BEGL_S/BEGR_S) never auto-freed + sqrt(M) seeds;
 *                       Delta (child reach) EXCLUDES B and E.  Resolves entry b +
 *                       score (T from the transient B T-plane).
 *             STEP TB : mode-aware pinned-tree traceback with the yshadow
 *                       block-recomputed on demand from the store.  B splits at
 *                       kpin[v]; no OA-outside, no 3D OA kshadow.
 *
 *           Byte-exact vs cm_PinTrOptAccAlignHB by construction (identical
 *           recurrences + descent; allocation-only).  GLOBAL, no local ends.
 *           The truncated analogue of rung-3's cm_CheckptOptAccAlignHB (brief 26_0610-039).
 */
int
cm_CheckptTrOptAccAlignHB(CM_t *cm, char *errbuf, ESL_DSQ *dsq, int L, float size_limit,
                          char preset_mode, int pass_idx, CM_TR_HB_EMIT_MX *emit_mx,
                          int *bkind, int *kpin, char *bbmode, char *blmode, char *brmode,
                          char **ret_ppstr, Parsetree_t **ret_tr, char *ret_mode,
                          float *ret_avgpp, float *ret_pp)
{
  int      status;
  TR_CKPT_CTX cx;
  CP9Bands_t *cp9b = cm->cp9b;
  int      M = cm->M;
  int      v, pty_idx, fill_L, fill_R, fill_T;
  float ***JAoa=NULL, ***LAoa=NULL, ***RAoa=NULL, ***Toa=NULL;
  float ***tJa=NULL, ***tLa=NULL, ***tRa=NULL;
  char  ***tJs=NULL, ***tLs=NULL, ***tRs=NULL;
  Parsetree_t *tr = NULL;
  char    *ppstr = NULL;
  float    avgpp = 0., pp = 0.;
  float    oaJ0=IMPOSSIBLE, oaL0=IMPOSSIBLE, oaR0=IMPOSSIBLE, oaT0=IMPOSSIBLE;
  int      b = 0;
  tr_ckpt_ysh_ctx fctx;

  if (emit_mx == NULL) ESL_FAIL(eslEINCOMPAT, errbuf, "cm_CheckptTrOptAccAlignHB(): emit_mx is NULL");
  if ((pty_idx = cm_tr_penalties_IdxForPass(pass_idx)) == -1) ESL_FAIL(eslEINCOMPAT, errbuf, "cm_CheckptTrOptAccAlignHB(): bad pass_idx %d", pass_idx);
  if (preset_mode != TRMODE_J && preset_mode != TRMODE_L && preset_mode != TRMODE_R && preset_mode != TRMODE_T)
    ESL_FAIL(eslEINCOMPAT, errbuf, "cm_CheckptTrOptAccAlignHB(): preset_mode must be resolved (J/L/R/T)");
  if ((status = cm_TrFillFromMode(preset_mode, &fill_L, &fill_R, &fill_T)) != eslOK) return status;

  cx.cm = cm; cx.dsq = dsq; cx.L = L; cx.M = M;
  cx.jmin = cm->cp9b->jmin;  cx.jmax = cm->cp9b->jmax;
  cx.imin = cm->cp9b->imin;  cx.imax = cm->cp9b->imax;
  cx.hdmin = cm->cp9b->hdmin; cx.hdmax = cm->cp9b->hdmax;
  cx.Jv = cm->cp9b->Jvalid; cx.Lv = cm->cp9b->Lvalid; cx.Rv = cm->cp9b->Rvalid; cx.Tv = cm->cp9b->Tvalid;
  /* R-L.5a: select the local- vs global-begin truncation penalty table
   * (mirror cm_CheckptTrAlignHB:2954) -- was unconditionally g_ptyAA. */
  cx.g_pty = (cm->flags & CMH_LOCAL_BEGIN) ? cm->trp->l_ptyAA[pty_idx] : cm->trp->g_ptyAA[pty_idx];
  cx.preset_mode = preset_mode;
  cx.fill_L = fill_L; cx.fill_R = fill_R; cx.fill_T = fill_T;
  cx.Jl_pp = emit_mx->Jl_pp; cx.Ll_pp = emit_mx->Ll_pp; cx.Jr_pp = emit_mx->Jr_pp; cx.Rr_pp = emit_mx->Rr_pp;
  cx.cur_bytes = cx.peak_bytes = 0;
  cx.deck_nc = NULL; cx.deck_njr = NULL; cx.ilsc = NULL; cx.ilsh = NULL; cx.ioterm = NULL; cx.ioptr = NULL; cx.ioint = NULL; cx.io_vhdn = NULL; cx.io_vhdx = NULL; cx.io_bytes = 0;
  cx.bkind = bkind; cx.kpin = kpin; cx.bbmode = bbmode; cx.blmode = blmode; cx.brmode = brmode;
  /* R-L.5a: EL fields were previously left completely uninitialized (undefined-
   * behavior risk: trckpt_tr_optacc_deck reads cx->have_el/cx->el_endsc/
   * cx->el_esc unconditionally).  Defensive init + real wiring, mirrors
   * cm_CheckptOptAccAlignHB's (rung-3 non-trunc) EL setup. */
  cx.have_el   = (cm->flags & CMH_LOCAL_END) ? TRUE : FALSE;
  cx.el_selfsc = cm->el_selfsc;
  cx.el_esc = NULL; cx.el_endsc = IMPOSSIBLE;
  cx.Jeldmax = cx.Leldmax = cx.Reldmax = NULL;
  cx.Jelbeta = cx.Lelbeta = cx.Relbeta = NULL;
  cx.Jelalpha = cx.Lelalpha = cx.Relalpha = NULL;

  if (cx.jmin[0] > L || cx.jmax[0] < L) ESL_FAIL(eslEINCOMPAT, errbuf, "cm_CheckptTrOptAccAlignHB(): L outside ROOT_S j band");
  int jp_0 = L - cx.jmin[0];
  if (hd_min(cp9b, 0, jp_0) > L || hd_max(cp9b, 0, jp_0) < L) ESL_FAIL(eslEINCOMPAT, errbuf, "cm_CheckptTrOptAccAlignHB(): L outside ROOT_S d band");

  ESL_ALLOC(cx.deck_nc,  sizeof(int64_t) * M);
  ESL_ALLOC(cx.deck_njr, sizeof(int)     * M);
  int Delta = 0;
  for (v = 0; v < M; v++) {
    int njr = cx.jmax[v] - cx.jmin[v] + 1; if (njr < 0) njr = 0;
    cx.deck_njr[v] = njr;
    int64_t nc = 0; int jp;
    for (jp = 0; jp < njr; jp++) { int w = hd_max(cp9b, v, jp)-hd_min(cp9b, v, jp)+1; if (w>0) nc += w; }
    cx.deck_nc[v] = nc;
    if (cm->sttype[v] != E_st && cm->sttype[v] != B_st) {
      int ymax = cm->cfirst[v] + cm->cnum[v] - 1;
      if (ymax - v > Delta) Delta = ymax - v;
    }
  }
  int B = (int) (sqrt((double)M) + 0.5); if (B < 1) B = 1;

  /* R-L.5a: OptAcc EL prefix-sum decks el{J,L,R}alpha, built from the
   * (normalized) 1-D {Jl,Ll,Rr}_pp[cm->M] the preceding Post pass filled --
   * mirrors cm_CheckptTrAlignHB:3255-3284 exactly, 3x per mode. */
  if (cx.have_el) {
    ESL_ALLOC(cx.el_esc, sizeof(float) * M);
    trckpt_el_compute_esc(&cx);
    int j, d;
    if (cx.Jv[M]) {
      ESL_ALLOC(cx.Jeldmax, sizeof(int) * (L+1));
      trckpt_el_compute_dmax(&cx, TRMODE_J, cx.Jeldmax);
      cx.Jelalpha = trckpt_el_deck_alloc(&cx, cx.Jeldmax);
      for (j = 0; j <= L; j++) {
        if (cx.Jeldmax[j] < 0) continue;
        int i = j;
        cx.Jelalpha[j][0] = cx.Jl_pp[M][0];
        for (d = 1; d <= cx.Jeldmax[j]; d++) cx.Jelalpha[j][d] = FLogsum(cx.Jelalpha[j][d-1], cx.Jl_pp[M][i--]);
      }
    }
    if (fill_L && cx.Lv[M]) {
      ESL_ALLOC(cx.Leldmax, sizeof(int) * (L+1));
      trckpt_el_compute_dmax(&cx, TRMODE_L, cx.Leldmax);
      cx.Lelalpha = trckpt_el_deck_alloc(&cx, cx.Leldmax);
      for (j = 0; j <= L; j++) {
        if (cx.Leldmax[j] < 0) continue;
        int i = j;
        cx.Lelalpha[j][0] = cx.Ll_pp[M][0];
        for (d = 1; d <= cx.Leldmax[j]; d++) cx.Lelalpha[j][d] = FLogsum(cx.Lelalpha[j][d-1], cx.Ll_pp[M][i--]);
      }
    }
    if (fill_R && cx.Rv[M]) {
      ESL_ALLOC(cx.Reldmax, sizeof(int) * (L+1));
      trckpt_el_compute_dmax(&cx, TRMODE_R, cx.Reldmax);
      cx.Relalpha = trckpt_el_deck_alloc(&cx, cx.Reldmax);
      for (j = 0; j <= L; j++) {
        if (cx.Reldmax[j] < 0) continue;
        int i = j;
        cx.Relalpha[j][0] = cx.Rr_pp[M][0];
        for (d = 1; d <= cx.Reldmax[j]; d++) cx.Relalpha[j][d] = FLogsum(cx.Relalpha[j][d-1], cx.Rr_pp[M][i--]);
      }
    }
  }

  /* ============================================================= */
  /* STEP OA: checkpointed OA max-DP -> roots + sqrt(M) seeds + b   */
  /* ============================================================= */
  ESL_ALLOC(JAoa, sizeof(float**) * M); ESL_ALLOC(LAoa, sizeof(float**) * M);
  ESL_ALLOC(RAoa, sizeof(float**) * M); ESL_ALLOC(Toa,  sizeof(float**) * M);
  for (v = 0; v < M; v++) { JAoa[v]=LAoa[v]=RAoa[v]=Toa[v]=NULL; }
  for (v = M-1; v >= 1; v--) {
    if (cx.Jv[v])              JAoa[v] = trckpt_deck_alloc(&cx, v);
    if (cx.Lv[v] && fill_L)    LAoa[v] = trckpt_deck_alloc(&cx, v);
    if (cx.Rv[v] && fill_R)    RAoa[v] = trckpt_deck_alloc(&cx, v);
    if (cm->sttype[v] == B_st) {
      if (cx.Tv[v] && fill_T)  Toa[v] = trckpt_deck_alloc(&cx, v);
      pin_tr_optacc_B(&cx, v, JAoa, LAoa, RAoa, Toa, NULL, NULL, NULL, NULL);
      if (preset_mode == TRMODE_T && fill_T && Toa[v] && L >= cx.jmin[v] && L <= cx.jmax[v]) {
        int jpv = L - cx.jmin[v];
        if (L >= hd_min(cp9b, v, jpv) && L <= hd_max(cp9b, v, jpv) && NOT_IMPOSSIBLE(cx.g_pty[v])) {
          int Lpv = L - hd_min(cp9b, v, jpv);
          if (Toa[v][jpv][Lpv] > oaT0) { oaT0 = Toa[v][jpv][Lpv]; b = v; }
        }
      }
      if (Toa[v]) { trckpt_deck_free(&cx, v, Toa[v]); Toa[v] = NULL; }
    } else {
      char **Jshv = (cx.Jv[v])              ? trckpt_cdeck_alloc(&cx, v) : NULL;
      char **Lshv = (cx.Lv[v] && fill_L)    ? trckpt_cdeck_alloc(&cx, v) : NULL;
      char **Rshv = (cx.Rv[v] && fill_R)    ? trckpt_cdeck_alloc(&cx, v) : NULL;
      trckpt_tr_optacc_deck(&cx, v, JAoa, LAoa, RAoa, NULL, NULL, NULL, Jshv, Lshv, Rshv);
      if (Jshv) trckpt_cdeck_free(&cx, v, Jshv);
      if (Lshv) trckpt_cdeck_free(&cx, v, Lshv);
      if (Rshv) trckpt_cdeck_free(&cx, v, Rshv);
    }
    if (L >= cx.jmin[v] && L <= cx.jmax[v]) {
      int jpv = L - cx.jmin[v];
      if (L >= hd_min(cp9b, v, jpv) && L <= hd_max(cp9b, v, jpv) && NOT_IMPOSSIBLE(cx.g_pty[v])) {
        int Lpv = L - hd_min(cp9b, v, jpv);
        if (preset_mode==TRMODE_J && cx.Jv[v]           && JAoa[v][jpv][Lpv] > oaJ0) { oaJ0=JAoa[v][jpv][Lpv]; b=v; }
        if (preset_mode==TRMODE_L && cx.Lv[v] && fill_L && LAoa[v][jpv][Lpv] > oaL0) { oaL0=LAoa[v][jpv][Lpv]; b=v; }
        if (preset_mode==TRMODE_R && cx.Rv[v] && fill_R && RAoa[v][jpv][Lpv] > oaR0) { oaR0=RAoa[v][jpv][Lpv]; b=v; }
      }
    }
    /* linear reclaim: free y=v+Delta unless chain root or sqrt(M) seed */
    int y = v + Delta;
    if (y < M) {
      int is_root = (cm->stid[y]==ROOT_S || cm->stid[y]==BEGL_S || cm->stid[y]==BEGR_S);
      if (! is_root) {
        int keep = ((y % B) < Delta);
        if (! keep) {
          if (JAoa[y]) { trckpt_deck_free(&cx, y, JAoa[y]); JAoa[y]=NULL; }
          if (LAoa[y]) { trckpt_deck_free(&cx, y, LAoa[y]); LAoa[y]=NULL; }
          if (RAoa[y]) { trckpt_deck_free(&cx, y, RAoa[y]); RAoa[y]=NULL; }
        }
      }
    }
  }
  { float best = (preset_mode==TRMODE_J)?oaJ0 : (preset_mode==TRMODE_L)?oaL0 : (preset_mode==TRMODE_R)?oaR0 : oaT0;
    pp = sreEXP2(best) / (float) L; }

  /* ============================================================= */
  /* STEP TB: mode-aware pinned-tree traceback (block-recompute)    */
  /* ============================================================= */
  ESL_ALLOC(tJa, sizeof(float**) * M); ESL_ALLOC(tLa, sizeof(float**) * M); ESL_ALLOC(tRa, sizeof(float**) * M);
  ESL_ALLOC(tJs, sizeof(char**)  * M); ESL_ALLOC(tLs, sizeof(char**)  * M); ESL_ALLOC(tRs, sizeof(char**)  * M);
  for (v = 0; v < M; v++) { tJa[v]=tLa[v]=tRa[v]=NULL; tJs[v]=tLs[v]=tRs[v]=NULL; }
  fctx.cx = &cx; fctx.M = M; fctx.B = B;
  fctx.JAoa = JAoa; fctx.LAoa = LAoa; fctx.RAoa = RAoa;
  fctx.tJa = tJa; fctx.tLa = tLa; fctx.tRa = tRa; fctx.tJs = tJs; fctx.tLs = tLs; fctx.tRs = tRs;
  fctx.cur_blk = -1; fctx.blk_lo = 0; fctx.blk_hi = -1;

  if ((status = trckpt_tr_optacc_traceback(cm, errbuf, L, preset_mode, b, pass_idx, bkind, kpin, blmode, brmode,
                                           cx.jmin, cx.jmax,
                                           tr_ckpt_ysh_fetch, &fctx, &tr)) != eslOK) goto ERROR;

  { int w; for (w = fctx.blk_lo; w <= fctx.blk_hi; w++) {
      if (tJa[w]) { trckpt_deck_free(&cx,w,tJa[w]); tJa[w]=NULL; }
      if (tLa[w]) { trckpt_deck_free(&cx,w,tLa[w]); tLa[w]=NULL; }
      if (tRa[w]) { trckpt_deck_free(&cx,w,tRa[w]); tRa[w]=NULL; }
      if (tJs[w]) { trckpt_cdeck_free(&cx,w,tJs[w]); tJs[w]=NULL; }
      if (tLs[w]) { trckpt_cdeck_free(&cx,w,tLs[w]); tLs[w]=NULL; }
      if (tRs[w]) { trckpt_cdeck_free(&cx,w,tRs[w]); tRs[w]=NULL; } } }

  if ((status = cm_TrPostCodeHB(cm, errbuf, L, emit_mx, tr, (ret_ppstr != NULL) ? &ppstr : NULL, &avgpp)) != eslOK) goto ERROR;


  for (v = 0; v < M; v++) { if (JAoa[v]) trckpt_deck_free(&cx,v,JAoa[v]); if (LAoa[v]) trckpt_deck_free(&cx,v,LAoa[v]); if (RAoa[v]) trckpt_deck_free(&cx,v,RAoa[v]); if (Toa[v]) trckpt_deck_free(&cx,v,Toa[v]); }
  free(JAoa); free(LAoa); free(RAoa); free(Toa); free(tJa); free(tLa); free(tRa); free(tJs); free(tLs); free(tRs);
  free(cx.deck_nc); free(cx.deck_njr); free(cx.ilsc); free(cx.ilsh); cx.ilsc = NULL; cx.ilsh = NULL; trckpt_io_free(&cx);
  if (cx.Jelalpha) trckpt_el_deck_free(&cx, cx.Jeldmax, cx.Jelalpha);
  if (cx.Lelalpha) trckpt_el_deck_free(&cx, cx.Leldmax, cx.Lelalpha);
  if (cx.Relalpha) trckpt_el_deck_free(&cx, cx.Reldmax, cx.Relalpha);
  if (cx.el_esc)   free(cx.el_esc);
  if (cx.Jeldmax)  free(cx.Jeldmax);
  if (cx.Leldmax)  free(cx.Leldmax);
  if (cx.Reldmax)  free(cx.Reldmax);

  if (ret_ppstr != NULL) *ret_ppstr = ppstr; else free(ppstr);
  if (ret_tr    != NULL) *ret_tr    = tr;    else FreeParsetree(tr);
  if (ret_mode  != NULL) *ret_mode  = preset_mode;
  if (ret_avgpp != NULL) *ret_avgpp = avgpp;
  if (ret_pp    != NULL) *ret_pp    = pp;
  return eslOK;

 ERROR:
  if (JAoa) { for (v=0;v<M;v++) if (JAoa[v]) trckpt_deck_free(&cx,v,JAoa[v]); free(JAoa); }
  if (LAoa) { for (v=0;v<M;v++) if (LAoa[v]) trckpt_deck_free(&cx,v,LAoa[v]); free(LAoa); }
  if (RAoa) { for (v=0;v<M;v++) if (RAoa[v]) trckpt_deck_free(&cx,v,RAoa[v]); free(RAoa); }
  if (Toa)  { for (v=0;v<M;v++) if (Toa[v])  trckpt_deck_free(&cx,v,Toa[v]);  free(Toa); }
  if (tJa)  { for (v=0;v<M;v++) if (tJa[v])  trckpt_deck_free(&cx,v,tJa[v]);  free(tJa); }
  if (tLa)  { for (v=0;v<M;v++) if (tLa[v])  trckpt_deck_free(&cx,v,tLa[v]);  free(tLa); }
  if (tRa)  { for (v=0;v<M;v++) if (tRa[v])  trckpt_deck_free(&cx,v,tRa[v]);  free(tRa); }
  if (tJs)  { for (v=0;v<M;v++) if (tJs[v])  trckpt_cdeck_free(&cx,v,tJs[v]); free(tJs); }
  if (tLs)  { for (v=0;v<M;v++) if (tLs[v])  trckpt_cdeck_free(&cx,v,tLs[v]); free(tLs); }
  if (tRs)  { for (v=0;v<M;v++) if (tRs[v])  trckpt_cdeck_free(&cx,v,tRs[v]); free(tRs); }
  if (cx.deck_nc)  free(cx.deck_nc);
  if (cx.ilsc) free(cx.ilsc);
  trckpt_io_free(&cx);
  if (cx.ilsh) free(cx.ilsh);
  if (cx.deck_njr) free(cx.deck_njr);
  if (cx.Jelalpha) trckpt_el_deck_free(&cx, cx.Jeldmax, cx.Jelalpha);
  if (cx.Lelalpha) trckpt_el_deck_free(&cx, cx.Leldmax, cx.Lelalpha);
  if (cx.Relalpha) trckpt_el_deck_free(&cx, cx.Reldmax, cx.Relalpha);
  if (cx.el_esc)   free(cx.el_esc);
  if (cx.Jeldmax)  free(cx.Jeldmax);
  if (cx.Leldmax)  free(cx.Leldmax);
  if (cx.Reldmax)  free(cx.Reldmax);
  if (tr)    FreeParsetree(tr);
  if (ppstr) free(ppstr);
  return status;
}

/*****************************************************************
 * Brief 26_0430-225: cm_CheckptTrAlignSizeNeededHB() -- pre-alignment
 * memory estimator for the --ckpt engine family, TRUNCATED (rung-4).
 *
 * Same structural-replay strategy as cm_CheckptAlignSizeNeededHB()
 * (cm_dpalign.c), applied to the trunc engine family in this file.  The
 * only structural difference: each CM state v can carry up to THREE
 * simultaneously-live planes (J always if Jvalid[v]; L if Lvalid[v] &&
 * fill_L; R if Rvalid[v] && fill_R -- cm_dpalign_trunc.c:5081-5083), plus
 * a B-state-only T plane that's always computed-then-immediately-freed
 * (cm_dpalign_trunc.c:5107-5127's TAtmp, contributes only a transient
 * one-state charge, never part of the retained working set).  fill_L/
 * fill_R/fill_T come from cm_TrFillFromMode(preset_mode, ...), so unlike
 * the non-trunc estimator this one takes preset_mode as an input (the
 * real engines do too -- there is no mode-independent trunc estimate).
 *
 * bps>0 (has bifurcations) dispatch mirrors do_trckpt_r4 in cm_alndata.c
 * (~1038-1044): THREE sequential passes -- cm_CheckptTrCYKAlignHB() (pass
 * 1, k*-discovery), cm_CheckptTrPostAlignHB() (pass 2, posterior),
 * cm_CheckptTrOptAccAlignHB() (pass 3, OptAcc) -- each pass's arrays fully
 * freed before the next starts, so the true peak is the MAX over passes,
 * not their sum.  bps=0 (do_trckpt, cm_CheckptTrAlignHB) replays that
 * single combined-pass function directly.
 *
 * NOTE (scoped assumption, flagged for brief 26_0430-226): the CYK-trunc and
 * OptAcc-trunc passes' retention rule (roots never freed via an is_root
 * guard + Delta-window seeds + block-recompute TB) was confirmed
 * structurally identical to the Post-trunc pass (which this file reads in
 * full: cm_dpalign_trunc.c:5074-5266) via a targeted grep of their STEP
 * headers (is_root guards at cm_dpalign_trunc.c:5132/6083, Delta/B setup
 * at 4574-4589/5982-5997, block TB at 4676-4682/6106-6112) -- NOT via an
 * independent full read of every line in those two functions the way
 * Post-trunc was.  If the self-check below shows CYK-trunc or OA-trunc
 * off by >2x, re-derive from a full read of cm_dpalign_trunc.c:4527-4900
 * (CYK) / 5910-6300 (OA) rather than trusting this transcription.
 *****************************************************************/

typedef struct { int64_t cur, peak; } MXEST_SHB;
static void mxest_shb_alloc(MXEST_SHB *s, int64_t nc, size_t elemsz) { if (nc<0) nc=0; s->cur += nc*(int64_t)elemsz; if (s->cur > s->peak) s->peak = s->cur; }
static void mxest_shb_free (MXEST_SHB *s, int64_t nc, size_t elemsz) { if (nc<0) nc=0; s->cur -= nc*(int64_t)elemsz; }

static void
mxest_tr_deck_nc(CM_t *cm, CP9Bands_t *cp9b, int64_t *deck_nc, int *deck_njr)
{
  int v, jp;
  for (v = 0; v < cm->M; v++) {
    int njr = cp9b->jmax[v] - cp9b->jmin[v] + 1; if (njr < 0) njr = 0;
    deck_njr[v] = njr;
    int64_t nc = 0;
    for (jp = 0; jp < njr; jp++) { int w = hd_max(cp9b, v, jp) - hd_min(cp9b, v, jp) + 1; if (w > 0) nc += w; }
    deck_nc[v] = nc;
  }
}

/* how many of {J,L,R} are live planes for state v under this mode -- mirrors
 * cm_dpalign_trunc.c:5081-5083 exactly (T excluded: transient only). */
static int
mxest_tr_modes(CM_t *cm, CP9Bands_t *cp9b, int v, int fill_L, int fill_R)
{
  int modes = (cp9b->Jvalid[v] ? 1 : 0) + ((cp9b->Lvalid[v] && fill_L) ? 1 : 0) + ((cp9b->Rvalid[v] && fill_R) ? 1 : 0);
  return modes;
}

/* brief 26_0430-226: banded EL-deck cell count, duplicated from cm_dpalign.c's
 * mxest_el_nc() (static there, not shared across translation units -- same
 * duplicated-per-file convention this file already follows for mxest_shb_
 * and mxest_tr_deck_nc rather than mxest_deck_nc). The non-trunc --ckpt estimator
 * already models this banded EL cost via mxest_el_nc(); this file's trunc
 * estimator never did (brief 26_0430-225's own flagged, scoped-out gap; confirmed as
 * the dominant cause of the trunc-local under-estimate found in brief 26_0430-226's
 * validation -- present in every trunc-local bps>0 family tested, absent in
 * trunc-global for the same CMs/sequences where CMH_LOCAL_END is off).
 * Modeled once per mode-plane (J/L/R), added as a conservative peak-additive
 * term below rather than precisely interleaved into each pass's alloc/free
 * timeline (that would need a full read of cm_CheckptTr{CYK,OptAcc}AlignHB's
 * EL handling, which brief 26_0430-225 explicitly did NOT do -- grep-confirmed
 * structural parity only). Being additive-not-interleaved makes this a safe
 * upper bound, not a byte-exact replay. */
static int64_t
mxest_tr_el_nc(CM_t *cm, CP9Bands_t *cp9b, int L, int *deck_njr)
{
  int   status;
  int   v, jp, r;
  int  *eldmax = NULL;
  int64_t nc = 0;
  ESL_ALLOC(eldmax, sizeof(int) * (L+1));
  for (r = 0; r <= L; r++) eldmax[r] = -1;
  for (v = 0; v < cm->M; v++) {
    if (! NOT_IMPOSSIBLE(cm->endsc[v])) continue;
    int sd  = StateDelta(cm->sttype[v]);
    int sdr = StateRightDelta(cm->sttype[v]);
    for (jp = 0; jp < deck_njr[v]; jp++) {
      int j_band = cp9b->jmin[v] + jp;
      r = j_band - sdr;
      if (r < 0 || r > L) continue;
      int dmax_here = hd_max(cp9b, v, jp) - sd;
      if (dmax_here > r) dmax_here = r;
      if (dmax_here > eldmax[r]) eldmax[r] = dmax_here;
    }
  }
  for (r = 0; r <= L; r++) if (eldmax[r] >= 0) nc += (eldmax[r]+1);
  free(eldmax);
  return nc;
 ERROR:
  if (eldmax) free(eldmax);
  cm_Fail("mxest_tr_el_nc(): memory allocation error");
  return 0;
}

/* bps=0 (pure MATL chain), replays cm_CheckptTrAlignHB() -- same STEP A/B/
 * OA/TB shape as the non-trunc bps=0 engine, J/L/R-tripled per mxest_tr_modes.
 * Grep-confirmed structural parity with cm_CheckptTrPostAlignHB (which this
 * file DOES read in full) rather than an independent full read of
 * cm_CheckptTrAlignHB itself (cm_dpalign_trunc.c:3079-2974ish) -- same
 * scoped-assumption caveat as the file header above. */
static int64_t
mxest_tr_ckpt_bps0_peak(CM_t *cm, CP9Bands_t *cp9b, int L, int64_t *deck_nc, int fill_L, int fill_R)
{
  int M = cm->M, v, k;
  int Delta = 0, Delta_p = 0;
  for (v = 0; v < M; v++) {
    if (cm->sttype[v] != E_st && cm->sttype[v] != B_st) {
      int ymax = cm->cfirst[v]+cm->cnum[v]-1; if (ymax-v > Delta) Delta = ymax-v;
    }
    if (cm->pnum[v] > 0 && cm->stid[v] != BEGL_S && cm->stid[v] != BEGR_S) {
      int ymin_par = cm->plast[v]-cm->pnum[v]+1; if (v-ymin_par > Delta_p) Delta_p = v-ymin_par;
    }
  }
  int B = (int)(sqrt((double)M)+0.5); if (B < 1) B = 1;

  MXEST_SHB sh; sh.cur = sh.peak = 0;
  char *aliveA = calloc(M, 1), *aliveBa = calloc(M, 1), *aliveBb = calloc(M, 1), *aliveOA = calloc(M, 1);

  for (v = M-1; v >= 0; v--) {
    int modes = mxest_tr_modes(cm, cp9b, v, fill_L, fill_R);
    aliveA[v] = 1; mxest_shb_alloc(&sh, (int64_t)modes * deck_nc[v], sizeof(float));
    int y = v + Delta;
    if (y < M && aliveA[y] && cm->stid[y] != ROOT_S && cm->stid[y] != BEGL_S && cm->stid[y] != BEGR_S) {
      if ((y % B) < Delta) { /* retain */ }
      else { int ym = mxest_tr_modes(cm, cp9b, y, fill_L, fill_R); aliveA[y] = 0; mxest_shb_free(&sh, (int64_t)ym * deck_nc[y], sizeof(float)); }
    }
  }
  int nblocks = (M + B - 1) / B;
  for (k = 0; k < nblocks; k++) {
    int lo = k*B, hi = ESL_MIN((k+1)*B-1, M-1);
    for (v = hi; v >= lo; v--) { int modes = mxest_tr_modes(cm, cp9b, v, fill_L, fill_R); aliveBa[v] = 1; mxest_shb_alloc(&sh, (int64_t)modes * deck_nc[v], sizeof(float)); }
    for (v = lo; v <= hi; v++) {
      int modes = mxest_tr_modes(cm, cp9b, v, fill_L, fill_R);
      aliveBb[v] = 1; mxest_shb_alloc(&sh, (int64_t)modes * deck_nc[v], sizeof(float));
      aliveBa[v] = 0; mxest_shb_free(&sh, (int64_t)modes * deck_nc[v], sizeof(float));
      int old = v - Delta_p - 1;
      if (old >= 0 && aliveBb[old]) { int om = mxest_tr_modes(cm, cp9b, old, fill_L, fill_R); aliveBb[old] = 0; mxest_shb_free(&sh, (int64_t)om * deck_nc[old], sizeof(float)); }
    }
  }
  for (v = 0; v < M; v++) if (aliveBb[v]) { int modes = mxest_tr_modes(cm, cp9b, v, fill_L, fill_R); aliveBb[v] = 0; mxest_shb_free(&sh, (int64_t)modes * deck_nc[v], sizeof(float)); }

  for (v = M-1; v >= 0; v--) {
    int modes = mxest_tr_modes(cm, cp9b, v, fill_L, fill_R);
    mxest_shb_alloc(&sh, deck_nc[v], sizeof(char)); mxest_shb_free(&sh, deck_nc[v], sizeof(char)); /* transient ysh */
    aliveOA[v] = 1; mxest_shb_alloc(&sh, (int64_t)modes * deck_nc[v], sizeof(float));
    int y = v + Delta;
    if (y < M && aliveOA[y] && cm->stid[y] != ROOT_S && cm->stid[y] != BEGL_S && cm->stid[y] != BEGR_S) {
      if ((y % B) < Delta) { /* retain */ }
      else { int ym = mxest_tr_modes(cm, cp9b, y, fill_L, fill_R); aliveOA[y] = 0; mxest_shb_free(&sh, (int64_t)ym * deck_nc[y], sizeof(float)); }
    }
  }
  { int64_t worst_blk_nc = 0; int lo, hi, w;
    for (lo = 0; lo < M; lo += B) { hi = ESL_MIN(lo+B-1, M-1); int64_t blk_nc = 0;
      for (w = lo; w <= hi; w++) blk_nc += (int64_t) mxest_tr_modes(cm, cp9b, w, fill_L, fill_R) * deck_nc[w];
      if (blk_nc > worst_blk_nc) worst_blk_nc = blk_nc; }
    mxest_shb_alloc(&sh, worst_blk_nc, sizeof(float) + sizeof(char));
    mxest_shb_free (&sh, worst_blk_nc, sizeof(float) + sizeof(char)); }

  free(aliveA); free(aliveBa); free(aliveBb); free(aliveOA);
  return sh.peak;
}

/* bps>0 pass 1 (CYK-trunc, k*-discovery): roots-never-freed + Delta window +
 * block TB, J/L/R-tripled.  See file-header caveat re: grep- vs full-read-
 * confirmed structure. */
static int64_t
mxest_tr_ckpt_cyk_r3_peak(CM_t *cm, CP9Bands_t *cp9b, int L, int64_t *deck_nc, int fill_L, int fill_R)
{
  int M = cm->M, v;
  int Delta = 0;
  for (v = 0; v < M; v++) {
    if (cm->sttype[v] != E_st && cm->sttype[v] != B_st) { int ymax = cm->cfirst[v]+cm->cnum[v]-1; if (ymax-v > Delta) Delta = ymax-v; }
  }
  int B = (int)(sqrt((double)M)+0.5); if (B < 1) B = 1;
  MXEST_SHB sh; sh.cur = sh.peak = 0;
  char *alive = calloc(M, 1);
  for (v = M-1; v >= 0; v--) {
    int modes = mxest_tr_modes(cm, cp9b, v, fill_L, fill_R);
    if (cm->sttype[v] != B_st) { mxest_shb_alloc(&sh, deck_nc[v], sizeof(char)); mxest_shb_free(&sh, deck_nc[v], sizeof(char)); }
    alive[v] = 1; mxest_shb_alloc(&sh, (int64_t)modes * deck_nc[v], sizeof(float));
    int y = v + Delta;
    if (y < M && alive[y] && cm->stid[y] != ROOT_S && cm->stid[y] != BEGL_S && cm->stid[y] != BEGR_S) {
      if ((y % B) < Delta) { /* retain */ }
      else { int ym = mxest_tr_modes(cm, cp9b, y, fill_L, fill_R); alive[y] = 0; mxest_shb_free(&sh, (int64_t)ym * deck_nc[y], sizeof(float)); }
    }
  }
  { int64_t worst_blk_nc = 0; int lo, hi, w;
    for (lo = 0; lo < M; lo += B) { hi = ESL_MIN(lo+B-1, M-1); int64_t blk_nc = 0;
      for (w = lo; w <= hi; w++) blk_nc += (int64_t) mxest_tr_modes(cm, cp9b, w, fill_L, fill_R) * deck_nc[w];
      if (blk_nc > worst_blk_nc) worst_blk_nc = blk_nc; }
    mxest_shb_alloc(&sh, worst_blk_nc, sizeof(float) + sizeof(char));
    mxest_shb_free (&sh, worst_blk_nc, sizeof(float) + sizeof(char)); }
  free(alive);
  return sh.peak;
}

/* bps>0 pass 2 (Post-trunc): fully read (cm_dpalign_trunc.c:5074-5266),
 * including bounded co-floor reclaim (5251-5265). */
static int64_t
mxest_tr_ckpt_post_r3_peak(CM_t *cm, CP9Bands_t *cp9b, int L, int64_t *deck_nc, int fill_L, int fill_R)
{
  int M = cm->M, v, k;
  int Delta = 0, Delta_p = 0;
  for (v = 0; v < M; v++) {
    if (cm->sttype[v] != E_st && cm->sttype[v] != B_st) { int ymax = cm->cfirst[v]+cm->cnum[v]-1; if (ymax-v > Delta) Delta = ymax-v; }
    if (cm->pnum[v] > 0 && cm->stid[v] != BEGL_S && cm->stid[v] != BEGR_S) { int ymin_par = cm->plast[v]-cm->pnum[v]+1; if (v-ymin_par > Delta_p) Delta_p = v-ymin_par; }
  }
  int B = (int)(sqrt((double)M)+0.5); if (B < 1) B = 1;
  MXEST_SHB sh; sh.cur = sh.peak = 0;
  char *aliveA = calloc(M, 1), *aliveBa = calloc(M, 1), *aliveBb = calloc(M, 1);

  /* STEP A: 5104-5140 (T computed at B states, freed immediately: 5127) */
  for (v = M-1; v >= 1; v--) {
    int modes = mxest_tr_modes(cm, cp9b, v, fill_L, fill_R);
    aliveA[v] = 1; mxest_shb_alloc(&sh, (int64_t)modes * deck_nc[v], sizeof(float));
    if (cm->sttype[v] == B_st) { mxest_shb_alloc(&sh, deck_nc[v], sizeof(float)); mxest_shb_free(&sh, deck_nc[v], sizeof(float)); } /* TAtmp */
    int y = v + Delta;
    if (y < M) {
      int is_root = (cm->stid[y]==ROOT_S || cm->stid[y]==BEGL_S || cm->stid[y]==BEGR_S);
      if (! is_root && aliveA[y]) {
        if ((y % B) < Delta) { /* retain */ }
        else { int ym = mxest_tr_modes(cm, cp9b, y, fill_L, fill_R); aliveA[y] = 0; mxest_shb_free(&sh, (int64_t)ym * deck_nc[y], sizeof(float)); }
      }
    }
  }

  /* STEP B: 5183-5270 */
  int nblocks = (M + B - 1) / B;
  for (k = 0; k < nblocks; k++) {
    int lo = k*B, hi = ESL_MIN((k+1)*B-1, M-1);
    for (v = hi; v >= lo; v--) { if (v==0) continue; int modes = mxest_tr_modes(cm, cp9b, v, fill_L, fill_R); aliveBa[v] = 1; mxest_shb_alloc(&sh, (int64_t)modes * deck_nc[v], sizeof(float)); }
    for (v = lo; v <= hi; v++) {
      if (v==0) continue;
      int modes = mxest_tr_modes(cm, cp9b, v, fill_L, fill_R);
      aliveBb[v] = 1; mxest_shb_alloc(&sh, (int64_t)modes * deck_nc[v], sizeof(float));
      aliveBa[v] = 0; mxest_shb_free(&sh, (int64_t)modes * deck_nc[v], sizeof(float));
      int old = v - Delta_p - 1;
      if (old >= 0 && cm->sttype[old] != B_st && aliveBb[old]) { int om = mxest_tr_modes(cm, cp9b, old, fill_L, fill_R); aliveBb[old] = 0; mxest_shb_free(&sh, (int64_t)om * deck_nc[old], sizeof(float)); }
      if (cm->stid[v] == BEGL_S || cm->stid[v] == BEGR_S) {
        int yB = cm->plast[v]; int begl = cm->cfirst[yB], begr = cm->cnum[yB];
        int second = (begl > begr) ? begl : begr;
        if (v == second) {
          if (aliveBb[yB])  { int m = mxest_tr_modes(cm, cp9b, yB,   fill_L, fill_R); aliveBb[yB]  = 0; mxest_shb_free(&sh, (int64_t)m * deck_nc[yB],   sizeof(float)); }
          if (aliveA[begl]) { int m = mxest_tr_modes(cm, cp9b, begl, fill_L, fill_R); aliveA[begl] = 0; mxest_shb_free(&sh, (int64_t)m * deck_nc[begl], sizeof(float)); }
          if (aliveA[begr]) { int m = mxest_tr_modes(cm, cp9b, begr, fill_L, fill_R); aliveA[begr] = 0; mxest_shb_free(&sh, (int64_t)m * deck_nc[begr], sizeof(float)); }
        }
      }
    }
  }
  for (v = 0; v < M; v++) if (aliveBb[v]) { int modes = mxest_tr_modes(cm, cp9b, v, fill_L, fill_R); aliveBb[v] = 0; mxest_shb_free(&sh, (int64_t)modes * deck_nc[v], sizeof(float)); }

  free(aliveA); free(aliveBa); free(aliveBb);
  return sh.peak;
}

/* bps>0 pass 3 (OptAcc-trunc): roots-never-freed + Delta window + block TB.
 * See file-header caveat re: grep- vs full-read-confirmed structure. */
static int64_t
mxest_tr_ckpt_oa_r3_peak(CM_t *cm, CP9Bands_t *cp9b, int L, int64_t *deck_nc, int fill_L, int fill_R)
{
  int M = cm->M, v;
  int Delta = 0;
  for (v = 0; v < M; v++) {
    if (cm->sttype[v] != E_st && cm->sttype[v] != B_st) { int ymax = cm->cfirst[v]+cm->cnum[v]-1; if (ymax-v > Delta) Delta = ymax-v; }
  }
  int B = (int)(sqrt((double)M)+0.5); if (B < 1) B = 1;
  MXEST_SHB sh; sh.cur = sh.peak = 0;
  char *alive = calloc(M, 1);
  for (v = M-1; v >= 0; v--) {
    int modes = mxest_tr_modes(cm, cp9b, v, fill_L, fill_R);
    if (cm->sttype[v] != B_st) { mxest_shb_alloc(&sh, deck_nc[v], sizeof(char)); mxest_shb_free(&sh, deck_nc[v], sizeof(char)); }
    alive[v] = 1; mxest_shb_alloc(&sh, (int64_t)modes * deck_nc[v], sizeof(float));
    int y = v + Delta;
    if (y < M && alive[y] && cm->stid[y] != ROOT_S && cm->stid[y] != BEGL_S && cm->stid[y] != BEGR_S) {
      if ((y % B) < Delta) { /* retain */ }
      else { int ym = mxest_tr_modes(cm, cp9b, y, fill_L, fill_R); alive[y] = 0; mxest_shb_free(&sh, (int64_t)ym * deck_nc[y], sizeof(float)); }
    }
  }
  { int64_t worst_blk_nc = 0; int lo, hi, w;
    for (lo = 0; lo < M; lo += B) { hi = ESL_MIN(lo+B-1, M-1); int64_t blk_nc = 0;
      for (w = lo; w <= hi; w++) blk_nc += (int64_t) mxest_tr_modes(cm, cp9b, w, fill_L, fill_R) * deck_nc[w];
      if (blk_nc > worst_blk_nc) worst_blk_nc = blk_nc; }
    mxest_shb_alloc(&sh, worst_blk_nc, sizeof(float) + sizeof(char));
    mxest_shb_free (&sh, worst_blk_nc, sizeof(float) + sizeof(char)); }
  free(alive);
  return sh.peak;
}

/* Function: cm_CheckptTrAlignSizeNeededHB()
 * Incept:   Brief 26_0430-225
 *
 * Purpose:  Truncated analogue of cm_CheckptAlignSizeNeededHB() (see that
 *           function's header, cm_dpalign.c, for the general strategy).
 *           <preset_mode> (TRMODE_J/L/R/T) selects which marginal planes
 *           are live, exactly as it does for the real engines
 *           (cm_TrFillFromMode()).
 *
 * Args:     cm, errbuf, L  - usual
 *           preset_mode    - TRMODE_J/L/R/T (which mode this alignment pass resolves to)
 *           cp9_kmin,cp9_kmax - brief 26_0430-226: the k-bands the CALLER's own
 *                         CP9 band-derivation pass actually used, [0..1..L], or
 *                         NULL/NULL if unbanded cp9_Seq2Bands() -- see
 *                         cm_CheckptAlignSizeNeededHB()'s (cm_dpalign.c) fuller
 *                         comment on why this can't be assumed by this function.
 *           ret_ckptdpmb   - RETURN: peak checkpointed CM-DP working-set Mb
 *           ret_emxmb      - RETURN: emit_mx (CM_TR_HB_EMIT_MX) size, Mb
 *           ret_cp9mxmb    - RETURN: CP9 fwd+bck matrices, Mb, for the band
 *                         representation cp9_kmin/cp9_kmax describe
 *           ret_totmb      - RETURN: sum of the above
 *
 * Returns:  <eslOK> on success; <eslEINCOMPAT> if cm->cp9b is NULL or preset_mode is invalid.
 */
int
cm_CheckptTrAlignSizeNeededHB(CM_t *cm, char *errbuf, int L, char preset_mode, int *cp9_kmin, int *cp9_kmax,
                              float *ret_ckptdpmb, float *ret_emxmb, float *ret_cp9mxmb, float *ret_totmb)
{
  int status;
  int fill_L, fill_R, fill_T;
  if (cm->cp9b == NULL) ESL_FAIL(eslEINCOMPAT, errbuf, "cm_CheckptTrAlignSizeNeededHB(): cm->cp9b is NULL");
  if ((status = cm_TrFillFromMode(preset_mode, &fill_L, &fill_R, &fill_T)) != eslOK)
    ESL_FAIL(status, errbuf, "cm_CheckptTrAlignSizeNeededHB(): bad preset_mode");
  CP9Bands_t *cp9b = cm->cp9b;
  int M = cm->M;
  int has_bif = (CMCountStatetype(cm, B_st) > 0) ? TRUE : FALSE;

  int64_t *deck_nc = NULL; int *deck_njr = NULL;
  ESL_ALLOC(deck_nc,  sizeof(int64_t) * M);
  ESL_ALLOC(deck_njr, sizeof(int)     * M);
  mxest_tr_deck_nc(cm, cp9b, deck_nc, deck_njr);

  int64_t peak_bytes;
  if (! has_bif) {
    peak_bytes = mxest_tr_ckpt_bps0_peak(cm, cp9b, L, deck_nc, fill_L, fill_R);
  } else {
    int64_t cyk_peak  = mxest_tr_ckpt_cyk_r3_peak (cm, cp9b, L, deck_nc, fill_L, fill_R);
    int64_t post_peak = mxest_tr_ckpt_post_r3_peak(cm, cp9b, L, deck_nc, fill_L, fill_R);
    int64_t oa_peak   = mxest_tr_ckpt_oa_r3_peak  (cm, cp9b, L, deck_nc, fill_L, fill_R);
    peak_bytes = ESL_MAX(cyk_peak, ESL_MAX(post_peak, oa_peak));
  }
  /* brief 26_0430-226: EL decks (banded, one per active J/L/R plane) were
   * never modeled here at all -- see mxest_tr_el_nc()'s comment above. Added
   * as a conservative peak-additive term (safe upper bound), not interleaved
   * into the per-pass alloc/free timeline above. */
  if (cm->flags & CMH_LOCAL_END) {
    int planes = (fill_L?1:0) + (fill_R?1:0) + 1; /* J always live */
    int64_t el_nc = mxest_tr_el_nc(cm, cp9b, L, deck_njr);
    peak_bytes += (int64_t)planes * el_nc * sizeof(float);
  }

  /* brief 26_0430-226: cp9mxmb now reflects whichever band representation the
   * caller actually used -- see cm_CheckptAlignSizeNeededHB()'s (cm_dpalign.c)
   * fuller comment on cp9_kmin/cp9_kmax. */
  float emxmb = 0., cp9mxmb = 0.;
  if ((status = cm_tr_hb_emit_mx_SizeNeeded(cm, errbuf, cp9b, L, NULL, NULL, &emxmb)) != eslOK) goto ERROR;
  cp9mxmb = SizeNeededCP9Matrix(L, cm->cp9->M, cp9_kmin, cp9_kmax);
  cp9mxmb += cp9mxmb;

  float ckptdpmb = (float) (peak_bytes / 1000000.);
  float totmb = ckptdpmb + emxmb + cp9mxmb;

  if (ret_ckptdpmb != NULL) *ret_ckptdpmb = ckptdpmb;
  if (ret_emxmb    != NULL) *ret_emxmb    = emxmb;
  if (ret_cp9mxmb  != NULL) *ret_cp9mxmb  = cp9mxmb;
  if (ret_totmb    != NULL) *ret_totmb    = totmb;

  free(deck_nc); free(deck_njr);
  return eslOK;

 ERROR:
  if (deck_nc)  free(deck_nc);
  if (deck_njr) free(deck_njr);
  return status;
}

/* Function: cm_TrCYKInsideAlign()
 * based on cm_CYKInsideAlign()
 *
 * Date:     EPN, Fri Sep  9 15:35:06 2011
 *
 * Note:     Very similar to inside(), but slightly more efficient.
 *           Identical to cm_TrCYKInsideAlignHB() but HMM bands are not
 *           used.
 *
 * Purpose:  Perform trCYK alignment on a full sequence 1..L
 *           rooted at state 0. Very similar to cm_CYKInsideAlign()
 *           except we're doing truncated alignment and marginal 
 *           alignment modes are possible.
 *
 *           The caller may already know the mode of the optimal
 *           alignment, passed in as <preset_mode>. This will happen if
 *           we're being called from within a search pipeline, for
 *           example. If the caller does not know the optimal mode yet
 *           (e.g. if we're being called for 'cmalign'), <preset_mode>
 *           will be TRMODE_UNKNOWN. In this case, we allow all modes.
 *
 *           The mode of the optimal parsetree is returned in <ret_mode>,
 *           it has score <ret_sc>.
 *
 *           We deal with truncated begins by keeping track of the
 *           optimal state that we could enter and account for the
 *           whole target sequence in each mode: {J,L,R,T}b = argmax_v
 *           {J,L,R,T}alpha_v(1,L) + log t_0(v), and
 *           {J,L,R,T}alpha[0][L][L] is the score for that. For the
 *           mode that gives the optimal alignment, <ret_b> is that
 *           mode's b and <ret_sc> is that modes alpha[0][L][L]
 *           sc. For example if Jalpha[0][L][L] is the optimal score,
 *           a local alignment into state Jb in joint marginal mode is
 *           optimal and <ret_b> = Jb and <ret_sc> = Jbsc.
 *
 *           All alignments must use truncated begins when computing
 *           truncated alignments. The penalty for the begin is
 *           different depending on if we're in local mode or not and
 *           what the value of <pass_idx> is. 
 * 
 * Args:     cm          - the model    [0..M-1]
 *           errbuf      - char buffer for reporting errors
 *           dsq         - the digitaized sequence [1..L]   
 *           L           - length of target sequence, we align 1..L
 *           size_limit  - max number of Mb for DP matrix, if matrix is bigger return eslERANGE 
 *           preset_mode - the pre-determined alignment mode, or TRMODE_UNKNOWN to allow any mode
 *           pass_idx    - pipeline pass index, indicates what truncation penalty to use
 *           mx          - dp matrix 
 *           shmx        - shadow matrix
 *           ret_b       - RETURN: best internal entry state for optimal mode, if local begins are on
 *           ret_mode    - RETURN: mode of optimal CYK parsetree (TRMODE_J | TRMODE_L | TRMODE_R | TRMODE_T)
 *           ret_sc      - RETURN: score of optimal, CYK parsetree in any mode (max of mx->{J,L,R,T}alpha[0][L][L])
 *                       
 * Returns:  <eslOK> on success.
 *
 * Throws:   <eslERANGE> if required mx or shmx size exceeds <size_limit>
 *           In this case alignment has been aborted, <ret_*> variables are not valid
 */
int
cm_TrCYKInsideAlign(CM_t *cm, char *errbuf, ESL_DSQ *dsq, int L, float size_limit, char preset_mode, int pass_idx,
		    CM_TR_MX *mx, CM_TR_SHADOW_MX *shmx, int *ret_b, char *ret_mode, float *ret_sc)
{
  int      status;          /* easel status code */
  int      v,y,z;	    /* indices for states  */
  int      j,d,i,k;	    /* indices in sequence dimensions */
  float    sc;		    /* a temporary variable holding a score */
  int      yoffset;	    /* y=base+offset -- counter in child states that v can transit to */
  float   *el_scA;          /* [0..d..W-1] probability of local end emissions of length d */
  int      sd;              /* StateDelta(cm->sttype[v]) */
  int      sdl;             /* StateLeftDelta(cm->sttype[v] */
  int      sdr;             /* StateRightDelta(cm->sttype[v] */
  int      j_sdr;           /* j - sdr */
  int      d_sd;            /* d - sd */
  int      d_sdl;           /* d - sdl */
  int      d_sdr;           /* d - sdr */
  float    tsc;             /* a transition score */
  int64_t  c;               /* 64-bit int counter */

  /* other variables used in truncated version, but not standard version (not in cm_CYKInsideAlign()) */
  int   b, Jb, Lb, Rb, Tb;      /* local entry state rooting overall and {J,L,R,T} optimal parsetrees using */
  char  mode = TRMODE_UNKNOWN;  /* truncation mode for obtaining optimal score <ret_sc> */
  int   Lyoffset0;              /* first yoffset to use for updating L matrix in IR/MR states, 1 if IR, 0 if MR */
  int   Ryoffset0;              /* first yoffset to use for updating R matrix in IL/ML states, 1 if IL, 0 if ML */
  int   fill_L, fill_R, fill_T; /* must we fill in the L, R, and T matrices? */
  int   pty_idx;                /* index for truncation penalty, determined by pass_idx */
  float trpenalty;              /* truncation penalty, differs based on pty_idx and if we're local or global */
  float    fl_bonus = cm_tr_FullLengthBonus(cm, preset_mode); /* full-length bonus in the mode choice (0. if mode is preset) */
  float    Jfl = IMPOSSIBLE, Jo = IMPOSSIBLE; /* best J root scores over full-length entries / all other J entries (only if fl_bonus != 0.) */
  int      Jflb = 0, Job = 0;                 /* entry states of those */

  /* the DP matrix */
  float ***Jalpha  = mx->Jdp; /* pointer to the Jalpha DP matrix */
  float ***Lalpha  = mx->Ldp; /* pointer to the Lalpha DP matrix */
  float ***Ralpha  = mx->Rdp; /* pointer to the Ralpha DP matrix */
  float ***Talpha  = mx->Tdp; /* pointer to the Talpha DP matrix */

  char  ***Jyshadow = shmx->Jyshadow; /* pointer to the Jyshadow matrix */
  char  ***Lyshadow = shmx->Lyshadow; /* pointer to the Lyshadow matrix */
  char  ***Ryshadow = shmx->Ryshadow; /* pointer to the Ryshadow matrix */
  int   ***Jkshadow = shmx->Jkshadow; /* pointer to the Jkshadow matrix */
  int   ***Lkshadow = shmx->Lkshadow; /* pointer to the Lkshadow matrix */
  int   ***Rkshadow = shmx->Rkshadow; /* pointer to the Rkshadow matrix */
  int   ***Tkshadow = shmx->Tkshadow; /* pointer to the Tkshadow matrix */
  char  ***Lkmode   = shmx->Lkmode;   /* pointer to the Lkmode matrix */
  char  ***Rkmode   = shmx->Rkmode;   /* pointer to the Rkmode matrix */

  /* Determine which matrices we need to fill in, based on <preset_mode>, if TRMODE_UNKNOWN, fill_L, fill_R, fill_T will all be set as TRUE */
  if((status = cm_TrFillFromMode(preset_mode, &fill_L, &fill_R, &fill_T)) != eslOK) ESL_FAIL(status, errbuf, "cm_TrCYKInsideAlign(), bogus mode: %d", preset_mode);

  /* Determine the truncation penalty index, from the pass_idx */
  if((pty_idx = cm_tr_penalties_IdxForPass(pass_idx)) == -1) ESL_FAIL(eslEINCOMPAT, errbuf, "cm_TrCYKInsideAlign(), unexpected pass idx: %d", pass_idx);

  /* Allocations and initializations  */
  Jb   = Lb   = Rb   = Tb   = b = 0; /* will be unchanged if local begins are off, *ret_b will be set as 0 */

  /* grow the matrices based on the current sequence and bands */
  if((status = cm_tr_mx_GrowTo       (cm, mx,   errbuf, L, size_limit)) != eslOK) return status;
  if((status = cm_tr_shadow_mx_GrowTo(cm, shmx, errbuf, L, size_limit)) != eslOK) return status;

  /* precalcuate all possible local end scores, for local end emits of 1..L residues */
  ESL_ALLOC(el_scA, sizeof(float) * (L+1));
  for(d = 0; d <= L; d++) el_scA[d] = cm->el_selfsc * d;

  /* initialize all cells of the matrix to IMPOSSIBLE */
  if(  mx->Jncells_valid   > 0)           esl_vec_FSet(mx->Jdp_mem, mx->Jncells_valid, IMPOSSIBLE);
  if(  mx->Lncells_valid   > 0 && fill_L) esl_vec_FSet(mx->Ldp_mem, mx->Lncells_valid, IMPOSSIBLE);
  if(  mx->Rncells_valid   > 0 && fill_R) esl_vec_FSet(mx->Rdp_mem, mx->Rncells_valid, IMPOSSIBLE);
  if(  mx->Tncells_valid   > 0 && fill_T) esl_vec_FSet(mx->Tdp_mem, mx->Tncells_valid, IMPOSSIBLE); 
  if(shmx->Jy_ncells_valid > 0)           for(c = 0; c < shmx->Jy_ncells_valid; c++) shmx->Jyshadow_mem[c] = USED_EL;
  if(shmx->Ly_ncells_valid > 0 && fill_L) for(c = 0; c < shmx->Ly_ncells_valid; c++) shmx->Lyshadow_mem[c] = USED_EL;
  if(shmx->Ry_ncells_valid > 0 && fill_R) for(c = 0; c < shmx->Ry_ncells_valid; c++) shmx->Ryshadow_mem[c] = USED_EL;
  /* for B states, shadow matrix holds k, length of right fragment, this will almost certainly be overwritten */
  if(shmx->Jk_ncells_valid > 0)           esl_vec_ISet(shmx->Jkshadow_mem, shmx->Jk_ncells_valid, 0);
  if(shmx->Lk_ncells_valid > 0 && fill_L) esl_vec_ISet(shmx->Lkshadow_mem, shmx->Lk_ncells_valid, 0);
  if(shmx->Rk_ncells_valid > 0 && fill_R) esl_vec_ISet(shmx->Rkshadow_mem, shmx->Rk_ncells_valid, 0);
  if(shmx->Tk_ncells_valid > 0 && fill_T) esl_vec_ISet(shmx->Tkshadow_mem, shmx->Tk_ncells_valid, 0);
  if(shmx->Lk_ncells_valid > 0 && fill_L) for(c = 0; c < shmx->Lk_ncells_valid; c++) shmx->Lkmode_mem[c] = TRMODE_J;
  if(shmx->Rk_ncells_valid > 0 && fill_R) for(c = 0; c < shmx->Rk_ncells_valid; c++) shmx->Rkmode_mem[c] = TRMODE_J;

  /* if local ends are on, replace the EL deck IMPOSSIBLEs with EL scores */
  if(cm->flags & CMH_LOCAL_END) { 
    for (j = 0; j <= L; j++) {
      for (d = 0;  d <= j; d++) { 
	Jalpha[cm->M][j][d] = el_scA[d];
      }
    }
    if(fill_L) { 
      for (j = 0; j <= L; j++) {
	for (d = 0;  d <= j; d++) { 
	  Lalpha[cm->M][j][d] = el_scA[d];
	}
      }
    }
    if(fill_R) { 
      for (j = 0; j <= L; j++) {
	for (d = 0;  d <= j; d++) { 
	  Ralpha[cm->M][j][d] = el_scA[d];
	}
      }
    }
  }

  /* Main recursion */
  for (v = cm->M-1; v > 0; v--) { /* almost to ROOT_S, we handle that differently */
    float const *esc_v = cm->oesc[v]; /* emission scores for state v */
    float const *tsc_v = cm->tsc[v];  /* transition scores for state v */
    float const *lmesc_v = cm->lmesc[v]; /* marginal left  emission scores for state v */
    float const *rmesc_v = cm->rmesc[v]; /* marginal right emission scores for state v */
    sd   = StateDelta(cm->sttype[v]);
    sdl  = StateLeftDelta(cm->sttype[v]);
    sdr  = StateRightDelta(cm->sttype[v]);

    /* re-initialize the J, L and R deck if we can do a local end from v */
    if(NOT_IMPOSSIBLE(cm->endsc[v])) {
      for (j = 0; j <= L; j++) { 
	for (d = sd; d <= j; d++) { 
	  Jalpha[v][j][d] = el_scA[d-sd] + cm->endsc[v];
	}
      }
      if(fill_L) { 
	for (j = 0; j <= L; j++) { 
	  for (d = sdl; d <= j; d++) { 
	    Lalpha[v][j][d] = el_scA[d-sdl] + cm->endsc[v];
	  }
	}
      }
      if(fill_R) { 
	for (j = 0; j <= L; j++) { 
	  for (d = sdr; d <= j; d++) { 
	    Ralpha[v][j][d] = el_scA[d-sdr] + cm->endsc[v];
	  }
	}
      }
    }
    /* otherwise this state's deck has already been initialized to IMPOSSIBLE */

    if(cm->sttype[v] == E_st) { 
      for (j = 0; j <= L; j++) {
	Jalpha[v][j][0] = 0.;
	if(fill_L) Lalpha[v][j][0] = 0.;
	if(fill_R) Ralpha[v][j][0] = 0.;
	/* rest of deck remains IMPOSSIBLE */
      }
    }
    else if(cm->sttype[v] == IL_st || cm->sttype[v] == ML_st) { 
      /* update alpha[v][j][d] cells, for IL states, loop nesting order is:
       * for j { for d { for y { } } } because they can self transit, and a 
       * alpha[v][j][d] cell must be complete (that is we must have looked at all children y) 
       * before can start calc'ing for alpha[v][j][d+1] 
       * We do ML states as well as IL states b/c they follow the same rules, 
       * and we're not worried about efficiency here.
       */
      
      /* In TrCYK: we need to treat R differently from and J and L
       * here, by doing separate 'for (yoffset...' loops for J and R
       * because we have to fully calculate Jalpha[v][j][d]) before we
       * can start to calculate Ralpha[v][j][d].
       */

      if(! StateIsDetached(cm, v)) { /* if we're detached (unreachable), leave all {J,L,R}alpha values as they were initialized, as IMPOSSIBLE */
	Ryoffset0 = cm->sttype[v] == IL_st ? 1 : 0; /* don't allow IL self transits in R mode */
	for (j = sdr; j <= L; j++) {
	  j_sdr = j - sdr;
	  for (d = sd; d <= j; d++) {
	    d_sd = d - sd;
	    i    = j - d + 1;
	    for (yoffset = 0; yoffset < cm->cnum[v]; yoffset++) {
	      y = cm->cfirst[v] + yoffset; 
	      if ((sc = Jalpha[y][j_sdr][d_sd] + tsc_v[yoffset]) > Jalpha[v][j][d]) {
		Jalpha[v][j][d]   = sc; 
		Jyshadow[v][j][d] = yoffset + TRMODE_J_OFFSET;
	      }
	      if (fill_L && (sc = Lalpha[y][j_sdr][d_sd] + tsc_v[yoffset]) > Lalpha[v][j][d]) {
		Lalpha[v][j][d]   = sc; 
		Lyshadow[v][j][d] = yoffset + TRMODE_L_OFFSET;
	      }
	    }
	    Jalpha[v][j][d] += esc_v[dsq[i]];
	    Jalpha[v][j][d]  = ESL_MAX(Jalpha[v][j][d], IMPOSSIBLE);
	    if(fill_L) { 
	      if(d >= 2) { 
		Lalpha[v][j][d] += esc_v[dsq[i]];
	      }
	      else { 
		Lalpha[v][j][d]   = esc_v[dsq[i]];
		Lyshadow[v][j][d] = USED_TRUNC_END;
	      }
	      Lalpha[v][j][d] = ESL_MAX(Lalpha[v][j][d], IMPOSSIBLE);
	    }
	    i--;

	    /* handle R separately */
	    if(fill_R) { 
	      /* note we use 'd', not 'd_sd' (which we used in the corresponding loop for J,L above) */
	      for (yoffset = Ryoffset0; yoffset < cm->cnum[v]; yoffset++) { /* using Ryoffset0 instead of 0 disallows IL self transits in R mode */
		y = cm->cfirst[v] + yoffset; 
		if ((sc = Jalpha[y][j_sdr][d] + tsc_v[yoffset]) > Ralpha[v][j][d]) { 
		  Ralpha[v][j][d] = sc; 
		  Ryshadow[v][j][d]= yoffset + TRMODE_J_OFFSET;
		}
		if ((sc = Ralpha[y][j_sdr][d] + tsc_v[yoffset]) > Ralpha[v][j][d]) { 
		  Ralpha[v][j][d] = sc;
		  Ryshadow[v][j][d] = yoffset + TRMODE_R_OFFSET;
		}
	      }
	      Ralpha[v][j][d] = ESL_MAX(Ralpha[v][j][d], IMPOSSIBLE);
	    }
	  }
	}
      } /* end of if(! StateIsDetached(cm,v )) */
    }
    else if(cm->sttype[v] == IR_st || cm->sttype[v] == MR_st) { 
      /* update alpha[v][j][d] cells, for IR states, loop nesting order is:
       * for j { for d { for y { } } } because they can self transit, and a 
       * alpha[v][j][d] cell must be complete (that is we must have looked at all children y) 
       * before can start calc'ing for alpha[v][j][d+1].
       * We do MR states as well as IR states b/c they follow the same rules, 
       * and we're not worried about efficiency here.
       */

      /* In TrCYK: we need to treat L differently from and J and R
       * here, by doing separate 'for (yoffset...' loops for J and R
       * because we have to fully calculate Jalpha[v][j][d]) before we
       * can start to calculate Lalpha[v][j][d].
       */

      if(! StateIsDetached(cm, v)) { /* if we're detached (unreachable), leave all {J,L,R}alpha values as they were initialized, as IMPOSSIBLE */
	Lyoffset0 = cm->sttype[v] == IR_st ? 1 : 0; /* don't allow IR self transits in L mode */
	for (j = sdr; j <= L; j++) {
	  j_sdr = j - sdr;
	  for (d = sd; d <= j; d++) {
	    d_sd = d - sd;
	    i = j - d + 1;
	    for (yoffset = 0; yoffset < cm->cnum[v]; yoffset++) {
	      y = cm->cfirst[v] + yoffset; 
	      if ((sc = Jalpha[y][j_sdr][d_sd] + tsc_v[yoffset]) > Jalpha[v][j][d]) {
		Jalpha[v][j][d]   = sc; 
		Jyshadow[v][j][d] = yoffset + TRMODE_J_OFFSET;
	      }
	      if (fill_R && (sc = Ralpha[y][j_sdr][d_sd] + tsc_v[yoffset]) > Ralpha[v][j][d]) {
		Ralpha[v][j][d]   = sc; 
		Ryshadow[v][j][d] = yoffset + TRMODE_R_OFFSET;
	      }
	    }
	    Jalpha[v][j][d] += esc_v[dsq[j]];
	    Jalpha[v][j][d]  = ESL_MAX(Jalpha[v][j][d], IMPOSSIBLE);
	    if(fill_R) { 
	      if(d >= 2) { 
		Ralpha[v][j][d] += esc_v[dsq[j]];
	      }
	      else { 
		Ralpha[v][j][d]   = esc_v[dsq[j]];
		Ryshadow[v][j][d] = USED_TRUNC_END;
	      }
	      Ralpha[v][j][d] = ESL_MAX(Ralpha[v][j][d], IMPOSSIBLE);
	    }

	    /* handle L separately */
	    if(fill_L) { 
	      /* note we use 'j' and 'd', not 'j_sdr' and 'd_sd' (which we used in the corresponding loop for J,R above) */
	      for (yoffset = Lyoffset0; yoffset < cm->cnum[v]; yoffset++) { /* using Lyoffset0, instead of 0 disallows IR self transits in L mode */
		y = cm->cfirst[v] + yoffset; 
		if ((sc = Jalpha[y][j][d] + tsc_v[yoffset]) > Lalpha[v][j][d]) { 
		  Lalpha[v][j][d] = sc;
		  Lyshadow[v][j][d] = yoffset + TRMODE_J_OFFSET;
		}
		if ((sc = Lalpha[y][j][d] + tsc_v[yoffset]) > Lalpha[v][j][d]) { 
		  Lalpha[v][j][d] = sc;
		  Lyshadow[v][j][d] = yoffset + TRMODE_L_OFFSET;
		}
	      }
	      Lalpha[v][j][d] = ESL_MAX(Lalpha[v][j][d], IMPOSSIBLE);
	    }
	  }
	}
      } /* end of if(! StateIsDetached(cm, v)) */
    }
    else if(cm->sttype[v] == MP_st) { 
      /* MP states cannot self transit, this means that all cells in
       * alpha[v] are independent of each other, only depending on
       * alpha[y] for previously calc'ed y.  We can do the for loops
       * in any nesting order, this implementation does what I think
       * is most efficient: for y { for j { for d { } } }
       */
      for (y = cm->cfirst[v]; y < (cm->cfirst[v] + cm->cnum[v]); y++) {
	yoffset = y - cm->cfirst[v];
	tsc = tsc_v[yoffset];

	for (j = sdr; j <= L; j++) {
	  j_sdr = j - sdr;

	  for (d = sd; d <= j; d++) { /* sd == 2 for MP state */
	    d_sd = d-sd;
	    if((sc = Jalpha[y][j_sdr][d_sd] + tsc) > Jalpha[v][j][d]) {
	      Jalpha[v][j][d]   = sc;
	      Jyshadow[v][j][d] = yoffset + TRMODE_J_OFFSET;
	    }
	  }
	  if(fill_L) { 
	    /* note we use 'j' and 'd_sdl' not 'j_sdr' for 'd_sd' for L, plus minimum d is sdl (1) */
	    for (d = sdl; d <= j; d++) { /* sdl == 1 for MP state */
	      d_sdl = d-sdl;
	      if((sc = Jalpha[y][j][d_sdl] + tsc) > Lalpha[v][j][d]) {
		Lalpha[v][j][d]   = sc;
		Lyshadow[v][j][d] = yoffset + TRMODE_J_OFFSET;
	      }
	      if((sc = Lalpha[y][j][d_sdl] + tsc) > Lalpha[v][j][d]) {
		Lalpha[v][j][d]   = sc;
		Lyshadow[v][j][d] = yoffset + TRMODE_L_OFFSET;
	      }
	    }
	  }
	  if(fill_R) { 
	    /* note we use 'd_sdr' not 'd_sd' for R, plus minimum d is sdr (1) */
	    for (d = sdr; d <= j; d++) { /* sdr == 1 for MP state */
	      d_sdr = d - sdr;
	      if((sc = Jalpha[y][j_sdr][d_sdr] + tsc) > Ralpha[v][j][d]) {
		Ralpha[v][j][d]   = sc;
		Ryshadow[v][j][d] = yoffset + TRMODE_J_OFFSET;
	      }
	      if((sc = Ralpha[y][j_sdr][d_sdr] + tsc) > Ralpha[v][j][d]) {
		Ralpha[v][j][d]   = sc;
		Ryshadow[v][j][d] = yoffset + TRMODE_R_OFFSET;
	      }
	    }
	  }
	}
      }
      /* add in emission score */
      for (j = 0; j <= L; j++) {
	i = j;
	/* See the matching guard in cm_TrInsideAlign(): the peeled d==1 case is
	 * out of domain at j==0, where dsq[0] is eslDSQ_SENTINEL (#52). The
	 * shadow cells are left at their entry-time initialization, as for any
	 * other IMPOSSIBLE cell. */
	if(j > 0) {
	  Jalpha[v][j][1] = IMPOSSIBLE;
	  if(fill_L) { 
	    Lalpha[v][j][1] = lmesc_v[dsq[i]];
	    Lyshadow[v][j][1] = USED_TRUNC_END;
	  }
	  if(fill_R) { 
	    Ralpha[v][j][1] = rmesc_v[dsq[j]];
	    Ryshadow[v][j][1] = USED_TRUNC_END;
	  }
	}
	i--;
	for (d = 2; d <= j; d++) {
	  Jalpha[v][j][d] += esc_v[dsq[i]*cm->abc->Kp+dsq[j]];
	  if(fill_L) Lalpha[v][j][d] += lmesc_v[dsq[i]];
	  if(fill_R) Ralpha[v][j][d] += rmesc_v[dsq[j]];
	  i--;
	}
      }
      /* ensure all cells are >= IMPOSSIBLE */
      for (j = 0; j <= L; j++) {
	for (d = 1; d <= j; d++) {
	  Jalpha[v][j][d] = ESL_MAX(Jalpha[v][j][d], IMPOSSIBLE);
	  if(fill_L) Lalpha[v][j][d] = ESL_MAX(Lalpha[v][j][d], IMPOSSIBLE);
	  if(fill_R) Ralpha[v][j][d] = ESL_MAX(Ralpha[v][j][d], IMPOSSIBLE);
	}
      }
    }
    else if(cm->sttype[v] != B_st) { /* entered if state v is D or S */
      /* D, S states cannot self transit, this means that all cells in
       * alpha[v] are independent of each other, only depending on
       * alpha[y] for previously calc'ed y.  We can do the for loops
       * in any nesting order, this implementation does what I think
       * is most efficient: for y { for j { for d { } } }
       */
      for (y = cm->cfirst[v]; y < (cm->cfirst[v] + cm->cnum[v]); y++) {
	yoffset = y - cm->cfirst[v];
	tsc = tsc_v[yoffset];
	for (j = sdr; j <= L; j++) {
	  j_sdr = j - sdr;
	  
	  for (d = sd; d <= j; d++) {
	    d_sd = d-sd;
	    if((sc = Jalpha[y][j_sdr][d_sd] + tsc) > Jalpha[v][j][d]) {
	      Jalpha[v][j][d]   = sc;
	      Jyshadow[v][j][d] = yoffset + TRMODE_J_OFFSET;
	    }
	    if(fill_L && (sc = Lalpha[y][j_sdr][d_sd] + tsc) > Lalpha[v][j][d]) {
	      Lalpha[v][j][d]   = sc;
	      Lyshadow[v][j][d] = yoffset + TRMODE_L_OFFSET;
	    }
	    if(fill_R && (sc = Ralpha[y][j_sdr][d_sd] + tsc) > Ralpha[v][j][d]) {
	      Ralpha[v][j][d]   = sc;
	      Ryshadow[v][j][d] = yoffset + TRMODE_R_OFFSET;
	    }
	  }
	  /* an easy to overlook case: if d == 0, ensure L and R values are IMPOSSIBLE */
	  if(fill_L) Lalpha[v][j][0] = IMPOSSIBLE;
	  if(fill_R) Ralpha[v][j][0] = IMPOSSIBLE;
	  /* And another special case for BEGL_S and BEGR_S states,
	   * reset shadow matrix values for d == 0 (which were
	   * initialized to USED_EL above), even though the score of
	   * these cells is impossible we may use them as a
	   * zero-length left or right half of a BIF_B subtree during
	   * construction of the parsetree.
	   */
	  if(cm->sttype[v] == S_st) { 
	    if(fill_L) Lyshadow[v][j][0] = USED_TRUNC_END; 
	    if(fill_R) Ryshadow[v][j][0] = USED_TRUNC_END; 
	  }
	}
      }
      /* no emission score to add */
    }
    else { /* B_st */
      assert(cm->sttype[v] == B_st);
      y = cm->cfirst[v]; /* left  subtree */
      z = cm->cnum[v];   /* right subtree */

      for (j = 0; j <= L; j++) {
	for (d = 0; d <= j; d++) {
	  for (k = 0; k <= d; k++) {
	    if((sc = Jalpha[y][j-k][d-k] + Jalpha[z][j][k]) > Jalpha[v][j][d]) { 
	      Jalpha[v][j][d]   = sc;
	      Jkshadow[v][j][d] = k;
	    }
	    if(fill_L && (sc = Jalpha[y][j-k][d-k] + Lalpha[z][j][k]) > Lalpha[v][j][d]) { 
	      Lalpha[v][j][d]   = sc;
	      Lkshadow[v][j][d] = k;
	      Lkmode[v][j][d]   = TRMODE_J;
	    }
	    if(fill_R && (sc = Ralpha[y][j-k][d-k] + Jalpha[z][j][k]) > Ralpha[v][j][d]) { 
	      Ralpha[v][j][d]   = sc;
	      Rkshadow[v][j][d] = k;
	      Rkmode[v][j][d]   = TRMODE_J;
	    }
	  }
	  if(fill_T) { 
	    for(k = 1; k < d; k++) { /* special boundary case for T matrix */
	      if(fill_T && (sc = Ralpha[y][j-k][d-k] + Lalpha[z][j][k]) > Talpha[v][j][d]) { 
		Talpha[v][j][d]   = sc;
		Tkshadow[v][j][d] = k;
	      }
	    }
	  }
	  /* two additional special cases in trCYK (these are not in standard CYK) */
	  /* special case 1: k == 0 (full sequence aligns to BEGL_S left child */
	  if(fill_L) { 
	    if((sc = Jalpha[y][j][d]) > Lalpha[v][j][d]) { 
	      Lalpha[v][j][d]   = sc;
	      Lkshadow[v][j][d] = 0; /* k == 0 for this case, full sequence is on left */
	      Lkmode[v][j][d]   = TRMODE_J;
	    }
	    if((sc = Lalpha[y][j][d]) > Lalpha[v][j][d]) { 
	      Lalpha[v][j][d]   = sc;
	      Lkshadow[v][j][d] = 0; /* k == 0 for this case, full sequence is on left */
	      Lkmode[v][j][d]   = TRMODE_L;
	    }
	  }
	  /* special case 2: k == d (full sequence aligns to BEGR_S right child */
	  if(fill_R) { 
	    if((sc = Jalpha[z][j][d]) > Ralpha[v][j][d]) { 
	      Ralpha[v][j][d]   = sc;
	      Rkshadow[v][j][d] = d; /* k == d in this case, full sequence is on right */
	      Rkmode[v][j][d]   = TRMODE_J;
	    }
	    if((sc = Ralpha[z][j][d]) > Ralpha[v][j][d]) { 
	      Ralpha[v][j][d]   = sc;
	      Rkshadow[v][j][d] = d; /* k == d in this case, full sequence is on right */
	      Rkmode[v][j][d]   = TRMODE_R;
	    }
	  }
	}
      }
    } /* end of B_st recursion */

    /* Now handle from ROOT_S, state 0. So far we haven't touched
     * the {J,L,R,T}alpha[0] decks at all since initialization and here 
     * we'll only update at most 1 cell in each, the one pertaining
     * to a full alignment [0][L][L]. 
     * 
     * In truncated alignment the only way out of ROOT_S in local or
     * global mode is via a 'truncated begin' with a score (penalty)
     * from cm->trp into any emitting state. The penalty was
     * calculated in cm_tr_penalties_Create() and differs depending on
     * whether we are in local or global mode and the value of
     * 'pty_idx' which was passed in.
     */
    trpenalty = (cm->flags & CMH_LOCAL_BEGIN) ? cm->trp->l_ptyAA[pty_idx][v] : cm->trp->g_ptyAA[pty_idx][v];
    if(NOT_IMPOSSIBLE(trpenalty)) { 
      /* check if we have a new optimally scoring Joint alignment in J matrix */
      sc = Jalpha[v][L][L] + trpenalty;
      if (sc > Jalpha[0][L][L]) { 
	Jalpha[0][L][L] = sc;
	Jb = v;
      }
      if(fl_bonus != 0.) { /* best full-length and best other J entry, for the mode choice below */
	if(cm_tr_IsFullLengthEntry(cm, v)) { if(sc > Jfl) { Jfl = sc; Jflb = v; } }
	else                               { if(sc > Jo)  { Jo  = sc; Job  = v; } }
      }
      /* check if we have a new optimally scoring Left alignment in L matrix */
      if(fill_L) {
	sc = Lalpha[v][L][L] + trpenalty;
	if (sc > Lalpha[0][L][L]) { 
	  Lalpha[0][L][L] = sc;
	  Lb = v;
	}
      }	    
      /* check if we have a new optimally scoring Right alignment in R matrix */
      if(fill_R) { 
	sc = Ralpha[v][L][L] + trpenalty;
	if (sc > Ralpha[0][L][L]) { 
	  Ralpha[0][L][L] = sc;
	  Rb = v;
	}
      }	    
      /* check if we have a new optimally scoring Terminal alignment in T matrix */
      if(fill_T && cm->sttype[v] == B_st) { 
	sc = Talpha[v][L][L] + trpenalty;
	if (sc > Talpha[0][L][L]) { 
	  Talpha[0][L][L] = sc;
	  Tb = v;
	}
      }	    
    }
  } /* end loop for (v = cm->M-1; v > 0; v--) */

  /* all valid alignments must use a truncated begin */
  Jyshadow[0][L][L] = USED_TRUNC_BEGIN;
  if(fill_L) Lyshadow[0][L][L] = USED_TRUNC_BEGIN;
  if(fill_R) Ryshadow[0][L][L] = USED_TRUNC_BEGIN;
  /* Tyshadow[0] doesn't exist, caller must know how to deal */

  /* determine mode of optimal alignment, if it was preset then use that */
  if(preset_mode == TRMODE_J) { 
    sc   = Jalpha[0][L][L];
    mode = TRMODE_J;
    b    = Jb; 
  }
  else if(preset_mode == TRMODE_L) { 
    sc   = Lalpha[0][L][L];
    mode = TRMODE_L;
    b    = Lb; 
  }
  else if(preset_mode == TRMODE_R) { 
    sc   = Ralpha[0][L][L];
    mode = TRMODE_R;
    b    = Rb; 
  }
  else if(preset_mode == TRMODE_T) { 
    sc   = Talpha[0][L][L];
    mode = TRMODE_T;
    b    = Tb; 
  }
  else { /* preset_mode was unknown, max score determines mode */
    sc   = Jalpha[0][L][L];
    mode = TRMODE_J;
    b    = Jb; 
    if(fl_bonus != 0.) { /* J's best parse includes the full-length bonus, see cm_tr_FullLengthBonus() */
      if(NOT_IMPOSSIBLE(Jfl) && Jfl + fl_bonus >= Jo) { sc = Jfl + fl_bonus; b = Jflb; }
      else                                            { sc = Jo;             b = Job;  }
    }
    if (fill_L && Lalpha[0][L][L] > sc) { 
      sc   = Lalpha[0][L][L];
      mode = TRMODE_L;
      b    = Lb; 
    }
    if (fill_R && Ralpha[0][L][L] > sc) { 
      sc   = Ralpha[0][L][L];
      mode = TRMODE_R;
      b    = Rb; 
    }
    if (fill_T && Talpha[0][L][L] > sc) { 
      sc   = Talpha[0][L][L];
      mode = TRMODE_T;
      b    = Tb; 
    }
  }

#if eslDEBUGLEVEL >= 2
  /* Uncomment to dump matrix to file. Careful...this could be very large. */
  /* FILE *fp1; fp1 = fopen("tmp.tru_cykmx", "w");   cm_tr_mx_Dump(fp1, mx, preset_mode, TRUE); fclose(fp1); */
  /* FILE *fp2; fp2 = fopen("tmp.tru_cykshmx", "w"); cm_tr_shadow_mx_Dump(fp2, cm, shmx, preset_mode, TRUE); fclose(fp2); */
#endif 

  if(ret_b    != NULL) *ret_b    = b;    
  if(ret_mode != NULL) *ret_mode = mode;    
  if(ret_sc   != NULL) *ret_sc   = sc;

  free(el_scA);

  ESL_DPRINTF1(("#DEBUG: cm_TrCYKInsideAlign return sc: %f\n", sc));
  return eslOK;

 ERROR: 
  ESL_FAIL(status, errbuf, "Memory allocation error.\n");
}

/* tr_hb_el_compute_dmax(): sparse-EL band bound for the stock truncated HB
 * engines; see cm_tr_hb_mx_ELDmax(), which cm_tr_hb_mx_GrowTo() also uses
 * to lay out the banded EL decks, so the engines' loops and the layout
 * agree exactly.
 */
static void
tr_hb_el_compute_dmax(CM_t *cm, CP9Bands_t *cp9b, int L, char mode, int *eldmax)
{
  cm_tr_hb_mx_ELDmax(cm, cp9b, L, mode, eldmax);
}

/* Function: cm_TrCYKInsideAlignHB()
 *
 * Date:     EPN, Wed Sep  7 12:13:43 2011
 *
 * Purpose: Run the inside phase of a trCYK alignment using bands in
 *           the j and d dimensions of the DP matrix. Bands were
 *           obtained from an HMM Forward-Backward parse of the target
 *           sequence. Uses float log odds scores.
 *
 *           A CM_TR_HB_MX DP matrix must be passed in. Only cells
 *           valid within the bands given in the CP9Bands_t <cm->cp9b>
 *           will be valid.
 *
 *           Otherwise, the same as cm_TrCYKInsideAlign(), see that
 *           functions 'Purpose' for more information, including
 *           important caveats regarding handling local begins.
 *
 * Args:     cm          - the model    [0..M-1]
 *           errbuf      - char buffer for reporting errors
 *           dsq         - the digitaized sequence [1..L]   
 *           L           - length of target sequence, we align 1..L
 *           size_limit  - max number of Mb for DP matrix, if matrix is bigger return eslERANGE 
 *           preset_mode - the pre-determined alignment mode, TRMODE_UNKNOWN to allow any mode
 *           pass_idx    - pipeline pass index, indicates what truncation penalty to use
 *           mx          - the dp matrix, only cells within bands in cm->cp9b will be valid. 
 *           shmx        - the HMM banded shadow matrix to fill in, only cells within bands are valid
 *           ret_b       - RETURN: best internal entry state for optimal mode, if local begins are on
 *           ret_mode    - mode of optimal CYK parsetree (TRMODE_J | TRMODE_L | TRMODE_R | TRMODE_T)
 *           ret_sc      - score of optimal, CYK parsetree in any mode (max of mx->{J,L,R,T}alpha[0][L][L])
 *                       
 * Returns:  <eslOK> on success.
 *
 * Throws:   <eslERANGE>     if required mx or shmx size exceeds <size_limit>
 *           <eslEINVAL>     if the full sequence is not within the bands for state 0
 *           <eslEAMBIGUOUS> if no valid alignment is possible due to bands (score of sequence is IMPOSSIBLE)
 *           In any of these three cases, alignment has been aborted, ret variables are not valid.
 */
int
cm_TrCYKInsideAlignHB(CM_t *cm, char *errbuf,  ESL_DSQ *dsq, int L, float size_limit, char preset_mode, int pass_idx,
		      CM_TR_HB_MX *mx, CM_TR_HB_SHADOW_MX *shmx, int *ret_b, char *ret_mode, float *ret_sc)
{
  int      status;
  int      v,y,z;	/* indices for states  */
  int      j,d,i,k;	/* indices in sequence dimensions */
  float    sc;          /* temporary score */
  int      yoffset;	/* y=base+offset -- counter in child states that v can transit to */
  int     *yvalidA;     /* [0..MAXCONNECT-1] TRUE if v->yoffset is legal transition (within bands) */
  float   *el_scA;      /* [0..d..W-1] probability of local end emissions of length d */
  int      sd;          /* StateDelta(cm->sttype[v]) */
  int      sdl;         /* StateLeftDelta(cm->sttype[v]) */
  int      sdr;         /* StateRightDelta(cm->sttype[v]) */
  int      j_sdr;       /* j - sdr */
  int64_t  c;           /* 64-bit int counter */

  /* indices used for handling band-offset issues, and in the depths of the DP recursion */
  int      jp_v, jp_y, jp_z;   /* offset j index for states v, y, z */
  int      jp_y_sdr;           /* jp_y - sdr */
  int      jn, jx;             /* current minimum/maximum j allowed */
  int      jpn, jpx;           /* minimum/maximum jp_v */
  int      dp_v, dp_y, dp_z;   /* d index for state v/y/z in alpha */
  int      dn, dx;             /* current minimum/maximum d allowed */
  int      dp_y_sd;            /* dp_y - sd */
  int      dp_y_sdr;           /* dp_y - sdr */
  int      dp_y_sdl;           /* dp_y - sdl */
  int      dpn, dpx;           /* minimum/maximum dp_v */
  int      kp_z;               /* k (in the d dim) index for state z in alpha w/mem eff bands */
  int      kn, kx;             /* current minimum/maximum k value */
  int      Lp;                 /* L index also changes depending on state */
  float    tsc;                /* a transition score */
  int      yvalid_idx;         /* for keeping track of which children are valid */
  int      yvalid_ct;          /* for keeping track of which children are valid */
  int      jp_0;               /* L offset in ROOT_S's (v==0) j band */
  int      Lp_0;               /* L offset in ROOT_S's (v==0) d band */
  int      vhdn, vhdx;         /* d band limits for state v at the current j (IL/IR blocks) */
  int      yhdnA[MAXCONNECT];  /* [0..yvalid_ct-1] d band limits for valid child yvalidA[] at the current j (IL/IR blocks) */
  int      yhdxA[MAXCONNECT];  /* (brief 26_0821-236: looked up once per j, not once per (d, y)) */
  int      yself_idx;          /* index of v itself in yvalidA[], -1 if none (IL block) */
  int      have_after;         /* TRUE if some valid child of IL v is visited after v itself */
  int      is_after;           /* TRUE if the current child y is visited after v itself */
  float   *JilscA = NULL;      /* [0..L] scratch rows: max over the children of IL v visited after v itself, */
  float   *LilscA = NULL;      /* for the J and L decks at the current j (brief 26_0821-240) */
  char    *JilshA = NULL;      /* [0..L] shadow codes for JilscA, LilscA */
  char    *LilshA = NULL;
  int     *vhdnA = NULL;       /* [0..jmax[v]-jmin[v]] d band limits of v in the ML/MR block */
  int     *vhdxA = NULL;

  /* variables related to truncated alignment (not in cm_CYKInsideAlignHB() */
  int      b, Jb, Lb, Rb, Tb;      /* local entry state rooting overall and {J,L,R,T} optimal parsetrees using */
  char     mode = TRMODE_UNKNOWN;  /* truncation mode for obtaining optimal score <ret_sc> */
  int      fill_L, fill_R, fill_T; /* must we fill in the L, R, and T matrices? */
  int      do_J_v, do_J_y, do_J_z; /* must we fill J matrix deck for state v, y, z? */
  int      do_L_v, do_L_y, do_L_z; /* must we fill L matrix deck for state v, y, z? */
  int      do_R_v, do_R_y, do_R_z; /* must we fill R matrix deck for state v, y, z? */
  int      do_T_v;                 /* must we fill T matrix deck for state v? */
  int      pty_idx;                /* index for truncation penalty, determined by pass_idx */
  float    trpenalty;              /* truncation penalty, differs based on pty_idx and if we're local or global */
  float    fl_bonus = cm_tr_FullLengthBonus(cm, preset_mode); /* full-length bonus in the mode choice (0. if mode is preset) */
  float    Jfl = IMPOSSIBLE, Jo = IMPOSSIBLE; /* best J root scores over full-length entries / all other J entries (only if fl_bonus != 0.) */
  int      Jflb = 0, Job = 0;                 /* entry states of those */

  /* variables used for memory efficient bands */
  /* ptrs to cp9b info, for convenience */
  CP9Bands_t *cp9b = cm->cp9b;
  int     *jmin  = cp9b->jmin;  
  int     *jmax  = cp9b->jmax;
  int    **hdmin = cp9b->hdmin;
  int    **hdmax = cp9b->hdmax;

  /* the DP matrix */
  float ***Jalpha  = mx->Jdp; /* pointer to the Jalpha DP matrix */
  float ***Lalpha  = mx->Ldp; /* pointer to the Lalpha DP matrix */
  float ***Ralpha  = mx->Rdp; /* pointer to the Ralpha DP matrix */
  float ***Talpha  = mx->Tdp; /* pointer to the Talpha DP matrix */

  char  ***Jyshadow = shmx->Jyshadow; /* pointer to the Jyshadow matrix */
  char  ***Lyshadow = shmx->Lyshadow; /* pointer to the Lyshadow matrix */
  char  ***Ryshadow = shmx->Ryshadow; /* pointer to the Ryshadow matrix */
  int   ***Jkshadow = shmx->Jkshadow; /* pointer to the Jkshadow matrix */
  int   ***Lkshadow = shmx->Lkshadow; /* pointer to the Lkshadow matrix */
  int   ***Rkshadow = shmx->Rkshadow; /* pointer to the Rkshadow matrix */
  int   ***Tkshadow = shmx->Tkshadow; /* pointer to the Tkshadow matrix */
  char  ***Lkmode   = shmx->Lkmode;   /* pointer to the Lkmode matrix */
  char  ***Rkmode   = shmx->Rkmode;   /* pointer to the Rkmode matrix */

  /* Determine which matrices we need to fill in, based on <preset_mode>, if TRMODE_UNKNOWN, fill_L, fill_R, fill_T will all be set as TRUE */
  if((status = cm_TrFillFromMode(preset_mode, &fill_L, &fill_R, &fill_T)) != eslOK) ESL_FAIL(status, errbuf, "cm_TrCYKInsideAlignHB(), bogus mode: %d", preset_mode);

  /* Determine the truncation penalty index, from the pass_idx */
  if((pty_idx = cm_tr_penalties_IdxForPass(pass_idx)) == -1) ESL_FAIL(eslEINCOMPAT, errbuf, "cm_TrCYKInsideAlignHB(), unexpected pass idx: %d", pass_idx);

  /* Allocations and initializations  */
  Jb   = Lb   = Rb   = Tb   = b = 0; /* will be unchanged if local begins are off, *ret_b will be set as 0 */

  /* ensure a full alignment to ROOT_S (v==0) is possible, remember In CYK <preset_mode> may be known or unknown */
  if (preset_mode == TRMODE_J && (! cp9b->Jvalid[0])) ESL_FAIL(eslEINVAL, errbuf, "cm_TrCYKInsideAlignHB(): preset_mode is J mode, but cp9b->Jvalid[v] is FALSE");
  if (preset_mode == TRMODE_L && (! cp9b->Lvalid[0])) ESL_FAIL(eslEINVAL, errbuf, "cm_TrCYKInsideAlignHB(): preset_mode is L mode, but cp9b->Lvalid[v] is FALSE");
  if (preset_mode == TRMODE_R && (! cp9b->Rvalid[0])) ESL_FAIL(eslEINVAL, errbuf, "cm_TrCYKInsideAlignHB(): preset_mode is R mode, but cp9b->Rvalid[v] is FALSE");
  if (preset_mode == TRMODE_T && (! cp9b->Tvalid[0])) ESL_FAIL(eslEINVAL, errbuf, "cm_TrCYKInsideAlignHB(): preset_mode is T mode, but cp9b->Tvalid[v] is FALSE");
  if (preset_mode == TRMODE_UNKNOWN && (! (cp9b->Jvalid[0] || cp9b->Lvalid[0] || cp9b->Rvalid[0] || cp9b->Tvalid[0]))) {
    ESL_FAIL(eslEINVAL, errbuf, "cm_TrCYKInsideAlignHB(): no marginal mode is allowed for state 0");
  }
  if (cp9b->jmin[0] > L || cp9b->jmax[0] < L)               ESL_FAIL(eslEINVAL, errbuf, "cm_TrCYKInsideAlignHB(): L (%d) is outside ROOT_S's j band (%d..%d)\n", L, cp9b->jmin[0], cp9b->jmax[0]);
  jp_0 = L - jmin[0];
  if (hd_min(cp9b, 0, jp_0) > L || hd_max(cp9b, 0, jp_0) < L) ESL_FAIL(eslEINVAL, errbuf, "cm_TrCYKInsideAlignHB(): L (%d) is outside ROOT_S's d band (%d..%d)\n", L, hd_min(cp9b, 0, jp_0), hd_max(cp9b, 0, jp_0));
  Lp_0 = L - hd_min(cp9b, 0, jp_0);

  /* grow the matrices based on the current sequence and bands */
  if((status = cm_tr_hb_mx_GrowTo       (cm,   mx, errbuf, cp9b, L, size_limit)) != eslOK) return status;
  if((status = cm_tr_hb_shadow_mx_GrowTo(cm, shmx, errbuf, cp9b, L, size_limit)) != eslOK) return status;

  /* precalcuate all possible local end scores, for local end emits of 1..L residues */
  ESL_ALLOC(el_scA, sizeof(float) * (L+1));
  for(d = 0; d <= L; d++) el_scA[d] = cm->el_selfsc * d;

  /* yvalidA[0..cnum[v]] will hold TRUE for states y for which a transition is legal 
   * (some transitions are impossible due to the bands) */
  ESL_ALLOC(yvalidA, sizeof(int) * MAXCONNECT);
  esl_vec_ISet(yvalidA, MAXCONNECT, FALSE);
  ESL_ALLOC(vhdnA, sizeof(int) * (L+1)); /* jmax[v]-jmin[v]+1 <= L+1 */
  ESL_ALLOC(vhdxA, sizeof(int) * (L+1));
  ESL_ALLOC(JilscA, sizeof(float) * (L+1)); /* an IL d band has at most L+1 cells */
  ESL_ALLOC(LilscA, sizeof(float) * (L+1));
  ESL_ALLOC(JilshA, sizeof(char)  * (L+1));
  ESL_ALLOC(LilshA, sizeof(char)  * (L+1));

  /* initialize all cells of the matrix to IMPOSSIBLE, all cells of shadow matrix to USED_EL or USED_TRUNC_END */
  if(  mx->Jncells_valid   > 0)           esl_vec_FSet(mx->Jdp_mem, mx->Jncells_valid, IMPOSSIBLE);
  if(  mx->Lncells_valid   > 0 && fill_L) esl_vec_FSet(mx->Ldp_mem, mx->Lncells_valid, IMPOSSIBLE);
  if(  mx->Rncells_valid   > 0 && fill_R) esl_vec_FSet(mx->Rdp_mem, mx->Rncells_valid, IMPOSSIBLE);
  if(  mx->Tncells_valid   > 0 && fill_T) esl_vec_FSet(mx->Tdp_mem, mx->Tncells_valid, IMPOSSIBLE); 
  if(shmx->Jy_ncells_valid > 0)           for(c = 0; c < shmx->Jy_ncells_valid; c++) shmx->Jyshadow_mem[c] = USED_EL;
  if(shmx->Ly_ncells_valid > 0 && fill_L) for(c = 0; c < shmx->Ly_ncells_valid; c++) shmx->Lyshadow_mem[c] = USED_EL;
  if(shmx->Ry_ncells_valid > 0 && fill_R) for(c = 0; c < shmx->Ry_ncells_valid; c++) shmx->Ryshadow_mem[c] = USED_EL;
  /* for B states, shadow matrix holds k, length of right fragment, this will be overwritten */
  if(shmx->Jk_ncells_valid > 0)           esl_vec_ISet(shmx->Jkshadow_mem, shmx->Jk_ncells_valid, 0);
  if(shmx->Lk_ncells_valid > 0 && fill_L) esl_vec_ISet(shmx->Lkshadow_mem, shmx->Lk_ncells_valid, 0);
  if(shmx->Rk_ncells_valid > 0 && fill_R) esl_vec_ISet(shmx->Rkshadow_mem, shmx->Rk_ncells_valid, 0);
  if(shmx->Tk_ncells_valid > 0 && fill_T) esl_vec_ISet(shmx->Tkshadow_mem, shmx->Tk_ncells_valid, 0);
  if(shmx->Lk_ncells_valid > 0 && fill_L) for(c = 0; c < shmx->Lk_ncells_valid; c++) shmx->Lkmode_mem[c] = TRMODE_J;
  if(shmx->Rk_ncells_valid > 0 && fill_R) for(c = 0; c < shmx->Rk_ncells_valid; c++) shmx->Rkmode_mem[c] = TRMODE_J;

  /* if local ends are on, replace the EL deck IMPOSSIBLEs with EL scores.
   * Sparse EL: Jalpha/Lalpha/Ralpha[cm->M][j][d] would always equal
   * el_scA[d], so the main recursion below reads el_scA[] directly and
   * this O(L^2) fill is skipped, unless the CM_ALIGN_CHECKINOUT
   * debugging check (which reads the whole EL deck) is on.
   */
  if((cm->flags & CMH_LOCAL_END) && (cm->align_opts & CM_ALIGN_CHECKINOUT)) { 
    if(cp9b->Jvalid[cm->M]) { 
      for (j = 0; j <= L; j++) {
	for (d = 0;  d <= j; d++) Jalpha[cm->M][j][d] = el_scA[d];
      }
    }
    if(fill_L && cp9b->Lvalid[cm->M]) { 
      for (j = 0; j <= L; j++) {
	for (d = 0;  d <= j; d++) Lalpha[cm->M][j][d] = el_scA[d];
      }
    }
    if(fill_R && cp9b->Rvalid[cm->M]) { 
      for (j = 0; j <= L; j++) {
	for (d = 0;  d <= j; d++) Ralpha[cm->M][j][d] = el_scA[d];
      }
    }
  }

  /* Main recursion */
  for (v = cm->M-1; v > 0; v--) { /* almost to ROOT_S, we handle that differently */
    float const *esc_v   = cm->oesc[v];  /* emission scores for state v */
    float const *tsc_v   = cm->tsc[v];   /* transition scores for state v */
    float const *lmesc_v = cm->lmesc[v]; /* marginal left  emission scores for state v */
    float const *rmesc_v = cm->rmesc[v]; /* marginal right emission scores for state v */
    sd   = StateDelta(cm->sttype[v]);
    sdl  = StateLeftDelta(cm->sttype[v]);
    sdr  = StateRightDelta(cm->sttype[v]);
    jn   = jmin[v];
    jx   = jmax[v];
    do_J_v = cp9b->Jvalid[v]           ? TRUE : FALSE;
    do_L_v = cp9b->Lvalid[v] && fill_L ? TRUE : FALSE;
    do_R_v = cp9b->Rvalid[v] && fill_R ? TRUE : FALSE;
    do_T_v = cp9b->Tvalid[v] && fill_T ? TRUE : FALSE;
    /* re-initialize the J, L and R decks if we can do a local end from v */
    if(NOT_IMPOSSIBLE(cm->endsc[v])) {
      if(do_J_v && cp9b->Jvalid[cm->M]) { 
	for (j = jmin[v]; j <= jmax[v]; j++) { 
	  jp_v  = j - jmin[v];
	  if(hd_min(cp9b, v, jp_v) >= sd) { 
	    d    = hd_min(cp9b, v, jp_v);
	    dp_v = 0;
	  }
	  else { 
	    d    = sd;
	    dp_v = sd - hd_min(cp9b, v, jp_v);
	  }
	  for (; d <= hd_max(cp9b, v, jp_v); dp_v++, d++) {
	    Jalpha[v][jp_v][dp_v] = el_scA[d-sd] + cm->endsc[v]; /* == Jalpha[cm->M][j][d-sd] + cm->endsc[v] */
	  }
	}
      }
      if(do_L_v && cp9b->Lvalid[cm->M]) { 
	for (j = jmin[v]; j <= jmax[v]; j++) { 
	  jp_v  = j - jmin[v];
	  if(hd_min(cp9b, v, jp_v) >= sdl) { 
	    d    = hd_min(cp9b, v, jp_v);
	    dp_v = 0;
	  }
	  else { 
	    d    = sdl;
	    dp_v = sdl - hd_min(cp9b, v, jp_v);
	  }
	  for (; d <= hd_max(cp9b, v, jp_v); dp_v++, d++) {
	    Lalpha[v][jp_v][dp_v] = el_scA[d-sdl] + cm->endsc[v]; /* == Lalpha[cm->M][j][d-sdl] + cm->endsc[v] */
	  }
	}
      }
      if(do_R_v && cp9b->Rvalid[cm->M]) { 
	for (j = jmin[v]; j <= jmax[v]; j++) { 
	  jp_v  = j - jmin[v];
	  if(hd_min(cp9b, v, jp_v) >= sdr) { 
	    d    = hd_min(cp9b, v, jp_v);
	    dp_v = 0;
	  }
	  else { 
	    d    = sdr;
	    dp_v = sdr - hd_min(cp9b, v, jp_v);
	  }
	  for (; d <= hd_max(cp9b, v, jp_v); dp_v++, d++) {
	    Ralpha[v][jp_v][dp_v] = el_scA[d-sdr] + cm->endsc[v]; /* == Ralpha[cm->M][j][d-sdr] + cm->endsc[v] */
	  }
	}
      }
    }
    /* otherwise this state's deck has already been initialized to IMPOSSIBLE */

    if(cm->sttype[v] == E_st) { 
      for (j = jmin[v]; j <= jmax[v]; j++) { 
	jp_v = j-jmin[v];
	ESL_DASSERT1((hd_min(cp9b, v, jp_v) == 0));
	ESL_DASSERT1((hd_max(cp9b, v, jp_v) == 0));
	if(do_J_v) Jalpha[v][jp_v][0] = 0.; /* for End states, d must be 0 */
	if(do_L_v) Lalpha[v][jp_v][0] = 0.; /* for End states, d must be 0 */
	if(do_R_v) Ralpha[v][jp_v][0] = 0.; /* for End states, d must be 0 */
      }
    }
    else if(cm->sttype[v] == IL_st) {
      /* IL states can self transit: in the J and L decks,
       * {J,L}alpha[v][j][d] depends on {J,L}alpha[v][j][d-1] (IL
       * cannot self transit in R mode). For each j we visit the
       * children y with the more efficient for y { for d { } }
       * nesting, and do only the self transition in a serial pass
       * over d.
       *
       * This gives the same result as the old for j { for d { for y
       * { } } } order (brief 26_0821-240). Each cell is a max (strict
       * >) over its children in ascending order. Children before v
       * itself (none, as v is its own first child) are max'ed directly
       * into the cells, children after v into the scratch rows
       * J/LilscA, and the serial pass compares each cell with the
       * self transition and then with the scratch row. So the same
       * child wins ties and sets the shadow matrix, and the emission
       * score, the IMPOSSIBLE floor and the USED_TRUNC_END case are
       * applied after all children, as before.
       */
      if(! StateIsDetached(cm, v)) { /* if we're detached (unreachable), leave all {J,L,R}alpha values as they were initialized, as IMPOSSIBLE */
	for (j = jmin[v]; j <= jmax[v]; j++) {
	  jp_v = j - jmin[v];
	  yvalid_ct = 0;
	  yself_idx = -1;
	  j_sdr = j - sdr;
	  vhdn = hd_min(cp9b, v, jp_v);
	  vhdx = hd_max(cp9b, v, jp_v);
	  
	  /* determine which children y we can legally transit to for v, j, and where v itself is among them */
	  for (y = cm->cfirst[v], yoffset = 0; y < (cm->cfirst[v] + cm->cnum[v]); y++, yoffset++) {
	    if((j_sdr) >= jmin[y] && ((j_sdr) <= jmax[y])) { /* is j-sdr valid for state y? */
	      if(y == v) yself_idx = yvalid_ct;
	      yhdnA[yvalid_ct] = hd_min(cp9b, y, j_sdr - jmin[y]); yhdxA[yvalid_ct] = hd_max(cp9b, y, j_sdr - jmin[y]); yvalidA[yvalid_ct++] = yoffset; 
	    }
	  }
	  have_after = (yself_idx >= 0 && yself_idx < yvalid_ct-1) ? TRUE : FALSE; /* are there children after v itself? */
	  
	  /* Handle J and L first */
	  if(do_J_v || do_L_v) { 
	    if(have_after) { 
	      if(do_J_v) for (dp_v = 0; dp_v <= vhdx - vhdn; dp_v++) JilscA[dp_v] = -eslINFINITY;
		if(do_L_v) for (dp_v = 0; dp_v <= vhdx - vhdn; dp_v++) LilscA[dp_v] = -eslINFINITY;
	    }
	    for (yvalid_idx = 0; yvalid_idx < yvalid_ct; yvalid_idx++) { /* for each valid child y except v, for v, j */
	      if(yvalid_idx == yself_idx) continue;
	      yoffset = yvalidA[yvalid_idx];
	      y = cm->cfirst[v] + yoffset;
	      do_J_y = cp9b->Jvalid[y]           ? TRUE : FALSE;
	      do_L_y = cp9b->Lvalid[y] && fill_L ? TRUE : FALSE;
	      jp_y_sdr = j - jmin[y] - sdr;
	      /* d must satisfy: vhdn <= d <= vhdx and yhdn <= d-sd <= yhdx */
	      dn = ESL_MAX(vhdn, yhdnA[yvalid_idx] + sd);
	      dx = ESL_MIN(vhdx, yhdxA[yvalid_idx] + sd);
	      if(dn > dx) continue;
	      dpn     = dn - vhdn;
	      dp_y_sd = dn - sd - yhdnA[yvalid_idx];
	      ESL_DASSERT1((dn >= vhdn && dx <= vhdx && dn - sd >= yhdnA[yvalid_idx] && dx - sd <= yhdxA[yvalid_idx])); /* the row segment lies in both bands */
	      is_after = (yself_idx >= 0 && yvalid_idx > yself_idx) ? TRUE : FALSE;
	      if(do_J_v && do_J_y) ilir_rowmax_tsc(is_after ? JilscA + dpn : Jalpha[v][jp_v] + dpn, is_after ? JilshA + dpn : Jyshadow[v][jp_v] + dpn, 
						   Jalpha[y][jp_y_sdr] + dp_y_sd, dx-dn+1, tsc_v[yoffset], yoffset + TRMODE_J_OFFSET);
	      if(do_L_v && do_L_y) ilir_rowmax_tsc(is_after ? LilscA + dpn : Lalpha[v][jp_v] + dpn, is_after ? LilshA + dpn : Lyshadow[v][jp_v] + dpn, 
						   Lalpha[y][jp_y_sdr] + dp_y_sd, dx-dn+1, tsc_v[yoffset], yoffset + TRMODE_L_OFFSET);
	    }
	    if(yself_idx >= 0) ESL_DASSERT1((yhdnA[yself_idx] == vhdn && yhdxA[yself_idx] == vhdx));

	    /* serial pass over d: the self transition, then the children after v, then the emission score */
	    for (d = vhdn, dp_v = 0; d <= vhdx; d++, dp_v++) { /* for each valid d for v, j */
	      i = j - d + 1;
	      if(do_J_v) { 
		if(yself_idx >= 0 && dp_v > 0 && (sc = Jalpha[v][jp_v][dp_v-1] + tsc_v[yvalidA[yself_idx]]) > Jalpha[v][jp_v][dp_v]) { /* d-sd is valid for v itself only if dp_v > 0 */
		  Jalpha[v][jp_v][dp_v]   = sc;
		  Jyshadow[v][jp_v][dp_v] = yvalidA[yself_idx] + TRMODE_J_OFFSET;
		}
		if(have_after && JilscA[dp_v] > Jalpha[v][jp_v][dp_v]) { 
		  Jalpha[v][jp_v][dp_v]   = JilscA[dp_v];
		  Jyshadow[v][jp_v][dp_v] = JilshA[dp_v];
		}
		Jalpha[v][jp_v][dp_v] += esc_v[dsq[i]];
		Jalpha[v][jp_v][dp_v] = ESL_MAX(Jalpha[v][jp_v][dp_v], IMPOSSIBLE);
	      }
	      if(do_L_v) { 
		if(yself_idx >= 0 && dp_v > 0 && (sc = Lalpha[v][jp_v][dp_v-1] + tsc_v[yvalidA[yself_idx]]) > Lalpha[v][jp_v][dp_v]) { 
		  Lalpha[v][jp_v][dp_v]   = sc;
		  Lyshadow[v][jp_v][dp_v] = yvalidA[yself_idx] + TRMODE_L_OFFSET;
		}
		if(have_after && LilscA[dp_v] > Lalpha[v][jp_v][dp_v]) { 
		  Lalpha[v][jp_v][dp_v]   = LilscA[dp_v];
		  Lyshadow[v][jp_v][dp_v] = LilshA[dp_v];
		}
		if(d >= 2) { 
		  Lalpha[v][jp_v][dp_v] += esc_v[dsq[i]];
		}
		else { 
		  Lalpha[v][jp_v][dp_v]   = esc_v[dsq[i]];
		  Lyshadow[v][jp_v][dp_v] = USED_TRUNC_END;
		}
		Lalpha[v][jp_v][dp_v] = ESL_MAX(Lalpha[v][jp_v][dp_v], IMPOSSIBLE);
	      }
	    }
	  }

	  if(do_R_v) { 
	    /* Handle R separately: IL cannot self transit in R mode, so no serial pass is needed */
	    for (yvalid_idx = 0; yvalid_idx < yvalid_ct; yvalid_idx++) { /* for each valid child y except v, for v, j */
	      if(yvalid_idx == yself_idx) continue; /* disallow IL self transits in R mode */
	      yoffset = yvalidA[yvalid_idx];
	      y = cm->cfirst[v] + yoffset;
	      do_R_y = cp9b->Rvalid[y] && fill_R ? TRUE : FALSE;
	      do_J_y = cp9b->Jvalid[y]           ? TRUE : FALSE;
	      jp_y_sdr = j - jmin[y] - sdr;
	      /* we use 'd' and 'dp_y' here, not 'd-sd' and 'dp_y_sd' (which we used for J,L above) */
	      dn = ESL_MAX(vhdn, yhdnA[yvalid_idx]);
	      dx = ESL_MIN(vhdx, yhdxA[yvalid_idx]);
	      if(dn > dx) continue;
	      dpn  = dn - vhdn;
	      dp_y = dn - yhdnA[yvalid_idx];
	      ESL_DASSERT1((dn >= vhdn && dx <= vhdx && dn >= yhdnA[yvalid_idx] && dx <= yhdxA[yvalid_idx])); /* the row segment lies in both bands */
	      if(do_J_y) ilir_rowmax_tsc(Ralpha[v][jp_v] + dpn, Ryshadow[v][jp_v] + dpn, Jalpha[y][jp_y_sdr] + dp_y, dx-dn+1, tsc_v[yoffset], yoffset + TRMODE_J_OFFSET);
	      if(do_R_y) ilir_rowmax_tsc(Ralpha[v][jp_v] + dpn, Ryshadow[v][jp_v] + dpn, Ralpha[y][jp_y_sdr] + dp_y, dx-dn+1, tsc_v[yoffset], yoffset + TRMODE_R_OFFSET);
	    }
	  }
	}
      } /* end of if(! StateIsDetached(cm, v)) */
    }
    else if(cm->sttype[v] == IR_st) { 
      /* IR states can self transit, but {J,R}alpha[v][j][d] depends
       * only on {J,R}alpha[v][j-1][d-1] (IR cannot self transit in L
       * mode), which is complete before we start on j. So for each j
       * we visit the children y, v itself included, in ascending
       * order with the more efficient for y { for d { } } nesting,
       * then add the emission score (brief 26_0821-240). This gives
       * the same result as the old for j { for d { for y { } } }
       * order.
       */
      if(! StateIsDetached(cm, v)) { /* if we're detached (unreachable), leave all {J,L,R}alpha values as they were initialized, as IMPOSSIBLE */
	/* The first MR_st/IR_st 'for (j...' loop is for J and R matrices which use the same set of j values */
	if(do_J_v || do_R_v) { 
	  for (j = jmin[v]; j <= jmax[v]; j++) {
	    jp_v = j - jmin[v];
	    yvalid_ct = 0;
	    j_sdr = j - sdr;
	    vhdn = hd_min(cp9b, v, jp_v);
	    vhdx = hd_max(cp9b, v, jp_v);
	  
	    /* determine which children y we can legally transit to for v, j */
	    for (y = cm->cfirst[v], yoffset = 0; y < (cm->cfirst[v] + cm->cnum[v]); y++, yoffset++) 
	      if((j_sdr) >= jmin[y] && ((j_sdr) <= jmax[y])) { yhdnA[yvalid_ct] = hd_min(cp9b, y, j_sdr - jmin[y]); yhdxA[yvalid_ct] = hd_max(cp9b, y, j_sdr - jmin[y]); yvalidA[yvalid_ct++] = yoffset; } /* is j-sdr is valid for state y? */
	  
	    /* Handle J and R first */
	    for (yvalid_idx = 0; yvalid_idx < yvalid_ct; yvalid_idx++) { /* for each valid child y, for v, j */
	      yoffset = yvalidA[yvalid_idx];
	      y = cm->cfirst[v] + yoffset;
	      do_J_y = cp9b->Jvalid[y]           ? TRUE : FALSE;
	      do_R_y = cp9b->Rvalid[y] && fill_R ? TRUE : FALSE;
	      jp_y_sdr = j - jmin[y] - sdr;
	      /* d must satisfy: vhdn <= d <= vhdx and yhdn <= d-sd <= yhdx */
	      dn = ESL_MAX(vhdn, yhdnA[yvalid_idx] + sd);
	      dx = ESL_MIN(vhdx, yhdxA[yvalid_idx] + sd);
	      if(dn > dx) continue;
	      dpn     = dn - vhdn;
	      dp_y_sd = dn - sd - yhdnA[yvalid_idx];
	      ESL_DASSERT1((dn >= vhdn && dx <= vhdx && dn - sd >= yhdnA[yvalid_idx] && dx - sd <= yhdxA[yvalid_idx])); /* the row segment lies in both bands */
	      if(do_J_v && do_J_y) ilir_rowmax_tsc(Jalpha[v][jp_v] + dpn, Jyshadow[v][jp_v] + dpn, Jalpha[y][jp_y_sdr] + dp_y_sd, dx-dn+1, tsc_v[yoffset], yoffset + TRMODE_J_OFFSET);
	      if(do_R_v && do_R_y) ilir_rowmax_tsc(Ralpha[v][jp_v] + dpn, Ryshadow[v][jp_v] + dpn, Ralpha[y][jp_y_sdr] + dp_y_sd, dx-dn+1, tsc_v[yoffset], yoffset + TRMODE_R_OFFSET);
	    }
	    for (d = vhdn, dp_v = 0; d <= vhdx; d++, dp_v++) { /* for each valid d for v, j */
	      if(do_J_v) { 
		Jalpha[v][jp_v][dp_v] += esc_v[dsq[j]];
		Jalpha[v][jp_v][dp_v] = ESL_MAX(Jalpha[v][jp_v][dp_v], IMPOSSIBLE);
	      }
	      if(do_R_v) { 
		if(d >= 2) { 
		  Ralpha[v][jp_v][dp_v] += esc_v[dsq[j]];
		}
		else { 
		  Ralpha[v][jp_v][dp_v]   = esc_v[dsq[j]];
		  Ryshadow[v][jp_v][dp_v] = USED_TRUNC_END;
		}		
		Ralpha[v][jp_v][dp_v] = ESL_MAX(Ralpha[v][jp_v][dp_v], IMPOSSIBLE);
	      }
	    }
	  }
	}
	/* Handle L separately */
	if(do_L_v) { 
	  /* The second MR_st/IR_st 'for (j...' loop is for the L matrix which use a different set of j values */
	  for (j = jmin[v]; j <= jmax[v]; j++) {
	    jp_v = j - jmin[v];
	    yvalid_ct = 0;
	    vhdn = hd_min(cp9b, v, jp_v);
	    vhdx = hd_max(cp9b, v, jp_v);
	  
	    /* determine which children y we can legally transit to for v, j */
	    /* we use 'j' and not 'j_sdr' here for the L matrix, differently from J and R matrices above */
	    for (y = cm->cfirst[v], yoffset = 0; y < (cm->cfirst[v] + cm->cnum[v]); y++, yoffset++) 
	      if(j >= jmin[y] && j <= jmax[y]) { yhdnA[yvalid_ct] = hd_min(cp9b, y, j - jmin[y]); yhdxA[yvalid_ct] = hd_max(cp9b, y, j - jmin[y]); yvalidA[yvalid_ct++] = yoffset; } /* is j is valid for state y? */
	  
	    for (yvalid_idx = 0; yvalid_idx < yvalid_ct; yvalid_idx++) { /* for each valid child y except v, for v, j */
	      yoffset = yvalidA[yvalid_idx];
	      y = cm->cfirst[v] + yoffset;
	      if(y == v) continue; /* disallow IR self transits in L mode */
	      do_L_y = cp9b->Lvalid[y] && fill_L ? TRUE : FALSE;
	      do_J_y = cp9b->Jvalid[y]           ? TRUE : FALSE;
	      /* we use 'jp_y=j-min[y]' and 'd', not 'jp_y_sdr' and 'd-sd' (which we used for J,R above) */
	      jp_y = j - jmin[y];
	      dn = ESL_MAX(vhdn, yhdnA[yvalid_idx]);
	      dx = ESL_MIN(vhdx, yhdxA[yvalid_idx]);
	      if(dn > dx) continue;
	      dpn  = dn - vhdn;
	      dp_y = dn - yhdnA[yvalid_idx];
	      ESL_DASSERT1((dn >= vhdn && dx <= vhdx && dn >= yhdnA[yvalid_idx] && dx <= yhdxA[yvalid_idx])); /* the row segment lies in both bands */
	      if(do_J_y) ilir_rowmax_tsc(Lalpha[v][jp_v] + dpn, Lyshadow[v][jp_v] + dpn, Jalpha[y][jp_y] + dp_y, dx-dn+1, tsc_v[yoffset], yoffset + TRMODE_J_OFFSET);
	      if(do_L_y) ilir_rowmax_tsc(Lalpha[v][jp_v] + dpn, Lyshadow[v][jp_v] + dpn, Lalpha[y][jp_y] + dp_y, dx-dn+1, tsc_v[yoffset], yoffset + TRMODE_L_OFFSET);
	    }
	  }
	}
      } /* end of if(! StateIsDetached(cm, v) */
    }
    else if(cm->sttype[v] == ML_st || cm->sttype[v] == MR_st) {
      /* ML and MR states cannot self transit, so (as for MP, D and S
       * states below) all cells in alpha[v] depend only on alpha[y]
       * for previously calc'ed y, and we can use the more efficient
       * nesting order: for y { for j { for d { } } }.
       *
       * This gives the same result as the for j { for d { for y { } } }
       * order still used for IL and IR states: each cell sees its
       * children y in the same (ascending) order, so the same child
       * wins ties and sets the shadow matrix, and the emission score,
       * the IMPOSSIBLE floor and the USED_TRUNC_END case are applied
       * after all children, as before (brief 26_0821-236).
       *
       * The J deck and the deck in which v emits (L for ML, R for MR)
       * use j-sdr and d-sd in y; the deck in which v is silent (R for
       * ML, L for MR) uses j and d in y.
       */
      if(! StateIsDetached(cm, v)) { /* if we're detached (unreachable), leave all {J,L,R}alpha values as they were initialized, as IMPOSSIBLE */
	if(do_J_v || do_L_v || do_R_v) {
	  int      is_ml     = (cm->sttype[v] == ML_st) ? TRUE : FALSE;
	  int      do_E_v    = is_ml ? do_L_v : do_R_v;                    /* must we fill the deck in which v emits? */
	  int      do_S_v    = is_ml ? do_R_v : do_L_v;                    /* must we fill the deck in which v is silent? */
	  int      do_E_y, do_S_y;                                         /* same, for child y */
	  float ***Ealpha    = is_ml ? Lalpha   : Ralpha;                  /* the deck in which v emits */
	  float ***Salpha    = is_ml ? Ralpha   : Lalpha;                  /* the deck in which v is silent */
	  char  ***Eyshadow  = is_ml ? Lyshadow : Ryshadow;
	  char  ***Syshadow  = is_ml ? Ryshadow : Lyshadow;
	  char     E_offset  = is_ml ? TRMODE_L_OFFSET : TRMODE_R_OFFSET;
	  char     S_offset  = is_ml ? TRMODE_R_OFFSET : TRMODE_L_OFFSET;
	  int      hdn_v, hdx_v, hdn_y, hdx_y;                             /* d band limits for v and y at the current j */
	  float    esc;                                                    /* emission score */

	  /* v's d band at each j in its j band, computed once for this v */
	  for (jp_v = 0; jp_v <= jmax[v] - jmin[v]; jp_v++) { 
	    vhdnA[jp_v] = hd_min(cp9b, v, jp_v);
	    vhdxA[jp_v] = hd_max(cp9b, v, jp_v);
	  }

	  for (y = cm->cfirst[v], yoffset = 0; y < (cm->cfirst[v] + cm->cnum[v]); y++, yoffset++) {
	    tsc    = tsc_v[yoffset];
	    do_J_y = cp9b->Jvalid[y] ? TRUE : FALSE;
	    do_E_y = is_ml ? (cp9b->Lvalid[y] && fill_L) : (cp9b->Rvalid[y] && fill_R);
	    do_S_y = is_ml ? (cp9b->Rvalid[y] && fill_R) : (cp9b->Lvalid[y] && fill_L);

	    /* J deck, and the deck in which v emits */
	    if((do_J_v && do_J_y) || (do_E_v && do_E_y)) {
	      /* j must satisfy: jmin[v] <= j <= jmax[v] and jmin[y] <= j-sdr <= jmax[y] */
	      jn = ESL_MAX(jmin[v], jmin[y]+sdr);
	      jx = ESL_MIN(jmax[v], jmax[y]+sdr);
	      for (j = jn; j <= jx; j++) {
		jp_v     = j - jmin[v];
		jp_y_sdr = j - jmin[y] - sdr;
		hdn_v    = vhdnA[jp_v];
		hdx_v    = vhdxA[jp_v];
		hdn_y    = hd_min(cp9b, y, jp_y_sdr);
		hdx_y    = hd_max(cp9b, y, jp_y_sdr);
		/* d must satisfy: hdmin[v] <= d <= hdmax[v] and hdmin[y] <= d-sd <= hdmax[y] */
		dn       = ESL_MAX(hdn_v, hdn_y + sd);
		dx       = ESL_MIN(hdx_v, hdx_y + sd);
		dpn      = dn - hdn_v;
		dpx      = dx - hdn_v;
		dp_y_sd  = dn - hdn_y - sd;
		for (dp_v = dpn; dp_v <= dpx; dp_v++, dp_y_sd++) {
		  ESL_DASSERT1((dp_v    >= 0 && dp_v    <= (hdx_v - hdn_v)));
		  ESL_DASSERT1((dp_y_sd >= 0 && dp_y_sd <= (hdx_y - hdn_y)));
		  if((do_J_v && do_J_y) && 
		     ((sc = Jalpha[y][jp_y_sdr][dp_y_sd] + tsc) > Jalpha[v][jp_v][dp_v])) {
		    Jalpha[v][jp_v][dp_v]   = sc;
		    Jyshadow[v][jp_v][dp_v] = yoffset + TRMODE_J_OFFSET;
		  }
		  if((do_E_v && do_E_y) && 
		     ((sc = Ealpha[y][jp_y_sdr][dp_y_sd] + tsc) > Ealpha[v][jp_v][dp_v])) {
		    Ealpha[v][jp_v][dp_v]   = sc;
		    Eyshadow[v][jp_v][dp_v] = yoffset + E_offset;
		  }
		}
	      }
	    }

	    /* the deck in which v is silent: J and same-deck children,
	     * using 'j' and 'd' in y, not 'j-sdr' and 'd-sd'
	     */
	    if(do_S_v && (do_J_y || do_S_y)) {
	      /* j must satisfy: jmin[v] <= j <= jmax[v] and jmin[y] <= j <= jmax[y] */
	      jn = ESL_MAX(jmin[v], jmin[y]);
	      jx = ESL_MIN(jmax[v], jmax[y]);
	      for (j = jn; j <= jx; j++) {
		jp_v  = j - jmin[v];
		jp_y  = j - jmin[y];
		hdn_v = vhdnA[jp_v];
		hdx_v = vhdxA[jp_v];
		hdn_y = hd_min(cp9b, y, jp_y);
		hdx_y = hd_max(cp9b, y, jp_y);
		/* d must satisfy: hdmin[v] <= d <= hdmax[v] and hdmin[y] <= d <= hdmax[y] */
		dn    = ESL_MAX(hdn_v, hdn_y);
		dx    = ESL_MIN(hdx_v, hdx_y);
		dpn   = dn - hdn_v;
		dpx   = dx - hdn_v;
		dp_y  = dn - hdn_y;
		for (dp_v = dpn; dp_v <= dpx; dp_v++, dp_y++) {
		  ESL_DASSERT1((dp_v >= 0 && dp_v <= (hdx_v - hdn_v)));
		  ESL_DASSERT1((dp_y >= 0 && dp_y <= (hdx_y - hdn_y)));
		  if(do_J_y &&
		     ((sc = Jalpha[y][jp_y][dp_y] + tsc) > Salpha[v][jp_v][dp_v])) { 
		    Salpha[v][jp_v][dp_v]   = sc;
		    Syshadow[v][jp_v][dp_v] = yoffset + TRMODE_J_OFFSET;
		  }
		  if(do_S_y &&
		     ((sc = Salpha[y][jp_y][dp_y] + tsc) > Salpha[v][jp_v][dp_v])) { 
		    Salpha[v][jp_v][dp_v]   = sc;
		    Syshadow[v][jp_v][dp_v] = yoffset + S_offset;
		  }
		}
	      }
	    }
	  } /* end of for (y = cm->cfirst[v]... loop */

	  /* add emission scores and apply the IMPOSSIBLE floor to the
	   * J deck and the deck in which v emits (the silent deck gets
	   * neither, as before)
	   */
	  if(do_J_v || do_E_v) { 
	    for (j = jmin[v]; j <= jmax[v]; j++) {
	      jp_v  = j - jmin[v];
	      hdn_v = vhdnA[jp_v];
	      hdx_v = vhdxA[jp_v];
	      i     = j - hdn_v + 1;
	      for (d = hdn_v, dp_v = 0; d <= hdx_v; d++, dp_v++, i--) {
		esc = is_ml ? esc_v[dsq[i]] : esc_v[dsq[j]];
		if(do_J_v) { 
		  Jalpha[v][jp_v][dp_v] += esc;
		  Jalpha[v][jp_v][dp_v] = ESL_MAX(Jalpha[v][jp_v][dp_v], IMPOSSIBLE);
		}
		if(do_E_v) { 
		  if(d >= 2) { 
		    Ealpha[v][jp_v][dp_v] += esc;
		  }
		  else { 
		    Ealpha[v][jp_v][dp_v]   = esc;
		    Eyshadow[v][jp_v][dp_v] = USED_TRUNC_END;
		  }
		  Ealpha[v][jp_v][dp_v] = ESL_MAX(Ealpha[v][jp_v][dp_v], IMPOSSIBLE);
		}
	      }
	    }
	  }
	}
      } /* end of if(! StateIsDetached(cm, v)) */
    } /* end of if ML/MR state */
    else if(cm->sttype[v] == MP_st) { 
      /* MP states cannot self transit, this means that all cells in
       * alpha[v] are independent of each other, only depending on
       * alpha[y] for previously calc'ed y.  We can do the for loops
       * in any nesting order, this implementation does what I think
       * is most efficient: for y { for j { for d { } } }
       */
      for (y = cm->cfirst[v]; y < (cm->cfirst[v] + cm->cnum[v]); y++) {
	do_J_y = cp9b->Jvalid[y]           ? TRUE : FALSE;
	do_L_y = cp9b->Lvalid[y] && fill_L ? TRUE : FALSE;
	do_R_y = cp9b->Rvalid[y] && fill_R ? TRUE : FALSE;
	yoffset = y - cm->cfirst[v];
	tsc = tsc_v[yoffset];

	/* The first MP_st 'for (jp_v...' loop is for J and R matrices which use the same set of j values */
	/* j must satisfy:
	 * j >= jmin[v]
	 * j >= jmin[y]+sdr (follows from (j-sdr >= jmin[y]))
	 * j <= jmax[v]
	 * j <= jmax[y]+sdr (follows from (j-sdr <= jmax[y]))
	 * this reduces to two ESL_MAX calls
	 */
	jn = ESL_MAX(jmin[v], jmin[y]+sdr);
	jx = ESL_MIN(jmax[v], jmax[y]+sdr);
	jpn = jn - jmin[v];
	jpx = jx - jmin[v];
	jp_y_sdr = jn - jmin[y] - sdr;
	/* for Lalpha, we use 'jp_y=j-min[y]' instead of 'jp_y_sdr=j-jmin[y]-sdr' */
	
	if((do_J_v && do_J_y) || (do_R_v && (do_J_y || do_R_y))) { 
	  for (jp_v = jpn; jp_v <= jpx; jp_v++, jp_y_sdr++, jp_y++) {
	    ESL_DASSERT1((jp_v >= 0 && jp_v <= (jmax[v]-jmin[v])));
	    ESL_DASSERT1((jp_y_sdr >= 0 && jp_y_sdr <= (jmax[y]-jmin[y])));
	    
	    if(do_J_v && do_J_y) { 
	      /* J matrix: */
	      /* d must satisfy:
	       * d >= hdmin[v][jp_v]
	       * d >= hdmin[y][jp_y_sdr]+sd (follows from (d-sd >= hdmin[y][jp_y_sdr]))
	       * d <= hdmax[v][jp_v]
	       * d <= hdmax[y][jp_y_sdr]+sd (follows from (d-sd <= hdmax[y][jp_y_sdr]))
	       * this reduces to two ESL_MAX calls
	       */
	      dn = ESL_MAX(hd_min(cp9b, v, jp_v), hd_min(cp9b, y, jp_y_sdr) + sd);
	      dx = ESL_MIN(hd_max(cp9b, v, jp_v), hd_max(cp9b, y, jp_y_sdr) + sd);
	      dpn       = dn - hd_min(cp9b, v, jp_v);
	      dpx       = dx - hd_min(cp9b, v, jp_v);
	      dp_y_sd   = dn - hd_min(cp9b, y, jp_y_sdr) - sd;
	      
	      for (dp_v = dpn; dp_v <= dpx; dp_v++, dp_y_sd++) { 
		ESL_DASSERT1((dp_v      >= 0 && dp_v       <= (hd_max(cp9b, v, jp_v)     - hd_min(cp9b, v, jp_v))));
		ESL_DASSERT1((dp_y_sd   >= 0 && dp_y_sd    <= (hd_max(cp9b, y, jp_y_sdr) - hd_min(cp9b, y, jp_y_sdr))));

		if((sc = Jalpha[y][jp_y_sdr][dp_y_sd] + tsc) > Jalpha[v][jp_v][dp_v]) { 
		  Jalpha[v][jp_v][dp_v]   = sc;
		  Jyshadow[v][jp_v][dp_v] = yoffset + TRMODE_J_OFFSET;
		}
	      }
	    }
	    
	    if(do_R_v && (do_R_y || do_J_y)) { 
	      /* R matrix: */
	      /* d must satisfy:
	       * d >= hdmin[v][jp_v]
	       * d >= hdmin[y][jp_y_sd]+sd (follows from (d-sd >= hdmin[y][jp_y_sd]))
	       * d <= hdmax[v][jp_v]
	       * d <= hdmax[y][jp_y_sd]+sd (follows from (d-sd <= hdmax[y][jp_y_sd]))
	       * this reduces to two ESL_MAX calls
	       */
	      dn = ESL_MAX(hd_min(cp9b, v, jp_v), hd_min(cp9b, y, jp_y_sdr) + sdr);
	      dx = ESL_MIN(hd_max(cp9b, v, jp_v), hd_max(cp9b, y, jp_y_sdr) + sdr);
	      dpn       = dn - hd_min(cp9b, v, jp_v);
	      dpx       = dx - hd_min(cp9b, v, jp_v);
	      dp_y_sdr  = dn - hd_min(cp9b, y, jp_y_sdr) - sdr;
	      /* for {L,R}alpha, we use 'dp_y_sdr' instead of 'dy_y_sd' */
	      
	      for (dp_v = dpn; dp_v <= dpx; dp_v++, dp_y_sdr++) { 
		/* we use 'dp_y_sdr' here, not 'dp_y_sd' (which we used in the corresponding loop for J above) */
		ESL_DASSERT1((dp_y_sdr  >= 0 && dp_y_sdr   <= (hd_max(cp9b, y, jp_y_sdr) - hd_min(cp9b, y, jp_y_sdr))));
		if(do_J_y && 
		   ((sc = Jalpha[y][jp_y_sdr][dp_y_sdr] + tsc) > Ralpha[v][jp_v][dp_v])) { 
		  Ralpha[v][jp_v][dp_v]   = sc;
		  Ryshadow[v][jp_v][dp_v] = yoffset + TRMODE_J_OFFSET;
		}
		if(do_R_y && 
		   ((sc = Ralpha[y][jp_y_sdr][dp_y_sdr] + tsc) > Ralpha[v][jp_v][dp_v])) { 
		  Ralpha[v][jp_v][dp_v]   = sc;
		  Ryshadow[v][jp_v][dp_v] = yoffset + TRMODE_R_OFFSET;
		}
	      }
	    }
	  }
	}

	if(do_L_v && (do_L_y || do_J_y)) { 
	  /* The second MP_st 'for (jp_v...' loop is for L matrix, which uses a different set of j values from J and R */
	  /* j must satisfy:
	   * j >= jmin[v]
	   * j >= jmin[y] (follows from (j >= jmin[y]))
	   * j <= jmax[v]
	   * j <= jmax[y] (follows from (j <= jmax[y]))
	   * this reduces to two ESL_MAX calls
	   */
	  jn = ESL_MAX(jmin[v], jmin[y]);
	  jx = ESL_MIN(jmax[v], jmax[y]);
	  jpn = jn - jmin[v];
	  jpx = jx - jmin[v];
	  jp_y = jn - jmin[y];
	  /* for Lalpha, we use 'jp_y=j-min[y]' instead of 'jp_y_sdr=j-jmin[y]-sdr' */
	  
	  for (jp_v = jpn; jp_v <= jpx; jp_v++, jp_y++) {
	    ESL_DASSERT1((jp_v >= 0 && jp_v <= (jmax[v]-jmin[v])));
	    
	    /* d must satisfy:
	     * d >= hdmin[v][jp_v]
	     * d >= hdmin[y][jp_y]+sdl (follows from (d-sdl >= hdmin[y][jp_y]))
	     * d <= hdmax[v][jp_v]
	     * d <= hdmax[y][jp_y]+sdl (follows from (d-sdl <= hdmax[y][jp_y]))
	     * this reduces to two ESL_MAX calls
	     */
	    dn = ESL_MAX(hd_min(cp9b, v, jp_v), hd_min(cp9b, y, jp_y) + sdl);
	    dx = ESL_MIN(hd_max(cp9b, v, jp_v), hd_max(cp9b, y, jp_y) + sdl);
	    dpn       = dn - hd_min(cp9b, v, jp_v);
	    dpx       = dx - hd_min(cp9b, v, jp_v);
	    dp_y_sdl  = dn - hd_min(cp9b, y, jp_y) - sdl;
	    /* for Lalpha, we use 'dp_y_sdl' instead of 'dy_y_sd' */
	    
	    for (dp_v = dpn; dp_v <= dpx; dp_v++, dp_y_sdl++) { 
	      /* we use 'dp_y_sdl' here, not 'dp_y_sd' (which we used in the corresponding loop for J above) */
	      ESL_DASSERT1((dp_y_sdl >= 0 && dp_y_sdl <= (hd_max(cp9b, y, jp_y) - hd_min(cp9b, y, jp_y))));
	      if(do_J_y && 
		 ((sc = Jalpha[y][jp_y][dp_y_sdl] + tsc) > Lalpha[v][jp_v][dp_v])) { 
		Lalpha[v][jp_v][dp_v]  = sc;
		Lyshadow[v][jp_v][dp_v] = yoffset + TRMODE_J_OFFSET;
	      }		
	      if(do_L_y && 
		 ((sc = Lalpha[y][jp_y][dp_y_sdl] + tsc) > Lalpha[v][jp_v][dp_v])) { 
		Lalpha[v][jp_v][dp_v]  = sc;
		Lyshadow[v][jp_v][dp_v] = yoffset + TRMODE_L_OFFSET;
	      }		
	    }
	  }
	}
      }
      /* add in emission score */
      for (j = jmin[v]; j <= jmax[v]; j++) { 
	jp_v  = j - jmin[v];
	i     = j - hd_min(cp9b, v, jp_v) + 1;
	for (d = hd_min(cp9b, v, jp_v), dp_v = 0; d <= hd_max(cp9b, v, jp_v); d++, dp_v++) 
	  {
	    if(d >= 2) { 
	      if(do_J_v) Jalpha[v][jp_v][dp_v] += esc_v[dsq[i]*cm->abc->Kp+dsq[j]];
	      if(do_L_v) Lalpha[v][jp_v][dp_v] += lmesc_v[dsq[i]];
	      if(do_R_v) Ralpha[v][jp_v][dp_v] += rmesc_v[dsq[j]];
	    }
	    else { 
	      /* See the matching guard in cm_TrInsideAlignHB(): only d==1 with
	       * j>0 is a real cell here (#52). Shadow cells for the out-of-domain
	       * case are left at their entry-time initialization. */
	      if(do_J_v) { Jalpha[v][jp_v][dp_v] = IMPOSSIBLE; }
	      if(d == 1 && j > 0) { 
		if(do_L_v) { Lalpha[v][jp_v][dp_v] = lmesc_v[dsq[i]]; Lyshadow[v][jp_v][dp_v] = USED_TRUNC_END; }
		if(do_R_v) { Ralpha[v][jp_v][dp_v] = rmesc_v[dsq[j]]; Ryshadow[v][jp_v][dp_v] = USED_TRUNC_END; }
	      }
	      else { 
		if(do_L_v) { Lalpha[v][jp_v][dp_v] = IMPOSSIBLE; }
		if(do_R_v) { Ralpha[v][jp_v][dp_v] = IMPOSSIBLE; }
	      }
	    }
	    i--;
	  }
      }
      /* ensure all cells are >= IMPOSSIBLE */
      for (j = jmin[v]; j <= jmax[v]; j++) { 
	jp_v  = j - jmin[v];
	for (dp_v = 0; dp_v <= (hd_max(cp9b, v, jp_v) - hd_min(cp9b, v, jp_v)); dp_v++) {
	  if(do_J_v) Jalpha[v][jp_v][dp_v] = ESL_MAX(Jalpha[v][jp_v][dp_v], IMPOSSIBLE);
	  if(do_L_v) Lalpha[v][jp_v][dp_v] = ESL_MAX(Lalpha[v][jp_v][dp_v], IMPOSSIBLE);
	  if(do_R_v) Ralpha[v][jp_v][dp_v] = ESL_MAX(Ralpha[v][jp_v][dp_v], IMPOSSIBLE);
	}
      }
    }
    else if(cm->sttype[v] != B_st) { /* entered if state v is D or S */
      /* D, S states cannot self transit, this means that all cells in
       * alpha[v] are independent of each other, only depending on
       * alpha[y] for previously calc'ed y.  We can do the for loops
       * in any nesting order, this implementation does what I think
       * is most efficient: for y { for j { for d { } } }
       */
      for (y = cm->cfirst[v]; y < (cm->cfirst[v] + cm->cnum[v]); y++) {
	do_J_y = cp9b->Jvalid[y]           ? TRUE : FALSE;
	do_L_y = cp9b->Lvalid[y] && fill_L ? TRUE : FALSE;
	do_R_y = cp9b->Rvalid[y] && fill_R ? TRUE : FALSE;
	yoffset = y - cm->cfirst[v];
	tsc = tsc_v[yoffset];
	
	if((do_J_v && do_J_y) || (do_L_v && do_L_y) || (do_R_v && do_R_y)) { 
	  /* j must satisfy:
	   * j >= jmin[v]
	   * j >= jmin[y]+sdr (follows from (j-sdr >= jmin[y]))
	   * j <= jmax[v]
	   * j <= jmax[y]+sdr (follows from (j-sdr <= jmax[y]))
	   * this reduces to two ESL_MAX calls
	   */
	  jn = ESL_MAX(jmin[v], jmin[y]+sdr);
	  jx = ESL_MIN(jmax[v], jmax[y]+sdr);
	  jpn = jn - jmin[v];
	  jpx = jx - jmin[v];
	  jp_y_sdr = jn - jmin[y] - sdr;
	  
	  for (jp_v = jpn; jp_v <= jpx; jp_v++, jp_y_sdr++) {
	    ESL_DASSERT1((jp_v >= 0 && jp_v <= (jmax[v]-jmin[v])));
	    ESL_DASSERT1((jp_y_sdr >= 0 && jp_y_sdr <= (jmax[y]-jmin[y])));
	    
	    /* d must satisfy:
	     * d >= hdmin[v][jp_v]
	     * d >= hdmin[y][jp_y_sdr]+sd (follows from (d-sd >= hdmin[y][jp_y_sdr]))
	     * d <= hdmax[v][jp_v]
	     * d <= hdmax[y][jp_y_sdr]+sd (follows from (d-sd <= hdmax[y][jp_y_sdr]))
	     * this reduces to two ESL_MAX calls
	     */
	    dn = ESL_MAX(hd_min(cp9b, v, jp_v), hd_min(cp9b, y, jp_y_sdr) + sd);
	    dx = ESL_MIN(hd_max(cp9b, v, jp_v), hd_max(cp9b, y, jp_y_sdr) + sd);
	    dpn     = dn - hd_min(cp9b, v, jp_v);
	    dpx     = dx - hd_min(cp9b, v, jp_v);
	    dp_y_sd = dn - hd_min(cp9b, y, jp_y_sdr) - sd;
	    
	    for (dp_v = dpn; dp_v <= dpx; dp_v++, dp_y_sd++) { 
	      ESL_DASSERT1((dp_v    >= 0 && dp_v     <= (hd_max(cp9b, v, jp_v)     - hd_min(cp9b, v, jp_v))));
	      ESL_DASSERT1((dp_y_sd >= 0 && dp_y_sd  <= (hd_max(cp9b, y, jp_y_sdr) - hd_min(cp9b, y, jp_y_sdr))));

	      if((do_J_v && do_J_y) && 
		 ((sc = Jalpha[y][jp_y_sdr][dp_y_sd] + tsc) > Jalpha[v][jp_v][dp_v])) { 
		Jalpha[v][jp_v][dp_v]  = sc;
		Jyshadow[v][jp_v][dp_v] = yoffset + TRMODE_J_OFFSET;
	      }
	      if((do_L_v && do_L_y) && 
		 ((sc = Lalpha[y][jp_y_sdr][dp_y_sd] + tsc) > Lalpha[v][jp_v][dp_v])) { 
		Lalpha[v][jp_v][dp_v]  = sc;
		Lyshadow[v][jp_v][dp_v] = yoffset + TRMODE_L_OFFSET;
	      }
	      if((do_R_v && do_R_y) && 
		 ((sc = Ralpha[y][jp_y_sdr][dp_y_sd] + tsc) > Ralpha[v][jp_v][dp_v])) { 
		Ralpha[v][jp_v][dp_v]  = sc;
		Ryshadow[v][jp_v][dp_v] = yoffset + TRMODE_R_OFFSET;
	      }
	      /* an easy to overlook case: if d == 0, ensure L and R values are IMPOSSIBLE */
	      if(dp_v == dpn && dn == 0) { /* d is 0 */
		if(do_L_v) Lalpha[v][jp_v][dp_v] = IMPOSSIBLE;
		if(do_R_v) Ralpha[v][jp_v][dp_v] = IMPOSSIBLE;
		/* And another special case for BEGL_S and BEGR_S states,
		 * reset shadow matrix values for d == 0 (which were
		 * initialized to USED_EL above), even though the score of
		 * these cells is impossible we may use them as a
		 * zero-length left or right half of a BIF_B subtree during
		 * construction of the parsetree.
		 */
		if(cm->sttype[v] == S_st) { 
		  if(do_L_v) Lyshadow[v][jp_v][dp_v] = USED_TRUNC_END; 
		  if(do_R_v) Ryshadow[v][jp_v][dp_v] = USED_TRUNC_END; 
		}
	      }		
	    }
	  }
	}
      }
      /* no emission score to add */
    }
    else { /* B_st */ 
      y = cm->cfirst[v]; /* left  subtree */
      z = cm->cnum[v];   /* right subtree */

      do_J_y = cp9b->Jvalid[y]           ? TRUE : FALSE;
      do_L_y = cp9b->Lvalid[y] && fill_L ? TRUE : FALSE;
      do_R_y = cp9b->Rvalid[y] && fill_R ? TRUE : FALSE;

      do_J_z = cp9b->Jvalid[z]           ? TRUE : FALSE;
      do_L_z = cp9b->Lvalid[z] && fill_L ? TRUE : FALSE;
      do_R_z = cp9b->Rvalid[z] && fill_R ? TRUE : FALSE;

      /* Any valid j must be within both state v and state z's j band 
       * I think jmin[v] <= jmin[z] is guaranteed by the way bands are 
       * constructed, but we'll check anyway. 
       */
      jn = (jmin[v] > jmin[z]) ? jmin[v] : jmin[z];
      jx = (jmax[v] < jmax[z]) ? jmax[v] : jmax[z];
      /* the main j loop */
      /* For B states, inequalities (5) and (6) below reduce to two conditions
       * that do not depend on k, because y (BEGL_S) starts at the same i as v:
       * imin[y] <= i <= imax[y], with i = j-d+1, and k <= d - hd_dn[y], so the
       * valid k for each (j,d) are the contiguous range kn..kxd computed below.
       * Same k, in the same order, as before (brief 26_0821-236).
       */
      int imin_y = cp9b->imin[y];
      int imax_y = cp9b->imax[y];
      int dn_y   = cp9b->hd_dn[y];  /* >= 0, y is not an E state */
      int hdn_z, kxd;
      ESL_DASSERT1((dn_y >= 0));
      for (j = jn; j <= jx; j++) { 
	jp_v = j - jmin[v];
	jp_y = j - jmin[y];
	jp_z = j - jmin[z];
	hdn_z = hd_min(cp9b, z, jp_z);
	kn = ((j-jmax[y]) > (hd_min(cp9b, z, jp_z))) ? (j-jmax[y]) : hd_min(cp9b, z, jp_z);
        kn = ESL_MAX(kn, 0); /* kn must be non-negative, added with fix to bug i36 */
	/* kn satisfies inequalities (1) and (3) (listed below)*/	
	kx = ( jp_y       < (hd_max(cp9b, z, jp_z))) ?  jp_y       : hd_max(cp9b, z, jp_z);
	/* kn satisfies inequalities (2) and (4) (listed below)*/	
	i = j - hd_min(cp9b, v, jp_v) + 1;
	for (d = hd_min(cp9b, v, jp_v); d <= hd_max(cp9b, v, jp_v); d++, i--) {
	  dp_v = d - hd_min(cp9b, v, jp_v);  /* d index for state v in alpha w/mem eff bands */
	      
	  /* Find the first k value that implies a valid cell in the {J,L,R} matrix y and z decks.
	   * This k must satisfy the following 6 inequalities (some may be redundant):
	   * (1) k >= j-jmax[y];
	   * (2) k <= j-jmin[y]; 
	   *     1 and 2 guarantee (j-k) is within state y's j band
	   *
	   * (3) k >= hdmin[z][j-jmin[z]];
	   * (4) k <= hdmax[z][j-jmin[z]]; 
	   *     3 and 4 guarantee k is within z's j=(j), d band
	   *
	   * (5) k >= d-hdmax[y][j-jmin[y]-k];
	   * (6) k <= d-hdmin[y][j-jmin[y]-k]; 
	   *     5 and 6 guarantee (d-k) is within state y's j=(j-k) d band
	   *
	   * kn and kx were set above (outside (for (dp_v...) loop) that
	   * satisfy 1-4 (b/c 1-4 are d-independent and k-independent)
	   * RHS of inequalities 5 and 6 are dependent on k, so we check
	   * for these within the next for loop.
	   *
	   * To update a cell in the T matrix with a sum of an R matrix value for y
	   * and a L matrix value for z, there are 2 additional inequalities to satisfy:
	   * (7) k != 0
	   * (8) k != d
	   * We ensure 7 and 8 in the loop below.
	   */
	  kxd = (j - d + 1 >= imin_y && j - d + 1 <= imax_y) ? ESL_MIN(kx, d - dn_y) : kn - 1;
	  for(k = kn; k <= kxd; k++) { 
	    ESL_DASSERT1(((k >= d - hd_max(cp9b, y, jp_y-k)) && k <= d - hd_min(cp9b, y, jp_y-k)));
	    {
	      /* for current k, all 6 inequalities have been satisified 
	       * so we know the cells corresponding to the platonic 
	       * matrix cells alpha[v][j][d], alpha[y][j-k][d-k], and
	       * alpha[z][j][k] are all within the bands. These
	       * cells correspond to alpha[v][jp_v][dp_v], 
	       * alpha[y][jp_y-k][d-hdmin[jp_y-k]-k],
	       * and alpha[z][jp_z][k-hdmin[jp_z]];
	       */
	      kp_z = k-hdn_z;
	      dp_y = d-ESL_MAX(j-k-imax_y+1, dn_y); /* == d-hd_min(cp9b, y, jp_y-k) */
	      if((do_J_v && do_J_y && do_J_z) && 
		 ((sc = Jalpha[y][jp_y-k][dp_y - k] + Jalpha[z][jp_z][kp_z]) > Jalpha[v][jp_v][dp_v])) { 
		Jalpha[v][jp_v][dp_v]   = sc;
		Jkshadow[v][jp_v][dp_v] = k;
	      }
	      if((do_L_v && do_J_y && do_L_z) && 
		 ((sc = Jalpha[y][jp_y-k][dp_y - k] + Lalpha[z][jp_z][kp_z]) > Lalpha[v][jp_v][dp_v])) { 
		Lalpha[v][jp_v][dp_v]   = sc;
		Lkshadow[v][jp_v][dp_v] = k;
		Lkmode[v][jp_v][dp_v]   = TRMODE_J;
	      }
	      if((do_R_v && do_R_y && do_J_z) && 
		 ((sc = Ralpha[y][jp_y-k][dp_y - k] + Jalpha[z][jp_z][kp_z]) > Ralpha[v][jp_v][dp_v])) { 
		Ralpha[v][jp_v][dp_v]   = sc;
		Rkshadow[v][jp_v][dp_v] = k;
		Rkmode[v][jp_v][dp_v]   = TRMODE_J;
	      }
	      if(k != 0 && k != d) {
		if((do_T_v && do_R_y && do_L_z) && 
		   ((sc = Ralpha[y][jp_y-k][dp_y - k] + Lalpha[z][jp_z][kp_z]) > Talpha[v][jp_v][dp_v])) { 
		  Talpha[v][jp_v][dp_v]   = sc;
		  Tkshadow[v][jp_v][dp_v] = k;
		}
	      }
	    }
	  }
	}
      }
      
      /* two additional special cases in trCYK (these are not in standard CYK).
       * we do these in their own for(j.. { for(d.. { } } loops b/c one 
       * is independent of z, the other of y, unlike the above loop which is dependent 
       * on both.
       */
      if(do_L_v && (do_J_y || do_L_y)) { 
	jn = (jmin[v] > jmin[y]) ? jmin[v] : jmin[y];
	jx = (jmax[v] < jmax[y]) ? jmax[v] : jmax[y];
	for (j = jn; j <= jx; j++) { 
	  jp_v = j - jmin[v];
	  jp_y = j - jmin[y];
	  ESL_DASSERT1((j >= jmin[v] && j <= jmax[v]));
	  ESL_DASSERT1((j >= jmin[y] && j <= jmax[y]));
	  dn = (hd_min(cp9b, v, jp_v) > hd_min(cp9b, y, jp_y)) ? hd_min(cp9b, v, jp_v) : hd_min(cp9b, y, jp_y);
	  dx = (hd_max(cp9b, v, jp_v) < hd_max(cp9b, y, jp_y)) ? hd_max(cp9b, v, jp_v) : hd_max(cp9b, y, jp_y);
	  for(d = dn; d <= dx; d++) { 
	    dp_v = d - hd_min(cp9b, v, jp_v);
	    dp_y = d - hd_min(cp9b, y, jp_y);
	    ESL_DASSERT1((d >= hd_min(cp9b, v, jp_v) && d <= hd_max(cp9b, v, jp_v)));
	    ESL_DASSERT1((d >= hd_min(cp9b, y, jp_y) && d <= hd_max(cp9b, y, jp_y)));
	    if(do_J_y &&
	       ((sc = Jalpha[y][jp_y][dp_y]) > Lalpha[v][jp_v][dp_v])) { 
	      Lalpha[v][jp_v][dp_v]   = sc;
	      Lkshadow[v][jp_v][dp_v] = 0; /* k == 0 for this case, full sequence is on left */
	      Lkmode[v][jp_v][dp_v]   = TRMODE_J;
	      /* consider making a different mode here, to let the traceback know that right child emits 0 residues,
	       * this should then effect the alignment display, no? it is a different case from the
	       * >0 residues from right child TRMODE_J case for Lalpha checked for in (for k) loop above.
	       */
	    }
	    if(do_L_y &&
	       ((sc = Lalpha[y][jp_y][dp_y]) > Lalpha[v][jp_v][dp_v])) { 
	      Lalpha[v][jp_v][dp_v]   = sc;
	      Lkshadow[v][jp_v][dp_v] = 0; /* k == 0 for this case, full sequence is on left */
	      Lkmode[v][jp_v][dp_v]   = TRMODE_L;
	      /* consider making a different mode here, to let the traceback know that right child emits 0 residues,
	       * this should then effect the alignment display, no? it is a different case from the
	       * >0 residues from right child TRMODE_L case for Lalpha checked for in (for k) loop above.
	       */
	    }
	  }
	}
      }
      if(do_R_v && (do_J_z || do_R_z)) { 
	jn = (jmin[v] > jmin[z]) ? jmin[v] : jmin[z];
	jx = (jmax[v] < jmax[z]) ? jmax[v] : jmax[z];
	for (j = jn; j <= jx; j++) { 
	  jp_v = j - jmin[v];
	  jp_z = j - jmin[z];
	  ESL_DASSERT1((j >= jmin[v] && j <= jmax[v]));
	  ESL_DASSERT1((j >= jmin[z] && j <= jmax[z]));
	  dn = (hd_min(cp9b, v, jp_v) > hd_min(cp9b, z, jp_z)) ? hd_min(cp9b, v, jp_v) : hd_min(cp9b, z, jp_z);
	  dx = (hd_max(cp9b, v, jp_v) < hd_max(cp9b, z, jp_z)) ? hd_max(cp9b, v, jp_v) : hd_max(cp9b, z, jp_z);
	  for(d = dn; d <= dx; d++) { 
	    dp_v = d - hd_min(cp9b, v, jp_v);
	    dp_z = d - hd_min(cp9b, z, jp_z);
	    ESL_DASSERT1((d >= hd_min(cp9b, v, jp_v) && d <= hd_max(cp9b, v, jp_v)));
	    ESL_DASSERT1((d >= hd_min(cp9b, z, jp_z) && d <= hd_max(cp9b, z, jp_z)));
	    if(do_J_z &&
	       ((sc = Jalpha[z][jp_z][dp_z]) > Ralpha[v][jp_v][dp_v])) { 
	      Ralpha[v][jp_v][dp_v]   = sc;
	      Rkshadow[v][jp_v][dp_v] = d; /* k == d in this case, full sequence is on right */
	      Rkmode[v][jp_v][dp_v]   = TRMODE_J;
	      /* consider making a different mode here, to let the traceback know that left child emits 0 residues,
	       * this should then effect the alignment display, no? it is a different case from the
	       * >0 residues from left child TRMODE_J case for Ralpha checked for in (for k) loop above.
	       */
	    }
	    if(do_R_z &&
	       ((sc = Ralpha[z][jp_z][dp_z]) > Ralpha[v][jp_v][dp_v])) { 
	      Ralpha[v][jp_v][dp_v]   = sc;
	      Rkshadow[v][jp_v][dp_v] = d; /* k == d in this case, full sequence is on right */
	      Rkmode[v][jp_v][dp_v]   = TRMODE_R;
	      /* consider making a different mode here, to let the traceback know that left child emits 0 residues,
	       * this should then effect the alignment display, no? it is a different case from the
	       * >0 residues from left child TRMODE_R case for Ralpha checked for in (for k) loop above.
	       */
	    }
	  }
	}
      }
    } /* end of B_st recursion */

    /* Now handle from ROOT_S, state 0. So far we haven't touched
     * the {J,L,R,T}alpha[0] decks at all since initialization and here 
     * we'll only update at most 1 cell in each, the one pertaining
     * to a full alignment [0][L][L]. 
     * 
     * In truncated alignment the only way out of ROOT_S in local or
     * global mode is via a 'truncated begin' with a score (penalty)
     * from cm->trp into any emitting state. The penalty was
     * calculated in cm_tr_penalties_Create() and differs depending on
     * whether we are in local or global mode and the value of
     * 'pty_idx' which was passed in.
     */
    if(L >= jmin[v] && L <= jmax[v]) { 
      jp_v = L - jmin[v];
      Lp   = L - hd_min(cp9b, v, jp_v);
      if(L >= hd_min(cp9b, v, jp_v) && L <= hd_max(cp9b, v, jp_v)) {
	
	/* If we get here alpha[v][jp_v][Lp] and alpha[0][jp_0][Lp_0]
	 * are valid cells in the banded alpha matrix, corresponding to 
	 * alpha[v][L][L] and alpha[0][L][L] in the platonic matrix.
	 * (Le've already made sure alpha[0][jp_0][Lp_0] was valid 
	 * at the beginning of the function.)
	 */
	trpenalty = (cm->flags & CMH_LOCAL_BEGIN) ? cm->trp->l_ptyAA[pty_idx][v] : cm->trp->g_ptyAA[pty_idx][v];
	if(NOT_IMPOSSIBLE(trpenalty)) { 
	  /* check if we have a new optimally scoring Joint alignment in J matrix */
	  if(do_J_v && cp9b->Jvalid[0]) { 
	    sc = Jalpha[v][jp_v][Lp] + trpenalty;
	    if (sc > Jalpha[0][jp_0][Lp_0]) { 
	      Jalpha[0][jp_0][Lp_0] = sc;
	      Jb = v;
	    }
	    if(fl_bonus != 0.) { /* best full-length and best other J entry, for the mode choice below */
	      if(cm_tr_IsFullLengthEntry(cm, v)) { if(sc > Jfl) { Jfl = sc; Jflb = v; } }
	      else                               { if(sc > Jo)  { Jo  = sc; Job  = v; } }
	    }
	  }
	  /* check if we have a new optimally scoring Left alignment in L matrix */
	  if(do_L_v && cp9b->Lvalid[0]) { 
	    sc = Lalpha[v][jp_v][Lp] + trpenalty;
	    if (sc > Lalpha[0][jp_0][Lp_0]) { 
	      Lalpha[0][jp_0][Lp_0] = sc;
	      Lb = v;
	    }
	  }
	  /* check if we have a new optimally scoring Right alignment in R matrix */
	  if(do_R_v && cp9b->Rvalid[0]) { 
	    sc = Ralpha[v][jp_v][Lp] + trpenalty;
	    if (sc > Ralpha[0][jp_0][Lp_0]) { 
	      Ralpha[0][jp_0][Lp_0] = sc;
	      Rb = v;
	    }
	  }
	  /* check if we have a new optimally scoring Terminal alignment in T matrix */
	  if(do_T_v && cp9b->Tvalid[0]) { 
	    sc = Talpha[v][jp_v][Lp] + trpenalty;
	    if (sc > Talpha[0][jp_0][Lp_0]) { 
	      Talpha[0][jp_0][Lp_0] = sc;
	      Tb = v;
	    }
	  }
	}
      }
    }
  } /* end loop for (v = cm->M-1; v > 0; v--) */

  /* all valid alignments must use a truncated begin */
  if (          cp9b->Jvalid[0]) Jyshadow[0][jp_0][Lp_0] = USED_TRUNC_BEGIN; 
  if (fill_L && cp9b->Lvalid[0]) Lyshadow[0][jp_0][Lp_0] = USED_TRUNC_BEGIN; 
  if (fill_R && cp9b->Rvalid[0]) Ryshadow[0][jp_0][Lp_0] = USED_TRUNC_BEGIN; 
  /* Tyshadow[0] doesn't exist, caller must know how to deal */

  /* determine mode of optimal alignment, if it was preset then use that */
  if(preset_mode == TRMODE_J) { 
    sc   = Jalpha[0][jp_0][Lp_0];
    mode = TRMODE_J;
    b    = Jb; 
  }
  else if(preset_mode == TRMODE_L) { 
    sc   = Lalpha[0][jp_0][Lp_0];
    mode = TRMODE_L;
    b    = Lb; 
  }
  else if(preset_mode == TRMODE_R) { 
    sc   = Ralpha[0][jp_0][Lp_0];
    mode = TRMODE_R;
    b    = Rb; 
  }
  else if(preset_mode == TRMODE_T) { 
    sc   = Talpha[0][jp_0][Lp_0];
    mode = TRMODE_T;
    b    = Tb; 
  }
  else { /* preset_mode was unknown, max score determines mode */
    sc   = IMPOSSIBLE;
    mode = TRMODE_UNKNOWN;
    if (cp9b->Jvalid[0] && Jalpha[0][jp_0][Lp_0] > sc) { 
      sc   = Jalpha[0][jp_0][Lp_0];
      mode = TRMODE_J;
      b    = Jb; 
      if(fl_bonus != 0.) { /* J's best parse includes the full-length bonus, see cm_tr_FullLengthBonus() */
	if(NOT_IMPOSSIBLE(Jfl) && Jfl + fl_bonus >= Jo) { sc = Jfl + fl_bonus; b = Jflb; }
	else                                            { sc = Jo;             b = Job;  }
      }
    }
    if (fill_L && cp9b->Lvalid[0] && Lalpha[0][jp_0][Lp_0] > sc) { 
      sc   = Lalpha[0][jp_0][Lp_0];
      mode = TRMODE_L;
      b    = Lb; 
    }
    if (fill_R && cp9b->Rvalid[0] && Ralpha[0][jp_0][Lp_0] > sc) { 
      sc   = Ralpha[0][jp_0][Lp_0];
      mode = TRMODE_R;
      b    = Rb; 
    }
    if (fill_T && cp9b->Tvalid[0] && Talpha[0][jp_0][Lp_0] > sc) { 
      sc   = Talpha[0][jp_0][Lp_0];
      mode = TRMODE_T;
      b    = Tb; 
    }
  }

#if eslDEBUGLEVEL >= 2
  /* Uncomment to dump matrix to file. Careful...this could be very large. */
  /*FILE *fp1; fp1 = fopen("tmp.tru_cykhbmx", "w");   cm_tr_hb_mx_Dump(fp1, mx, preset_mode, TRUE); fclose(fp1);*/
  /*FILE *fp2; fp2 = fopen("tmp.tru_cykhbshmx", "w"); cm_tr_hb_shadow_mx_Dump(fp2, cm, shmx, preset_mode, TRUE); fclose(fp2);*/
#endif

  if(ret_b    != NULL) *ret_b    = b;    
  if(ret_mode != NULL) *ret_mode = mode;    
  if(ret_sc   != NULL) *ret_sc   = sc;

  free(el_scA);
  free(yvalidA);
  free(vhdnA); vhdnA = NULL;
  free(vhdxA); vhdxA = NULL;
  free(JilscA); free(LilscA); free(JilshA); free(LilshA);

  ESL_DPRINTF1(("#DEBUG: cm_TrCYKInsideAlignHB return sc: %f\n", sc));

  if(*ret_mode == TRMODE_UNKNOWN) ESL_FAIL(eslEAMBIGUOUS, errbuf, "cm_TrCYKInsideAlignHB() no valid parsetree found");

  return eslOK;

 ERROR: 
  if(vhdnA != NULL) free(vhdnA);
  if(vhdxA != NULL) free(vhdxA);
  if(JilscA != NULL) free(JilscA);
  if(LilscA != NULL) free(LilscA);
  if(JilshA != NULL) free(JilshA);
  if(LilshA != NULL) free(LilshA);
  ESL_FAIL(status, errbuf, "Memory allocation error.\n");
}

/* Function: cm_TrInsideAlign()
 * Date:     EPN, Mon Sep 12 04:31:43 2011
 *
 * Purpose: Run the truncated inside algorithm on a target sequence
 *          without using bands. The full target sequence 1..L is 
 *          aligned (only full alignments will contribute to the 
 *          Inside score).
 *     
 *          Identical to cm_InsideAlign() but no bands are used.
 * 
 *          Very similar to cm_TrCYKInsideAlign(), see 'Purpose'
 *          of that function for more details. Only differences with
 *          that function is:
 *           - we do TrInside, not TrCYK
 *           - can't return a shadow matrix (we're not aligning)
 *           - doesn't return bsc, b info about truncated begins 
 *
 *          The caller may already know the mode of the alignment,
 *          passed in as <preset_mode>. This will happen if we're
 *          being called from within a search pipeline, for
 *          example. If the caller does not know the optimal mode yet
 *          (e.g. if we're being called for 'cmalign'), <preset_mode>
 *          will be TRMODE_UNKNOWN.
 *
 *          This function complements cm_TrOutsideAlign().
 *
 * Args:     cm          - the model
 *           errbuf      - char buffer for reporting errors
 *           dsq         - the digitized sequence
 *           L           - target sequence length
 *           size_limit  - max number of Mb for DP matrix, if matrix is bigger return eslERANGE 
 *           preset_mode - the pre-determined alignment mode, TRMODE_UNKNOWN to allow any mode 
 *           pass_idx    - pipeline pass index, indicates what truncation penalty to use
 *           mx          - the dp matrix, grown and filled here
 *           ret_mode    - RETURN: mode of optimal truncation mode, TRMODE_{J,L,R,T} if {J,L,R,T}alpha[0][L][L] is max scoring.
 *           ret_sc      - RETURN: log P(S|M)/P(S|R), as a bit score
 *                         NOTE: we don't sum over different marginal modes, we pick the highest scoring
 *                         one (J,L,R or T) and return {J,L,R,T}alpha[0][L][L] the sum of all complete 
 *                         J,L,R, or T alignments.
 *
 * Returns:  <eslOK> on success.
 *
 * Throws:   <eslERANGE> if required CM_TR_MX size exceeds <size_limit>
 *           In this case alignment has been aborted, ret_sc is not valid
 */
int
cm_TrInsideAlign(CM_t *cm, char *errbuf, ESL_DSQ *dsq, int L, float size_limit, char preset_mode, int pass_idx, 
		 CM_TR_MX *mx, char *ret_mode, float *ret_sc)
{
  int      status;          /* easel status code */
  int      v,y,z;	    /* indices for states  */
  int      j,d,i,k;	    /* indices in sequence dimensions */
  float    sc;		    /* a temporary variable holding a score */
  int      yoffset;	    /* y=base+offset -- counter in child states that v can transit to */
  float   *el_scA;          /* [0..d..W-1] probability of local end emissions of length d */
  int      sd;              /* StateDelta(cm->sttype[v]) */
  int      sdl;             /* StateLeftDelta(cm->sttype[v] */
  int      sdr;             /* StateRightDelta(cm->sttype[v] */
  int      j_sdr;           /* j - sdr */
  int      d_sd;            /* d - sd */
  int      d_sdl;           /* d - sdl */
  int      d_sdr;           /* d - sdr */
  float    tsc;             /* a transition score */

  /* other variables used in truncated version, but not standard version (not in cm_CYKInsideAlign()) */
  char     mode = TRMODE_UNKNOWN;  /* truncation mode for obtaining optimal score <ret_sc> */
  int      Lyoffset0;              /* first yoffset to use for updating L matrix in IR/MR states, 1 if IR, 0 if MR */
  int      Ryoffset0;              /* first yoffset to use for updating R matrix in IL/ML states, 1 if IL, 0 if ML */
  int      fill_L, fill_R, fill_T; /* must we fill in the L, R, and T matrices? */
  int      pty_idx;                /* index for truncation penalty, determined by pass_idx */
  float    trpenalty;              /* truncation penalty, differs based on pty_idx and if we're local or global */
  float    fl_bonus = cm_tr_FullLengthBonus(cm, preset_mode); /* full-length bonus in the mode choice (0. if mode is preset) */
  float    Jfl = IMPOSSIBLE, Jo = IMPOSSIBLE; /* J root sums over full-length entries / all other J entries (only if fl_bonus != 0.) */

  /* the DP matrix */
  float ***Jalpha  = mx->Jdp; /* pointer to the Jalpha DP matrix */
  float ***Lalpha  = mx->Ldp; /* pointer to the Lalpha DP matrix */
  float ***Ralpha  = mx->Rdp; /* pointer to the Ralpha DP matrix */
  float ***Talpha  = mx->Tdp; /* pointer to the Talpha DP matrix */

  /* Determine which matrices we need to fill in, based on <preset_mode>, if TRMODE_UNKNOWN, fill_L, fill_R, fill_T will all be set as TRUE */
  if((status = cm_TrFillFromMode(preset_mode, &fill_L, &fill_R, &fill_T)) != eslOK) ESL_FAIL(status, errbuf, "cm_TrInsideAlign(), bogus mode: %d", preset_mode);

  /* Determine the truncation penalty index, from the pass_idx */
  if((pty_idx = cm_tr_penalties_IdxForPass(pass_idx)) == -1) ESL_FAIL(eslEINCOMPAT, errbuf, "cm_TrInsideAlign(), unexpected pass idx: %d", pass_idx);

  /* Allocations and initializations  */

  /* grow the matrices for current sequence */
  if((status = cm_tr_mx_GrowTo(cm, mx,   errbuf, L, size_limit)) != eslOK) return status;

  /* precalcuate all possible local end scores, for local end emits of 1..L residues */
  ESL_ALLOC(el_scA, sizeof(float) * (L+1));
  for(d = 0; d <= L; d++) el_scA[d] = cm->el_selfsc * d;

  /* initialize all cells of the matrix to IMPOSSIBLE */
  if(mx->Jncells_valid > 0)           esl_vec_FSet(mx->Jdp_mem, mx->Jncells_valid, IMPOSSIBLE);
  if(mx->Lncells_valid > 0 && fill_L) esl_vec_FSet(mx->Ldp_mem, mx->Lncells_valid, IMPOSSIBLE);
  if(mx->Rncells_valid > 0 && fill_R) esl_vec_FSet(mx->Rdp_mem, mx->Rncells_valid, IMPOSSIBLE);
  if(mx->Tncells_valid > 0 && fill_T) esl_vec_FSet(mx->Tdp_mem, mx->Tncells_valid, IMPOSSIBLE); 

  /* if local ends are on, replace the EL deck IMPOSSIBLEs with EL scores */
  if(cm->flags & CMH_LOCAL_END) { 
    for (j = 0; j <= L; j++) {
      for (d = 0;  d <= j; d++) { 
	Jalpha[cm->M][j][d] = el_scA[d];
      }
    }
    if(fill_L) { 
      for (j = 0; j <= L; j++) {
	for (d = 0;  d <= j; d++) { 
	  Lalpha[cm->M][j][d] = el_scA[d];
	}
      }
    }
    if(fill_R) { 
      for (j = 0; j <= L; j++) {
	for (d = 0;  d <= j; d++) { 
	  Ralpha[cm->M][j][d] = el_scA[d];
	}
      }
    }
  }

  /* Main recursion */
  for (v = cm->M-1; v > 0; v--) { /* almost to ROOT_S, we handle that differently */
    float const *esc_v = cm->oesc[v]; /* emission scores for state v */
    float const *tsc_v = cm->tsc[v];  /* transition scores for state v */
    float const *lmesc_v = cm->lmesc[v]; /* marginal left  emission scores for state v */
    float const *rmesc_v = cm->rmesc[v]; /* marginal right emission scores for state v */
    sd   = StateDelta(cm->sttype[v]);
    sdl  = StateLeftDelta(cm->sttype[v]);
    sdr  = StateRightDelta(cm->sttype[v]);

    /* re-initialize the J, L and R decks if we can do a local end from v */
    if(NOT_IMPOSSIBLE(cm->endsc[v])) {
      for (j = 0; j <= L; j++) { 
	for (d = sd; d <= j; d++) { 
	  Jalpha[v][j][d] = Jalpha[cm->M][j][d-sd] + cm->endsc[v];
	}
      }
      if(fill_L) { 
	for (j = 0; j <= L; j++) { 
	  for (d = sdl; d <= j; d++) { 
	    Lalpha[v][j][d] = Lalpha[cm->M][j][d-sdl] + cm->endsc[v];
	  }
	}
      }
      if(fill_R) { 
	for (j = 0; j <= L; j++) { 
	  for (d = sdr; d <= j; d++) { 
	    Ralpha[v][j][d] = Ralpha[cm->M][j][d-sdr] + cm->endsc[v];
	  }
	}
      }
    }
    /* otherwise this state's deck has already been initialized to IMPOSSIBLE */

    if(cm->sttype[v] == E_st) { 
      for (j = 0; j <= L; j++) {
	Jalpha[v][j][0] = 0.;
	if(fill_L) Lalpha[v][j][0] = 0.;
	if(fill_R) Ralpha[v][j][0] = 0.;
	/* rest of deck remains IMPOSSIBLE */
      }
    }
    else if(cm->sttype[v] == IL_st || cm->sttype[v] == ML_st) { 
      /* update alpha[v][j][d] cells, for IL states, loop nesting order is:
       * for j { for d { for y { } } } because they can self transit, and a 
       * alpha[v][j][d] cell must be complete (that is we must have looked at all children y) 
       * before can start calc'ing for alpha[v][j][d+1] 
       * We do ML states as well as IL states b/c they follow the same rules, 
       * and we're not worried about efficiency here.
       */
      
      /* In TrCYK: we need to treat R differently from and J and L
       * here, by doing separate 'for (yoffset...' loops for J and R
       * because we have to fully calculate Jalpha[v][j][d]) before we
       * can start to calculate Ralpha[v][j][d].
       */
      if(! StateIsDetached(cm, v)) { /* if we're detached (unreachable), leave all {J,L,R}alpha values as they were initialized, as IMPOSSIBLE */
	Ryoffset0 = cm->sttype[v] == IL_st ? 1 : 0; /* don't allow IL self transits in R mode */
	for (j = sdr; j <= L; j++) {
	  j_sdr = j - sdr;
	  for (d = sd; d <= j; d++) {
	    d_sd = d - sd;
	    i    = j - d + 1;
	    for (yoffset = 0; yoffset < cm->cnum[v]; yoffset++) {
	      y = cm->cfirst[v] + yoffset; 
	      Jalpha[v][j][d] = FLogsum(Jalpha[v][j][d], Jalpha[y][j_sdr][d_sd] + tsc_v[yoffset]);
	      if(fill_L) Lalpha[v][j][d] = FLogsum(Lalpha[v][j][d], Lalpha[y][j_sdr][d_sd] + tsc_v[yoffset]);
	    }
	    Jalpha[v][j][d] += esc_v[dsq[i]];
	    if(fill_L) Lalpha[v][j][d]  = (d >= 2) ? Lalpha[v][j][d] + esc_v[dsq[i]] : esc_v[dsq[i]];

	    Jalpha[v][j][d]  = ESL_MAX(Jalpha[v][j][d], IMPOSSIBLE);
	    if(fill_L) Lalpha[v][j][d]  = ESL_MAX(Lalpha[v][j][d], IMPOSSIBLE);
	    i--;

	    /* handle R separately */
	    if(fill_R) { 
	      /* note we use 'd', not 'd_sd' (which we used in the corresponding loop for J,L above) */
	      for (yoffset = Ryoffset0; yoffset < cm->cnum[v]; yoffset++) { /* using Ryoffset0 instead of 0 disallows IL self transits in R mode */
		y = cm->cfirst[v] + yoffset; 
		Ralpha[v][j][d] = FLogsum(Ralpha[v][j][d], Jalpha[y][j_sdr][d] + tsc_v[yoffset]);
		Ralpha[v][j][d] = FLogsum(Ralpha[v][j][d], Ralpha[y][j_sdr][d] + tsc_v[yoffset]);
	      }
	      Ralpha[v][j][d] = ESL_MAX(Ralpha[v][j][d], IMPOSSIBLE);
	    }
	  }
	}
      } /* end of if(! StateIsDetached(cm, v)) */
    }
    else if(cm->sttype[v] == IR_st || cm->sttype[v] == MR_st) { 
      /* update alpha[v][j][d] cells, for IR states, loop nesting order is:
       * for j { for d { for y { } } } because they can self transit, and a 
       * alpha[v][j][d] cell must be complete (that is we must have looked at all children y) 
       * before can start calc'ing for alpha[v][j][d+1].
       * We do MR states as well as IR states b/c they follow the same rules, 
       * and we're not worried about efficiency here.
       */

      /* In TrCYK: we need to treat L differently from and J and R
       * here, by doing separate 'for (yoffset...' loops for J and R
       * because we have to fully calculate Jalpha[v][j][d]) before we
       * can start to calculate Lalpha[v][j][d].
       */
      if(! StateIsDetached(cm, v)) { /* if we're detached (unreachable), leave all {J,L,R}alpha values as they were initialized, as IMPOSSIBLE */
	Lyoffset0 = cm->sttype[v] == IR_st ? 1 : 0; /* don't allow IR self transits in L mode */
	for (j = sdr; j <= L; j++) {
	  j_sdr = j - sdr;
	  for (d = sd; d <= j; d++) {
	    d_sd = d - sd;
	    i = j - d + 1;
	    for (yoffset = 0; yoffset < cm->cnum[v]; yoffset++) {
	      y = cm->cfirst[v] + yoffset; 
	      Jalpha[v][j][d] = FLogsum(Jalpha[v][j][d], Jalpha[y][j_sdr][d_sd] + tsc_v[yoffset]);
	      if(fill_R) Ralpha[v][j][d] = FLogsum(Ralpha[v][j][d], Ralpha[y][j_sdr][d_sd] + tsc_v[yoffset]);
	    }
	    
	    Jalpha[v][j][d] += esc_v[dsq[j]];
	    if(fill_R) Ralpha[v][j][d]  = (d >= 2) ? Ralpha[v][j][d] + esc_v[dsq[j]] : esc_v[dsq[j]];
	    
	    Jalpha[v][j][d]  = ESL_MAX(Jalpha[v][j][d], IMPOSSIBLE);
	    if(fill_R) Ralpha[v][j][d]  = ESL_MAX(Ralpha[v][j][d], IMPOSSIBLE);
	    
	    /* handle L separately */
	    if(fill_L) { 
	      /* note we use 'j' and 'd', not 'j_sdr' and 'd_sd' (which we used in the corresponding loop for J,R above) */
	      for (yoffset = Lyoffset0; yoffset < cm->cnum[v]; yoffset++) { /* using Lyoffset0, instead of 0 disallows IR self transits in L mode */
		y = cm->cfirst[v] + yoffset; 
		Lalpha[v][j][d] = FLogsum(Lalpha[v][j][d], Jalpha[y][j][d] + tsc_v[yoffset]);
		Lalpha[v][j][d] = FLogsum(Lalpha[v][j][d], Lalpha[y][j][d] + tsc_v[yoffset]);
	      }
	      Lalpha[v][j][d] = ESL_MAX(Lalpha[v][j][d], IMPOSSIBLE);
	    }
	  }
	}
      } /* end of if(! StateIsDetached(cm, v)) */
    }
    else if(cm->sttype[v] == MP_st) { 
      /* MP states cannot self transit, this means that all cells in
       * alpha[v] are independent of each other, only depending on
       * alpha[y] for previously calc'ed y.  We can do the for loops
       * in any nesting order, this implementation does what I think
       * is most efficient: for y { for j { for d { } } }
       */
      for (y = cm->cfirst[v]; y < (cm->cfirst[v] + cm->cnum[v]); y++) {
	yoffset = y - cm->cfirst[v];
	tsc = tsc_v[yoffset];

	for (j = sdr; j <= L; j++) {
	  j_sdr = j - sdr;

	  for (d = sd; d <= j; d++) { /* sd == 2 for MP state */
	    d_sd = d - sd;
	    Jalpha[v][j][d] = FLogsum(Jalpha[v][j][d], Jalpha[y][j_sdr][d_sd] + tsc_v[yoffset]);
	  }
	  if(fill_L) { 
	    /* note we use 'j' and 'd_sdl' not 'j_sdr' for 'd_sd' for L, plus minimum d is sdl (1) */
	    for (d = sdl; d <= j; d++) { /* sdl == 1 for MP state */
	      d_sdl = d-sdl;
	      Lalpha[v][j][d] = FLogsum(Lalpha[v][j][d], Jalpha[y][j][d_sdl] + tsc_v[yoffset]);
	      Lalpha[v][j][d] = FLogsum(Lalpha[v][j][d], Lalpha[y][j][d_sdl] + tsc_v[yoffset]);
	    }
	  }
	  if(fill_R) { 
	    /* note we use 'd_sdr' not 'd_sd' for R, plus minimum d is sdr (1) */
	    for (d = sdr; d <= j; d++) { /* sdr == 1 for MP state */
	      d_sdr = d - sdr;
	      Ralpha[v][j][d] = FLogsum(Ralpha[v][j][d], Jalpha[y][j_sdr][d_sdr] + tsc_v[yoffset]);
	      Ralpha[v][j][d] = FLogsum(Ralpha[v][j][d], Ralpha[y][j_sdr][d_sdr] + tsc_v[yoffset]);
	    }
	  }
	}
      }
      /* add in emission score */
      for (j = 0; j <= L; j++) {
	i = j;
	/* The d==1 case is peeled out of the 'for (d = 2; d <= j; d++)' loop
	 * below, so nothing here enforces d <= j. At j==0 that leaves i==0 and
	 * the lmesc_v/rmesc_v lookups index dsq[0], which is eslDSQ_SENTINEL
	 * (255), not a residue -- a read far past the end of the per-state
	 * marginal emission row. d==1 is out of domain at j==0 anyway (see #52). */
	if(j > 0) {
	  Jalpha[v][j][1] = IMPOSSIBLE;
	  if(fill_L) Lalpha[v][j][1] = lmesc_v[dsq[i]];
	  if(fill_R) Ralpha[v][j][1] = rmesc_v[dsq[j]];
	}
	i--;
	for (d = 2; d <= j; d++) {
	  Jalpha[v][j][d] += esc_v[dsq[i]*cm->abc->Kp+dsq[j]];
	  if(fill_L) Lalpha[v][j][d] += lmesc_v[dsq[i]];
	  if(fill_R) Ralpha[v][j][d] += rmesc_v[dsq[j]];
	  i--;
	}
      }
      /* ensure all cells are >= IMPOSSIBLE */
      for (j = 0; j <= L; j++) {
	for (d = 1; d <= j; d++) {
	  Jalpha[v][j][d] = ESL_MAX(Jalpha[v][j][d], IMPOSSIBLE);
	  if(fill_L) Lalpha[v][j][d] = ESL_MAX(Lalpha[v][j][d], IMPOSSIBLE);
	  if(fill_R) Ralpha[v][j][d] = ESL_MAX(Ralpha[v][j][d], IMPOSSIBLE);
	}
      }
    }
    else if(cm->sttype[v] != B_st) { /* entered if state v is D or S */
      /* D, S states cannot self transit, this means that all cells in
       * alpha[v] are independent of each other, only depending on
       * alpha[y] for previously calc'ed y.  We can do the for loops
       * in any nesting order, this implementation does what I think
       * is most efficient: for y { for j { for d { } } }
       */
      for (y = cm->cfirst[v]; y < (cm->cfirst[v] + cm->cnum[v]); y++) {
	yoffset = y - cm->cfirst[v];
	tsc = tsc_v[yoffset];
	
	for (j = sdr; j <= L; j++) {
	  j_sdr = j - sdr;
	  
	  for (d = sd; d <= j; d++) {
	    d_sd = d-sd;
	    Jalpha[v][j][d] = FLogsum(Jalpha[v][j][d], Jalpha[y][j_sdr][d_sd] + tsc);
	    if(fill_L) Lalpha[v][j][d] = FLogsum(Lalpha[v][j][d], Lalpha[y][j_sdr][d_sd] + tsc);
	    if(fill_R) Ralpha[v][j][d] = FLogsum(Ralpha[v][j][d], Ralpha[y][j_sdr][d_sd] + tsc);
	  }
	  /* an easy to overlook case: if d == 0, ensure L and R values are IMPOSSIBLE */
	  if(fill_L) Lalpha[v][j][0] = IMPOSSIBLE;
	  if(fill_R) Ralpha[v][j][0] = IMPOSSIBLE;
	}
      }
      /* no emission score to add */
    }
    else { /* B_st */
      assert(cm->sttype[v] == B_st);
      y = cm->cfirst[v]; /* left  subtree */
      z = cm->cnum[v];   /* right subtree */

      for (j = 0; j <= L; j++) {
	for (d = 0; d <= j; d++) {
	  for (k = 0; k <= d; k++) {
	    Jalpha[v][j][d] = FLogsum(Jalpha[v][j][d], Jalpha[y][j-k][d-k] + Jalpha[z][j][k]);
	    if(fill_L) Lalpha[v][j][d] = FLogsum(Lalpha[v][j][d], Jalpha[y][j-k][d-k] + Lalpha[z][j][k]);
	    if(fill_R) Ralpha[v][j][d] = FLogsum(Ralpha[v][j][d], Ralpha[y][j-k][d-k] + Jalpha[z][j][k]);
	  }
	  if(fill_T) { 
	    for(k = 1; k < d; k++) { /* special boundary case for T matrix */
	      Talpha[v][j][d] = FLogsum(Talpha[v][j][d], Ralpha[y][j-k][d-k] + Lalpha[z][j][k]);
	    }
	  }
	  /* two additional special cases in trCYK (these are not in standard CYK) */
	  /* special case 1: k == 0 (full sequence aligns to BEGL_S left child */
	  if(fill_L) { 
	    Lalpha[v][j][d] = FLogsum(Lalpha[v][j][d], Jalpha[y][j][d]);
	    Lalpha[v][j][d] = FLogsum(Lalpha[v][j][d], Lalpha[y][j][d]);
	  }
	  /* special case 2: k == d (full sequence aligns to BEGR_S right child */
	  if(fill_R) { 
	    Ralpha[v][j][d] = FLogsum(Ralpha[v][j][d], Jalpha[z][j][d]);
	    Ralpha[v][j][d] = FLogsum(Ralpha[v][j][d], Ralpha[z][j][d]);
	  }
	}
      }
    } /* end of B_st recursion */

    /* Now handle from ROOT_S, state 0. So far we haven't touched
     * the {J,L,R,T}alpha[0] decks at all since initialization and here 
     * we'll only update at most 1 cell in each, the one pertaining
     * to a full alignment [0][L][L]. 
     * 
     * In truncated alignment the only way out of ROOT_S in local or
     * global mode is via a 'truncated begin' with a score (penalty)
     * from cm->trp into any emitting state. The penalty was
     * calculated in cm_tr_penalties_Create() and differs depending on
     * whether we are in local or global mode and the value of
     * 'pty_idx' which was passed in.
     */
    trpenalty = (cm->flags & CMH_LOCAL_BEGIN) ? cm->trp->l_ptyAA[pty_idx][v] : cm->trp->g_ptyAA[pty_idx][v];
    if(NOT_IMPOSSIBLE(trpenalty)) { 
      /* include full length hits in J matrix */
      Jalpha[0][L][L] = FLogsum(Jalpha[0][L][L], Jalpha[v][L][L] + trpenalty);
      if(fl_bonus != 0.) { /* split the J root sum for the mode choice below; the matrix is unchanged */
	if(cm_tr_IsFullLengthEntry(cm, v)) Jfl = FLogsum(Jfl, Jalpha[v][L][L] + trpenalty);
	else                               Jo  = FLogsum(Jo,  Jalpha[v][L][L] + trpenalty);
      }
      /* include full length hits in L matrix */
      if(fill_L) { 
	Lalpha[0][L][L] = FLogsum(Lalpha[0][L][L], Lalpha[v][L][L] + trpenalty);
      }
      /* include full length hits in R matrix */
      if(fill_R) { 
	Ralpha[0][L][L] = FLogsum(Ralpha[0][L][L], Ralpha[v][L][L] + trpenalty);
      }
      /* include full length hits in T matrix */
      if(fill_T && cm->sttype[v] == B_st) { 
	Talpha[0][L][L] = FLogsum(Talpha[0][L][L], Talpha[v][L][L] + trpenalty);
      }
    }
  } /* end of for (v = cm->M-1; v > 0; v--) */

  /* determine mode of optimal alignment, if it was preset then use that */
  if(preset_mode == TRMODE_J) { 
    sc   = Jalpha[0][L][L];
    mode = TRMODE_J;
  }
  else if(preset_mode == TRMODE_L) { 
    sc   = Lalpha[0][L][L];
    mode = TRMODE_L;
  }
  else if(preset_mode == TRMODE_R) { 
    sc   = Ralpha[0][L][L];
    mode = TRMODE_R;
  }
  else if(preset_mode == TRMODE_T) { 
    sc   = Talpha[0][L][L];
    mode = TRMODE_T;
  }
  else { /* preset_mode was unknown, max score determines mode */
    /* J's score includes the full-length bonus, see cm_tr_FullLengthBonus() */
    sc   = (fl_bonus != 0.) ? FLogsum(Jfl + fl_bonus, Jo) : Jalpha[0][L][L];
    mode = TRMODE_J;
    if (fill_L && Lalpha[0][L][L] > sc) { 
      sc   = Lalpha[0][L][L];
      mode = TRMODE_L;
    }
    if (fill_R && Ralpha[0][L][L] > sc) { 
      sc   = Ralpha[0][L][L];
      mode = TRMODE_R;
    }
    if (fill_T && Talpha[0][L][L] > sc) { 
      sc   = Talpha[0][L][L];
      mode = TRMODE_T;
    }
  }

#if eslDEBUGLEVEL >= 2
  /* Uncomment to dump matrix to file. Careful...this could be very large. */
  /* FILE *fp1; fp1 = fopen("tmp.tru_imx", "w");   cm_tr_mx_Dump(fp1, mx, mode, TRUE); fclose(fp1); */
#endif

  if(ret_mode != NULL) *ret_mode = mode;    
  if(ret_sc   != NULL) *ret_sc   = sc;
  
  free(el_scA);

  ESL_DPRINTF1(("#DEBUG: cm_TrInsideAlign() return sc: %f\n", sc));
  return eslOK;

 ERROR: 
  ESL_FAIL(status, errbuf, "Memory allocation error.\n");
}


/* Function: cm_TrInsideAlignHB()
 * Date:     EPN, Mon Sep 12 04:32:00 2011   
 *
 * Purpose: Run the truncated inside algorithm on a target sequence
 *           using bands in the j and d dimensions of the DP
 *           matrix. Bands were obtained from an HMM Forward-Backward
 *           parse of the target sequence. Uses float log odds scores.
 *           The full target sequence 1..L is aligned (only full
 *           alignments will contribute to the Inside score).
 *
 *           Very similar to cm_TrCYKInsideAlignHB(), see 'Purpose'
 *           of that function for more details. Only differences with
 *           that function is:
 *           - we do TrInside, not TrCYK
 *           - can't return a shadow matrix (we're not aligning)
 *           - doesn't return b, info about local begins 
 *
 *           The caller may already know the mode of the alignment,
 *           passed in as <preset_mode>. This will happen if we're
 *           being called from within a search pipeline, for
 *           example. If the caller does not know the optimal mode yet
 *           (e.g. if we're being called for 'cmalign'), <preset_mode>
 *           will be TRMODE_UNKNOWN.
 *
 *           This function complements cm_TrOutsideAlignHB().
 *
 * Args:     cm          - the model    [0..M-1]
 *           errbuf      - char buffer for reporting errors
 *           dsq         - the digitized sequence
 *           L           - target sequence length
 *           size_limit  - max number of Mb for DP matrix, if matrix is bigger return eslERANGE 
 *           preset_mode - the pre-determined alignment mode, TRMODE_UNKNOWN to allow any mode
 *           pass_idx    - pipeline pass index, indicates what truncation penalty to use
 *           mx          - the dp matrix, only cells within bands in cp9b will be valid
 *           ret_mode    - RETURN: mode of optimal truncation mode, TRMODE_{J,L,R,T} if {J,L,R,T}alpha[0][L][L] is max scoring.
 *           ret_sc      - RETURN: log P(S|M)/P(S|R), as a bit score
 *                         NOTE: we don't sum over different marginal modes, we pick the highest scoring
 *                         one (J,L,R or T) and return {J,L,R,T}alpha[0][L][L] the sum of all complete 
 *                         J,L,R, or T alignments.
 *
 * Returns:  <eslOK> on success.
 *
 * Throws:   <eslERANGE>     if required CM_TR_HB_MX size exceeds <size_limit>
 *           <eslEINVAL>     if the full sequence is not within the bands for state 0
 *           <eslEAMBIGUOUS> if no valid alignment is possible due to bands (score of sequence is IMPOSSIBLE)
 *           In any of these three cases, alignment has been aborted, ret variables are not valid.
 */
int
cm_TrInsideAlignHB(CM_t *cm, char *errbuf, ESL_DSQ *dsq, int L, float size_limit, char preset_mode, int pass_idx, 
		   CM_TR_HB_MX *mx, char *ret_mode, float *ret_sc)
{
  int      status;
  int      v,y,z;	/* indices for states  */
  int      j,d,i,k;	/* indices in sequence dimensions */
  float    sc;          /* temporary score */
  float    tsc;         /* a temporary variable holding a transition score */
  int      yoffset;	/* y=base+offset -- counter in child states that v can transit to */
  int      sd;          /* StateDelta(cm->sttype[v]) */
  int      sdl;         /* StateLeftDelta(cm->sttype[v]) */
  int      sdr;         /* StateRightDelta(cm->sttype[v]) */
  int     *yvalidA;     /* [0..MAXCONNECT-1] TRUE if v->yoffset is legal transition (within bands) */
  float   *el_scA;      /* [0..d..W-1] probability of local end emissions of length d */

  /* indices used for handling band-offset issues, and in the depths of the DP recursion */
  int      jp_v, jp_y, jp_z;   /* offset j index for states v, y, z */
  int      jp_y_sdr;           /* jp_y - sdr */
  int      j_sdr;              /* j - sdr */
  int      jn, jx;             /* current minimum/maximum j allowed */
  int      jpn, jpx;           /* minimum/maximum jp_v */
  int      dp_v, dp_y, dp_z;   /* d index for state v/y/z in alpha w/mem eff bands */
  int      dn, dx;             /* current minimum/maximum d allowed */
  int      dp_y_sd;            /* dp_y - sd */
  int      dp_y_sdl;           /* dp_y - sdl */
  int      dp_y_sdr;           /* dp_y - sdr */
  int      dpn, dpx;           /* minimum/maximum dp_v */
  int      kp_z;               /* k (in the d dim) index for state z in alpha w/mem eff bands */
  int      kn, kx;             /* current minimum/maximum k value */
  int      Lp;                 /* L also changes depending on state */
  int      yvalid_idx;         /* for keeping track of which children are valid */
  int      yvalid_ct;          /* for keeping track of which children are valid */
  int      jp_0;               /* L offset in ROOT_S's (v==0) j band */
  int      Lp_0;               /* L offset in ROOT_S's (v==0) d band */
  int     *vhdnA = NULL;       /* [0..jmax[v]-jmin[v]] d band limits of v in the non-insert block (brief 26_0821-234) */
  int     *vhdxA = NULL;
  int      vhdn, vhdx;         /* d band limits for state v at the current j (IL/IR blocks) */
  int      yhdnA[MAXCONNECT];  /* [0..yvalid_ct-1] d band limits for valid child yvalidA[] at the current j (IL/IR blocks) */
  int      yhdxA[MAXCONNECT];  /* (brief 26_0821-234: looked up once per j, not once per (d, y)) */
  int      yself_idx;          /* index of v itself in yvalidA[], -1 if none (IL block) */
  float    tsc_self = 0.;      /* IL self transition score */
  float   *termA = NULL;       /* IL block term rows: [0..ILIR_NROWS*2*MAXCONNECT-1][0..maxdw-1] (brief 26_0821-240) */
  int      maxdw;              /* largest d band width of any state at any j */
  int      j0, nr, r, maxw;    /* IL block: first row, number of rows, row index, widest row of a group of rows */
  int      rhdn[ILIR_NROWS], rw[ILIR_NROWS], rself[ILIR_NROWS];               /* per row: v's hdmin and band width; is v its own child here? */
  int      rnJ[ILIR_NROWS], rnL[ILIR_NROWS], rsJ[ILIR_NROWS], rsL[ILIR_NROWS]; /* per row: number of J/L term rows; how many precede the self term */
  float   *rJ[ILIR_NROWS][MAXCONNECT], *rL[ILIR_NROWS][MAXCONNECT];           /* per row: the J/L term rows */
  int      rJn[ILIR_NROWS][MAXCONNECT], rJx[ILIR_NROWS][MAXCONNECT], rLn[ILIR_NROWS][MAXCONNECT], rLx[ILIR_NROWS][MAXCONNECT]; /* their dp_v ranges */

  /* variables related to truncated alignment (not in cm_InsideAlignHB()) */
  char     mode = TRMODE_UNKNOWN;  /* truncation mode for obtaining optimal score <ret_sc> */
  int      fill_L, fill_R, fill_T; /* must we fill in the L, R, and T matrices? */
  int      do_J_v, do_J_y, do_J_z; /* must we fill J matrix deck for state v, y, z? */
  int      do_L_v, do_L_y, do_L_z; /* must we fill L matrix deck for state v, y, z? */
  int      do_R_v, do_R_y, do_R_z; /* must we fill R matrix deck for state v, y, z? */
  int      do_T_v;                 /* must we fill T matrix deck for state v?       */
  int      pty_idx;                /* index for truncation penalty, determined by pass_idx */
  float    trpenalty;              /* truncation penalty, differs based on pty_idx and if we're local or global */
  float    fl_bonus = cm_tr_FullLengthBonus(cm, preset_mode); /* full-length bonus in the mode choice (0. if mode is preset) */
  float    Jfl = IMPOSSIBLE, Jo = IMPOSSIBLE; /* J root sums over full-length entries / all other J entries (only if fl_bonus != 0.) */

  /* ptrs to cp9b info, for convenience */
  CP9Bands_t *cp9b = cm->cp9b;
  int     *jmin  = cp9b->jmin;  
  int     *jmax  = cp9b->jmax;
  int    **hdmin = cp9b->hdmin;
  int    **hdmax = cp9b->hdmax;

  /* the DP matrix */
  float ***Jalpha  = mx->Jdp; /* pointer to the Jalpha DP matrix */
  float ***Lalpha  = mx->Ldp; /* pointer to the Lalpha DP matrix */
  float ***Ralpha  = mx->Rdp; /* pointer to the Ralpha DP matrix */
  float ***Talpha  = mx->Tdp; /* pointer to the Talpha DP matrix */

  /* Determine which matrices we need to fill in, based on <preset_mode>, if TRMODE_UNKNOWN, fill_L, fill_R, fill_T will all be set as TRUE */
  if((status = cm_TrFillFromMode(preset_mode, &fill_L, &fill_R, &fill_T)) != eslOK) ESL_FAIL(status, errbuf, "cm_TrInsideAlignHB(), bogus mode: %d", preset_mode);

  /* Determine the truncation penalty index, from the pass_idx */
  if((pty_idx = cm_tr_penalties_IdxForPass(pass_idx)) == -1) ESL_FAIL(eslEINCOMPAT, errbuf, "cm_TrInsideAlignHB(), unexpected pass idx: %d", pass_idx);

  /* Allocations and initializations */

  /* ensure a full alignment to ROOT_S (v==0) is possible, remember In Inside <preset_mode> may be known or unknown */
  if (preset_mode == TRMODE_J && (! cp9b->Jvalid[0])) ESL_FAIL(eslEINVAL, errbuf, "cm_TrInsideAlignHB(): preset_mode is J mode, but cp9b->Jvalid[v] is FALSE");
  if (preset_mode == TRMODE_L && (! cp9b->Lvalid[0])) ESL_FAIL(eslEINVAL, errbuf, "cm_TrInsideAlignHB(): preset_mode is L mode, but cp9b->Lvalid[v] is FALSE");
  if (preset_mode == TRMODE_R && (! cp9b->Rvalid[0])) ESL_FAIL(eslEINVAL, errbuf, "cm_TrInsideAlignHB(): preset_mode is R mode, but cp9b->Rvalid[v] is FALSE");
  if (preset_mode == TRMODE_T && (! cp9b->Tvalid[0])) ESL_FAIL(eslEINVAL, errbuf, "cm_TrInsideAlignHB(): preset_mode is T mode, but cp9b->Tvalid[v] is FALSE");
  if (preset_mode == TRMODE_UNKNOWN && (! (cp9b->Jvalid[0] || cp9b->Lvalid[0] || cp9b->Rvalid[0] || cp9b->Tvalid[0]))) {
    ESL_FAIL(eslEINVAL, errbuf, "cm_TrInsideAlignHB(): no marginal mode is allowed for state 0");
  }
  if (cp9b->jmin[0] > L || cp9b->jmax[0] < L)               ESL_FAIL(eslEINVAL, errbuf, "cm_TrInsideAlignHB(): L (%d) is outside ROOT_S's j band (%d..%d)\n", L, cp9b->jmin[0], cp9b->jmax[0]);
  jp_0 = L - jmin[0];
  if (hd_min(cp9b, 0, jp_0) > L || hd_max(cp9b, 0, jp_0) < L) ESL_FAIL(eslEINVAL, errbuf, "cm_TrInsideAlignHB(): L (%d) is outside ROOT_S's d band (%d..%d)\n", L, hd_min(cp9b, 0, jp_0), hd_max(cp9b, 0, jp_0));
  Lp_0 = L - hd_min(cp9b, 0, jp_0);

  /* grow the matrix based on the current sequence and bands */
  if((status = cm_tr_hb_mx_GrowTo(cm, mx, errbuf, cp9b, L, size_limit)) != eslOK) return status;

  /* precalcuate all possible local end scores, for local end emits of 1..L residues */
  ESL_ALLOC(el_scA, sizeof(float) * (L+1));
  for(d = 0; d <= L; d++) el_scA[d] = cm->el_selfsc * d;

  /* yvalidA[0..cnum[v]] will hold TRUE for states y for which a transition is legal 
   * (some transitions are impossible due to the bands) */
  ESL_ALLOC(yvalidA, sizeof(int) * MAXCONNECT);
  ESL_ALLOC(vhdnA, sizeof(int) * (L+1)); /* jmax[v]-jmin[v]+1 <= L+1 */
  ESL_ALLOC(vhdxA, sizeof(int) * (L+1));
  maxdw = ilir_max_dband(cp9b, cm->M);
  ESL_ALLOC(termA, sizeof(float) * ILIR_NROWS * 2 * MAXCONNECT * maxdw);
  esl_vec_ISet(yvalidA, MAXCONNECT, FALSE);

  /* initialize all cells of the matrix to IMPOSSIBLE */
  if(mx->Jncells_valid > 0)           esl_vec_FSet(mx->Jdp_mem, mx->Jncells_valid, IMPOSSIBLE);
  if(mx->Lncells_valid > 0 && fill_L) esl_vec_FSet(mx->Ldp_mem, mx->Lncells_valid, IMPOSSIBLE);
  if(mx->Rncells_valid > 0 && fill_R) esl_vec_FSet(mx->Rdp_mem, mx->Rncells_valid, IMPOSSIBLE);
  if(mx->Tncells_valid > 0 && fill_T) esl_vec_FSet(mx->Tdp_mem, mx->Tncells_valid, IMPOSSIBLE); 

  /* if local ends are on, replace the EL deck IMPOSSIBLEs with EL scores.
   * Sparse EL: the main recursion below reads el_scA[] directly, and
   * cm_TrPosteriorHB() and cm_TrStochasticParsetreeHB() use the same
   * fixed ramp, so this O(L^2) fill is skipped unless the
   * CM_ALIGN_CHECKINOUT debugging check (which reads the whole EL deck)
   * is on.
   */
  if((cm->flags & CMH_LOCAL_END) && (cm->align_opts & CM_ALIGN_CHECKINOUT)) { 
    if(cp9b->Jvalid[cm->M]) { 
      for (j = 0; j <= L; j++) {
	for (d = 0;  d <= j; d++) Jalpha[cm->M][j][d] = el_scA[d];
	/* remember, the EL deck is non-banded */
      }
    }
    if(fill_L && cp9b->Lvalid[cm->M]) { 
      for (j = 0; j <= L; j++) {
	for (d = 0;  d <= j; d++) Lalpha[cm->M][j][d] = el_scA[d];
      }
    }
    if(fill_R && cp9b->Rvalid[cm->M]) { 
      for (j = 0; j <= L; j++) {
	for (d = 0;  d <= j; d++) Ralpha[cm->M][j][d] = el_scA[d];
      }
    }
  }

  /* Main recursion */
  for (v = cm->M-1; v > 0; v--) { /* almost to ROOT_S, we handle that differently */
    float const *esc_v   = cm->oesc[v]; /* emission scores for state v */
    float const *tsc_v   = cm->tsc[v];  /* transition scores for state v */
    float const *lmesc_v = cm->lmesc[v];
    float const *rmesc_v = cm->rmesc[v];
    sd     = StateDelta(cm->sttype[v]);
    sdl    = StateLeftDelta(cm->sttype[v]);
    sdr    = StateRightDelta(cm->sttype[v]);
    jn     = jmin[v];
    jx     = jmax[v];
    do_J_v = cp9b->Jvalid[v]           ? TRUE : FALSE;
    do_L_v = cp9b->Lvalid[v] && fill_L ? TRUE : FALSE;
    do_R_v = cp9b->Rvalid[v] && fill_R ? TRUE : FALSE;
    do_T_v = cp9b->Tvalid[v] && fill_T ? TRUE : FALSE;

    /* re-initialize the J, L or R decks if we can do a local end from v */
    if(NOT_IMPOSSIBLE(cm->endsc[v])) {
      for (j = jmin[v]; j <= jmax[v]; j++) { 
	jp_v  = j - jmin[v];
	if(do_J_v && cp9b->Jvalid[cm->M]) { 
	  if(hd_min(cp9b, v, jp_v) >= sd) { 
	    d    = hd_min(cp9b, v, jp_v);
	    dp_v = 0;
	  }
	  else { 
	    d    = sd;
	    dp_v = sd - hd_min(cp9b, v, jp_v);
	  }
	  for (; d <= hd_max(cp9b, v, jp_v); dp_v++, d++) {
	    Jalpha[v][jp_v][dp_v] = el_scA[d-sd] + cm->endsc[v];
	  }
	}
	
	if(do_L_v && cp9b->Lvalid[cm->M]) { 
	  if(hd_min(cp9b, v, jp_v) >= sdl) { 
	    d    = hd_min(cp9b, v, jp_v);
	    dp_v = 0;
	  }
	  else { 
	    d    = sdl;
	    dp_v = sdl - hd_min(cp9b, v, jp_v);
	  }
	  for (; d <= hd_max(cp9b, v, jp_v); dp_v++, d++) {
	    Lalpha[v][jp_v][dp_v] = el_scA[d-sdl] + cm->endsc[v];
	  }
	}
	
	if(do_R_v && cp9b->Rvalid[cm->M]) { 
	  if(hd_min(cp9b, v, jp_v) >= sdr) { 
	    d    = hd_min(cp9b, v, jp_v);
	    dp_v = 0;
	  }
	  else { 
	    d    = sdr;
	    dp_v = sdr - hd_min(cp9b, v, jp_v);
	  }
	  for (; d <= hd_max(cp9b, v, jp_v); dp_v++, d++) {
	    Ralpha[v][jp_v][dp_v] = el_scA[d-sdr] + cm->endsc[v];
	  }
	}
      }
    }
    /* otherwise this state's deck has already been initialized to IMPOSSIBLE */

    if(cm->sttype[v] == E_st) { 
      for (j = jmin[v]; j <= jmax[v]; j++) { 
	jp_v = j-jmin[v];
	ESL_DASSERT1((hd_min(cp9b, v, jp_v) == 0));
	ESL_DASSERT1((hd_max(cp9b, v, jp_v) == 0));
	if(do_J_v) Jalpha[v][jp_v][0] = 0.; /* for End states, d must be 0 */
	if(do_L_v) Lalpha[v][jp_v][0] = 0.; /* for End states, d must be 0 */
	if(do_R_v) Ralpha[v][jp_v][0] = 0.; /* for End states, d must be 0 */
      }
    }
    else if(cm->sttype[v] == IL_st) { 
      /* IL states can self transit: in the J and L decks,
       * {J,L}alpha[v][j][d] depends on {J,L}alpha[v][j][d-1] (IL
       * cannot self transit in R mode). For each j, the terms of the
       * other children y are computed into term rows with the more
       * efficient for y { for d { } } nesting, and each cell's
       * FLogsum()s are then done in a serial pass over d in the old
       * order, with the self transition at its place among the
       * children. FLogsum() is not associative, so keeping that order
       * keeps the result identical to the old for j { for d { for y
       * { } } } order (brief 26_0821-240). Rows j do not depend on
       * each other, so the serial passes of up to ILIR_NROWS rows are
       * interleaved. The R deck has no self transition, so there each
       * child is FLogsum'd into the cells directly.
       */
      if(! StateIsDetached(cm, v)) { /* if we're detached (unreachable), leave all {J,L,R}alpha values as they were initialized, as IMPOSSIBLE */
	for (j0 = jmin[v]; j0 <= jmax[v]; j0 += nr) { 
	  nr   = ESL_MIN(ILIR_NROWS, jmax[v] - j0 + 1);
	  maxw = 0;
	  for (r = 0; r < nr; r++) { 
	    j    = j0 + r; 
	    jp_v = j - jmin[v];
	    yvalid_ct = 0;
	    yself_idx = -1;
	    j_sdr = j - sdr;
	    vhdn  = hd_min(cp9b, v, jp_v);
	    vhdx  = hd_max(cp9b, v, jp_v);
	    rhdn[r] = vhdn; 
	    rw[r]   = vhdx - vhdn + 1; 
	    maxw    = ESL_MAX(maxw, rw[r]);

	    /* determine which children y we can legally transit to for v, j, and where v itself is among them */
	    for (y = cm->cfirst[v], yoffset = 0; y < (cm->cfirst[v] + cm->cnum[v]); y++, yoffset++) {
	      if((j_sdr) >= jmin[y] && ((j_sdr) <= jmax[y])) { /* is j-sdr valid for state y? */
		if(y == v) yself_idx = yvalid_ct;
		yhdnA[yvalid_ct] = hd_min(cp9b, y, j_sdr - jmin[y]); yhdxA[yvalid_ct] = hd_max(cp9b, y, j_sdr - jmin[y]); yvalidA[yvalid_ct++] = yoffset; 
	      }
	    }
	    rself[r] = (yself_idx >= 0) ? TRUE : FALSE;
	    if(yself_idx >= 0) tsc_self = tsc_v[yvalidA[yself_idx]];
	    rnJ[r] = rnL[r] = rsJ[r] = rsL[r] = 0;
	    for (yvalid_idx = 0; yvalid_idx < yvalid_ct; yvalid_idx++) { /* for each valid child y except v, for v, j */
	      if(yvalid_idx == yself_idx) { rsJ[r] = rnJ[r]; rsL[r] = rnL[r]; continue; } /* the self term goes after rs{J,L}[r] terms */
	      yoffset = yvalidA[yvalid_idx];
	      y = cm->cfirst[v] + yoffset;
	      do_J_y = cp9b->Jvalid[y]           ? TRUE : FALSE;
	      do_L_y = cp9b->Lvalid[y] && fill_L ? TRUE : FALSE;
	      do_R_y = cp9b->Rvalid[y] && fill_R ? TRUE : FALSE;
	      jp_y_sdr = j - jmin[y] - sdr;
	      /* J and L: d must satisfy vhdn <= d <= vhdx and yhdn <= d-sd <= yhdx */
	      dn = ESL_MAX(vhdn, yhdnA[yvalid_idx] + sd);
	      dx = ESL_MIN(vhdx, yhdxA[yvalid_idx] + sd);
	      if(dn <= dx) { 
		dpn = dn - vhdn; 
		dpx = dx - vhdn; 
		dp_y_sd = dn - sd - yhdnA[yvalid_idx];
		ESL_DASSERT1((dn >= vhdn && dx <= vhdx && dn - sd >= yhdnA[yvalid_idx] && dx - sd <= yhdxA[yvalid_idx])); /* the row segment lies in both bands */
		if(do_J_v && do_J_y) { 
		  k = r * 2 * MAXCONNECT + rnJ[r] + rnL[r];
		  ilir_termrow(termA + k * maxdw + dpn, Jalpha[y][jp_y_sdr] + dp_y_sd, dpx-dpn+1, tsc_v[yoffset]);
		  rJ[r][rnJ[r]] = termA + k * maxdw; rJn[r][rnJ[r]] = dpn; rJx[r][rnJ[r]] = dpx; rnJ[r]++; 
		}
		if(do_L_v && do_L_y) { 
		  k = r * 2 * MAXCONNECT + rnJ[r] + rnL[r];
		  ilir_termrow(termA + k * maxdw + dpn, Lalpha[y][jp_y_sdr] + dp_y_sd, dpx-dpn+1, tsc_v[yoffset]);
		  rL[r][rnL[r]] = termA + k * maxdw; rLn[r][rnL[r]] = dpn; rLx[r][rnL[r]] = dpx; rnL[r]++; 
		}
	      }
	      /* R: IL is silent in R mode, so we use 'd' and 'dp_y', not 'd-sd' and 'dp_y_sd' */
	      if(do_R_v && (do_J_y || do_R_y)) { 
		dn = ESL_MAX(vhdn, yhdnA[yvalid_idx]);
		dx = ESL_MIN(vhdx, yhdxA[yvalid_idx]);
		if(dn <= dx) { 
		  dpn  = dn - vhdn; 
		  dp_y = dn - yhdnA[yvalid_idx];
		  ESL_DASSERT1((dn >= vhdn && dx <= vhdx && dn >= yhdnA[yvalid_idx] && dx <= yhdxA[yvalid_idx])); /* the row segment lies in both bands */
		  if(do_J_y) ilir_rowlogsum(Ralpha[v][jp_v] + dpn, Jalpha[y][jp_y_sdr] + dp_y, dx-dn+1, tsc_v[yoffset]);
		  if(do_R_y) ilir_rowlogsum(Ralpha[v][jp_v] + dpn, Ralpha[y][jp_y_sdr] + dp_y, dx-dn+1, tsc_v[yoffset]);
		}
	      }
	    }
	    if(do_R_v) { 
	      for (dp_v = 0; dp_v < rw[r]; dp_v++) Ralpha[v][jp_v][dp_v] = ESL_MAX(Ralpha[v][jp_v][dp_v], IMPOSSIBLE);
	    }
	  }

	  /* J and L: the serial passes over d of the nr rows, interleaved */
	  if(do_J_v || do_L_v) { 
	    for (dp_v = 0; dp_v < maxw; dp_v++) { 
	      for (r = 0; r < nr; r++) { 
		if(dp_v >= rw[r]) continue;
		j    = j0 + r; 
		jp_v = j - jmin[v]; 
		d    = rhdn[r] + dp_v; 
		i    = j - d + 1;
		if(do_J_v) { 
		  sc = Jalpha[v][jp_v][dp_v];
		  for (k = 0; k < rnJ[r]; k++) { 
		    if(k == rsJ[r] && rself[r] && dp_v > 0) sc = FLogsum(sc, Jalpha[v][jp_v][dp_v-1] + tsc_self); /* d-sd is valid for v itself only if dp_v > 0 */
		    if(dp_v >= rJn[r][k] && dp_v <= rJx[r][k]) sc = FLogsum(sc, rJ[r][k][dp_v]);
		  }
		  if(rsJ[r] == rnJ[r] && rself[r] && dp_v > 0) sc = FLogsum(sc, Jalpha[v][jp_v][dp_v-1] + tsc_self);
		  sc += esc_v[dsq[i]];
		  Jalpha[v][jp_v][dp_v] = ESL_MAX(sc, IMPOSSIBLE);
		}
		if(do_L_v) { 
		  sc = Lalpha[v][jp_v][dp_v];
		  for (k = 0; k < rnL[r]; k++) { 
		    if(k == rsL[r] && rself[r] && dp_v > 0) sc = FLogsum(sc, Lalpha[v][jp_v][dp_v-1] + tsc_self);
		    if(dp_v >= rLn[r][k] && dp_v <= rLx[r][k]) sc = FLogsum(sc, rL[r][k][dp_v]);
		  }
		  if(rsL[r] == rnL[r] && rself[r] && dp_v > 0) sc = FLogsum(sc, Lalpha[v][jp_v][dp_v-1] + tsc_self);
		  sc = (d >= 2) ? sc + esc_v[dsq[i]] : esc_v[dsq[i]];
		  Lalpha[v][jp_v][dp_v] = ESL_MAX(sc, IMPOSSIBLE);
		}
	      }
	    }
	  }
	}
      } /* end of if(! StateIsDetached(cm, v) */
    }
    else if(cm->sttype[v] == IR_st) { 
      /* IR states can self transit, but {J,R}alpha[v][j][d] depends
       * only on {J,R}alpha[v][j-1][d-1] (IR cannot self transit in L
       * mode), which is complete before we start on j. So for each j
       * we FLogsum the children y, v itself included, in ascending
       * order with the more efficient for y { for d { } } nesting,
       * then add the emission score. Each cell gets the same
       * FLogsum()s in the same order as in the old for j { for d {
       * for y { } } } order (brief 26_0821-240).
       */
      if(! StateIsDetached(cm, v)) { /* if we're detached (unreachable), leave all {J,L,R}alpha values as they were initialized, as IMPOSSIBLE */
	if(do_J_v || do_R_v) { 
	  for (j = jmin[v]; j <= jmax[v]; j++) {
	    jp_v = j - jmin[v];
	    yvalid_ct = 0;
	    j_sdr = j - sdr;
	    vhdn = hd_min(cp9b, v, jp_v);
	    vhdx = hd_max(cp9b, v, jp_v);
	    for (y = cm->cfirst[v], yoffset = 0; y < (cm->cfirst[v] + cm->cnum[v]); y++, yoffset++) 
	      if((j_sdr) >= jmin[y] && ((j_sdr) <= jmax[y])) { yhdnA[yvalid_ct] = hd_min(cp9b, y, j_sdr - jmin[y]); yhdxA[yvalid_ct] = hd_max(cp9b, y, j_sdr - jmin[y]); yvalidA[yvalid_ct++] = yoffset; }
	    for (yvalid_idx = 0; yvalid_idx < yvalid_ct; yvalid_idx++) {
	      yoffset = yvalidA[yvalid_idx];
	      y = cm->cfirst[v] + yoffset;
	      do_J_y = cp9b->Jvalid[y]           ? TRUE : FALSE;
	      do_R_y = cp9b->Rvalid[y] && fill_R ? TRUE : FALSE;
	      jp_y_sdr = j - jmin[y] - sdr;
	      dn = ESL_MAX(vhdn, yhdnA[yvalid_idx] + sd);
	      dx = ESL_MIN(vhdx, yhdxA[yvalid_idx] + sd);
	      if(dn > dx) continue;
	      dpn = dn - vhdn; dp_y_sd = dn - sd - yhdnA[yvalid_idx];
	      ESL_DASSERT1((dn >= vhdn && dx <= vhdx && dn - sd >= yhdnA[yvalid_idx] && dx - sd <= yhdxA[yvalid_idx])); /* the row segment lies in both bands */
	      if(do_J_v && do_J_y) ilir_rowlogsum(Jalpha[v][jp_v] + dpn, Jalpha[y][jp_y_sdr] + dp_y_sd, dx-dn+1, tsc_v[yoffset]);
	      if(do_R_v && do_R_y) ilir_rowlogsum(Ralpha[v][jp_v] + dpn, Ralpha[y][jp_y_sdr] + dp_y_sd, dx-dn+1, tsc_v[yoffset]);
	    }
	    for (d = vhdn, dp_v = 0; d <= vhdx; d++, dp_v++) { 
	      if(do_J_v) { 
		Jalpha[v][jp_v][dp_v] += esc_v[dsq[j]];
		Jalpha[v][jp_v][dp_v] = ESL_MAX(Jalpha[v][jp_v][dp_v], IMPOSSIBLE);
	      }
	      if(do_R_v) { 
		Ralpha[v][jp_v][dp_v] = (d >= 2) ? Ralpha[v][jp_v][dp_v] + esc_v[dsq[j]] : esc_v[dsq[j]];
		Ralpha[v][jp_v][dp_v] = ESL_MAX(Ralpha[v][jp_v][dp_v], IMPOSSIBLE);
	      }
	    }
	  }
	}
	if(do_L_v) { 
	  for (j = jmin[v]; j <= jmax[v]; j++) {
	    jp_v = j - jmin[v];
	    yvalid_ct = 0;
	    vhdn = hd_min(cp9b, v, jp_v);
	    vhdx = hd_max(cp9b, v, jp_v);
	    for (y = cm->cfirst[v], yoffset = 0; y < (cm->cfirst[v] + cm->cnum[v]); y++, yoffset++) 
	      if(j >= jmin[y] && j <= jmax[y]) { yhdnA[yvalid_ct] = hd_min(cp9b, y, j - jmin[y]); yhdxA[yvalid_ct] = hd_max(cp9b, y, j - jmin[y]); yvalidA[yvalid_ct++] = yoffset; }
	    for (yvalid_idx = 0; yvalid_idx < yvalid_ct; yvalid_idx++) {
	      yoffset = yvalidA[yvalid_idx];
	      y = cm->cfirst[v] + yoffset;
	      if(y == v) continue; /* disallow IR self transits in L mode */
	      do_L_y = cp9b->Lvalid[y] && fill_L ? TRUE : FALSE;
	      do_J_y = cp9b->Jvalid[y]           ? TRUE : FALSE;
	      jp_y = j - jmin[y];
	      dn = ESL_MAX(vhdn, yhdnA[yvalid_idx]);
	      dx = ESL_MIN(vhdx, yhdxA[yvalid_idx]);
	      if(dn > dx) continue;
	      dpn = dn - vhdn; dp_y = dn - yhdnA[yvalid_idx];
	      ESL_DASSERT1((dn >= vhdn && dx <= vhdx && dn >= yhdnA[yvalid_idx] && dx <= yhdxA[yvalid_idx])); /* the row segment lies in both bands */
	      if(do_J_y) ilir_rowlogsum(Lalpha[v][jp_v] + dpn, Jalpha[y][jp_y] + dp_y, dx-dn+1, tsc_v[yoffset]);
	      if(do_L_y) ilir_rowlogsum(Lalpha[v][jp_v] + dpn, Lalpha[y][jp_y] + dp_y, dx-dn+1, tsc_v[yoffset]);
	    }
	    for (dp_v = 0; dp_v <= vhdx - vhdn; dp_v++) Lalpha[v][jp_v][dp_v] = ESL_MAX(Lalpha[v][jp_v][dp_v], IMPOSSIBLE);
	  }
	}
      } /* end of if(! StateIsDetached(cm, v) */
    }
    else if(cm->sttype[v] == ML_st || cm->sttype[v] == MR_st) {
      /* ML and MR states cannot self transit, so (as for MP, D and S
       * states below) all cells in {J,L,R}alpha[v] depend only on
       * alpha[y] for previously calc'ed y, and we can use the more
       * efficient nesting order: for y { for j { for d { } } }.
       *
       * This gives the same result as the for j { for d { for y { } } }
       * order still used for IL and IR states: each cell sees its
       * children y in the same (increasing) order, and the emission
       * score and the IMPOSSIBLE floor are applied after all children,
       * so the operations on each cell are the same and in the same
       * order (brief 26_0821-234).
       *
       * The J deck and the deck in which v emits (L for ML, R for MR)
       * use j-sdr and d-sd in y; the deck in which v is silent (R for
       * ML, L for MR) uses j and d in y.
       */
      if(! StateIsDetached(cm, v)) { /* if we're detached (unreachable), leave all {J,L,R}alpha values as they were initialized, as IMPOSSIBLE */
	int      is_ml  = (cm->sttype[v] == ML_st) ? TRUE : FALSE;
	int      do_E_v = is_ml ? do_L_v : do_R_v;  /* must we fill the deck in which v emits? */
	int      do_S_v = is_ml ? do_R_v : do_L_v;  /* must we fill the deck in which v is silent? */
	int      do_E_y, do_S_y;                    /* same, for child y */
	float ***Ealpha = is_ml ? Lalpha : Ralpha;  /* the deck in which v emits */
	float ***Salpha = is_ml ? Ralpha : Lalpha;  /* the deck in which v is silent */
	int      hdn_v, hdx_v, hdn_y, hdx_y;        /* d band limits for v and y at the current j */
	
	/* v's d band at each j in its j band, computed once for this v */
	for (jp_v = 0; jp_v <= jmax[v] - jmin[v]; jp_v++) { 
	  vhdnA[jp_v] = hd_min(cp9b, v, jp_v);
	  vhdxA[jp_v] = hd_max(cp9b, v, jp_v);
	}

	for (y = cm->cfirst[v]; y < (cm->cfirst[v] + cm->cnum[v]); y++) {
	  do_J_y  = cp9b->Jvalid[y] ? TRUE : FALSE;
	  do_E_y  = is_ml ? (cp9b->Lvalid[y] && fill_L) : (cp9b->Rvalid[y] && fill_R);
	  do_S_y  = is_ml ? (cp9b->Rvalid[y] && fill_R) : (cp9b->Lvalid[y] && fill_L);
	  yoffset = y - cm->cfirst[v];
	  tsc     = tsc_v[yoffset];

	  /* J deck, and the deck in which v emits */
	  if((do_J_v && do_J_y) || (do_E_v && do_E_y)) {
	    /* j must satisfy: jmin[v] <= j <= jmax[v] and jmin[y] <= j-sdr <= jmax[y] */
	    jn = ESL_MAX(jmin[v], jmin[y]+sdr);
	    jx = ESL_MIN(jmax[v], jmax[y]+sdr);
	    for (j = jn; j <= jx; j++) {
	      jp_v     = j - jmin[v];
	      jp_y_sdr = j - jmin[y] - sdr;
	      hdn_v    = vhdnA[jp_v];
	      hdx_v    = vhdxA[jp_v];
	      hdn_y    = hd_min(cp9b, y, jp_y_sdr);
	      hdx_y    = hd_max(cp9b, y, jp_y_sdr);
	      /* d must satisfy: hdmin[v] <= d <= hdmax[v] and hdmin[y] <= d-sd <= hdmax[y] */
	      dn       = ESL_MAX(hdn_v, hdn_y + sd);
	      dx       = ESL_MIN(hdx_v, hdx_y + sd);
	      dpn      = dn - hdn_v;
	      dpx      = dx - hdn_v;
	      dp_y_sd  = dn - hdn_y - sd;
	      for (dp_v = dpn; dp_v <= dpx; dp_v++, dp_y_sd++) {
		ESL_DASSERT1((dp_v    >= 0 && dp_v    <= (hdx_v - hdn_v)));
		ESL_DASSERT1((dp_y_sd >= 0 && dp_y_sd <= (hdx_y - hdn_y)));
		if(do_J_v && do_J_y) Jalpha[v][jp_v][dp_v] = FLogsum(Jalpha[v][jp_v][dp_v], Jalpha[y][jp_y_sdr][dp_y_sd] + tsc);
		if(do_E_v && do_E_y) Ealpha[v][jp_v][dp_v] = FLogsum(Ealpha[v][jp_v][dp_v], Ealpha[y][jp_y_sdr][dp_y_sd] + tsc);
	      }
	    }
	  }

	  /* the deck in which v is silent: J and same-deck children,
	   * using 'j' and 'd' in y, not 'j-sdr' and 'd-sd'
	   */
	  if(do_S_v && (do_J_y || do_S_y)) { /* ML/MR cannot self transit, so y != v */
	    /* j must satisfy: jmin[v] <= j <= jmax[v] and jmin[y] <= j <= jmax[y] */
	    jn = ESL_MAX(jmin[v], jmin[y]);
	    jx = ESL_MIN(jmax[v], jmax[y]);
	    for (j = jn; j <= jx; j++) {
	      jp_v  = j - jmin[v];
	      jp_y  = j - jmin[y];
	      hdn_v = vhdnA[jp_v];
	      hdx_v = vhdxA[jp_v];
	      hdn_y = hd_min(cp9b, y, jp_y);
	      hdx_y = hd_max(cp9b, y, jp_y);
	      /* d must satisfy: hdmin[v] <= d <= hdmax[v] and hdmin[y] <= d <= hdmax[y] */
	      dn    = ESL_MAX(hdn_v, hdn_y);
	      dx    = ESL_MIN(hdx_v, hdx_y);
	      dpn   = dn - hdn_v;
	      dpx   = dx - hdn_v;
	      dp_y  = dn - hdn_y;
	      for (dp_v = dpn; dp_v <= dpx; dp_v++, dp_y++) {
		ESL_DASSERT1((dp_v >= 0 && dp_v <= (hdx_v - hdn_v)));
		ESL_DASSERT1((dp_y >= 0 && dp_y <= (hdx_y - hdn_y)));
		if(do_J_y) Salpha[v][jp_v][dp_v] = FLogsum(Salpha[v][jp_v][dp_v], Jalpha[y][jp_y][dp_y] + tsc);
		if(do_S_y) Salpha[v][jp_v][dp_v] = FLogsum(Salpha[v][jp_v][dp_v], Salpha[y][jp_y][dp_y] + tsc);
	      }
	    }
	  }
	} /* end of for (y = cm->cfirst[v]... loop */

	/* add in emission score, and ensure all cells are >= IMPOSSIBLE */
	if(do_J_v || do_E_v || do_S_v) {
	  for (j = jmin[v]; j <= jmax[v]; j++) {
	    jp_v  = j - jmin[v];
	    hdn_v = vhdnA[jp_v];
	    hdx_v = vhdxA[jp_v];
	    i     = j - hdn_v + 1;
	    for (d = hdn_v, dp_v = 0; d <= hdx_v; d++, dp_v++, i--) {
	      if(do_J_v) {
		Jalpha[v][jp_v][dp_v] += is_ml ? esc_v[dsq[i]] : esc_v[dsq[j]];
		Jalpha[v][jp_v][dp_v] = ESL_MAX(Jalpha[v][jp_v][dp_v], IMPOSSIBLE);
	      }
	      if(do_E_v) {
		Ealpha[v][jp_v][dp_v] = (d >= 2) ? Ealpha[v][jp_v][dp_v] + (is_ml ? esc_v[dsq[i]] : esc_v[dsq[j]]) : (is_ml ? esc_v[dsq[i]] : esc_v[dsq[j]]);
		Ealpha[v][jp_v][dp_v] = ESL_MAX(Ealpha[v][jp_v][dp_v], IMPOSSIBLE);
	      }
	      if(do_S_v) {
		Salpha[v][jp_v][dp_v] = ESL_MAX(Salpha[v][jp_v][dp_v], IMPOSSIBLE);
	      }
	    }
	  }
	}
      } /* end of if(! StateIsDetached(cm, v)) */
    }
    else if(cm->sttype[v] == MP_st) { 
      /* MP states cannot self transit, this means that all cells in
       * alpha[v] are independent of each other, only depending on
       * alpha[y] for previously calc'ed y.  We can do the for loops
       * in any nesting order, this implementation does what I think
       * is most efficient: for y { for j { for d { } } }
       */
      for (y = cm->cfirst[v]; y < (cm->cfirst[v] + cm->cnum[v]); y++) {
	do_J_y = cp9b->Jvalid[y]           ? TRUE : FALSE;
	do_L_y = cp9b->Lvalid[y] && fill_L ? TRUE : FALSE;
	do_R_y = cp9b->Rvalid[y] && fill_R ? TRUE : FALSE;
	yoffset = y - cm->cfirst[v];
	tsc = tsc_v[yoffset];

	/* The first MP_st 'for (jp_v...' loop is for J and R matrices which use the same set of j values */
	/* j must satisfy:
	 * j >= jmin[v]
	 * j >= jmin[y]+sdr (follows from (j-sdr >= jmin[y]))
	 * j <= jmax[v]
	 * j <= jmax[y]+sdr (follows from (j-sdr <= jmax[y]))
	 * this reduces to two ESL_MAX calls
	 */
	jn = ESL_MAX(jmin[v], jmin[y]+sdr);
	jx = ESL_MIN(jmax[v], jmax[y]+sdr);
	jpn = jn - jmin[v];
	jpx = jx - jmin[v];
	jp_y_sdr = jn - jmin[y] - sdr;
	/* for Lalpha, we use 'jp_y=j-min[y]' instead of 'jp_y_sdr=j-jmin[y]-sdr' */
	
	if((do_J_v && do_J_y) || (do_R_v && (do_J_y || do_R_y))) { 
	  for (jp_v = jpn; jp_v <= jpx; jp_v++, jp_y_sdr++, jp_y++) {
	    ESL_DASSERT1((jp_v >= 0 && jp_v <= (jmax[v]-jmin[v])));
	    ESL_DASSERT1((jp_y_sdr >= 0 && jp_y_sdr <= (jmax[y]-jmin[y])));
	    
	    if(do_J_v && do_J_y) { 
	      /* J matrix: */
	      /* d must satisfy:
	       * d >= hdmin[v][jp_v]
	       * d >= hdmin[y][jp_y_sdr]+sd (follows from (d-sd >= hdmin[y][jp_y_sdr]))
	       * d <= hdmax[v][jp_v]
	       * d <= hdmax[y][jp_y_sdr]+sd (follows from (d-sd <= hdmax[y][jp_y_sdr]))
	       * this reduces to two ESL_MAX calls
	       */
	      dn = ESL_MAX(hd_min(cp9b, v, jp_v), hd_min(cp9b, y, jp_y_sdr) + sd);
	      dx = ESL_MIN(hd_max(cp9b, v, jp_v), hd_max(cp9b, y, jp_y_sdr) + sd);
	      dpn       = dn - hd_min(cp9b, v, jp_v);
	      dpx       = dx - hd_min(cp9b, v, jp_v);
	      dp_y_sd   = dn - hd_min(cp9b, y, jp_y_sdr) - sd;
	      
	      for (dp_v = dpn; dp_v <= dpx; dp_v++, dp_y_sd++) { 
		ESL_DASSERT1((dp_v      >= 0 && dp_v       <= (hd_max(cp9b, v, jp_v)     - hd_min(cp9b, v, jp_v))));
		ESL_DASSERT1((dp_y_sd   >= 0 && dp_y_sd    <= (hd_max(cp9b, y, jp_y_sdr) - hd_min(cp9b, y, jp_y_sdr))));
		Jalpha[v][jp_v][dp_v] = FLogsum(Jalpha[v][jp_v][dp_v], Jalpha[y][jp_y_sdr][dp_y_sd] + tsc);
	      }
	    }
	    
	    if(do_R_v && (do_R_y || do_J_y)) { 
	      /* R matrix: */
	      /* d must satisfy:
	       * d >= hdmin[v][jp_v]
	       * d >= hdmin[y][jp_y_sd]+sd (follows from (d-sd >= hdmin[y][jp_y_sd]))
	       * d <= hdmax[v][jp_v]
	       * d <= hdmax[y][jp_y_sd]+sd (follows from (d-sd <= hdmax[y][jp_y_sd]))
	       * this reduces to two ESL_MAX calls
	       */
	      dn = ESL_MAX(hd_min(cp9b, v, jp_v), hd_min(cp9b, y, jp_y_sdr) + sdr);
	      dx = ESL_MIN(hd_max(cp9b, v, jp_v), hd_max(cp9b, y, jp_y_sdr) + sdr);
	      dpn       = dn - hd_min(cp9b, v, jp_v);
	      dpx       = dx - hd_min(cp9b, v, jp_v);
	      dp_y_sdr  = dn - hd_min(cp9b, y, jp_y_sdr) - sdr;
	      /* for {L,R}alpha, we use 'dp_y_sdr' instead of 'dy_y_sd' */
	      
	      for (dp_v = dpn; dp_v <= dpx; dp_v++, dp_y_sdr++) { 
		/* we use 'dp_y_sdr' here, not 'dp_y_sd' (which we used in the corresponding loop for J above) */
		ESL_DASSERT1((dp_y_sdr  >= 0 && dp_y_sdr   <= (hd_max(cp9b, y, jp_y_sdr) - hd_min(cp9b, y, jp_y_sdr))));
		if(do_J_y) Ralpha[v][jp_v][dp_v] = FLogsum(Ralpha[v][jp_v][dp_v], Jalpha[y][jp_y_sdr][dp_y_sdr] + tsc); 
		if(do_R_y) Ralpha[v][jp_v][dp_v] = FLogsum(Ralpha[v][jp_v][dp_v], Ralpha[y][jp_y_sdr][dp_y_sdr] + tsc); 
	      }
	    }
	  }
	}

	if(do_L_v && (do_L_y || do_J_y)) { 
	  /* The second MP_st 'for (jp_v...' loop is for L matrix, which uses a different set of j values from J and R */
	  /* j must satisfy:
	   * j >= jmin[v]
	   * j >= jmin[y] (follows from (j >= jmin[y]))
	   * j <= jmax[v]
	   * j <= jmax[y] (follows from (j <= jmax[y]))
	   * this reduces to two ESL_MAX calls
	   */
	  jn = ESL_MAX(jmin[v], jmin[y]);
	  jx = ESL_MIN(jmax[v], jmax[y]);
	  jpn = jn - jmin[v];
	  jpx = jx - jmin[v];
	  jp_y = jn - jmin[y];
	  /* for Lalpha, we use 'jp_y=j-min[y]' instead of 'jp_y_sdr=j-jmin[y]-sdr' */
	  
	  for (jp_v = jpn; jp_v <= jpx; jp_v++, jp_y++) {
	    ESL_DASSERT1((jp_v >= 0 && jp_v <= (jmax[v]-jmin[v])));
	    
	    /* d must satisfy:
	     * d >= hdmin[v][jp_v]
	     * d >= hdmin[y][jp_y_sd]+sd (follows from (d-sd >= hdmin[y][jp_y_sd]))
	     * d <= hdmax[v][jp_v]
	     * d <= hdmax[y][jp_y_sd]+sd (follows from (d-sd <= hdmax[y][jp_y_sd]))
	     * this reduces to two ESL_MAX calls
	     */
	    dn = ESL_MAX(hd_min(cp9b, v, jp_v), hd_min(cp9b, y, jp_y) + sdr);
	    dx = ESL_MIN(hd_max(cp9b, v, jp_v), hd_max(cp9b, y, jp_y) + sdr);
	    dpn       = dn - hd_min(cp9b, v, jp_v);
	    dpx       = dx - hd_min(cp9b, v, jp_v);
	    dp_y_sdl  = dn - hd_min(cp9b, y, jp_y) - sdl;
	    /* for Lalpha, we use 'dp_y_sdl' instead of 'dy_y_sd' */
	    
	    for (dp_v = dpn; dp_v <= dpx; dp_v++, dp_y_sdl++) { 
	      /* we use 'dp_y_sdl' here, not 'dp_y_sd' (which we used in the corresponding loop for J above) */
	      ESL_DASSERT1((dp_y_sdl >= 0 && dp_y_sdl  <= (hd_max(cp9b, y, jp_y) - hd_min(cp9b, y, jp_y))));
	      if(do_J_y) Lalpha[v][jp_v][dp_v] = FLogsum(Lalpha[v][jp_v][dp_v], Jalpha[y][jp_y][dp_y_sdl] + tsc);
	      if(do_L_y) Lalpha[v][jp_v][dp_v] = FLogsum(Lalpha[v][jp_v][dp_v], Lalpha[y][jp_y][dp_y_sdl] + tsc);
	    }
	  }
	}
      }
      /* add in emission score */
      for (j = jmin[v]; j <= jmax[v]; j++) { 
	jp_v  = j - jmin[v];
	i     = j - hd_min(cp9b, v, jp_v) + 1;
	for (d = hd_min(cp9b, v, jp_v), dp_v = 0; d <= hd_max(cp9b, v, jp_v); d++, dp_v++) 
	  {
	    if(d >= 2) { 
	      if(do_J_v) Jalpha[v][jp_v][dp_v] += esc_v[dsq[i]*cm->abc->Kp+dsq[j]];
	      if(do_L_v) Lalpha[v][jp_v][dp_v] += lmesc_v[dsq[i]];
	      if(do_R_v) Ralpha[v][jp_v][dp_v] += rmesc_v[dsq[j]];
	    }
	    else { 
	      /* The else arm covers d==0 as well as d==1. d==0 gives i==j+1
	       * (the trailing sentinel when j==L) and is out of domain for a
	       * pair state regardless; d==1 gives i==j, out of domain at j==0.
	       * Only d==1 with j>0 is a real cell (#52). */
	      if(do_J_v) Jalpha[v][jp_v][dp_v] = IMPOSSIBLE;
	      if(d == 1 && j > 0) { 
		if(do_L_v) Lalpha[v][jp_v][dp_v] = lmesc_v[dsq[i]];
		if(do_R_v) Ralpha[v][jp_v][dp_v] = rmesc_v[dsq[j]];
	      }
	      else { 
		if(do_L_v) Lalpha[v][jp_v][dp_v] = IMPOSSIBLE;
		if(do_R_v) Ralpha[v][jp_v][dp_v] = IMPOSSIBLE;
	      }
	    }
	    i--;
	  }
      }
      /* ensure all cells are >= IMPOSSIBLE */
      for (j = jmin[v]; j <= jmax[v]; j++) { 
	jp_v  = j - jmin[v];
	for (dp_v = 0; dp_v <= (hd_max(cp9b, v, jp_v) - hd_min(cp9b, v, jp_v)); dp_v++) {
	  if(do_J_v) Jalpha[v][jp_v][dp_v] = ESL_MAX(Jalpha[v][jp_v][dp_v], IMPOSSIBLE);
	  if(do_L_v) Lalpha[v][jp_v][dp_v] = ESL_MAX(Lalpha[v][jp_v][dp_v], IMPOSSIBLE);
	  if(do_R_v) Ralpha[v][jp_v][dp_v] = ESL_MAX(Ralpha[v][jp_v][dp_v], IMPOSSIBLE);
	}
      }
    }
    else if(cm->sttype[v] != B_st) { /* entered if state v is D or S (! E && ! B && ! ML && ! IL && ! MR && ! IR) */
      /* D, S states cannot self transit, this means that all cells in
       * alpha[v] are independent of each other, only depending on
       * alpha[y] for previously calc'ed y.  We can do the for loops
       * in any nesting order, this implementation does what I think
       * is most efficient: for y { for j { for d { } } }
       */
      for (y = cm->cfirst[v]; y < (cm->cfirst[v] + cm->cnum[v]); y++) {
	do_J_y = cp9b->Jvalid[y]           ? TRUE : FALSE;
	do_L_y = cp9b->Lvalid[y] && fill_L ? TRUE : FALSE;
	do_R_y = cp9b->Rvalid[y] && fill_R ? TRUE : FALSE;
	yoffset = y - cm->cfirst[v];
	tsc = tsc_v[yoffset];
	
	if((do_J_v && do_J_y) || (do_L_v && do_L_y) || (do_R_v && do_R_y)) { 
	  /* j must satisfy:
	   * j >= jmin[v]
	   * j >= jmin[y]+sdr (follows from (j-sdr >= jmin[y]))
	   * j <= jmax[v]
	   * j <= jmax[y]+sdr (follows from (j-sdr <= jmax[y]))
	   * this reduces to two ESL_MAX calls
	   */
	  jn = ESL_MAX(jmin[v], jmin[y]+sdr);
	  jx = ESL_MIN(jmax[v], jmax[y]+sdr);
	  jpn = jn - jmin[v];
	  jpx = jx - jmin[v];
	  jp_y_sdr = jn - jmin[y] - sdr;
	  
	  for (jp_v = jpn; jp_v <= jpx; jp_v++, jp_y_sdr++) {
	    ESL_DASSERT1((jp_v >= 0 && jp_v <= (jmax[v]-jmin[v])));
	    ESL_DASSERT1((jp_y_sdr >= 0 && jp_y_sdr <= (jmax[y]-jmin[y])));
	    
	    /* d must satisfy:
	     * d >= hdmin[v][jp_v]
	     * d >= hdmin[y][jp_y_sdr]+sd (follows from (d-sd >= hdmin[y][jp_y_sdr]))
	     * d <= hdmax[v][jp_v]
	     * d <= hdmax[y][jp_y_sdr]+sd (follows from (d-sd <= hdmax[y][jp_y_sdr]))
	     * this reduces to two ESL_MAX calls
	     */
	    dn = ESL_MAX(hd_min(cp9b, v, jp_v), hd_min(cp9b, y, jp_y_sdr) + sd);
	    dx = ESL_MIN(hd_max(cp9b, v, jp_v), hd_max(cp9b, y, jp_y_sdr) + sd);
	    dpn     = dn - hd_min(cp9b, v, jp_v);
	    dpx     = dx - hd_min(cp9b, v, jp_v);
	    dp_y_sd = dn - hd_min(cp9b, y, jp_y_sdr) - sd;
	    
	    for (dp_v = dpn; dp_v <= dpx; dp_v++, dp_y_sd++) { 
	      ESL_DASSERT1((dp_v    >= 0 && dp_v     <= (hd_max(cp9b, v, jp_v)     - hd_min(cp9b, v, jp_v))));
	      ESL_DASSERT1((dp_y_sd >= 0 && dp_y_sd  <= (hd_max(cp9b, y, jp_y_sdr) - hd_min(cp9b, y, jp_y_sdr))));
	      if(do_J_v && do_J_y) Jalpha[v][jp_v][dp_v] = FLogsum(Jalpha[v][jp_v][dp_v], Jalpha[y][jp_y_sdr][dp_y_sd] + tsc);
	      if(do_L_v && do_L_y) Lalpha[v][jp_v][dp_v] = FLogsum(Lalpha[v][jp_v][dp_v], Lalpha[y][jp_y_sdr][dp_y_sd] + tsc);
	      if(do_R_v && do_R_y) Ralpha[v][jp_v][dp_v] = FLogsum(Ralpha[v][jp_v][dp_v], Ralpha[y][jp_y_sdr][dp_y_sd] + tsc);

	      /* an easy to overlook case: if d == 0, set L and R values to IMPOSSIBLE */
	      if(dp_v == dpn && dn == 0) { /* d is 0 */
		if(do_L_v) Lalpha[v][jp_v][dp_v] = IMPOSSIBLE;
		if(do_R_v) Ralpha[v][jp_v][dp_v] = IMPOSSIBLE;
	      }		
	    }
	  }
	}
      }
      /* no emission score to add */
    }
    else { /* B_st */ 
      y = cm->cfirst[v]; /* left  subtree */
      z = cm->cnum[v];   /* right subtree */

      do_J_y = cp9b->Jvalid[y]           ? TRUE : FALSE;
      do_L_y = cp9b->Lvalid[y] && fill_L ? TRUE : FALSE;
      do_R_y = cp9b->Rvalid[y] && fill_R ? TRUE : FALSE;

      do_J_z = cp9b->Jvalid[z]           ? TRUE : FALSE;
      do_L_z = cp9b->Lvalid[z] && fill_L ? TRUE : FALSE;
      do_R_z = cp9b->Rvalid[z] && fill_R ? TRUE : FALSE;
      
      /* Any valid j must be within both state v and state z's j band 
       * I think jmin[v] <= jmin[z] is guaranteed by the way bands are 
       * constructed, but we'll check anyway. 
       */
      jn = (jmin[v] > jmin[z]) ? jmin[v] : jmin[z];
      jx = (jmax[v] < jmax[z]) ? jmax[v] : jmax[z];
      /* the main j loop */
      /* For B states, inequalities (5) and (6) below reduce to two conditions
       * that do not depend on k, because y (BEGL_S) starts at the same i as v:
       * imin[y] <= i <= imax[y], with i = j-d+1, and k <= d - hd_dn[y], so the
       * valid k for each (j,d) are the contiguous range kn..kxd computed below.
       * Same k, in the same order, as before (brief 26_0821-236).
       */
      int imin_y = cp9b->imin[y];
      int imax_y = cp9b->imax[y];
      int dn_y   = cp9b->hd_dn[y];  /* >= 0, y is not an E state */
      int hdn_z, kxd;
      ESL_DASSERT1((dn_y >= 0));
      for (j = jn; j <= jx; j++) { 
	jp_v = j - jmin[v];
	jp_y = j - jmin[y];
	jp_z = j - jmin[z];
	hdn_z = hd_min(cp9b, z, jp_z);
	kn = ((j-jmax[y]) > (hd_min(cp9b, z, jp_z))) ? (j-jmax[y]) : hd_min(cp9b, z, jp_z);
        kn = ESL_MAX(kn, 0); /* kn must be non-negative, added with fix to bug i36 */
	/* kn satisfies inequalities (1) and (3) (listed below)*/	
	kx = ( jp_y       < (hd_max(cp9b, z, jp_z))) ?  jp_y       : hd_max(cp9b, z, jp_z);
	/* kn satisfies inequalities (2) and (4) (listed below)*/	
	i = j - hd_min(cp9b, v, jp_v) + 1;
	for (d = hd_min(cp9b, v, jp_v); d <= hd_max(cp9b, v, jp_v); d++, i--) {
	  dp_v = d - hd_min(cp9b, v, jp_v);  /* d index for state v in alpha w/mem eff bands */
	      
	  /* Find the first k value that implies a valid cell in the {J,L,R} matrix y and z decks.
	   * This k must satisfy the following 6 inequalities (some may be redundant):
	   * (1) k >= j-jmax[y];
	   * (2) k <= j-jmin[y]; 
	   *     1 and 2 guarantee (j-k) is within state y's j band
	   *
	   * (3) k >= hdmin[z][j-jmin[z]];
	   * (4) k <= hdmax[z][j-jmin[z]]; 
	   *     3 and 4 guarantee k is within z's j=(j), d band
	   *
	   * (5) k >= d-hdmax[y][j-jmin[y]-k];
	   * (6) k <= d-hdmin[y][j-jmin[y]-k]; 
	   *     5 and 6 guarantee (d-k) is within state y's j=(j-k) d band
	   *
	   * kn and kx were set above (outside (for (dp_v...) loop) that
	   * satisfy 1-4 (b/c 1-4 are d-independent and k-independent)
	   * RHS of inequalities 5 and 6 are dependent on k, so we check
	   * for these within the next for loop.
	   *
	   * To update a cell in the T matrix with a sum of an R matrix value for y
	   * and a L matrix value for z, there are 2 additional inequalities to satisfy:
	   * (7) k != 0
	   * (8) k != d
	   * We ensure 7 and 8 in the loop below.
	   */
	  kxd = (j - d + 1 >= imin_y && j - d + 1 <= imax_y) ? ESL_MIN(kx, d - dn_y) : kn - 1;
	  for(k = kn; k <= kxd; k++) { 
	    ESL_DASSERT1(((k >= d - hd_max(cp9b, y, jp_y-k)) && k <= d - hd_min(cp9b, y, jp_y-k)));
	    {
	      /* for current k, all 6 inequalities have been satisified 
	       * so we know the cells corresponding to the platonic 
	       * matrix cells alpha[v][j][d], alpha[y][j-k][d-k], and
	       * alpha[z][j][k] are all within the bands. These
	       * cells correspond to alpha[v][jp_v][dp_v], 
	       * alpha[y][jp_y-k][d-hdmin[jp_y-k]-k],
	       * and alpha[z][jp_z][k-hdmin[jp_z]];
	       */
	      kp_z = k-hdn_z;
	      dp_y = d-ESL_MAX(j-k-imax_y+1, dn_y); /* == d-hd_min(cp9b, y, jp_y-k) */
	      if(do_J_v && do_J_y && do_J_z) Jalpha[v][jp_v][dp_v] = FLogsum(Jalpha[v][jp_v][dp_v], Jalpha[y][jp_y-k][dp_y - k] + Jalpha[z][jp_z][kp_z]);
	      if(do_L_v && do_J_y && do_L_z) Lalpha[v][jp_v][dp_v] = FLogsum(Lalpha[v][jp_v][dp_v], Jalpha[y][jp_y-k][dp_y - k] + Lalpha[z][jp_z][kp_z]);
	      if(do_R_v && do_R_y && do_J_z) Ralpha[v][jp_v][dp_v] = FLogsum(Ralpha[v][jp_v][dp_v], Ralpha[y][jp_y-k][dp_y - k] + Jalpha[z][jp_z][kp_z]);
	      if((k != 0) && (k != d)) {
		if(do_T_v && do_R_y && do_L_z) Talpha[v][jp_v][dp_v] = FLogsum(Talpha[v][jp_v][dp_v], Ralpha[y][jp_y-k][dp_y - k] + Lalpha[z][jp_z][kp_z]);
	      }
	    }
	  }
	}
      }

      /* two additional special cases in trCYK (these are not in standard CYK).
       * we do these in their own for(j.. { for(d.. { } } loops b/c one 
       * is independent of z, the other of y, unlike the above loop which is dependent 
       * on both.
       */
      if(do_L_v && (do_J_y || do_L_y)) { 
	jn = (jmin[v] > jmin[y]) ? jmin[v] : jmin[y];
	jx = (jmax[v] < jmax[y]) ? jmax[v] : jmax[y];
	for (j = jn; j <= jx; j++) { 
	  jp_v = j - jmin[v];
	  jp_y = j - jmin[y];
	  ESL_DASSERT1((j >= jmin[v] && j <= jmax[v]));
	  ESL_DASSERT1((j >= jmin[y] && j <= jmax[y]));
	  dn = (hd_min(cp9b, v, jp_v) > hd_min(cp9b, y, jp_y)) ? hd_min(cp9b, v, jp_v) : hd_min(cp9b, y, jp_y);
	  dx = (hd_max(cp9b, v, jp_v) < hd_max(cp9b, y, jp_y)) ? hd_max(cp9b, v, jp_v) : hd_max(cp9b, y, jp_y);
	  for(d = dn; d <= dx; d++) { 
	    dp_v = d - hd_min(cp9b, v, jp_v);
	    dp_y = d - hd_min(cp9b, y, jp_y);
	    ESL_DASSERT1((d >= hd_min(cp9b, v, jp_v) && d <= hd_max(cp9b, v, jp_v)));
	    ESL_DASSERT1((d >= hd_min(cp9b, y, jp_y) && d <= hd_max(cp9b, y, jp_y)));
	    if(do_J_y) Lalpha[v][jp_v][dp_v] = FLogsum(Lalpha[v][jp_v][dp_v], Jalpha[y][jp_y][dp_y]);
	    if(do_L_y) Lalpha[v][jp_v][dp_v] = FLogsum(Lalpha[v][jp_v][dp_v], Lalpha[y][jp_y][dp_y]);
	  }
	}
      }
      if(do_R_v && (do_J_z || do_R_z)) { 
	jn = (jmin[v] > jmin[z]) ? jmin[v] : jmin[z];
	jx = (jmax[v] < jmax[z]) ? jmax[v] : jmax[z];
	for (j = jn; j <= jx; j++) { 
	  jp_v = j - jmin[v];
	  jp_z = j - jmin[z];
	  ESL_DASSERT1((j >= jmin[v] && j <= jmax[v]));
	  ESL_DASSERT1((j >= jmin[z] && j <= jmax[z]));
	  dn = (hd_min(cp9b, v, jp_v) > hd_min(cp9b, z, jp_z)) ? hd_min(cp9b, v, jp_v) : hd_min(cp9b, z, jp_z);
	  dx = (hd_max(cp9b, v, jp_v) < hd_max(cp9b, z, jp_z)) ? hd_max(cp9b, v, jp_v) : hd_max(cp9b, z, jp_z);
	  for(d = dn; d <= dx; d++) { 
	    dp_v = d - hd_min(cp9b, v, jp_v);
	    dp_z = d - hd_min(cp9b, z, jp_z);
	    ESL_DASSERT1((d >= hd_min(cp9b, v, jp_v) && d <= hd_max(cp9b, v, jp_v)));
	    ESL_DASSERT1((d >= hd_min(cp9b, z, jp_z) && d <= hd_max(cp9b, z, jp_z)));
	    if(do_J_z) Ralpha[v][jp_v][dp_v] = FLogsum(Ralpha[v][jp_v][dp_v], Jalpha[z][jp_z][dp_z]);
	    if(do_R_z) Ralpha[v][jp_v][dp_v] = FLogsum(Ralpha[v][jp_v][dp_v], Ralpha[z][jp_z][dp_z]);
	  }
	}
      }
    } /* end of B_st recursion */

    /* Now handle from ROOT_S, state 0. So far we haven't touched
     * the {J,L,R,T}alpha[0] decks at all since initialization and here 
     * we'll only update at most 1 cell in each, the one pertaining
     * to a full alignment [0][L][L]. 
     * 
     * In truncated alignment the only way out of ROOT_S in local or
     * global mode is via a 'truncated begin' with a score (penalty)
     * from cm->trp into any emitting state. The penalty was
     * calculated in cm_tr_penalties_Create() and differs depending on
     * whether we are in local or global mode and the value of
     * 'pty_idx' which was passed in.
     */
    if(L >= jmin[v] && L <= jmax[v]) { 
      jp_v = L - jmin[v];
      Lp   = L - hd_min(cp9b, v, jp_v);
      if(L >= hd_min(cp9b, v, jp_v) && L <= hd_max(cp9b, v, jp_v)) {
	/* If we get here alpha[v][jp_v][Lp] and alpha[0][jp_0][Lp0]
	 * are valid cells in the banded alpha matrix, corresponding to 
	 * alpha[v][L][L] and alpha[0][L][L] in the platonic matrix.
	 * (We've already made sure alpha[0][jp_0][Lp_0] was valid 
	 * at the beginning of the function.)
	 */
	trpenalty = (cm->flags & CMH_LOCAL_BEGIN) ? cm->trp->l_ptyAA[pty_idx][v] : cm->trp->g_ptyAA[pty_idx][v];
	if(NOT_IMPOSSIBLE(trpenalty)) { 
	  /* include full length hits in J matrix */
	  if(do_J_v && cp9b->Jvalid[0]) { 
	    Jalpha[0][jp_0][Lp_0] = FLogsum(Jalpha[0][jp_0][Lp_0], Jalpha[v][jp_v][Lp] + trpenalty);
	    if(fl_bonus != 0.) { /* split the J root sum for the mode choice below; the matrix is unchanged */
	      if(cm_tr_IsFullLengthEntry(cm, v)) Jfl = FLogsum(Jfl, Jalpha[v][jp_v][Lp] + trpenalty);
	      else                               Jo  = FLogsum(Jo,  Jalpha[v][jp_v][Lp] + trpenalty);
	    }
	  }
	  /* include full length hits in L matrix */
	  if(do_L_v && cp9b->Lvalid[0]) { 
	    Lalpha[0][jp_0][Lp_0] = FLogsum(Lalpha[0][jp_0][Lp_0], Lalpha[v][jp_v][Lp] + trpenalty);
	  }	    
	  /* include full length hits in R matrix */
	  if(do_R_v && cp9b->Rvalid[0]) { 
	    Ralpha[0][jp_0][Lp_0] = FLogsum(Ralpha[0][jp_0][Lp_0], Ralpha[v][jp_v][Lp] + trpenalty);
	  }	    
	  /* include full length hits in T matrix */
	  if(do_T_v && cp9b->Tvalid[0]) { 
	    Talpha[0][jp_0][Lp_0] = FLogsum(Talpha[0][jp_0][Lp_0], Talpha[v][jp_v][Lp] + trpenalty);
	  }
	}
      }
    }
  } /* end of for (v = cm->M-1; v > 0; v--) */
  
  /* determine mode of optimal alignment, if it was preset then use that */
  if(preset_mode == TRMODE_J) { 
    sc   = Jalpha[0][jp_0][Lp_0];
    mode = TRMODE_J;
  }
  else if(preset_mode == TRMODE_L) { 
    sc   = Lalpha[0][jp_0][Lp_0];
    mode = TRMODE_L;
  }
  else if(preset_mode == TRMODE_R) { 
    sc   = Ralpha[0][jp_0][Lp_0];
    mode = TRMODE_R;
  }
  else if(preset_mode == TRMODE_T) { 
    sc   = Talpha[0][jp_0][Lp_0];
    mode = TRMODE_T;
  }
  else { /* preset_mode was unknown, max score determines mode */
    sc = IMPOSSIBLE;
    mode = TRMODE_UNKNOWN;
    
    /* J's score includes the full-length bonus, see cm_tr_FullLengthBonus() */
    float Jsc = (! cp9b->Jvalid[0]) ? IMPOSSIBLE : ((fl_bonus != 0.) ? FLogsum(Jfl + fl_bonus, Jo) : Jalpha[0][jp_0][Lp_0]); /* J deck may not exist if ! Jvalid[0] */
    if (cp9b->Jvalid[0] && Jsc > sc) {
      sc   = Jsc;
      mode = TRMODE_J;
    }
    if (fill_L && cp9b->Lvalid[0] && Lalpha[0][jp_0][Lp_0] > sc) { 
      sc   = Lalpha[0][jp_0][Lp_0];
      mode = TRMODE_L;
    }
    if (fill_R && cp9b->Rvalid[0] && Ralpha[0][jp_0][Lp_0] > sc) { 
      sc   = Ralpha[0][jp_0][Lp_0];
      mode = TRMODE_R;
    }
    if (fill_T && cp9b->Tvalid[0] && Talpha[0][jp_0][Lp_0] > sc) { 
      sc   = Talpha[0][jp_0][Lp_0];
      mode = TRMODE_T;
    }
  }


#if eslDEBUGLEVEL >= 2
  /* Uncomment to dump matrix to file. Careful...this could be very large. */
  /* FILE *fp1; fp1 = fopen("tmp.tru_ihbmx", "w");   cm_tr_hb_mx_Dump(fp1, mx, mode, TRUE); fclose(fp1); */
#endif

  if(ret_mode != NULL) *ret_mode = mode;    
  if(ret_sc   != NULL) *ret_sc   = sc;

  free(el_scA);
  free(vhdnA); vhdnA = NULL;
  free(vhdxA); vhdxA = NULL;
  free(termA);
  free(yvalidA);

  if(ret_sc != NULL) *ret_sc = sc;

  ESL_DPRINTF1(("#DEBUG: cm_TrInsideAlignHB() return sc: %f\n", sc));

  if(*ret_mode == TRMODE_UNKNOWN) ESL_FAIL(eslEAMBIGUOUS, errbuf, "cm_TrInsideAlignHB() no valid parsetree found");
  
  return eslOK;

 ERROR: 
  if(termA != NULL) free(termA);
  if(vhdnA != NULL) free(vhdnA);
  if(vhdxA != NULL) free(vhdxA);
  ESL_FAIL(status, errbuf, "Memory allocation error.\n");
}

/* Function: cm_TrOptAccAlign()
 * based on cm_OptAccAlign()
 *
 * Date:     EPN, Wed Sep 28 13:16:12 2011
 *
 * Purpose: Run the truncated version of the Holmes/Durbin optimal
 *           accuracy algorithm on a full target sequence 1..L, given
 *           a pre-filled posterior matrix. Uses float log odds
 *           scores.  Non-banded version. See cm_OptAccAlignHB() for
 *           HMM banded version.
 * 
 *           A CM_TR_EMIT_MX matrix <emit_mx> must be passed in,
 *           filled by cm_TrEmitterPosterior(), with values:
 *
 *           {J,L}l_pp[v][i]: log of the posterior probability that
 *           state v emitted residue i leftwise either at (if a match
 *           state) or *after* (if an insert state) the left consensus
 *           position modeled by state v's node, either in Joint 
 *           marginal or Left marginal mode {J or L}.
 *
 *           {J,R}r_pp[v][i]: log of the posterior probability that
 *           state v emitted residue i rightwise either at (if a match
 *           state) or *before* (if an insert state) the right
 *           consensus position modeled by state v's node, either in
 *           Joint marginal or Right marginal mode {J or R}.
 *
 *           {J,L}l_pp[v] is NULL for states that do not emit leftwise
 *           {J,r}r_pp[v] is NULL for states that do not emit rightwise
 *
 *           Additionally, a CM_TR_MX DP matrix <mx> and
 *           CM_TR_SHADOW_MX <shmx> must be passed in. <shmx> will be
 *           expanded and filled here with traceback pointers to allow
 *           the optimally accurate parsetree to be recovered in
 *           cm_alignT() and <mx> will be expanded and filled with the
 *           optimal accuracy scores, where:
 *
 *           mx->{J,L,R,T}dp[v][j][d]: log of the sum of the posterior
 *           probabilities of emitting residues i..j in the subtree
 *           rooted at v given that v is in marginal mode J,L,R, or T.
 *
 *           The optimally accurate parsetree in marginal mode
 *           <preset_mode>, i.e. the parsetree that maximizes the sum
 *           of the posterior probabilities of all 1..L emitted
 *           residues, will be found. Its score is returned in
 *           <ret_sc>. The optimal truncated entry state is returned in
 *           <ret_b>, regardless of if we're in global or local mode
 *           because all truncated alignments must use a truncated 
 *           begin.
 *
 * Args:     cm          - the model
 *           errbuf      - char buffer for reporting errors
 *           dsq         - the digitaized sequence [1..L]   
 *           L           - length of the dsq
 *           size_limit  - max number of Mb for DP matrix, if matrix is bigger return eslERANGE 
 *           preset_mode - the pre-determined alignment mode, must not be TRMODE_UNKNOWN
 *           pass_idx    - pipeline pass index, indicates what truncation penalty to use
 *           mx          - the DP matrix to fill in
 *           shmx        - the shadow matrix to fill in
 *           emit_mx     - pre-filled emit matrix
 *           ret_b       - optimal entry point (state) for the alignment
 *           ret_pp      - RETURN: average posterior probability of aligned residues
 *                         in the optimally accurate parsetree
 *
 * Returns: <eslOK>     on success.
 * Throws:  <eslERANGE> if required CM_TR_HB_MX size exceeds <size_limit>
 *          If !eslOK: alignment has been aborted, ret_* variables are not valid
 */
int
cm_TrOptAccAlign(CM_t *cm, char *errbuf, ESL_DSQ *dsq, int L, float size_limit, char preset_mode, int pass_idx, 
		 CM_TR_MX *mx, CM_TR_SHADOW_MX *shmx, CM_TR_EMIT_MX *emit_mx, int *ret_b, float *ret_pp)
{
  int      status;          /* easel status code */
  int      v,y,z;	    /* indices for states  */
  int      j,d,i,k;	    /* indices in sequence dimensions */
  float    sc;		    /* temporary log odds score */
  float    pp;		    /* average posterior probability of all emitted residues */
  int      yoffset;	    /* y=base+offset -- counter in child states that v can transit to */
  int      sd;              /* StateDelta(cm->sttype[v]) */
  int      sdl;             /* StateLeftDelta(cm->sttype[v] */
  int      sdr;             /* StateRightDelta(cm->sttype[v] */
  int      j_sdr;           /* j - sdr */
  int      d_sd;            /* d - sd */
  int      d_sdl;           /* d - sdl */
  int      d_sdr;           /* d - sdr */
  int      have_el;         /* TRUE if local ends are on in the CM, otherwise FALSE */
  int64_t  c;               /* 64-bit int counter */

  /* other variables used in truncated version, but not standard version (not in cm_OptAccAlign()) */
  int   b = 0;		    /* best truncated entry state */
  int   Lyoffset0;          /* first yoffset to use for updating L matrix in IR/MR states, 1 if IR, 0 if MR */
  int   Ryoffset0;          /* first yoffset to use for updating R matrix in IL/ML states, 1 if IL, 0 if ML */
  int   fill_L, fill_R, fill_T; /* must we fill in the L, R, and T matrices? */
  int   pty_idx;            /* index for truncation penalty, determined by pass_idx */
  float trpenalty;          /* truncation penalty, differs based on pty_idx and if we're local or global */
  int   nins_v;             /* number of insert states reachable from current state */
  int   yctr;               /* used for special for(y) loops in TrOptAcc (see code) */

  /* the DP matrices */
  float ***Jalpha  = mx->Jdp; /* pointer to the Jalpha DP matrix */
  float ***Lalpha  = mx->Ldp; /* pointer to the Lalpha DP matrix */
  float ***Ralpha  = mx->Rdp; /* pointer to the Ralpha DP matrix */
  float ***Talpha  = mx->Tdp; /* pointer to the Talpha DP matrix */

  char  ***Jyshadow = shmx->Jyshadow; /* pointer to the Jyshadow matrix */
  char  ***Lyshadow = shmx->Lyshadow; /* pointer to the Lyshadow matrix */
  char  ***Ryshadow = shmx->Ryshadow; /* pointer to the Ryshadow matrix */
  int   ***Jkshadow = shmx->Jkshadow; /* pointer to the Jkshadow matrix */
  int   ***Lkshadow = shmx->Lkshadow; /* pointer to the Lkshadow matrix */
  int   ***Rkshadow = shmx->Rkshadow; /* pointer to the Rkshadow matrix */
  int   ***Tkshadow = shmx->Tkshadow; /* pointer to the Tkshadow matrix */
  char  ***Lkmode   = shmx->Lkmode;   /* pointer to the Lkmode matrix */
  char  ***Rkmode   = shmx->Rkmode;   /* pointer to the Rkmode matrix */

  float  **Jl_pp    = emit_mx->Jl_pp; /* pointer to the prefilled posterior values for left  emitters in Joint mode */
  float  **Ll_pp    = emit_mx->Ll_pp; /* pointer to the prefilled posterior values for left  emitters in Left  mode */
  float  **Jr_pp    = emit_mx->Jr_pp; /* pointer to the prefilled posterior values for right emitters in Joint mode */
  float  **Rr_pp    = emit_mx->Rr_pp; /* pointer to the prefilled posterior values for right emitters in Right mode */

  /* Determine which matrices we need to fill in, based on <preset_mode> */
  if (preset_mode != TRMODE_J && preset_mode != TRMODE_L && preset_mode != TRMODE_R && preset_mode != TRMODE_T) ESL_FAIL(eslEINVAL, errbuf, "cm_TrCYKOutsideAlign(): preset_mode is not J, L, R, or T");
  if((status = cm_TrFillFromMode(preset_mode, &fill_L, &fill_R, &fill_T)) != eslOK) ESL_FAIL(status, errbuf, "cm_TrOptAccAlign(), bogus mode: %d", preset_mode);

  /* Determine the truncation penalty index, from the pass_idx */
  if((pty_idx = cm_tr_penalties_IdxForPass(pass_idx)) == -1) ESL_FAIL(eslEINCOMPAT, errbuf, "cm_TrOptAccAlign(), unexpected pass idx: %d", pass_idx);

  /* we need an emitmap in this function */
  if(cm->emap == NULL) ESL_FAIL(eslEINVAL, errbuf, "cm_TrOptAccAlign(), emit map is NULL");

  /* Allocations and initializations  */
  /* grow the matrices based on the current sequence and bands */
  if((status = cm_tr_mx_GrowTo       (cm, mx,   errbuf, L, size_limit)) != eslOK) return status;
  if((status = cm_tr_shadow_mx_GrowTo(cm, shmx, errbuf, L, size_limit)) != eslOK) return status;

  /* initialize all cells of the matrix to IMPOSSIBLE */
  if(  mx->Jncells_valid   > 0)           esl_vec_FSet(mx->Jdp_mem, mx->Jncells_valid, IMPOSSIBLE);
  if(  mx->Lncells_valid   > 0 && fill_L) esl_vec_FSet(mx->Ldp_mem, mx->Lncells_valid, IMPOSSIBLE);
  if(  mx->Rncells_valid   > 0 && fill_R) esl_vec_FSet(mx->Rdp_mem, mx->Rncells_valid, IMPOSSIBLE);
  if(  mx->Tncells_valid   > 0 && fill_T) esl_vec_FSet(mx->Tdp_mem, mx->Tncells_valid, IMPOSSIBLE); 
  if(shmx->Jy_ncells_valid > 0)           for(c = 0; c < shmx->Jy_ncells_valid; c++) shmx->Jyshadow_mem[c] = USED_EL;
  if(shmx->Ly_ncells_valid > 0 && fill_L) for(c = 0; c < shmx->Ly_ncells_valid; c++) shmx->Lyshadow_mem[c] = USED_EL;
  if(shmx->Ry_ncells_valid > 0 && fill_R) for(c = 0; c < shmx->Ry_ncells_valid; c++) shmx->Ryshadow_mem[c] = USED_EL;
  /* for B states, shadow matrix holds k, length of right fragment, this will almost certainly be overwritten */
  if(shmx->Jk_ncells_valid > 0)           esl_vec_ISet(shmx->Jkshadow_mem, shmx->Jk_ncells_valid, 0);
  if(shmx->Lk_ncells_valid > 0 && fill_L) esl_vec_ISet(shmx->Lkshadow_mem, shmx->Lk_ncells_valid, 0);
  if(shmx->Rk_ncells_valid > 0 && fill_R) esl_vec_ISet(shmx->Rkshadow_mem, shmx->Rk_ncells_valid, 0);
  if(shmx->Tk_ncells_valid > 0 && fill_T) esl_vec_ISet(shmx->Tkshadow_mem, shmx->Tk_ncells_valid, 0);
  if(shmx->Lk_ncells_valid > 0 && fill_L) for(c = 0; c < shmx->Lk_ncells_valid; c++) shmx->Lkmode_mem[c] = TRMODE_J;
  if(shmx->Rk_ncells_valid > 0 && fill_R) for(c = 0; c < shmx->Rk_ncells_valid; c++) shmx->Rkmode_mem[c] = TRMODE_J;

  /* a special optimal accuracy specific step, initialize Jyshadow intelligently for d == 0 
   * (necessary b/c zero length parsetees have 0 emits and so always score IMPOSSIBLE)
   */
  if((status = cm_InitializeOptAccShadowDZero(cm, errbuf, Jyshadow, L)) != eslOK) return status;

  /* start with the EL state */
  have_el = (cm->flags & CMH_LOCAL_END) ? TRUE : FALSE;
  if(have_el) { 
    for (j = 0; j <= L; j++) {
      if(Jl_pp[cm->M] != NULL)           Jalpha[cm->M][j][0] = Jl_pp[cm->M][0];
      if(Ll_pp[cm->M] != NULL && fill_L) Lalpha[cm->M][j][0] = Ll_pp[cm->M][0];
      if(Rr_pp[cm->M] != NULL && fill_R) Ralpha[cm->M][j][0] = Rr_pp[cm->M][0];
      if(Jl_pp[cm->M] != NULL) { 
	i = j; 
	for (d = 1; d <= j; d++) Jalpha[cm->M][j][d] = FLogsum(Jalpha[cm->M][j][d-1], Jl_pp[cm->M][i--]);
      }
      if(Ll_pp[cm->M] != NULL && fill_L) { 
	i = j; 
	for (d = 1; d <= j; d++) Lalpha[cm->M][j][d] = FLogsum(Lalpha[cm->M][j][d-1], Ll_pp[cm->M][i--]);
      }
      if(Rr_pp[cm->M] != NULL && fill_R) { 
	i = j; 
	for (d = 1; d <= j; d++) Ralpha[cm->M][j][d] = FLogsum(Ralpha[cm->M][j][d-1], Rr_pp[cm->M][i--]);
      }
    }
  }

  /* Main recursion */
  for (v = cm->M-1; v > 0; v--) { /* almost done to ROOT_S, we handle that differently */
    sd     = StateDelta(cm->sttype[v]);
    sdl    = StateLeftDelta(cm->sttype[v]);
    sdr    = StateRightDelta(cm->sttype[v]);
    nins_v = NumReachableInserts(cm->stid[v]);

    /* re-initialize if we can do a local end from v */
    if(have_el && NOT_IMPOSSIBLE(cm->endsc[v])) {
      for (j = 0; j <= L; j++) {
	/* copy values from saved EL deck */
	for (d = sd;  d <= j; d++) Jalpha[v][j][d] = Jalpha[cm->M][j-sdr][d-sd];
	for (d = sdl; d <= j; d++) Lalpha[v][j][d] = Lalpha[cm->M][j][d-sdl];
	for (d = sdr; d <= j; d++) Ralpha[v][j][d] = Ralpha[cm->M][j-sdr][d-sdr];
      }
    }
    /* note there's no E state update here, those cells all remain IMPOSSIBLE */

    if(cm->sttype[v] == IL_st || cm->sttype[v] == ML_st) { 
      /* update alpha[v][j][d] cells, for IL states, loop nesting order is:
       * for j { for d { for y { } } } because they can self transit, and a 
       * alpha[v][j][d] cell must be complete (that is we must have looked at all children y) 
       * before can start calc'ing for alpha[v][j][d+1] 
       * We do ML states as well as IL states b/c they follow the same rules, 
       * and we're not worried about efficiency here.
       */
      
      /* In TrCYK: we need to treat R differently from and J and L
       * here, by doing separate 'for (yoffset...' loops for J and R
       * because we have to fully calculate Jalpha[v][j][d]) before we
       * can start to calculate Ralpha[v][j][d].
       */

      if(! StateIsDetached(cm, v)) { /* if we're detached (unreachable), leave all {J,L,R}alpha values as they were initialized, as IMPOSSIBLE */
	Ryoffset0 = cm->sttype[v] == IL_st ? 1 : 0; /* don't allow IL self transits in R mode */
	for (j = sdr; j <= L; j++) {
	  i = j-sd+1;
	  j_sdr = j - sdr;
	  for (d = sd; d <= j; d++, i--) {
	    d_sd = d - sd;
	    for (yctr = 0; yctr < cm->cnum[v]; yctr++) {
	      yoffset = (yctr + nins_v) % cm->cnum[v]; /* special y ordering for TrOptAcc, consider consensus state first, not inserts */
	      y = cm->cfirst[v] + yoffset;
	      if ((sc = Jalpha[y][j_sdr][d_sd]) > Jalpha[v][j][d]) {
		Jalpha[v][j][d]   = sc; 
		Jyshadow[v][j][d] = yoffset + TRMODE_J_OFFSET;
	      }
	      if (fill_L && ((sc = Lalpha[y][j_sdr][d_sd]) > Lalpha[v][j][d])) { 
		Lalpha[v][j][d]   = sc; 
		Lyshadow[v][j][d] = yoffset + TRMODE_L_OFFSET;
	      }
	    }
	    Jalpha[v][j][d]  = FLogsum(Jalpha[v][j][d], Jl_pp[v][i]);
	    Jalpha[v][j][d]  = ESL_MAX(Jalpha[v][j][d], IMPOSSIBLE);
	    /* special case if local ends are off: explicitly disallow transitions to EL that require EL emissions
	     * (we do allow an 'illegal' transition to EL in OptAcc but only if no EL emissions are req'd)
	     */
	    if((! have_el) && Jyshadow[v][j][d] == USED_EL && d > sd) { 
	      Jalpha[v][j][d] = IMPOSSIBLE; 
	    }

	    if(fill_L) { 
	      if(d >= 2) { 
		Lalpha[v][j][d]  = FLogsum(Lalpha[v][j][d], Ll_pp[v][i]);
		/* special case if local ends are off: explicitly disallow transitions to EL that require EL emissions *
		 * (we do allow an 'illegal' transition to EL in OptAcc but only if no EL emissions are req'd)
		 */
		if((! have_el) && Lyshadow[v][j][d] == USED_EL) { 
		  Lalpha[v][j][d] = IMPOSSIBLE; 
		}
	      }
	      else { 
		Lalpha[v][j][d]   = Ll_pp[v][i]; /* actually I think this will give the same value as d >= 2 case above */
		Lyshadow[v][j][d] = USED_TRUNC_END;
	      }
	      Lalpha[v][j][d]  = ESL_MAX(Lalpha[v][j][d], IMPOSSIBLE);
	    }

	    /* handle R separately */
	    if(fill_R) { 
	      /* note we use 'd', not 'd_sd' (which we used in the corresponding loop for J,L above) */
	      for (yctr = Ryoffset0; yctr < cm->cnum[v]; yctr++) { /* using Ryoffset0 instead of 0 disallows IL self transits in R mode */
		yoffset = (yctr + nins_v - Ryoffset0) % cm->cnum[v]; /* special y ordering for TrOptAcc, consider consensus state first, not inserts */
		y = cm->cfirst[v] + yoffset;
		if ((sc = Jalpha[y][j_sdr][d]) > Ralpha[v][j][d]) { 
		  Ralpha[v][j][d] = sc; 
		  Ryshadow[v][j][d]= yoffset + TRMODE_J_OFFSET;
		}
		if ((sc = Ralpha[y][j_sdr][d]) > Ralpha[v][j][d]) { 
		  Ralpha[v][j][d] = sc;
		  Ryshadow[v][j][d] = yoffset + TRMODE_R_OFFSET;
		}
	      }
	      /* no residue was emitted if we're in R mode */
	      Ralpha[v][j][d] = ESL_MAX(Ralpha[v][j][d], IMPOSSIBLE);
	    }
	  }
	}
      } /* end of if(! StateIsDetached(cm,v )) */
    }
    else if(cm->sttype[v] == IR_st || cm->sttype[v] == MR_st) { 
      /* update alpha[v][j][d] cells, for IR states, loop nesting order is:
       * for j { for d { for y { } } } because they can self transit, and a 
       * alpha[v][j][d] cell must be complete (that is we must have looked at all children y) 
       * before can start calc'ing for alpha[v][j][d+1].
       * We do MR states as well as IR states b/c they follow the same rules, 
       * and we're not worried about efficiency here.
       */

      /* In TrCYK: we need to treat L differently from and J and R
       * here, by doing separate 'for (yoffset...' loops for J and R
       * because we have to fully calculate Jalpha[v][j][d]) before we
       * can start to calculate Lalpha[v][j][d].
       */

      if(! StateIsDetached(cm, v)) { /* if we're detached (unreachable), leave all {J,L,R}alpha values as they were initialized, as IMPOSSIBLE */
	Lyoffset0 = cm->sttype[v] == IR_st ? 1 : 0; /* don't allow IR self transits in L mode */
	for (j = sdr; j <= L; j++) {
	  j_sdr = j - sdr;
	  for (d = sd; d <= j; d++) {
	    d_sd = d - sd;
	    for (yctr = 0; yctr < cm->cnum[v]; yctr++) {
	      yoffset = (yctr + nins_v) % cm->cnum[v]; /* special y ordering for TrOptAcc, consider consensus state first, not inserts */
	      y = cm->cfirst[v] + yoffset;
	      if ((sc = Jalpha[y][j_sdr][d_sd]) > Jalpha[v][j][d]) {
		Jalpha[v][j][d]   = sc; 
		Jyshadow[v][j][d] = yoffset + TRMODE_J_OFFSET;
	      }
	      if (fill_R && ((sc = Ralpha[y][j_sdr][d_sd]) > Ralpha[v][j][d])) { 
		Ralpha[v][j][d]   = sc; 
		Ryshadow[v][j][d] = yoffset + TRMODE_R_OFFSET;
	      }
	    }
	    Jalpha[v][j][d]  = FLogsum(Jalpha[v][j][d], Jr_pp[v][j]);
	    Jalpha[v][j][d]  = ESL_MAX(Jalpha[v][j][d], IMPOSSIBLE);
	    /* special case if local ends are off: explicitly disallow transitions to EL that require EL emissions 
	     * (we do allow an 'illegal' transition to EL in OptAcc but only if no EL emissions are req'd)
	     */
	    if((! have_el) && Jyshadow[v][j][d] == USED_EL && d > sd) { 
	      Jalpha[v][j][d] = IMPOSSIBLE; 
	    }

	    if(fill_R) { 
	      if(d >= 2) { 
		Ralpha[v][j][d]  = FLogsum(Ralpha[v][j][d], Rr_pp[v][j]);
		/* special case if local ends are off: explicitly disallow transitions to EL that require EL emissions 
		* (we do allow an 'illegal' transition to EL in OptAcc but only if no EL emissions are req'd)
		*/
		if((! have_el) && Ryshadow[v][j][d] == USED_EL) { 
		  Ralpha[v][j][d] = IMPOSSIBLE; 
		}
	      }
	      else { 
		Ralpha[v][j][d]   = Rr_pp[v][j]; /* actually I think this will give the same value as d >= 2 case above */
		Ryshadow[v][j][d] = USED_TRUNC_END;
	      }
	      Ralpha[v][j][d]  = ESL_MAX(Ralpha[v][j][d], IMPOSSIBLE);
	    }

	    /* handle L separately */
	    if(fill_L) { 
	      /* note we use 'j' and 'd', not 'j_sdr' and 'd_sd' (which we used in the corresponding loop for J,R above) */
	      for (yctr = Lyoffset0; yctr < cm->cnum[v]; yctr++) { /* using Lyoffset0, instead of 0 disallows IR self transits in L mode */
		yoffset = (yctr + nins_v - Lyoffset0) % cm->cnum[v]; /* special y ordering for TrOptAcc, consider consensus state first, not inserts */
		y = cm->cfirst[v] + yoffset;
		if ((sc = Jalpha[y][j][d]) > Lalpha[v][j][d]) { 
		  Lalpha[v][j][d] = sc;
		  Lyshadow[v][j][d] = yoffset + TRMODE_J_OFFSET;
		}
		if ((sc = Lalpha[y][j][d]) > Lalpha[v][j][d]) { 
		  Lalpha[v][j][d] = sc;
		  Lyshadow[v][j][d] = yoffset + TRMODE_L_OFFSET;
		}
	      }
	      /* no residue was emitted if we're in R mode */
	      Lalpha[v][j][d] = ESL_MAX(Lalpha[v][j][d], IMPOSSIBLE);
	    }
	  }
	}
      } /* end of if(! StateIsDetached(cm, v)) */
    }
    else if(cm->sttype[v] == MP_st) { 
      /* MP states cannot self transit, this means that all cells in
       * alpha[v] are independent of each other, only depending on
       * alpha[y] for previously calc'ed y.  We can do the for loops
       * in any nesting order, this implementation does what I think
       * is most efficient: for y { for j { for d { } } }
       */
      for (yctr = 0; yctr < cm->cnum[v]; yctr++) {
	yoffset = (yctr + nins_v) % cm->cnum[v]; /* special y ordering for TrOptAcc, consider consensus state first, not inserts */
	y = cm->cfirst[v] + yoffset;

	for (j = sdr; j <= L; j++) {
	  j_sdr = j - sdr;
	  for (d = sd; d <= j; d++) { /* sd == 2 for MP state */
	    d_sd = d-sd;
	    if((sc = Jalpha[y][j_sdr][d_sd]) > Jalpha[v][j][d]) {
	      Jalpha[v][j][d]   = sc;
	      Jyshadow[v][j][d] = yoffset + TRMODE_J_OFFSET;
	    }
	  }
	  if(fill_L) { 
	    /* note we use 'j' and 'd_sdl' not 'j_sdr' for 'd_sd' for L, plus minimum d is sdl (1) */
	    for (d = sdl; d <= j; d++) { /* sdl == 1 for MP state */
	      d_sdl = d-sdl;
	      if((sc = Jalpha[y][j][d_sdl]) > Lalpha[v][j][d]) {
		Lalpha[v][j][d]   = sc;
		Lyshadow[v][j][d] = yoffset + TRMODE_J_OFFSET;
	      }
	      if((sc = Lalpha[y][j][d_sdl]) > Lalpha[v][j][d]) { 
		Lalpha[v][j][d]   = sc;
		Lyshadow[v][j][d] = yoffset + TRMODE_L_OFFSET;
	      }
	    }
	  }
	  if(fill_R) { 
	    /* note we use 'd_sdr' not 'd_sd' for R, plus minimum d is sdr (1) */
	    for (d = sdr; d <= j; d++) { /* sdr == 1 for MP state */
	      d_sdr = d - sdr;
	      if((sc = Jalpha[y][j_sdr][d_sdr]) > Ralpha[v][j][d]) {
		Ralpha[v][j][d]   = sc;
		Ryshadow[v][j][d] = yoffset + TRMODE_J_OFFSET;
	      }
	      if((sc = Ralpha[y][j_sdr][d_sdr]) > Ralpha[v][j][d]) { 
		Ralpha[v][j][d]   = sc;
		Ryshadow[v][j][d] = yoffset + TRMODE_R_OFFSET;
	      }
	    }
	  }
	}
      }
      /* add in emission score */
      for (j = 0; j <= L; j++) {
	/* The d==1 case is peeled out of the 'for (d = 2; d <= j; d++)' loops
	 * below, so nothing here enforces d <= j: at j==0 row j has only d==0,
	 * and [v][0][1] is the first cell of row j==1. Same guard as the
	 * matching #52 fix in cm_TrInsideAlign()/cm_TrCYKInsideAlign(). */
	if(j > 0) {
	  Jalpha[v][j][1] = IMPOSSIBLE;
	  if(fill_L) { 
	    i = j-1+1;
	    Lalpha[v][j][1]   = Ll_pp[v][i];
	    Lyshadow[v][j][1] = USED_TRUNC_END;
	  }
	  if(fill_R) { 
	    Ralpha[v][j][1]   = Rr_pp[v][j];
	    Ryshadow[v][j][1] = USED_TRUNC_END;
	  }
	}
	i = j-2+1;
	for (d = 2; d <= j; d++, i--) { 
	  Jalpha[v][j][d] = FLogsum(Jalpha[v][j][d], FLogsum(Jl_pp[v][i], Jr_pp[v][j]));
	}
	if(fill_L) { 
	  i = j-2+1;
	  for (d = 2; d <= j; d++, i--) { 
	    Lalpha[v][j][d] = FLogsum(Lalpha[v][j][d], Ll_pp[v][i]);
	  }
	}
	if(fill_R) { 
	  for (d = 2; d <= j; d++) { 
	    Ralpha[v][j][d] = FLogsum(Ralpha[v][j][d], Rr_pp[v][j]);
	  }
	}
      }
      /* ensure all cells are >= IMPOSSIBLE */
      for (j = 0; j <= L; j++) {
	for (d = 1; d <= j; d++) Jalpha[v][j][d] = ESL_MAX(Jalpha[v][j][d], IMPOSSIBLE);
	if(fill_L) for (d = 1; d <= j; d++) Lalpha[v][j][d] = ESL_MAX(Lalpha[v][j][d], IMPOSSIBLE);
	if(fill_R) for (d = 1; d <= j; d++) Ralpha[v][j][d] = ESL_MAX(Ralpha[v][j][d], IMPOSSIBLE);
      }
      /* special case if local ends are off: explicitly disallow transitions to EL that require EL emissions 
       * (we do allow an 'illegal' transition to EL in OptAcc but only if no EL emissions are req'd)
       */
      if(! have_el) { 
	for (j = 0; j <= L; j++) {
	  for (d = sd+1; d <= j; d++) {
	    if(Jyshadow[v][j][d] == USED_EL) Jalpha[v][j][d] = IMPOSSIBLE;
	  }
	  if(fill_L) { 
	    for (d = sdl+1; d <= j; d++) { 
	      if(Lyshadow[v][j][d] == USED_EL) Lalpha[v][j][d] = IMPOSSIBLE;
	    }
	  }
	  if(fill_R) { 
	    for (d = sdr+1; d <= j; d++) { 
	      if(Ryshadow[v][j][d] == USED_EL) Ralpha[v][j][d] = IMPOSSIBLE;
	    }
	  }
	}
      }
    }
    else if(cm->sttype[v] != B_st) { /* entered if state v is D or S */
      /* D, S states cannot self transit, this means that all cells in
       * alpha[v] are independent of each other, only depending on
       * alpha[y] for previously calc'ed y.  We can do the for loops
       * in any nesting order, this implementation does what I think
       * is most efficient: for y { for j { for d { } } }
       */
      for (yctr = 0; yctr < cm->cnum[v]; yctr++) {
	yoffset = (yctr + nins_v) % cm->cnum[v]; /* special y ordering for TrOptAcc, consider consensus state first, not inserts */
	y = cm->cfirst[v] + yoffset;
	
	for (j = sdr; j <= L; j++) {
	  j_sdr = j - sdr;
	  
	  for (d = sd; d <= j; d++) {
	    d_sd = d-sd;
	    if((sc = Jalpha[y][j_sdr][d_sd]) > Jalpha[v][j][d]) {
	      Jalpha[v][j][d]   = sc;
	      Jyshadow[v][j][d] = yoffset + TRMODE_J_OFFSET;
	    }
	  }
	  if(fill_L) {
	    for (d = sd; d <= j; d++) { 
	      d_sd = d-sd;
	      if((sc = Lalpha[y][j_sdr][d_sd]) > Lalpha[v][j][d]) { 
		Lalpha[v][j][d]   = sc;
		Lyshadow[v][j][d] = yoffset + TRMODE_L_OFFSET;
	      }
	    }
	  }
	  if(fill_R) {
	    for (d = sd; d <= j; d++) { 
	      d_sd = d-sd;
	      if((sc = Ralpha[y][j_sdr][d_sd]) > Ralpha[v][j][d]) { 
		Ralpha[v][j][d]   = sc;
		Ryshadow[v][j][d] = yoffset + TRMODE_R_OFFSET;
	      }
	    }
	  }
	  /* an easy to overlook case: if d == 0, ensure L and R values are IMPOSSIBLE */
	  if(fill_L) Lalpha[v][j][0] = IMPOSSIBLE;
	  if(fill_R) Ralpha[v][j][0] = IMPOSSIBLE;
	  /* And another special case for BEGL_S and BEGR_S states,
	   * reset shadow matrix values for d == 0 (which were
	   * initialized to USED_EL above), even though the score of
	   * these cells is impossible we may use them as a
	   * zero-length left or right half of a BIF_B subtree during
	   * construction of the parsetree.
	   */
	  if(cm->sttype[v] == S_st) { 
	    if(fill_L) Lyshadow[v][j][0] = USED_TRUNC_END; 
	    if(fill_R) Ryshadow[v][j][0] = USED_TRUNC_END; 
	  }
	}
      }
      /* no emission score to add */
    }
    else { /* B_st */
      assert(cm->sttype[v] == B_st);
      y = cm->cfirst[v]; /* left  subtree */
      z = cm->cnum[v];   /* right subtree */

      for (j = 0; j <= L; j++) {
	for (d = 0; d <= j; d++) {
	  for (k = 0; k <= d; k++) {
	    if((NOT_IMPOSSIBLE(Jalpha[y][j-k][d-k]) || d == k) && /* left  subtree is not IMPOSSIBLE or IMPOSSIBLE w/length 0 (latter is ok b/c only emits contribute to score) */
	       (NOT_IMPOSSIBLE(Jalpha[z][j][k])     || k == 0) && /* right subtree is not IMPOSSIBLE or IMPOSSIBLE w/length 0 (latter is ok b/c only emits contribute to score) */
	       ((sc = FLogsum(Jalpha[y][j-k][d-k], Jalpha[z][j][k])) > Jalpha[v][j][d])) { 
	      Jalpha[v][j][d]   = sc;
	      Jkshadow[v][j][d] = k;
	    }
	  }
	  if(fill_L) { 
	    for (k = 0; k <= d; k++) {
	      if((NOT_IMPOSSIBLE(Jalpha[y][j-k][d-k]) || d == k) && /* left  subtree is not IMPOSSIBLE or IMPOSSIBLE w/length 0 (latter is ok b/c only emits contribute to score) */
		 (NOT_IMPOSSIBLE(Lalpha[z][j][k])     || k == 0) && /* right subtree is not IMPOSSIBLE or IMPOSSIBLE w/length 0 (latter is ok b/c only emits contribute to score) */
		 ((sc = FLogsum(Jalpha[y][j-k][d-k], Jalpha[z][j][k])) > Jalpha[v][j][d])) { 
		Lalpha[v][j][d]   = sc;
		Lkshadow[v][j][d] = k;
		Lkmode[v][j][d]   = TRMODE_J;
	      }
	    }
	  }
	  if(fill_R) { 
	    for (k = 0; k <= d; k++) {
	      if((NOT_IMPOSSIBLE(Ralpha[y][j-k][d-k]) || d == k) && /* left  subtree is not IMPOSSIBLE or IMPOSSIBLE w/length 0 (latter is ok b/c only emits contribute to score) */
		 (NOT_IMPOSSIBLE(Jalpha[z][j][k])     || k == 0) && /* right subtree is not IMPOSSIBLE or IMPOSSIBLE w/length 0 (latter is ok b/c only emits contribute to score) */
		 ((sc = FLogsum(Ralpha[y][j-k][d-k], Jalpha[z][j][k])) > Ralpha[v][j][d])) { 
		Ralpha[v][j][d]   = sc;
		Rkshadow[v][j][d] = k;
		Rkmode[v][j][d]   = TRMODE_J;
	      }
	    }
	  }
	  if(fill_T) { 
	    for (k = 1; k < d; k++) { /* special boundary case for T matrix */
	      if((NOT_IMPOSSIBLE(Ralpha[y][j-k][d-k])) && /* left  subtree is not IMPOSSIBLE (no check for 'd==k' b/c of special T mx boundary case (see for loop above)) */
		 (NOT_IMPOSSIBLE(Lalpha[z][j][k]))     && /* right subtree is not IMPOSSIBLE (no check for 'k==0' b/c of special T mx boundary case (see for loop above)) */
		 ((sc = FLogsum(Ralpha[y][j-k][d-k], Lalpha[z][j][k])) > Talpha[v][j][d])) { 
		Talpha[v][j][d]   = sc;
		Tkshadow[v][j][d] = k;
	      }
	    }
	  }
	  /* two additional special cases in trCYK (these are not in standard CYK) */
	  /* special case 1: k == 0 (full sequence aligns to BEGL_S left child */
	  if(fill_L) { 
	    if((sc = Jalpha[y][j][d]) > Lalpha[v][j][d]) { 
	      Lalpha[v][j][d]   = sc;
	      Lkshadow[v][j][d] = 0; /* k == 0 for this case, full sequence is on left */
	      Lkmode[v][j][d]   = TRMODE_J;
	    }
	    if((sc = Lalpha[y][j][d]) > Lalpha[v][j][d]) { 
	      Lalpha[v][j][d]   = sc;
	      Lkshadow[v][j][d] = 0; /* k == 0 for this case, full sequence is on left */
	      Lkmode[v][j][d]   = TRMODE_L;
	    }
	  }
	  /* special case 2: k == d (full sequence aligns to BEGR_S right child */
	  if(fill_R) { 
	    if((sc = Jalpha[z][j][d]) > Ralpha[v][j][d]) { 
	      Ralpha[v][j][d]   = sc;
	      Rkshadow[v][j][d] = d; /* k == d in this case, full sequence is on right */
	      Rkmode[v][j][d]   = TRMODE_J;
	    }
	    if((sc = Ralpha[z][j][d]) > Ralpha[v][j][d]) { 
	      Ralpha[v][j][d]   = sc;
	      Rkshadow[v][j][d] = d; /* k == d in this case, full sequence is on right */
	      Rkmode[v][j][d]   = TRMODE_R;
	    }
	  }
	}
      }
    }/* end of B_st recursion */

    /* Now handle from ROOT_S, state 0. So far we haven't touched
     * the {J,L,R,T}alpha[0] decks at all since initialization and here 
     * we'll only update at most 1 cell in each, the one pertaining
     * to a full alignment [0][L][L]. 
     * 
     * In truncated alignment the only way out of ROOT_S in local or
     * global mode is via a 'truncated begin' with a score (penalty)
     * from cm->trp into any emitting state. The penalty was
     * calculated in cm_tr_penalties_Create() and differs depending on
     * whether we are in local or global mode and the value of
     * 'pty_idx' which was passed in.
     *
     * Since we're in OptAcc alignment we don't assess the
     * penalty but we still need to know if it's non-IMPOSSIBLE,
     * to know which states we're allowed to do a truncated
     * begin into.
     */
    trpenalty = (have_el) ? cm->trp->l_ptyAA[pty_idx][v] : cm->trp->g_ptyAA[pty_idx][v];
    if(NOT_IMPOSSIBLE(trpenalty)) { 
      if(preset_mode == TRMODE_J) { 
	if(Jalpha[v][L][L] > Jalpha[0][L][L]) { 
	  Jalpha[0][L][L] = Jalpha[v][L][L];
	  b = v;
	}
      }
      else if(preset_mode == TRMODE_L) { 
	if(Lalpha[v][L][L] > Lalpha[0][L][L]) { 
	  Lalpha[0][L][L] = Lalpha[v][L][L];
	  b = v;
	}
      }
      else if(preset_mode == TRMODE_R) { 
	if(Ralpha[v][L][L] > Ralpha[0][L][L]) { 
	  Ralpha[0][L][L] = Ralpha[v][L][L];
	  b = v;
	}
      }
      else if(preset_mode == TRMODE_T) { 
	if(cm->sttype[v] == B_st) { 
	  if(Talpha[v][L][L] > Talpha[0][L][L]) { 
	    Talpha[0][L][L] = Talpha[v][L][L];
	    b = v;
	  }
	}	    
      }
    }
  } /* end loop for (v = cm->M-1; v > 0; v--) */

  /* all valid alignments must use a truncated begin */
  Jyshadow[0][L][L] = USED_TRUNC_BEGIN;
  if(fill_L) Lyshadow[0][L][L] = USED_TRUNC_BEGIN;
  if(fill_R) Ryshadow[0][L][L] = USED_TRUNC_BEGIN;
  /* Tyshadow[0] doesn't exist, caller must know how to deal */

  if (preset_mode == TRMODE_J) sc = Jalpha[0][L][L]; 
  if (preset_mode == TRMODE_L) sc = Lalpha[0][L][L]; 
  if (preset_mode == TRMODE_R) sc = Ralpha[0][L][L]; 
  if (preset_mode == TRMODE_T) sc = Talpha[0][L][L]; 

  /* convert pp, a log probability, into the average posterior probability of all L aligned residues */
  pp = sreEXP2(sc) / (float) L;

#if eslDEBUGLEVEL >= 2
  /* Uncomment to dump matrix to file. Careful...this could be very large. */
  /* FILE *fp1; fp1 = fopen("tmp.tru_oamx", "w");   cm_tr_mx_Dump(fp1, mx, preset_mode, TRUE); fclose(fp1); */
  /* FILE *fp2; fp2 = fopen("tmp.tru_oashmx", "w"); cm_tr_shadow_mx_Dump(fp2, cm, shmx, preset_mode, TRUE); fclose(fp2); */
#endif

  if(ret_b  != NULL) *ret_b  = b;    
  if(ret_pp != NULL) *ret_pp = pp;

  ESL_DPRINTF1(("#DEBUG: cm_TrOptAccAlign() return pp: %f\n", pp));
  return eslOK;
}


/* Function: cm_TrOptAccAlignHB()
 * Date:     EPN, Tue Oct 11 10:05:24 2011
 *
 * Purpose: Run the truncated version of the Holmes/Durbin optimal
 *           accuracy algorithm on a full target sequence 1..L, given
 *           a pre-filled posterior matrix. Uses float log odds
 *           scores. HMM banded version. cm_OptAccAlign() is the
 *           non-banded version. See that function's 'Purpose' for
 *           more information. The only difference is that we use
 *           HMM bands from cm->cp9b here. All cells outside the 
 *           bands don't exist in memory, so we have to be careful
 *           with offset issues.
 *
 * Args:     cm          - the model
 *           errbuf      - char buffer for reporting errors
 *           dsq         - the digitaized sequence [1..L]   
 *           L           - length of the dsq
 *           size_limit  - max number of Mb for DP matrix, if matrix is bigger return eslERANGE 
 *           preset_mode - the pre-determined alignment mode, can't be TRMODE_UNKNOWN
 *           pass_idx    - pipeline pass index, indicates what truncation penalty to use
 *           mx          - the DP matrix to fill in
 *           shmx        - the shadow matrix to fill in
 *           emit_mx     - pre-filled emit matrix
 *           ret_b       - optimal entry point (state) for the alignment
 *           ret_pp      - RETURN: average posterior probability of aligned residues
 *                         in the optimally accurate parsetree
 *
 * Returns: <eslOK>     on success.
 * Throws:  <eslERANGE> if required CM_TR_HB_MX size exceeds <size_limit>
 *          If !eslOK: alignment has been aborted, ret_* variables are not valid
 */
int
cm_TrOptAccAlignHB(CM_t *cm, char *errbuf, ESL_DSQ *dsq, int L, float size_limit, char preset_mode, int pass_idx, 
		   CM_TR_HB_MX *mx, CM_TR_HB_SHADOW_MX *shmx, CM_TR_HB_EMIT_MX *emit_mx, int *ret_b, float *ret_pp)
{
  int      status;          /* easel status code */
  int     *eldmax = NULL;   /* [0..L] sparse-EL upper d bound per EL row, see tr_hb_el_compute_dmax() */
  int      v,y,z;	    /* indices for states  */
  int      j,d,i,k;	    /* indices in sequence dimensions */
  float    sc;		    /* temporary log odds score */
  float    pp;		    /* average posterior probability of all emitted residues */
  int      yoffset;	    /* y=base+offset -- counter in child states that v can transit to */
  int      sd;              /* StateDelta(cm->sttype[v]) */
  int      sdl;             /* StateLeftDelta(cm->sttype[v] */
  int      sdr;             /* StateRightDelta(cm->sttype[v] */
  int      j_sdr;           /* j - sdr */
  int      have_el;         /* TRUE if local ends are on in the CM, otherwise FALSE */
  int64_t  c;               /* 64-bit int counter */

  /* indices used for handling band-offset issues, and in the depths of the DP recursion */
  int      ip_v;               /* offset i index for state v */
  int      jp_v, jp_y, jp_z;   /* offset j index for states v, y, z */
  int      jp_y_sdr;           /* jp_y - sdr */
  int      jn, jx;             /* current minimum/maximum j allowed */
  int      jpn, jpx;           /* minimum/maximum jp_v */
  int      dp_y_sd;            /* dp_y - sd */
  int      dp_y_sdl;           /* dp_y - sdl */
  int      dp_y_sdr;           /* dp_y - sdr */
  int      dp_v, dp_y, dp_z;   /* d index for state v,y,z in HMM banded matrix */
  int      dn, dx;             /* current minimum/maximum d allowed */
  int      dpn, dpx;           /* minimum/maximum dp_v */
  int      kp_z;               /* k (in the d dim) index for state z in alpha w/mem eff bands */
  int      kn, kx;             /* current minimum/maximum k value */
  int     *yvalidA = NULL;     /* [0..MAXCONNECT-1] TRUE if v->yoffset is legal transition (within bands) */
  int      yvalid_idx;         /* for keeping track of which children are valid */
  int      yvalid_ct;          /* for keeping track of which children are valid */
  int      Lp;                 /* L index also changes depending on state */
  int      jp_0;               /* L offset in ROOT_S's (v==0) j band */
  int      Lp_0;               /* L offset in ROOT_S's (v==0) d band */
  int     *vhdnA = NULL;       /* [0..jmax[v]-jmin[v]] d band limits of v in the non-insert block (brief 26_0821-234) */
  int     *vhdxA = NULL;
  int      vhdn, vhdx;         /* d band limits for state v at the current j (IL/IR blocks) */
  int      yhdnA[MAXCONNECT];  /* [0..yvalid_ct-1] d band limits for valid child yvalidA[] at the current j (IL/IR blocks) */
  int      yhdxA[MAXCONNECT];  /* (brief 26_0821-234: looked up once per j, not once per (d, y)) */
  int      yself_idx;          /* index of v itself in yvalidA[], -1 if none (IL block) */
  int      have_after;         /* TRUE if some valid child of IL v is visited after v itself */
  int      is_after;           /* TRUE if the current child y is visited after v itself */
  float   *JilscA = NULL;      /* [0..L] scratch rows: max over the children of IL v visited after v itself, */
  float   *LilscA = NULL;      /* for the J and L decks at the current j (brief 26_0821-240) */
  char    *JilshA = NULL;      /* [0..L] shadow codes for JilscA, LilscA */
  char    *LilshA = NULL;

  /* other variables used in truncated version, but not standard version (not in cm_OptAccAlign()) */
  int   b = 0;		    /* best truncated entry state */
  int   fill_L, fill_R, fill_T; /* must we fill in the L, R, and T matrices? */
  int   pty_idx;            /* index for truncation penalty, determined by pass_idx */
  float trpenalty;          /* truncation penalty, differs based on pty_idx and if we're local or global */
  int   nins_v;             /* number of insert states reachable from current state */
  int   yctr;               /* used for special for(y) loops in TrOptAcc (see code) */

  /* variables related to truncated alignment (not in cm_OptAccAlignHB() */
  int      do_J_v, do_J_y, do_J_z; /* must we fill J matrix deck for state v, y, z? */
  int      do_L_v, do_L_y, do_L_z; /* must we fill L matrix deck for state v, y, z? */
  int      do_R_v, do_R_y, do_R_z; /* must we fill R matrix deck for state v, y, z? */
  int      do_T_v;                 /* must we fill T matrix deck for state v?       */

  /* variables used for memory efficient bands */
  /* ptrs to cp9b info, for convenience */
  CP9Bands_t *cp9b  = cm->cp9b;
  int        *imin  = cp9b->imin;  
  int        *imax  = cp9b->imax;
  int        *jmin  = cp9b->jmin;  
  int        *jmax  = cp9b->jmax;
  int       **hdmin = cp9b->hdmin;
  int       **hdmax = cp9b->hdmax;

  /* the DP matrices */
  float ***Jalpha  = mx->Jdp; /* pointer to the Jalpha DP matrix */
  float ***Lalpha  = mx->Ldp; /* pointer to the Lalpha DP matrix */
  float ***Ralpha  = mx->Rdp; /* pointer to the Ralpha DP matrix */
  float ***Talpha  = mx->Tdp; /* pointer to the Talpha DP matrix */

  char  ***Jyshadow = shmx->Jyshadow; /* pointer to the Jyshadow matrix */
  char  ***Lyshadow = shmx->Lyshadow; /* pointer to the Lyshadow matrix */
  char  ***Ryshadow = shmx->Ryshadow; /* pointer to the Ryshadow matrix */
  int   ***Jkshadow = shmx->Jkshadow; /* pointer to the Jkshadow matrix */
  int   ***Lkshadow = shmx->Lkshadow; /* pointer to the Lkshadow matrix */
  int   ***Rkshadow = shmx->Rkshadow; /* pointer to the Rkshadow matrix */
  int   ***Tkshadow = shmx->Tkshadow; /* pointer to the Tkshadow matrix */
  char  ***Lkmode   = shmx->Lkmode;   /* pointer to the Lkmode matrix */
  char  ***Rkmode   = shmx->Rkmode;   /* pointer to the Rkmode matrix */

  float  **Jl_pp    = emit_mx->Jl_pp; /* pointer to the prefilled posterior values for left  emitters in Joint mode */
  float  **Ll_pp    = emit_mx->Ll_pp; /* pointer to the prefilled posterior values for left  emitters in Left  mode */
  float  **Jr_pp    = emit_mx->Jr_pp; /* pointer to the prefilled posterior values for right emitters in Joint mode */
  float  **Rr_pp    = emit_mx->Rr_pp; /* pointer to the prefilled posterior values for right emitters in Right mode */

  /* Determine which matrices we need to fill in, based on <preset_mode> */
  if((status = cm_TrFillFromMode(preset_mode, &fill_L, &fill_R, &fill_T)) != eslOK) ESL_FAIL(status, errbuf, "cm_TrOptAccAlignHB(), bogus mode: %d", preset_mode);

  /* Determine the truncation penalty index, from the pass_idx */
  if((pty_idx = cm_tr_penalties_IdxForPass(pass_idx)) == -1) ESL_FAIL(eslEINCOMPAT, errbuf, "cm_TrOptAccAlignHB(), unexpected pass idx: %d", pass_idx);

  /* Allocations and initializations  */
  /* In OptAcc <preset_mode> must be known, ensure a full alignment to ROOT_S (v==0) in the optimal mode is allowed by the bands */
  if (preset_mode != TRMODE_J && preset_mode != TRMODE_L && preset_mode != TRMODE_R && preset_mode != TRMODE_T) ESL_FAIL(eslEINVAL, errbuf, "cm_TrOptAccAlignHB(): preset_mode is not J, L, R, or T");
  if (preset_mode == TRMODE_J && (! cp9b->Jvalid[0])) ESL_FAIL(eslEINVAL, errbuf, "cm_TrOptAccAlignHB(): preset_mode is J mode, but cp9b->Jvalid[v] is FALSE");
  if (preset_mode == TRMODE_L && (! cp9b->Lvalid[0])) ESL_FAIL(eslEINVAL, errbuf, "cm_TrOptAccAlignHB(): preset_mode is L mode, but cp9b->Lvalid[v] is FALSE");
  if (preset_mode == TRMODE_R && (! cp9b->Rvalid[0])) ESL_FAIL(eslEINVAL, errbuf, "cm_TrOptAccAlignHB(): preset_mode is R mode, but cp9b->Rvalid[v] is FALSE");
  if (preset_mode == TRMODE_T && (! cp9b->Tvalid[0])) ESL_FAIL(eslEINVAL, errbuf, "cm_TrOptAccAlignHB(): preset_mode is T mode, but cp9b->Tvalid[v] is FALSE");
  if (cp9b->jmin[0] > L || cp9b->jmax[0] < L)             ESL_FAIL(eslEINVAL, errbuf, "cm_TrOptAccAlignHB(): L (%d) is outside ROOT_S's j band (%d..%d)\n", L, cp9b->jmin[0], cp9b->jmax[0]);
  jp_0 = L - jmin[0];
  if (hd_min(cp9b, 0, jp_0) > L || hd_max(cp9b, 0, jp_0) < L) ESL_FAIL(eslEINVAL, errbuf, "cm_TrOptAccAlignHB(): L (%d) is outside ROOT_S's d band (%d..%d)\n", L, hd_min(cp9b, 0, jp_0), hd_max(cp9b, 0, jp_0));
  Lp_0 = L - hd_min(cp9b, 0, jp_0);

  /* grow the matrices based on the current sequence and bands */
  if((status = cm_tr_hb_mx_GrowTo       (cm, mx,   errbuf, cm->cp9b, L, size_limit)) != eslOK) return status;
  if((status = cm_tr_hb_shadow_mx_GrowTo(cm, shmx, errbuf, cm->cp9b, L, size_limit)) != eslOK) return status;

  /* initialize all cells of the matrix to IMPOSSIBLE, all cells of shadow matrix to USED_EL or USED_TRUNC_END */
  if(  mx->Jncells_valid   > 0)           esl_vec_FSet(mx->Jdp_mem, mx->Jncells_valid, IMPOSSIBLE);
  if(  mx->Lncells_valid   > 0 && fill_L) esl_vec_FSet(mx->Ldp_mem, mx->Lncells_valid, IMPOSSIBLE);
  if(  mx->Rncells_valid   > 0 && fill_R) esl_vec_FSet(mx->Rdp_mem, mx->Rncells_valid, IMPOSSIBLE);
  if(  mx->Tncells_valid   > 0 && fill_T) esl_vec_FSet(mx->Tdp_mem, mx->Tncells_valid, IMPOSSIBLE); 
  if(shmx->Jy_ncells_valid > 0)           for(c = 0; c < shmx->Jy_ncells_valid; c++) shmx->Jyshadow_mem[c] = USED_EL;
  if(shmx->Ly_ncells_valid > 0 && fill_L) for(c = 0; c < shmx->Ly_ncells_valid; c++) shmx->Lyshadow_mem[c] = USED_EL;
  if(shmx->Ry_ncells_valid > 0 && fill_R) for(c = 0; c < shmx->Ry_ncells_valid; c++) shmx->Ryshadow_mem[c] = USED_EL;
  /* for B states, shadow matrix holds k, length of right fragment, this will be overwritten */
  if(shmx->Jk_ncells_valid > 0)           esl_vec_ISet(shmx->Jkshadow_mem, shmx->Jk_ncells_valid, 0);
  if(shmx->Lk_ncells_valid > 0 && fill_L) esl_vec_ISet(shmx->Lkshadow_mem, shmx->Lk_ncells_valid, 0);
  if(shmx->Rk_ncells_valid > 0 && fill_R) esl_vec_ISet(shmx->Rkshadow_mem, shmx->Rk_ncells_valid, 0);
  if(shmx->Tk_ncells_valid > 0 && fill_T) esl_vec_ISet(shmx->Tkshadow_mem, shmx->Tk_ncells_valid, 0);
  if(shmx->Lk_ncells_valid > 0 && fill_L) for(c = 0; c < shmx->Lk_ncells_valid; c++) shmx->Lkmode_mem[c] = TRMODE_J;
  if(shmx->Rk_ncells_valid > 0 && fill_R) for(c = 0; c < shmx->Rk_ncells_valid; c++) shmx->Rkmode_mem[c] = TRMODE_J;

  /* a special optimal accuracy specific step, initialize Jyshadow intelligently for d == 0 
   * (necessary b/c zero length parsetees have 0 emits and so always score IMPOSSIBLE)
   */
  if((status = cm_InitializeOptAccShadowDZeroHB(cm, cp9b, errbuf, Jyshadow, L)) != eslOK) return status;

  /* start with the EL state (remember the EL deck is non-banded).
   * Sparse EL: each mode's EL deck is only read below at d <= that mode's
   * eldmax[j] (see tr_hb_el_compute_dmax()), so compute each prefix-sum
   * row only that far. The FLogsum chain within a row is unchanged, so
   * every cell that is read is byte-identical to the full-triangle version.
   */
  have_el = (cm->flags & CMH_LOCAL_END) ? TRUE : FALSE;
  if(have_el) {
    do_J_v = (cp9b->Jvalid[cm->M] && Jl_pp[cm->M] != NULL)           ? TRUE : FALSE;
    do_L_v = (cp9b->Lvalid[cm->M] && Ll_pp[cm->M] != NULL && fill_L) ? TRUE : FALSE;
    do_R_v = (cp9b->Rvalid[cm->M] && Rr_pp[cm->M] != NULL && fill_R) ? TRUE : FALSE;
    ESL_ALLOC(eldmax, sizeof(int) * (L+1));
    if(do_J_v) {
      tr_hb_el_compute_dmax(cm, cp9b, L, TRMODE_J, eldmax);
      for (j = 0; j <= L; j++) {
	if(eldmax[j] < 0) continue;
	Jalpha[cm->M][j][0] = Jl_pp[cm->M][0];
	i = j;
	for (d = 1; d <= eldmax[j]; d++) Jalpha[cm->M][j][d] = FLogsum(Jalpha[cm->M][j][d-1], Jl_pp[cm->M][i--]);
      }
    }
    if(do_L_v) {
      tr_hb_el_compute_dmax(cm, cp9b, L, TRMODE_L, eldmax);
      for (j = 0; j <= L; j++) {
	if(eldmax[j] < 0) continue;
	Lalpha[cm->M][j][0] = Ll_pp[cm->M][0];
	i = j;
	for (d = 1; d <= eldmax[j]; d++) Lalpha[cm->M][j][d] = FLogsum(Lalpha[cm->M][j][d-1], Ll_pp[cm->M][i--]);
      }
    }
    if(do_R_v) {
      tr_hb_el_compute_dmax(cm, cp9b, L, TRMODE_R, eldmax);
      for (j = 0; j <= L; j++) {
	if(eldmax[j] < 0) continue;
	Ralpha[cm->M][j][0] = Rr_pp[cm->M][0];
	i = j;
	for (d = 1; d <= eldmax[j]; d++) Ralpha[cm->M][j][d] = FLogsum(Ralpha[cm->M][j][d-1], Rr_pp[cm->M][i--]);
      }
    }
    free(eldmax);
    eldmax = NULL;
  }

  /* yvalidA[0..cnum[v]] will hold TRUE for states y for which a transition is legal 
   * (some transitions are impossible due to the bands) 
   */
  ESL_ALLOC(yvalidA, sizeof(int) * MAXCONNECT);
  ESL_ALLOC(vhdnA, sizeof(int) * (L+1)); /* jmax[v]-jmin[v]+1 <= L+1 */
  ESL_ALLOC(vhdxA, sizeof(int) * (L+1));
  ESL_ALLOC(JilscA, sizeof(float) * (L+1)); /* an IL d band has at most L+1 cells */
  ESL_ALLOC(LilscA, sizeof(float) * (L+1));
  ESL_ALLOC(JilshA, sizeof(char)  * (L+1));
  ESL_ALLOC(LilshA, sizeof(char)  * (L+1));
  esl_vec_ISet(yvalidA, MAXCONNECT, FALSE);

  /* Main recursion */
  for (v = cm->M-1; v > 0; v--) { /* almost to ROOT_S, we handle that differently */
    sd     = StateDelta(cm->sttype[v]);
    sdl    = StateLeftDelta(cm->sttype[v]);
    sdr    = StateRightDelta(cm->sttype[v]);
    nins_v = NumReachableInserts(cm->stid[v]);
    do_J_v = cp9b->Jvalid[v]           ? TRUE : FALSE;
    do_L_v = cp9b->Lvalid[v] && fill_L ? TRUE : FALSE;
    do_R_v = cp9b->Rvalid[v] && fill_R ? TRUE : FALSE;
    do_T_v = cp9b->Tvalid[v] && fill_T ? TRUE : FALSE;

    /* re-initialize if we can do a local end from v,
     * copy values from saved EL deck.
     * shadow values remain as initialized: USED_EL 
     */
    if(have_el && NOT_IMPOSSIBLE(cm->endsc[v])) { 
      if(do_J_v && cp9b->Jvalid[cm->M]) { 
	for (j = jmin[v]; j <= jmax[v]; j++) { 
	  jp_v  = j - jmin[v];
	  for(d = hd_min(cp9b, v, jp_v); d <= hd_max(cp9b, v, jp_v); d++) {
	    dp_v = d - hd_min(cp9b, v, jp_v);
	    if(d >= sd) Jalpha[v][jp_v][dp_v] = Jalpha[cm->M][j-sdr][d-sd]; /* d < sd: no EL cell, stays IMPOSSIBLE */
	  }
	}
      }
      if(do_L_v && cp9b->Lvalid[cm->M]) { 
	for (j = jmin[v]; j <= jmax[v]; j++) { 
	  jp_v  = j - jmin[v];
	  for(d = hd_min(cp9b, v, jp_v); d <= hd_max(cp9b, v, jp_v); d++) {
	    dp_v = d - hd_min(cp9b, v, jp_v);
	    if(d >= sdl) Lalpha[v][jp_v][dp_v] = Lalpha[cm->M][j][d-sdl]; /* d < sd: no EL cell, stays IMPOSSIBLE */
	  }
	}
      }
      if(do_R_v && cp9b->Rvalid[cm->M]) { 
	for (j = jmin[v]; j <= jmax[v]; j++) { 
	  jp_v  = j - jmin[v];
	  for(d = hd_min(cp9b, v, jp_v); d <= hd_max(cp9b, v, jp_v); d++) {
	    dp_v = d - hd_min(cp9b, v, jp_v);
	    if(d >= sdr) Ralpha[v][jp_v][dp_v] = Ralpha[cm->M][j-sdr][d-sdr]; /* d < sd: no EL cell, stays IMPOSSIBLE */
	  }
	}
      }
    }
    /* note there's no E state update here, those cells all remain IMPOSSIBLE */

    if(cm->sttype[v] == IL_st) { 
      /* IL states can self transit: in the J and L decks,
       * alpha[v][j][d] depends on alpha[v][j][d-1] (IL cannot self
       * transit in R mode). For each j we visit the children y with
       * the more efficient for y { for d { } } nesting, and do only
       * the self transition in a serial pass over d.
       *
       * This gives the same result as the old for j { for d { for y
       * { } } } order (brief 26_0821-240). Each cell is a max (strict
       * >) over its children in the special TrOptAcc order. Children
       * visited before v itself are max'ed directly into the cells,
       * children visited after v into the scratch rows J/LilscA, and
       * the serial pass compares each cell with the self transition
       * and then with the scratch row. So the same child wins ties
       * and sets the shadow matrix, and the emission posterior, the
       * IMPOSSIBLE floor and the USED_EL/USED_TRUNC_END special cases
       * are applied after all children, as before.
       */
      if(! StateIsDetached(cm, v)) { /* if we're detached (unreachable), leave all {J,L,R}alpha values as they were initialized, as IMPOSSIBLE */
	if(do_J_v || do_L_v || do_R_v) { 
	  for (j = jmin[v]; j <= jmax[v]; j++) {
	    jp_v = j - jmin[v];
	    vhdn = hd_min(cp9b, v, jp_v);
	    vhdx = hd_max(cp9b, v, jp_v);

	    /* determine which children y we can legally transit to for v, j, and where v itself is among them */
	    yvalid_ct = 0;
	    yself_idx = -1;
	    for (yctr = 0; yctr < cm->cnum[v]; yctr++) {
	      yoffset = (yctr + nins_v) % cm->cnum[v]; /* special y ordering for TrOptAcc, consider consensus state first, not inserts */
	      y = cm->cfirst[v] + yoffset;
	      if(j >= jmin[y] && j <= jmax[y]) { /* is j valid for state y? */
		if(y == v) yself_idx = yvalid_ct;
		yhdnA[yvalid_ct] = hd_min(cp9b, y, j - jmin[y]); yhdxA[yvalid_ct] = hd_max(cp9b, y, j - jmin[y]); yvalidA[yvalid_ct++] = yoffset; 
	      }
	    }
	    have_after = (yself_idx >= 0 && yself_idx < yvalid_ct-1) ? TRUE : FALSE; /* are there children after v itself? */

	    if(do_J_v || do_L_v) { 
	      if(have_after) { 
		if(do_J_v) for (dp_v = 0; dp_v <= vhdx - vhdn; dp_v++) JilscA[dp_v] = -eslINFINITY;
		if(do_L_v) for (dp_v = 0; dp_v <= vhdx - vhdn; dp_v++) LilscA[dp_v] = -eslINFINITY;
	      }
	      for (yvalid_idx = 0; yvalid_idx < yvalid_ct; yvalid_idx++) { /* for each valid child y except v, for v, j */
		if(yvalid_idx == yself_idx) continue;
		yoffset = yvalidA[yvalid_idx];
		y = cm->cfirst[v] + yoffset;
		jp_y = j - jmin[y];
		do_J_y = cp9b->Jvalid[y]           ? TRUE : FALSE;
		do_L_y = cp9b->Lvalid[y] && fill_L ? TRUE : FALSE;
		/* d must satisfy: vhdn <= d <= vhdx and yhdn <= d-sd <= yhdx */
		dn = ESL_MAX(vhdn, yhdnA[yvalid_idx] + sd);
		dx = ESL_MIN(vhdx, yhdxA[yvalid_idx] + sd);
		if(dn > dx) continue;
		dpn     = dn - vhdn;
		dp_y_sd = dn - sd - yhdnA[yvalid_idx];
		ESL_DASSERT1((dn >= vhdn && dx <= vhdx && dn - sd >= yhdnA[yvalid_idx] && dx - sd <= yhdxA[yvalid_idx])); /* the row segment lies in both bands */
		is_after = (yself_idx >= 0 && yvalid_idx > yself_idx) ? TRUE : FALSE;
		if(do_J_v && do_J_y) ilir_rowmax(is_after ? JilscA + dpn : Jalpha[v][jp_v] + dpn, is_after ? JilshA + dpn : Jyshadow[v][jp_v] + dpn, 
						 Jalpha[y][jp_y] + dp_y_sd, dx-dn+1, yoffset + TRMODE_J_OFFSET);
		if(do_L_v && do_L_y) ilir_rowmax(is_after ? LilscA + dpn : Lalpha[v][jp_v] + dpn, is_after ? LilshA + dpn : Lyshadow[v][jp_v] + dpn, 
						 Lalpha[y][jp_y] + dp_y_sd, dx-dn+1, yoffset + TRMODE_L_OFFSET);
	      }
	      if(yself_idx >= 0) ESL_DASSERT1((yhdnA[yself_idx] == vhdn && yhdxA[yself_idx] == vhdx));

	      /* serial pass over d: the self transition, then the children after v, then the emission PP */
	      i = j - vhdn + 1;
	      for (d = vhdn, dp_v = 0; d <= vhdx; d++, dp_v++, i--) { /* for each valid d for v, j */
		assert(i >= imin[v] && i <= imax[v]);
		ESL_DASSERT1((i >= imin[v] && i <= imax[v]));
		ip_v = i - imin[v];         /* i index for state v in emit_mx->{J,L}l_pp */
		if(do_J_v) { 
		  if(yself_idx >= 0 && dp_v > 0 && (sc = Jalpha[v][jp_v][dp_v-1]) > Jalpha[v][jp_v][dp_v]) { /* d-sd is valid for v itself only if dp_v > 0 */
		    Jalpha[v][jp_v][dp_v]   = sc; 
		    Jyshadow[v][jp_v][dp_v] = yvalidA[yself_idx] + TRMODE_J_OFFSET;
		  }
		  if(have_after && JilscA[dp_v] > Jalpha[v][jp_v][dp_v]) { 
		    Jalpha[v][jp_v][dp_v]   = JilscA[dp_v];
		    Jyshadow[v][jp_v][dp_v] = JilshA[dp_v];
		  }
		  /* add emission PP */
		  Jalpha[v][jp_v][dp_v]  = FLogsum(Jalpha[v][jp_v][dp_v], Jl_pp[v][ip_v]);
		  Jalpha[v][jp_v][dp_v]  = ESL_MAX(Jalpha[v][jp_v][dp_v], IMPOSSIBLE);
		  /* special case if local ends are off: explicitly disallow transitions to EL that require EL emissions
		   * (we do allow an 'illegal' transition to EL in OptAcc but only if no EL emissions are req'd)
		   */
		  if((! have_el) && Jyshadow[v][jp_v][dp_v] == USED_EL && d > sd) { 
		    Jalpha[v][jp_v][dp_v] = IMPOSSIBLE; 
		  }
		}
		if(do_L_v) {
		  if(yself_idx >= 0 && dp_v > 0 && (sc = Lalpha[v][jp_v][dp_v-1]) > Lalpha[v][jp_v][dp_v]) { 
		    Lalpha[v][jp_v][dp_v]   = sc; 
		    Lyshadow[v][jp_v][dp_v] = yvalidA[yself_idx] + TRMODE_L_OFFSET;
		  }
		  if(have_after && LilscA[dp_v] > Lalpha[v][jp_v][dp_v]) { 
		    Lalpha[v][jp_v][dp_v]   = LilscA[dp_v];
		    Lyshadow[v][jp_v][dp_v] = LilshA[dp_v];
		  }
		  /* add emission PP */
		  if(d >= 2) { 
		    Lalpha[v][jp_v][dp_v] = FLogsum(Lalpha[v][jp_v][dp_v], Ll_pp[v][ip_v]);
		    /* special case if local ends are off: explicitly disallow transitions to EL that require EL emissions *
		     * (we do allow an 'illegal' transition to EL in OptAcc but only if no EL emissions are req'd)
		     */
		    if((! have_el) && Lyshadow[v][jp_v][dp_v] == USED_EL) { 
		      Lalpha[v][jp_v][dp_v] = IMPOSSIBLE; 
		    }
		  }
		  else { 
		    Lalpha[v][jp_v][dp_v]   = Ll_pp[v][ip_v]; /* actually I think this will give the same value as d >= 2 case above */
		    Lyshadow[v][jp_v][dp_v] = USED_TRUNC_END;
		  }
		  Lalpha[v][jp_v][dp_v] = ESL_MAX(Lalpha[v][jp_v][dp_v], IMPOSSIBLE);
		}
	      }
	    }
	    /* handle R separately: IL cannot self transit in R mode, so no serial pass is needed */
	    if(do_R_v) { 
	      for (yvalid_idx = 0; yvalid_idx < yvalid_ct; yvalid_idx++) { /* for each valid child y except v, for v, j */
		if(yvalid_idx == yself_idx) continue; /* disallow IL self transits in R mode */
		yoffset = yvalidA[yvalid_idx];
		y = cm->cfirst[v] + yoffset;
		jp_y = j - jmin[y];
		do_J_y = cp9b->Jvalid[y]           ? TRUE : FALSE;
		do_R_y = cp9b->Rvalid[y] && fill_R ? TRUE : FALSE;
		/* note we use 'd', not 'd-sd' (which we used for J,L above): d must satisfy vhdn <= d <= vhdx and yhdn <= d <= yhdx */
		dn = ESL_MAX(vhdn, yhdnA[yvalid_idx]);
		dx = ESL_MIN(vhdx, yhdxA[yvalid_idx]);
		if(dn > dx) continue;
		dpn  = dn - vhdn;
		dp_y = dn - yhdnA[yvalid_idx];
		ESL_DASSERT1((dn >= vhdn && dx <= vhdx && dn >= yhdnA[yvalid_idx] && dx <= yhdxA[yvalid_idx])); /* the row segment lies in both bands */
		if(do_J_y) ilir_rowmax(Ralpha[v][jp_v] + dpn, Ryshadow[v][jp_v] + dpn, Jalpha[y][jp_y] + dp_y, dx-dn+1, yoffset + TRMODE_J_OFFSET);
		if(do_R_y) ilir_rowmax(Ralpha[v][jp_v] + dpn, Ryshadow[v][jp_v] + dpn, Ralpha[y][jp_y] + dp_y, dx-dn+1, yoffset + TRMODE_R_OFFSET);
	      }
	      /* no residue was emitted if we're in R mode */
	      for (dp_v = 0; dp_v <= vhdx - vhdn; dp_v++) Ralpha[v][jp_v][dp_v] = ESL_MAX(Ralpha[v][jp_v][dp_v], IMPOSSIBLE);
	    }
	  } /* end of for j loop */
	} 
      } /* end of if(! StateIsDetached(cm,v )) */
    } /* end of if IL state */
    else if(cm->sttype[v] == IR_st) { 
      /* IR states can self transit, but alpha[v][j][d] depends only on
       * alpha[v][j-1][d-1] (J and R decks; IR cannot self transit in L
       * mode), which is complete before we start on j. So for each j
       * we visit the children y, v itself included, in the special
       * TrOptAcc order with the more efficient for y { for d { } }
       * nesting, then add the emission PP (brief 26_0821-240). This
       * gives the same result as the old for j { for d { for y { } } }
       * order.
       */
      if(! StateIsDetached(cm, v)) { /* if we're detached (unreachable), leave all {J,L,R}alpha values as they were initialized, as IMPOSSIBLE */
	if(do_J_v || do_L_v || do_R_v) { 
	  for (j = jmin[v]; j <= jmax[v]; j++) {
	    jp_v = j - jmin[v];
	    j_sdr = j - sdr;
	    vhdn = hd_min(cp9b, v, jp_v);
	    vhdx = hd_max(cp9b, v, jp_v);
	    
	    if(do_J_v || do_R_v) { 
	      /* determine which children y we can legally transit to for v, j in J and R mode */
	      yvalid_ct = 0;
	      for (yctr = 0; yctr < cm->cnum[v]; yctr++) {
		yoffset = (yctr + nins_v) % cm->cnum[v]; /* special y ordering for TrOptAcc, consider consensus state first, not inserts */
		y = cm->cfirst[v] + yoffset;
		if((j_sdr) >= jmin[y] && ((j_sdr) <= jmax[y])) { yhdnA[yvalid_ct] = hd_min(cp9b, y, j_sdr - jmin[y]); yhdxA[yvalid_ct] = hd_max(cp9b, y, j_sdr - jmin[y]); yvalidA[yvalid_ct++] = yoffset; } /* is j-sdr valid for state y? */
	      }
	      for (yvalid_idx = 0; yvalid_idx < yvalid_ct; yvalid_idx++) { /* for each valid child y, for v, j */
		yoffset = yvalidA[yvalid_idx];
		y = cm->cfirst[v] + yoffset;
		jp_y_sdr = j - jmin[y] - sdr;
		do_J_y = cp9b->Jvalid[y]           ? TRUE : FALSE;
		do_R_y = cp9b->Rvalid[y] && fill_R ? TRUE : FALSE;
		/* d must satisfy: vhdn <= d <= vhdx and yhdn <= d-sd <= yhdx */
		dn = ESL_MAX(vhdn, yhdnA[yvalid_idx] + sd);
		dx = ESL_MIN(vhdx, yhdxA[yvalid_idx] + sd);
		if(dn > dx) continue;
		dpn     = dn - vhdn;
		dp_y_sd = dn - sd - yhdnA[yvalid_idx];
		ESL_DASSERT1((dn >= vhdn && dx <= vhdx && dn - sd >= yhdnA[yvalid_idx] && dx - sd <= yhdxA[yvalid_idx])); /* the row segment lies in both bands */
		if(do_J_v && do_J_y) ilir_rowmax(Jalpha[v][jp_v] + dpn, Jyshadow[v][jp_v] + dpn, Jalpha[y][jp_y_sdr] + dp_y_sd, dx-dn+1, yoffset + TRMODE_J_OFFSET);
		if(do_R_v && do_R_y) ilir_rowmax(Ralpha[v][jp_v] + dpn, Ryshadow[v][jp_v] + dpn, Ralpha[y][jp_y_sdr] + dp_y_sd, dx-dn+1, yoffset + TRMODE_R_OFFSET);
	      }
	      for (d = vhdn, dp_v = 0; d <= vhdx; d++, dp_v++) { /* for each valid d for v, j */
		/* add emission PP */
		if(do_J_v) { 
		  Jalpha[v][jp_v][dp_v]  = FLogsum(Jalpha[v][jp_v][dp_v], Jr_pp[v][jp_v]);
		  Jalpha[v][jp_v][dp_v]  = ESL_MAX(Jalpha[v][jp_v][dp_v], IMPOSSIBLE);
		  /* special case if local ends are off: explicitly disallow transitions to EL that require EL emissions 
		   * (we do allow an 'illegal' transition to EL in OptAcc but only if no EL emissions are req'd)
		   */
		  if((! have_el) && Jyshadow[v][jp_v][dp_v] == USED_EL && d > sd) { 
		    Jalpha[v][jp_v][dp_v] = IMPOSSIBLE; 
		  }
		}
		if(do_R_v) { 
		  if(d >= 2) { 
		    Ralpha[v][jp_v][dp_v] = FLogsum(Ralpha[v][jp_v][dp_v], Rr_pp[v][jp_v]);
		    /* special case if local ends are off: explicitly disallow transitions to EL that require EL emissions 
		     * (we do allow an 'illegal' transition to EL in OptAcc but only if no EL emissions are req'd)
		     */
		    if((! have_el) && Ryshadow[v][jp_v][dp_v] == USED_EL) { 
		      Ralpha[v][jp_v][dp_v] = IMPOSSIBLE; 
		    }
		  }
		  else { 
		    Ralpha[v][jp_v][dp_v]   = Rr_pp[v][jp_v]; /* actually I think this will give the same value as d >= 2 case above */
		    Ryshadow[v][jp_v][dp_v] = USED_TRUNC_END;
		  }
		  Ralpha[v][jp_v][dp_v] = ESL_MAX(Ralpha[v][jp_v][dp_v], IMPOSSIBLE);
		}
	      } /* end of for(d... */
	    } /* end of if(do_J_v || do_R_v) */
	    /* handle L separately */
	    if(do_L_v) { 
	      /* determine which children y we can legally transit to for v, j, this is different for L, b/c j is different,
	       * note we use 'j' and not 'j_sdr' because IR and MR are silent in L marginal mode 
	       */
	      yvalid_ct = 0;
	      for (yctr = 0; yctr < cm->cnum[v]; yctr++) {
		yoffset = (yctr + nins_v) % cm->cnum[v]; /* special y ordering for TrOptAcc, consider consensus state first, not inserts */
		y = cm->cfirst[v] + yoffset;
		if(j >= jmin[y] && j <= jmax[y]) { yhdnA[yvalid_ct] = hd_min(cp9b, y, j - jmin[y]); yhdxA[yvalid_ct] = hd_max(cp9b, y, j - jmin[y]); yvalidA[yvalid_ct++] = yoffset; } /* is j valid for state y? */
	      }
	      for (yvalid_idx = 0; yvalid_idx < yvalid_ct; yvalid_idx++) { /* for each valid child y except v, for v, j */
		yoffset = yvalidA[yvalid_idx];
		y = cm->cfirst[v] + yoffset;
		if(y == v) continue; /* disallow IR self transits in L mode */
		jp_y   = j - jmin[y];
		do_J_y = cp9b->Jvalid[y]           ? TRUE : FALSE;
		do_L_y = cp9b->Lvalid[y] && fill_L ? TRUE : FALSE;
		/* note we use 'd' and not 'd-sd' because IR/MR are silent in L marginal mode */
		dn = ESL_MAX(vhdn, yhdnA[yvalid_idx]);
		dx = ESL_MIN(vhdx, yhdxA[yvalid_idx]);
		if(dn > dx) continue;
		dpn  = dn - vhdn;
		dp_y = dn - yhdnA[yvalid_idx];
		ESL_DASSERT1((dn >= vhdn && dx <= vhdx && dn >= yhdnA[yvalid_idx] && dx <= yhdxA[yvalid_idx])); /* the row segment lies in both bands */
		if(do_J_y) ilir_rowmax(Lalpha[v][jp_v] + dpn, Lyshadow[v][jp_v] + dpn, Jalpha[y][jp_y] + dp_y, dx-dn+1, yoffset + TRMODE_J_OFFSET);
		if(do_L_y) ilir_rowmax(Lalpha[v][jp_v] + dpn, Lyshadow[v][jp_v] + dpn, Lalpha[y][jp_y] + dp_y, dx-dn+1, yoffset + TRMODE_L_OFFSET);
	      }
	      /* no residue was emitted if we're in L mode */
	      for (dp_v = 0; dp_v <= vhdx - vhdn; dp_v++) Lalpha[v][jp_v][dp_v] = ESL_MAX(Lalpha[v][jp_v][dp_v], IMPOSSIBLE);
	    }
	  }
	}
      } /* end of if(! StateIsDetached(cm, v)) */
    } /* end of if IR state */
    else if(cm->sttype[v] == ML_st || cm->sttype[v] == MR_st) {
      /* ML and MR states cannot self transit, so (as for MP, D and S
       * states below) all cells in alpha[v] depend only on alpha[y]
       * for previously calc'ed y, and we can use the more efficient
       * nesting order: for y { for j { for d { } } }.
       *
       * This gives the same result as the for j { for d { for y { } } }
       * order still used for IL and IR states: each cell sees its
       * children y in the same (special TrOptAcc) order, so the same
       * child wins ties and sets the shadow matrix, and the emission
       * posterior, the IMPOSSIBLE floor and the USED_EL/USED_TRUNC_END
       * special cases are applied after all children, in the same
       * order (brief 26_0821-234).
       *
       * The J deck and the deck in which v emits (L for ML, R for MR)
       * use j-sdr and d-sd in y; the deck in which v is silent (R for
       * ML, L for MR) uses j and d in y.
       */
      if(! StateIsDetached(cm, v)) { /* if we're detached (unreachable), leave all {J,L,R}alpha values as they were initialized, as IMPOSSIBLE */
	if(do_J_v || do_L_v || do_R_v) {
	  int      is_ml     = (cm->sttype[v] == ML_st) ? TRUE : FALSE;
	  int      do_E_v    = is_ml ? do_L_v : do_R_v;                    /* must we fill the deck in which v emits? */
	  int      do_S_v    = is_ml ? do_R_v : do_L_v;                    /* must we fill the deck in which v is silent? */
	  int      do_E_y, do_S_y;                                         /* same, for child y */
	  float ***Ealpha    = is_ml ? Lalpha   : Ralpha;                  /* the deck in which v emits */
	  float ***Salpha    = is_ml ? Ralpha   : Lalpha;                  /* the deck in which v is silent */
	  char  ***Eyshadow  = is_ml ? Lyshadow : Ryshadow;
	  char  ***Syshadow  = is_ml ? Ryshadow : Lyshadow;
	  char     E_offset  = is_ml ? TRMODE_L_OFFSET : TRMODE_R_OFFSET;
	  char     S_offset  = is_ml ? TRMODE_R_OFFSET : TRMODE_L_OFFSET;
	  int      hdn_v, hdx_v, hdn_y, hdx_y;                             /* d band limits for v and y at the current j */
	  
	  /* v's d band at each j in its j band, computed once for this v */
	  for (jp_v = 0; jp_v <= jmax[v] - jmin[v]; jp_v++) { 
	    vhdnA[jp_v] = hd_min(cp9b, v, jp_v);
	    vhdxA[jp_v] = hd_max(cp9b, v, jp_v);
	  }
	  float    epp;                                                    /* emission posterior */

	  for (yctr = 0; yctr < cm->cnum[v]; yctr++) {
	    yoffset = (yctr + nins_v) % cm->cnum[v]; /* special y ordering for TrOptAcc, consider consensus state first, not inserts */
	    y = cm->cfirst[v] + yoffset;
	    do_J_y = cp9b->Jvalid[y] ? TRUE : FALSE;
	    do_E_y = is_ml ? (cp9b->Lvalid[y] && fill_L) : (cp9b->Rvalid[y] && fill_R);
	    do_S_y = is_ml ? (cp9b->Rvalid[y] && fill_R) : (cp9b->Lvalid[y] && fill_L);

	    /* J deck, and the deck in which v emits */
	    if((do_J_v && do_J_y) || (do_E_v && do_E_y)) {
	      /* j must satisfy: jmin[v] <= j <= jmax[v] and jmin[y] <= j-sdr <= jmax[y] */
	      jn = ESL_MAX(jmin[v], jmin[y]+sdr);
	      jx = ESL_MIN(jmax[v], jmax[y]+sdr);
	      for (j = jn; j <= jx; j++) {
		jp_v     = j - jmin[v];
		jp_y_sdr = j - jmin[y] - sdr;
		hdn_v    = vhdnA[jp_v];
		hdx_v    = vhdxA[jp_v];
		hdn_y    = hd_min(cp9b, y, jp_y_sdr);
		hdx_y    = hd_max(cp9b, y, jp_y_sdr);
		/* d must satisfy: hdmin[v] <= d <= hdmax[v] and hdmin[y] <= d-sd <= hdmax[y] */
		dn       = ESL_MAX(hdn_v, hdn_y + sd);
		dx       = ESL_MIN(hdx_v, hdx_y + sd);
		dpn      = dn - hdn_v;
		dpx      = dx - hdn_v;
		dp_y_sd  = dn - hdn_y - sd;
		for (dp_v = dpn; dp_v <= dpx; dp_v++, dp_y_sd++) {
		  ESL_DASSERT1((dp_v    >= 0 && dp_v    <= (hdx_v - hdn_v)));
		  ESL_DASSERT1((dp_y_sd >= 0 && dp_y_sd <= (hdx_y - hdn_y)));
		  if(do_J_v && do_J_y) {
		    if ((sc = Jalpha[y][jp_y_sdr][dp_y_sd]) > Jalpha[v][jp_v][dp_v]) {
		      Jalpha[v][jp_v][dp_v]   = sc;
		      Jyshadow[v][jp_v][dp_v] = yoffset + TRMODE_J_OFFSET;
		    }
		  }
		  if(do_E_v && do_E_y) {
		    if ((sc = Ealpha[y][jp_y_sdr][dp_y_sd]) > Ealpha[v][jp_v][dp_v]) {
		      Ealpha[v][jp_v][dp_v]   = sc;
		      Eyshadow[v][jp_v][dp_v] = yoffset + E_offset;
		    }
		  }
		}
	      }
	    }

	    /* the deck in which v is silent: J and same-deck children,
	     * using 'j' and 'd' in y, not 'j-sdr' and 'd-sd'
	     */
	    if(do_S_v && (do_J_y || do_S_y)) { /* ML/MR cannot self transit, so y != v */
	      /* j must satisfy: jmin[v] <= j <= jmax[v] and jmin[y] <= j <= jmax[y] */
	      jn = ESL_MAX(jmin[v], jmin[y]);
	      jx = ESL_MIN(jmax[v], jmax[y]);
	      for (j = jn; j <= jx; j++) {
		jp_v  = j - jmin[v];
		jp_y  = j - jmin[y];
		hdn_v = vhdnA[jp_v];
		hdx_v = vhdxA[jp_v];
		hdn_y = hd_min(cp9b, y, jp_y);
		hdx_y = hd_max(cp9b, y, jp_y);
		/* d must satisfy: hdmin[v] <= d <= hdmax[v] and hdmin[y] <= d <= hdmax[y] */
		dn    = ESL_MAX(hdn_v, hdn_y);
		dx    = ESL_MIN(hdx_v, hdx_y);
		dpn   = dn - hdn_v;
		dpx   = dx - hdn_v;
		dp_y  = dn - hdn_y;
		for (dp_v = dpn; dp_v <= dpx; dp_v++, dp_y++) {
		  ESL_DASSERT1((dp_v >= 0 && dp_v <= (hdx_v - hdn_v)));
		  ESL_DASSERT1((dp_y >= 0 && dp_y <= (hdx_y - hdn_y)));
		  if(do_J_y) {
		    if ((sc = Jalpha[y][jp_y][dp_y]) > Salpha[v][jp_v][dp_v]) {
		      Salpha[v][jp_v][dp_v]   = sc;
		      Syshadow[v][jp_v][dp_v] = yoffset + TRMODE_J_OFFSET;
		    }
		  }
		  if(do_S_y) {
		    if ((sc = Salpha[y][jp_y][dp_y]) > Salpha[v][jp_v][dp_v]) {
		      Salpha[v][jp_v][dp_v]   = sc;
		      Syshadow[v][jp_v][dp_v] = yoffset + S_offset;
		    }
		  }
		}
	      }
	    }
	  } /* end of for (yctr = 0... loop */

	  /* add emission PP, the IMPOSSIBLE floor and the special cases */
	  for (j = jmin[v]; j <= jmax[v]; j++) {
	    jp_v  = j - jmin[v];
	    hdn_v = vhdnA[jp_v];
	    hdx_v = vhdxA[jp_v];
	    i     = j - hdn_v + 1;
	    for (d = hdn_v, dp_v = 0; d <= hdx_v; d++, dp_v++, i--) {
	      if(is_ml && (do_J_v || do_E_v)) {
		assert(i >= imin[v] && i <= imax[v]);
		ESL_DASSERT1((i >= imin[v] && i <= imax[v]));
	      }
	      ip_v = i - imin[v]; /* i index for state v in emit_mx->{J,L}l_pp, used only for ML */
	      if(do_J_v) {
		epp = is_ml ? Jl_pp[v][ip_v] : Jr_pp[v][jp_v];
		Jalpha[v][jp_v][dp_v]  = FLogsum(Jalpha[v][jp_v][dp_v], epp);
		Jalpha[v][jp_v][dp_v]  = ESL_MAX(Jalpha[v][jp_v][dp_v], IMPOSSIBLE);
		/* special case if local ends are off: explicitly disallow transitions to EL that require EL emissions
		 * (we do allow an 'illegal' transition to EL in OptAcc but only if no EL emissions are req'd)
		 */
		if((! have_el) && Jyshadow[v][jp_v][dp_v] == USED_EL && d > sd) {
		  Jalpha[v][jp_v][dp_v] = IMPOSSIBLE;
		}
	      }
	      if(do_E_v) {
		epp = is_ml ? Ll_pp[v][ip_v] : Rr_pp[v][jp_v];
		if(d >= 2) {
		  Ealpha[v][jp_v][dp_v] = FLogsum(Ealpha[v][jp_v][dp_v], epp);
		  /* special case if local ends are off: explicitly disallow transitions to EL that require EL emissions *
		   * (we do allow an 'illegal' transition to EL in OptAcc but only if no EL emissions are req'd)
		   */
		  if((! have_el) && Eyshadow[v][jp_v][dp_v] == USED_EL) {
		    Ealpha[v][jp_v][dp_v] = IMPOSSIBLE;
		  }
		}
		else {
		  Ealpha[v][jp_v][dp_v]   = epp;
		  Eyshadow[v][jp_v][dp_v] = USED_TRUNC_END;
		}
		Ealpha[v][jp_v][dp_v] = ESL_MAX(Ealpha[v][jp_v][dp_v], IMPOSSIBLE);
	      }
	      if(do_S_v) {
		/* no residue was emitted if we're in the silent deck */
		Salpha[v][jp_v][dp_v] = ESL_MAX(Salpha[v][jp_v][dp_v], IMPOSSIBLE);
	      }
	    }
	  }
	}
      } /* end of if(! StateIsDetached(cm, v)) */
    } /* end of if ML/MR state */
    else if(cm->sttype[v] == MP_st) { 
      /* MP states cannot self transit, this means that all cells in
       * alpha[v] are independent of each other, only depending on
       * alpha[y] for previously calc'ed y.  We can do the for loops
       * in any nesting order, this implementation does what I think
       * is most efficient: for y { for j { for d { } } }
       */
      if(do_J_v || do_L_v || do_R_v) { 
	for (yctr = 0; yctr < cm->cnum[v]; yctr++) {
	  yoffset = (yctr + nins_v) % cm->cnum[v]; /* special y ordering for TrOptAcc, consider consensus state first, not inserts */
	  y = cm->cfirst[v] + yoffset;
	  do_J_y = cp9b->Jvalid[y]           ? TRUE : FALSE;
	  do_L_y = cp9b->Lvalid[y] && fill_L ? TRUE : FALSE;
	  do_R_y = cp9b->Rvalid[y] && fill_R ? TRUE : FALSE;

	  if(do_J_v && do_J_y) { 
	    jn = ESL_MAX(jmin[v], jmin[y]+sdr);
	    jx = ESL_MIN(jmax[v], jmax[y]+sdr);
	    jpn = jn - jmin[v];
	    jpx = jx - jmin[v];
	    jp_y_sdr = jn - jmin[y] - sdr;
	    for (jp_v = jpn; jp_v <= jpx; jp_v++, jp_y_sdr++) {
	      ESL_DASSERT1((jp_v >= 0     && jp_v     <= (jmax[v]-jmin[v])));
	      ESL_DASSERT1((jp_y_sdr >= 0 && jp_y_sdr <= (jmax[y]-jmin[y])));
	      
	      dn = ESL_MAX(hd_min(cp9b, v, jp_v), hd_min(cp9b, y, jp_y_sdr) + sd);
	      dx = ESL_MIN(hd_max(cp9b, v, jp_v), hd_max(cp9b, y, jp_y_sdr) + sd);
	      dpn     = dn - hd_min(cp9b, v, jp_v);
	      dpx     = dx - hd_min(cp9b, v, jp_v);
	      dp_y_sd = dn - hd_min(cp9b, y, jp_y_sdr) - sd;
	  	  
	      for (dp_v = dpn; dp_v <= dpx; dp_v++, dp_y_sd++) { 
		ESL_DASSERT1((dp_v    >= 0 && dp_v     <= (hd_max(cp9b, v, jp_v)     - hd_min(cp9b, v, jp_v))));
		ESL_DASSERT1((dp_y_sd >= 0 && dp_y_sd  <= (hd_max(cp9b, y, jp_y_sdr) - hd_min(cp9b, y, jp_y_sdr))));
		if((sc = Jalpha[y][jp_y_sdr][dp_y_sd]) > Jalpha[v][jp_v][dp_v]) {
		  Jalpha[v][jp_v][dp_v]   = sc;
		  Jyshadow[v][jp_v][dp_v] = yoffset + TRMODE_J_OFFSET;
		}
	      }
	    }
	  }
	  if(do_L_v && (do_J_y || do_L_y)) { 
	    /* note we use 'j' and 'd_sdl' not 'j_sdr' for 'd_sd' for L */
	    jn = ESL_MAX(jmin[v], jmin[y]);
	    jx = ESL_MIN(jmax[v], jmax[y]);
	    jpn = jn - jmin[v];
	    jpx = jx - jmin[v];
	    jp_y = jn - jmin[y];
	    for (jp_v = jpn; jp_v <= jpx; jp_v++, jp_y++) {
	      ESL_DASSERT1((jp_v >= 0 && jp_v <= (jmax[v]-jmin[v])));
	      ESL_DASSERT1((jp_y >= 0 && jp_y <= (jmax[y]-jmin[y])));
	      
	      dn  = ESL_MAX(hd_min(cp9b, v, jp_v), hd_min(cp9b, y, jp_y) + sdl);
	      dx  = ESL_MIN(hd_max(cp9b, v, jp_v), hd_max(cp9b, y, jp_y) + sdl);
	      dpn = dn - hd_min(cp9b, v, jp_v);
	      dpx = dx - hd_min(cp9b, v, jp_v);
	      
	      if (do_J_y) { 
		dp_y_sdl = dn - hd_min(cp9b, y, jp_y) - sdl;
		for (dp_v = dpn; dp_v <= dpx; dp_v++, dp_y_sdl++) { 
		  ESL_DASSERT1((dp_v     >= 0 && dp_v     <= (hd_max(cp9b, v, jp_v) - hd_min(cp9b, v, jp_v))));
		  ESL_DASSERT1((dp_y_sdl >= 0 && dp_y_sdl <= (hd_max(cp9b, y, jp_y) - hd_min(cp9b, y, jp_y))));
		  if((sc = Jalpha[y][jp_y][dp_y_sdl]) > Lalpha[v][jp_v][dp_v]) {
		    Lalpha[v][jp_v][dp_v]   = sc;
		    Lyshadow[v][jp_v][dp_v] = yoffset + TRMODE_J_OFFSET;
		  }
		}
	      }
	      if (do_L_y) { 
		dp_y_sdl = dn - hd_min(cp9b, y, jp_y) - sdl;
		for (dp_v = dpn; dp_v <= dpx; dp_v++, dp_y_sdl++) { 
		  ESL_DASSERT1((dp_v     >= 0 && dp_v     <= (hd_max(cp9b, v, jp_v) - hd_min(cp9b, v, jp_v))));
		  ESL_DASSERT1((dp_y_sdl >= 0 && dp_y_sdl <= (hd_max(cp9b, y, jp_y) - hd_min(cp9b, y, jp_y))));
		  if((sc = Lalpha[y][jp_y][dp_y_sdl]) > Lalpha[v][jp_v][dp_v]) {
		    Lalpha[v][jp_v][dp_v]   = sc;
		    Lyshadow[v][jp_v][dp_v] = yoffset + TRMODE_L_OFFSET;
		  }
		}
	      }
	    }
	  }
	  if(do_R_v && (do_J_y || do_R_y)) { 
	    /* note we use 'd_sdr' not 'd_sd' for R, plus minimum d is sdr (1) */
	    jn = ESL_MAX(jmin[v], jmin[y]+sdr);
	    jx = ESL_MIN(jmax[v], jmax[y]+sdr);
	    jpn = jn - jmin[v];
	    jpx = jx - jmin[v];
	    jp_y_sdr = jn - jmin[y] - sdr;
	    for (jp_v = jpn; jp_v <= jpx; jp_v++, jp_y_sdr++) {
	      ESL_DASSERT1((jp_v >= 0 && jp_v <= (jmax[v]-jmin[v])));
	      ESL_DASSERT1((jp_y_sdr >= 0 && jp_y_sdr <= (jmax[y]-jmin[y])));
	      
	      dn  = ESL_MAX(hd_min(cp9b, v, jp_v), hd_min(cp9b, y, jp_y_sdr) + sdr);
	      dx  = ESL_MIN(hd_max(cp9b, v, jp_v), hd_max(cp9b, y, jp_y_sdr) + sdr);
	      dpn = dn - hd_min(cp9b, v, jp_v);
	      dpx = dx - hd_min(cp9b, v, jp_v);
	  	  
	      if (do_J_y) { 
		dp_y_sdr = dn - hd_min(cp9b, y, jp_y_sdr) - sdr;
		for (dp_v = dpn; dp_v <= dpx; dp_v++, dp_y_sdr++) { 
		  ESL_DASSERT1((dp_v     >= 0 && dp_v      <= (hd_max(cp9b, v, jp_v)     - hd_min(cp9b, v, jp_v))));
		  ESL_DASSERT1((dp_y_sdr >= 0 && dp_y_sdr  <= (hd_max(cp9b, y, jp_y_sdr) - hd_min(cp9b, y, jp_y_sdr))));
		  if((sc = Jalpha[y][jp_y_sdr][dp_y_sdr]) > Ralpha[v][jp_v][dp_v]) {
		    Ralpha[v][jp_v][dp_v]   = sc;
		    Ryshadow[v][jp_v][dp_v] = yoffset + TRMODE_J_OFFSET;
		  }
		}
	      }
	      if (do_R_y) { 
		dp_y_sdr = dn - hd_min(cp9b, y, jp_y_sdr) - sdr;
		for (dp_v = dpn; dp_v <= dpx; dp_v++, dp_y_sdr++) { 
		  ESL_DASSERT1((dp_v     >= 0 && dp_v     <= (hd_max(cp9b, v, jp_v)     - hd_min(cp9b, v, jp_v))));
		  ESL_DASSERT1((dp_y_sdr >= 0 && dp_y_sdr <= (hd_max(cp9b, y, jp_y_sdr) - hd_min(cp9b, y, jp_y_sdr))));
		  if((sc = Ralpha[y][jp_y_sdr][dp_y_sdr]) > Ralpha[v][jp_v][dp_v]) {
		    Ralpha[v][jp_v][dp_v]   = sc;
		    Ryshadow[v][jp_v][dp_v] = yoffset + TRMODE_R_OFFSET;
		  }
		}
	      }
	    }
	  }
	}
      }
      /* add in emission score */
      if(do_J_v) { 
	for (j = jmin[v]; j <= jmax[v]; j++) { 
	  jp_v  = j - jmin[v];
	  i     = j - hd_min(cp9b, v, jp_v) + 1;
	  ip_v  = i - imin[v];
	  for (d = hd_min(cp9b, v, jp_v), dp_v = 0; d <= hd_max(cp9b, v, jp_v); d++, dp_v++, ip_v--) {
	    if(d >= 2) { 
	      Jalpha[v][jp_v][dp_v] = FLogsum(Jalpha[v][jp_v][dp_v], FLogsum(Jl_pp[v][ip_v], Jr_pp[v][jp_v]));
	    }
	    else { 
	      Jalpha[v][jp_v][dp_v] = IMPOSSIBLE;
	    }
	  }
	}
      }
      if(do_L_v) { 
	for (j = jmin[v]; j <= jmax[v]; j++) { 
	  jp_v  = j - jmin[v];
	  i     = j - hd_min(cp9b, v, jp_v) + 1;
	  ip_v  = i - imin[v];
	  for (d = hd_min(cp9b, v, jp_v), dp_v = 0; d <= hd_max(cp9b, v, jp_v); d++, dp_v++, ip_v--) {
	    if(d >= 2) { 
	      Lalpha[v][jp_v][dp_v] = FLogsum(Lalpha[v][jp_v][dp_v], Ll_pp[v][ip_v]);
	    }
	    else { 
	      Lalpha[v][jp_v][dp_v]   = Ll_pp[v][ip_v];
	      Lyshadow[v][jp_v][dp_v] = USED_TRUNC_END;
	    }
	  }
	}
      }
      if(do_R_v) { 
	for (j = jmin[v]; j <= jmax[v]; j++) { 
	  jp_v  = j - jmin[v];
	  for (d = hd_min(cp9b, v, jp_v), dp_v = 0; d <= hd_max(cp9b, v, jp_v); d++, dp_v++) {
	    if(d >= 2) { 
	      Ralpha[v][jp_v][dp_v] = FLogsum(Ralpha[v][jp_v][dp_v], Rr_pp[v][jp_v]);
	    }
	    else { 
	      Ralpha[v][jp_v][dp_v]   = Rr_pp[v][jp_v];
	      Ryshadow[v][jp_v][dp_v] = USED_TRUNC_END;
	    }
	  }
	}
      }
      /* ensure all cells are >= IMPOSSIBLE */
      if(do_J_v) { 
	for (j = jmin[v]; j <= jmax[v]; j++) { 
	  jp_v  = j - jmin[v];
	  for (dp_v = 0; dp_v <= (hd_max(cp9b, v, jp_v) - hd_min(cp9b, v, jp_v)); dp_v++, d++) {
	    Jalpha[v][jp_v][dp_v] = ESL_MAX(Jalpha[v][jp_v][dp_v], IMPOSSIBLE);
	  }
	  /* special case if local ends are off: explicitly disallow transitions to EL that require EL emissions 
	   * (we do allow an 'illegal' transition to EL in OptAcc but only if no EL emissions are req'd)
	   */
	  if(! have_el) { 
	    d = hd_min(cp9b, v, jp_v);
	    for (dp_v = 0; dp_v <= (hd_max(cp9b, v, jp_v) - hd_min(cp9b, v, jp_v)); dp_v++) {
	      if(Jyshadow[v][jp_v][dp_v] == USED_EL && d > sd) Jalpha[v][jp_v][dp_v] = IMPOSSIBLE;
	      d++;
	    }
	  }
	}
      }
      if(do_L_v) { 
	for (j = jmin[v]; j <= jmax[v]; j++) { 
	  jp_v  = j - jmin[v];
	  for (dp_v = 0; dp_v <= (hd_max(cp9b, v, jp_v) - hd_min(cp9b, v, jp_v)); dp_v++) {
	    Lalpha[v][jp_v][dp_v] = ESL_MAX(Lalpha[v][jp_v][dp_v], IMPOSSIBLE);
	  }
	  /* special case if local ends are off: explicitly disallow transitions to EL that require EL emissions 
	   * (we do allow an 'illegal' transition to EL in OptAcc but only if no EL emissions are req'd)
	   */
	  if(! have_el) { 
	    d = hd_min(cp9b, v, jp_v);
	    for (dp_v = 0; dp_v <= (hd_max(cp9b, v, jp_v) - hd_min(cp9b, v, jp_v)); dp_v++) {
	      if(Lyshadow[v][jp_v][dp_v] == USED_EL && d > sdl) Lalpha[v][jp_v][dp_v] = IMPOSSIBLE;
	      d++;
	    }
	  }
	}
      }
      if(do_R_v) { 
	for (j = jmin[v]; j <= jmax[v]; j++) { 
	  jp_v  = j - jmin[v];
	  for (dp_v = 0; dp_v <= (hd_max(cp9b, v, jp_v) - hd_min(cp9b, v, jp_v)); dp_v++) {
	    Ralpha[v][jp_v][dp_v] = ESL_MAX(Ralpha[v][jp_v][dp_v], IMPOSSIBLE);
	  }
	  /* special case if local ends are off: explicitly disallow transitions to EL that require EL emissions 
	   * (we do allow an 'illegal' transition to EL in OptAcc but only if no EL emissions are req'd)
	   */
	  if(! have_el) { 
	    d = hd_min(cp9b, v, jp_v);
	    for (dp_v = 0; dp_v <= (hd_max(cp9b, v, jp_v) - hd_min(cp9b, v, jp_v)); dp_v++) {
	      if(Ryshadow[v][jp_v][dp_v] == USED_EL && d > sdr) Ralpha[v][jp_v][dp_v] = IMPOSSIBLE;
	      d++;
	    }
	  }
	}
      }
    }
    else if(cm->sttype[v] != B_st) { /* entered if state v is D or S */
      /* D, S states cannot self transit, this means that all cells in
       * alpha[v] are independent of each other, only depending on
       * alpha[y] for previously calc'ed y.  We can do the for loops
       * in any nesting order, this implementation does what I think
       * is most efficient: for y { for j { for d { } } }
       */
      if(do_J_v || do_L_v || do_R_v) { 
	for (yctr = 0; yctr < cm->cnum[v]; yctr++) {
	  yoffset = (yctr + nins_v) % cm->cnum[v]; /* special y ordering for TrOptAcc, consider consensus state first, not inserts */
	  y = cm->cfirst[v] + yoffset;
	  do_J_y = cp9b->Jvalid[y]           ? TRUE : FALSE;
	  do_L_y = cp9b->Lvalid[y] && fill_L ? TRUE : FALSE;
	  do_R_y = cp9b->Rvalid[y] && fill_R ? TRUE : FALSE;
	  
	  /*printf("v: %4d y: %4d yoffset: %4d\n", v, y, yoffset);*/
	  if(do_J_v && do_J_y) { 
	    jn = ESL_MAX(jmin[v], jmin[y]);
	    jx = ESL_MIN(jmax[v], jmax[y]);
	    jpn = jn - jmin[v];
	    jpx = jx - jmin[v];
	    jp_y = jn - jmin[y];
	    
	    for (jp_v = jpn; jp_v <= jpx; jp_v++, jp_y++) {
	      ESL_DASSERT1((jp_v >= 0 && jp_v <= (jmax[v]-jmin[v])));
	      ESL_DASSERT1((jp_y >= 0 && jp_y <= (jmax[y]-jmin[y])));
	      dn = ESL_MAX(hd_min(cp9b, v, jp_v), hd_min(cp9b, y, jp_y));
	      dx = ESL_MIN(hd_max(cp9b, v, jp_v), hd_max(cp9b, y, jp_y));
	      dpn  = dn - hd_min(cp9b, v, jp_v);
	      dpx  = dx - hd_min(cp9b, v, jp_v);
	      dp_y = dn - hd_min(cp9b, y, jp_y);
	      
	      for (dp_v = dpn; dp_v <= dpx; dp_v++, dp_y++) { 
		ESL_DASSERT1((dp_v >= 0 && dp_v  <= (hd_max(cp9b, v, jp_v) - hd_min(cp9b, v, jp_v))));
		ESL_DASSERT1((dp_y >= 0 && dp_y  <= (hd_max(cp9b, y, jp_y) - hd_min(cp9b, y, jp_y))));
		if((sc = Jalpha[y][jp_y][dp_y]) > Jalpha[v][jp_v][dp_v]) {
		  Jalpha[v][jp_v][dp_v]   = sc;
		  Jyshadow[v][jp_v][dp_v] = yoffset + TRMODE_J_OFFSET;
		}
	      }
	    }
	  }
	  if(do_L_v && do_L_y) { 
	    jn = ESL_MAX(jmin[v], jmin[y]);
	    jx = ESL_MIN(jmax[v], jmax[y]);
	    jpn = jn - jmin[v];
	    jpx = jx - jmin[v];
	    jp_y = jn - jmin[y];
	    
	    for (jp_v = jpn; jp_v <= jpx; jp_v++, jp_y++) {
	      ESL_DASSERT1((jp_v >= 0 && jp_v <= (jmax[v]-jmin[v])));
	      ESL_DASSERT1((jp_y >= 0 && jp_y <= (jmax[y]-jmin[y])));
	      dn = ESL_MAX(hd_min(cp9b, v, jp_v), hd_min(cp9b, y, jp_y));
	      dx = ESL_MIN(hd_max(cp9b, v, jp_v), hd_max(cp9b, y, jp_y));
	      dpn  = dn - hd_min(cp9b, v, jp_v);
	      dpx  = dx - hd_min(cp9b, v, jp_v);
	      dp_y = dn - hd_min(cp9b, y, jp_y);
	      
	      for (dp_v = dpn; dp_v <= dpx; dp_v++, dp_y++) { 
		ESL_DASSERT1((dp_v >= 0 && dp_v  <= (hd_max(cp9b, v, jp_v) - hd_min(cp9b, v, jp_v))));
		ESL_DASSERT1((dp_y >= 0 && dp_y  <= (hd_max(cp9b, y, jp_y) - hd_min(cp9b, y, jp_y))));
		if((sc = Lalpha[y][jp_y][dp_y]) > Lalpha[v][jp_v][dp_v]) {
		  Lalpha[v][jp_v][dp_v]   = sc;
		  Lyshadow[v][jp_v][dp_v] = yoffset + TRMODE_L_OFFSET;
		}
	      }
	    }
	  }
	  /* a couple of special considerations for d == 0 */
	  if(do_L_v) { 
	    jn = jmin[v];
	    jx = jmax[v];
	    jpn = jn - jmin[v];
	    jpx = jx - jmin[v];
	    for (jp_v = jpn; jp_v <= jpx; jp_v++) { 
	      /* an easy to overlook case: if d == 0, ensure L value is IMPOSSIBLE */
	      if(hd_min(cp9b, v, jp_v) == 0) { 
		Lalpha[v][jp_v][0] = IMPOSSIBLE;
		/* And another special case for BEGL_S states,
		 * reset shadow matrix values for d == 0 (which were
		 * initialized to USED_EL above), even though the score of
		 * these cells is impossible we may use them as a
		 * zero-length left half of a BIF_B subtree during
		 * construction of the parsetree.
		 */
		if(cm->sttype[v] == S_st) Lyshadow[v][jp_v][0] = USED_TRUNC_END; 
	      }
	    }
	  }
	  if(do_R_v && do_R_y) { 
	    jn = ESL_MAX(jmin[v], jmin[y]);
	    jx = ESL_MIN(jmax[v], jmax[y]);
	    jpn = jn - jmin[v];
	    jpx = jx - jmin[v];
	    jp_y = jn - jmin[y];
	    
	    for (jp_v = jpn; jp_v <= jpx; jp_v++, jp_y++) {
	      ESL_DASSERT1((jp_v >= 0 && jp_v <= (jmax[v]-jmin[v])));
	      ESL_DASSERT1((jp_y >= 0 && jp_y <= (jmax[y]-jmin[y])));
	      dn = ESL_MAX(hd_min(cp9b, v, jp_v), hd_min(cp9b, y, jp_y));
	      dx = ESL_MIN(hd_max(cp9b, v, jp_v), hd_max(cp9b, y, jp_y));
	      dpn  = dn - hd_min(cp9b, v, jp_v);
	      dpx  = dx - hd_min(cp9b, v, jp_v);
	      dp_y = dn - hd_min(cp9b, y, jp_y);
	      
	      for (dp_v = dpn; dp_v <= dpx; dp_v++, dp_y++) { 
		ESL_DASSERT1((dp_v >= 0 && dp_v  <= (hd_max(cp9b, v, jp_v) - hd_min(cp9b, v, jp_v))));
		ESL_DASSERT1((dp_y >= 0 && dp_y  <= (hd_max(cp9b, y, jp_y) - hd_min(cp9b, y, jp_y))));
		if((sc = Ralpha[y][jp_y][dp_y]) > Ralpha[v][jp_v][dp_v]) {
		  Ralpha[v][jp_v][dp_v]   = sc;
		  Ryshadow[v][jp_v][dp_v] = yoffset + TRMODE_R_OFFSET;
		}
	      }
	    }
	  }
	  /* a couple of special considerations for d == 0 */
	  if(do_R_v) { 
	    jn = jmin[v];
	    jx = jmax[v];
	    jpn = jn - jmin[v];
	    jpx = jx - jmin[v];
	    for (jp_v = jpn; jp_v <= jpx; jp_v++) { 
	      /* an easy to overlook case: if d == 0, ensure R value is IMPOSSIBLE */
	      if(hd_min(cp9b, v, jp_v) == 0) { 
		Ralpha[v][jp_v][0] = IMPOSSIBLE;
		/* And another special case for BEGL_S states,
		 * reset shadow matrix values for d == 0 (which were
		 * initialized to USED_EL above), even though the score of
		 * these cells is impossible we may use them as a
		 * zero-length left half of a BIF_B subtree during
		 * construction of the parsetree.
		 */
		if(cm->sttype[v] == S_st) Ryshadow[v][jp_v][0] = USED_TRUNC_END; 
	      }
	    }
	  }
	}
      }
      /* no emission score to add */
    } /* end of 'else if(cm->sttype[v] != B_st)' which is entered for S and D states */
    else { /* B_st */
      if(do_J_v || do_L_v || do_R_v || do_T_v) { 
	y = cm->cfirst[v]; /* left  subtree */
	z = cm->cnum[v];   /* right subtree */
	
	do_J_y = cp9b->Jvalid[y]           ? TRUE : FALSE;
	do_L_y = cp9b->Lvalid[y] && fill_L ? TRUE : FALSE;
	do_R_y = cp9b->Rvalid[y] && fill_R ? TRUE : FALSE;
	
	do_J_z = cp9b->Jvalid[z]           ? TRUE : FALSE;
	do_L_z = cp9b->Lvalid[z] && fill_L ? TRUE : FALSE;
	do_R_z = cp9b->Rvalid[z] && fill_R ? TRUE : FALSE;
	
	/* Any valid j must be within both state v and state z's j band 
	 * I think jmin[v] <= jmin[z] is guaranteed by the way bands are 
	 * constructed, but we'll check anyway. 
	 */
	jn = (jmin[v] > jmin[z]) ? jmin[v] : jmin[z];
	jx = (jmax[v] < jmax[z]) ? jmax[v] : jmax[z];
	/* the main j loop */
	/* For B states, inequalities (5) and (6) below reduce to two conditions
	 * that do not depend on k, because y (BEGL_S) starts at the same i as v:
	 * imin[y] <= i <= imax[y], with i = j-d+1, and k <= d - hd_dn[y], so the
	 * valid k for each (j,d) are the contiguous range kn..kxd computed below.
	 * Same k, in the same order, as before (brief 26_0821-236).
	 */
	int imin_y = cp9b->imin[y];
	int imax_y = cp9b->imax[y];
	int dn_y   = cp9b->hd_dn[y];  /* >= 0, y is not an E state */
	int hdn_z, kxd;
	ESL_DASSERT1((dn_y >= 0));
	for (j = jn; j <= jx; j++) { 
	  jp_v = j - jmin[v];
	  jp_y = j - jmin[y];
	  jp_z = j - jmin[z];
	  hdn_z = hd_min(cp9b, z, jp_z);
	  kn = ((j-jmax[y]) > (hd_min(cp9b, z, jp_z))) ? (j-jmax[y]) : hd_min(cp9b, z, jp_z);
          kn = ESL_MAX(kn, 0); /* kn must be non-negative, added with fix to bug i36 */
	  /* kn satisfies inequalities (1) and (3) (listed below)*/	
	  kx = ( jp_y       < (hd_max(cp9b, z, jp_z))) ?  jp_y       : hd_max(cp9b, z, jp_z);
	  /* kn satisfies inequalities (2) and (4) (listed below)*/	
	  i = j - hd_min(cp9b, v, jp_v) + 1;
	  for (d = hd_min(cp9b, v, jp_v); d <= hd_max(cp9b, v, jp_v); d++, i--) {
	    dp_v = d - hd_min(cp9b, v, jp_v);  /* d index for state v in alpha w/mem eff bands */
	    
	    /* Find the first k value that implies a valid cell in the {J,L,R} matrix y and z decks.
	     * This k must satisfy the following 6 inequalities (some may be redundant):
	     * (1) k >= j-jmax[y];
	     * (2) k <= j-jmin[y]; 
	     *     1 and 2 guarantee (j-k) is within state y's j band
	     *
	     * (3) k >= hdmin[z][j-jmin[z]];
	     * (4) k <= hdmax[z][j-jmin[z]]; 
	     *     3 and 4 guarantee k is within z's j=(j), d band
	     *
	     * (5) k >= d-hdmax[y][j-jmin[y]-k];
	     * (6) k <= d-hdmin[y][j-jmin[y]-k]; 
	     *     5 and 6 guarantee (d-k) is within state y's j=(j-k) d band
	     *
	     * kn and kx were set above (outside (for (dp_v...) loop) that
	     * satisfy 1-4 (b/c 1-4 are d-independent and k-independent)
	     * RHS of inequalities 5 and 6 are dependent on k, so we check
	     * for these within the next for loop.
	     *
	     * To update a cell in the T matrix with a sum of an R matrix value for y
	     * and a L matrix value for z, there are 2 additional inequalities to satisfy:
	     * (7) k != 0
	     * (8) k != d
	     * We ensure 7 and 8 in the loop below.
	     */
	    kxd = (j - d + 1 >= imin_y && j - d + 1 <= imax_y) ? ESL_MIN(kx, d - dn_y) : kn - 1;
	    for(k = kn; k <= kxd; k++) { 
	      ESL_DASSERT1(((k >= d - hd_max(cp9b, y, jp_y-k)) && k <= d - hd_min(cp9b, y, jp_y-k)));
	      {
		/* for current k, all 6 inequalities have been satisified 
		 * so we know the cells corresponding to the platonic 
		 * matrix cells alpha[v][j][d], alpha[y][j-k][d-k], and
		 * alpha[z][j][k] are all within the bands. These
		 * cells correspond to alpha[v][jp_v][dp_v], 
		 * alpha[y][jp_y-k][d-hdmin[jp_y-k]-k],
		 * and alpha[z][jp_z][k-hdmin[jp_z]];
		 */
		kp_z = k-hdn_z;
		dp_y = d-ESL_MAX(j-k-imax_y+1, dn_y); /* == d-hd_min(cp9b, y, jp_y-k) */
		if(do_J_v && do_J_y && do_J_z && 
		   (NOT_IMPOSSIBLE(Jalpha[y][jp_y-k][dp_y-k]) || d == k) && /* left  subtree is not-IMPOSSIBLE or IMPOSSIBLE w/length 0 (latter is ok b/c only emits contribute to score) */
		   (NOT_IMPOSSIBLE(Jalpha[z][jp_z][kp_z])     || k == 0) && /* right subtree is not-IMPOSSIBLE or IMPOSSIBLE w/length 0 (latter is ok b/c only emits contribute to score) */
		   (sc = FLogsum(Jalpha[y][jp_y-k][dp_y-k], Jalpha[z][jp_z][kp_z])) > Jalpha[v][jp_v][dp_v]) { 
		  Jalpha[v][jp_v][dp_v]   = sc;
		  Jkshadow[v][jp_v][dp_v] = k;
		}
		if(do_L_v && do_J_y && do_L_z &&
		   (NOT_IMPOSSIBLE(Jalpha[y][jp_y-k][dp_y-k]) || d == k) && /* left  subtree is not-IMPOSSIBLE or IMPOSSIBLE w/length 0 (latter is ok b/c only emits contribute to score) */
		   (NOT_IMPOSSIBLE(Lalpha[z][jp_z][kp_z])     || k == 0) && /* right subtree is not-IMPOSSIBLE or IMPOSSIBLE w/length 0 (latter is ok b/c only emits contribute to score) */
		   (sc = FLogsum(Jalpha[y][jp_y-k][dp_y-k], Lalpha[z][jp_z][kp_z])) > Lalpha[v][jp_v][dp_v]) { 
		  Lalpha[v][jp_v][dp_v]   = sc;
		  Lkshadow[v][jp_v][dp_v] = k;
		}
		if(do_R_v && do_R_y && do_J_z &&
		   (NOT_IMPOSSIBLE(Ralpha[y][jp_y-k][dp_y-k]) || d == k) && /* left  subtree is not-IMPOSSIBLE or IMPOSSIBLE w/length 0 (latter is ok b/c only emits contribute to score) */
		   (NOT_IMPOSSIBLE(Jalpha[z][jp_z][kp_z])     || k == 0) && /* right subtree is not-IMPOSSIBLE or IMPOSSIBLE w/length 0 (latter is ok b/c only emits contribute to score) */
		   (sc = FLogsum(Ralpha[y][jp_y-k][dp_y-k], Jalpha[z][jp_z][kp_z])) > Ralpha[v][jp_v][dp_v]) { 
		  Ralpha[v][jp_v][dp_v]   = sc;
		  Rkshadow[v][jp_v][dp_v] = k;
		}
		if((k != 0) && (k != d)) { /* special boundary case for T matrix */
		  if(do_T_v && do_R_y && do_L_z &&
		     (NOT_IMPOSSIBLE(Ralpha[y][jp_y-k][dp_y-k])) &&  /* left  subtree is not-IMPOSSIBLE (no check for 'd==k' b/c of special T mx boundary case (see 3 lines up)) */
		     (NOT_IMPOSSIBLE(Lalpha[z][jp_z][kp_z]))      && /* right subtree is not-IMPOSSIBLE (no check for 'k==0' b/c of special T mx boundary case (see 3 lines up)) */
		     (sc = FLogsum(Ralpha[y][jp_y-k][dp_y-k], Lalpha[z][jp_z][kp_z])) > Talpha[v][jp_v][dp_v]) { 
		    Talpha[v][jp_v][dp_v]   = sc;
		    Tkshadow[v][jp_v][dp_v] = k;
		  }
		}
	      }
	    }
	  }
	}
      }
      /* two additional special cases in trCYK (these are not in standard CYK).
       * we do these in their own for(j.. { for(d.. { } } loops b/c one 
       * is independent of z, the other of y, unlike the above loop which is dependent 
       * on both.
       */
      if(do_L_v && (do_J_y || do_L_y)) { 
	jn = ESL_MAX(jmin[v], jmin[y]);
	jx = ESL_MIN(jmax[v], jmax[y]);
	for (j = jn; j <= jx; j++) { 
	  jp_v = j - jmin[v];
	  jp_y = j - jmin[y];
	  ESL_DASSERT1((j >= jmin[v] && j <= jmax[v]));
	  ESL_DASSERT1((j >= jmin[y] && j <= jmax[y]));
	  dn = ESL_MAX(hd_min(cp9b, v, jp_v), hd_min(cp9b, y, jp_y));
	  dx = ESL_MIN(hd_max(cp9b, v, jp_v), hd_max(cp9b, y, jp_y));
	  for(d = dn; d <= dx; d++) { 
	    dp_v = d - hd_min(cp9b, v, jp_v);
	    dp_y = d - hd_min(cp9b, y, jp_y);
	    ESL_DASSERT1((d >= hd_min(cp9b, v, jp_v) && d <= hd_max(cp9b, v, jp_v)));
	    ESL_DASSERT1((d >= hd_min(cp9b, y, jp_y) && d <= hd_max(cp9b, y, jp_y)));
	    if(do_J_y && (sc = Jalpha[y][jp_y][dp_y]) > Lalpha[v][jp_v][dp_v]) { 
	      Lalpha[v][jp_v][dp_v]   = sc;
	      Lkshadow[v][jp_v][dp_v] = 0; /* k == 0 for this case, full sequence is on left */
	      Lkmode[v][jp_v][dp_v]   = TRMODE_J;
	    }
	    if(do_L_y && (sc = Lalpha[y][jp_y][dp_y]) > Lalpha[v][jp_v][dp_v]) { 
	      Lalpha[v][jp_v][dp_v]   = sc;
	      Lkshadow[v][jp_v][dp_v] = 0; /* k == 0 for this case, full sequence is on left */
	      Lkmode[v][jp_v][dp_v]   = TRMODE_L;
	    }
	  }
	}
      }
      if(do_R_v && (do_J_z || do_R_z)) { 
	jn = ESL_MAX(jmin[v], jmin[z]);
	jx = ESL_MIN(jmax[v], jmax[z]);
	for (j = jn; j <= jx; j++) { 
	  jp_v = j - jmin[v];
	  jp_z = j - jmin[z];
	  ESL_DASSERT1((j >= jmin[v] && j <= jmax[v]));
	  ESL_DASSERT1((j >= jmin[z] && j <= jmax[z]));
	  dn = ESL_MAX(hd_min(cp9b, v, jp_v), hd_min(cp9b, z, jp_z));
	  dx = ESL_MIN(hd_max(cp9b, v, jp_v), hd_max(cp9b, z, jp_z));
	  for(d = dn; d <= dx; d++) { 
	    dp_v = d - hd_min(cp9b, v, jp_v);
	    dp_z = d - hd_min(cp9b, z, jp_z);
	    ESL_DASSERT1((d >= hd_min(cp9b, v, jp_v) && d <= hd_max(cp9b, v, jp_v)));
	    ESL_DASSERT1((d >= hd_min(cp9b, z, jp_z) && d <= hd_max(cp9b, z, jp_z)));
	    if(do_J_z && (sc = Jalpha[z][jp_z][dp_z]) > Ralpha[v][jp_v][dp_v]) { 
	      Ralpha[v][jp_v][dp_v]   = sc;
	      Rkshadow[v][jp_v][dp_v] = d; /* k == d for this case, full sequence is on right */
	      Rkmode[v][jp_v][dp_v]   = TRMODE_J;
	    }
	    if(do_R_z && (sc = Ralpha[z][jp_z][dp_z]) > Ralpha[v][jp_v][dp_v]) { 
	      Ralpha[v][jp_v][dp_v]   = sc;
	      Rkshadow[v][jp_v][dp_v] = d; /* k == d for this case, full sequence is on right */
	      Rkmode[v][jp_v][dp_v]   = TRMODE_R;
	    }
	  }
	}
      }
    } /* end of 'else' that is entered if v is a B st */

    /* Now handle from ROOT_S, state 0. So far we haven't touched
     * the {J,L,R,T}alpha[0] decks at all since initialization and here 
     * we'll only update at most 1 cell in each, the one pertaining
     * to a full alignment [0][L][L]. 
     * 
     * In truncated alignment the only way out of ROOT_S in local or
     * global mode is via a 'truncated begin' with a score (penalty)
     * from cm->trp into any emitting state. The penalty was
     * calculated in cm_tr_penalties_Create() and differs depending on
     * whether we are in local or global mode and the value of
     * 'pty_idx' which was passed in.
     *
     * Since we're in OptAcc alignment we don't assess the
     * penalty but we still need to know if it's non-IMPOSSIBLE,
     * to know which states we're allowed to do a truncated
     * begin into.
     */
    if(L >= jmin[v] && L <= jmax[v]) { 
      jp_v = L - jmin[v];
      Lp   = L - hd_min(cp9b, v, jp_v);
      if(L >= hd_min(cp9b, v, jp_v) && L <= hd_max(cp9b, v, jp_v)) {
	/* If we get here alpha[v][jp_v][Lp] and alpha[0][jp_0][Lp_0]
	 * are valid cells in the banded alpha matrix, corresponding to 
	 * alpha[v][L][L] and alpha[0][L][L] in the platonic matrix.
	 * (We've already made sure alpha[0][jp_0][Lp_0] was valid 
	 * at the beginning of the function.)
	 */
	trpenalty = have_el ? cm->trp->l_ptyAA[pty_idx][v] : cm->trp->g_ptyAA[pty_idx][v];
	if(NOT_IMPOSSIBLE(trpenalty)) { 
	  if(preset_mode == TRMODE_J && do_J_v) {
	    if(Jalpha[v][jp_v][Lp] > Jalpha[0][jp_0][Lp_0]) { 
	      Jalpha[0][jp_0][Lp_0] = Jalpha[v][jp_v][Lp];
	      b = v;
	    }
	  }
	  if(preset_mode == TRMODE_L && do_L_v) {
	    if(Lalpha[v][jp_v][Lp] > Lalpha[0][jp_0][Lp_0]) { 
	      Lalpha[0][jp_0][Lp_0] = Lalpha[v][jp_v][Lp];
	      b = v;
	    }
	  }
	  if(preset_mode == TRMODE_R && do_R_v) {
	    if(Ralpha[v][jp_v][Lp] > Ralpha[0][jp_0][Lp_0]) { 
	      Ralpha[0][jp_0][Lp_0] = Ralpha[v][jp_v][Lp];
	      b = v;
	    }
	  }
	  if(preset_mode == TRMODE_T && do_T_v && cm->sttype[v] == B_st) {
	    if(Talpha[v][jp_v][Lp] > Talpha[0][jp_0][Lp_0]) { 
	      Talpha[0][jp_0][Lp_0] = Talpha[v][jp_v][Lp];
	      b = v;
	    }
	  }
	}
      }
    }
  } /* end loop for (v = cm->M-1; v > 0; v--) */

  /* all valid alignments must use a truncated begin */
  if (          cp9b->Jvalid[0]) Jyshadow[0][jp_0][Lp_0] = USED_TRUNC_BEGIN; 
  if (fill_L && cp9b->Lvalid[0]) Lyshadow[0][jp_0][Lp_0] = USED_TRUNC_BEGIN; 
  if (fill_R && cp9b->Rvalid[0]) Ryshadow[0][jp_0][Lp_0] = USED_TRUNC_BEGIN; 
  /* Tyshadow[0] doesn't exist, caller must know how to deal */

  if (preset_mode == TRMODE_J) sc = Jalpha[0][jp_0][Lp_0]; 
  if (preset_mode == TRMODE_L) sc = Lalpha[0][jp_0][Lp_0]; 
  if (preset_mode == TRMODE_R) sc = Ralpha[0][jp_0][Lp_0]; 
  if (preset_mode == TRMODE_T) sc = Talpha[0][jp_0][Lp_0]; 

  /* convert sc, a log probability, into the average posterior probability of all L aligned residues */
  pp = sreEXP2(sc) / (float) L;

#if eslDEBUGLEVEL >= 2
  /* Uncomment to dump matrix to file. Careful...this could be very large. */
  /* FILE *fp1; fp1 = fopen("tmp.tru_oahbmx", "w");   cm_tr_hb_mx_Dump(fp1, mx, preset_mode, TRUE); fclose(fp1); */
  /* FILE *fp2; fp2 = fopen("tmp.tru_oahbshmx", "w"); cm_tr_hb_shadow_mx_Dump(fp2, cm, shmx, preset_mode, TRUE); fclose(fp2); */
#endif

  if(ret_b  != NULL) *ret_b  = b;    
  if(ret_pp != NULL) *ret_pp = pp;

  free(vhdnA); vhdnA = NULL;
  free(vhdxA); vhdxA = NULL;
  free(JilscA); free(LilscA); free(JilshA); free(LilshA);
  free(yvalidA);

  ESL_DPRINTF1(("#DEBUG: cm_TrOptAccAlignHB() return pp: %f\n", pp));
  return eslOK;

 ERROR:
  if(vhdnA != NULL) free(vhdnA);
  if(vhdxA != NULL) free(vhdxA);
  if(JilscA != NULL) free(JilscA);
  if(LilscA != NULL) free(LilscA);
  if(JilshA != NULL) free(JilshA);
  if(LilshA != NULL) free(LilshA);
  ESL_FAIL(status, errbuf, "out of memory");
  return status; /* NEVERREACHED */
}

/* Function: cm_TrCYKOutsideAlign()
 * Date:     EPN, Wed Sep 14 14:20:20 2011
 *
 * Purpose:  Run the outside TrCYK algorithm on a target sequence.
 *           Non-banded version. See cm_TrCYKOutsideAlignHB() for
 *           the HMM banded version. The full target sequence
 *           1..L is aligned. 
 * 
 *           Very similar to cm_TrOutsideAlign() but calculates
 *           beta[v][j][d]: log probability of the most likely parse
 *           that emits 1..i-1 and j+1..L and passes through v at j,d
 *           (where i = j-d+1) instead of the log of the summed
 *           probability of all such parses. This means max operations
 *           are used instead of logsums.
 *
 *           Meaning of cells:
 *
 *           Jbeta[v][j][d]: log prob of the most likely parse that
 *                           emits 1..i-1 and j+1..L and passes through 
 *                           v in Joint marginal mode at j,d.
 *           Lbeta[v][j][d]: log prob of the most likely parse that
 *                           emits 1..i-1 and j+1..L and passes through
 *                           v in Left marginal mode at j,d.
 *           Rbeta[v][j][d]: log prob of the most likely parse that
 *                           emits 1..i-1 and j+1..L and passes through 
 *                           v in Right marginal mode at j,d.
 *
 *           This function complements cm_TrCYKInsideAlign() but is
 *           mainly useful for testing and reference. It can be used
 *           with do_check=TRUE to verify that the implementation of
 *           CYKTrInside and CYKTrOutside are consistent.  Because the
 *           structure of CYKTrInside and TrInside, and CYKTrOutside
 *           and TrOutside are so similar and the CYK variants are
 *           easier to debug (because only the optimal parsetree is
 *           considered instead of all possible parsetrees) this
 *           function can be useful for finding bugs in Outside.  It
 *           is currently not hooked up to any of the main Infernal
 *           programs.
 *
 * Args:     cm          - the model
 *           errbuf      - char buffer for reporting errors
 *           dsq         - the digitized sequence
 *           L           - length of the dsq to align
 *           size_limit  - max number of Mb for DP matrix, if matrix is bigger return eslERANGE 
 *           do_check    - TRUE to attempt to check 
 *           preset_mode - TRMODE_J, TRMODE_L, TRMODE_R, or TRMODE_T, the pre-determined
 *                         alignment mode, we'll only allow alignments in this mode.
 *           pass_idx    - pipeline pass index, indicates what truncation penalty to use
 *           mx          - the dp matrix, grown and filled here
 *           inscyk_mx   - the pre-filled dp matrix from the CYK Inside calculation 
 *                         (performed by cm_CYKInsideAlign(), required)
 *
 * Returns:  <eslOK> on success.
 *
 * Throws:   <eslERANGE> if required CM_TR_HB_MX size exceeds <size_limit>
 *           <eslEMEM>   if we run out of memory
 *           <eslFAIL>   if <do_check>==TRUE and we fail a test
 */
int
cm_TrCYKOutsideAlign(CM_t *cm, char *errbuf, ESL_DSQ *dsq, int L, float size_limit, char preset_mode, int pass_idx, int do_check, CM_TR_MX *mx, CM_TR_MX *inscyk_mx)
{
  int      status;
  int      v,y,z;	       /* indices for states */
  float    Jsc,Lsc,Rsc,Tsc;    /* a temporary variable holding a float score */
  int      j,d,i,k;	       /* indices in sequence dimensions */
  float    optsc;              /* the optimal score from the Inside matrix */
  float    escore;	       /* an emission score, tmp variable */
  int      voffset;	       /* index of v in t_v(y) transition scores */
  int      sd;                 /* StateDelta(cm->sttype[y]) */
  int      sdl;                /* StateLeftDelta(cm->sttype[y] */
  int      sdr;                /* StateRightDelta(cm->sttype[y] */

  /* variables used only if do_check */
  int      fail1_flag = FALSE; /* set to TRUE if do_check and we see a problem in check 1 */
  int      fail2_flag = FALSE; /* set to TRUE if do_check and we see a problem in check 2 */
  int      vmax;               /* i, offset in the matrix */
  float    tol;                /* tolerance for differences in bit scores */
  int     *optseen = NULL;     /* [1..i..L] TRUE is residue i is accounted for in optimal parse */

  /* other variables used in truncated version, but not standard version (not in cm_CYKOutsideAlign()) */
  int      fill_L, fill_R, fill_T; /* must we fill in the L, R, and T matrices? */
  int      pty_idx;                /* index for truncation penalty, determined by pass_idx */
  float    trpenalty;              /* truncation penalty, differs based on pty_idx and if we're local or global */

  /* DP matrix variables */
  float ***Jbeta   = mx->Jdp;     /* pointer to the outside Jbeta DP matrix */
  float ***Lbeta   = mx->Ldp;     /* pointer to the outside Lbeta DP matrix */
  float ***Rbeta   = mx->Rdp;     /* pointer to the outside Rbeta DP matrix */
  float ***Tbeta   = mx->Tdp;     /* pointer to the outside Tbeta DP matrix */

  float ***Jalpha  = inscyk_mx->Jdp; /* pointer to the precalc'ed inside Jalpha DP matrix */
  float ***Lalpha  = inscyk_mx->Ldp; /* pointer to the precalc'ed inside Lalpha DP matrix */
  float ***Ralpha  = inscyk_mx->Rdp; /* pointer to the precalc'ed inside Ralpha DP matrix */
  float ***Talpha  = inscyk_mx->Tdp; /* pointer to the precalc'ed inside Talpha DP matrix, only used to possibly get optsc */

  /* Allocations and initializations */

  /* Determine which matrices we need to fill in, based on <preset_mode> */
  if (preset_mode != TRMODE_J && preset_mode != TRMODE_L && preset_mode != TRMODE_R && preset_mode != TRMODE_T) ESL_FAIL(eslEINVAL, errbuf, "cm_TrCYKOutsideAlign(): preset_mode is not J, L, R, or T");
  if((status = cm_TrFillFromMode(preset_mode, &fill_L, &fill_R, &fill_T)) != eslOK) ESL_FAIL(status, errbuf, "cm_TrCYKOutsideAlign(), bogus mode: %d", preset_mode);

  /* Determine the truncation penalty index, from the pass_idx */
  if((pty_idx = cm_tr_penalties_IdxForPass(pass_idx)) == -1) ESL_FAIL(eslEINCOMPAT, errbuf, "cm_TrCYKOussideAlign(), unexpected pass idx: %d", pass_idx);

  /* grow the matrices based on the current sequence and bands */
  if((status = cm_tr_mx_GrowTo(cm, mx, errbuf, L, size_limit)) != eslOK) return status;

  /* initialize all cells of the matrix to IMPOSSIBLE */
  if(mx->Jncells_valid > 0)           esl_vec_FSet(mx->Jdp_mem, mx->Jncells_valid, IMPOSSIBLE);
  if(mx->Lncells_valid > 0 && fill_L) esl_vec_FSet(mx->Ldp_mem, mx->Lncells_valid, IMPOSSIBLE);
  if(mx->Rncells_valid > 0 && fill_R) esl_vec_FSet(mx->Rdp_mem, mx->Rncells_valid, IMPOSSIBLE);
  if(mx->Tncells_valid > 0 && fill_T) esl_vec_FSet(mx->Tdp_mem, mx->Tncells_valid, IMPOSSIBLE); 

  /* initialize cells in the special ROOT_S deck corresponding to full sequence alignments to 0.0 */
  if     (preset_mode == TRMODE_J) Jbeta[0][L][L] = 0.; /* a full Joint    alignment is outside this cell */
  else if(preset_mode == TRMODE_L) Lbeta[0][L][L] = 0.; /* a full Left     alignment is outside this cell */
  else if(preset_mode == TRMODE_R) Rbeta[0][L][L] = 0.; /* a full Right    alignment is outside this cell */
  else if(preset_mode == TRMODE_T) Tbeta[0][L][L] = 0.; /* a full Terminal alignment is outside this cell */
  else ESL_FAIL(eslEINVAL, errbuf, "cm_TrCYKOutsideAlign() preset_mode %d is invalid", preset_mode);

  /* set cells corresponding to legal truncated begin entry states to
   * the appropriate penalty. In truncated alignment the only way out
   * of ROOT_S in local or global mode is via a 'truncated begin' with
   * a score (penalty) from cm->trp into any emitting state. The
   * penalty was calculated in cm_tr_penalties_Create() and differs
   * depending on whether we are in local or global mode and the value
   * of 'pty_idx' which was passed in.
   */
  for(v = 0; v < cm->M; v++) { 
    trpenalty = (cm->flags & CMH_LOCAL_BEGIN) ? cm->trp->l_ptyAA[pty_idx][v] : cm->trp->g_ptyAA[pty_idx][v];
    if(NOT_IMPOSSIBLE(trpenalty)) { 
      if(preset_mode == TRMODE_J) Jbeta[v][L][L] = trpenalty; /* a full Joint alignment is outside this cell */ 
      if(preset_mode == TRMODE_L) Lbeta[v][L][L] = trpenalty; /* a full Left  alignment is outside this cell */
      if(preset_mode == TRMODE_R) Rbeta[v][L][L] = trpenalty; /* a full Right alignment is outside this cell */
      if(preset_mode == TRMODE_T && cm->sttype[v] == B_st) { 
	Tbeta[v][L][L] = trpenalty; /* a full Terminal alignment is outside this cell */
      }
    }
  }

  /* main loop down through the decks */
  for (v = 1; v < cm->M; v++) { /* start at state 1 because we set all values for ROOT_S state 0 above */
    if(! StateIsDetached(cm, v)) { 
      sd  = StateDelta(cm->sttype[v]);
      sdr = StateRightDelta(cm->sttype[v]);

      if (cm->stid[v] == BEGL_S) { /* BEGL_S */
	y = cm->plast[v];	/* the parent bifurcation    */
	z = cm->cnum[y];	/* the other (right) S state */
	for(j = 0; j <= L; j++) { 
	  for (d = 0; d <= j; d++) {
	    for (k = 0; k <= (L-j); k++) {
	      Jbeta[v][j][d] = ESL_MAX(Jbeta[v][j][d], Jbeta[y][j+k][d+k] + Jalpha[z][j+k][k]); /* A */
	      if(fill_L) { 
		Jbeta[v][j][d] = ESL_MAX(Jbeta[v][j][d], Lbeta[y][j+k][d+k] + Lalpha[z][j+k][k]); /* B */
	      }
	      if(fill_R) {
		Rbeta[v][j][d] = ESL_MAX(Rbeta[v][j][d], Rbeta[y][j+k][d+k] + Jalpha[z][j+k][k]); /* C */
		if(fill_T && fill_L && d == j && (j+k) == L) { 
		  Rbeta[v][j][d] = ESL_MAX(Rbeta[v][j][d], Tbeta[y][j+k][d+k] + Lalpha[z][j+k][k]); /* D */
		  /* Note: Tbeta[y][j+k==L][d+k==L] will be 0.0 or
		   * IMPOSSIBLE because it was initialized that
		   * way. That T cell includes the full target 1..L
		   * (any valid T alignment must because we must
		   * account for the full target) rooted at a B state,
		   * and a transition from that B state to this BEGL_S
		   * is always probability 1.0.
		   */
		}
	      }
	    } /* end of for k loop */
	    if(fill_L) { 
	      Jbeta[v][j][d] = ESL_MAX(Jbeta[v][j][d], Lbeta[y][j][d]); /* entire sequence on left, no sequence on right, k == 0 */
	      Lbeta[v][j][d] = ESL_MAX(Lbeta[v][j][d], Lbeta[y][j][d]); /* entire sequence on left, no sequence on right, k == 0 */
	    }
	  }
	}
      } /* end of 'if (cm->stid[v] == BEGL_S */
      else if (cm->stid[v] == BEGR_S) {
	y = cm->plast[v];	  /* the parent bifurcation    */
	z = cm->cfirst[y];  /* the other (left) S state  */
	for(j = 0; j <= L; j++) { 
	  for (d = 0; d <= j; d++) {
	    i = j-d+1;
	    for (k = 0; k <= (j-d); k++) {
	      Jbeta[v][j][d] = ESL_MAX(Jbeta[v][j][d], Jbeta[y][j][d+k] + Jalpha[z][j-d][k]); /* A */
	      if(fill_R) { 
		Jbeta[v][j][d] = ESL_MAX(Jbeta[v][j][d], Rbeta[y][j][d+k] + Ralpha[z][j-d][k]); /* C */
	      }
	      if(fill_L) { 
		Lbeta[v][j][d] = ESL_MAX(Lbeta[v][j][d], Lbeta[y][j][d+k] + Jalpha[z][j-d][k]); /* B */
		if(fill_T && fill_R && k == (i-1) && j == L) { 
		  Lbeta[v][j][d] = ESL_MAX(Lbeta[v][j][d], Tbeta[y][j][d+k] + Ralpha[z][j-d][k]); /* D */
		  /* Note: Tbeta[y][j==L][d+k==L] will be 0.0 or
		   * IMPOSSIBLE because it was initialized that
		   * way. That T cell includes the full target 1..L (any
		   * valid T alignment must because we must account for
		   * the full target) rooted at a B state, and a
		   * transition from that B state to this BEGR_S is
		   * always probability 1.0.
		   */
		}
	      }
	    }
	    if(fill_R) { 
	      Jbeta[v][j][d] = ESL_MAX(Jbeta[v][j][d], Rbeta[y][j][d]); /* entire sequence on right, no sequence on left, k == 0 */
	      Rbeta[v][j][d] = ESL_MAX(Rbeta[v][j][d], Rbeta[y][j][d]); /* entire sequence on right, no sequence on left, k == 0 */
	    }
	  }
	}
      } /* end of 'else if (cm->stid[v] == BEGR_S */
      else { /* (cm->sttype[v] != BEGL_S && cm->sttype[v] != BEGR_S */ 
	for (j = L; j >= 0; j--) {
	  i = 1;
	  for (d = j; d >= 0; d--, i++) {
	    for (y = cm->plast[v]; y > cm->plast[v]-cm->pnum[v]; y--) {
	      /* mind the following sneaky if statement: in truncated
	       * aln, the only way out of state 0 is through a
	       * truncated begin, which we handled above (search for
	       * 'trpenalty'). If we're in local mode transitions out
	       * of 0 will have IMPOSSIBLE scores, but NOT if we're in
	       * glocal mode, so we need this 'if'.
	       */
	      if(y != 0) { 
		voffset = v - cm->cfirst[y]; /* gotta calculate the transition score index for t_y(v) */
		sd  = StateDelta(cm->sttype[y]);
		sdl = StateLeftDelta(cm->sttype[y]);
		sdr = StateRightDelta(cm->sttype[y]);
		switch(cm->sttype[y]) {
		case MP_st: 
		  if(j != L && d != j) { 
		    escore = cm->oesc[y][dsq[i-1]*cm->abc->Kp+dsq[j+1]];
		    Jbeta[v][j][d] = ESL_MAX(Jbeta[v][j][d], Jbeta[y][j+sdr][d+sd] + cm->tsc[y][voffset] + escore);
		  }
		  if(fill_L && j == L && d != j) { /* only allow transition from L if we haven't emitted any residues rightwise (j==L) */
		    escore = cm->lmesc[y][dsq[i-1]];
		    Jbeta[v][j][d] = ESL_MAX(Jbeta[v][j][d], Lbeta[y][j][d+sdl] + cm->tsc[y][voffset] + escore);
		    Lbeta[v][j][d] = ESL_MAX(Lbeta[v][j][d], Lbeta[y][j][d+sdl] + cm->tsc[y][voffset] + escore);
		  }
		  if(fill_R && i == 1 && j != L) { /* only allow transition from R if we haven't emitted any residues leftwise (i==1) */
		    escore = cm->rmesc[y][dsq[j+1]];
		    Jbeta[v][j][d] = ESL_MAX(Jbeta[v][j][d], Rbeta[y][j+sdr][d+sdr] + cm->tsc[y][voffset] + escore);
		    Rbeta[v][j][d] = ESL_MAX(Rbeta[v][j][d], Rbeta[y][j+sdr][d+sdr] + cm->tsc[y][voffset] + escore);
		  }
		  break;
		case ML_st:
		case IL_st: 
		  if (d != j) { 
		    escore = cm->oesc[y][dsq[i-1]];
		    Jbeta[v][j][d]            = ESL_MAX(Jbeta[v][j][d], Jbeta[y][j][d+sd] + cm->tsc[y][voffset] + escore);
		    if(fill_L) Lbeta[v][j][d] = ESL_MAX(Lbeta[v][j][d], Lbeta[y][j][d+sd] + cm->tsc[y][voffset] + escore);
		  }
		  if(fill_R && i == 1 && /* only allow transition from R if we're emitting first residue 1 from y  */
		     v != y) {           /* will only happen if v == IL, we don't allow silent self transitions from IL->IL */
		    Jbeta[v][j][d] = ESL_MAX(Jbeta[v][j][d], Rbeta[y][j][d] + cm->tsc[y][voffset]);
		    Rbeta[v][j][d] = ESL_MAX(Rbeta[v][j][d], Rbeta[y][j][d] + cm->tsc[y][voffset]);
		  }
		  break;
		case MR_st:
		case IR_st:
		  if (j != L) { 
		    escore = cm->oesc[y][dsq[j+1]];
		    Jbeta[v][j][d]            = ESL_MAX(Jbeta[v][j][d], Jbeta[y][j+sdr][d+sd] + cm->tsc[y][voffset] + escore);
		    if(fill_R) Rbeta[v][j][d] = ESL_MAX(Rbeta[v][j][d], Rbeta[y][j+sdr][d+sd] + cm->tsc[y][voffset] + escore);
		  }
		  if(fill_L && j == L && /* only allow transition from L if we're emitting final residue L from y */ 
		     v != y) {           /* will only happen if v == IR, we don't allow silent self transitions from IR->IR */
		    Jbeta[v][j][d] = ESL_MAX(Jbeta[v][j][d], Lbeta[y][j][d] + cm->tsc[y][voffset]);
		    Lbeta[v][j][d] = ESL_MAX(Lbeta[v][j][d], Lbeta[y][j][d] + cm->tsc[y][voffset]);
		  }
		  break;
		case S_st:
		case E_st:
		case D_st:
		  Jbeta[v][j][d]            = ESL_MAX(Jbeta[v][j][d], Jbeta[y][j][d] + cm->tsc[y][voffset]);
		  if(fill_L) Lbeta[v][j][d] = ESL_MAX(Lbeta[v][j][d], Lbeta[y][j][d] + cm->tsc[y][voffset]);
		  if(fill_R) Rbeta[v][j][d] = ESL_MAX(Rbeta[v][j][d], Rbeta[y][j][d] + cm->tsc[y][voffset]);
		  break;
		} /* end of switch(cm->sttype[y] */  
	      } /* end of sneaky if y != 0 */
	    } /* ends for loop over parent states. we now know beta[v][j][d] for this d */
	    if (Jbeta[v][j][d] < IMPOSSIBLE) Jbeta[v][j][d] = IMPOSSIBLE;
	  } /* ends loop over d. We know all beta[v][j][d] in this row j and state v */
	} /* end loop over j. We know beta for this whole state */
      } /* end of 'else' (if cm->sttype[v] != BEGL_S, BEGR_S) */
    } /* end of 'if(! StateIsDetached(cm, v))' */
    /* we're done calculating deck v for everything but local ends */

    /* deal with local alignment end transitions v->EL J matrix only (EL = deck at M.) */
    if ((cm->flags & CMH_LOCAL_END) && NOT_IMPOSSIBLE(cm->endsc[v])) {
      sd  = StateDelta(cm->sttype[v]);      /* note sd  is for state v */
      sdl = StateLeftDelta(cm->sttype[v]);  /* note sdl is for state v */
      sdr = StateRightDelta(cm->sttype[v]); /* note sdr is for state v */
      
      for (j = 0; j <= L; j++) { 
	for (d = 0; d <= j; d++) {
	  i = j-d+1;
	  switch (cm->sttype[v]) {
	  case MP_st: 
	    if (j != L && d != j) { 
	      escore = cm->oesc[v][dsq[i-1]*cm->abc->Kp+dsq[j+1]];
	      Jbeta[cm->M][j][d] = ESL_MAX(Jbeta[cm->M][j][d], (Jbeta[v][j+sdr][d+sd] + cm->endsc[v] + escore));
	    }
	    if(fill_L && j == L && d != j) { /* only allow transition from L if we haven't emitted any residues rightwise (j==L) */
	      escore = cm->lmesc[v][dsq[i-1]];
	      Lbeta[cm->M][j][d] = ESL_MAX(Lbeta[cm->M][j][d], (Lbeta[v][j][d+sdl] + cm->endsc[v] + escore));
	    }
	    if(fill_R && i == 1 && j != L) { /* only allow transition from R if we haven't emitted any residues leftwise (i==1) */
	      escore = cm->rmesc[v][dsq[j+1]];
	      Rbeta[cm->M][j][d] = ESL_MAX(Rbeta[cm->M][j][d], (Rbeta[v][j+sdr][d+sdr] + cm->endsc[v] + escore));
	    }
	    break;
	  case ML_st:
	  case IL_st:
	    if (d != j) { 
	      escore = cm->oesc[v][dsq[i-1]];
	      Jbeta[cm->M][j][d]            = ESL_MAX(Jbeta[cm->M][j][d], (Jbeta[v][j][d+sd] + cm->endsc[v] + escore));
	      if(fill_L) Lbeta[cm->M][j][d] = ESL_MAX(Lbeta[cm->M][j][d], (Lbeta[v][j][d+sd] + cm->endsc[v] + escore));
	    }
	    if(fill_R && i == 1) { /* only allow transition from R if we haven't emitted any residues leftwise (i == 1) */
	      Rbeta[cm->M][j][d] = ESL_MAX(Rbeta[cm->M][j][d], Rbeta[v][j][d] + cm->endsc[v]);
	    }
	    break;
	  case MR_st:
	  case IR_st:
	    if(j != L) { 
	      escore = cm->oesc[v][dsq[j+1]];
	      Jbeta[cm->M][j][d]            = ESL_MAX(Jbeta[cm->M][j][d], (Jbeta[v][j+sdr][d+sd] + cm->endsc[v] + escore));
	      if(fill_R) Rbeta[cm->M][j][d] = ESL_MAX(Rbeta[cm->M][j][d], (Rbeta[v][j+sdr][d+sd] + cm->endsc[v] + escore));
	    }
	    if(fill_L && j == L) { /* only allow transition from L if we haven't emitted any residues rightwise (j == L) */
	      Lbeta[cm->M][j][d] = ESL_MAX(Lbeta[cm->M][j][d], Lbeta[v][j][d] + cm->endsc[v]);
	    }
	    break;
	  case S_st:
	  case D_st:
	  case E_st:
	    Jbeta[cm->M][j][d]            = ESL_MAX(Jbeta[cm->M][j][d], (Jbeta[v][j+sdr][d+sd] + cm->endsc[v]));
	    if(fill_L) Lbeta[cm->M][j][d] = ESL_MAX(Lbeta[cm->M][j][d], (Lbeta[v][j+sdr][d+sd] + cm->endsc[v]));
	    if(fill_R) Rbeta[cm->M][j][d] = ESL_MAX(Rbeta[cm->M][j][d], (Rbeta[v][j+sdr][d+sd] + cm->endsc[v]));
	    break;
	  }
	}
      }
    }
  }
  /* Deal with last step needed for local alignment 
   * w.r.t. ends: left-emitting, EL->EL transitions. (EL = deck at M.)
   */
  if (cm->flags & CMH_LOCAL_END) {
    for (j = L; j > 0; j--) { /* careful w/ boundary here */
      for (d = j-1; d >= 0; d--) { /* careful w/ boundary here */
	Jbeta[cm->M][j][d]            = ESL_MAX(Jbeta[cm->M][j][d], Jbeta[cm->M][j][d+1] + cm->el_selfsc);
	if(fill_L) Lbeta[cm->M][j][d] = ESL_MAX(Lbeta[cm->M][j][d], Lbeta[cm->M][j][d+1] + cm->el_selfsc);
	if(fill_R) Rbeta[cm->M][j][d] = ESL_MAX(Rbeta[cm->M][j][d], Rbeta[cm->M][j][d+1] + cm->el_selfsc);
      }
    }
  }

  fail1_flag = FALSE;
  fail2_flag = FALSE;
  if(do_check) { 
    /* Check for consistency between the Inside alpha matrix and the
     * Outside beta matrix. we assume the Inside CYK parse score
     * (optsc) is the optimal score, so for all v,j,d:
     * 
     * Jalpha[v][j][d] + Jbeta[v][j][d] <= optsc
     * Lalpha[v][j][d] + Lbeta[v][j][d] <= optsc
     * Ralpha[v][j][d] + Rbeta[v][j][d] <= optsc
     *
     * Further, we know that each residue must be emitted by a state
     * in the optimal parse. So as we do the above check, we determine
     * when we're in a cell that may be involved in the optimal parse
     * (the sum of the Inside and Outside scores are equal to the
     * optimal parse score), if that cell corresponds to a left
     * emitter emitting position i, we know an emitted i has been
     * observed in an optimal parse and set optseen[i] to TRUE.
     * Likewise, if that cell corresponds to a right emitter emitting
     * position j, we update optseen[j] to TRUE. At the end of the
     * check optseen[i] should be TRUE for all i in the range
     * [1..L].
     *
     * Note that we don't ensure that all of our presumed optimal
     * cells make up a valid parse, so it is possible we could pass
     * this check even if the Inside and Outside matrices are
     * inconsistent (i.e. there's a bug in the implementation of one
     * and/or the other) but that should be extremely unlikely.  If we
     * do this test many times for many different models and pass, we
     * should be confident we have consistent implementations.
     * 
     * Note that we don't check fill_L and fill_R variables
     * here, although they will have dictated whether we've filled
     * in the L and R matrices. If they're FALSE, those matrices
     * should remain as they've been initialized as all IMPOSSIBLE
     * values, so they won't cause us to fail our tests here.
     *
     * This is an expensive check and should only be done while
     * debugging.
     */
    ESL_ALLOC(optseen, sizeof(int) * (L+1));
    esl_vec_ISet(optseen, L+1, FALSE);
    vmax = (cm->flags & CMH_LOCAL_END) ? cm->M : cm->M-1;
    if     (preset_mode == TRMODE_J) optsc = Jalpha[0][L][L];
    else if(preset_mode == TRMODE_L) optsc = Lalpha[0][L][L];
    else if(preset_mode == TRMODE_R) optsc = Ralpha[0][L][L];
    else if(preset_mode == TRMODE_T) optsc = Talpha[0][L][L];
    /* define bit score difference tolerance, somewhat arbitrarily: 
     * clen <= 200: tolerance is 0.001; then a function of clen: 
     * clen == 1000 tolerance is 0.005, 
     * clen == 2000, tolerance is 0.01.
     *
     * I did this b/c with tests with SSU_rRNA_eukarya I noticed
     * failures with bit score differences up to 0.004 or so.  This
     * could mean a bug, but I couldn't get any average sized model to
     * fail with a difference above 0.001, so I blamed it on
     * precision. I'm not entirely convinced it isn't a bug but
     * until I see a failure on a smaller model it seems precision
     * is the most likely explanation, right?  
     */ 
    tol = ESL_MAX(1e-3, (float) cm->clen / 200000.); 
    for(v = 0; v <= vmax; v++) { 
      for(j = 1; j <= L; j++) { 
	for(d = 0; d <= j; d++) { 
	  Jsc  = Jalpha[v][j][d] + Jbeta[v][j][d] - optsc;
	  Lsc  = (fill_L) ? Lalpha[v][j][d] + Lbeta[v][j][d] - optsc : IMPOSSIBLE;
	  Rsc  = (fill_R) ? Ralpha[v][j][d] + Rbeta[v][j][d] - optsc : IMPOSSIBLE;
	  Tsc  = (fill_T && cm->sttype[v] == B_st) ? Talpha[v][j][d] + Tbeta[v][j][d] - optsc : IMPOSSIBLE;
	  if(Jsc > tol) { 
	    printf("Check 1 J failure: v: %4d j: %4d d: %4d (%.4f + %.4f) %.4f > %.4f\n", 
		   v, j, d, Jalpha[v][j][d], Jbeta[v][j][d], Jalpha[v][j][d] + Jbeta[v][j][d], optsc);
	    fail1_flag = TRUE;
	  }
	  if(Lsc > tol) { 
	    printf("Check 1 L failure: v: %4d j: %4d d: %4d (%.4f + %.4f) %.4f > %.4f\n", 
		   v, j, d, Lalpha[v][j][d], Lbeta[v][j][d], Lalpha[v][j][d] + Lbeta[v][j][d], optsc);
	    fail1_flag = TRUE;
	  }
	  if(Rsc > tol) { 
	    printf("Check 1 R failure: v: %4d j: %4d d: %4d (%.4f + %.4f) %.4f > %.4f\n", 
		   v, j, d, Ralpha[v][j][d], Rbeta[v][j][d], Ralpha[v][j][d] + Rbeta[v][j][d], optsc);
	    fail1_flag = TRUE;
	  }
	  if(cm->sttype[v] == B_st && Tsc > tol) { 
	    printf("Check 1 T failure: v: %4d j: %4d d: %4d (%.4f + %.4f) %.4f > %.4f\n", 
		   v, j, d, Talpha[v][j][d], Tbeta[v][j][d], Talpha[v][j][d] + Tbeta[v][j][d], optsc);
	    fail1_flag = TRUE;
	  }
	  if(((fabs(Jsc) < tol || fabs(Lsc) < tol) && 
	      (cm->sttype[v] == MP_st || cm->sttype[v] == ML_st || cm->sttype[v] == IL_st || (cm->sttype[v] == EL_st && d >0))) || 
	     ((fabs(Rsc) < tol && cm->sttype[v] == EL_st && d >0))) { 
	    i = j-d+1;
	    /* i is accounted for by a parse with an optimal score */
	    optseen[i] = TRUE;
	    /*
	      if     (fabs(Jsc) < tol) printf("\tResidue %4d possibly accounted for by J matrix Left  emitter %2s cell [v:%4d][j:%4d][d:%4d]\n", i, Statetype(cm->sttype[v]), v, j, d);
	      else if(fabs(Lsc) < tol) printf("\tResidue %4d possibly accounted for by L matrix Left  emitter %2s cell [v:%4d][j:%4d][d:%4d]\n", i, Statetype(cm->sttype[v]), v, j, d);
	      else if(fabs(Rsc) < tol) printf("\tResidue %4d possibly accounted for by R matrix Left  emitter %2s cell [v:%4d][j:%4d][d:%4d]\n", i, Statetype(cm->sttype[v]), v, j, d);
	    */
	  }
	  if((fabs(Jsc) < tol || fabs(Rsc) < tol) && 
	     (cm->sttype[v] == MP_st || cm->sttype[v] == MR_st || cm->sttype[v] == IR_st)) { 
	    /* j is accounted for by a parse with an optimal score */
	    optseen[j] = TRUE;
	    /* 
	       if     (fabs(Jsc) < tol) printf("\tResidue %4d possibly accounted for by J matrix Right emitter %2s cell [v:%4d][j:%4d][d:%4d]\n", j, Statetype(cm->sttype[v]), v, j, d);
	       else if(fabs(Rsc) < tol) printf("\tResidue %4d possibly accounted for by R matrix Right emitter %2s cell [v:%4d][j:%4d][d:%4d]\n", j, Statetype(cm->sttype[v]), v, j, d);
	    */
	  }
	}
      }
    }
    for(j = 1; j <= L; j++) { 
      if(optseen[j] == FALSE) { 
	printf("Check 2 failure: residue %d not emitted in the optimal parsetree\n", j);
	fail2_flag = TRUE;
      }	      
    }
    free(optseen);
  }
  if(fail1_flag || fail2_flag) for(j = 1; j <= L; j++) printf("dsq[%4d]: %4d\n", j, dsq[j]);

#if eslDEBUGLEVEL >= 2
  /* Uncomment to dump matrix to file. Careful...this could be very large. */
  /* FILE *fp1; fp1 = fopen("tmp.tru_ocykmx", "w");   cm_tr_mx_Dump(fp1, mx, preset_mode, TRUE); fclose(fp1); */
#endif

  if(do_check) { 
    if     (fail1_flag) ESL_FAIL(eslFAIL, errbuf, "TrCYK Inside/Outside check1 FAILED.");
    else if(fail2_flag) ESL_FAIL(eslFAIL, errbuf, "TrCYK Inside/Outside check2 FAILED.");
    /*else                printf("SUCCESS! TrCYK Inside/Outside checks PASSED.\n");*/
  }

  if     (preset_mode == TRMODE_J) optsc = Jalpha[0][L][L];
  else if(preset_mode == TRMODE_L) optsc = Lalpha[0][L][L];
  else if(preset_mode == TRMODE_R) optsc = Ralpha[0][L][L];
  else if(preset_mode == TRMODE_T) optsc = Talpha[0][L][L];
  ESL_DPRINTF1(("#DEBUG: \tcm_TrCYKOutsideAlign() sc : %f (sc is from Inside!)\n", optsc));
  
  return eslOK;

 ERROR: 
  ESL_FAIL(status, errbuf, "Out of memory");
  return status; /* NEVER REACHED */
}  

/* Function: cm_TrCYKOutsideAlignHB()
 * Date:     EPN, Sat Oct  8 15:42:48 2011
 *
 * Purpose:  Run the outside TrCYK algorithm on a target sequence.
 *           HMM banded version. See cm_TrCYKOutsideAlign() for
 *           the non-banded version. The full target sequence
 *           1..L is aligned. 
 *
 *           Very similar to cm_TrOutsideAlignHB() but calculates
 *           beta[v][j][d]: log probability of the most likely parse
 *           that emits 1..i-1 and j+1..L and passes through v at j,d
 *           (where i = j-d+1) instead of the log of the summed
 *           probability of all such parses. This means max operations
 *           are used instead of logsums.
 *
 *           This function complements cm_TrCYKInsideAlignHB() but is
 *           mainly useful for testing and reference. It can be used
 *           with do_check=TRUE to verify that the implementation of
 *           TrCYKInsideAlignHB and TrCYKOutsideAlignHB are
 *           consistent.  Because the structure of TrCYKInsideAlignHB
 *           and TrInsideAlignHB, and TrCYKOutsideAlignHB and
 *           TrOutsideAlignHB are so similar and the TrCYK variants
 *           are easier to debug (because only the optimal parsetree
 *           is considered instead of all possible parsetrees) this
 *           function can be useful for finding bugs in
 *           TrOutsideAlignHB. It is currently not hooked up to any of
 *           the main Infernal programs.
 *
 * Args:     cm          - the model
 *           errbuf      - char buffer for reporting errors
 *           dsq         - the digitized sequence
 *           L           - length of the dsq to align
 *           size_limit  - max number of Mb for DP matrix, if matrix is bigger return eslERANGE 
 *           do_check    - TRUE to attempt to check 
 *           mx          - the dp matrix, only cells within bands in cp9b will be valid
 *           preset_mode - TRMODE_J, TRMODE_L, TRMODE_R, or TRMODE_T, the pre-determined
 *                         alignment mode, we'll only allow alignments in this mode.
 *           pass_idx    - pipeline pass index, indicates what truncation penalty to use
 *           ins_mx      - the dp matrix from the Inside run calculation (required)
 *
 * Returns:  <eslOK> on success
 *
 * Throws:   <eslERANGE> if required CM_TR_HB_MX size exceeds <size_limit>
 *           <eslEMEM>   if we run out of memory
 *           <eslFAIL>   if <do_check>==TRUE and we fail a test
 *           In either of these cases, alignment has been aborted.
 */
int
cm_TrCYKOutsideAlignHB(CM_t *cm, char *errbuf, ESL_DSQ *dsq, int L, float size_limit, char preset_mode, int pass_idx, 
		       int do_check, CM_TR_HB_MX *mx, CM_TR_HB_MX *inscyk_mx)
{
  int      status;
  int      v,y,z;	       /* indices for states */
  float    Jsc,Lsc,Rsc,Tsc;    /* temporary variables holding a float score */
  int      j,d,i,k;	       /* indices in sequence dimensions */
  float  **esc_vAA;            /* ptr to cm->oesc, optimized emission scores */
  float    optsc;              /* optimal score in <preset_mode>, from Inside */
  float    escore;	       /* an emission score, tmp variable */
  int      voffset;	       /* index of v in t_v(y) transition scores */
  int      emitmode;           /* EMITLEFT, EMITRIGHT, EMITPAIR, EMITNONE, for state y */
  int      sd;                 /* StateDelta(cm->sttype[y]) */
  int      sdl;                /* StateLeftDelta(cm->sttype[y] */
  int      sdr;                /* StateRightDelta(cm->sttype[y] */

  /* variables used only if do_check */
  int      fail1_flag = FALSE; /* set to TRUE if do_check and we see a problem with check 1*/
  int      fail2_flag = FALSE; /* set to TRUE if do_check and we see a problem with check 2*/
  int      vmax;               /* i, offset in the matrix */
  float    tol;                /* tolerance for differences in bit scores */
  int     *optseen = NULL;     /* [1..i..W] TRUE is residue i is accounted for in optimal parse */

  /* band related variables */
  int      dp_v;               /* d index for state v in alpha w/mem eff bands */
  int      dp_y;               /* d index for state y in alpha w/mem eff bands */
  int      kp_z;               /* k (in the d dim) index for state z in alpha w/mem eff bands */
  int      Lp;                 /* L index also changes depending on state */
  int      jp_v, jp_y, jp_z;   /* offset j index for states v, y, z */
  int      kmin, kmax;         /* temporary minimum/maximum allowed k */
  int      jn, jx;             /* current minimum/maximum j allowed */
  int      dn, dx;             /* current minimum/maximum d allowed */
  int      jp_0;               /* L offset in ROOT_S's (v==0) j band */
  int      Lp_0;               /* L offset in ROOT_S's (v==0) d band */

  /* variables related to truncated alignment (not in cm_CYKInsideAlignHB() */
  int      fill_L, fill_R, fill_T; /* must we fill in the L, R, and T matrices? */
  int      do_J_v, do_J_y, do_J_z; /* must we fill J matrix deck for state v, y, z? */
  int      do_L_v, do_L_y, do_L_z; /* must we fill L matrix deck for state v, y, z? */
  int      do_R_v, do_R_y, do_R_z; /* must we fill R matrix deck for state v, y, z? */
  int      do_T_v, do_T_y;         /* is T matrix valid for state v, y?    */
  int      pty_idx;                /* index for truncation penalty, determined by pass_idx */
  float    trpenalty;              /* truncation penalty, differs based on pty_idx and if we're local or global */

  /* DP matrix variables */
  float ***Jbeta   = mx->Jdp;     /* pointer to the outside Jbeta DP matrix */
  float ***Lbeta   = mx->Ldp;     /* pointer to the outside Lbeta DP matrix */
  float ***Rbeta   = mx->Rdp;     /* pointer to the outside Rbeta DP matrix */
  float ***Tbeta   = mx->Tdp;     /* pointer to the outside Tbeta DP matrix */

  float ***Jalpha  = inscyk_mx->Jdp; /* pointer to the precalc'ed inside Jalpha DP matrix */
  float ***Lalpha  = inscyk_mx->Ldp; /* pointer to the precalc'ed inside Lalpha DP matrix */
  float ***Ralpha  = inscyk_mx->Rdp; /* pointer to the precalc'ed inside Ralpha DP matrix */
  float ***Talpha  = inscyk_mx->Tdp; /* pointer to the precalc'ed inside Talpha DP matrix, only used to possibly get optsc */

  /* ptrs to cp9b info, for convenience */
  CP9Bands_t *cp9b = cm->cp9b;
  int     *jmin    = cm->cp9b->jmin;  
  int     *jmax    = cm->cp9b->jmax;
  int    **hdmin   = cm->cp9b->hdmin;
  int    **hdmax   = cm->cp9b->hdmax;

  /* Allocations and initializations */
  esc_vAA = cm->oesc;            /* a ptr to the optimized emission scores */

  /* Determine which matrices we need to fill in, based on <preset_mode> */
  if(preset_mode != TRMODE_J && preset_mode != TRMODE_L && preset_mode != TRMODE_R && preset_mode != TRMODE_T) ESL_FAIL(eslEINVAL, errbuf, "cm_TrCYKOutsideAlignHB(): preset_mode is not J, L, R, or T");
  if((status = cm_TrFillFromMode(preset_mode, &fill_L, &fill_R, &fill_T)) != eslOK) ESL_FAIL(status, errbuf, "cm_TrCYKOutsideAlignHB(), bogus mode: %d", preset_mode);

  /* Determine the truncation penalty index, from the pass_idx */
  if((pty_idx = cm_tr_penalties_IdxForPass(pass_idx)) == -1) ESL_FAIL(eslEINCOMPAT, errbuf, "cm_TrCYKOutsideAlignHB(), unexpected pass idx: %d", pass_idx);

  /* grow the matrix based on the current sequence and bands */
  mx->el_full = TRUE; /* sweeps and checks the whole EL triangles; a do_check caller's ins_mx needs it too */
  if((status = cm_tr_hb_mx_GrowTo(cm, mx, errbuf, cm->cp9b, L, size_limit)) != eslOK) return status;

  /* initialize all cells of the matrix to IMPOSSIBLE */
  if(mx->Jncells_valid > 0)           esl_vec_FSet(mx->Jdp_mem, mx->Jncells_valid, IMPOSSIBLE);
  if(mx->Lncells_valid > 0 && fill_L) esl_vec_FSet(mx->Ldp_mem, mx->Lncells_valid, IMPOSSIBLE);
  if(mx->Rncells_valid > 0 && fill_R) esl_vec_FSet(mx->Rdp_mem, mx->Rncells_valid, IMPOSSIBLE);
  if(mx->Tncells_valid > 0 && fill_T) esl_vec_FSet(mx->Tdp_mem, mx->Tncells_valid, IMPOSSIBLE); 

  /* ensure a full alignment in <preset_mode> to ROOT_S (v==0) is allowed by the bands */
  if      (preset_mode == TRMODE_J && (! cp9b->Jvalid[0])) ESL_FAIL(eslEINVAL, errbuf, "cm_TrCYKOutsideAlignHB() preset_mode is J but cp9b->Jvalid[0] is FALSE");
  else if (preset_mode == TRMODE_L && (! cp9b->Lvalid[0])) ESL_FAIL(eslEINVAL, errbuf, "cm_TrCYKOutsideAlignHB() preset_mode is L but cp9b->Lvalid[0] is FALSE");
  else if (preset_mode == TRMODE_R && (! cp9b->Rvalid[0])) ESL_FAIL(eslEINVAL, errbuf, "cm_TrCYKOutsideAlignHB() preset_mode is R but cp9b->Rvalid[0] is FALSE");
  else if (preset_mode == TRMODE_T && (! cp9b->Tvalid[0])) ESL_FAIL(eslEINVAL, errbuf, "cm_TrCYKOutsideAlignHB() preset_mode is T but cp9b->Tvalid[0] is FALSE");
  if (jmin[0] > L        || jmax[0] < L)        ESL_FAIL(eslEINVAL, errbuf, "cm_TrCYKOutsideAlignHB(): L (%d) is outside ROOT_S's j band (%d..%d)\n", L, jmin[0], jmax[0]);
  jp_0 = L - jmin[0];
  if (hd_min(cp9b, 0, jp_0) > L || hd_max(cp9b, 0, jp_0) < L) ESL_FAIL(eslEINVAL, errbuf, "cm_TrCYKOutsideAlignHB(): L (%d) is outside ROOT_S's d band (%d..%d)\n", L, hd_min(cp9b, 0, jp_0), hd_max(cp9b, 0, jp_0));
  Lp_0 = L - hd_min(cp9b, 0, jp_0);

  /* initialize cells in the special ROOT_S deck corresponding to full sequence alignments to 0.0 */
  if     (preset_mode == TRMODE_J) Jbeta[0][jp_0][Lp_0] = 0.; /* a full Joint    alignment is outside this cell */
  else if(preset_mode == TRMODE_L) Lbeta[0][jp_0][Lp_0] = 0.; /* a full Left     alignment is outside this cell */
  else if(preset_mode == TRMODE_R) Rbeta[0][jp_0][Lp_0] = 0.; /* a full Right    alignment is outside this cell */
  else if(preset_mode == TRMODE_T) Tbeta[0][jp_0][Lp_0] = 0.; /* a full Terminal alignment is outside this cell */
  else ESL_FAIL(eslEINVAL, errbuf, "cm_TrCYKOutsideAlignHB() preset_mode %d is invalid", preset_mode);

  /* set cells corresponding to legal truncated begin entry states to
   * the appropriate penalty. In truncated alignment the only way out
   * of ROOT_S in local or global mode is via a 'truncated begin' with
   * a score (penalty) from cm->trp into any emitting state. The
   * penalty was calculated in cm_tr_penalties_Create() and differs
   * depending on whether we are in local or global mode and the value
   * of 'pty_idx' which was passed in.
   */
  for(v = 0; v < cm->M; v++) { 
    if((L >= jmin[v]) && (L <= jmax[v])) {
      jp_v = L - jmin[v];
      if((L >= hd_min(cp9b, v, jp_v)) && L <= hd_max(cp9b, v, jp_v)) {
	Lp = L - hd_min(cp9b, v, jp_v);

	trpenalty = (cm->flags & CMH_LOCAL_BEGIN) ? cm->trp->l_ptyAA[pty_idx][v] : cm->trp->g_ptyAA[pty_idx][v];
	if(NOT_IMPOSSIBLE(trpenalty)) { 
	  do_J_v = cp9b->Jvalid[v]           ? TRUE : FALSE;
	  do_L_v = cp9b->Lvalid[v] && fill_L ? TRUE : FALSE;
	  do_R_v = cp9b->Rvalid[v] && fill_R ? TRUE : FALSE;
	  do_T_v = cp9b->Tvalid[v] && fill_T ? TRUE : FALSE;
	  if(preset_mode == TRMODE_J && do_J_v) Jbeta[v][jp_v][Lp] = trpenalty; /* a full Joint alignment is outside this cell */
	  if(preset_mode == TRMODE_L && do_L_v) Lbeta[v][jp_v][Lp] = trpenalty; /* a full Left  alignment is outside this cell */
	  if(preset_mode == TRMODE_R && do_R_v) Rbeta[v][jp_v][Lp] = trpenalty; /* a full Right alignment is outside this cell */
	  if(preset_mode == TRMODE_T && do_T_v && cm->sttype[v] == B_st) { 
	    Tbeta[v][jp_v][Lp] = trpenalty; /* a full Terminal alignment is outside this cell */
	  }
	}
      }
    }
  }
  /* done allocation/initialization */

  /* Recursion: main loop down through the decks */
  for (v = 1; v < cm->M; v++) { /* start at state 1 because we set all values for ROOT_S state 0 above */
    if(! StateIsDetached(cm, v)) { 
      sd  = StateDelta(cm->sttype[v]);
      sdr = StateRightDelta(cm->sttype[v]);
      do_J_v = cp9b->Jvalid[v]           ? TRUE : FALSE;
      do_L_v = cp9b->Lvalid[v] && fill_L ? TRUE : FALSE;
      do_R_v = cp9b->Rvalid[v] && fill_R ? TRUE : FALSE;
      do_T_v = cp9b->Tvalid[v] && fill_T ? TRUE : FALSE;

      /* if the v deck is invalid in J, L R and T mode, all states for v will remain impossible */
      if(! (do_J_v || do_L_v || do_R_v || do_T_v)) continue;

      if (cm->stid[v] == BEGL_S) { /* BEGL_S */
	y = cm->plast[v];	/* the parent bifurcation    */
	z = cm->cnum[y];	/* the other (right) S state */

	do_J_y = cp9b->Jvalid[y]           ? TRUE : FALSE;
	do_L_y = cp9b->Lvalid[y] && fill_L ? TRUE : FALSE;
	do_R_y = cp9b->Rvalid[y] && fill_R ? TRUE : FALSE;
	do_T_y = cp9b->Tvalid[y] && fill_T ? TRUE : FALSE; /* will be FALSE, y is not a B_st */
	
	do_J_z = cp9b->Jvalid[z]           ? TRUE : FALSE;
	do_L_z = cp9b->Lvalid[z] && fill_L ? TRUE : FALSE;
	do_R_z = cp9b->Rvalid[z] && fill_R ? TRUE : FALSE;

	for (j = jmax[v]; j >= jmin[v]; j--) {
	  ESL_DASSERT1((j >= 0 && j <= L));
	  jp_v = j - jmin[v];
	  jp_y = j - jmin[y];
	  jp_z = j - jmin[z];
	  i = j-d+1;
	  for (d = hd_max(cp9b, v, jp_v); d >= hd_min(cp9b, v, jp_v); d--) {
	    dp_v = d - hd_min(cp9b, v, jp_v);
	    /* Find the first k value that implies a valid cell in the y and z decks.
	     * This k must satisfy the following 8 inequalities (some may be redundant):
	     * NOTE: these are different from those in Inside() (for one thing, v and y
	     *       (BEGL_S and BIF_B here respectively) are switched relative to Inside.
	     *
	     * (1) k <= jmax[y] - j;
	     * (2) k >= jmin[y] - j;
	     * (3) k <= jmax[z] - j;
	     * (4) k >= jmin[z] - j;
	     *     1 and 2 guarantee (j+k) is within state y's j band
	     *     3 and 4 guarantee (j+k) is within state z's j band
	     *
	     * (5) k >= hdmin[y][j-jmin[y]+k] - d;
	     * (6) k <= hdmax[y][j-jmin[y]+k] - d; 
	     *     5 and 6 guarantee k+d is within y's j=(j+k), d band
	     *
	     * (7) k >= hdmin[z][j-jmin[z]+k];
	     * (8) k <= hdmax[z][j-jmin[z]+k]; 
	     *     5 and 6 guarantee k is within state z's j=(j+k) d band
	     */
	    kmin = ESL_MAX(jmin[y], jmin[z]) - j;
	    kmax = ESL_MIN(jmax[y], jmax[z]) - j;
	    /* kmin and kmax satisfy inequalities (1-4) */
	    /* RHS of inequalities 5-8 are dependent on k, so we check
	     * for these within the next for loop. */
	    for(k = kmin; k <= kmax; k++) {
	      if(k < (hd_min(cp9b, y, jp_y+k) - d) || k > (hd_max(cp9b, y, jp_y+k) - d)) continue; 
	      /* above line continues if inequality 5 or 6 is violated */
	      if(k < (hd_min(cp9b, z, jp_z+k))     || k > (hd_max(cp9b, z, jp_z+k)))     continue; 
	      /* above line continues if inequality 7 or 8 is violated */
		  
	      /* if we get here for current k, all 8 inequalities have been satisified 
	       * so we know the cells corresponding to the platonic 
	       * matrix cells alpha[v][j][d], alpha[y][j+k][d+k], and
	       * alpha[z][j+k][k] are all within the bands. These
	       * cells correspond to beta[v][jp_v][dp_v], 
	       * beta[y][jp_y+k][d-hdmin[y][jp_y+k]+k],
	       * and alpha[z][jp_z][k-hdmin[z][jp_z+k]];
	       */
	      kp_z = k-hd_min(cp9b, z, jp_z+k);
	      dp_y = d-hd_min(cp9b, y, jp_y+k);

	      if(do_J_v && do_J_y && do_J_z) Jbeta[v][jp_v][dp_v] = ESL_MAX(Jbeta[v][jp_v][dp_v], Jbeta[y][jp_y+k][dp_y+k] + Jalpha[z][jp_z+k][kp_z]); /* A */
	      if(do_J_v && do_L_y && do_L_z) Jbeta[v][jp_v][dp_v] = ESL_MAX(Jbeta[v][jp_v][dp_v], Lbeta[y][jp_y+k][dp_y+k] + Lalpha[z][jp_z+k][kp_z]); /* B */
	      if(do_R_v && do_R_y && do_J_z) Rbeta[v][jp_v][dp_v] = ESL_MAX(Rbeta[v][jp_v][dp_v], Rbeta[y][jp_y+k][dp_y+k] + Jalpha[z][jp_z+k][kp_z]); /* C */
	      if(d == j && (j+k) == L && 
		 do_R_v && do_T_y && do_L_z) Rbeta[v][jp_v][dp_v] = ESL_MAX(Rbeta[v][jp_v][dp_v], Tbeta[y][jp_y+k][dp_y+k] + Lalpha[z][jp_z+k][kp_z]); /* D */
	      /* Note: Tbeta[y][j+k==L][d+k==L] will be 0.0 because it
	       * was initialized that way. That T cell includes the
	       * full target 1..L (any valid T alignment must because
	       * we must account for the full target) rooted at a B
	       * state, and a transition from that B state to this
	       * BEGL_S is always probability 1.0.
	       */
	    } /* end of for k loop */
	  } /* end of for d loop */
	} /* end of for j loop */
	/* Two more special cases in truncated alignment, we have to
	 * do these within their own for j and for d loops because j
	 * and d has different restrictions than it does in the
	 * above for j and for d loops we just closed.
	 */
	if(do_L_y && (do_J_v || do_L_v)) { 
	  jn = ESL_MAX(jmin[v], jmin[y]);
	  jx = ESL_MIN(jmax[v], jmax[y]);
	  for (j = jx; j >= jn; j--) {
	    jp_v = j - jmin[v];
	    jp_y = j - jmin[y];
	    dn = ESL_MAX(hd_min(cp9b, v, jp_v), hd_min(cp9b, y, jp_y));
	    dx = ESL_MIN(hd_max(cp9b, v, jp_v), hd_max(cp9b, y, jp_y));
	    for (d = dx; d >= dn; d--) { 
	      dp_v = d-hd_min(cp9b, v, jp_v);
	      dp_y = d-hd_min(cp9b, y, jp_y);
	      if(do_J_v) Jbeta[v][jp_v][dp_v] = ESL_MAX(Jbeta[v][jp_v][dp_v], Lbeta[y][jp_y][dp_y]); /* entire sequence on left, no sequence on right, k == 0 */
	      if(do_L_v) Lbeta[v][jp_v][dp_v] = ESL_MAX(Lbeta[v][jp_v][dp_v], Lbeta[y][jp_y][dp_y]); /* entire sequence on left, no sequence on right, k == 0 */
	    }
	  } 
	}
      } /* end of 'if (cm->stid[v] == BEGL_S */
      else if (cm->stid[v] == BEGR_S) {
	y = cm->plast[v];   /* the parent bifurcation    */
	z = cm->cfirst[y];  /* the other (left) S state  */

	do_J_y = cp9b->Jvalid[y]           ? TRUE : FALSE;
	do_L_y = cp9b->Lvalid[y] && fill_L ? TRUE : FALSE;
	do_R_y = cp9b->Rvalid[y] && fill_R ? TRUE : FALSE;
	do_T_y = cp9b->Tvalid[y] && fill_T ? TRUE : FALSE; 
	
	do_J_z = cp9b->Jvalid[z]           ? TRUE : FALSE;
	do_L_z = cp9b->Lvalid[z] && fill_L ? TRUE : FALSE;
	do_R_z = cp9b->Rvalid[z] && fill_R ? TRUE : FALSE;

	jn = ESL_MAX(jmin[v], jmin[y]);
	jx = ESL_MIN(jmax[v], jmax[y]);
	for (j = jx; j >= jn; j--) {
	  ESL_DASSERT1((j >= 0 && j <= L));
	  jp_v = j - jmin[v];
	  jp_y = j - jmin[y];
	  jp_z = j - jmin[z];

	  dn = ESL_MAX(hd_min(cp9b, v, jp_v), j-jmax[z]);
	  dx = ESL_MIN(hd_max(cp9b, v, jp_v), jp_z);
	  /* above makes sure that j,d are valid for state z: (jmin[z] + d) >= j >= (jmax[z] + d) */
	  i = j-dx+1;
	  for (d = dx; d >= dn; d--, i++) {
	    dp_v = d - hd_min(cp9b, v, jp_v);  /* d index for state v in alpha w/mem eff bands */
	    /* Find the first k value that implies a valid cell in the y and z decks.
	     * This k must satisfy the following 4 inequalities (some may be redundant):
	     * NOTE: these are different from those in Inside() (for one thing, v and y
	     *       (BEGR_S and BIF_B here respectively) are switched relative to Inside.
	     *
	     * (1) k >= hdmin[y][j-jmin[y]] - d;
	     * (2) k <= hdmax[y][j-jmin[y]] - d;
	     *     1 and 2 guarantee (d+k) is within state y's j=(j) d band
	     *
	     * (3) k >= hdmin[z][j-jmin[z]-d];
	     * (4) k <= hdmax[z][j-jmin[z]-d];
	     *     3 and 4 guarantee k is within z's j=(j-d) d band
	     *
	     */
	    kmin = ESL_MAX((hd_min(cp9b, y, jp_y)-d), (hd_min(cp9b, z, jp_z-d)));
	    kmax = ESL_MIN((hd_max(cp9b, y, jp_y)-d), (hd_max(cp9b, z, jp_z-d)));
	    /* kmin and kmax satisfy inequalities (1-4) */
	    for(k = kmin; k <= kmax; k++) { 
	      /* for current k, all 4 inequalities have been satisified 
	       * so we know the cells corresponding to the platonic 
	       * matrix cells beta[v][j][d], beta[y][j][d+k], and
	       * alpha[z][j-d][k] are all within the bands. These
	       * cells correspond to beta[v][jp_v][dp_v], 
	       * beta[y][jp_y+k][d-hdmin[y][jp_y]+k],
	       * and alpha[z][jp_z-d][k-hdmin[z][jp_z-d]];
	       */
	      kp_z = k-hd_min(cp9b, z, jp_z-d);
	      dp_y = d-hd_min(cp9b, y, jp_y);

	      if(do_J_v && do_J_y && do_J_z) Jbeta[v][jp_v][dp_v] = ESL_MAX(Jbeta[v][jp_v][dp_v], Jbeta[y][jp_y][dp_y+k] + Jalpha[z][jp_z-d][kp_z]); /* A */
	      if(do_J_v && do_R_y && do_R_z) Jbeta[v][jp_v][dp_v] = ESL_MAX(Jbeta[v][jp_v][dp_v], Rbeta[y][jp_y][dp_y+k] + Ralpha[z][jp_z-d][kp_z]); /* C */
	      if(do_L_v && do_L_y && do_J_z) Lbeta[v][jp_v][dp_v] = ESL_MAX(Lbeta[v][jp_v][dp_v], Lbeta[y][jp_y][dp_y+k] + Jalpha[z][jp_z-d][kp_z]); /* B */
	      if(k == (i-1) && j == L && 
		 do_L_v && do_T_y && do_R_z) Lbeta[v][jp_v][dp_v] = ESL_MAX(Lbeta[v][jp_v][dp_v], Tbeta[y][jp_y][dp_y+k] + Ralpha[z][jp_z-d][kp_z]); /* D */
	      /* Note: Tbeta[y][j==L][d+k==L] will be 0.0 because it
	       * was initialized that way. That T cell includes the
	       * full target 1..L (any valid T alignment must because
	       * we must account for the full target) rooted at a B
	       * state, and a transition from that B state to this
	       * BEGR_S is always probability 1.0.
	       */
	    } /* end of for k loop */
	  } /* end of for d loop */
	  /* Two more special cases in truncated alignment, we have to
	   * do these within their own for d loop because d has
	   * different restrictions than it does in the above for d
	   * loop we just closed. j's restrictions are the same
	   * though, so we stay inside the for j loop.
	   */
	  if(do_R_y && (do_J_v || do_R_v)) { 
	    dn = ESL_MAX(hd_min(cp9b, v, jp_v), hd_min(cp9b, y, jp_y));
	    dx = ESL_MIN(hd_max(cp9b, v, jp_v), hd_max(cp9b, y, jp_y));
	    for (d = dx; d >= dn; d--) { 
	      dp_v = d-hd_min(cp9b, v, jp_v);
	      dp_y = d-hd_min(cp9b, y, jp_y);
	      if(do_J_v) Jbeta[v][jp_v][dp_v] = ESL_MAX(Jbeta[v][jp_v][dp_v], Rbeta[y][jp_y][dp_y]); /* entire sequence on right, no sequence on left, k == 0 */
	      if(do_R_v) Rbeta[v][jp_v][dp_v] = ESL_MAX(Rbeta[v][jp_v][dp_v], Rbeta[y][jp_y][dp_y]); /* entire sequence on right, no sequence on left, k == 0 */
	    } 
	  }
	} /* end of for j loop */
      } /* end of 'else if (cm->stid[v] == BEGR_S */
      else { /* (cm->sttype[v] != BEGL_S && cm->sttype[v] != BEGR_S */ 
	/* in cm_CYKOutsideAlignHB(), IL and IR states are separated
	 * out from the other states at this stage because only they
	 * can self-transit, making it slightly more efficient to
	 * handle non-inserts differently. In truncated mode there's
	 * more special cases so I've decided to collapse all states
	 * together here. An analogous form of the following block is
	 * used only for IL/IR states in cm_CYKOutsideAlignHB().
	 *
	 * ILs and IRs can self transit, this means that
	 * {J,L,R}beta[v][j][d] must be fully calculated before
	 * {J,L,R}beta[v][j][d+1] can be started to be calculated,
	 * forcing the following nesting order: for j { for d { for y
	 * { } } } for non-self-transitioners, we could do a more
	 * efficient nesting order (you can see it in
	 * cm_CYKOutsideAlignHB() but we don't here because truncation
	 * makes it more complex).
	 */
	for (j = jmax[v]; j >= jmin[v]; j--) {
	  ESL_DASSERT1((j >= 0 && j <= L));
	  jp_v = j - jmin[v];
	  for (d = hd_max(cp9b, v, jp_v); d >= hd_min(cp9b, v, jp_v); d--) {
	    i = j-d+1;
	    dp_v = d - hd_min(cp9b, v, jp_v);  /* d index for state v in alpha w/mem eff bands */
	  
	    for (y = cm->plast[v]; y > cm->plast[v]-cm->pnum[v]; y--) {
	      /* mind the following sneaky if statement: in truncated
	       * aln, the only way out of state 0 is through a
	       * truncated begin, which we handled above (search for
	       * 'trpenalty'). If we're in local mode transitions out
	       * of 0 will have IMPOSSIBLE scores, but NOT if we're in
	       * glocal mode, so we need this 'if'.
	       */
	      if(y != 0) { 
		voffset = v - cm->cfirst[y]; /* gotta calculate the transition score index for t_y(v) */
		sd  = StateDelta(cm->sttype[y]);
		sdl = StateLeftDelta(cm->sttype[y]);
		sdr = StateRightDelta(cm->sttype[y]);
	    
		do_J_y = cp9b->Jvalid[y]           ? TRUE : FALSE;
		do_L_y = cp9b->Lvalid[y] && fill_L ? TRUE : FALSE;
		do_R_y = cp9b->Rvalid[y] && fill_R ? TRUE : FALSE;
		do_T_y = cp9b->Tvalid[y] && fill_T ? TRUE : FALSE; /* will be FALSE, y is not a B_st */

		/* if the y deck is invalid in J, L and R mode, we don't have to update v based on transitions from y */
		if (! (do_J_y || do_L_y || do_R_y)) continue; 

		/* Note: this looks like it can be optimized, I tried but my 'optimization' slowed the code, so I reverted [EPN] */
		switch(cm->sttype[y]) {
		case MP_st: 
		  jp_y = j - jmin[y];
		  if(j != L && d != j &&                                           /* boundary condition */
		     do_J_v && do_J_y &&                                           /* J deck is valid for v and y */
		     (j+sdr >= jmin[y]            && j+sdr <= jmax[y]) &&          /* j+sdr is within y's j band */
		     (d+sd  >= hd_min(cp9b, y, jp_y+sdr) && d+sd  <= hd_max(cp9b, y, jp_y+sdr))) /* d+sd  is within y's d band for j+sdr */
		    {
		      dp_y = d - hd_min(cp9b, y, jp_y+sdr);  /* d index for state y */
		      escore = esc_vAA[y][dsq[i-1]*cm->abc->Kp+dsq[j+1]];
		      Jbeta[v][jp_v][dp_v] = ESL_MAX(Jbeta[v][jp_v][dp_v], Jbeta[y][jp_y+sdr][dp_y+sd] + cm->tsc[y][voffset] + escore);
		    }
		  if(j == L && d != j &&                                           /* boundary condition, only allow transition from L if we haven't emitted any residues rightwise (j==L) */
		     do_L_y &&                                                     /* L deck is valid for y */
		     (j     >= jmin[y]        && j     <= jmax[y]) &&              /* j is within y's j band */
		     (d+sdl >= hd_min(cp9b, y, jp_y) && d+sdl <= hd_max(cp9b, y, jp_y)))         /* d+sdl is within y's d band for j */
		    {
		      dp_y = d - hd_min(cp9b, y, jp_y);  /* d index for state y */
		      escore = cm->lmesc[y][dsq[i-1]];
		      if(do_J_v) Jbeta[v][jp_v][dp_v] = ESL_MAX(Jbeta[v][jp_v][dp_v], Lbeta[y][jp_y][dp_y+sdl] + cm->tsc[y][voffset] + escore);
		      if(do_L_v) Lbeta[v][jp_v][dp_v] = ESL_MAX(Lbeta[v][jp_v][dp_v], Lbeta[y][jp_y][dp_y+sdl] + cm->tsc[y][voffset] + escore);
		    }
		  if(i == 1 && j != L &&                                           /* boundary condition, only allow transition from R if we haven't emitted any residues leftwise (i==1) */
		     do_R_y &&                                                     /* R deck is valid for y */ 
		     (j+sdr >= jmin[y]            && j+sdr <= jmax[y]) &&          /* j+sdr is within y's j band */
		     (d+sdr >= hd_min(cp9b, y, jp_y+sdr) && d+sdr <= hd_max(cp9b, y, jp_y+sdr))) /* d+sdr is within y's d band for j+sdr */
		    { 
		      dp_y = d - hd_min(cp9b, y, jp_y+sdr);  /* d index for state y */
		      escore = cm->rmesc[y][dsq[j+1]];
		      if(do_J_v) Jbeta[v][jp_v][dp_v] = ESL_MAX(Jbeta[v][jp_v][dp_v], Rbeta[y][jp_y+sdr][dp_y+sdr] + cm->tsc[y][voffset] + escore);
		      if(do_R_v) Rbeta[v][jp_v][dp_v] = ESL_MAX(Rbeta[v][jp_v][dp_v], Rbeta[y][jp_y+sdr][dp_y+sdr] + cm->tsc[y][voffset] + escore);
		    }
		  break;
	      
		case ML_st:
		case IL_st: 
		  jp_y = j - jmin[y];
		  if(d != j &&                                              /* boundary case */
		     (j     >= jmin[y]        && j     <= jmax[y]) &&       /* j is within y's j band */
		     (d+sdl >= hd_min(cp9b, y, jp_y) && d+sdl <= hd_max(cp9b, y, jp_y)))  /* d+sdl is within y's d band for j */
		    {
		      dp_y = d - hd_min(cp9b, y, jp_y); 
		      escore = cm->oesc[y][dsq[i-1]];
		      if(do_J_v && do_J_y) Jbeta[v][jp_v][dp_v] = ESL_MAX(Jbeta[v][jp_v][dp_v], Jbeta[y][jp_y][dp_y+sd] + cm->tsc[y][voffset] + escore);
		      if(do_L_v && do_L_y) Lbeta[v][jp_v][dp_v] = ESL_MAX(Lbeta[v][jp_v][dp_v], Lbeta[y][jp_y][dp_y+sd] + cm->tsc[y][voffset] + escore);
		    }
		  if(i == 1 &&                                              /* boundary condition, only allow transition from R if we're emitting first residue 1 from y  */
		     v != y &&                                              /* will only happen if v == IL, we don't allow silent self transitions from IL->IL */
		     do_R_y &&                                              /* R deck is valid for y */
		     (j     >= jmin[y]        && j     <= jmax[y]) &&       /* j is within y's j band */
		     (d     >= hd_min(cp9b, y, jp_y) && d     <= hd_max(cp9b, y, jp_y)))  /* d+sdr(==d) is within y's d band for j */
		    {
		      dp_y = d - hd_min(cp9b, y, jp_y); 
		      if(do_J_v) Jbeta[v][jp_v][dp_v] = ESL_MAX(Jbeta[v][jp_v][dp_v], Rbeta[y][jp_y][dp_y] + cm->tsc[y][voffset]);
		      if(do_R_v) Rbeta[v][jp_v][dp_v] = ESL_MAX(Rbeta[v][jp_v][dp_v], Rbeta[y][jp_y][dp_y] + cm->tsc[y][voffset]);
		    }
		  break;
		
		case MR_st:
		case IR_st:
		  jp_y = j - jmin[y];
		  if (j != L &&                                                    /* boundary condition */
		      (j+sdr >= jmin[y]            && j+sdr <= jmax[y]) &&          /* j+sdr is within y's j band */
		      (d+sd  >= hd_min(cp9b, y, jp_y+sdr) && d+sd  <= hd_max(cp9b, y, jp_y+sdr))) /* d+sd is within y's d band for j+sdr */
		    {		  
		      dp_y = d - hd_min(cp9b, y, jp_y+sdr);                                   
		      escore = cm->oesc[y][dsq[j+1]];
		      if(do_J_v && do_J_y) Jbeta[v][jp_v][dp_v] = ESL_MAX(Jbeta[v][jp_v][dp_v], Jbeta[y][jp_y+sdr][dp_y+sd] + cm->tsc[y][voffset] + escore);
		      if(do_R_v && do_R_y) Rbeta[v][jp_v][dp_v] = ESL_MAX(Rbeta[v][jp_v][dp_v], Rbeta[y][jp_y+sdr][dp_y+sd] + cm->tsc[y][voffset] + escore);
		    }
		  if(j == L &&                                                     /* boundary condition, only allow transition from L if we're emitting final residue L from y */ 
		     v != y &&                                                     /* will only happen if v == IR, we don't allow silent self transitions from IR->IR */
		     do_L_y &&                                                     /* L deck is valid for y */
		     (j     >= jmin[y]           && j      <= jmax[y]) &&          /* j is within y's j band */
		     (d     >= hd_min(cp9b, y, jp_y)    && d      <= hd_max(cp9b, y, jp_y)))     /* d+sdl(==d) is within y's d band for j */
		    {
		      dp_y = d - hd_min(cp9b, y, jp_y);                                   
		      if(do_J_v) Jbeta[v][jp_v][dp_v] = ESL_MAX(Jbeta[v][jp_v][dp_v], Lbeta[y][jp_y][dp_y] + cm->tsc[y][voffset]);
		      if(do_L_v) Lbeta[v][jp_v][dp_v] = ESL_MAX(Lbeta[v][jp_v][dp_v], Lbeta[y][jp_y][dp_y] + cm->tsc[y][voffset]);
		    }
		  break;
		case S_st:
		case E_st:
		case D_st:
		  jp_y = j - jmin[y];
		  if((j >= jmin[y]        && j <= jmax[y]) &&
		     (d >= hd_min(cp9b, y, jp_y) && d <= hd_max(cp9b, y, jp_y))) 
		    {
		      dp_y = d - hd_min(cp9b, y, jp_y);  /* d index for state y */
		      if(do_J_v && do_J_y) Jbeta[v][jp_v][dp_v] = ESL_MAX(Jbeta[v][jp_v][dp_v], Jbeta[y][jp_y][dp_y] + cm->tsc[y][voffset]);
		      if(do_L_v && do_L_y) Lbeta[v][jp_v][dp_v] = ESL_MAX(Lbeta[v][jp_v][dp_v], Lbeta[y][jp_y][dp_y] + cm->tsc[y][voffset]);
		      if(do_R_v && do_R_y) Rbeta[v][jp_v][dp_v] = ESL_MAX(Rbeta[v][jp_v][dp_v], Rbeta[y][jp_y][dp_y] + cm->tsc[y][voffset]);
		    }
		  break;
		} /* end of switch(cm->sttype[y] */  
	      } /* end of sneaky if y != 0 */
	    } /* ends for loop over parent states. we now know beta[v][j][d] for this d */
	    if (do_J_v && Jbeta[v][jp_v][dp_v] < IMPOSSIBLE) Jbeta[v][jp_v][dp_v] = IMPOSSIBLE;
	    if (do_L_v && Lbeta[v][jp_v][dp_v] < IMPOSSIBLE) Lbeta[v][jp_v][dp_v] = IMPOSSIBLE;
	    if (do_R_v && Rbeta[v][jp_v][dp_v] < IMPOSSIBLE) Rbeta[v][jp_v][dp_v] = IMPOSSIBLE;
	  } /* ends loop over d. We know all beta[v][j][d] in this row j and state v */
	} /* end loop over jp. We know beta for this whole state */
      } /* end of 'else' (entered if cm->sttype[v] != BEGL_S nor BEGR_S */
      /* we're done calculating deck v for everything but local ends */
      
      /* deal with local alignment end transitions v->EL (EL = deck at M.) */
      if ((cm->flags & CMH_LOCAL_END) && NOT_IMPOSSIBLE(cm->endsc[v])) {
	sd       = StateDelta(cm->sttype[v]);      /* note sd  is for state v */
	sdl      = StateLeftDelta(cm->sttype[v]);  /* note sdl is for state v */
	sdr      = StateRightDelta(cm->sttype[v]); /* note sdr is for state v */
	emitmode = Emitmode(cm->sttype[v]);        /* note emitmode is for state v */

	/* we handle all three possible modes (J,L,R) differently because they have different boundary conditions */

	/* J mode */
	if(do_J_v && cp9b->Jvalid[cm->M]) { 
	  jn = jmin[v] - sdr;
	  if(jn < 0) jn = 0; /* no EL row j < 0; empty by band logic only while imin[v] >= 1 */
	  jx = jmax[v] - sdr;
	  for (j = jn; j <= jx; j++) {
	    jp_v = j - jmin[v];
	    dn   = hd_min(cp9b, v, jp_v + sdr) - sd;
	    dx   = hd_max(cp9b, v, jp_v + sdr) - sd;
	    i    = j-dn+1;                     /* we'll decrement this in for (d... loops inside switch below */
	    dp_v = dn - hd_min(cp9b, v, jp_v + sdr);  /* we'll increment this in for (d... loops inside switch below */
	    
	    switch (emitmode) {
	    case EMITPAIR:
	      for (d = dn; d <= dx; d++, dp_v++, i--) {
		escore = esc_vAA[v][dsq[i-1]*cm->abc->Kp+dsq[j+1]];
		Jbeta[cm->M][j][d] = ESL_MAX(Jbeta[cm->M][j][d], (Jbeta[v][jp_v+sdr][dp_v+sd] + cm->endsc[v] + escore));
	      }
	      break;
	      
	    case EMITLEFT:
	      for (d = dn; d <= dx; d++, dp_v++, i--) {
		escore = esc_vAA[v][dsq[i-1]];
		Jbeta[cm->M][j][d] = ESL_MAX(Jbeta[cm->M][j][d], (Jbeta[v][jp_v+sdr][dp_v+sd] + cm->endsc[v] + escore));
	      }
	      break;
	      
	    case EMITRIGHT:
	      escore = esc_vAA[v][dsq[j+1]];
	      for (d = dn; d <= dx; d++, dp_v++) {
		Jbeta[cm->M][j][d] = ESL_MAX(Jbeta[cm->M][j][d], (Jbeta[v][jp_v+sdr][dp_v+sd] + cm->endsc[v] + escore));
	      }
	      break;
	      
	    case EMITNONE:
	      for (d = dn; d <= dx; d++, dp_v++) {
		Jbeta[cm->M][j][d] = ESL_MAX(Jbeta[cm->M][j][d], (Jbeta[v][jp_v+sdr][dp_v+sd] + cm->endsc[v]));
	      }
	      break;
	    }
	  }
	}

	/* L mode: again, this code is inefficient, but I chose not to try to optimize lest it get more complex */
	if(do_L_v && cp9b->Lvalid[cm->M]) { 
	  jn = jmin[v];
	  jx = jmax[v];
	  for (j = jn; j <= jx; j++) {
	    jp_v = j - jmin[v];
	    dn   = hd_min(cp9b, v, jp_v) - sdl;
	    dx   = hd_max(cp9b, v, jp_v) - sdl;
	    i    = j-dn+1;               /* we'll decrement this in for (d... loops inside switch below */
	    dp_v = dn - hd_min(cp9b, v, jp_v);  /* we'll increment this in for (d... loops inside switch below */

	    switch (emitmode) {
	    case EMITPAIR:
	      if(j == L) { /* only allow transition from L if we haven't emitted any residues rightwise (j==L) */
		for (d = dn; d <= dx; d++, dp_v++, i--) {
		  escore = cm->lmesc[v][dsq[i-1]];
		  Lbeta[cm->M][j][d] = ESL_MAX(Lbeta[cm->M][j][d], (Lbeta[v][jp_v][dp_v+sdl] + cm->endsc[v] + escore));
		}
	      }
	      break;

	    case EMITLEFT:
	      for (d = dn; d <= dx; d++, dp_v++, i--) {
		escore = esc_vAA[v][dsq[i-1]];
		Lbeta[cm->M][j][d] = ESL_MAX(Lbeta[cm->M][j][d], (Lbeta[v][jp_v][dp_v+sdl] + cm->endsc[v] + escore));
	      }
	      break;
	      
	    case EMITRIGHT:
	      if(j == L) { /* only allow transition from L if we haven't emitted any residues rightwise (j==L) */
		for (d = dn; d <= dx; d++, dp_v++) {
		  Lbeta[cm->M][j][d] = ESL_MAX(Lbeta[cm->M][j][d], (Lbeta[v][jp_v][dp_v] + cm->endsc[v]));
		}
	      }
	      break;
	      
	    case EMITNONE:
	      for (d = dn; d <= dx; d++, dp_v++) {
		Lbeta[cm->M][j][d] = ESL_MAX(Lbeta[cm->M][j][d], (Lbeta[v][jp_v][dp_v] + cm->endsc[v]));
	      }
	      break;
	    }
	  }
	} /* end of if(do_L_v) */

	/* R mode: again, this code is inefficient, but I chose not to try to optimize lest it get more complex */
	if(do_R_v && cp9b->Rvalid[cm->M]) { 
	  jn = jmin[v] - sdr;
	  if(jn < 0) jn = 0; /* no EL row j < 0; empty by band logic only while imin[v] >= 1 */
	  jx = jmax[v] - sdr;
	  for (j = jn; j <= jx; j++) {
	    jp_v = j - jmin[v];
	    dn   = hd_min(cp9b, v, jp_v + sdr) - sdr;
	    dx   = hd_max(cp9b, v, jp_v + sdr) - sdr;
	    i    = j-dn+1;                     /* we'll decrement this in for (d... loops inside switch below */
	    dp_v = dn - hd_min(cp9b, v, jp_v + sdr);  /* we'll increment this in for (d... loops inside switch below */
	    
	    switch (emitmode) {
	    case EMITPAIR:
	      for (d = dn; d <= dx; d++, dp_v++, i--) {
		if(i == 1) { /* only allow transition from R if we haven't emitted any residues leftwise (i==1) */
		  escore = cm->rmesc[v][dsq[j+1]];
		  Rbeta[cm->M][j][d] = ESL_MAX(Rbeta[cm->M][j][d], (Rbeta[v][jp_v+sdr][dp_v+sdr] + cm->endsc[v] + escore));
		}
	      }
	      break;
	    case EMITLEFT:
	      for (d = dn; d <= dx; d++, dp_v++, i--) {
		if(i == 1) { /* only allow transition from R if we haven't emitted any residues leftwise (i==1) */
		  Rbeta[cm->M][j][d] = ESL_MAX(Rbeta[cm->M][j][d], (Rbeta[v][jp_v][dp_v] + cm->endsc[v]));
		}
	      }
	      break;
	      
	    case EMITRIGHT:
	      escore = esc_vAA[v][dsq[j+1]];
	      for (d = dn; d <= dx; d++, dp_v++) {
		Rbeta[cm->M][j][d] = ESL_MAX(Rbeta[cm->M][j][d], (Rbeta[v][jp_v+sdr][dp_v+sdr] + cm->endsc[v] + escore));
	      }
	      break;
	      
	    case EMITNONE:
	      for (d = dn; d <= dx; d++, dp_v++) {
	      Rbeta[cm->M][j][d] = ESL_MAX(Rbeta[cm->M][j][d], (Rbeta[v][jp_v+sdr][dp_v+sdr] + cm->endsc[v]));
	      }
	      break;
	    }
	  }
	} /* end of if(do_R_v) */
      } /* end of calculating EL scores */
    } /* end of if !StateIsDetached() */
  } /* end loop over decks v. */

  /* Deal with last step needed for local alignment 
   * w.r.t. ends: left-emitting, EL->EL transitions. (EL = deck at M.)
   */
  if (cm->flags & CMH_LOCAL_END) {
    if(cp9b->Jvalid[cm->M]) { 
      for (j = L; j > 0; j--) { /* careful w/ boundary here */
	for (d = j-1; d >= 0; d--) { /* careful w/ boundary here */
	  Jbeta[cm->M][j][d] = ESL_MAX(Jbeta[cm->M][j][d], (Jbeta[cm->M][j][d+1] + cm->el_selfsc));
	}
      }
    }
    if(fill_L && cp9b->Lvalid[cm->M]) { 
      for (j = L; j > 0; j--) { /* careful w/ boundary here */
	for (d = j-1; d >= 0; d--) { /* careful w/ boundary here */
	  Lbeta[cm->M][j][d] = ESL_MAX(Lbeta[cm->M][j][d], (Lbeta[cm->M][j][d+1] + cm->el_selfsc));
	}
      }
    }
    if(fill_R && cp9b->Rvalid[cm->M]) { 
      for (j = L; j > 0; j--) { /* careful w/ boundary here */
	for (d = j-1; d >= 0; d--) { /* careful w/ boundary here */
	  Rbeta[cm->M][j][d] = ESL_MAX(Rbeta[cm->M][j][d], (Rbeta[cm->M][j][d+1] + cm->el_selfsc));
	}
      }
    }
  }

  fail1_flag = FALSE;
  fail2_flag = FALSE;
  if(do_check) {
    /* Check for consistency between the Inside alpha matrix and the
     * Outside beta matrix. we assume the Inside CYK parse score
     * (optsc) is the optimal score, so for all v,j,d:
     * 
     * Jalpha[v][j][d] + Jbeta[v][j][d] <= optsc
     * Lalpha[v][j][d] + Lbeta[v][j][d] <= optsc
     * Ralpha[v][j][d] + Rbeta[v][j][d] <= optsc
     *
     * Further, we know that each residue must be emitted by a state
     * in the optimal parse. So as we do the above check, we determine
     * when we're in a cell that may be involved in the optimal parse
     * (the sum of the Inside and Outside scores are equal to the
     * optimal parse score), if that cell corresponds to a left
     * emitter emitting position i, we know an emitted i has been
     * observed in an optimal parse and set optseen[i] to TRUE.
     * Likewise, if that cell corresponds to a right emitter emitting
     * position j, we update optseen[j] to TRUE. At the end of the
     * check optseen[i] should be TRUE for all i in the range
     * [1..L].
     *
     * Note that we don't ensure that all of our presumed optimal
     * cells make up a valid parse, so it is possible we could pass
     * this check even if the Inside and Outside matrices are
     * inconsistent (i.e. there's a bug in the implementation of one
     * and/or the other) but that should be extremely unlikely.  If we
     * do this test many times for many different models and pass, we
     * should be confident we have consistent implementations.
     * 
     * This is an expensive check and should only be done while
     * debugging.
     */
    ESL_ALLOC(optseen, sizeof(int) * (L+1));
    esl_vec_ISet(optseen, L+1, FALSE);
    vmax  = (cm->flags & CMH_LOCAL_END) ? cm->M : cm->M-1;
    if     (preset_mode == TRMODE_J) optsc = Jalpha[0][jp_0][Lp_0];
    else if(preset_mode == TRMODE_L) optsc = Lalpha[0][jp_0][Lp_0];
    else if(preset_mode == TRMODE_R) optsc = Ralpha[0][jp_0][Lp_0];
    else if(preset_mode == TRMODE_T) optsc = Talpha[0][jp_0][Lp_0];
    /* define bit score difference tolerance, somewhat arbitrarily: 
     * clen <= 200: tolerance is 0.001; then a function of clen: 
     * clen == 1000 tolerance is 0.005, 
     * clen == 2000, tolerance is 0.01.
     *
     * I did this b/c with tests with SSU_rRNA_eukarya I noticed
     * failures with bit score differences up to 0.004 or so.  This
     * could mean a bug, but I couldn't get any average sized model to
     * fail with a difference above 0.001, so I blamed it on
     * precision. I'm not entirely convinced it isn't a bug but
     * until I see a failure on a smaller model it seems precision
     * is the most likely explanation, right?  
     */ 
    tol = ESL_MAX(1e-3, (float) cm->clen / 200000.); 
    for(v = 0; v <= vmax; v++) { 
      do_J_v = cp9b->Jvalid[v]           ? TRUE : FALSE;
      do_L_v = cp9b->Lvalid[v] && fill_L ? TRUE : FALSE;
      do_R_v = cp9b->Rvalid[v] && fill_R ? TRUE : FALSE;
      do_T_v = cp9b->Tvalid[v] && fill_T ? TRUE : FALSE;
      jn = (v == cm->M) ? 1 : jmin[v];
      jx = (v == cm->M) ? L : jmax[v];
      for(j = jn; j <= jx; j++) { 
	jp_v = (v == cm->M) ? j : j - jmin[v];
	dn   = (v == cm->M) ? 0 : hd_min(cp9b, v, jp_v);
	dx   = (v == cm->M) ? j : hd_max(cp9b, v, jp_v);
	for(d = dn; d <= dx; d++) { 
	  dp_v = (v == cm->M) ? d : d - hd_min(cp9b, v, jp_v);
	  Jsc  = (do_J_v) ? Jalpha[v][jp_v][dp_v] + Jbeta[v][jp_v][dp_v] - optsc : IMPOSSIBLE;
	  Lsc  = (do_L_v) ? Lalpha[v][jp_v][dp_v] + Lbeta[v][jp_v][dp_v] - optsc : IMPOSSIBLE;
	  Rsc  = (do_R_v) ? Ralpha[v][jp_v][dp_v] + Rbeta[v][jp_v][dp_v] - optsc : IMPOSSIBLE;
	  Tsc  = (do_T_v) ? Talpha[v][jp_v][dp_v] + Tbeta[v][jp_v][dp_v] - optsc : IMPOSSIBLE;
	  if(Jsc > tol) { 
	    printf("v: %d j: %d d: %d\n", v, j, d);
	    printf("Check 1 J failure: v: %4d j: %4d d: %4d (%.4f + %.4f) %.4f > %.4f\n", 
		   v, j, d, Jalpha[v][jp_v][dp_v], Jbeta[v][jp_v][dp_v], Jalpha[v][jp_v][dp_v] + Jbeta[v][jp_v][dp_v], optsc);
	    fail1_flag = TRUE;
	  }
	  if(Lsc > tol) { 
	    printf("Check 1 L failure: v: %4d j: %4d d: %4d (%.4f + %.4f) %.4f > %.4f\n", 
		   v, j, d, Lalpha[v][jp_v][dp_v], Lbeta[v][jp_v][dp_v], Lalpha[v][jp_v][dp_v] + Lbeta[v][jp_v][dp_v], optsc);
	    fail1_flag = TRUE;
	  }
	  if(Rsc > tol) { 
	    printf("Check 1 R failure: v: %4d j: %4d d: %4d (%.4f + %.4f) %.4f > %.4f\n", 
		   v, j, d, Ralpha[v][jp_v][dp_v], Rbeta[v][jp_v][dp_v], Ralpha[v][jp_v][dp_v] + Rbeta[v][jp_v][dp_v], optsc);
	    fail1_flag = TRUE;
	  }
	  if(Tsc > tol) { 
	    printf("Check 1 T failure: v: %4d j: %4d d: %4d (%.4f + %.4f) %.4f > %.4f\n", 
		   v, j, d, Talpha[v][jp_v][dp_v], Tbeta[v][jp_v][dp_v], Talpha[v][jp_v][dp_v] + Tbeta[v][jp_v][dp_v], optsc);
	    fail1_flag = TRUE;
	  }
	  if((((do_J_v && fabs(Jsc) < tol) || (do_L_v && fabs(Lsc) < tol)) && 
	      (cm->sttype[v] == MP_st || cm->sttype[v] == ML_st || cm->sttype[v] == IL_st || (cm->sttype[v] == EL_st && d >0))) || 
	     ((do_R_v && fabs(Rsc) < tol) && cm->sttype[v] == EL_st && d >0)) { 
	    i = j-d+1;
	    /* i is accounted for by a parse with an optimal score */
	    optseen[i] = TRUE;
	    /*
	      if     (fabs(Jsc) < tol) printf("\tResidue %4d possibly accounted for by J matrix Left  emitter %2s cell [v:%4d][j:%4d][d:%4d]\n", i, Statetype(cm->sttype[v]), v, j, d);
	      else if(fabs(Lsc) < tol) printf("\tResidue %4d possibly accounted for by L matrix Left  emitter %2s cell [v:%4d][j:%4d][d:%4d]\n", i, Statetype(cm->sttype[v]), v, j, d);
	      else if(fabs(Rsc) < tol) printf("\tResidue %4d possibly accounted for by R matrix Left  emitter %2s cell [v:%4d][j:%4d][d:%4d]\n", i, Statetype(cm->sttype[v]), v, j, d);
	    */
	  }
	  if(((do_J_v && fabs(Jsc) < tol) || (do_R_v && fabs(Rsc) < tol)) && 
	     (cm->sttype[v] == MP_st || cm->sttype[v] == MR_st || cm->sttype[v] == IR_st)) { 
	    /* j is accounted for by a parse with an optimal score */
	    optseen[j] = TRUE;
	    /* 
	       if     (fabs(Jsc) < tol) printf("\tResidue %4d possibly accounted for by J matrix Right emitter %2s cell [v:%4d][j:%4d][d:%4d]\n", j, Statetype(cm->sttype[v]), v, j, d);
	       else if(fabs(Rsc) < tol) printf("\tResidue %4d possibly accounted for by R matrix Right emitter %2s cell [v:%4d][j:%4d][d:%4d]\n", j, Statetype(cm->sttype[v]), v, j, d);
	    */
	  }
	}
      }
    }
    for(j = 1; j <= L; j++) { 
      if(optseen[j] == FALSE) { 
	printf("Check 2 failure: residue %d not emitted in the optimal parsetree\n", j);
	fail2_flag = TRUE;
      }	      
    }
    free(optseen);
  }
  if(fail1_flag || fail2_flag) for(j = 1; j <= L; j++) printf("dsq[%4d]: %4d\n", j, dsq[j]);

#if eslDEBUGLEVEL >= 2
  /* Uncomment to dump matrix to file. Careful...this could be very large. */
  /* FILE *fp1; fp1 = fopen("tmp.tru_ocykhbmx", "w");   cm_tr_hb_mx_Dump(fp1, mx, preset_mode, TRUE); fclose(fp1); */
#endif

  if(do_check) {
    if     (fail1_flag) ESL_FAIL(eslFAIL, errbuf, "TrCYKHB Inside/Outside check1 FAILED.");
    else if(fail2_flag) ESL_FAIL(eslFAIL, errbuf, "TrCYKHB Inside/Outside check2 FAILED.");
    ESL_DPRINTF1(("#DEBUG: SUCCESS! TrCYKHB Inside/Outside checks PASSED.\n"));
  }

  if     (preset_mode == TRMODE_J) optsc = Jalpha[0][jp_0][Lp_0];
  else if(preset_mode == TRMODE_L) optsc = Lalpha[0][jp_0][Lp_0];
  else if(preset_mode == TRMODE_R) optsc = Ralpha[0][jp_0][Lp_0];
  else if(preset_mode == TRMODE_T) optsc = Talpha[0][jp_0][Lp_0];
  ESL_DPRINTF1(("#DEBUG: \tcm_TrCYKOutsideAlignHB() sc : %f (sc is from Inside!)\n", optsc));

  return eslOK;

 ERROR:
  ESL_FAIL(status, errbuf, "Out of memory");
  return status; /* NEVER REACHED */
} 

/* Function: cm_TrOutsideAlign()
 * Date:     EPN, Mon Sep 19 14:48:30 2011
 *
 * Purpose: Run the truncated outside algorithm. Non-banded version.
 *           A CM_TR_MX DP matrix must be passed in.  Very similar to
 *           cm_TrCYKOutsideAlign() but calculates summed log probs of
 *           all likely parses instead of the most likely parse.
 *           i.e. uses log sum operations instead of max's.  Meaning of
 *           cells:
 *
 *           Jbeta[v][j][d]: summed log prob of all parsetrees that
 *                           emit 1..i-1 and j+1..L and pass through 
 *                           v in Joint marginal mode at j,d.
 *           Lbeta[v][j][d]: summed log prob of all parsetrees that
 *                           emit 1..i-1 and j+1..L and pass through
 *                           v in Left marginal mode at j,d.
 *           Rbeta[v][j][d]: summed log prob of all parsetrees that
 *                           emit 1..i-1 and j+1..L and pass through 
 *                           v in Right marginal mode at j,d.
 *
 * Args:     cm          - the model    [0..M-1]
 *           errbuf      - char buffer for reporting errors
 *           dsq         - the digitized sequence
 *           L           - length of the dsq to align
 *           size_limit  - max number of Mb for DP matrix, if matrix is bigger return eslERANGE 
 *           preset_mode - TRMODE_J, TRMODE_L, TRMODE_R, or TRMODE_T, the pre-determined
 *                         alignment mode, we'll only allow alignments in this mode.
 *           pass_idx    - pipeline pass index, indicates what truncation penalty to use
 *           do_check    - TRUE to attempt to check matrices for correctness
 *           mx          - the dp matrix, only cells within bands in cp9b will be valid
 *           ins_mx      - the dp matrix from the CYK Inside run calculation 
 *                         (performed by cm_TrCYKInsideAlign(), required)
 *
 * Returns:  <eslOK> on success
 *
 * Throws:   <eslERANGE> if required CM_TR_HB_MX size exceeds <size_limit>
 *           <eslFAIL>   if <do_check>==TRUE and we fail a test
 *           In either of these cases, alignment has been aborted.
 */
int
cm_TrOutsideAlign(CM_t *cm, char *errbuf, ESL_DSQ *dsq, int L, float size_limit, char preset_mode, int pass_idx,
		  int do_check, CM_TR_MX *mx, CM_TR_MX *ins_mx)
{
  int      status;
  int      v,y,z;	       /* indices for states */
  int      j,d,i,k;	       /* indices in sequence dimensions */
  float    Jsc,Lsc,Rsc,Tsc;    /* temporary variables holding a float score */
  float    optsc;              /* the Inside score */
  float    escore;	       /* an emission score, tmp variable */
  int      voffset;	       /* index of v in t_v(y) transition scores */

  /* variables used only if do_check */
  int      fail_flag = FALSE; /* set to TRUE if do_check and we see a problem */
  int      vmax;              /* i, offset in the matrix */
  float    tol;                /* tolerance for differences in bit scores */

  /* indices used in the depths of the DP recursion */
  int      sd;                 /* StateDelta(cm->sttype[y]) */
  int      sdl;                /* StateLeftDelta(cm->sttype[y] */
  int      sdr;                /* StateRightDelta(cm->sttype[y] */

  /* other variables used in truncated version, but not standard version (not in cm_OutsideAlign()) */
  int   fill_L, fill_R, fill_T; /* must we fill in the L, R, and T matrices? */
  int   pty_idx;                /* index for truncation penalty, determined by pass_idx */
  float trpenalty;              /* truncation penalty, differs based on pty_idx and if we're local or global */

  /* DP matrix variables */
  float ***Jbeta   = mx->Jdp;     /* pointer to the outside Jbeta DP matrix */
  float ***Lbeta   = mx->Ldp;     /* pointer to the outside Lbeta DP matrix */
  float ***Rbeta   = mx->Rdp;     /* pointer to the outside Rbeta DP matrix */
  float ***Tbeta   = mx->Tdp;     /* pointer to the outside Tbeta DP matrix */

  float ***Jalpha  = ins_mx->Jdp; /* pointer to the precalc'ed inside Jalpha DP matrix */
  float ***Lalpha  = ins_mx->Ldp; /* pointer to the precalc'ed inside Lalpha DP matrix */
  float ***Ralpha  = ins_mx->Rdp; /* pointer to the precalc'ed inside Ralpha DP matrix */
  float ***Talpha  = ins_mx->Tdp; /* pointer to the precalc'ed inside Talpha DP matrix, only used to possibly get optsc */

  /* Allocations and initializations */
  if (preset_mode != TRMODE_J && preset_mode != TRMODE_L && preset_mode != TRMODE_R && preset_mode != TRMODE_T) ESL_FAIL(eslEINVAL, errbuf, "cm_TrOutsideAlign(): preset_mode is not J, L, R, or T");
  if((status = cm_TrFillFromMode(preset_mode, &fill_L, &fill_R, &fill_T)) != eslOK) ESL_FAIL(status, errbuf, "cm_TrOutsideAlign(), bogus mode: %d", preset_mode);

  /* Determine the truncation penalty index, from the pass_idx */
  if((pty_idx = cm_tr_penalties_IdxForPass(pass_idx)) == -1) ESL_FAIL(eslEINCOMPAT, errbuf, "cm_TrOutsideAlign(), unexpected pass idx: %d", pass_idx);

  /* grow the matrices based on the current sequence and bands */
  if((status = cm_tr_mx_GrowTo(cm, mx, errbuf, L, size_limit)) != eslOK) return status;

  /* initialize all cells of the matrix to IMPOSSIBLE */
  if(mx->Jncells_valid > 0)           esl_vec_FSet(mx->Jdp_mem, mx->Jncells_valid, IMPOSSIBLE);
  if(mx->Lncells_valid > 0 && fill_L) esl_vec_FSet(mx->Ldp_mem, mx->Lncells_valid, IMPOSSIBLE);
  if(mx->Rncells_valid > 0 && fill_R) esl_vec_FSet(mx->Rdp_mem, mx->Rncells_valid, IMPOSSIBLE);
  if(mx->Tncells_valid > 0 && fill_T) esl_vec_FSet(mx->Tdp_mem, mx->Tncells_valid, IMPOSSIBLE); 

  /* initialize cells in the special ROOT_S deck corresponding to full sequence alignments to 0.0 */
  if     (preset_mode == TRMODE_J) Jbeta[0][L][L] = 0.; /* a full Joint    alignment is outside this cell */
  else if(preset_mode == TRMODE_L) Lbeta[0][L][L] = 0.; /* a full Left     alignment is outside this cell */
  else if(preset_mode == TRMODE_R) Rbeta[0][L][L] = 0.; /* a full Right    alignment is outside this cell */
  else if(preset_mode == TRMODE_T) Tbeta[0][L][L] = 0.; /* a full Terminal alignment is outside this cell */
  else ESL_FAIL(eslEINVAL, errbuf, "cm_TrOutsideAlign() preset_mode %d is invalid", preset_mode);

  /* set cells corresponding to legal truncated begin entry states to
   * the appropriate penalty. In truncated alignment the only way out
   * of ROOT_S in local or global mode is via a 'truncated begin' with
   * a score (penalty) from cm->trp into any emitting state. The
   * penalty was calculated in cm_tr_penalties_Create() and differs
   * depending on whether we are in local or global mode and the value
   * of 'pty_idx' which was passed in.
   */
  for(v = 0; v < cm->M; v++) { 
    trpenalty = (cm->flags & CMH_LOCAL_BEGIN) ? cm->trp->l_ptyAA[pty_idx][v] : cm->trp->g_ptyAA[pty_idx][v];
    if(NOT_IMPOSSIBLE(trpenalty)) { 
      if(preset_mode == TRMODE_J) Jbeta[v][L][L] = trpenalty; /* a full Joint alignment is outside this cell */
      if(preset_mode == TRMODE_L) Lbeta[v][L][L] = trpenalty; /* a full Left  alignment is outside this cell */
      if(preset_mode == TRMODE_R) Rbeta[v][L][L] = trpenalty; /* a full Right alignment is outside this cell */
      if(preset_mode == TRMODE_T && cm->sttype[v] == B_st) { 
	Tbeta[v][L][L] = trpenalty; /* a full Terminal alignment is outside this cell */
      }
    }
  }

  /* main loop down through the decks */
  for (v = 1; v < cm->M; v++) { /* start at state 1 because we set all values for ROOT_S state 0 above */
    if(! StateIsDetached(cm, v)) { /* skip detached inserts, they're cells will remain IMPOSSIBLE */
      sd  = StateDelta(cm->sttype[v]);
      sdr = StateRightDelta(cm->sttype[v]);
      
      if (cm->stid[v] == BEGL_S) { /* BEGL_S */
	y = cm->plast[v];	/* the parent bifurcation    */
	z = cm->cnum[y];	/* the other (right) S state */
	for(j = 0; j <= L; j++) { 
	  for (d = 0; d <= j; d++) {
	    for (k = 0; k <= (L-j); k++) {
	      Jbeta[v][j][d] = FLogsum(Jbeta[v][j][d], Jbeta[y][j+k][d+k] + Jalpha[z][j+k][k]); /* A */
	      if(fill_L) { 
		Jbeta[v][j][d] = FLogsum(Jbeta[v][j][d], Lbeta[y][j+k][d+k] + Lalpha[z][j+k][k]); /* B */
	      }
	      if(fill_R) { 
		Rbeta[v][j][d] = FLogsum(Rbeta[v][j][d], Rbeta[y][j+k][d+k] + Jalpha[z][j+k][k]); /* C */
		if(fill_T && fill_L && d == j && (j+k) == L) { 
		  Rbeta[v][j][d] = FLogsum(Rbeta[v][j][d], Tbeta[y][j+k][d+k] + Lalpha[z][j+k][k]); /* D */
		  /* Note: Tbeta[y][j+k==L][d+k==L] will be 0.0 or
		   * IMPOSSIBLE because it was initialized that
		   * way. That T cell includes the full target 1..L
		   * (any valid T alignment must because we must
		   * account for the full target) rooted at a B state,
		   * and a transition from that B state to this BEGL_S
		   * is always probability 1.0.
		   */
		}
	      }
	    }
	    if(fill_L) { 
	      Jbeta[v][j][d] = FLogsum(Jbeta[v][j][d], Lbeta[y][j][d]); /* entire sequence on left, no sequence on right, k == 0 */
	      Lbeta[v][j][d] = FLogsum(Lbeta[v][j][d], Lbeta[y][j][d]); /* entire sequence on left, no sequence on right, k == 0 */
	    }
	  }
	}
      } /* end of 'if (cm->stid[v] == BEGL_S */
      else if (cm->stid[v] == BEGR_S) {
	y = cm->plast[v];   /* the parent bifurcation    */
	z = cm->cfirst[y];  /* the other (left) S state  */
	for(j = 0; j <= L; j++) { 
	  for (d = 0; d <= j; d++) {
	    i = j-d+1;
	    for (k = 0; k <= (j-d); k++) {
	      Jbeta[v][j][d] = FLogsum(Jbeta[v][j][d], Jbeta[y][j][d+k] + Jalpha[z][j-d][k]); /* A */
	      if(fill_R) { 
		Jbeta[v][j][d] = FLogsum(Jbeta[v][j][d], Rbeta[y][j][d+k] + Ralpha[z][j-d][k]); /* C */
	      }
	      if(fill_L) { 
		Lbeta[v][j][d] = FLogsum(Lbeta[v][j][d], Lbeta[y][j][d+k] + Jalpha[z][j-d][k]); /* B */
		if(fill_R && fill_T && k == (i-1) && j == L) { 
		  Lbeta[v][j][d] = FLogsum(Lbeta[v][j][d], Tbeta[y][j][d+k] + Ralpha[z][j-d][k]); /* D */
		  /* Note: Tbeta[y][j==L][d+k==L] will be 0.0 or
		   * IMPOSSIBLE because it was initialized that
		   * way. That T cell includes the full target 1..L
		   * (any valid T alignment must because we must
		   * account for the full target) rooted at a B state,
		   * and a transition from that B state to this BEGR_S
		   * is always probability 1.0.
		   */
		}
	      }
	    }
	    if(fill_R) { 
	      Jbeta[v][j][d] = FLogsum(Jbeta[v][j][d], Rbeta[y][j][d]); /* entire sequence on right, no sequence on left, k == 0 */
	      Rbeta[v][j][d] = FLogsum(Rbeta[v][j][d], Rbeta[y][j][d]); /* entire sequence on right, no sequence on left, k == 0 */
	    }
	  }
	}
      } /* end of 'else if (cm->stid[v] == BEGR_S */
      else { /* (cm->sttype[v] != BEGL_S && cm->sttype[v] != BEGR_S */ 
	for (j = L; j >= 0; j--) {
	  i = 1;
	  for (d = j; d >= 0; d--, i++) {
	    for (y = cm->plast[v]; y > cm->plast[v]-cm->pnum[v]; y--) {
	      /* mind the following sneaky if statement: in truncated
	       * aln, the only way out of state 0 is through a
	       * truncated begin, which we handled above (search for
	       * 'trpenalty'). If we're in local mode transitions out
	       * of 0 will have IMPOSSIBLE scores, but NOT if we're in
	       * glocal mode, so we need this 'if'.
	       */
	      if(y != 0) { 
		voffset = v - cm->cfirst[y]; /* gotta calculate the transition score index for t_y(v) */
		sd  = StateDelta(cm->sttype[y]);
		sdl = StateLeftDelta(cm->sttype[y]);
		sdr = StateRightDelta(cm->sttype[y]);
		switch(cm->sttype[y]) {
		case MP_st: 
		  if(j != L && d != j) { 
		    escore = cm->oesc[y][dsq[i-1]*cm->abc->Kp+dsq[j+1]];
		    Jbeta[v][j][d] = FLogsum(Jbeta[v][j][d], Jbeta[y][j+sdr][d+sd] + cm->tsc[y][voffset] + escore);
		  }
		  if(fill_L && j == L && d != j)  { /* only allow transition from L if we haven't emitted any residues rightwise (j==L) */
		    escore = cm->lmesc[y][dsq[i-1]];
		    Jbeta[v][j][d] = FLogsum(Jbeta[v][j][d], Lbeta[y][j][d+sdl]     + cm->tsc[y][voffset] + escore);
		    Lbeta[v][j][d] = FLogsum(Lbeta[v][j][d], Lbeta[y][j][d+sdl]     + cm->tsc[y][voffset] + escore);
		  }
		  if(fill_R && i == 1 && j != L) { /* only allow transition from R if we haven't emitted any residues leftwise (i==1) */
		    escore = cm->rmesc[y][dsq[j+1]];
		    Jbeta[v][j][d] = FLogsum(Jbeta[v][j][d], Rbeta[y][j+sdr][d+sdr] + cm->tsc[y][voffset] + escore);
		    Rbeta[v][j][d] = FLogsum(Rbeta[v][j][d], Rbeta[y][j+sdr][d+sdr] + cm->tsc[y][voffset] + escore);
		  }
		  break;
		case ML_st:
		case IL_st: 
		  if (d != j) { 
		    escore = cm->oesc[y][dsq[i-1]];
		    Jbeta[v][j][d]            = FLogsum(Jbeta[v][j][d], Jbeta[y][j][d+sd]     + cm->tsc[y][voffset] + escore);
		    if(fill_L) Lbeta[v][j][d] = FLogsum(Lbeta[v][j][d], Lbeta[y][j][d+sd]     + cm->tsc[y][voffset] + escore);
		  }
		  if(fill_R && i == 1 && /* only allow transition from R if we haven't emitted any residues leftwise (i==1) */
		     v != y ) {          /* will only happen if v == IL, we don't allow silent self transitions from IL->IL */
		    Jbeta[v][j][d] = FLogsum(Jbeta[v][j][d], Rbeta[y][j][d]        + cm->tsc[y][voffset]);
		    Rbeta[v][j][d] = FLogsum(Rbeta[v][j][d], Rbeta[y][j][d]        + cm->tsc[y][voffset]);
		  }
		  break;
		case MR_st:
		case IR_st:
		  if (j != L) { 
		    escore = cm->oesc[y][dsq[j+1]];
		    Jbeta[v][j][d]            = FLogsum(Jbeta[v][j][d], Jbeta[y][j+sdr][d+sd] + cm->tsc[y][voffset] + escore);
		    if(fill_R) Rbeta[v][j][d] = FLogsum(Rbeta[v][j][d], Rbeta[y][j+sdr][d+sd] + cm->tsc[y][voffset] + escore);
		  }
		  if(fill_L && j == L && /* only allow transition from R if we haven't emitted any residues rightwise (j==L) */
		     v != y) {           /* will only happen if v == IR, we don't allow silent self transitions from IR->IR */
		    Jbeta[v][j][d] = FLogsum(Jbeta[v][j][d], Lbeta[y][j][d]        + cm->tsc[y][voffset]);
		    Lbeta[v][j][d] = FLogsum(Lbeta[v][j][d], Lbeta[y][j][d]        + cm->tsc[y][voffset]);
		  }
		  break;
		case S_st:
		case E_st:
		case D_st:
		  Jbeta[v][j][d]            = FLogsum(Jbeta[v][j][d], Jbeta[y][j][d] + cm->tsc[y][voffset]);
		  if(fill_L) Lbeta[v][j][d] = FLogsum(Lbeta[v][j][d], Lbeta[y][j][d] + cm->tsc[y][voffset]);
		  if(fill_R) Rbeta[v][j][d] = FLogsum(Rbeta[v][j][d], Rbeta[y][j][d] + cm->tsc[y][voffset]);
		  break;
		} /* end of switch(cm->sttype[y] */  
	      } /* end of sneaky if y != 0 */
	    }  /* ends for loop over parent states. we now know beta[v][j][d] for this d */
	    if (Jbeta[v][j][d] < IMPOSSIBLE) Jbeta[v][j][d] = IMPOSSIBLE;
	  } /* ends loop over d. We know all beta[v][j][d] in this row j and state v */
	} /* end loop over j. We know beta for this whole state */
      } /* end of 'else' (if cm->sttype[v] != BEGL_S, BEGR_S) */
    } /* end of 'if(! StateIsDetached(cm, v))' */
    /* we're done calculating deck v for everything but local ends */
      
    /* deal with local end transitions v->EL J matrix only (EL = deck at M.) */
    if ((cm->flags & CMH_LOCAL_END) && NOT_IMPOSSIBLE(cm->endsc[v])) {
      sd  = StateDelta(cm->sttype[v]);      /* note sd  is for state v */
      sdl = StateLeftDelta(cm->sttype[v]);  /* note sdl is for state v */
      sdr = StateRightDelta(cm->sttype[v]); /* note sdr is for state v */
      
      for (j = 0; j <= L; j++) { 
	for (d = 0; d <= j; d++) {
	  i = j-d+1;
	  switch (cm->sttype[v]) {
	  case MP_st: 
	    if (j != L && d != j) { 
	      escore = cm->oesc[v][dsq[i-1]*cm->abc->Kp+dsq[j+1]];
	      Jbeta[cm->M][j][d] = FLogsum(Jbeta[cm->M][j][d], (Jbeta[v][j+sdr][d+sd] + cm->endsc[v] + escore));
	    }
	    if(fill_L && j == L && d != j) { /* only allow transition from L if we haven't emitted any residues rightwise (j==L) */
	      escore = cm->lmesc[v][dsq[i-1]];
	      Lbeta[cm->M][j][d] = FLogsum(Lbeta[cm->M][j][d], (Lbeta[v][j][d+sdl] + cm->endsc[v] + escore));
	    }
	    if(fill_R && i == 1 && j != L) { /* only allow transition from R if we haven't emitted any residues leftwise (i==1) */
	      escore = cm->rmesc[v][dsq[j+1]];
	      Rbeta[cm->M][j][d] = FLogsum(Rbeta[cm->M][j][d], (Rbeta[v][j+sdr][d+sdr] + cm->endsc[v] + escore));
	    }
	    break;
	  case ML_st:
	  case IL_st:
	    if (d != j) { 
	      escore = cm->oesc[v][dsq[i-1]];
	      Jbeta[cm->M][j][d]            = FLogsum(Jbeta[cm->M][j][d], (Jbeta[v][j][d+sd]  + cm->endsc[v] + escore));
	      if(fill_L) Lbeta[cm->M][j][d] = FLogsum(Lbeta[cm->M][j][d], (Lbeta[v][j][d+sdl] + cm->endsc[v] + escore));
	    }
	    if(fill_R && i == 1) { /* only allow transition from R if we haven't emitted any residues leftwise (i == 1) */
	      Rbeta[cm->M][j][d] = FLogsum(Rbeta[cm->M][j][d], Rbeta[v][j][d] + cm->endsc[v]);
	    }
	    break;
	  case MR_st:
	  case IR_st:
	    if(j != L) { 
	      escore = cm->oesc[v][dsq[j+1]];
	      Jbeta[cm->M][j][d]            = FLogsum(Jbeta[cm->M][j][d], (Jbeta[v][j+sdr][d+sd]  + cm->endsc[v] + escore));
	      if(fill_R) Rbeta[cm->M][j][d] = FLogsum(Rbeta[cm->M][j][d], (Rbeta[v][j+sdr][d+sdr] + cm->endsc[v] + escore));
	    }
	    if(fill_L && j == L) { /* only allow transition from L if we haven't emitted any residues rightwise (j == L) */
	      Lbeta[cm->M][j][d] = FLogsum(Lbeta[cm->M][j][d], Lbeta[v][j][d] + cm->endsc[v]);
	    }
	    break;
	  case S_st:
	  case D_st:
	  case E_st:
	    Jbeta[cm->M][j][d]            = FLogsum(Jbeta[cm->M][j][d], (Jbeta[v][j+sdr][d+sd] + cm->endsc[v]));
	    if(fill_L) Lbeta[cm->M][j][d] = FLogsum(Lbeta[cm->M][j][d], (Lbeta[v][j+sdr][d+sd] + cm->endsc[v]));
	    if(fill_R) Rbeta[cm->M][j][d] = FLogsum(Rbeta[cm->M][j][d], (Rbeta[v][j+sdr][d+sd] + cm->endsc[v]));
	    break;
	  }
	}
      }
    }
  }
  /* Deal with last step needed for local alignment 
   * w.r.t. ends: left-emitting, EL->EL transitions. (EL = deck at M.)
   */
  if (cm->flags & CMH_LOCAL_END) {
    for (j = L; j > 0; j--) { /* careful w/ boundary here */
      for (d = j-1; d >= 0; d--) { /* careful w/ boundary here */
	Jbeta[cm->M][j][d]            = FLogsum(Jbeta[cm->M][j][d], Jbeta[cm->M][j][d+1] + cm->el_selfsc);
	if(fill_L) Lbeta[cm->M][j][d] = FLogsum(Lbeta[cm->M][j][d], Lbeta[cm->M][j][d+1] + cm->el_selfsc);
	if(fill_R) Rbeta[cm->M][j][d] = FLogsum(Rbeta[cm->M][j][d], Rbeta[cm->M][j][d+1] + cm->el_selfsc);
      }
    }
  }

  fail_flag = FALSE;
  if(do_check) { 
    /* Check for consistency between the Inside alpha matrix and the
     * Outside beta matrix. If the Inside score (optsc) really is
     * the log sum of all possible parsetrees that emit the full
     * target sequence 1..L, then for all v,j,d: 
     * 
     * Jalpha[v][j][d] + Jbeta[v][j][d] <= optsc
     * Lalpha[v][j][d] + Lbeta[v][j][d] <= optsc
     * Ralpha[v][j][d] + Rbeta[v][j][d] <= optsc
     * Talpha[v][j][d] + Tbeta[v][j][d] <= optsc
     *
     * We do a more extensive check in cm_TrCYKOutsideAlign(), but
     * it doesn't apply here, because we've summed all parsetrees
     * instead of finding only the optimal one.
     *
     * Note that we don't check fill_L and fill_R variables
     * here, although they will have dictated whether we've filled
     * in the L and R matrices. If they're FALSE, those matrices
     * should remain as they've been initialized as all IMPOSSIBLE
     * values, so they won't cause us to fail our tests here.
     *
     * This is an expensive check and should only be done while
     * debugging.
     */
    vmax = (cm->flags & CMH_LOCAL_END) ? cm->M : cm->M-1;
    if     (preset_mode == TRMODE_J) optsc = Jalpha[0][L][L];
    else if(preset_mode == TRMODE_L) optsc = Lalpha[0][L][L];
    else if(preset_mode == TRMODE_R) optsc = Ralpha[0][L][L];
    else if(preset_mode == TRMODE_T) optsc = Talpha[0][L][L];
    /* define bit score difference tolerance, somewhat arbitrarily: 
     * clen <= 200: tolerance is 0.001; then a function of clen: 
     * clen == 1000 tolerance is 0.005, 
     * clen == 2000, tolerance is 0.01.
     *
     * I did this b/c with tests with SSU_rRNA_eukarya I noticed
     * failures with bit score differences up to 0.004 or so.  This
     * could mean a bug, but I couldn't get any average sized model to
     * fail with a difference above 0.001, so I blamed it on
     * precision. I'm not entirely convinced it isn't a bug but
     * until I see a failure on a smaller model it seems precision
     * is the most likely explanation, right?  
     */ 
    tol = ESL_MAX(1e-3, (float) cm->clen / 200000.); 
    for(v = 0; v <= vmax; v++) { 
      for(j = 1; j <= L; j++) { 
	for(d = 0; d <= j; d++) { 
	  Jsc  = Jalpha[v][j][d] + Jbeta[v][j][d] - optsc;
	  Lsc  = (fill_L) ? Lalpha[v][j][d] + Lbeta[v][j][d] - optsc : IMPOSSIBLE;
	  Rsc  = (fill_R) ? Ralpha[v][j][d] + Rbeta[v][j][d] - optsc : IMPOSSIBLE;
	  Tsc  = (fill_T && cm->sttype[v] == B_st) ? Talpha[v][j][d] + Tbeta[v][j][d] - optsc : IMPOSSIBLE;
	  if(Jsc > tol) { 
	    printf("Check J failure: v: %4d j: %4d d: %4d (%.4f + %.4f) %.4f > %.4f\n", 
		   v, j, d, Jalpha[v][j][d], Jbeta[v][j][d], Jalpha[v][j][d] + Jbeta[v][j][d], optsc);
	    fail_flag = TRUE;
	  }
	  if(Lsc > tol) { 
	    printf("Check L failure: v: %4d j: %4d d: %4d (%.4f + %.4f) %.4f > %.4f\n", 
		   v, j, d, Lalpha[v][j][d], Lbeta[v][j][d], Lalpha[v][j][d] + Lbeta[v][j][d], optsc);
	    fail_flag = TRUE;
	  }
	  if(Rsc > tol) { 
	    printf("Check R failure: v: %4d j: %4d d: %4d (%.4f + %.4f) %.4f > %.4f\n", 
		   v, j, d, Ralpha[v][j][d], Rbeta[v][j][d], Ralpha[v][j][d] + Rbeta[v][j][d], optsc);
	    fail_flag = TRUE;
	  }
	  if(cm->sttype[v] == B_st && Tsc > tol) { 
	    printf("Check 1 T failure: v: %4d j: %4d d: %4d (%.4f + %.4f) %.4f > %.4f\n", 
		   v, j, d, ins_mx->Tdp[v][j][d], Tbeta[v][j][d], ins_mx->Tdp[v][j][d] + Tbeta[v][j][d], optsc);
	    fail_flag = TRUE;
	  }
	}
      }
    }
    if(fail_flag) for(j = 1; j <= L; j++) printf("dsq[%4d]: %4d\n", j, dsq[j]);
  }

#if eslDEBUGLEVEL >= 2
  /* Uncomment to dump matrix to file. Careful...this could be very large. */
  /* FILE *fp1; fp1 = fopen("tmp.tru_omx", "w");   cm_tr_mx_Dump(fp1, mx, preset_mode, TRUE); fclose(fp1); */
#endif

  if(do_check) { 
    if  (fail_flag) ESL_FAIL(eslFAIL, errbuf, "Tr Inside/Outside check FAILED.");
    ESL_DPRINTF1(("#DEBUG: SUCCESS! Tr Inside/Outside check PASSED.\n"));
    /*printf("SUCCESS! Tr Inside/Outside check PASSED.\n");*/
  }

  if     (preset_mode == TRMODE_J) optsc = Jalpha[0][L][L];
  else if(preset_mode == TRMODE_L) optsc = Lalpha[0][L][L];
  else if(preset_mode == TRMODE_R) optsc = Ralpha[0][L][L];
  else if(preset_mode == TRMODE_T) optsc = Talpha[0][L][L];
  ESL_DPRINTF1(("#DEBUG: \tcm_TrOutsideAlign() sc : %f (sc is from Inside!)\n", optsc));

  return eslOK;
}


/* Function: cm_TrOutsideAlignHB()
 * Date:     EPN, Tue Oct 11 09:13:17 2011
 *
 * Purpose: Run the truncated outside algorithm. HMM banded version.
 *           See cm_TrOutsideAlign() for the non-banded version. The
 *           full target sequence 1..L is aligned.
 *
 *           A CM_TR_HB_MX DP matrix must be passed in.  Very similar to
 *           cm_TrCYKOutsideAlignHB() but calculates summed log probs of
 *           all likely parses instead of the most likely parse.
 *           i.e. uses log sum operations instead of max's.  Meaning of
 *           cells:
 *
 *           Jbeta[v][jp_v][dp_v]: summed log prob of all parsetrees that
 *                           emit 1..i-1 and j+1..L and pass through 
 *                           v in Joint marginal mode at j,d.
 *           Lbeta[v][jp_v][dp_v]: summed log prob of all parsetrees that
 *                           emit 1..i-1 and j+1..L and pass through
 *                           v in Left marginal mode at j,d.
 *           Rbeta[v][jp_v][dp_v]: summed log prob of all parsetrees that
 *                           emit 1..i-1 and j+1..L and pass through 
 *                           v in Right marginal mode at j,d.
 *
 *           Where jp_v = j-jmin[v] and dp_v = d-hdmin[v][jp_v];
 *
 * Args:     cm          - the model
 *           errbuf      - char buffer for reporting errors
 *           dsq         - the digitized sequence
 *           L           - length of the dsq to align
 *           size_limit  - max number of Mb for DP matrix, if matrix is bigger return eslERANGE 
 *           preset_mode - TRMODE_J, TRMODE_L, TRMODE_R, or TRMODE_T, the pre-determined
 *                         alignment mode, we'll only allow alignments in this mode.
 *           pass_idx    - pipeline pass index, indicates what truncation penalty to use
 *           do_check    - TRUE to attempt to check 
 *           mx          - the dp matrix, only cells within bands in cp9b will be valid
 *           ins_mx      - the dp matrix from the Inside run calculation (required)
 *
 * Returns:  <eslOK> on success
 *
 * Throws:   <eslERANGE> if required CM_TR_HB_MX size exceeds <size_limit>
 *           <eslFAIL>   if <do_check>==TRUE and we fail a test
 *           In either of these cases, alignment has been aborted.
 */
int
cm_TrOutsideAlignHB(CM_t *cm, char *errbuf, ESL_DSQ *dsq, int L, float size_limit, char preset_mode, int pass_idx,
		    int do_check, CM_TR_HB_MX *mx, CM_TR_HB_MX *ins_mx)
{
  int      status;
  int     *eldmax = NULL;   /* [0..L] sparse-EL upper d bound per EL row, see tr_hb_el_compute_dmax() */
  int      v,y,z;	       /* indices for states */
  float    Jsc,Lsc,Rsc,Tsc;    /* temporary variables holding a float score */
  int      j,d,i,k;	       /* indices in sequence dimensions */
  float  **esc_vAA;            /* ptr to cm->oesc, optimized emission scores */
  float    optsc;              /* optimal score in <preset_mode>, from Inside */
  float    escore;	       /* an emission score, tmp variable */
  int      voffset;	       /* index of v in t_v(y) transition scores */
  int      emitmode;           /* EMITLEFT, EMITRIGHT, EMITPAIR, EMITNONE, for state y */
  int      sd;                 /* StateDelta(cm->sttype[y]) */
  int      sdl;                /* StateLeftDelta(cm->sttype[y] */
  int      sdr;                /* StateRightDelta(cm->sttype[y] */

  /* variables used only if do_check */
  int      fail_flag = FALSE; /* set to TRUE if do_check and we see a problem */
  int      vmax;              /* i, offset in the matrix */
  float    tol;                /* tolerance for differences in bit scores */

  /* band related variables */
  int      dp_v;               /* d index for state v in alpha w/mem eff bands */
  int      dp_y;               /* d index for state y in alpha w/mem eff bands */
  int      kp_z;               /* k (in the d dim) index for state z in alpha w/mem eff bands */
  int      Lp;                 /* L index also changes depending on state */
  int      jp_v, jp_y, jp_z;   /* offset j index for states v, y, z */
  int      kmin, kmax;         /* temporary minimum/maximum allowed k */
  int      jn, jx;             /* current minimum/maximum j allowed */
  int      dn, dx;             /* current minimum/maximum d allowed */
  int      jp_0;               /* L offset in ROOT_S's (v==0) j band */
  int      Lp_0;               /* L offset in ROOT_S's (v==0) d band */
  int      vhdn, vhdx;         /* d band limits for state v at the current j (IL/IR block) */
  /* IL/IR block (brief 26_0821-240): parents' term rows for up to ILIR_NROWS rows j */
  int      tpr;                /* max number of term rows per row j: 3 * maxpnum */
  int      maxdw;              /* largest d band width of any state at any j, the length of a term row */
  float   *termA = NULL;       /* [0..ILIR_NROWS*tpr-1][0..maxdw-1] term rows */
  float   *t;                  /* the current term row */
  float  **opJ = NULL, **opL = NULL, **opR = NULL; /* [r*tpr..]: row r's J/L term rows in parent order; R: current row only */
  int     *opJn = NULL, *opJx = NULL, *opLn = NULL, *opLx = NULL, *opRn = NULL, *opRx = NULL; /* their dp_v ranges */
  int      jg, nr, r, maxw, dd, sv; /* first row and number of rows of a group, row index, widest row, d step, self term valid? */
  int      rhdn[ILIR_NROWS], rhdx[ILIR_NROWS], rself[ILIR_NROWS];               /* per row: v's d band; is v its own parent here? */
  int      rnJ[ILIR_NROWS], rnL[ILIR_NROWS], rsJ[ILIR_NROWS], rsL[ILIR_NROWS]; /* per row: number of J/L term rows; how many precede the self term */
  int      in0, in1, h0n, h0x, h1n, h1x, on, ox; /* parent y's j band and d bands at j and j+sdr; a term row's d range */
  float    sc, tsc;
  int      maxpnum;            /* max over v of cm->pnum[v] */
  int     *vhdnA = NULL;       /* [0..jmax[v]-jmin[v]] d band limits of v in the non-insert block (brief 26_0821-234) */
  int     *vhdxA = NULL;

  /* variables related to truncated alignment (not in cm_CYKInsideAlignHB() */
  int      fill_L, fill_R, fill_T; /* must we fill in the L, R, and T matrices? */
  int      do_J_v, do_J_y, do_J_z; /* must we fill J matrix deck for state v, y, z? */
  int      do_L_v, do_L_y, do_L_z; /* must we fill L matrix deck for state v, y, z? */
  int      do_R_v, do_R_y, do_R_z; /* must we fill R matrix deck for state v, y, z? */
  int      do_T_v, do_T_y;         /* is T matrix valid for state v, y?    */
  int      pty_idx;                /* index for truncation penalty, determined by pass_idx */
  float    trpenalty;              /* truncation penalty, differs based on pty_idx and if we're local or global */

  /* DP matrix variables */
  float ***Jbeta   = mx->Jdp;     /* pointer to the outside Jbeta DP matrix */
  float ***Lbeta   = mx->Ldp;     /* pointer to the outside Lbeta DP matrix */
  float ***Rbeta   = mx->Rdp;     /* pointer to the outside Rbeta DP matrix */
  float ***Tbeta   = mx->Tdp;     /* pointer to the outside Tbeta DP matrix */

  float ***Jalpha  = ins_mx->Jdp; /* pointer to the precalc'ed inside Jalpha DP matrix */
  float ***Lalpha  = ins_mx->Ldp; /* pointer to the precalc'ed inside Lalpha DP matrix */
  float ***Ralpha  = ins_mx->Rdp; /* pointer to the precalc'ed inside Ralpha DP matrix */
  float ***Talpha  = ins_mx->Tdp; /* pointer to the precalc'ed inside Talpha DP matrix, only used to possibly get optsc */

  /* ptrs to cp9b info, for convenience */
  CP9Bands_t *cp9b = cm->cp9b;
  int     *jmin    = cm->cp9b->jmin;  
  int     *jmax    = cm->cp9b->jmax;
  int    **hdmin   = cm->cp9b->hdmin;
  int    **hdmax   = cm->cp9b->hdmax;

  /* Allocations and initializations */
  esc_vAA = cm->oesc;            /* a ptr to the optimized emission scores */

  /* Determine which matrices we need to fill in, based on <preset_mode> */
  if (preset_mode != TRMODE_J && preset_mode != TRMODE_L && preset_mode != TRMODE_R && preset_mode != TRMODE_T) ESL_FAIL(eslEINVAL, errbuf, "cm_TrOutsideAlignHB(): preset_mode is not J, L, R, or T");
  if((status = cm_TrFillFromMode(preset_mode, &fill_L, &fill_R, &fill_T)) != eslOK) ESL_FAIL(status, errbuf, "cm_TrOutsideAlignHB(), bogus mode: %d", preset_mode);

  /* Determine the truncation penalty index, from the pass_idx */
  if((pty_idx = cm_tr_penalties_IdxForPass(pass_idx)) == -1) ESL_FAIL(eslEINCOMPAT, errbuf, "cm_TrOutsideAlignHB(), unexpected pass idx: %d", pass_idx);

  /* grow the matrix based on the current sequence and bands */
  if((status = cm_tr_hb_mx_GrowTo(cm, mx, errbuf, cm->cp9b, L, size_limit)) != eslOK) return status;

  /* initialize all cells of the matrix to IMPOSSIBLE */
  if(mx->Jncells_valid > 0)           esl_vec_FSet(mx->Jdp_mem, mx->Jncells_valid, IMPOSSIBLE);
  if(mx->Lncells_valid > 0 && fill_L) esl_vec_FSet(mx->Ldp_mem, mx->Lncells_valid, IMPOSSIBLE);
  if(mx->Rncells_valid > 0 && fill_R) esl_vec_FSet(mx->Rdp_mem, mx->Rncells_valid, IMPOSSIBLE);
  if(mx->Tncells_valid > 0 && fill_T) esl_vec_FSet(mx->Tdp_mem, mx->Tncells_valid, IMPOSSIBLE); 

  /* ensure a full alignment in <preset_mode> to ROOT_S (v==0) is allowed by the bands */
  if      (preset_mode == TRMODE_J && (! cp9b->Jvalid[0])) ESL_FAIL(eslEINVAL, errbuf, "cm_TrOutsideAlignHB() preset_mode is J but cp9b->Jvalid[0] is FALSE");
  else if (preset_mode == TRMODE_L && (! cp9b->Lvalid[0])) ESL_FAIL(eslEINVAL, errbuf, "cm_TrOutsideAlignHB() preset_mode is L but cp9b->Lvalid[0] is FALSE");
  else if (preset_mode == TRMODE_R && (! cp9b->Rvalid[0])) ESL_FAIL(eslEINVAL, errbuf, "cm_TrOutsideAlignHB() preset_mode is R but cp9b->Rvalid[0] is FALSE");
  else if (preset_mode == TRMODE_T && (! cp9b->Tvalid[0])) ESL_FAIL(eslEINVAL, errbuf, "cm_TrOutsideAlignHB() preset_mode is T but cp9b->Tvalid[0] is FALSE");

  if (jmin[0] > L        || jmax[0] < L)        ESL_FAIL(eslEINVAL, errbuf, "cm_TrOutsideAlignHB(): L (%d) is outside ROOT_S's j band (%d..%d)\n", L, jmin[0], jmax[0]);
  jp_0 = L - jmin[0];
  if (hd_min(cp9b, 0, jp_0) > L || hd_max(cp9b, 0, jp_0) < L) ESL_FAIL(eslEINVAL, errbuf, "cm_TrOutsideAlignHB(): L (%d) is outside ROOT_S's d band (%d..%d)\n", L, hd_min(cp9b, 0, jp_0), hd_max(cp9b, 0, jp_0));
  Lp_0 = L - hd_min(cp9b, 0, jp_0);

  /* initialize cells in the special ROOT_S deck corresponding to full sequence alignments to 0.0 */
  if     (preset_mode == TRMODE_J) Jbeta[0][jp_0][Lp_0] = 0.; /* a full Joint    alignment is outside this cell */
  else if(preset_mode == TRMODE_L) Lbeta[0][jp_0][Lp_0] = 0.; /* a full Left     alignment is outside this cell */
  else if(preset_mode == TRMODE_R) Rbeta[0][jp_0][Lp_0] = 0.; /* a full Right    alignment is outside this cell */
  else if(preset_mode == TRMODE_T) Tbeta[0][jp_0][Lp_0] = 0.; /* a full Terminal alignment is outside this cell */
  else ESL_FAIL(eslEINVAL, errbuf, "cm_TrOutsideAlignHB() preset_mode %d is invalid", preset_mode);

  /* set cells corresponding to legal truncated begin entry states to
   * the appropriate penalty. In truncated alignment the only way out
   * of ROOT_S in local or global mode is via a 'truncated begin' with
   * a score (penalty) from cm->trp into any emitting state. The
   * penalty was calculated in cm_tr_penalties_Create() and differs
   * depending on whether we are in local or global mode and the value
   * of 'pty_idx' which was passed in.
   */
  for(v = 0; v < cm->M; v++) { 
    if((L >= jmin[v]) && (L <= jmax[v])) {
      jp_v = L - jmin[v];
      if((L >= hd_min(cp9b, v, jp_v)) && L <= hd_max(cp9b, v, jp_v)) {
	Lp = L - hd_min(cp9b, v, jp_v);

	trpenalty = (cm->flags & CMH_LOCAL_BEGIN) ? cm->trp->l_ptyAA[pty_idx][v] : cm->trp->g_ptyAA[pty_idx][v];
	if(NOT_IMPOSSIBLE(trpenalty)) { 
	  do_J_v = cp9b->Jvalid[v]           ? TRUE : FALSE;
	  do_L_v = cp9b->Lvalid[v] && fill_L ? TRUE : FALSE;
	  do_R_v = cp9b->Rvalid[v] && fill_R ? TRUE : FALSE;
	  do_T_v = cp9b->Tvalid[v] && fill_T ? TRUE : FALSE;
	  if(preset_mode == TRMODE_J && do_J_v) Jbeta[v][jp_v][Lp] = trpenalty; /* a full Joint alignment is outside this cell */
	  if(preset_mode == TRMODE_L && do_L_v) Lbeta[v][jp_v][Lp] = trpenalty; /* a full Left  alignment is outside this cell */
	  if(preset_mode == TRMODE_R && do_R_v) Rbeta[v][jp_v][Lp] = trpenalty; /* a full Right alignment is outside this cell */
	  if(preset_mode == TRMODE_T && do_T_v && cm->sttype[v] == B_st) { 
	    Tbeta[v][jp_v][Lp] = trpenalty; /* a full Terminal alignment is outside this cell */
	  }
	}
      }
    }
  }
  /* done allocation/initialization */

  /* per-parent d band arrays for the IL/IR block */
  maxpnum = 1;
  for(v = 0; v < cm->M; v++) maxpnum = ESL_MAX(maxpnum, cm->pnum[v]);
  tpr   = 3 * maxpnum;
  maxdw = ilir_max_dband(cp9b, cm->M);
  ESL_ALLOC(termA, sizeof(float)   * ILIR_NROWS * tpr * maxdw);
  ESL_ALLOC(opJ,   sizeof(float *) * ILIR_NROWS * tpr);
  ESL_ALLOC(opL,   sizeof(float *) * ILIR_NROWS * tpr);
  ESL_ALLOC(opJn,  sizeof(int)     * ILIR_NROWS * tpr);
  ESL_ALLOC(opJx,  sizeof(int)     * ILIR_NROWS * tpr);
  ESL_ALLOC(opLn,  sizeof(int)     * ILIR_NROWS * tpr);
  ESL_ALLOC(opLx,  sizeof(int)     * ILIR_NROWS * tpr);
  ESL_ALLOC(opR,   sizeof(float *) * tpr);
  ESL_ALLOC(opRn,  sizeof(int)     * tpr);
  ESL_ALLOC(opRx,  sizeof(int)     * tpr);
  ESL_ALLOC(vhdnA, sizeof(int) * (L+1)); /* jmax[v]-jmin[v]+1 <= L+1 */
  ESL_ALLOC(vhdxA, sizeof(int) * (L+1));

  /* Recursion: main loop down through the decks */
  for (v = 1; v < cm->M; v++) { /* start at state 1 because we set all values for ROOT_S state 0 above */
    if(! StateIsDetached(cm, v)) { 
      sd  = StateDelta(cm->sttype[v]);
      sdr = StateRightDelta(cm->sttype[v]);
      do_J_v = cp9b->Jvalid[v]           ? TRUE : FALSE;
      do_L_v = cp9b->Lvalid[v] && fill_L ? TRUE : FALSE;
      do_R_v = cp9b->Rvalid[v] && fill_R ? TRUE : FALSE;
      do_T_v = cp9b->Tvalid[v] && fill_T ? TRUE : FALSE;

      /* if the v deck is invalid in J, L R and T mode, all states for v will remain impossible */
      if(! (do_J_v || do_L_v || do_R_v || do_T_v)) continue;

      if (cm->stid[v] == BEGL_S) { /* BEGL_S */
	y = cm->plast[v];	/* the parent bifurcation    */
	z = cm->cnum[y];	/* the other (right) S state */

	do_J_y = cp9b->Jvalid[y]           ? TRUE : FALSE;
	do_L_y = cp9b->Lvalid[y] && fill_L ? TRUE : FALSE;
	do_R_y = cp9b->Rvalid[y] && fill_R ? TRUE : FALSE;
	do_T_y = cp9b->Tvalid[y] && fill_T ? TRUE : FALSE; /* will be FALSE, y is not a B_st */
	
	do_J_z = cp9b->Jvalid[z]           ? TRUE : FALSE;
	do_L_z = cp9b->Lvalid[z] && fill_L ? TRUE : FALSE;
	do_R_z = cp9b->Rvalid[z] && fill_R ? TRUE : FALSE;

	/* Inequalities (5)-(8) below reduce to conditions that do not depend
	 * on k, because y (the parent B) starts at the same i as v, and z
	 * (BEGR_S) starts at j+1: imin[y] <= i <= imax[y] with i = j-d+1,
	 * imin[z] <= j+1 <= imax[z], k >= hd_dn[y]-d and k >= hd_dn[z]. So the
	 * valid k for each (j,d) are the contiguous range knd..kxd computed
	 * below. Same k, in the same order, as before (brief 26_0821-236).
	 */
	int imin_y = cp9b->imin[y], imax_y = cp9b->imax[y], dn_y = cp9b->hd_dn[y];
	int imin_z = cp9b->imin[z], imax_z = cp9b->imax[z], dn_z = cp9b->hd_dn[z];
	int knd, kxd;
	ESL_DASSERT1((dn_y >= 0 && dn_z >= 0)); /* neither y nor z is an E state */
	for (j = jmax[v]; j >= jmin[v]; j--) {
	  ESL_DASSERT1((j >= 0 && j <= L));
	  jp_v = j - jmin[v];
	  jp_y = j - jmin[y];
	  jp_z = j - jmin[z];
	  i = j-d+1;
	  for (d = hd_max(cp9b, v, jp_v); d >= hd_min(cp9b, v, jp_v); d--) {
	    dp_v = d - hd_min(cp9b, v, jp_v);
	    /* Find the first k value that implies a valid cell in the y and z decks.
	     * This k must satisfy the following 8 inequalities (some may be redundant):
	     * NOTE: these are different from those in Inside() (for one thing, v and y
	     *       (BEGL_S and BIF_B here respectively) are switched relative to Inside.
	     *
	     * (1) k <= jmax[y] - j;
	     * (2) k >= jmin[y] - j;
	     * (3) k <= jmax[z] - j;
	     * (4) k >= jmin[z] - j;
	     *     1 and 2 guarantee (j+k) is within state y's j band
	     *     3 and 4 guarantee (j+k) is within state z's j band
	     *
	     * (5) k >= hdmin[y][j-jmin[y]+k] - d;
	     * (6) k <= hdmax[y][j-jmin[y]+k] - d; 
	     *     5 and 6 guarantee k+d is within y's j=(j+k), d band
	     *
	     * (7) k >= hdmin[z][j-jmin[z]+k];
	     * (8) k <= hdmax[z][j-jmin[z]+k]; 
	     *     5 and 6 guarantee k is within state z's j=(j+k) d band
	     */
	    kmin = ESL_MAX(jmin[y], jmin[z]) - j;
	    kmax = ESL_MIN(jmax[y], jmax[z]) - j;
	    /* kmin and kmax satisfy inequalities (1-4) */
	    /* RHS of inequalities 5-8 are dependent on k, so we check
	     * for these within the next for loop. */
	    kxd = (j - d + 1 >= imin_y && j - d + 1 <= imax_y && j + 1 >= imin_z && j + 1 <= imax_z) ? kmax : kmin - 1;
	    knd = ESL_MAX(kmin, ESL_MAX(dn_y - d, dn_z));
	    for(k = knd; k <= kxd; k++) {
	      ESL_DASSERT1((! (k < (hd_min(cp9b, y, jp_y+k) - d) || k > (hd_max(cp9b, y, jp_y+k) - d))));
	      ESL_DASSERT1((! (k < (hd_min(cp9b, z, jp_z+k))     || k > (hd_max(cp9b, z, jp_z+k)))));
	      /* inequalities 5-8 hold for every k in knd..kxd, see above */
		  
	      /* if we get here for current k, all 8 inequalities have been satisified 
	       * so we know the cells corresponding to the platonic 
	       * matrix cells alpha[v][j][d], alpha[y][j+k][d+k], and
	       * alpha[z][j+k][k] are all within the bands. These
	       * cells correspond to beta[v][jp_v][dp_v], 
	       * beta[y][jp_y+k][d-hdmin[y][jp_y+k]+k],
	       * and alpha[z][jp_z][k-hdmin[z][jp_z+k]];
	       */
	      kp_z = k-ESL_MAX(j+k-imax_z+1, dn_z); /* == k-hd_min(cp9b, z, jp_z+k) */
	      dp_y = d-ESL_MAX(j+k-imax_y+1, dn_y); /* == d-hd_min(cp9b, y, jp_y+k) */

	      if(do_J_v && do_J_y && do_J_z) Jbeta[v][jp_v][dp_v] = FLogsum(Jbeta[v][jp_v][dp_v], Jbeta[y][jp_y+k][dp_y+k] + Jalpha[z][jp_z+k][kp_z]); /* A */
	      if(do_J_v && do_L_y && do_L_z) Jbeta[v][jp_v][dp_v] = FLogsum(Jbeta[v][jp_v][dp_v], Lbeta[y][jp_y+k][dp_y+k] + Lalpha[z][jp_z+k][kp_z]); /* B */
	      if(do_R_v && do_R_y && do_J_z) Rbeta[v][jp_v][dp_v] = FLogsum(Rbeta[v][jp_v][dp_v], Rbeta[y][jp_y+k][dp_y+k] + Jalpha[z][jp_z+k][kp_z]); /* C */
	      if(d == j && (j+k) == L && 
		 do_R_v && do_T_y && do_L_z) Rbeta[v][jp_v][dp_v] = FLogsum(Rbeta[v][jp_v][dp_v], Tbeta[y][jp_y+k][dp_y+k] + Lalpha[z][jp_z+k][kp_z]); /* D */
	      /* Note: Tbeta[y][j+k==L][d+k==L] will be 0.0 because it
	       * was initialized that way. That T cell includes the
	       * full target 1..L (any valid T alignment must because
	       * we must account for the full target) rooted at a B
	       * state, and a transition from that B state to this
	       * BEGL_S is always probability 1.0.
	       */
	    } /* end of for k loop */
	  } /* end of for d loop */
	} /* end of for j loop */
	/* Two more special cases in truncated alignment, we have to
	 * do these within their own for j and for d loops because j
	 * and d has different restrictions than it does in the
	 * above for j and for d loops we just closed.
	 */
	if(do_L_y && (do_J_v || do_L_v)) { 
	  jn = ESL_MAX(jmin[v], jmin[y]);
	  jx = ESL_MIN(jmax[v], jmax[y]);
	  for (j = jx; j >= jn; j--) {
	    jp_v = j - jmin[v];
	    jp_y = j - jmin[y];
	    dn = ESL_MAX(hd_min(cp9b, v, jp_v), hd_min(cp9b, y, jp_y));
	    dx = ESL_MIN(hd_max(cp9b, v, jp_v), hd_max(cp9b, y, jp_y));
	    for (d = dx; d >= dn; d--) { 
	      dp_v = d-hd_min(cp9b, v, jp_v);
	      dp_y = d-hd_min(cp9b, y, jp_y);
	      if(do_J_v) Jbeta[v][jp_v][dp_v] = FLogsum(Jbeta[v][jp_v][dp_v], Lbeta[y][jp_y][dp_y]); /* entire sequence on left, no sequence on right, k == 0 */
	      if(do_L_v) Lbeta[v][jp_v][dp_v] = FLogsum(Lbeta[v][jp_v][dp_v], Lbeta[y][jp_y][dp_y]); /* entire sequence on left, no sequence on right, k == 0 */
	    }
	  } 
	}
      } /* end of 'if (cm->stid[v] == BEGL_S */
      else if (cm->stid[v] == BEGR_S) {
	y = cm->plast[v];   /* the parent bifurcation    */
	z = cm->cfirst[y];  /* the other (left) S state  */

	do_J_y = cp9b->Jvalid[y]           ? TRUE : FALSE;
	do_L_y = cp9b->Lvalid[y] && fill_L ? TRUE : FALSE;
	do_R_y = cp9b->Rvalid[y] && fill_R ? TRUE : FALSE;
	do_T_y = cp9b->Tvalid[y] && fill_T ? TRUE : FALSE; 
	
	do_J_z = cp9b->Jvalid[z]           ? TRUE : FALSE;
	do_L_z = cp9b->Lvalid[z] && fill_L ? TRUE : FALSE;
	do_R_z = cp9b->Rvalid[z] && fill_R ? TRUE : FALSE;

	jn = ESL_MAX(jmin[v], jmin[y]);
	jx = ESL_MIN(jmax[v], jmax[y]);
	for (j = jx; j >= jn; j--) {
	  ESL_DASSERT1((j >= 0 && j <= L));
	  jp_v = j - jmin[v];
	  jp_y = j - jmin[y];
	  jp_z = j - jmin[z];

	  dn = ESL_MAX(hd_min(cp9b, v, jp_v), j-jmax[z]);
	  dx = ESL_MIN(hd_max(cp9b, v, jp_v), jp_z);
	  /* above makes sure that j,d are valid for state z: (jmin[z] + d) >= j >= (jmax[z] + d) */
	  i = j-dx+1;
	  for (d = dx; d >= dn; d--, i++) {
	    dp_v = d - hd_min(cp9b, v, jp_v);  /* d index for state v in alpha w/mem eff bands */
	    /* Find the first k value that implies a valid cell in the y and z decks.
	     * This k must satisfy the following 4 inequalities (some may be redundant):
	     * NOTE: these are different from those in Inside() (for one thing, v and y
	     *       (BEGR_S and BIF_B here respectively) are switched relative to Inside.
	     *
	     * (1) k >= hdmin[y][j-jmin[y]] - d;
	     * (2) k <= hdmax[y][j-jmin[y]] - d;
	     *     1 and 2 guarantee (d+k) is within state y's j=(j) d band
	     *
	     * (3) k >= hdmin[z][j-jmin[z]-d];
	     * (4) k <= hdmax[z][j-jmin[z]-d];
	     *     3 and 4 guarantee k is within z's j=(j-d) d band
	     *
	     */
	    kmin = ESL_MAX((hd_min(cp9b, y, jp_y)-d), (hd_min(cp9b, z, jp_z-d)));
	    kmax = ESL_MIN((hd_max(cp9b, y, jp_y)-d), (hd_max(cp9b, z, jp_z-d)));
	    /* kmin and kmax satisfy inequalities (1-4) */
	    for(k = kmin; k <= kmax; k++) { 
	      /* for current k, all 4 inequalities have been satisified 
	       * so we know the cells corresponding to the platonic 
	       * matrix cells beta[v][j][d], beta[y][j][d+k], and
	       * alpha[z][j-d][k] are all within the bands. These
	       * cells correspond to beta[v][jp_v][dp_v], 
	       * beta[y][jp_y+k][d-hdmin[y][jp_y]+k],
	       * and alpha[z][jp_z-d][k-hdmin[z][jp_z-d]];
	       */
	      kp_z = k-hd_min(cp9b, z, jp_z-d);
	      dp_y = d-hd_min(cp9b, y, jp_y);

	      if(do_J_v && do_J_y && do_J_z) Jbeta[v][jp_v][dp_v] = FLogsum(Jbeta[v][jp_v][dp_v], Jbeta[y][jp_y][dp_y+k] + Jalpha[z][jp_z-d][kp_z]); /* A */
	      if(do_J_v && do_R_y && do_R_z) Jbeta[v][jp_v][dp_v] = FLogsum(Jbeta[v][jp_v][dp_v], Rbeta[y][jp_y][dp_y+k] + Ralpha[z][jp_z-d][kp_z]); /* C */
	      if(do_L_v && do_L_y && do_J_z) Lbeta[v][jp_v][dp_v] = FLogsum(Lbeta[v][jp_v][dp_v], Lbeta[y][jp_y][dp_y+k] + Jalpha[z][jp_z-d][kp_z]); /* B */
	      if(k == (i-1) && j == L && 
		 do_L_v && do_T_y && do_R_z) Lbeta[v][jp_v][dp_v] = FLogsum(Lbeta[v][jp_v][dp_v], Tbeta[y][jp_y][dp_y+k] + Ralpha[z][jp_z-d][kp_z]); /* D */
	      /* Note: Tbeta[y][j==L][d+k==L] will be 0.0 because it
	       * was initialized that way. That T cell includes the
	       * full target 1..L (any valid T alignment must because
	       * we must account for the full target) rooted at a B
	       * state, and a transition from that B state to this
	       * BEGR_S is always probability 1.0.
	       */
	    } /* end of for k loop */
	  } /* end of for d loop */
	  /* Two more special cases in truncated alignment, we have to
	   * do these within their own for d loop because d has
	   * different restrictions than it does in the above for d
	   * loop we just closed. j's restrictions are the same
	   * though, so we stay inside the for j loop.
	   */
	  if(do_R_y && (do_J_v || do_R_v)) { 
	    dn = ESL_MAX(hd_min(cp9b, v, jp_v), hd_min(cp9b, y, jp_y));
	    dx = ESL_MIN(hd_max(cp9b, v, jp_v), hd_max(cp9b, y, jp_y));
	    for (d = dx; d >= dn; d--) { 
	      dp_v = d-hd_min(cp9b, v, jp_v);
	      dp_y = d-hd_min(cp9b, y, jp_y);
	      if(do_J_v) Jbeta[v][jp_v][dp_v] = FLogsum(Jbeta[v][jp_v][dp_v], Rbeta[y][jp_y][dp_y]); /* entire sequence on right, no sequence on left, k == 0 */
	      if(do_R_v) Rbeta[v][jp_v][dp_v] = FLogsum(Rbeta[v][jp_v][dp_v], Rbeta[y][jp_y][dp_y]); /* entire sequence on right, no sequence on left, k == 0 */
	    } 
	  }
	} /* end of for j loop */
      } /* end of 'else if (cm->stid[v] == BEGR_S */
      else if(cm->sttype[v] != IL_st && cm->sttype[v] != IR_st) {
	/* v is not BEGL_S, BEGR_S, IL or IR, so v cannot self transit
	 * and its parents y are all states we already finished
	 * (y < v). All cells in {J,L,R}beta[v] are then independent of
	 * each other, and we use the more efficient nesting order for
	 * y { for j { for d { } } } (brief 26_0821-234).
	 *
	 * This gives the same result as the for j { for d { for y { } } }
	 * order used for IL/IR states in the block below: for each
	 * parent y we do one (j, d) loop per kind of contribution, in the
	 * order the IL/IR block adds them to a cell, with the same
	 * expressions, the same conditions and the same parent order;
	 * and the IMPOSSIBLE floor is applied after all parents. So the
	 * operations on each cell are the same and in the same order.
	 */
	int   hdn_v, hdx_v, hdn_y, hdx_y; /* d band limits for v and y at the current j */
	
	/* v's d band at each j in its j band, computed once for this v */
	for (jp_v = 0; jp_v <= jmax[v] - jmin[v]; jp_v++) { 
	  vhdnA[jp_v] = hd_min(cp9b, v, jp_v);
	  vhdxA[jp_v] = hd_max(cp9b, v, jp_v);
	}
	int   jsh, dsh;                   /* y's cell is at j+jsh, d+dsh */
	float tsc_yv;                     /* transition score t_y(v) */

	for (y = cm->plast[v]; y > cm->plast[v]-cm->pnum[v]; y--) {
	  /* in truncated alignment the only way out of state 0 is
	   * through a truncated begin, which we handled above (see the
	   * IL/IR block below for more)
	   */
	  if(y == 0) continue;
	  voffset = v - cm->cfirst[y]; /* gotta calculate the transition score index for t_y(v) */
	  sd      = StateDelta(cm->sttype[y]);
	  sdl     = StateLeftDelta(cm->sttype[y]);
	  sdr     = StateRightDelta(cm->sttype[y]);
	  tsc_yv  = cm->tsc[y][voffset];

	  do_J_y = cp9b->Jvalid[y]           ? TRUE : FALSE;
	  do_L_y = cp9b->Lvalid[y] && fill_L ? TRUE : FALSE;
	  do_R_y = cp9b->Rvalid[y] && fill_R ? TRUE : FALSE;
	  /* if the y deck is invalid in J, L and R mode, we don't have to update v based on transitions from y */
	  if (! (do_J_y || do_L_y || do_R_y)) continue;

	  switch(cm->sttype[y]) {
	  case MP_st:
	    /* J from J: j != L, d != j; y cell at j+sdr, d+sd */
	    if(do_J_v && do_J_y) {
	      jsh = sdr; dsh = sd;
	      jn  = ESL_MAX(jmin[v], jmin[y] - jsh);
	      jx  = ESL_MIN(ESL_MIN(jmax[v], jmax[y] - jsh), L-1);
	      for (j = jx; j >= jn; j--) {
		jp_v  = j - jmin[v];
		jp_y  = j + jsh - jmin[y];
		hdn_v = vhdnA[jp_v]; hdx_v = vhdxA[jp_v];
		hdn_y = hd_min(cp9b, y, jp_y); hdx_y = hd_max(cp9b, y, jp_y);
		dn    = ESL_MAX(hdn_v, hdn_y - dsh);
		dx    = ESL_MIN(hdx_v, hdx_y - dsh);
		for (d = dx; d >= dn; d--) {
		  if(d == j) continue;
		  i = j-d+1;
		  Jbeta[v][jp_v][d-hdn_v] = FLogsum(Jbeta[v][jp_v][d-hdn_v], Jbeta[y][jp_y][d+dsh-hdn_y] + tsc_yv + esc_vAA[y][dsq[i-1]*cm->abc->Kp+dsq[j+1]]);
		}
	      }
	    }
	    /* J and L from L: j == L, d != j; y cell at j, d+sdl */
	    if(do_L_y && (do_J_v || do_L_v) && L >= jmin[v] && L <= jmax[v] && L >= jmin[y] && L <= jmax[y]) {
	      j     = L;
	      jp_v  = j - jmin[v];
	      jp_y  = j - jmin[y];
	      hdn_v = vhdnA[jp_v]; hdx_v = vhdxA[jp_v];
	      hdn_y = hd_min(cp9b, y, jp_y); hdx_y = hd_max(cp9b, y, jp_y);
	      dn    = ESL_MAX(hdn_v, hdn_y - sdl);
	      dx    = ESL_MIN(hdx_v, hdx_y - sdl);
	      for (d = dx; d >= dn; d--) {
		if(d == j) continue;
		i = j-d+1;
		if(do_J_v) Jbeta[v][jp_v][d-hdn_v] = FLogsum(Jbeta[v][jp_v][d-hdn_v], Lbeta[y][jp_y][d+sdl-hdn_y] + tsc_yv + cm->lmesc[y][dsq[i-1]]);
		if(do_L_v) Lbeta[v][jp_v][d-hdn_v] = FLogsum(Lbeta[v][jp_v][d-hdn_v], Lbeta[y][jp_y][d+sdl-hdn_y] + tsc_yv + cm->lmesc[y][dsq[i-1]]);
	      }
	    }
	    /* J and R from R: i == 1 (d == j), j != L; y cell at j+sdr, d+sdr */
	    if(do_R_y && (do_J_v || do_R_v)) {
	      jsh = sdr; dsh = sdr;
	      jn  = ESL_MAX(jmin[v], jmin[y] - jsh);
	      jx  = ESL_MIN(ESL_MIN(jmax[v], jmax[y] - jsh), L-1);
	      for (j = jx; j >= jn; j--) {
		jp_v  = j - jmin[v];
		jp_y  = j + jsh - jmin[y];
		hdn_v = vhdnA[jp_v]; hdx_v = vhdxA[jp_v];
		hdn_y = hd_min(cp9b, y, jp_y); hdx_y = hd_max(cp9b, y, jp_y);
		d     = j;
		if(d >= hdn_v && d <= hdx_v && d >= hdn_y - dsh && d <= hdx_y - dsh) {
		  if(do_J_v) Jbeta[v][jp_v][d-hdn_v] = FLogsum(Jbeta[v][jp_v][d-hdn_v], Rbeta[y][jp_y][d+dsh-hdn_y] + tsc_yv + cm->rmesc[y][dsq[j+1]]);
		  if(do_R_v) Rbeta[v][jp_v][d-hdn_v] = FLogsum(Rbeta[v][jp_v][d-hdn_v], Rbeta[y][jp_y][d+dsh-hdn_y] + tsc_yv + cm->rmesc[y][dsq[j+1]]);
		}
	      }
	    }
	    break;

	  case ML_st:
	  case IL_st:
	    /* J from J, L from L: d != j; y cell at j, d+sdl */
	    if((do_J_v && do_J_y) || (do_L_v && do_L_y)) {
	      jn  = ESL_MAX(jmin[v], jmin[y]);
	      jx  = ESL_MIN(jmax[v], jmax[y]);
	      for (j = jx; j >= jn; j--) {
		jp_v  = j - jmin[v];
		jp_y  = j - jmin[y];
		hdn_v = vhdnA[jp_v]; hdx_v = vhdxA[jp_v];
		hdn_y = hd_min(cp9b, y, jp_y); hdx_y = hd_max(cp9b, y, jp_y);
		dn    = ESL_MAX(hdn_v, hdn_y - sdl);
		dx    = ESL_MIN(hdx_v, hdx_y - sdl);
		for (d = dx; d >= dn; d--) {
		  if(d == j) continue;
		  i = j-d+1;
		  if(do_J_v && do_J_y) Jbeta[v][jp_v][d-hdn_v] = FLogsum(Jbeta[v][jp_v][d-hdn_v], Jbeta[y][jp_y][d+sd-hdn_y] + tsc_yv + cm->oesc[y][dsq[i-1]]);
		  if(do_L_v && do_L_y) Lbeta[v][jp_v][d-hdn_v] = FLogsum(Lbeta[v][jp_v][d-hdn_v], Lbeta[y][jp_y][d+sd-hdn_y] + tsc_yv + cm->oesc[y][dsq[i-1]]);
		}
	      }
	    }
	    /* J and R from R: i == 1 (d == j); y cell at j, d */
	    if(do_R_y && (do_J_v || do_R_v)) { /* v is not IL, so y != v */
	      jn  = ESL_MAX(jmin[v], jmin[y]);
	      jx  = ESL_MIN(jmax[v], jmax[y]);
	      for (j = jx; j >= jn; j--) {
		jp_v  = j - jmin[v];
		jp_y  = j - jmin[y];
		hdn_v = vhdnA[jp_v]; hdx_v = vhdxA[jp_v];
		hdn_y = hd_min(cp9b, y, jp_y); hdx_y = hd_max(cp9b, y, jp_y);
		d     = j;
		if(d >= hdn_v && d <= hdx_v && d >= hdn_y && d <= hdx_y) {
		  if(do_J_v) Jbeta[v][jp_v][d-hdn_v] = FLogsum(Jbeta[v][jp_v][d-hdn_v], Rbeta[y][jp_y][d-hdn_y] + tsc_yv);
		  if(do_R_v) Rbeta[v][jp_v][d-hdn_v] = FLogsum(Rbeta[v][jp_v][d-hdn_v], Rbeta[y][jp_y][d-hdn_y] + tsc_yv);
		}
	      }
	    }
	    break;

	  case MR_st:
	  case IR_st:
	    /* J from J, R from R: j != L; y cell at j+sdr, d+sd */
	    if((do_J_v && do_J_y) || (do_R_v && do_R_y)) {
	      jsh = sdr; dsh = sd;
	      jn  = ESL_MAX(jmin[v], jmin[y] - jsh);
	      jx  = ESL_MIN(ESL_MIN(jmax[v], jmax[y] - jsh), L-1);
	      for (j = jx; j >= jn; j--) {
		jp_v  = j - jmin[v];
		jp_y  = j + jsh - jmin[y];
		hdn_v = vhdnA[jp_v]; hdx_v = vhdxA[jp_v];
		hdn_y = hd_min(cp9b, y, jp_y); hdx_y = hd_max(cp9b, y, jp_y);
		dn    = ESL_MAX(hdn_v, hdn_y - dsh);
		dx    = ESL_MIN(hdx_v, hdx_y - dsh);
		for (d = dx; d >= dn; d--) {
		  if(do_J_v && do_J_y) Jbeta[v][jp_v][d-hdn_v] = FLogsum(Jbeta[v][jp_v][d-hdn_v], Jbeta[y][jp_y][d+dsh-hdn_y] + tsc_yv + cm->oesc[y][dsq[j+1]]);
		  if(do_R_v && do_R_y) Rbeta[v][jp_v][d-hdn_v] = FLogsum(Rbeta[v][jp_v][d-hdn_v], Rbeta[y][jp_y][d+dsh-hdn_y] + tsc_yv + cm->oesc[y][dsq[j+1]]);
		}
	      }
	    }
	    /* J and L from L: j == L; y cell at j, d */
	    if(do_L_y && (do_J_v || do_L_v) && /* v is not IR, so y != v */ L >= jmin[v] && L <= jmax[v] && L >= jmin[y] && L <= jmax[y]) {
	      j     = L;
	      jp_v  = j - jmin[v];
	      jp_y  = j - jmin[y];
	      hdn_v = vhdnA[jp_v]; hdx_v = vhdxA[jp_v];
	      hdn_y = hd_min(cp9b, y, jp_y); hdx_y = hd_max(cp9b, y, jp_y);
	      dn    = ESL_MAX(hdn_v, hdn_y);
	      dx    = ESL_MIN(hdx_v, hdx_y);
	      for (d = dx; d >= dn; d--) {
		if(do_J_v) Jbeta[v][jp_v][d-hdn_v] = FLogsum(Jbeta[v][jp_v][d-hdn_v], Lbeta[y][jp_y][d-hdn_y] + tsc_yv);
		if(do_L_v) Lbeta[v][jp_v][d-hdn_v] = FLogsum(Lbeta[v][jp_v][d-hdn_v], Lbeta[y][jp_y][d-hdn_y] + tsc_yv);
	      }
	    }
	    break;

	  case S_st:
	  case E_st:
	  case D_st:
	    /* J from J, L from L, R from R; y cell at j, d */
	    jn  = ESL_MAX(jmin[v], jmin[y]);
	    jx  = ESL_MIN(jmax[v], jmax[y]);
	    for (j = jx; j >= jn; j--) {
	      jp_v  = j - jmin[v];
	      jp_y  = j - jmin[y];
	      hdn_v = vhdnA[jp_v]; hdx_v = vhdxA[jp_v];
	      hdn_y = hd_min(cp9b, y, jp_y); hdx_y = hd_max(cp9b, y, jp_y);
	      dn    = ESL_MAX(hdn_v, hdn_y);
	      dx    = ESL_MIN(hdx_v, hdx_y);
	      for (d = dx; d >= dn; d--) {
		if(do_J_v && do_J_y) Jbeta[v][jp_v][d-hdn_v] = FLogsum(Jbeta[v][jp_v][d-hdn_v], Jbeta[y][jp_y][d-hdn_y] + tsc_yv);
		if(do_L_v && do_L_y) Lbeta[v][jp_v][d-hdn_v] = FLogsum(Lbeta[v][jp_v][d-hdn_v], Lbeta[y][jp_y][d-hdn_y] + tsc_yv);
		if(do_R_v && do_R_y) Rbeta[v][jp_v][d-hdn_v] = FLogsum(Rbeta[v][jp_v][d-hdn_v], Rbeta[y][jp_y][d-hdn_y] + tsc_yv);
	      }
	    }
	    break;
	  } /* end of switch(cm->sttype[y]) */
	} /* end of for loop over parent states y */

	/* ensure all cells are >= IMPOSSIBLE */
	for (j = jmax[v]; j >= jmin[v]; j--) {
	  jp_v  = j - jmin[v];
	  hdn_v = vhdnA[jp_v]; hdx_v = vhdxA[jp_v];
	  for (dp_v = hdx_v - hdn_v; dp_v >= 0; dp_v--) {
	    if (do_J_v && Jbeta[v][jp_v][dp_v] < IMPOSSIBLE) Jbeta[v][jp_v][dp_v] = IMPOSSIBLE;
	    if (do_L_v && Lbeta[v][jp_v][dp_v] < IMPOSSIBLE) Lbeta[v][jp_v][dp_v] = IMPOSSIBLE;
	    if (do_R_v && Rbeta[v][jp_v][dp_v] < IMPOSSIBLE) Rbeta[v][jp_v][dp_v] = IMPOSSIBLE;
	  }
	}
      } /* end of 'else if' entered if cm->sttype[v] is not BEGL_S, BEGR_S, IL or IR */
      else { /* (cm->sttype[v] is IL or IR) */ 
	/* ILs and IRs can self transit. An IR cell (j,d) gets its self
	 * term from (j+1,d+1), which is complete before we start on row
	 * j, and an IL cell gets none in R mode; but in the J and L decks
	 * an IL cell (j,d) needs (j,d+1) (brief 26_0821-240).
	 *
	 * For each j (descending), each parent y's contribution of each
	 * kind (the same expressions, conditions and parent order as the
	 * old for j { for d { for y { } } } block) is computed for a
	 * range of d into a term row. For IR, and for the IL R deck, the
	 * term rows are then FLogsum'd into the cells in parent order.
	 * For the IL J and L decks, each cell's FLogsum()s are done in a
	 * serial pass over d (descending) in the old order, with the
	 * self term at its place among the parents. FLogsum() is not
	 * associative, so keeping the order keeps the result identical.
	 * IL rows do not depend on each other, so the serial passes of up
	 * to ILIR_NROWS rows are interleaved.
	 */
	int   is_il    = (cm->sttype[v] == IL_st) ? TRUE : FALSE;
	float tsc_self = is_il ? cm->tsc[v][v - cm->cfirst[v]] : 0.;
	for (jg = jmax[v]; jg >= jmin[v]; jg -= nr) {
	  nr = is_il ? ESL_MIN(ILIR_NROWS, jg - jmin[v] + 1) : 1;
	  for (r = 0; r < nr; r++) {
	    j    = jg - r;
	    ESL_DASSERT1((j >= 0 && j <= L));
	    jp_v = j - jmin[v];
	    vhdn = hd_min(cp9b, v, jp_v); 
	    vhdx = hd_max(cp9b, v, jp_v);
	    rhdn[r] = vhdn; 
	    rhdx[r] = vhdx;
	    float **oJ  = opJ  + r * tpr, **oL  = opL  + r * tpr;
	    int    *oJn = opJn + r * tpr,  *oJx = opJx + r * tpr, *oLn = opLn + r * tpr, *oLx = opLx + r * tpr;
	    int     nt  = r * tpr, nJo = 0, nLo = 0, nRo = 0;
	    rself[r] = FALSE; rsJ[r] = rsL[r] = 0;
	    for (y = cm->plast[v]; y > cm->plast[v]-cm->pnum[v]; y--) {
	      /* mind the following sneaky if statement: in truncated
	       * aln, the only way out of state 0 is through a
	       * truncated begin, which we handled above (search for
	       * 'trpenalty'). If we're in local mode transitions out
	       * of 0 will have IMPOSSIBLE scores, but NOT if we're in
	       * glocal mode, so we need this 'if'.
	       */
	      if(y == 0) continue;
	      sd  = StateDelta(cm->sttype[y]);
	      sdl = StateLeftDelta(cm->sttype[y]);
	      sdr = StateRightDelta(cm->sttype[y]);
	      do_J_y = cp9b->Jvalid[y]           ? TRUE : FALSE;
	      do_L_y = cp9b->Lvalid[y] && fill_L ? TRUE : FALSE;
	      do_R_y = cp9b->Rvalid[y] && fill_R ? TRUE : FALSE;
	      /* if the y deck is invalid in J, L and R mode, we don't have to update v based on transitions from y */
	      if (! (do_J_y || do_L_y || do_R_y)) continue; 
	      if(is_il && y == v) { /* the IL self term (J from J, L from L, from (j,d+1)) is added in the serial pass below, after the rs{J,L}[r] terms so far */
		rself[r] = TRUE; rsJ[r] = nJo; rsL[r] = nLo;
		continue;
	      }
	      voffset = v - cm->cfirst[y]; /* gotta calculate the transition score index for t_y(v) */
	      tsc     = cm->tsc[y][voffset];
	      jp_y    = j - jmin[y];
	      in0     = (j     >= jmin[y] && j     <= jmax[y]) ? TRUE : FALSE; /* is j within y's j band? */
	      in1     = (j+sdr >= jmin[y] && j+sdr <= jmax[y]) ? TRUE : FALSE; /* is j+sdr within y's j band? */
	      h0n     = in0 ? hd_min(cp9b, y, jp_y)     : 0; h0x = in0 ? hd_max(cp9b, y, jp_y)     : -1;
	      h1n     = in1 ? hd_min(cp9b, y, jp_y+sdr) : 0; h1x = in1 ? hd_max(cp9b, y, jp_y+sdr) : -1;
	      /* ILIR_TERM(): a new term row t for d in [on,ox], fed to the J, L and/or R deck. A skipped
	       * cell (d == j) holds -inf, which FLogsum() adds exactly as nothing (see FLogsum()). */
#define ILIR_TERM(feedJ, feedL, feedR) do {				\
		ESL_DASSERT1((on >= vhdn && ox <= vhdx && ox - on < maxdw)); \
		t = termA + (int64_t) nt * maxdw; nt++;			\
		if(feedJ) { oJ[nJo] = t; oJn[nJo] = on - vhdn; oJx[nJo] = ox - vhdn; nJo++; } \
		if(feedL) { oL[nLo] = t; oLn[nLo] = on - vhdn; oLx[nLo] = ox - vhdn; nLo++; } \
		if(feedR) { opR[nRo] = t; opRn[nRo] = on - vhdn; opRx[nRo] = ox - vhdn; nRo++; } \
	      } while(0)
	      switch(cm->sttype[y]) {
	      case MP_st: 
		/* J from J: j != L, d != j; y cell at j+sdr, d+sd */
		if(j != L && do_J_v && do_J_y && in1) { 
		  on = ESL_MAX(vhdn, h1n - sd); ox = ESL_MIN(vhdx, h1x - sd);
		  if(on <= ox) { 
		    ILIR_TERM(TRUE, FALSE, FALSE);
		    for (d = on; d <= ox; d++) { i = j-d+1; t[d-vhdn] = (d == j) ? -eslINFINITY : Jbeta[y][jp_y+sdr][d-h1n+sd] + tsc + esc_vAA[y][dsq[i-1]*cm->abc->Kp+dsq[j+1]]; }
		  }
		}
		/* J and L from L: j == L, d != j; y cell at j, d+sdl */
		if(j == L && do_L_y && in0 && (do_J_v || do_L_v)) { 
		  on = ESL_MAX(vhdn, h0n - sdl); ox = ESL_MIN(vhdx, h0x - sdl);
		  if(on <= ox) { 
		    ILIR_TERM(do_J_v, do_L_v, FALSE);
		    for (d = on; d <= ox; d++) { i = j-d+1; t[d-vhdn] = (d == j) ? -eslINFINITY : Lbeta[y][jp_y][d-h0n+sdl] + tsc + cm->lmesc[y][dsq[i-1]]; }
		  }
		}
		/* J and R from R: i == 1 (d == j), j != L; y cell at j+sdr, d+sdr */
		if(j != L && do_R_y && in1 && (do_J_v || do_R_v) && j >= vhdn && j <= vhdx && j+sdr >= h1n && j+sdr <= h1x) { 
		  on = ox = j;
		  ILIR_TERM(do_J_v, FALSE, do_R_v);
		  t[j-vhdn] = Rbeta[y][jp_y+sdr][j-h1n+sdr] + tsc + cm->rmesc[y][dsq[j+1]];
		}
		break;
	      case ML_st:
	      case IL_st: 
		/* J from J, L from L: d != j; y cell at j, d+sdl */
		if(in0) { 
		  on = ESL_MAX(vhdn, h0n - sdl); ox = ESL_MIN(vhdx, h0x - sdl);
		  if(on <= ox && do_J_v && do_J_y) { 
		    ILIR_TERM(TRUE, FALSE, FALSE);
		    for (d = on; d <= ox; d++) { i = j-d+1; t[d-vhdn] = (d == j) ? -eslINFINITY : Jbeta[y][jp_y][d-h0n+sd] + tsc + cm->oesc[y][dsq[i-1]]; }
		  }
		  if(on <= ox && do_L_v && do_L_y) { 
		    ILIR_TERM(FALSE, TRUE, FALSE);
		    for (d = on; d <= ox; d++) { i = j-d+1; t[d-vhdn] = (d == j) ? -eslINFINITY : Lbeta[y][jp_y][d-h0n+sd] + tsc + cm->oesc[y][dsq[i-1]]; }
		  }
		}
		/* J and R from R: i == 1 (d == j), v != y; y cell at j, d */
		if(v != y && do_R_y && in0 && (do_J_v || do_R_v) && j >= vhdn && j <= vhdx && j >= h0n && j <= h0x) { 
		  on = ox = j;
		  ILIR_TERM(do_J_v, FALSE, do_R_v);
		  t[j-vhdn] = Rbeta[y][jp_y][j-h0n] + tsc;
		}
		break;
	      case MR_st:
	      case IR_st:
		/* J from J, R from R: j != L; y cell at j+sdr, d+sd (for v == y, an IR self term from row j+1) */
		if(j != L && in1) { 
		  on = ESL_MAX(vhdn, h1n - sd); ox = ESL_MIN(vhdx, h1x - sd);
		  if(on <= ox && do_J_v && do_J_y) { 
		    ILIR_TERM(TRUE, FALSE, FALSE);
		    for (d = on; d <= ox; d++) t[d-vhdn] = Jbeta[y][jp_y+sdr][d-h1n+sd] + tsc + cm->oesc[y][dsq[j+1]];
		  }
		  if(on <= ox && do_R_v && do_R_y) { 
		    ILIR_TERM(FALSE, FALSE, TRUE);
		    for (d = on; d <= ox; d++) t[d-vhdn] = Rbeta[y][jp_y+sdr][d-h1n+sd] + tsc + cm->oesc[y][dsq[j+1]];
		  }
		}
		/* J and L from L: j == L, v != y; y cell at j, d */
		if(j == L && v != y && do_L_y && in0 && (do_J_v || do_L_v)) { 
		  on = ESL_MAX(vhdn, h0n); ox = ESL_MIN(vhdx, h0x);
		  if(on <= ox) { 
		    ILIR_TERM(do_J_v, do_L_v, FALSE);
		    for (d = on; d <= ox; d++) t[d-vhdn] = Lbeta[y][jp_y][d-h0n] + tsc;
		  }
		}
		break;
	      case S_st:
	      case E_st:
	      case D_st:
		if(in0) { 
		  on = ESL_MAX(vhdn, h0n); ox = ESL_MIN(vhdx, h0x);
		  if(on <= ox && do_J_v && do_J_y) { ILIR_TERM(TRUE, FALSE, FALSE); for (d = on; d <= ox; d++) t[d-vhdn] = Jbeta[y][jp_y][d-h0n] + tsc; }
		  if(on <= ox && do_L_v && do_L_y) { ILIR_TERM(FALSE, TRUE, FALSE); for (d = on; d <= ox; d++) t[d-vhdn] = Lbeta[y][jp_y][d-h0n] + tsc; }
		  if(on <= ox && do_R_v && do_R_y) { ILIR_TERM(FALSE, FALSE, TRUE); for (d = on; d <= ox; d++) t[d-vhdn] = Rbeta[y][jp_y][d-h0n] + tsc; }
		}
		break;
	      } /* end of switch(cm->sttype[y]) */
#undef ILIR_TERM
	    } /* end of loop over parents y */

	    /* The R deck (IL or IR), and the J and L decks of IR, have no
	     * self term from this row: FLogsum the term rows in parent order
	     */
	    if(do_R_v) for (k = 0; k < nRo; k++) for (dp_v = opRn[k]; dp_v <= opRx[k]; dp_v++) Rbeta[v][jp_v][dp_v] = FLogsum(Rbeta[v][jp_v][dp_v], opR[k][dp_v]);
	    if(! is_il) { 
	      if(do_J_v) for (k = 0; k < nJo; k++) for (dp_v = oJn[k]; dp_v <= oJx[k]; dp_v++) Jbeta[v][jp_v][dp_v] = FLogsum(Jbeta[v][jp_v][dp_v], oJ[k][dp_v]);
	      if(do_L_v) for (k = 0; k < nLo; k++) for (dp_v = oLn[k]; dp_v <= oLx[k]; dp_v++) Lbeta[v][jp_v][dp_v] = FLogsum(Lbeta[v][jp_v][dp_v], oL[k][dp_v]);
	    }
	    rnJ[r] = nJo; rnL[r] = nLo;
	    /* ensure all cells are >= IMPOSSIBLE (IL J and L: in the serial pass below) */
	    for (dp_v = vhdx - vhdn; dp_v >= 0; dp_v--) { 
	      if (do_J_v && ! is_il && Jbeta[v][jp_v][dp_v] < IMPOSSIBLE) Jbeta[v][jp_v][dp_v] = IMPOSSIBLE;
	      if (do_L_v && ! is_il && Lbeta[v][jp_v][dp_v] < IMPOSSIBLE) Lbeta[v][jp_v][dp_v] = IMPOSSIBLE;
	      if (do_R_v &&            Rbeta[v][jp_v][dp_v] < IMPOSSIBLE) Rbeta[v][jp_v][dp_v] = IMPOSSIBLE;
	    }
	  } /* end of loop over the rows r of this group */

	  /* IL J and L: the serial passes over d (descending) of the nr rows, interleaved */
	  if(is_il && (do_J_v || do_L_v)) { 
	    maxw = 0; 
	    for (r = 0; r < nr; r++) maxw = ESL_MAX(maxw, rhdx[r] - rhdn[r] + 1);
	    for (dd = 0; dd < maxw; dd++) { 
	      for (r = 0; r < nr; r++) { 
		d = rhdx[r] - dd; 
		if(d < rhdn[r]) continue;
		j    = jg - r; 
		jp_v = j - jmin[v]; 
		dp_v = d - rhdn[r]; 
		i    = j-d+1;
		sv   = (rself[r] && d != j && d+1 <= rhdx[r]) ? TRUE : FALSE; /* is the self cell (j,d+1) in v's band? */
		if(do_J_v) { 
		  float **oJ = opJ + r * tpr; int *oJn = opJn + r * tpr, *oJx = opJx + r * tpr;
		  sc = Jbeta[v][jp_v][dp_v];
		  for (k = 0; k < rnJ[r]; k++) { 
		    if(k == rsJ[r] && sv) sc = FLogsum(sc, Jbeta[v][jp_v][dp_v+1] + tsc_self + cm->oesc[v][dsq[i-1]]);
		    if(dp_v >= oJn[k] && dp_v <= oJx[k]) sc = FLogsum(sc, oJ[k][dp_v]);
		  }
		  if(rsJ[r] == rnJ[r] && sv) sc = FLogsum(sc, Jbeta[v][jp_v][dp_v+1] + tsc_self + cm->oesc[v][dsq[i-1]]);
		  Jbeta[v][jp_v][dp_v] = (sc < IMPOSSIBLE) ? IMPOSSIBLE : sc;
		}
		if(do_L_v) { 
		  float **oL = opL + r * tpr; int *oLn = opLn + r * tpr, *oLx = opLx + r * tpr;
		  sc = Lbeta[v][jp_v][dp_v];
		  for (k = 0; k < rnL[r]; k++) { 
		    if(k == rsL[r] && sv) sc = FLogsum(sc, Lbeta[v][jp_v][dp_v+1] + tsc_self + cm->oesc[v][dsq[i-1]]);
		    if(dp_v >= oLn[k] && dp_v <= oLx[k]) sc = FLogsum(sc, oL[k][dp_v]);
		  }
		  if(rsL[r] == rnL[r] && sv) sc = FLogsum(sc, Lbeta[v][jp_v][dp_v+1] + tsc_self + cm->oesc[v][dsq[i-1]]);
		  Lbeta[v][jp_v][dp_v] = (sc < IMPOSSIBLE) ? IMPOSSIBLE : sc;
		}
	      }
	    }
	  }
	} /* end of loop over groups of rows jg */
      } /* end of 'else' (entered if cm->sttype[v] != BEGL_S nor BEGR_S */
      /* we're done calculating deck v for everything but local ends */

      /* deal with local alignment end transitions v->EL (EL = deck at M.) */
      if ((cm->flags & CMH_LOCAL_END) && NOT_IMPOSSIBLE(cm->endsc[v])) {
	sd       = StateDelta(cm->sttype[v]);      /* note sd  is for state v */
	sdl      = StateLeftDelta(cm->sttype[v]);  /* note sdl is for state v */
	sdr      = StateRightDelta(cm->sttype[v]); /* note sdr is for state v */
	emitmode = Emitmode(cm->sttype[v]);        /* note emitmode is for state v */
      
	/* we handle all three possible modes (J,L,R) differently because they have different boundary conditions */

	/* J mode */
	if(do_J_v && cp9b->Jvalid[cm->M]) { 
	  jn = jmin[v] - sdr;
	  if(jn < 0) jn = 0; /* no EL row j < 0; empty by band logic only while imin[v] >= 1 */
	  jx = jmax[v] - sdr;
	  for (j = jn; j <= jx; j++) {
	    jp_v = j - jmin[v];
	    dn   = hd_min(cp9b, v, jp_v + sdr) - sd;
	    dx   = hd_max(cp9b, v, jp_v + sdr) - sd;
	    if(dn < 0) dn = 0; /* no EL cell with d < 0: v cannot emit its residues of a shorter subseq */
	    i    = j-dn+1;                     /* we'll decrement this in for (d... loops inside switch below */
	    dp_v = dn - hd_min(cp9b, v, jp_v + sdr);  /* we'll increment this in for (d... loops inside switch below */
	    
	    switch (emitmode) {
	    case EMITPAIR:
	      for (d = dn; d <= dx; d++, dp_v++, i--) {
		escore = esc_vAA[v][dsq[i-1]*cm->abc->Kp+dsq[j+1]];
		Jbeta[cm->M][j][d] = FLogsum(Jbeta[cm->M][j][d], (Jbeta[v][jp_v+sdr][dp_v+sd] + cm->endsc[v] + escore));
	      }
	      break;
	    case EMITLEFT:
	      for (d = dn; d <= dx; d++, dp_v++, i--) {
		escore = esc_vAA[v][dsq[i-1]];
		Jbeta[cm->M][j][d] = FLogsum(Jbeta[cm->M][j][d], (Jbeta[v][jp_v+sdr][dp_v+sd] + cm->endsc[v] + escore));
	      }
	      break;
	      
	    case EMITRIGHT:
	      escore = esc_vAA[v][dsq[j+1]];
	      for (d = dn; d <= dx; d++, dp_v++) {
		Jbeta[cm->M][j][d] = FLogsum(Jbeta[cm->M][j][d], (Jbeta[v][jp_v+sdr][dp_v+sd] + cm->endsc[v] + escore));
	      }
	      break;
	      
	    case EMITNONE:
	      for (d = dn; d <= dx; d++, dp_v++) {
		Jbeta[cm->M][j][d] = FLogsum(Jbeta[cm->M][j][d], (Jbeta[v][jp_v+sdr][dp_v+sd] + cm->endsc[v]));
	      }
	      break;
	    }
	  }
	}

	/* L mode: again, this code is inefficient, but I chose not to try to optimize lest it get more complex */
	if(do_L_v && cp9b->Lvalid[cm->M]) { 
	  jn = jmin[v];
	  jx = jmax[v];
	  for (j = jn; j <= jx; j++) {
	    jp_v = j - jmin[v];
	    dn   = hd_min(cp9b, v, jp_v) - sdl;
	    dx   = hd_max(cp9b, v, jp_v) - sdl;
	    if(dn < 0) dn = 0; /* no EL cell with d < 0: v cannot emit its residues of a shorter subseq */
	    i    = j-dn+1;               /* we'll decrement this in for (d... loops inside switch below */
	    dp_v = dn - hd_min(cp9b, v, jp_v);  /* we'll increment this in for (d... loops inside switch below */

	    switch (emitmode) {
	    case EMITPAIR:
	      if(j == L) { /* only allow transition from L if we haven't emitted any residues rightwise (j==L) */
		for (d = dn; d <= dx; d++, dp_v++, i--) {
		  escore = cm->lmesc[v][dsq[i-1]];
		  Lbeta[cm->M][j][d] = FLogsum(Lbeta[cm->M][j][d], (Lbeta[v][jp_v][dp_v+sdl] + cm->endsc[v] + escore));
		}
	      }
	      break;

	    case EMITLEFT:
	      for (d = dn; d <= dx; d++, dp_v++, i--) {
		escore = esc_vAA[v][dsq[i-1]];
		Lbeta[cm->M][j][d] = FLogsum(Lbeta[cm->M][j][d], (Lbeta[v][jp_v][dp_v+sdl] + cm->endsc[v] + escore));
	      }
	      break;
	      
	    case EMITRIGHT:
	      if(j == L) { /* only allow transition from L if we haven't emitted any residues rightwise (j==L) */
		for (d = dn; d <= dx; d++, dp_v++) {
		  Lbeta[cm->M][j][d] = FLogsum(Lbeta[cm->M][j][d], (Lbeta[v][jp_v][dp_v] + cm->endsc[v]));
		}
	      }
	      break;
	      
	    case EMITNONE:
	      for (d = dn; d <= dx; d++, dp_v++) {
		Lbeta[cm->M][j][d] = FLogsum(Lbeta[cm->M][j][d], (Lbeta[v][jp_v][dp_v] + cm->endsc[v]));
	      }
	      break;
	    }
	  }
	} /* end of if(do_L_v) */

	/* R mode: again, this code is inefficient, but I chose not to try to optimize lest it get more complex */
	if(do_R_v && cp9b->Rvalid[cm->M]) { 
	  jn = jmin[v] - sdr;
	  if(jn < 0) jn = 0; /* no EL row j < 0; empty by band logic only while imin[v] >= 1 */
	  jx = jmax[v] - sdr;
	  for (j = jn; j <= jx; j++) {
	    jp_v = j - jmin[v];
	    dn   = hd_min(cp9b, v, jp_v + sdr) - sdr;
	    dx   = hd_max(cp9b, v, jp_v + sdr) - sdr;
	    if(dn < 0) dn = 0; /* no EL cell with d < 0: v cannot emit its residues of a shorter subseq */
	    i    = j-dn+1;                     /* we'll decrement this in for (d... loops inside switch below */
	    dp_v = dn - hd_min(cp9b, v, jp_v + sdr);  /* we'll increment this in for (d... loops inside switch below */
	    
	    switch (emitmode) {
	    case EMITPAIR:
	      for (d = dn; d <= dx; d++, dp_v++, i--) {
		if(i == 1) { /* only allow transition from R if we haven't emitted any residues leftwise (i==1) */
		  escore = cm->rmesc[v][dsq[j+1]];
		  Rbeta[cm->M][j][d] = FLogsum(Rbeta[cm->M][j][d], (Rbeta[v][jp_v+sdr][dp_v+sdr] + cm->endsc[v] + escore));
		}
	      }
	      break;
	    case EMITLEFT:
	      for (d = dn; d <= dx; d++, dp_v++, i--) {
		if(i == 1) { /* only allow transition from R if we haven't emitted any residues leftwise (i==1) */
		  Rbeta[cm->M][j][d] = FLogsum(Rbeta[cm->M][j][d], (Rbeta[v][jp_v][dp_v] + cm->endsc[v]));
		}
	      }
	      break;
	      
	    case EMITRIGHT:
	      escore = esc_vAA[v][dsq[j+1]];
	      for (d = dn; d <= dx; d++, dp_v++) {
		Rbeta[cm->M][j][d] = FLogsum(Rbeta[cm->M][j][d], (Rbeta[v][jp_v+sdr][dp_v+sdr] + cm->endsc[v] + escore));
	      }
	      break;
	      
	    case EMITNONE:
	      for (d = dn; d <= dx; d++, dp_v++) {
		Rbeta[cm->M][j][d] = FLogsum(Rbeta[cm->M][j][d], (Rbeta[v][jp_v+sdr][dp_v+sdr] + cm->endsc[v]));
	      }
	      break;
	    }
	  }
	} /* end of if(do_R_v) */
      } /* end of calculating EL scores */
    } /* end of if !StateIsDetached() */
  } /* end loop over decks v. */
  free(vhdnA); vhdnA = NULL;
  free(vhdxA); vhdxA = NULL;
  free(termA); free(opJ); free(opL); free(opR);
  free(opJn); free(opJx); free(opLn); free(opLx); free(opRn); free(opRx);

  /* Deal with last step needed for local alignment
   * w.r.t. ends: left-emitting, EL->EL transitions. (EL = deck at M.)
   * Sparse EL: in each mode, the v->EL writes above reach row j only up to
   * d = eldmax[j] (see tr_hb_el_compute_dmax()), so cells d > eldmax[j]
   * are still IMPOSSIBLE and the self-transition steps that read them are
   * exact no-ops (FLogsum(x, IMPOSSIBLE + el_selfsc) == x). Start each
   * row's downward sweep at d = eldmax[j]-1 instead of d = j-1.
   */
  if (cm->flags & CMH_LOCAL_END) {
    ESL_ALLOC(eldmax, sizeof(int) * (L+1));
    if(cp9b->Jvalid[cm->M]) {
      tr_hb_el_compute_dmax(cm, cp9b, L, TRMODE_J, eldmax);
      for (j = L; j > 0; j--) { /* careful w/ boundary here */
	for (d = eldmax[j]-1; d >= 0; d--) { /* careful w/ boundary here */
	  Jbeta[cm->M][j][d] = FLogsum(Jbeta[cm->M][j][d], (Jbeta[cm->M][j][d+1] + cm->el_selfsc));
	}
      }
    }
    if(fill_L && cp9b->Lvalid[cm->M]) {
      tr_hb_el_compute_dmax(cm, cp9b, L, TRMODE_L, eldmax);
      for (j = L; j > 0; j--) { /* careful w/ boundary here */
	for (d = eldmax[j]-1; d >= 0; d--) { /* careful w/ boundary here */
	  Lbeta[cm->M][j][d] = FLogsum(Lbeta[cm->M][j][d], (Lbeta[cm->M][j][d+1] + cm->el_selfsc));
	}
      }
    }
    if(fill_R && cp9b->Rvalid[cm->M]) {
      tr_hb_el_compute_dmax(cm, cp9b, L, TRMODE_R, eldmax);
      for (j = L; j > 0; j--) { /* careful w/ boundary here */
	for (d = eldmax[j]-1; d >= 0; d--) { /* careful w/ boundary here */
	  Rbeta[cm->M][j][d] = FLogsum(Rbeta[cm->M][j][d], (Rbeta[cm->M][j][d+1] + cm->el_selfsc));
	}
      }
    }
    free(eldmax);
    eldmax = NULL;
  }
fail_flag = FALSE;
  if(do_check) { 
    /* Check for consistency between the Inside alpha matrix and the
     * Outside beta matrix. we assume the Inside CYK parse score
     * (optsc) is the optimal score, so for all v,j,d:
     * 
     * Jalpha[v][j][d] + Jbeta[v][j][d] <= optsc
     * Lalpha[v][j][d] + Lbeta[v][j][d] <= optsc
     * Ralpha[v][j][d] + Rbeta[v][j][d] <= optsc
     *
     * We do a more extensive check in cm_TrCYKOutsideAlignHB(), but
     * it doesn't apply here, because we've summed all parsetrees
     * instead of finding only the optimal one.
     *
     * This is an expensive check and should only be done while
     * debugging.
     */
    vmax  = (cm->flags & CMH_LOCAL_END) ? cm->M : cm->M-1;
    if     (preset_mode == TRMODE_J) optsc = Jalpha[0][jp_0][Lp_0];
    else if(preset_mode == TRMODE_L) optsc = Lalpha[0][jp_0][Lp_0];
    else if(preset_mode == TRMODE_R) optsc = Ralpha[0][jp_0][Lp_0];
    else if(preset_mode == TRMODE_T) optsc = Talpha[0][jp_0][Lp_0];
    /* define bit score difference tolerance, somewhat arbitrarily: 
     * clen <= 200: tolerance is 0.001; then a function of clen: 
     * clen == 1000 tolerance is 0.005, 
     * clen == 2000, tolerance is 0.01.
     *
     * I did this b/c with tests with SSU_rRNA_eukarya I noticed
     * failures with bit score differences up to 0.004 or so.  This
     * could mean a bug, but I couldn't get any average sized model to
     * fail with a difference above 0.001, so I blamed it on
     * precision. I'm not entirely convinced it isn't a bug but
     * until I see a failure on a smaller model it seems precision
     * is the most likely explanation, right?  
     */ 
    tol = ESL_MAX(1e-3, (float) cm->clen / 200000.); 
    for(v = 0; v <= vmax; v++) { 
      do_J_v = cp9b->Jvalid[v]           ? TRUE : FALSE;
      do_L_v = cp9b->Lvalid[v] && fill_L ? TRUE : FALSE;
      do_R_v = cp9b->Rvalid[v] && fill_R ? TRUE : FALSE;
      do_T_v = cp9b->Tvalid[v] && fill_T ? TRUE : FALSE;
      jn = (v == cm->M) ? 1 : jmin[v];
      jx = (v == cm->M) ? L : jmax[v];
      for(j = jn; j <= jx; j++) { 
	jp_v = (v == cm->M) ? j : j - jmin[v];
	dn   = (v == cm->M) ? 0 : hd_min(cp9b, v, jp_v);
	dx   = (v == cm->M) ? j : hd_max(cp9b, v, jp_v);
	for(d = dn; d <= dx; d++) { 
	  dp_v = (v == cm->M) ? d : d - hd_min(cp9b, v, jp_v);
	  Jsc  = (do_J_v) ? Jalpha[v][jp_v][dp_v] + Jbeta[v][jp_v][dp_v] - optsc : IMPOSSIBLE;
	  Lsc  = (do_L_v) ? Lalpha[v][jp_v][dp_v] + Lbeta[v][jp_v][dp_v] - optsc : IMPOSSIBLE;
	  Rsc  = (do_R_v) ? Ralpha[v][jp_v][dp_v] + Rbeta[v][jp_v][dp_v] - optsc : IMPOSSIBLE;
	  Tsc  = (do_T_v) ? Talpha[v][jp_v][dp_v] + Tbeta[v][jp_v][dp_v] - optsc : IMPOSSIBLE;
	  if(Jsc > tol) { 
	    printf("Check 1 J failure: v: %4d j: %4d d: %4d (%.4f + %.4f) %.4f > %.4f\n", 
		   v, j, d, Jalpha[v][jp_v][dp_v], Jbeta[v][jp_v][dp_v], Jalpha[v][jp_v][dp_v] + Jbeta[v][jp_v][dp_v], optsc);
	    fail_flag = TRUE;
	  }
	  if(Lsc > tol) { 
	    printf("Check 1 L failure: v: %4d j: %4d d: %4d (%.4f + %.4f) %.4f > %.4f\n", 
		   v, j, d, Lalpha[v][jp_v][dp_v], Lbeta[v][jp_v][dp_v], Lalpha[v][jp_v][dp_v] + Lbeta[v][jp_v][dp_v], optsc);
	    fail_flag = TRUE;
	  }
	  if(Rsc > tol) { 
	    printf("Check 1 R failure: v: %4d j: %4d d: %4d (%.4f + %.4f) %.4f > %.4f\n", 
		   v, j, d, Ralpha[v][jp_v][dp_v], Rbeta[v][jp_v][dp_v], Ralpha[v][jp_v][dp_v] + Rbeta[v][jp_v][dp_v], optsc);
	    fail_flag = TRUE;
	  }
	  if(Tsc > tol) { 
	    printf("Check 1 T failure: v: %4d j: %4d d: %4d (%.4f + %.4f) %.4f > %.4f\n", 
		   v, j, d, Talpha[v][jp_v][dp_v], Tbeta[v][jp_v][dp_v], Talpha[v][jp_v][dp_v] + Tbeta[v][jp_v][dp_v], optsc);
	    fail_flag = TRUE;
	  }
	}
      }
    }
  }
  if(fail_flag) for(j = 1; j <= L; j++) printf("dsq[%4d]: %4d\n", j, dsq[j]);

#if eslDEBUGLEVEL >= 2
  /* Uncomment to dump matrix to file. Careful...this could be very large. */
  /* FILE *fp1; fp1 = fopen("tmp.tru_ohbmx", "w");   cm_tr_hb_mx_Dump(fp1, mx, preset_mode, TRUE); fclose(fp1); */
#endif

  if(do_check) { 
    if(fail_flag) ESL_FAIL(eslFAIL, errbuf, "Tr Inside/Outside HB check FAILED.");
    ESL_DPRINTF1(("#DEBUG: SUCCESS! Tr Inside/Outside HB check PASSED.\n"));
    printf("SUCCESS! Tr Inside/Outside HB check PASSED.\n");
  }

  if     (preset_mode == TRMODE_J) optsc = Jalpha[0][jp_0][Lp_0];
  else if(preset_mode == TRMODE_L) optsc = Lalpha[0][jp_0][Lp_0];
  else if(preset_mode == TRMODE_R) optsc = Ralpha[0][jp_0][Lp_0];
  else if(preset_mode == TRMODE_T) optsc = Talpha[0][jp_0][Lp_0];
  ESL_DPRINTF1(("#DEBUG: \tcm_TrOutsideAlignHB() sc : %f (sc is from Inside!)\n", optsc));

  return eslOK;

 ERROR:
  if(vhdnA != NULL) free(vhdnA);
  if(vhdxA != NULL) free(vhdxA);
  if(termA != NULL) free(termA);
  if(opJ   != NULL) free(opJ);
  if(opL   != NULL) free(opL);
  if(opR   != NULL) free(opR);
  if(opJn  != NULL) free(opJn);
  if(opJx  != NULL) free(opJx);
  if(opLn  != NULL) free(opLn);
  if(opLx  != NULL) free(opLx);
  if(opRn  != NULL) free(opRn);
  if(opRx  != NULL) free(opRx);
  ESL_FAIL(status, errbuf, "Memory allocation error.\n");
}

/* Function: cm_TrPosterior() 
 * Date:     EPN, Tue Sep 13 16:18:25 2011
 * Note:     based on Ian Holmes' P7EmitterPosterior() from HMMER's 2.x postprob.c
 *
 * Purpose: Combines non-banded cm_TrInside and cm_TrOutside matrices
 *           into a posterior probability matrix. The value in
 *           post->{J,L,R}[v][j][d] is the log of the posterior
 *           probability of a parse subtree rooted at v emitting the
 *           subsequence i..j (i=j-d+1) and being in J, L, or R mode
 *           at at state v.  The caller must provide a <post> float
 *           matrix, but this matrix may be the same matrix as that
 *           provided as Outside <out_mx>, (overwriting it will not
 *           compromise the algorithm).
 *
 * Args:     cm          - the model
 *           errbuf      - char buffer for reporting errors
 *           L           - length of the target sequence we're aligning
 *           size_limit  - max number of Mb for DP matrix, if matrix is bigger return eslERANGE 
 *           preset_mode - mode of alignment: TRMODE_J, TRMODE_L, TRMODE_R, or TRMODE_T
 *           ins_mx      - pre-calculated Inside matrix 
 *           out_mx      - pre-calculated Outside matrix
 *           post_mx     - pre-allocated matrix for Posteriors 
 *
 * Return:   eslOK on success, eslEINCOMPAT on contract violation
 */
int
cm_TrPosterior(CM_t *cm, char *errbuf, int L, float size_limit, char preset_mode,
	       CM_TR_MX *ins_mx, CM_TR_MX *out_mx, CM_TR_MX *post_mx)
{
  int   status;   /* Easel status code */
  int   v;        /* state index */
  int   j;        /* position */
  int   d;        /* subsequence length */
  float sc;       /* optimal Inside score */
  int   fill_L, fill_R, fill_T; /* should we fill-in values for L, R, T? (we always fill in J) */

  /* Determine which matrices we need to fill-in, and the optimal score */
  if (preset_mode != TRMODE_J && preset_mode != TRMODE_L && preset_mode != TRMODE_R && preset_mode != TRMODE_T) ESL_FAIL(eslEINVAL, errbuf, "cm_TrPosterior(): preset_mode is not J, L, R, or T");
  if((status = cm_TrFillFromMode(preset_mode, &fill_L, &fill_R, &fill_T)) != eslOK) ESL_FAIL(status, errbuf, "cm_TrPosterior, bogus preset_mode: %d", preset_mode);
  if(preset_mode == TRMODE_J) sc = ins_mx->Jdp[0][L][L];
  if(preset_mode == TRMODE_L) sc = ins_mx->Ldp[0][L][L];
  if(preset_mode == TRMODE_R) sc = ins_mx->Rdp[0][L][L];
  if(preset_mode == TRMODE_T) sc = ins_mx->Tdp[0][L][L];

  /* grow our post matrix, but only if isn't also our out_mx in which
   * case we know we're already big enought (also in that case we
   * don't want to call GrowTo b/c it can potentially free the DP
   * matrix memory and reallocate it, which would be bad b/c we 
   * need the out_mx!) 
   */
  if(post_mx != out_mx) { 
    if((status = cm_tr_mx_GrowTo(cm, post_mx, errbuf, L, size_limit)) != eslOK) return status;
  }

  /* If local ends are on, start with the EL state (cm->M), otherwise
   * it's not a valid deck. */
  if(cm->flags & CMH_LOCAL_END) { 
    for (j = 0; j <= L; j++) {
      for (d = 0; d <= j; d++) {
	post_mx->Jdp[cm->M][j][d] = ins_mx->Jdp[cm->M][j][d] + out_mx->Jdp[cm->M][j][d] - sc;
      }
    }
    if(fill_L) { 
      for (j = 0; j <= L; j++) {
	for (d = 0; d <= j; d++) {
	  post_mx->Ldp[cm->M][j][d] = ins_mx->Ldp[cm->M][j][d] + out_mx->Ldp[cm->M][j][d] - sc;
	}
      }
    }
    if(fill_R) { 
      for (j = 0; j <= L; j++) {
	for (d = 0; d <= j; d++) {
	  post_mx->Rdp[cm->M][j][d] = ins_mx->Rdp[cm->M][j][d] + out_mx->Rdp[cm->M][j][d] - sc;
	}
      }
    }
  }

  /* Fill in the rest of the matrices */
  for (v = cm->M-1; v >= 0; v--) { 
    for (j = 0; j <= L; j++) {
      for (d = 0; d <= j; d++) { 
	post_mx->Jdp[v][j][d] = ins_mx->Jdp[v][j][d] + out_mx->Jdp[v][j][d] - sc;
      }
    }
  }
  if (fill_L) { 
    for (v = cm->M-1; v >= 0; v--) { 
      for (j = 0; j <= L; j++) {
	for (d = 0; d <= j; d++) { 
	  post_mx->Ldp[v][j][d] = ins_mx->Ldp[v][j][d] + out_mx->Ldp[v][j][d] - sc;
	}
      }
    }
  }
  if (fill_R) { 
    for (v = cm->M-1; v >= 0; v--) { 
      for (j = 0; j <= L; j++) {
	for (d = 0; d <= j; d++) { 
	  post_mx->Rdp[v][j][d] = ins_mx->Rdp[v][j][d] + out_mx->Rdp[v][j][d] - sc;
	}
      }
    }
  }
  if (fill_T) { 
    for (v = cm->M-1; v >= 0; v--) { 
      if (v == 0 || cm->sttype[v] == B_st) { 
	for (j = 0; j <= L; j++) {
	  for (d = 0; d <= j; d++) { 
	    post_mx->Tdp[v][j][d] = ins_mx->Tdp[v][j][d] + out_mx->Tdp[v][j][d] - sc;
	  }
	}
      }
    }
  }
#if eslDEBUGLEVEL >= 2
  /* Uncomment to dump matrix to file. Careful...this could be very large. */
  /* FILE *fp1; fp1 = fopen("tmp.tru_pmx", "w");   cm_tr_mx_Dump(fp1, post_mx, preset_mode, TRUE); fclose(fp1); */
#endif

  return eslOK;
}


/* Function: cm_TrPosteriorHB() 
 * Date:     EPN, Tue Oct 11 09:24:07 2011
 * Note:     based on Ian Holmes' P7EmitterPosterior() from HMMER's 2.x postprob.c
 *
 * Purpose: Combines HMM banded cm_TrInside and cm_TrOutside matrices
 *           into a posterior probability matrix. Any cells outside of
 *           the HMM bands do not exist in memory. The value in
 *           post->{J,L,R}[v][jp_v][dp_v] is the log of the posterior
 *           probability of a parse subtree rooted at v emitting the
 *           subsequence i..j (i=j-d+1) and being in J, L, or R mode
 *           at at state v, with jp_v = j-jmin[v] and dp_v =
 *           d-hdmin[v][jp_v].  The caller must provide a <post> float
 *           matrix, but this matrix may be the same matrix as that
 *           provided as Outside <out_mx>, (overwriting it will not
 *           compromise the algorithm).
 *
 * Args:     cm          - the model
 *           errbuf      - char buffer for reporting errors
 *           L           - length of the target sequence we're aligning
 *           size_limit  - max number of Mb for DP matrix, if matrix is bigger return eslERANGE 
 *           preset_mode - mode of alignment: TRMODE_J, TRMODE_L, TRMODE_R, or TRMODE_T
 *           ins_mx      - pre-calculated Inside matrix 
 *           out_mx      - pre-calculated Outside matrix
 *           post_mx     - pre-allocated matrix for Posteriors 
 *
 * Return:   <eslOK> on success.
 * Throws:   <eslERANGE> if required DP matrix size exceeds <size_limit>
 *           <eslEINVAL> if the full sequence is not within the bands for state 0
 *           In either case the post_mx is not filled
 */
int
cm_TrPosteriorHB(CM_t *cm, char *errbuf, int L, float size_limit, char preset_mode, 
		 CM_TR_HB_MX *ins_mx, CM_TR_HB_MX *out_mx, CM_TR_HB_MX *post_mx)
{
  int   status;   /* Easel status code */
  int     *eldmax = NULL;   /* [0..L] sparse-EL upper d bound per EL row, see tr_hb_el_compute_dmax() */
  int   v;        /* state index */
  int   j;        /* position */
  int   d;        /* subsequence length */
  int   jp_v;     /* j offset in HMM banded matrix */
  int   dp_v;     /* d offset in HMM banded matrix */
  int   jx;       /* max j */
  int   dx;       /* max d */
  int   jp_0;     /* L offset in ROOT_S's (v==0) j band */
  int   Lp_0;     /* L offset in ROOT_S's (v==0) d band */
  float sc;       /* optimal Inside score */
  int   fill_L, fill_R, fill_T; /* must we fill in the L, R, and T matrices? */

  /* ptrs to cp9b info, for convenience */
  CP9Bands_t *cp9b = cm->cp9b;
  int     *jmin  = cp9b->jmin;  
  int     *jmax  = cp9b->jmax;
  int    **hdmin = cp9b->hdmin;
  int    **hdmax = cp9b->hdmax;

  /* Determine which matrices we need to fill in, based on <preset_mode> */
  if (preset_mode != TRMODE_J && preset_mode != TRMODE_L && preset_mode != TRMODE_R && preset_mode != TRMODE_T) ESL_FAIL(eslEINVAL, errbuf, "cm_TrPosteriorHB(): preset_mode is not J, L, R, or T");
  if((status = cm_TrFillFromMode(preset_mode, &fill_L, &fill_R, &fill_T)) != eslOK) ESL_FAIL(status, errbuf, "cm_TrPosteriorHB(), bogus mode: %d", preset_mode);

  /* ensure a full alignment to ROOT_S (v==0) is allowed by the bands */
  if (cm->cp9b->jmin[0] > L || cm->cp9b->jmax[0] < L) ESL_FAIL(eslEINVAL, errbuf, "cm_CYKInsideAlignHB(): L (%d) is outside ROOT_S's j band (%d..%d)\n", L, cm->cp9b->jmin[0], cm->cp9b->jmax[0]);
  jp_0 = L - jmin[0];
  if (hd_min(cm->cp9b, 0, jp_0) > L || hd_max(cm->cp9b, 0, jp_0) < L) ESL_FAIL(eslEINVAL, errbuf, "cm_CYKInsideAlignHB(): L (%d) is outside ROOT_S's d band (%d..%d)\n", L, hd_min(cm->cp9b, 0, jp_0), hd_max(cm->cp9b, 0, jp_0));
  Lp_0 = L - hd_min(cp9b, 0, jp_0);

  /* Determine the optimal score */
  if(preset_mode == TRMODE_J) sc = ins_mx->Jdp[0][jp_0][Lp_0];
  if(preset_mode == TRMODE_L) sc = ins_mx->Ldp[0][jp_0][Lp_0];
  if(preset_mode == TRMODE_R) sc = ins_mx->Rdp[0][jp_0][Lp_0];
  if(preset_mode == TRMODE_T) sc = ins_mx->Tdp[0][jp_0][Lp_0];

  /* grow our post matrix, but only if isn't also our out_mx in which
   * case we know we're already big enought (also in that case we
   * don't want to call GrowTo b/c it can potentially free the DP
   * matrix memory and reallocate it, which would be bad b/c we 
   * need the out_mx!) 
   */
  if(post_mx != out_mx) { 
    if((status = cm_tr_hb_mx_GrowTo(cm, post_mx, errbuf, cm->cp9b, L, size_limit)) != eslOK) return status; 
  }

  /* If local ends are on, start with the non-banded EL state (cm->M), otherwise it's not a valid deck.
   * Sparse EL: the Inside EL deck is the fixed ramp el_scA[d] = el_selfsc * d
   * (cm_TrInsideAlignHB() no longer fills it), so use that. In each mode the
   * Outside EL deck is exactly IMPOSSIBLE for d > eldmax[j] (see
   * tr_hb_el_compute_dmax()), where the posterior is therefore exactly
   * IMPOSSIBLE too: when <post_mx> is <out_mx> (all callers) those cells
   * already hold it, so only d <= eldmax[j] is computed; otherwise they are
   * set explicitly.
   */
  if(cm->flags & CMH_LOCAL_END) {
    float *el_scA_post;
    ESL_ALLOC(el_scA_post, sizeof(float) * (L+1));
    for (d = 0; d <= L; d++) el_scA_post[d] = cm->el_selfsc * d;
    ESL_ALLOC(eldmax, sizeof(int) * (L+1));
    if(cp9b->Jvalid[cm->M]) {
      tr_hb_el_compute_dmax(cm, cp9b, L, TRMODE_J, eldmax);
      for (j = 0; j <= L; j++) {
	for (d = 0; d <= eldmax[j]; d++) {
	  post_mx->Jdp[cm->M][j][d] = el_scA_post[d] + out_mx->Jdp[cm->M][j][d] - sc;
	}
	if(post_mx != out_mx && (! post_mx->el_banded)) for (d = ESL_MAX(0, eldmax[j]+1); d <= j; d++) post_mx->Jdp[cm->M][j][d] = IMPOSSIBLE;
      }
    }
    if(fill_L && cp9b->Lvalid[cm->M]) {
      tr_hb_el_compute_dmax(cm, cp9b, L, TRMODE_L, eldmax);
      for (j = 0; j <= L; j++) {
	for (d = 0; d <= eldmax[j]; d++) {
	  post_mx->Ldp[cm->M][j][d] = el_scA_post[d] + out_mx->Ldp[cm->M][j][d] - sc;
	}
	if(post_mx != out_mx && (! post_mx->el_banded)) for (d = ESL_MAX(0, eldmax[j]+1); d <= j; d++) post_mx->Ldp[cm->M][j][d] = IMPOSSIBLE;
      }
    }
    if(fill_R && cp9b->Rvalid[cm->M]) {
      tr_hb_el_compute_dmax(cm, cp9b, L, TRMODE_R, eldmax);
      for (j = 0; j <= L; j++) {
	for (d = 0; d <= eldmax[j]; d++) {
	  post_mx->Rdp[cm->M][j][d] = el_scA_post[d] + out_mx->Rdp[cm->M][j][d] - sc;
	}
	if(post_mx != out_mx && (! post_mx->el_banded)) for (d = ESL_MAX(0, eldmax[j]+1); d <= j; d++) post_mx->Rdp[cm->M][j][d] = IMPOSSIBLE;
      }
    }
    free(eldmax);
    eldmax = NULL;
    free(el_scA_post);
  }
/* Fill in the rest of the matrices */
  for (v = cm->M-1; v >= 0; v--) { 
    if(cp9b->Jvalid[v]) { 
      jx = jmax[v]-jmin[v];
      for (jp_v = 0; jp_v <= jx; jp_v++) { 
	dx = hd_max(cp9b, v, jp_v)-hd_min(cp9b, v, jp_v);
	for (dp_v = 0; dp_v <= dx; dp_v++) { 
	  post_mx->Jdp[v][jp_v][dp_v] = ins_mx->Jdp[v][jp_v][dp_v] + out_mx->Jdp[v][jp_v][dp_v] - sc;
	}
      }
    }
  }
  if(fill_L) { 
    for (v = cm->M-1; v >= 0; v--) { 
      if(cp9b->Lvalid[v]) { 
	jx = jmax[v]-jmin[v];
	for (jp_v = 0; jp_v <= jx; jp_v++) { 
	  dx = hd_max(cp9b, v, jp_v)-hd_min(cp9b, v, jp_v);
	  for (dp_v = 0; dp_v <= dx; dp_v++) { 
	    post_mx->Ldp[v][jp_v][dp_v] = ins_mx->Ldp[v][jp_v][dp_v] + out_mx->Ldp[v][jp_v][dp_v] - sc;
	  }
	}
      }
    }
  }
  if(fill_R) { 
    for (v = cm->M-1; v >= 0; v--) { 
      if(cp9b->Rvalid[v]) { 
	jx = jmax[v]-jmin[v];
	for (jp_v = 0; jp_v <= jx; jp_v++) { 
	  dx = hd_max(cp9b, v, jp_v)-hd_min(cp9b, v, jp_v);
	  for (dp_v = 0; dp_v <= dx; dp_v++) { 
	    post_mx->Rdp[v][jp_v][dp_v] = ins_mx->Rdp[v][jp_v][dp_v] + out_mx->Rdp[v][jp_v][dp_v] - sc;
	  }
	}
      }
    }
  }
  if(fill_T) { 
    for (v = cm->M-1; v >= 0; v--) { 
      if(cp9b->Tvalid[v]) { 
	jx = jmax[v]-jmin[v];
	for (jp_v = 0; jp_v <= jx; jp_v++) { 
	  dx = hd_max(cp9b, v, jp_v)-hd_min(cp9b, v, jp_v);
	  for (dp_v = 0; dp_v <= dx; dp_v++) { 
	    post_mx->Tdp[v][jp_v][dp_v] = ins_mx->Tdp[v][jp_v][dp_v] + out_mx->Tdp[v][jp_v][dp_v] - sc;
	  }
	}
      }
    }
  }
#if eslDEBUGLEVEL >= 2
  /* Uncomment to dump matrix to file. Careful...this could be very large. */
  /* FILE *fp1; fp1 = fopen("tmp.tru_phbmx", "w");   cm_tr_hb_mx_Dump(fp1, post_mx, preset_mode, TRUE); fclose(fp1); */
#endif
  return eslOK;

 ERROR:
  ESL_FAIL(status, errbuf, "Memory allocation error.\n");
}

/* Function: cm_TrEmitterPosterior()
 * Date:     EPN, Fri Oct  7 05:30:31 2011
 *
 * Purpose: Given a posterior probability cube, where the value in
 *           post[v][j][d] is the log of the posterior probability of
 *           a parse subtree rooted at v emitting the subsequence i..j
 *           (i=j-d+1), fill a CM_EMIT_MX <emit_mx> with 
 *           matrices with values:
 *
 *           emit_mx->*l_pp[v][i]: log of the posterior probability
 *           that state v emitted residue i leftwise while in * (J or
 *           L, Joint of Left) marginal mode either at (if a match
 *           state) or *after* (if an insert state) the left consensus
 *           position modeled by state v's node. 
 *
 *           emit_mx->*r_pp[v][i]: log of the posterior probability
 *           that state v emitted residue i rightwise while in * (J
 *           or R, Joint or Right) marginal mode either at (if a match
 *           state) or *before* (if an insert state) the right
 *           consensus position modeled by state v's node.
 *
 *           *l_pp[v] is NULL for states that do not emit leftwise 
 *           *r_pp[v] is NULL for states that do not emit rightwise
 *
 *           We only need to fill a subset of the *l_pp and *r_pp
 *           matrices, depending on the <preset_mode> of the alignment
 *           which is known and passed in:
 *           <preset_mode> == TRMODE_J, fill Jl_pp, Jr_pp
 *           <preset_mode> == TRMODE_L, fill Jl_pp, Jr_pp and Ll_pp
 *           <preset_mode> == TRMODE_R, fill Jl_pp, Jr_pp and Rr_pp
 *           <preset_mode> == TRMODE_T, fill Jl_pp, Jr_pp, Ll_pp, and Rr_pp
 * 
 *          This is done in 3 steps:
 *          1. Fill *l_pp[v][i] and *r_pp[v][i] with the posterior
 *             probability that state v emitted residue i either
 *             leftwise (l_pp) or rightwise (r_pp).
 *
 *          2. Normalize *l_pp and *r_pp so that probability that
 *             each residue was emitted by any state is exactly
 *             1.0.
 *
 *          3. Combine *l_pp values for MATP_MP (v) and MATP_ML (y=v+1)
 *             states in the same node so they give the value defined
 *             above (i.e. *l_pp[v] == *l_pp[y] = the PP that either v
 *             or y emitted residue i) instead of *l_pp[v] = PP that v
 *             emitted i, and *l_pp[y] = PP that y emitted i.  And
 *             combine *r_pp values for MATP_MP (v) and MATP_MR (y=v+2)
 *             states in an analogous way.
 *             
 *          If <do_check> we check to make sure the summed probability
 *          of any residue is > 0.98 and < 1.02 prior the step 2 
 *          normalization, and throw eslFAIL if not. 
 *
 *          Note: A failure of this test does not necessarily mean a
 *          bug in the code, because this check is known to fail for
 *          some cases with parsetrees that contain inserts of 100s of
 *          residues from the same IL or IR state (that utilize 100s
 *          of IL->IL or IR->IR self transitions). These cases were
 *          looked at in detail to determine if they were due to a bug
 *          in the DP code. This was logged in
 *          ~nawrockie/notebook/8_1016_inf-1rc3_bug_alignment/00LOG.
 *          The conclusion was that the failure of the posterior check
 *          is due completely to lack of precision in the float scores
 *          (not just in the logsum look-up table but also with using
 *          real log() and exp() calls). If this function returns an
 *          error, please check to see if the parsetree has a large
 *          insertion in it, if so you can expect probabilities up to
 *          1.03 due solely to this precision issue. See the notebook
 *          00LOG for more, included a check I performed to change the
 *          relevant IL->IL transition probability by very small
 *          values (~0.0001) and you can observe the posteriors change
 *          dramatically which demonstrates that precision of floats
 *          is the culprit.  (EPN, Sun Oct 26 14:54:31 2008
 *          (originally added to cm_Posterior() function 'Purpose'
 *          function which no longer exists, having been replaced by
 *          this function.)
 * 
 * Args:     cm          - the model
 *           errbuf      - for error messages
 *           L           - length of the sequence
 *           size_limit  - max number of Mb for DP matrix, if matrix is bigger return eslERANGE 
 *           post        - pre-filled posterior cube
 *           emit_mx     - pre-allocated emit matrix, grown and filled-in here
 *           preset_mode - known (pre-determined) mode of the alignment 
 *           do_check    - if TRUE, return eslEFAIL if summed prob of any residue 
 *                         (before normalization) is < 0.98 or > 1.02.
 * 
 * Returns:  <eslOK>     on success.
 * Throws:   <eslERANGE> if required DP matrix size exceeds <size_limit>
 *           <eslFAIL>   if (do_check) and any residue check fails
 *           <eslEMEM>   if we run out of memory. 
 *           If !eslOK the l_pp and r_pp values are invalid.
 */
int 
cm_TrEmitterPosterior(CM_t *cm, char *errbuf, int L, float size_limit, char preset_mode, int do_check, CM_TR_MX *post, CM_TR_EMIT_MX *emit_mx)
{
  int    status;
  int    v, j, d; /* state, position, subseq length */
  int    i;       /* sequence position */
  int    sd;      /* StateDelta(v) */
  int    sdl;     /* StateLeftDelta(v) */
  int    sdr;     /* StateRightDelta(v) */
  int    fill_L, fill_R; /* do we need to fill Ll_pp/Rr_pp matrices? */
  
  /* determine which matrices we need to fill in, based on <preset_mode> */
  if (preset_mode != TRMODE_J && preset_mode != TRMODE_L && preset_mode != TRMODE_R && preset_mode != TRMODE_T) ESL_FAIL(eslEINVAL, errbuf, "cm_TrEmitterPosterior(): preset_mode is not J, L, R, or T");
  if((status = cm_TrFillFromMode(preset_mode, &fill_L, &fill_R, NULL)) != eslOK) ESL_FAIL(status, errbuf, "cm_TrCheckFromPosterior, bogus mode: %d", preset_mode);
     
  /* grow the emit matrices based on the current sequence */
  if((status = cm_tr_emit_mx_GrowTo(cm, emit_mx, errbuf, L, size_limit)) != eslOK) return status;

  /* initialize all cells of the emit matrices to IMPOSSIBLE */
  esl_vec_FSet(emit_mx->Jl_pp_mem, emit_mx->l_ncells_valid, IMPOSSIBLE);
  if(fill_L) esl_vec_FSet(emit_mx->Ll_pp_mem, emit_mx->l_ncells_valid, IMPOSSIBLE);
  esl_vec_FSet(emit_mx->Jr_pp_mem, emit_mx->r_ncells_valid, IMPOSSIBLE);
  if(fill_R) esl_vec_FSet(emit_mx->Rr_pp_mem, emit_mx->r_ncells_valid, IMPOSSIBLE);

  /* Step 1. Fill *l_pp[v][i] and *r_pp[v][i] with the posterior
   *         probability that state v emitted residue i either
   *         leftwise (*l_pp) or rightwise (*r_pp).
   */
  for(v = 0; v < cm->M; v++) { 
    sd  = StateDelta(cm->sttype[v]);
    sdl = StateLeftDelta(cm->sttype[v]);
    sdr = StateRightDelta(cm->sttype[v]);
    if(cm->sttype[v] == MP_st || cm->sttype[v] == ML_st || cm->sttype[v] == IL_st) {
      for(j = 1; j <= L; j++) { 
	i = j-sd+1;
	for(d = sd; d <= j; d++, i--) { 
	  emit_mx->Jl_pp[v][i] = FLogsum(emit_mx->Jl_pp[v][i], post->Jdp[v][j][d]);
	}
	if(fill_L) { 
	  i = j-sdl+1; /* careful, use sdl, not sd */
	  for(d = sdl; d <= j; d++, i--) { 
	    emit_mx->Ll_pp[v][i] = FLogsum(emit_mx->Ll_pp[v][i], post->Ldp[v][j][d]);
	  }
	}
      }
    }
    if(cm->sttype[v] == MP_st || cm->sttype[v] == MR_st || cm->sttype[v] == IR_st) {
      for(j = 1; j <= L; j++) { 
	for(d = sd; d <= j; d++) { 
	  emit_mx->Jr_pp[v][j] = FLogsum(emit_mx->Jr_pp[v][j], post->Jdp[v][j][d]);
	}
	if(fill_R) { 
	  for(d = sdr; d <= j; d++) { /* careful, use sdr, not sd */
	    emit_mx->Rr_pp[v][j] = FLogsum(emit_mx->Rr_pp[v][j], post->Rdp[v][j][d]);
	  }
	}
      }
    }
  }
  /* factor in contribution of local ends, the EL state may have emitted this residue. */
  if (cm->flags & CMH_LOCAL_END) {
    for (j = 1; j <= L; j++) { 
      i = j;
      for (d = 1; d <= j; d++, i--) { /* note: d >= 1, b/c EL emits 1 residue */
	emit_mx->Jl_pp[cm->M][i] = FLogsum(emit_mx->Jl_pp[cm->M][i], post->Jdp[cm->M][j][d]);
      }
    }
    if(fill_L) { 
      for (j = 1; j <= L; j++) { 
	i = j;
	for (d = 1; d <= j; d++, i--) { /* note: d >= 1, b/c EL emits 1 residue */
	  emit_mx->Ll_pp[cm->M][i] = FLogsum(emit_mx->Ll_pp[cm->M][i], post->Ldp[cm->M][j][d]);
	}
      }
    }
    if(fill_R) { 
      for (j = 1; j <= L; j++) { 
	i = j;
	for (d = 1; d <= j; d++, i--) { /* note: d >= 1, b/c EL emits 1 residue */
	  emit_mx->Rr_pp[cm->M][i] = FLogsum(emit_mx->Rr_pp[cm->M][i], post->Rdp[cm->M][j][d]);
	}
      }
    }
  }
#if eslDEBUGLEVEL >= 2
  /* Uncomment to dump matrix to file. Careful...this could be very large. */
  /* FILE *fp1; fp1 = fopen("tmp.tru_unnorm_emitmx",  "w"); cm_tr_emit_mx_Dump(fp1, cm, emit_mx, preset_mode, TRUE); fclose(fp1); */
#endif

  /* Step 2. Normalize *l_pp and *r_pp so that probability that
   *         each residue was emitted by any state is exactly
   *         1.0.
   */
  esl_vec_FSet(emit_mx->sum, (L+1), IMPOSSIBLE);
  for(v = 0; v <= cm->M; v++) { 
    if(emit_mx->Jl_pp[v] != NULL) {
      for(i = 1; i <= L; i++) { 
	emit_mx->sum[i] = FLogsum(emit_mx->sum[i], emit_mx->Jl_pp[v][i]);
      }
    }
    if(emit_mx->Ll_pp[v] != NULL && fill_L) { 
      for(i = 1; i <= L; i++) { 
	emit_mx->sum[i] = FLogsum(emit_mx->sum[i], emit_mx->Ll_pp[v][i]);
      }
    }
    if(emit_mx->Jr_pp[v] != NULL) {
      for(j = 1; j <= L; j++) { 
	emit_mx->sum[j] = FLogsum(emit_mx->sum[j], emit_mx->Jr_pp[v][j]);
      }
    }
    if(emit_mx->Rr_pp[v] != NULL && fill_R) { 
      for(j = 1; j <= L; j++) { 
	emit_mx->sum[j] = FLogsum(emit_mx->sum[j], emit_mx->Rr_pp[v][j]);
      }
    }
  }
  /* perform the check, if nec */
  if(do_check) { 
    for(i = 1; i <= L; i++) { 
      if((sreEXP2(emit_mx->sum[i]) < 0.98) || (sreEXP2(emit_mx->sum[i]) > 1.02)) { 
	ESL_FAIL(eslFAIL, errbuf, "residue %d has summed prob of %5.4f (2^%5.4f).\nMay not be a DP coding bug, see 'Note:' on precision in cm_TrEmitterPosterior", i, (sreEXP2(emit_mx->sum[i])), emit_mx->sum[i]);
      }
      /*printf("i: %d | total: %10.4f\n", i, (sreEXP2(emit_mx->sum[i])));*/
    }
    ESL_DPRINTF1(("#DEBUG: cm_TrEmitterPosterior() check passed, all residues have summed probability of emission of between 0.98 and 1.02.\n"));
  }  

  /* normalize, using the sum vector */
  for(v = 0; v <= cm->M; v++) { 
    if(emit_mx->Jl_pp[v] != NULL) {
      for(i = 1; i <= L; i++) emit_mx->Jl_pp[v][i] -= emit_mx->sum[i];
    }
    if(emit_mx->Ll_pp[v] != NULL && fill_L) { 
      for(i = 1; i <= L; i++) emit_mx->Ll_pp[v][i] -= emit_mx->sum[i];
    }
    if(emit_mx->Jr_pp[v] != NULL) {
      for(j = 1; j <= L; j++) emit_mx->Jr_pp[v][j] -= emit_mx->sum[j];
    }
    if(emit_mx->Rr_pp[v] != NULL && fill_R) { 
      for(j = 1; j <= L; j++) emit_mx->Rr_pp[v][j] -= emit_mx->sum[j];
    }
  }

  /* Step 3. Combine *l_pp values for MATP_MP (v) and MATP_ML (y=v+1)
   *         states in the same node so they give the value defined
   *         above (i.e. *l_pp[v] == *l_pp[y] = the PP that either v or
   *         y emitted residue i) instead of *l_pp[v] = PP that v
   *         emitted i, and *l_pp[y] = PP that y emitted i.  And
   *         combine *r_pp values for MATP_MP (v) and MATP_MR (y=v+2)
   *         states in an analogous way.
   */
  for(v = 0; v <= cm->M; v++) { 
    if(cm->sttype[v] == MP_st) { 
      for(i = 1; i <= L; i++) { 
	emit_mx->Jl_pp[v][i]   = FLogsum(emit_mx->Jl_pp[v][i], emit_mx->Jl_pp[v+1][i]); 
	emit_mx->Jl_pp[v+1][i] = emit_mx->Jl_pp[v][i];
      }
      if(fill_L) { 
	for(i = 1; i <= L; i++) { 
	  emit_mx->Ll_pp[v][i]   = FLogsum(emit_mx->Ll_pp[v][i], emit_mx->Ll_pp[v+1][i]); 
	  emit_mx->Ll_pp[v+1][i] = emit_mx->Ll_pp[v][i];
	}
      }
      for(j = 1; j <= L; j++) { 
	emit_mx->Jr_pp[v][j]   = FLogsum(emit_mx->Jr_pp[v][j], emit_mx->Jr_pp[v+2][j]); 
	emit_mx->Jr_pp[v+2][j] = emit_mx->Jr_pp[v][j];
      }
      if(fill_R){ 
	for(j = 1; j <= L; j++) { 
	  emit_mx->Rr_pp[v][j]   = FLogsum(emit_mx->Rr_pp[v][j], emit_mx->Rr_pp[v+2][j]); 
	  emit_mx->Rr_pp[v+2][j] = emit_mx->Rr_pp[v][j];
	}
      }
    }
  }
#if eslDEBUGLEVEL >= 2
  /* Uncomment to dump matrix to file. Careful...this could be very large. */
  /* FILE *fp2; fp2 = fopen("tmp.tru_emitmx",  "w"); cm_tr_emit_mx_Dump(fp2, cm, emit_mx, preset_mode, TRUE); fclose(fp2); */
#endif

  return eslOK;
}


/* Function: cm_TrEmitterPosteriorHB()
 * Date:     EPN, Tue Oct 11 09:36:55 2011
 *
 * Purpose: Same as cm_TrEmitterPosterior() except HMM banded matrices
 *          are used. The main difference is that we have to be careful
 *          to stay within the bands because matrix cells outside 
 *          the bands do not exist (are not allocated). This requires
 *          keeping careful track of our offsets between the sequence
 *          position index and the corresponding indices in the matrix.
 *
 * Args:     cm          - the model
 *           errbuf      - for error messages
 *           L           - length of the sequence
 *           size_limit  - max number of Mb for DP matrix, if matrix is bigger return eslERANGE 
 *           post        - pre-filled posterior cube
 *           emit_mx     - pre-allocated emit matrix, grown and filled-in here
 *           preset_mode - known optimal mode of the alignment 
 *           do_check    - if TRUE, return eslEFAIL if summed prob of any residue 
 *                         (before normalization) is < 0.98 or > 1.02.
 * 
 * Returns:  <eslOK>     on success.
 * Throws:   <eslERANGE> if required DP matrix size exceeds <size_limit>
 *           <eslFAIL>   if (do_check) and any residue check fails
 *           <eslEMEM>   if we run out of memory. 
 *           If !eslOK the *l_pp and *r_pp values are invalid.
 */
int 
cm_TrEmitterPosteriorHB(CM_t *cm, char *errbuf, int L, float size_limit, char preset_mode, int do_check, CM_TR_HB_MX *post, CM_TR_HB_EMIT_MX *emit_mx)
{
  int    status;
  int     *eldmax = NULL;   /* [0..L] sparse-EL upper d bound per EL row, see tr_hb_el_compute_dmax() */
  int    v, j, d; /* state, position, subseq length */
  int    i;       /* sequence position */
  int    fill_L, fill_R; /* do we need to fill Ll_pp/Rr_pp matrices? */
  int    jp_v;    /* j-jmin[v] for current j, and current v */
  int    jp_v2;   /* another offset j in banded matrix */
  int    ip_v;    /* i-imin[v] for current i, and current v */
  int    ip_v2;   /* another offset i in banded matrix */
  int    dp_v;    /* d-hd_min(cp9b, v, jp_v) for current j, current v, current d*/
  int    in, ix;  /* temp min/max i */
  int    jn, jx;  /* temp min/max j */
  
  /* ptrs to band info, for convenience */
  int     *imin  = cm->cp9b->imin;  
  int     *imax  = cm->cp9b->imax;
  int     *jmin  = cm->cp9b->jmin;  
  int     *jmax  = cm->cp9b->jmax;
  CP9Bands_t *cp9b = cm->cp9b;  /* brief 26_0430-157: needed by hd_min()/hd_max() */
  int    **hdmin = cm->cp9b->hdmin;
  int    **hdmax = cm->cp9b->hdmax;

  /* determine which matrices we need to fill in, based on <preset_mode> */
  if (preset_mode != TRMODE_J && preset_mode != TRMODE_L && preset_mode != TRMODE_R && preset_mode != TRMODE_T) ESL_FAIL(eslEINVAL, errbuf, "cm_TrEmitterPosteriorHB(): preset_mode is not J, L, R, or T");
  if((status = cm_TrFillFromMode(preset_mode, &fill_L, &fill_R, NULL)) != eslOK) ESL_FAIL(status, errbuf, "cm_TrCheckFromPosterior, bogus mode: %d", preset_mode);

  /* grow the emit matrices based on the current sequence */
  if((status = cm_tr_hb_emit_mx_GrowTo(cm, emit_mx, errbuf, cm->cp9b, L, size_limit)) != eslOK) return status;

  /* initialize all cells of the emit matrices to IMPOSSIBLE */
  esl_vec_FSet(emit_mx->Jl_pp_mem, emit_mx->l_ncells_valid, IMPOSSIBLE);
  if(fill_L) esl_vec_FSet(emit_mx->Ll_pp_mem, emit_mx->l_ncells_valid, IMPOSSIBLE);
  esl_vec_FSet(emit_mx->Jr_pp_mem, emit_mx->r_ncells_valid, IMPOSSIBLE);
  if(fill_R) esl_vec_FSet(emit_mx->Rr_pp_mem, emit_mx->r_ncells_valid, IMPOSSIBLE);

  /* Step 1. Fill *l_pp[v][i] and *r_pp[v][i] with the posterior
   *         probability that state v emitted residue i either
   *         leftwise (*l_pp) or rightwise (*r_pp).
   */
  for(v = 0; v < cm->M; v++) { 
    if(cm->sttype[v] == MP_st || cm->sttype[v] == ML_st || cm->sttype[v] == IL_st) {
      if(cm->cp9b->Jvalid[v]) { 
	for(j = jmin[v]; j <= jmax[v]; j++) { 
	  jp_v = j - jmin[v];
	  for(d = hd_min(cp9b, v, jp_v); d <= hd_max(cp9b, v, jp_v); d++) { 
	    dp_v = d-hd_min(cp9b, v, jp_v);
	    i    = j-d+1;
	    assert(i >= imin[v] && i <= imax[v]);
	    ip_v = i - imin[v];
	    emit_mx->Jl_pp[v][ip_v] = FLogsum(emit_mx->Jl_pp[v][ip_v], post->Jdp[v][jp_v][dp_v]);
	  }
	}
      }
      if(cm->cp9b->Lvalid[v] && fill_L) { 
	for(j = jmin[v]; j <= jmax[v]; j++) { 
	  jp_v = j - jmin[v];
	  for(d = hd_min(cp9b, v, jp_v); d <= hd_max(cp9b, v, jp_v); d++) { 
	    dp_v = d-hd_min(cp9b, v, jp_v);
	    i    = j-d+1;
	    assert(i >= imin[v] && i <= imax[v]);
	    ip_v = i - imin[v];
	    emit_mx->Ll_pp[v][ip_v] = FLogsum(emit_mx->Ll_pp[v][ip_v], post->Ldp[v][jp_v][dp_v]);
	  }
	}
      }
    }
    if(cm->sttype[v] == MP_st || cm->sttype[v] == MR_st || cm->sttype[v] == IR_st) {
      if(cm->cp9b->Jvalid[v]) {
	for(j = jmin[v]; j <= jmax[v]; j++) {
	  jp_v = j - jmin[v];
	  for(d = hd_min(cp9b, v, jp_v); d <= hd_max(cp9b, v, jp_v); d++) {
	    dp_v = d-hd_min(cp9b, v, jp_v);
	    emit_mx->Jr_pp[v][jp_v] = FLogsum(emit_mx->Jr_pp[v][jp_v], post->Jdp[v][jp_v][dp_v]);
	  }
	}
      }
      if(cm->cp9b->Rvalid[v] && fill_R) {
	for(j = jmin[v]; j <= jmax[v]; j++) {
	  jp_v = j - jmin[v];
	  for(d = hd_min(cp9b, v, jp_v); d <= hd_max(cp9b, v, jp_v); d++) {
	    dp_v = d-hd_min(cp9b, v, jp_v);
	    emit_mx->Rr_pp[v][jp_v] = FLogsum(emit_mx->Rr_pp[v][jp_v], post->Rdp[v][jp_v][dp_v]);
	  }
	}
      }
    }
  }
  /* factor in contribution of local ends, the EL state may have emitted this residue. */
  /* Remember, the EL deck is non-banded.
   * Sparse EL: in each mode post->Xdp[cm->M][j][d] is exactly IMPOSSIBLE for
   * d > eldmax[j] (see tr_hb_el_compute_dmax() and cm_TrPosteriorHB()), and
   * folding IMPOSSIBLE into the l_pp/r_pp row is a no-op, so only the
   * d <= eldmax[j] cells are folded.
   */
  if (cm->flags & CMH_LOCAL_END) {
    ESL_ALLOC(eldmax, sizeof(int) * (L+1));
    if(cm->cp9b->Jvalid[cm->M]) {
      tr_hb_el_compute_dmax(cm, cm->cp9b, L, TRMODE_J, eldmax);
      for (j = 1; j <= L; j++) {
	i = j;
	for (d = 1; d <= eldmax[j]; d++, i--) { /* note: d >= 1, b/c EL emits 1 residue */
	  emit_mx->Jl_pp[cm->M][i] = FLogsum(emit_mx->Jl_pp[cm->M][i], post->Jdp[cm->M][j][d]);
	}
      }
    }
    if(fill_L && cm->cp9b->Lvalid[cm->M]) {
      tr_hb_el_compute_dmax(cm, cm->cp9b, L, TRMODE_L, eldmax);
      for (j = 1; j <= L; j++) {
	i = j;
	for (d = 1; d <= eldmax[j]; d++, i--) { /* note: d >= 1, b/c EL emits 1 residue */
	  emit_mx->Ll_pp[cm->M][i] = FLogsum(emit_mx->Ll_pp[cm->M][i], post->Ldp[cm->M][j][d]);
	}
      }
    }
    if(fill_R && cm->cp9b->Rvalid[cm->M]) {
      tr_hb_el_compute_dmax(cm, cm->cp9b, L, TRMODE_R, eldmax);
      for (j = 1; j <= L; j++) {
	i = j;
	for (d = 1; d <= eldmax[j]; d++, i--) { /* note: d >= 1, b/c EL emits 1 residue */
	  emit_mx->Rr_pp[cm->M][i] = FLogsum(emit_mx->Rr_pp[cm->M][i], post->Rdp[cm->M][j][d]);
	}
      }
    }
    free(eldmax);
    eldmax = NULL;
  }
#if eslDEBUGLEVEL >= 2
  /* Uncomment to dump matrix to file. Careful...this could be very large. */
  /* FILE *fp1; fp1 = fopen("tmp.tru_unnorm_hbemitmx",  "w"); cm_tr_hb_emit_mx_Dump(fp1, cm, emit_mx, preset_mode, TRUE); fclose(fp1); */
#endif

  /* Step 2. Normalize *l_pp and *r_pp so that probability that
   *         each residue was emitted by any state is exactly
   *         1.0.
   */
  esl_vec_FSet(emit_mx->sum, (L+1), IMPOSSIBLE);
  for(v = 0; v < cm->M; v++) { /* we'll handle EL special */
    if(emit_mx->Jl_pp[v] != NULL && cm->cp9b->Jvalid[v]) {
      in = ESL_MAX(imin[v], 1);
      ix = ESL_MIN(imax[v], L);
      for(i = in; i <= ix; i++) { 
	ip_v = i - imin[v];
	emit_mx->sum[i] = FLogsum(emit_mx->sum[i], emit_mx->Jl_pp[v][ip_v]);
      }
    }
    if(emit_mx->Ll_pp[v] != NULL && cm->cp9b->Lvalid[v] && fill_L) { 
      in = ESL_MAX(imin[v], 1);
      ix = ESL_MIN(imax[v], L);
      for(i = in; i <= ix; i++) { 
	ip_v = i - imin[v];
	emit_mx->sum[i] = FLogsum(emit_mx->sum[i], emit_mx->Ll_pp[v][ip_v]);
      }
    }
    if(emit_mx->Jr_pp[v] != NULL && cm->cp9b->Jvalid[v]) {
      jn = ESL_MAX(jmin[v], 1);
      jx = ESL_MIN(jmax[v], L);
      for(j = jn; j <= jx; j++) { 
	jp_v = j - jmin[v];
	emit_mx->sum[j] = FLogsum(emit_mx->sum[j], emit_mx->Jr_pp[v][jp_v]);
      }
    }
    if(emit_mx->Rr_pp[v] != NULL && cm->cp9b->Rvalid[v] && fill_R) { 
      jn = ESL_MAX(jmin[v], 1);
      jx = ESL_MIN(jmax[v], L);
      for(j = jn; j <= jx; j++) { 
	jp_v = j - jmin[v];
	emit_mx->sum[j] = FLogsum(emit_mx->sum[j], emit_mx->Rr_pp[v][jp_v]);
      }
    }
  }
  /* Handle EL deck, remember it is non-banded, and only valid for Jl_pp, Ll_pp and Rr_pp */
  if(emit_mx->Jl_pp[cm->M] != NULL && cm->cp9b->Jvalid[cm->M]) { 
    for(i = 1; i <= L; i++) { 
      emit_mx->sum[i] = FLogsum(emit_mx->sum[i], emit_mx->Jl_pp[cm->M][i]);
    }
  }
  if(emit_mx->Ll_pp[cm->M] != NULL && cm->cp9b->Lvalid[cm->M] && fill_L) { 
    for(i = 1; i <= L; i++) { 
      emit_mx->sum[i] = FLogsum(emit_mx->sum[i], emit_mx->Ll_pp[cm->M][i]);
    }
  }
  if(emit_mx->Rr_pp[cm->M] != NULL && cm->cp9b->Rvalid[cm->M] && fill_R) { 
    for(i = 1; i <= L; i++) { 
      emit_mx->sum[i] = FLogsum(emit_mx->sum[i], emit_mx->Rr_pp[cm->M][i]);
    }
  }

  /* perform the check, if nec */
  if(do_check) { 
    for(i = 1; i <= L; i++) { 
      if((sreEXP2(emit_mx->sum[i]) < 0.98) || (sreEXP2(emit_mx->sum[i]) > 1.02)) { 
	ESL_FAIL(eslFAIL, errbuf, "residue %d has summed prob of %5.4f (2^%5.4f).\nMay not be a DP coding bug, see 'Note:' on precision in cm_TrEmitterPosterior().\n", i, (sreEXP2(emit_mx->sum[i])), emit_mx->sum[i]);
      }
      /*printf("i: %d | total: %10.4f\n", i, (sreEXP2(emit_mx->sum[i])));*/
    }
    ESL_DPRINTF1(("#DEBUG: cm_TrEmitterPosteriorHB() check passed, all residues have summed probability of emission of between 0.98 and 1.02.\n"));
  }  

  /* normalize, using the sum vector */
  for(v = 0; v < cm->M; v++) { 
    if(emit_mx->Jl_pp[v] != NULL && cm->cp9b->Jvalid[v]) {
      in = ESL_MAX(imin[v], 1);
      ix = ESL_MIN(imax[v], L);
      for(i = in; i <= ix; i++) { 
	ip_v = i - imin[v];
	emit_mx->Jl_pp[v][ip_v] -= emit_mx->sum[i];
      }
    }
    if(emit_mx->Ll_pp[v] != NULL && cm->cp9b->Lvalid[v] && fill_L) { 
      in = ESL_MAX(imin[v], 1);
      ix = ESL_MIN(imax[v], L);
      for(i = in; i <= ix; i++) { 
	ip_v = i - imin[v];
	emit_mx->Ll_pp[v][ip_v] -= emit_mx->sum[i];
      }
    }
    if(emit_mx->Jr_pp[v] != NULL && cm->cp9b->Jvalid[v]) {
      jn = ESL_MAX(jmin[v], 1);
      jx = ESL_MIN(jmax[v], L);
      for(j = jn; j <= jx; j++) { 
	jp_v = j - jmin[v];
	emit_mx->Jr_pp[v][jp_v] -= emit_mx->sum[j];
      }
    }
    if(emit_mx->Rr_pp[v] != NULL && cm->cp9b->Rvalid[v] && fill_R) { 
      jn = ESL_MAX(jmin[v], 1);
      jx = ESL_MIN(jmax[v], L);
      for(j = jn; j <= jx; j++) { 
	jp_v = j - jmin[v];
	emit_mx->Rr_pp[v][jp_v] -= emit_mx->sum[j];
      }
    }
  }
  /* Handle EL deck, remember it is non-banded */
  if(emit_mx->Jl_pp[cm->M] != NULL && cm->cp9b->Jvalid[cm->M]) { 
    for(i = 1; i <= L; i++) { 
      emit_mx->Jl_pp[cm->M][i] -= emit_mx->sum[i];
    }
  }
  if(emit_mx->Ll_pp[cm->M] != NULL && cm->cp9b->Lvalid[cm->M] && fill_L) { 
    for(i = 1; i <= L; i++) { 
      emit_mx->Ll_pp[cm->M][i] -= emit_mx->sum[i];
    }
  }
  if(emit_mx->Rr_pp[cm->M] != NULL && cm->cp9b->Rvalid[cm->M] && fill_R) { 
    for(i = 1; i <= L; i++) { 
      emit_mx->Rr_pp[cm->M][i] -= emit_mx->sum[i];
    }
  }
  /* Step 3. Combine *l_pp values for MATP_MP (v) and MATP_ML (y=v+1)
   *         states in the same node so they give the value defined
   *         above (i.e. *l_pp[v] == *l_pp[y] = the PP that either v or
   *         y emitted residue i) instead of *l_pp[v] = PP that v
   *         emitted i, and *l_pp[y] = PP that y emitted i.  And
   *         combine *r_pp values for MATP_MP (v) and MATP_MR (y=v+2)
   *         states in an analogous way.
   */
  for(v = 0; v <= cm->M; v++) { 
    if(cm->sttype[v] == MP_st) { 
      /* we only change {J,L}l_pp[v][i] and {J,L}l_pp[v+1][i] if i is within both
       * state v and v+1's i band.
       */
      if(cm->cp9b->Jvalid[v]) { 
	if(imax[v] >= 1 && imax[v+1] >= 1) { 
	  in = ESL_MAX(imin[v], imin[v+1]); 
	  ix = ESL_MIN(imax[v], imax[v+1]);
	  for(i = in; i <= ix; i++) { 
	    ip_v  = i - imin[v];
	    ip_v2 = i - imin[v+1];
	    emit_mx->Jl_pp[v][ip_v]    = FLogsum(emit_mx->Jl_pp[v][ip_v], emit_mx->Jl_pp[v+1][ip_v2]); 
	    emit_mx->Jl_pp[v+1][ip_v2] = emit_mx->Jl_pp[v][ip_v];
	  }
	}
      }
      if(cm->cp9b->Lvalid[v] && fill_L) { 
	if(imax[v] >= 1 && imax[v+1] >= 1) { 
	  in = ESL_MAX(imin[v], imin[v+1]); 
	  ix = ESL_MIN(imax[v], imax[v+1]);
	  for(i = in; i <= ix; i++) { 
	    ip_v  = i - imin[v];
	    ip_v2 = i - imin[v+1];
	    emit_mx->Ll_pp[v][ip_v]    = FLogsum(emit_mx->Ll_pp[v][ip_v], emit_mx->Ll_pp[v+1][ip_v2]); 
	    emit_mx->Ll_pp[v+1][ip_v2] = emit_mx->Ll_pp[v][ip_v];
	  }
	}
      }
      /* we only change {J,R}r_pp[v][j] and {J,R}r_pp[v+2][j] if j is within both
       * state v and v+2's j band.
       */
      if(cm->cp9b->Jvalid[v]) { 
	if(jmax[v] >= 1 && jmax[v+2] >= 1) { 
	  jn = ESL_MAX(jmin[v], jmin[v+2]); 
	  jx = ESL_MIN(jmax[v], jmax[v+2]);
	  for(j = jn; j <= jx; j++) { 
	    jp_v  = j - jmin[v];
	    jp_v2 = j - jmin[v+2];
	    emit_mx->Jr_pp[v][jp_v]    = FLogsum(emit_mx->Jr_pp[v][jp_v], emit_mx->Jr_pp[v+2][jp_v2]); 
	    emit_mx->Jr_pp[v+2][jp_v2] = emit_mx->Jr_pp[v][jp_v];
	  }
	}
      }
      if(cm->cp9b->Rvalid[v] && fill_R) { 
	if(jmax[v] >= 1 && jmax[v+2] >= 1) { 
	  jn = ESL_MAX(jmin[v], jmin[v+2]); 
	  jx = ESL_MIN(jmax[v], jmax[v+2]);
	  for(j = jn; j <= jx; j++) { 
	    jp_v  = j - jmin[v];
	    jp_v2 = j - jmin[v+2];
	    emit_mx->Rr_pp[v][jp_v]    = FLogsum(emit_mx->Rr_pp[v][jp_v], emit_mx->Rr_pp[v+2][jp_v2]); 
	    emit_mx->Rr_pp[v+2][jp_v2] = emit_mx->Rr_pp[v][jp_v];
	  }
	}
      }
    }
  }
#if eslDEBUGLEVEL >= 2
  /* Uncomment to dump matrix to file. Careful...this could be very large. */
  /* FILE *fp2; fp2 = fopen("tmp.tru_hbemitmx",  "w"); cm_tr_hb_emit_mx_Dump(fp2, cm, emit_mx, preset_mode, TRUE); fclose(fp2); */
#endif

  return eslOK;

 ERROR:
  ESL_FAIL(status, errbuf, "Memory allocation error.\n");
}

/* Function: cm_TrPostCode()
 * Date:     EPN, Fri Oct  7 14:30:32 2011
 *
 * Purpose: Given a parse tree and a filled emit matrix calculate two
 *           strings that represents the confidence values on each
 *           aligned residue in the sequence.
 *           
 *           The emit_mx values are:
 *           {J,L}l_pp[v][i]: log of the posterior probability that state v emitted
 *                            residue i leftwise either at (if a match state) or
 *                            *after* (if an insert state) the left consensus
 *                            position modeled by state v's node in Joint marginal
 *                            mode (for Jl_pp) or Left marginal mode (for Ll_pp).
 *
 *           {J,R}r_pp[v][i]: log of the posterior probability that state v emitted
 *                            residue i rightwise either at (if a match state) or
 *                            *before* (if an insert state) the right consensus
 *                            position modeled by state v's node in Joint marginal
 *                            mode (for Jr_pp) or Right marginal mode (for Rr_pp).
 *
 *           {J,L}l_pp[v] is NULL for states that do not emit leftwise  (B,S,D,E,IR,MR)
 *           {J,R}r_pp[v] is NULL for states that do not emit rightwise (B,S,D,E,IL,ML)
 *
 *           The PP string is 0..L-1  (L = len of target seq),
 *           so its in the coordinate system of the sequence string;
 *           off by one from dsq.
 *           
 *           Values are 0,1,2,3,4,5,6,7,8,9,*:
 *           '0' = [0.00-0.05)
 *           '1' = [0.05-0.15)
 *           '2' = [0.15-0.25)
 *           '3' = [0.25-0.35)
 *           '4' = [0.35-0.45)
 *           '5' = [0.45-0.55)
 *           '6' = [0.55-0.65)
 *           '7' = [0.65-0.75)
 *           '8' = [0.75-0.85)
 *           '9' = [0.85-0.95)
 *           '*' = [0.95-1.00)
 *
 *           cm_TrPostCodeHB() is nearly the same function with the
 *           difference that HMM bands were used for the alignment,
 *           so we have to deal with offset issues.
 *
 *           Renamed from CMPostCode() [EPN, Wed Sep 14 06:20:35 2011].
 *
 * Args:     cm         - the model 
 *           errbuf     - char buffer for reporting errors
 *           dsq        - the digitized sequence [1..L]   
 *           L          - length of the dsq to align
 *           emit_mx    - the pre-filled emit matrix
 *           tr         - the parstree with the emissions we're setting PPs for
 *           ret_ppstr  - RETURN: a string of the PP code values (0..L-1) 
 *           ret_avgp   - RETURN: the average PP of all aligned residues
 *
 * Returns:  <eslOK>     on success.
 * Throws:   <eslEINVAL> if a posterior probability is > 1.01 or less than -0.01. 
 *                       or if we get a marginal mode in the parsetree that doesn't
 *                       make sense.
 */
int
cm_TrPostCode(CM_t *cm, char *errbuf, int L, CM_TR_EMIT_MX *emit_mx, Parsetree_t *tr, char **ret_ppstr, float *ret_avgp)
{
  int   status;
  int   x, v, i, j, r; /* counters */
  char *ppstr;       /* the PP string, created here */
  float p;           /* a probability */
  float sum_logp;    /* log of summed probability of all residues emitted thus far */
  float cur_log_pp;  /* current log probability of emitting a residue */
  char  mode;        /* marginal mode: TRMODE_J, TRMODE_L or TRMODE_R */
  int   have_el;     /* TRUE if CM has local ends, otherwise FALSE */

  have_el = (cm->flags & CMH_LOCAL_END) ? TRUE : FALSE;

  ESL_ALLOC(ppstr, (L+1) * sizeof(char)); 
  sum_logp = IMPOSSIBLE;

  /* go through each node of the parsetree and determine post code for emissions */
  for (x = 0; x < tr->n; x++) { 
    v    = tr->state[x];
    i    = tr->emitl[x];
    j    = tr->emitr[x];
    mode = tr->mode[x];

    /* Only P, L, R, and EL states have emissions. */
    if(cm->sttype[v] == EL_st) { /* EL state, we have to handle this guy special */
      if(mode == TRMODE_J || mode == TRMODE_L || mode == TRMODE_R) {
	for(r = i; r <= j; r++) { /* we have to annotate from residues i..j */
	  if(! have_el) ESL_FAIL(eslEINVAL, errbuf, "cm_TrPostCode() using EL state to emit residue %d, but ELs are turned off!\n", r);
	  switch (mode) { 
	  case TRMODE_J: cur_log_pp = emit_mx->Jl_pp[v][r]; break;
	  case TRMODE_L: cur_log_pp = emit_mx->Ll_pp[v][r]; break;
	  case TRMODE_R: cur_log_pp = emit_mx->Rr_pp[v][r]; break;
	  }
	  ppstr[r-1] = Fscore2postcode(cur_log_pp);
	  sum_logp   = FLogsum(sum_logp, cur_log_pp);
	  /* make sure we've got a valid probability */
	  p = FScore2Prob(cur_log_pp, 1.);
	  if(p >  1.01) ESL_FAIL(eslEINVAL, errbuf, "cm_TrPostCode(): probability for EL state v: %d residue r: %d > 1.00 (%.2f)", v, r, p);
	  if(p < -0.01) ESL_FAIL(eslEINVAL, errbuf, "cm_TrPostCode(): probability for EL state v: %d residue r: %d < 0.00 (%.2f)", v, r, p);
	}
      }
      else ESL_FAIL(eslEINVAL, errbuf, "cm_TrPostCode(): invalid mode for EL state in the parsetree: %d\n", mode);
    }
    if(cm->sttype[v] == MP_st || cm->sttype[v] == ML_st || cm->sttype[v] == IL_st) { 
      if(mode == TRMODE_J || mode == TRMODE_L) {  
	cur_log_pp = (mode == TRMODE_J) ? emit_mx->Jl_pp[v][i] : emit_mx->Ll_pp[v][i];
	ppstr[i-1] = Fscore2postcode(cur_log_pp);
	sum_logp   = FLogsum(sum_logp, cur_log_pp);
	/* make sure we've got a valid probability */
	p = FScore2Prob(cur_log_pp, 1.);
	if(p >  1.01) ESL_FAIL(eslEINVAL, errbuf, "cm_TrPostCode(): probability for left state v: %d residue i: %d > 1.00 (%.2f)", v, i, p);
	if(p < -0.01) ESL_FAIL(eslEINVAL, errbuf, "cm_TrPostCode(): probability for left state v: %d residue i: %d < 0.00 (%.2f)", v, i, p);
      }
      else if(mode != TRMODE_R) ESL_FAIL(eslEINVAL, errbuf, "cm_TrPostCode(): non-sensical mode for MP, ML, IL state: %d", mode);
    }
    if(cm->sttype[v] == MP_st || cm->sttype[v] == MR_st || cm->sttype[v] == IR_st) { 
      if(mode == TRMODE_J || mode == TRMODE_R) {  
	cur_log_pp = (mode == TRMODE_J) ? emit_mx->Jr_pp[v][j] : emit_mx->Rr_pp[v][j];
	ppstr[j-1] = Fscore2postcode(cur_log_pp);
	sum_logp   = FLogsum(sum_logp, cur_log_pp);
	/* make sure we've got a valid probability */
	p = FScore2Prob(cur_log_pp, 1.);
	if(p >  1.01) ESL_FAIL(eslEINVAL, errbuf, "cm_TrPostCode(): probability for right state v: %d residue i: %d > 1.00 (%.2f)", v, j, p);
	if(p < -0.01) ESL_FAIL(eslEINVAL, errbuf, "cm_TrPostCode(): probability for right state v: %d residue i: %d < 0.00 (%.2f)", v, j, p);
      }
      else if(mode != TRMODE_L) ESL_FAIL(eslEINVAL, errbuf, "cm_TrPostCode(): non-sensical mode for MP, MR, IR state: %d", mode);
    }
  }
  ppstr[L] = '\0';

  if(ret_ppstr != NULL) *ret_ppstr = ppstr; else free(ppstr);
  if(ret_avgp  != NULL) *ret_avgp  = sreEXP2(sum_logp) / (float) L;
  return eslOK;
  
 ERROR:
  ESL_FAIL(eslEMEM, errbuf, "cm_TrPostcode(): Memory allocation error.");
  return status; /* never reached */
}

/* Function: cm_TrPostCodeHB()
 * Date:     EPN, Tue Oct 11 09:58:47 2011
 *
 * Purpose: Same as cm_TrPostCode() except HMM banded matrices are
 *          used. The main difference is that we have to be careful to
 *          stay within the bands because matrix cells outside the
 *          bands do not exist (are not allocated). This requires
 *          keeping careful track of our offsets between the sequence
 *          position index and the corresponding indices in the
 *          matrix.
 *
 * Args:     cm         - the model 
 *           errbuf     - char buffer for reporting errors
 *           dsq        - the digitized sequence [1..L]   
 *           L          - length of the dsq to align
 *           emit_mx    - the pre-filled emit matrix
 *           tr         - the parstree with the emissions we're setting PPs for
 *           ret_ppstr  - RETURN: a string of the PP code values (0..L-1) 
 *           ret_avgp   - RETURN: the average PP of all aligned residues
 *
 * Returns:  <eslOK>     on success.
 * Throws:   <eslEINVAL> if a posterior probability is > 1.01 or less than -0.01. 
 *                       or if we get a marginal mode in the parsetree that doesn't
 *                       make sense.
 */
int
cm_TrPostCodeHB(CM_t *cm, char *errbuf, int L, CM_TR_HB_EMIT_MX *emit_mx, Parsetree_t *tr, char **ret_ppstr, float *ret_avgp)
{
  int   status;
  int   x, v, i, j, r; /* counters */
  char *ppstr;       /* the PP string, created here */
  float p;           /* a probability */
  float sum_logp;    /* log of summed probability of all residues emitted thus far */
  float cur_log_pp;  /* current log probability of emitting a residue */
  char  mode;        /* marginal mode: TRMODE_J, TRMODE_L or TRMODE_R */
  int   have_el;     /* TRUE if CM has local ends, otherwise FALSE */

  /* variables used for HMM bands */
  int ip_v, jp_v; /* i, j offset within bands */
  /* ptrs to cp9b info, for convenience */
  CP9Bands_t *cp9b = cm->cp9b;
  int     *imin  = cp9b->imin;  
  int     *imax  = cp9b->imax;  
  int     *jmin  = cp9b->jmin;  
  int     *jmax  = cp9b->jmax;  

  have_el = (cm->flags & CMH_LOCAL_END) ? TRUE : FALSE;

  ESL_ALLOC(ppstr, (L+1) * sizeof(char)); 
  sum_logp = IMPOSSIBLE;

  /* go through each node of the parsetree and determine post code for emissions */
  for (x = 0; x < tr->n; x++) { 
    v    = tr->state[x];
    i    = tr->emitl[x];
    j    = tr->emitr[x];
    mode = tr->mode[x];

    /* Only P, L, R, and EL states have emissions. */
    if(cm->sttype[v] == EL_st) { /* EL state, we have to handle this guy special */
      /* Note it is possible to use an EL state in an HMM banded
       * truncated optimal accuracy parsetree if d == 0 (no EL
       * emissions) even when local ends are off! (This is also true
       * in non-truncated HMM banded OA, see the note in
       * cm_dpalign.c:cm_alignT_hb() regarding the special case
       * involving allow_S_local_end'.) This means we don't fail
       * if local ends are off and we see EL unless we see that we've
       * emitted >= 1 residues from EL.
       */
      if(mode == TRMODE_J || mode == TRMODE_L || mode == TRMODE_R) {
	for(r = i; r <= j; r++) { /* we have to annotate from residues i..j */
	  if(! have_el) ESL_FAIL(eslEINVAL, errbuf, "cm_TrPostCodeHB() using EL state to emit residue %d, but ELs are turned off!\n", r);
	  /* remember the EL deck is non-banded */
	  switch (mode) { 
	  case TRMODE_J: cur_log_pp = emit_mx->Jl_pp[v][r]; break;
	  case TRMODE_L: cur_log_pp = emit_mx->Ll_pp[v][r]; break;
	  case TRMODE_R: cur_log_pp = emit_mx->Rr_pp[v][r]; break;
	  }
	  ppstr[r-1] = Fscore2postcode(cur_log_pp);
	  sum_logp   = FLogsum(sum_logp, cur_log_pp);
	  /* make sure we've got a valid probability */
	  p = FScore2Prob(cur_log_pp, 1.);
	  if(p >  1.01) ESL_FAIL(eslEINVAL, errbuf, "cm_TrPostCodeHB(): probability for EL state v: %d residue r: %d > 1.00 (%.2f)", v, r, p);
	  if(p < -0.01) ESL_FAIL(eslEINVAL, errbuf, "cm_TrPostCodeHB(): probability for EL state v: %d residue r: %d < 0.00 (%.2f)", v, r, p);
	}
      }
      else ESL_FAIL(eslEINVAL, errbuf, "cm_TrPostCodeHB(): invalid mode for EL state in the parsetree: %d\n", mode);
    }
    if(cm->sttype[v] == MP_st || cm->sttype[v] == ML_st || cm->sttype[v] == IL_st) { 
      if(mode == TRMODE_J || mode == TRMODE_L) {  
	ip_v = i - imin[v];
	assert(i >= imin[v] && i <= imax[v]);
	ESL_DASSERT1((i >= imin[v] && i <= imax[v]));
	cur_log_pp = (mode == TRMODE_J) ? emit_mx->Jl_pp[v][ip_v] : emit_mx->Ll_pp[v][ip_v];
	ppstr[i-1] = Fscore2postcode(cur_log_pp);
	sum_logp   = FLogsum(sum_logp, cur_log_pp);
	/* make sure we've got a valid probability */
	p = FScore2Prob(cur_log_pp, 1.);
	if(p >  1.01) ESL_FAIL(eslEINVAL, errbuf, "cm_TrPostCodeHB(): probability for left state v: %d residue i: %d > 1.00 (%.2f)", v, i, p);
	if(p < -0.01) ESL_FAIL(eslEINVAL, errbuf, "cm_TrPostCodeHB(): probability for left state v: %d residue i: %d < 0.00 (%.2f)", v, i, p);
      }
      else if(mode != TRMODE_R) ESL_FAIL(eslEINVAL, errbuf, "cm_TrPostCodeHB(): non-sensical mode for MP, ML, IL state: %d", mode);
    }
    if(cm->sttype[v] == MP_st || cm->sttype[v] == MR_st || cm->sttype[v] == IR_st) { 
      if(mode == TRMODE_J || mode == TRMODE_R) {  
	jp_v = j - jmin[v];
	assert(j >= jmin[v] && j <= jmax[v]);
	ESL_DASSERT1((j >= jmin[v] && j <= jmax[v]));
	cur_log_pp = (mode == TRMODE_J) ? emit_mx->Jr_pp[v][jp_v] : emit_mx->Rr_pp[v][jp_v];
	ppstr[j-1] = Fscore2postcode(cur_log_pp);
	sum_logp   = FLogsum(sum_logp, cur_log_pp);
	/* make sure we've got a valid probability */
	p = FScore2Prob(cur_log_pp, 1.);
	if(p >  1.01) ESL_FAIL(eslEINVAL, errbuf, "cm_TrPostCodeHB(): probability for right state v: %d residue i: %d > 1.00 (%.2f)", v, j, p);
	if(p < -0.01) ESL_FAIL(eslEINVAL, errbuf, "cm_TrPostCodeHB(): probability for right state v: %d residue i: %d < 0.00 (%.2f)", v, j, p);
      }
      else if(mode != TRMODE_L) ESL_FAIL(eslEINVAL, errbuf, "cm_TrPostCode(): non-sensical mode for MP, MR, IR state: %d", mode);
    }
  }
  ppstr[L] = '\0';

  /*printf("cm_TrPostCodeHB() return avgpp: %f\n", sreEXP2(sum_logp) / (float) L);*/
  ESL_DPRINTF1(("#DEBUG: cm_TrPostCodeHB() return avgpp: %f\n", sreEXP2(sum_logp) / (float) L));

  if(ret_ppstr != NULL) *ret_ppstr = ppstr; else free(ppstr);
  if(ret_avgp  != NULL) *ret_avgp  = sreEXP2(sum_logp) / (float) L;
  return eslOK;
  
 ERROR:
  ESL_FAIL(eslEMEM, errbuf, "cm_TrPostcodeHB(): Memory allocation error.");
  return status; /* never reached */
}


/* Function: cm_TrFillFromMode()
 * Date:     EPN, Wed Sep 28 05:29:19 2011
 *
 * Purpose: Given an optimal marginal alignment mode 
 *          (could be TRMODE_UNKNOWN), determine which 
 *          of the marginal matrices we need to fill 
 *          in to find the alignment in that mode.
 *
 *          If mode == TRMODE_J: fill J matrix only
 *          If mode == TRMODE_L: fill J and L matrices only
 *          If mode == TRMODE_R: fill J and R  matrices only
 *          If mode == TRMODE_T: fill J, L, R, and T matrices
 *          If mode == TRMODE_UNKNOWN: fill J, L, R, and T matrices
 *
 *          Return TRUE/FALSE values in <ret_fill_{L,R,T}>.
 *          Note that we always must fill in J matrices so a fill_J 
 *          value is unnecessary, it's implicitly true.
 *
 * Args:     mode       - optimal mode
 *           ret_fill_L - RETURN: should we fill in L based on <ret_mode>?
 *           ret_fill_R - RETURN: should we fill in R based on <ret_mode>?
 *           ret_fill_T - RETURN: should we fill in T based on <ret_mode>?
 *
 * Throws:   eslEINVAL if mode is not TRMODE_J, TRMODE_L, TRMODE_R, TRMODE_T nor TRMODE_UNKNOWN.
 */
int
cm_TrFillFromMode(char mode, int *ret_fill_L, int *ret_fill_R, int *ret_fill_T)
{
  int fill_L, fill_R, fill_T;
  int invalid_mode = FALSE;

  fill_L = fill_R = fill_T = FALSE;
  switch(mode) {
  case TRMODE_J:
    break;
  case TRMODE_L:
    fill_L = TRUE;
    break;
  case TRMODE_R:
    fill_R = TRUE;
    break;
  case TRMODE_T:
  case TRMODE_UNKNOWN:
    fill_L = fill_R = fill_T = TRUE;
    break;
  default: 
    invalid_mode = TRUE;
    break;
  }

  if(ret_fill_L != NULL) *ret_fill_L = fill_L;
  if(ret_fill_R != NULL) *ret_fill_R = fill_R;
  if(ret_fill_T != NULL) *ret_fill_T = fill_T;

  if(invalid_mode) return eslEINVAL;
  return eslOK;
}

/*****************************************************************
 * Benchmark driver
 *****************************************************************/
#ifdef IMPL_TRUNC_ALIGN_BENCHMARK
/* Next line is optimized (debugging on) on MacBook Pro:
 * gcc   -o benchmark-trunc-align -std=gnu99 -g -Wall -I. -L. -I../hmmer/src -L../hmmer/src -I../easel -L../easel -DIMPL_TRUNC_ALIGN_BENCHMARK cm_dpalign_trunc.c -linfernal -lhmmer -leasel -lm
 * Next line is optimized (debugging not on) on wyvern:
 * gcc   -o benchmark-trunc-align -std=gnu99 -O3 -fomit-frame-pointer -malign-double -fstrict-aliasing -pthread -I. -L. -I../hmmer/src -L../hmmer/src -I../easel -L../easel -DIMPL_TRUNC_ALIGN_BENCHMARK cm_dpalign_trunc.c -linfernal -lhmmer -leasel -lm 
 * ./benchmark-trunc-align <cmfile>
 */

#include <esl_config.h>
#include <p7_config.h>
#include "config.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "easel.h"
#include <esl_getopts.h>
#include <esl_histogram.h>
#include <esl_sqfile.h>
#include <esl_stats.h>
#include <esl_stopwatch.h>
#include <esl_vectorops.h>
#include <esl_wuss.h>

#include "hmmer.h"

#include "infernal.h"

static ESL_OPTIONS options[] = {
  /* name           type      default  env  range toggles reqs incomp  help                                       docgroup*/
  { "-h",        eslARG_NONE,    NULL, NULL, NULL,  NULL,  NULL, NULL, "show brief help on version and usage",           0 },
  { "-l",        eslARG_NONE,   FALSE, NULL, NULL,  NULL,  NULL, NULL, "configure CM/HMM for local alignment", 0 },
  { "--cykout",  eslARG_NONE,   FALSE, NULL, NULL,  NULL,  NULL,"--optacc", "run TrCYKOutside, to make sure it agrees with TrCYKInside", 0 },
  { "--std",     eslARG_NONE,   FALSE, NULL, NULL,  NULL,  NULL, NULL, "also do standard (non-truncated) alignments",    0},
  { "--orig",    eslARG_NONE,   FALSE, NULL, NULL,  NULL,"--search", NULL, "also do search with original trCYK",         0},
  { "--hb",      eslARG_NONE,   FALSE, NULL, NULL,  NULL,  NULL, NULL, "also do HMM banded alignments",                   0},
  { "--failok",  eslARG_NONE,   FALSE, NULL, NULL,  NULL,  NULL, NULL, "allow failures of Inside vs Outside checks",      0},
  { "--search",  eslARG_NONE,   FALSE, NULL, NULL,  NULL,  NULL, NULL, "also run search algorithms",                   0},
  { "--noqdb",   eslARG_NONE,   FALSE, NULL, NULL,  NULL,  NULL, NULL, "don't use QDBs", 0},
  { "--sums",    eslARG_NONE,   FALSE, NULL, NULL,  NULL,  NULL, NULL, "use posterior sums during HMM band calculation (widens bands)", 0},
  { "--onlyhb",  eslARG_NONE,   FALSE, NULL, NULL,  NULL,  NULL, NULL, "only run HMM banded scanning trCYK", 0},
  { "--optacc",  eslARG_NONE,   FALSE, NULL, NULL,  NULL,  NULL, NULL, "run optimal accuracy alignment instead of CYK", 0},
  { "--compacc", eslARG_NONE,   FALSE, NULL, NULL,  NULL,  NULL, NULL, "run optimal accuracy and CYK and ensure OA avg pp >= CYK avg pp", 0},
  { "--tau",     eslARG_REAL,   "5e-6",NULL, "0<x<1",NULL, NULL, NULL, "set tail loss prob for HMM bands to <x>", 0},
  { "--cp9noel", eslARG_NONE,   FALSE, NULL, NULL,  NULL,  "-l", NULL,         "turn OFF local ends in cp9 HMMs", 0},
  { "--cp9gloc", eslARG_NONE,   FALSE, NULL, NULL,  NULL,  NULL, "--cp9noel",  "configure CP9 HMM in glocal mode", 0},
  { "--thresh1", eslARG_REAL,  "0.01", NULL, NULL,  NULL,  NULL,  NULL, "set HMM bands thresh1 to <x>", 0},
  { "--thresh2", eslARG_REAL,  "0.99", NULL, NULL,  NULL,  NULL,  NULL, "set HMM bands thresh2 to <x>", 0},
  { "--mxsize",  eslARG_REAL, "128.", NULL, "x>0", NULL,  NULL,  NULL, "set maximum allowed size of HB matrices to <x> Mb", 0},
  { "--tr",      eslARG_NONE,  FALSE,  NULL, NULL,  NULL,  NULL,  NULL, "dump parsetrees to stdout", 0},
  {  0, 0, 0, 0, 0, 0, 0, 0, 0, 0 },
};
static char usage[]  = "[-options] <cmfile> <seqfile>";
static char banner[] = "benchmark driver for truncated alignment implementations";

int 
main(int argc, char **argv)
{
  int                status;
  ESL_GETOPTS       *go      = esl_getopts_CreateDefaultApp(options, 2, argc, argv, banner, usage);
  CM_t              *cm;
  ESL_STOPWATCH     *w       = esl_stopwatch_Create();
  ESL_ALPHABET      *abc     = NULL;
  ESL_DSQ           *dsq;
  int                i;
  float              sc, sc_oa, sc_cyk;
  float              pp_oa, pp_cyk;
  char              *cmfile  = esl_opt_GetArg(go, 1);
  char              *seqfile = esl_opt_GetArg(go, 2);
  CM_FILE           *cmfp;	/* open input CM file stream */
  int                L;         /* length of sequence */
  char               errbuf[eslERRBUFSIZE];
  int                pass_idx  = PLI_PASS_5P_AND_3P_ANY; /* this only affects the truncation penalty, not really impt */
  ESL_SQFILE        *sqfp      = NULL;        /* open sequence input file stream */
  ESL_SQ            *sq        = NULL;  /* a sequence */
  Parsetree_t       *tr        = NULL;
  float              size_limit = esl_opt_GetReal(go, "--mxsize");
  float              save_tau, save_cp9b_thresh1, save_cp9b_thresh2;
  float              hbmx_Mb, trhbmx_Mb;
  float              parsetree_sc, parsetree_struct_sc;
  char               mode;   
  int                qdbidx; 
  int                do_optacc = (   esl_opt_GetBoolean(go, "--optacc")  || esl_opt_GetBoolean(go, "--compacc")) ? TRUE : FALSE;
  int                do_cyk    = ((! esl_opt_GetBoolean(go, "--optacc")) || esl_opt_GetBoolean(go, "--compacc")) ? TRUE : FALSE;
  int                do_compacc = esl_opt_GetBoolean(go, "--compacc") ? TRUE : FALSE;
  char              *ppstr = NULL; /* just so cm_*Align*() will return avg PP for CYK */

  /* open CM file */
  if ((status = cm_file_Open(cmfile, NULL, FALSE, &(cmfp), errbuf)) != eslOK) cm_Fail(errbuf);
  if ((status = cm_file_Read(cmfp, TRUE, &abc, &cm))                != eslOK) cm_Fail(cmfp->errbuf);
  cm_file_Close(cmfp);

  /* open the sequence file */
  status = esl_sqfile_OpenDigital(cm->abc, seqfile, eslSQFILE_UNKNOWN, NULL, &sqfp);
  if (status == eslENOTFOUND)    esl_fatal("File %s doesn't exist or is not readable\n", seqfile);
  else if (status == eslEFORMAT) esl_fatal("Couldn't determine format of sequence file %s\n", seqfile);
  else if (status == eslEINVAL)  esl_fatal("Can't autodetect stdin or .gz."); 
  else if (status != eslOK)      esl_fatal("Sequence file open failed with error %d.\n", status);

  cm->config_opts |= CM_CONFIG_TRUNC;
  cm->align_opts  |= CM_ALIGN_HBANDED;
  if(esl_opt_GetBoolean(go, "--sums")) cm->align_opts |= CM_ALIGN_SUMS;

  if(esl_opt_GetBoolean(go, "-l")) { 
    cm->config_opts |= CM_CONFIG_LOCAL;
    if(! esl_opt_GetBoolean(go, "--cp9gloc")) { 
      cm->config_opts |= CM_CONFIG_HMMLOCAL;
      if(! esl_opt_GetBoolean(go, "--cp9noel")) cm->config_opts |= CM_CONFIG_HMMEL; 
    }
  }
  if(esl_opt_GetBoolean(go, "--search")) { 
    cm->config_opts |= CM_CONFIG_SCANMX;
    cm->config_opts |= CM_CONFIG_TRSCANMX;
  }

  cm->align_opts |= CM_ALIGN_CHECKINOUT;

  if((status = cm_Configure(cm, errbuf, -1)) != eslOK) cm_Fail(errbuf);

  /* setup logsum lookups (could do this only if nec based on options, but this is safer) */
  init_ilogsum();
  FLogsumInit();

  /* create nonbanded matrices if nec */
  if(esl_opt_GetBoolean(go, "--std")) { 
    cm->nb_mx   = cm_mx_Create(cm->M);
    cm->nb_omx  = cm_mx_Create(cm->M);
    cm->nb_shmx = cm_shadow_mx_Create(cm);
    cm->nb_emx  = cm_emit_mx_Create(cm);
  }

  if (esl_opt_IsUsed(go, "--thresh1")) { cm->cp9b->thresh1 = esl_opt_GetReal(go, "--thresh1"); }
  if (esl_opt_IsUsed(go, "--thresh2")) { cm->cp9b->thresh2 = esl_opt_GetReal(go, "--thresh2"); }

  if (esl_opt_GetBoolean(go, "--noqdb")) { 
    cm->search_opts |= CM_SEARCH_NONBANDED; /* don't use QDB to search */
    qdbidx = SMX_NOQDB;
  }
  else { 
    qdbidx = SMX_QDB1_TIGHT; 
  }

  cm->tau = esl_opt_GetReal(go, "--tau");

  if(! esl_opt_GetBoolean(go, "--onlyhb")) { 
    printf("%-30s", "Creating tr matrix...");
    fflush(stdout);
    esl_stopwatch_Start(w);
    cm->trnb_mx   = cm_tr_mx_Create(cm);
    cm->trnb_omx  = cm_tr_mx_Create(cm);
    cm->trnb_emx  = cm_tr_emit_mx_Create(cm);
    cm->trnb_shmx = cm_tr_shadow_mx_Create(cm);
    printf("done.  ");
    fflush(stdout);
    esl_stopwatch_Stop(w);
    esl_stopwatch_Display(stdout, w, " CPU time: ");
  }
  
  save_tau = cm->tau;
  save_cp9b_thresh1 = cm->cp9b->thresh1;
  save_cp9b_thresh2 = cm->cp9b->thresh2;

  i = 0;
  sq = esl_sq_CreateDigital(cm->abc);
  while((status = esl_sqfile_Read(sqfp, sq)) == eslOK) { 
    i++;
    L = sq->n;
    dsq = sq->dsq;
    cm->search_opts &= ~CM_SEARCH_INSIDE;

    cm->tau = save_tau;
    cm->cp9b->thresh1 = save_cp9b_thresh1;
    cm->cp9b->thresh2 = save_cp9b_thresh2;

    cm->align_opts  |= CM_ALIGN_HBANDED;

    /* 1. non-banded truncated alignment, unless --onlyhb
     * 2. non-banded standard  alignment, if requested
     * 3. HMM banded truncated alignment, if requested
     * 4. HMM banded standard  alignment, if requested
     * 5. non-banded truncated search,    if requested
     * 6. non-banded standard  search,    if requested
     * 7. HMM banded truncated search,    if requested
     * 8. HMM banded standard  search,    if requested 
     */

    /* 1. non-banded truncated alignment, unless --onlyhb */
    if(! esl_opt_GetBoolean(go, "--onlyhb")) { 
      /*********************Begin cm_TrAlign****************************/
      if(do_optacc) { 
	esl_stopwatch_Start(w);
	if((status = cm_TrAlign(cm, errbuf, dsq, L, size_limit, TRMODE_UNKNOWN, pass_idx, TRUE, FALSE, cm->trnb_mx, cm->trnb_shmx, cm->trnb_omx, cm->trnb_emx, NULL, &ppstr, &tr, &mode, &pp_oa, &sc_oa)) != eslOK) cm_Fail(errbuf);
	printf("%4d %-30s %10.4f PP (mode: %s)  (FULL LENGTH OPTACC)\n", i, "cm_TrAlign(): ", pp_oa, MarginalMode(mode));
	esl_stopwatch_Stop(w);
	esl_stopwatch_Display(stdout, w, " CPU time: ");
	if(esl_opt_GetBoolean(go, "--tr")) ParsetreeDump(stdout, tr, cm, dsq);
	ParsetreeScore(cm, NULL, NULL, tr, dsq, FALSE, &parsetree_sc, &parsetree_struct_sc, NULL, NULL, NULL);
	FreeParsetree(tr);
	free(ppstr); ppstr = NULL;
	printf("Parsetree score      : %.4f           (FULL LENGTH OPTACC)\n", parsetree_sc);
      }
      if(do_cyk) { 
	esl_stopwatch_Start(w);
	if((status = cm_TrAlign(cm, errbuf, dsq, L, size_limit, TRMODE_UNKNOWN, pass_idx, FALSE, FALSE, cm->trnb_mx, cm->trnb_shmx, cm->trnb_omx, cm->trnb_emx, NULL, 
				(do_compacc) ? &ppstr : NULL, 
				&tr, &mode, &pp_cyk, &sc_cyk)) != eslOK) cm_Fail(errbuf);
	printf("%4d %-30s %10.4f pp %10.4f bits (mode: %s) (FULL LENGTH CYK)\n", i, "cm_TrAlign(): ", pp_cyk, sc_cyk, MarginalMode(mode));
	esl_stopwatch_Stop(w);
	esl_stopwatch_Display(stdout, w, " CPU time: ");
	if(esl_opt_GetBoolean(go, "--tr")) ParsetreeDump(stdout, tr, cm, dsq);
	ParsetreeScore(cm, NULL, NULL, tr, dsq, FALSE, &parsetree_sc, &parsetree_struct_sc, NULL, NULL, NULL);
	FreeParsetree(tr);
	if(ppstr != NULL) { free(ppstr); ppstr = NULL; }
	printf("Parsetree score      : %.4f           (FULL LENGTH CYK)\n", parsetree_sc);
      }
      if(do_compacc) { 
	if((pp_oa - pp_cyk) < -0.0001) cm_Fail("ERROR OA PP: %f < CYK PP: %f\n", pp_oa, pp_cyk);
      }
      /*********************End cm_TrAlign****************************/

      if(esl_opt_GetBoolean(go, "--cykout")) { 
	/*********************Begin cm_TrCYKOutsideAlign****************************/
	esl_stopwatch_Start(w);
	status = cm_TrCYKOutsideAlign(cm, errbuf, dsq,  L, size_limit, mode, pass_idx, TRUE, cm->trnb_omx, cm->trnb_mx);
	if     (status != eslOK && esl_opt_GetBoolean(go, "--failok")) printf("%s\nError detected, but continuing thanks to --failok\n", errbuf);
	else if(status != eslOK)                                       cm_Fail(errbuf);
	printf("%4d %-30s %10s bits ", i, "cm_TrCYKOutsideAlign() CYK:", "?");
	esl_stopwatch_Stop(w);
	esl_stopwatch_Display(stdout, w, " CPU time: ");
	/*********************End cm_TrCYKOutsideAlign****************************/
      }

      /*********************Begin cm_TrInsideAlign()****************************/
      if((status = cm_TrInsideAlign(cm, errbuf, dsq, L, size_limit, TRMODE_UNKNOWN, pass_idx, cm->trnb_mx, NULL, &sc)) != eslOK) cm_Fail(errbuf);
      printf("%4d %-30s %10.4f bits (FULL LENGTH INSIDE)", i, "cm_TrInsideAlign(): ", sc);
      esl_stopwatch_Stop(w);
      esl_stopwatch_Display(stdout, w, " CPU time: ");
      /*********************End cm_TrInsideAlign*****************************/
    }

    /* 2. non-banded standard (non-truncated) alignment, if requested */
    if(esl_opt_GetBoolean(go, "--std") && (! esl_opt_GetBoolean(go, "--onlyhb"))) { 
      /*********************Begin cm_Align()****************************/
      if(do_optacc) { 
	esl_stopwatch_Start(w);
	if((status = cm_Align  (cm, errbuf, dsq, L, size_limit, TRUE, FALSE, cm->nb_mx, cm->nb_shmx, cm->nb_omx, cm->nb_emx, NULL, &ppstr, &tr, &pp_oa, &sc_oa)) != eslOK) return status;
	esl_stopwatch_Stop(w);
	esl_stopwatch_Display(stdout, w, " CPU time: ");
	if(esl_opt_GetBoolean(go, "--tr")) ParsetreeDump(stdout, tr, cm, dsq);
	ParsetreeScore(cm, NULL, NULL, tr, dsq, FALSE, &parsetree_sc, &parsetree_struct_sc, NULL, NULL, NULL);
	mode = ParsetreeMode(tr);
	FreeParsetree(tr);
	free(ppstr); ppstr = NULL; 
	printf("%4d %-30s %10.4f pp   (FULL LENGTH OPTACC)\n", i, "cm_Align(): ", pp_oa);
	printf("Parsetree score      : %.4f           (FULL LENGTH OPTACC)\n", parsetree_sc);
      }
      if(do_cyk) { 
	esl_stopwatch_Start(w);
	if((status = cm_Align  (cm, errbuf, dsq, L, size_limit, FALSE, FALSE, cm->nb_mx, cm->nb_shmx, cm->nb_omx, cm->nb_emx, NULL, 
				(do_compacc) ? &ppstr : NULL, 
				&tr, &pp_cyk, &sc_cyk)) != eslOK) return status;
	esl_stopwatch_Stop(w);
	esl_stopwatch_Display(stdout, w, " CPU time: ");
	if(esl_opt_GetBoolean(go, "--tr")) ParsetreeDump(stdout, tr, cm, dsq);
	ParsetreeScore(cm, NULL, NULL, tr, dsq, FALSE, &parsetree_sc, &parsetree_struct_sc, NULL, NULL, NULL);
	mode = ParsetreeMode(tr);
	FreeParsetree(tr);
	if(ppstr != NULL) { free(ppstr); ppstr = NULL; }
	printf("%4d %-30s %10.4f pp %10.4f bits  (FULL LENGTH OPTACC)\n", i, "cm_Align(): ", pp_cyk, sc_cyk);
      	printf("Parsetree score      : %.4f           (FULL LENGTH CYK)\n", parsetree_sc);
      }
      if(do_compacc) { 
	if((pp_oa - pp_cyk) < -0.0001) cm_Fail("ERROR OA PP: %f < CYK PP: %f\n", pp_oa, pp_cyk);
      }
      /*********************End cm_Align*****************************/

      if(esl_opt_GetBoolean(go, "--cykout")) { 
	/*********************Begin cm_CYKOutsideAlign****************************/
	esl_stopwatch_Start(w);
	status = cm_CYKOutsideAlign(cm, errbuf, dsq, L, size_limit, TRUE, cm->nb_omx, cm->nb_mx, &sc);
	if     (status != eslOK && esl_opt_GetBoolean(go, "--failok")) printf("%s\nError detected, but continuing thanks to --failok\n", errbuf);
	else if(status != eslOK)                                       cm_Fail(errbuf);
	printf("%4d %-30s %10.4f bits ", i, "cm_CYKOutsideAlign() CYK:", sc);
	esl_stopwatch_Stop(w);
	esl_stopwatch_Display(stdout, w, " CPU time: ");
	/*********************End cm_CYKOutsideAlign****************************/
      }


      /*********************Begin cm_InsideAlign()****************************/
      esl_stopwatch_Start(w);
      if((status = cm_InsideAlign (cm, errbuf, dsq, L, size_limit, cm->nb_mx, &sc)) != eslOK) return status;
      printf("%4d %-30s %10.4f bits (FULL LENGTH INSIDE)", i, "cm_InsideAlign(): ", sc);
      esl_stopwatch_Stop(w);
      esl_stopwatch_Display(stdout, w, " CPU time: ");
      /*********************End cm_InsideAlign*****************************/
	
      /*********************Begin cm_OutsideAlign*****************************/
      esl_stopwatch_Start(w);
      if((status = cm_OutsideAlign(cm, errbuf, dsq, L, size_limit, TRUE, cm->nb_omx, cm->nb_mx, &sc)) != eslOK) return status;
      printf("%4d %-30s %10.4f bits (FULL LENGTH OUTSIDE)", i, "cm_OutsideAlign(): ", sc);
      esl_stopwatch_Stop(w);
      esl_stopwatch_Display(stdout, w, " CPU time: ");
      /*********************End cm_OutsideAlign*****************************/
      if((status = cm_Posterior(cm, errbuf, L, size_limit, cm->nb_mx, cm->nb_omx, cm->nb_omx)) != eslOK) return status;   
    }
      
    /* 3. HMM banded truncated alignment, if requested */
    if(esl_opt_GetBoolean(go, "--hb") || esl_opt_GetBoolean(go, "--onlyhb")) { 
      /*********************Begin cm_TrAlignHB()****************************/
      esl_stopwatch_Start(w);
      /* Calculate HMM bands. We'll tighten tau and recalculate bands until 
       * the resulting HMM banded matrix is under our size limit.
       */
      cm->tau = save_tau;
      while(1) { 
	if((status = cp9_Seq2Bands(cm, errbuf, cm->cp9_fmx, cm->cp9_fbmx, cm->cp9_fbmx, dsq, 1, L, cm->cp9b, 
				   FALSE, /* doing search? */
				   pass_idx, 0)) != eslOK) cm_Fail(errbuf);
	if((status = cm_tr_hb_mx_SizeNeeded(cm, errbuf, cm->cp9b, L, NULL, NULL, NULL, NULL, &trhbmx_Mb)) != eslOK) return status; 
	if(trhbmx_Mb < size_limit) break; /* our matrix will be small enough, break out of while(1) */
	if(cm->tau > 0.01)         cm_Fail("tau reached limit, unable to create matrix smaller than size limit of %.2f Mb\n", size_limit);
	printf("TrCYK 0 tau: %10g  thresh1: %10g  thresh2: %10g  trhbmx_Mb: %10.2f\n", cm->tau, cm->cp9b->thresh1, cm->cp9b->thresh2, trhbmx_Mb);
	cm->tau *= 2.;
	cm->cp9b->thresh1 *= 2.; 
	cm->cp9b->thresh2 -= (1.0-cm->cp9b->thresh2); 
	cm->cp9b->thresh1 = ESL_MIN(0.25, cm->cp9b->thresh1);
	cm->cp9b->thresh2 = ESL_MAX(0.25, cm->cp9b->thresh2);
      }	  
      printf("TrCYK 1 tau: %10g  thresh1: %10g  thresh2: %10g  trhbmx_Mb: %10.2f\n", cm->tau, cm->cp9b->thresh1, cm->cp9b->thresh2, trhbmx_Mb);
      esl_stopwatch_Stop(w);
      printf("%4d %-30s %17s", i, "HMM Band calc:", "");
      esl_stopwatch_Display(stdout, w, "CPU time: ");
	
      /*PrintDPCellsSaved_jd(cm, cm->cp9b->jmin, cm->cp9b->jmax, cm->cp9b->hdmin, cm->cp9b->hdmax, L);*/
	

      if(do_optacc) { 
	esl_stopwatch_Start(w);
	if((status = cm_TrAlignHB(cm, errbuf, dsq, L, size_limit, TRMODE_UNKNOWN, pass_idx, TRUE, FALSE, cm->trhb_mx, cm->trhb_shmx, cm->trhb_omx, cm->trhb_emx, NULL, &ppstr, &tr, &mode, &pp_oa, &sc_oa)) != eslOK) cm_Fail(errbuf);
	printf("%4d %-30s %10.4f PP  (mode: %s)  (FULL LENGTH OPTACC)", i, "cm_TrAlignHB(): ", pp_oa, MarginalMode(mode));
	esl_stopwatch_Stop(w);
	esl_stopwatch_Display(stdout, w, " CPU time: ");
	if(esl_opt_GetBoolean(go, "--tr")) ParsetreeDump(stdout, tr, cm, dsq);
	ParsetreeScore(cm, NULL, NULL, tr, dsq, FALSE, &parsetree_sc, &parsetree_struct_sc, NULL, NULL, NULL);
	mode = ParsetreeMode(tr);
	FreeParsetree(tr);
	free(ppstr); ppstr = NULL;
	printf("Parsetree score      : %.4f           (FULL LENGTH OPTACC)\n", parsetree_sc);
      }
      if(do_cyk) { 
	esl_stopwatch_Start(w);
	if((status = cm_TrAlignHB(cm, errbuf, dsq, L, size_limit, TRMODE_UNKNOWN, pass_idx, FALSE, FALSE, cm->trhb_mx, cm->trhb_shmx, cm->trhb_omx, cm->trhb_emx, NULL, 
				  (do_compacc) ? &ppstr : NULL, 
				  &tr, &mode, &pp_cyk, &sc_cyk)) != eslOK) cm_Fail(errbuf);
	printf("%4d %-30s %10.4f pp %10.4f bits (mode: %s)  (FULL LENGTH CYK)", i, "cm_TrAlignHB(): ", pp_cyk, sc_cyk, MarginalMode(mode));
	esl_stopwatch_Stop(w);
	esl_stopwatch_Display(stdout, w, " CPU time: ");
	if(esl_opt_GetBoolean(go, "--tr")) ParsetreeDump(stdout, tr, cm, dsq);
	ParsetreeScore(cm, NULL, NULL, tr, dsq, FALSE, &parsetree_sc, &parsetree_struct_sc, NULL, NULL, NULL);
	mode = ParsetreeMode(tr);
	FreeParsetree(tr);
	if(ppstr != NULL) { free(ppstr); ppstr = NULL; }
	printf("Parsetree score      : %.4f           (FULL LENGTH CYK)\n", parsetree_sc);
      }
      if(do_compacc) { 
	if((pp_oa - pp_cyk) < -0.0001) cm_Fail("ERROR OA PP: %f < CYK PP: %f\n", pp_oa, pp_cyk);
      }
      /*********************End cm_TrAlignHB*****************************/

      if(esl_opt_GetBoolean(go, "--cykout")) { 
	/*********************Begin cm_TrCYKOutsideAlignHB****************************/
	esl_stopwatch_Start(w);
	status = cm_TrCYKOutsideAlignHB(cm, errbuf, dsq, L, size_limit, mode, pass_idx, TRUE, cm->trhb_omx, cm->trhb_mx);
	if     (status != eslOK && esl_opt_GetBoolean(go, "--failok")) printf("%s\nError detected, but continuing thanks to --failok\n", errbuf);
	else if(status != eslOK)                                       cm_Fail(errbuf);
	printf("%4d %-30s %10s bits ", i, "cm_TrCYKOutsideAlignHB() CYK:", "?");
	esl_stopwatch_Stop(w);
	esl_stopwatch_Display(stdout, w, " CPU time: ");
	/*********************End cm_TrCYKOutsideAlignHB****************************/
      }
	
      /*********************Begin cm_TrInsideAlignHB()****************************/
      esl_stopwatch_Start(w);
      if((status = cm_TrInsideAlignHB(cm, errbuf, dsq, L, size_limit, TRMODE_UNKNOWN, pass_idx, cm->trhb_mx, NULL, &sc)) != eslOK) cm_Fail(errbuf);
      printf("%4d %-30s %10.4f bits (FULL LENGTH INSIDE)", i, "cm_TrInsideAlignHB(): ", sc);
      esl_stopwatch_Stop(w);
      esl_stopwatch_Display(stdout, w, " CPU time: ");
      /*********************End cm_TrInsideAlignHB*****************************/
    }
      
    /* 4. HMM banded standard alignment, if requested */
    if(esl_opt_GetBoolean(go, "--std") && (esl_opt_GetBoolean(go, "--hb") || esl_opt_GetBoolean(go, "--onlyhb"))) { 
      /*********************Begin cm_AlignHB()***************************/
      esl_stopwatch_Start(w);
      while(1) { 
	if((status = cp9_Seq2Bands(cm, errbuf, cm->cp9_fmx, cm->cp9_fbmx, cm->cp9_fbmx, dsq, 1, L, cm->cp9b, 
				   FALSE,  /* doing search? */
				   PLI_PASS_STD_ANY,  /* we are not allowing truncated alignments */
				   0)) != eslOK) cm_Fail(errbuf);
	if((status = cm_hb_mx_SizeNeeded(cm, errbuf, cm->cp9b, L, NULL, &hbmx_Mb)) != eslOK) return status; 
	if(hbmx_Mb < size_limit) break; /* our matrix will be small enough, break out of while(1) */
	if(cm->tau > 0.01)         cm_Fail("tau reached limit, unable to create matrix smaller than size limit of %.2f Mb\n", size_limit);
	printf("  CYK 0 tau: %10g  hbmx_Mb: %10.2f\n", cm->tau, hbmx_Mb);
	cm->tau *= 2.;
      }
	
      esl_stopwatch_Stop(w);
      printf("%4d %-30s %17s", i+1, "HMM Band calc:", "");
      esl_stopwatch_Display(stdout, w, "CPU time: ");
	
      /*PrintDPCellsSaved_jd(cm, cm->cp9b->jmin, cm->cp9b->jmax, cm->cp9b->hdmin, cm->cp9b->hdmax, L);*/
	
      if(do_optacc) { 
	esl_stopwatch_Start(w);
	if((status = cm_AlignHB(cm, errbuf, dsq, L, size_limit, TRUE, FALSE, cm->hb_mx, cm->hb_shmx, cm->hb_omx, cm->hb_emx, NULL, &ppstr, &tr, &pp_oa, &sc_oa)) != eslOK) cm_Fail(errbuf);
	esl_stopwatch_Stop(w);
	esl_stopwatch_Display(stdout, w, " CPU time: ");
	if(esl_opt_GetBoolean(go, "--tr")) ParsetreeDump(stdout, tr, cm, dsq);
	ParsetreeScore(cm, NULL, NULL, tr, dsq, FALSE, &parsetree_sc, &parsetree_struct_sc, NULL, NULL, NULL);
	FreeParsetree(tr);
	free(ppstr);
	printf("%4d %-30s %10.4f pp   (FULL LENGTH OPTACC)\n", i, "cm_AlignHB(): ", pp_oa);
	printf("Parsetree score      : %.4f           (FULL LENGTH OPTACC)\n", parsetree_sc);
      }
      if(do_cyk) { 
	if((status = cm_AlignHB(cm, errbuf, dsq, L, size_limit, FALSE, FALSE, cm->hb_mx, cm->hb_shmx, cm->hb_omx, cm->hb_emx, NULL, 
				(do_compacc) ? &ppstr : NULL, &tr, &pp_cyk, &sc_cyk)) != eslOK) cm_Fail(errbuf);
	esl_stopwatch_Stop(w);
	esl_stopwatch_Display(stdout, w, " CPU time: ");
	if(esl_opt_GetBoolean(go, "--tr")) ParsetreeDump(stdout, tr, cm, dsq);
	ParsetreeScore(cm, NULL, NULL, tr, dsq, FALSE, &parsetree_sc, &parsetree_struct_sc, NULL, NULL, NULL);
	FreeParsetree(tr);
	if(ppstr != NULL) { free(ppstr); ppstr = NULL; }
	printf("%4d %-30s %10.4f pp %10.4f bits (FULL LENGTH CYK)\n", i, "cm_AlignHB(): ", pp_cyk, sc_cyk);
	printf("Parsetree score      : %.4f           (FULL LENGTH CYK)\n", parsetree_sc);
      }
      if(do_compacc) { 
	if((pp_oa - pp_cyk) < -0.0001) cm_Fail("ERROR OA PP: %f < CYK PP: %f\n", pp_oa, pp_cyk);
      }
      /*********************End cm_AlignHB()***************************/
    }

    if(esl_opt_GetBoolean(go, "--search")) { 
      /* 5. non-banded truncated search, if requested */
      /*********************Begin RefTrCYKScan****************************/
      esl_stopwatch_Start(w);
      if((status = RefTrCYKScan(cm, errbuf, cm->trsmx, qdbidx, pass_idx, dsq, 1, L, 0., NULL, FALSE, 0., NULL, NULL, NULL, &mode, &sc)) != eslOK) cm_Fail(errbuf);
      printf("%4d %-30s %10.4f bits (mode: %s)", i, "RefTrCYKScan(): ", sc, MarginalMode(mode));
      esl_stopwatch_Stop(w);
      esl_stopwatch_Display(stdout, w, " CPU time: ");
      /*********************End RefTrCYKScan****************************/
	  
      /*********************Begin RefITrInsideScan****************************/
      cm->search_opts |= CM_SEARCH_INSIDE;
      esl_stopwatch_Start(w);
      if((status = RefITrInsideScan(cm, errbuf, cm->trsmx, qdbidx, pass_idx, dsq, 1, L, 0., NULL, FALSE, 0., NULL, NULL, NULL, &mode, &sc)) != eslOK) cm_Fail(errbuf);
      printf("%4d %-30s %10.4f bits (mode: %s)", i, "RefITrInsideScan(): ", sc, MarginalMode(mode));
      esl_stopwatch_Stop(w);
      esl_stopwatch_Display(stdout, w, " CPU time: ");
      cm->search_opts &= ~CM_SEARCH_INSIDE;
      /*********************End RefITrInsideScan****************************/
	  
      if(esl_opt_GetBoolean(go, "--orig")) { 
	/*********************Begin TrCYK_Inside****************************/
	esl_stopwatch_Start(w);
	sc = TrCYK_Inside(cm, dsq, L, 0, 1, L, pass_idx, FALSE, FALSE, NULL);
	printf("%4d %-30s %10.4f bits ", i, "TrCYK_Inside():   ", sc);
	esl_stopwatch_Stop(w);
	esl_stopwatch_Display(stdout, w, " CPU time: ");
	/*********************End TrCYK_Inside****************************/
      }

      /* 6. non-banded standard search, if requested */
      /*********************Begin FastCYKScan****************************/
      esl_stopwatch_Start(w);
      if((status = FastCYKScan(cm, errbuf, cm->smx, qdbidx, dsq, 1, L, 0., NULL, FALSE, 0., NULL, NULL, NULL, &sc)) != eslOK) cm_Fail(errbuf);
      printf("%4d %-30s %10.4f bits ", i, "FastCYKScan(): ", sc);
      esl_stopwatch_Stop(w);
      esl_stopwatch_Display(stdout, w, " CPU time: ");
      /*********************End FastCYKScan****************************/
	  
      /*********************Begin FastIInsideScan****************************/
      cm->search_opts |= CM_SEARCH_INSIDE;
      esl_stopwatch_Start(w);
      if((status = FastIInsideScan(cm, errbuf, cm->smx, qdbidx, dsq, 1, L, 0., NULL, FALSE, 0., NULL, NULL, NULL, &sc)) != eslOK) cm_Fail(errbuf);
      printf("%4d %-30s %10.4f bits ", i, "FastIInsideScan(): ", sc);
      esl_stopwatch_Stop(w);
      esl_stopwatch_Display(stdout, w, " CPU time: ");
      cm->search_opts &= ~CM_SEARCH_INSIDE;
      /*********************End RefITrInsideScan****************************/

      /* 7. HMM banded truncated search, if requested */
      if(esl_opt_GetBoolean(go, "--hb") || esl_opt_GetBoolean(go, "--onlyhb")) { 
	/*********************Begin TrCYKScanHB****************************/
	esl_stopwatch_Start(w);
	/* Calculate HMM bands. We'll tighten tau and recalculate bands until 
	 * the resulting HMM banded matrix is under our size limit. 
	 */
	cm->tau = save_tau;
	while(1) { 
	  if((status = cp9_Seq2Bands(cm, errbuf, cm->cp9_fmx, cm->cp9_fbmx, cm->cp9_fbmx, dsq, 1, L, cm->cp9b, 
				     TRUE,  /* doing search? */
				     pass_idx, 0)) != eslOK) cm_Fail(errbuf);
	  if((status = cm_tr_hb_mx_SizeNeeded(cm, errbuf, cm->cp9b, L, NULL, NULL, NULL, NULL, &trhbmx_Mb)) != eslOK) return status; 
	  if(trhbmx_Mb < size_limit) break; /* our matrix will be small enough, break out of while(1) */
	  if(cm->tau > 0.01)         cm_Fail("tau reached limit, unable to create matrix smaller than size limit of %.2f Mb\n", size_limit);
	  printf("TrCYK 0 tau: %10g  thresh1: %10g  thresh2: %10g  trhbmx_Mb: %10.2f\n", cm->tau, cm->cp9b->thresh1, cm->cp9b->thresh2, trhbmx_Mb);
	  cm->tau *= 2.;
	  cm->cp9b->thresh1 *= 2.; 
	  cm->cp9b->thresh2 -= (1.0-cm->cp9b->thresh2); 
	  cm->cp9b->thresh1 = ESL_MIN(0.25, cm->cp9b->thresh1);
	  cm->cp9b->thresh2 = ESL_MAX(0.25, cm->cp9b->thresh2);
	}	  
	printf("TrCYK 1 tau: %10g  thresh1: %10g  thresh2: %10g  trhbmx_Mb: %10.2f\n", cm->tau, cm->cp9b->thresh1, cm->cp9b->thresh2, trhbmx_Mb);
	esl_stopwatch_Stop(w);
	printf("%4d %-30s %17s", i+1, "HMM Band calc:", "");
	esl_stopwatch_Display(stdout, w, "CPU time: ");
	    
	/*PrintDPCellsSaved_jd(cm, cm->cp9b->jmin, cm->cp9b->jmax, cm->cp9b->hdmin, cm->cp9b->hdmax, L);*/
	    
	esl_stopwatch_Start(w);
	if((status = TrCYKScanHB(cm, errbuf, cm->trhb_mx, size_limit, pass_idx, dsq, 1, L, 0., NULL, FALSE, 0.,  NULL, NULL, &mode, &sc)) != eslOK) cm_Fail(errbuf);
	printf("%4d %-30s %10.4f bits (mode: %s)", i, "TrCYKScanHB(): ", sc, MarginalMode(mode));
	esl_stopwatch_Stop(w);
	esl_stopwatch_Display(stdout, w, " CPU time: ");
	/*********************End TrCYKScanHB****************************/
	    
	/*********************Begin FTrInsideScanHB****************************/
	esl_stopwatch_Start(w);
	if((status = FTrInsideScanHB(cm, errbuf, cm->trhb_mx, size_limit, pass_idx, dsq, 1, L, 0., NULL, FALSE, 0.,  NULL, NULL, &mode, &sc)) != eslOK) cm_Fail(errbuf);
	printf("%4d %-30s %10.4f bits (mode: %s)", i, "FTrInsideScanHB(): ", sc, MarginalMode(mode));
	esl_stopwatch_Stop(w);
	esl_stopwatch_Display(stdout, w, " CPU time: ");
	/*********************End FTrInsideScanHB***********************/

	/* 8. HMM banded standard search, if requested */
	if(esl_opt_GetBoolean(go, "--std") && (esl_opt_GetBoolean(go, "--hb") || esl_opt_GetBoolean(go, "--onlyhb"))) { 
	  /*********************Begin FastCYKScanHB****************************/
	  esl_stopwatch_Start(w);
	  cm->tau = save_tau;
	  while(1) { 
	    if((status = cp9_Seq2Bands(cm, errbuf, cm->cp9_fmx, cm->cp9_fbmx, cm->cp9_fbmx, dsq, 1, L, cm->cp9b, 
				       TRUE,  /* doing search? */
				       PLI_PASS_STD_ANY,  /* we are not allowing truncated alignments */
				       0)) != eslOK) cm_Fail(errbuf);
	    if((status = cm_hb_mx_SizeNeeded(cm, errbuf, cm->cp9b, L, NULL, &hbmx_Mb)) != eslOK) return status; 
	    if(hbmx_Mb < size_limit) break; /* our matrix will be small enough, break out of while(1) */
	    if(cm->tau > 0.01)         cm_Fail("tau reached limit, unable to create matrix smaller than size limit of %.2f Mb\n", size_limit);
	    printf("  CYK 0 tau: %10g  hbmx_Mb: %10.2f\n", cm->tau, hbmx_Mb);
	    cm->tau *= 2.;
	  }
	      
	  esl_stopwatch_Stop(w);
	  printf("%4d %-30s %17s", i+1, "HMM Band calc:", "");
	  esl_stopwatch_Display(stdout, w, "CPU time: ");
	      
	  /*PrintDPCellsSaved_jd(cm, cm->cp9b->jmin, cm->cp9b->jmax, cm->cp9b->hdmin, cm->cp9b->hdmax, L);*/
	      
	  esl_stopwatch_Start(w);
	  if((status = FastCYKScanHB(cm, errbuf, cm->hb_mx, size_limit, dsq, 1, L, 0., NULL, FALSE, 0., NULL, NULL, &sc)) != eslOK) cm_Fail(errbuf);
	  printf("%4d %-30s %10.4f bits ", i, "FastCYKScanHB(): ", sc);
	  esl_stopwatch_Stop(w);
	  esl_stopwatch_Display(stdout, w, " CPU time: ");
	  /*********************End FastCYKScanHB****************************/
	}
      }
    }
    printf("\n");
    esl_sq_Reuse(sq);
  }
  if(status != eslEOF) cm_Fail("ERROR reading sequence file, sequence number %d\n", i);

  FreeCM(cm);
  esl_sq_Destroy(sq);
  esl_alphabet_Destroy(abc);
  esl_stopwatch_Destroy(w);
  esl_getopts_Destroy(go);
  esl_sqfile_Close(sqfp);

  return 0;
}
#endif /*IMPL_TRUNC_ALIGN_BENCHMARK*/
