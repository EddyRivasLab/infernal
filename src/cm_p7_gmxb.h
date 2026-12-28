/* CM_P7_GMXB: a banded p7 HMM dynamic programming matrix.
 *
 * Copied from HMMER's src/p7_gmxb.h (HMMER develop commit 30ec83d4),
 * with symbols renamed into Infernal's cm_ namespace; HMMER removed the
 * file in d6356313. Changed since the copy: adds cm_p7_gmxb_CreateN()
 * and the nscells field.
 * HMMER's copyright notice:
 *
 * HMMER - Biological sequence analysis with profile hidden Markov models
 * Copyright (C) 1992-2026 Sean R. Eddy
 * Copyright (C) 2015-2026 President and Fellows of Harvard College
 * Copyright (C) 2000-2025 Howard Hughes Medical Institute
 * Copyright (C) 1995-2006 Washington University School of Medicine
 * Copyright (C) 1992-1995 MRC Laboratory of Molecular Biology
 * Distributed under the BSD three-clause license in HMMER's LICENSE file.
 * HMMER's p7_GForwardBanded() is not copied; Infernal uses its own
 * cm_p7_GForwardBanded() (cm_p7_band.c).
 */
#ifndef CM_P7_GMXB_INCLUDED
#define CM_P7_GMXB_INCLUDED

#include <stdint.h>

#include "cm_p7_gbands.h"

typedef struct {
  float        *dp;
  float        *xmx;
  CM_P7_GBANDS *bnd;   /* a reference copy; caller remains responsible for free'ing banding */

  int64_t       dalloc;
  int           xalloc;
  int           nscells; /* floats per dp cell: p7G_NSCELLS (M,I,D), or P7B_PP_NSCELLS (M,I) */
} CM_P7_GMXB;

#define P7B_PP_NSCELLS 2   /* cell stride of a compact resident posterior: M=0, I=1; D dropped */

/* Throw eslEINVAL (and return it) from a function whose matrix argument
 * <gxb> does not have <n> floats per dp cell. NULL is not checked. */
#define CM_P7_GMXB_CHECK_NSCELLS(gxb, n) do {                                   \
    if ((gxb) != NULL && (gxb)->nscells != (n))                                 \
      ESL_EXCEPTION(eslEINVAL, "banded matrix has %d floats per cell, expected %d", \
                    (gxb)->nscells, (n));                                       \
  } while (0)

extern CM_P7_GMXB *cm_p7_gmxb_CreateN(CM_P7_GBANDS *bnd, int nscells);
extern CM_P7_GMXB *cm_p7_gmxb_Create(CM_P7_GBANDS *bnd);
extern void        cm_p7_gmxb_Destroy(CM_P7_GMXB *gxb);

#endif /*CM_P7_GMXB_INCLUDED*/
