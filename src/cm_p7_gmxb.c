/* CM_P7_GMXB: a banded p7 HMM dynamic programming matrix.
 *
 * Copied from HMMER's src/p7_gmxb.c (HMMER develop commit 30ec83d4),
 * with symbols renamed into Infernal's cm_ namespace; HMMER removed the
 * file in d6356313. Functions Infernal does not use (Reinit, Reuse,
 * Dump) were not copied. HMMER's copyright notice:
 *
 * HMMER - Biological sequence analysis with profile hidden Markov models
 * Copyright (C) 1992-2026 Sean R. Eddy
 * Copyright (C) 2015-2026 President and Fellows of Harvard College
 * Copyright (C) 2000-2025 Howard Hughes Medical Institute
 * Copyright (C) 1995-2006 Washington University School of Medicine
 * Copyright (C) 1992-1995 MRC Laboratory of Molecular Biology
 * Distributed under the BSD three-clause license in HMMER's LICENSE file.
 */
#include <esl_config.h>
#include <p7_config.h>
#include "config.h"

#include "easel.h"

#include "hmmer.h"
#include "cm_p7_gbands.h"
#include "cm_p7_gmxb.h"

CM_P7_GMXB *
cm_p7_gmxb_Create(CM_P7_GBANDS *bnd)
{
  CM_P7_GMXB *gxb = NULL;
  int         status;

  ESL_ALLOC(gxb, sizeof(CM_P7_GMXB));
  gxb->dp     = NULL;
  gxb->xmx    = NULL;
  gxb->bnd    = bnd;
  gxb->dalloc = 0;
  gxb->xalloc = 0;

  ESL_ALLOC(gxb->dp,  sizeof(float) * bnd->ncell * p7G_NSCELLS); /* i.e. *3, for MID (0..2)   */
  ESL_ALLOC(gxb->xmx, sizeof(float) * bnd->nrow  * p7G_NXCELLS); /* i.e. *5, for ENJBC (0..4) */
  gxb->dalloc = bnd->ncell;
  gxb->xalloc = bnd->nrow;
  return gxb;

 ERROR:
  cm_p7_gmxb_Destroy(gxb);
  return NULL;
}

void
cm_p7_gmxb_Destroy(CM_P7_GMXB *gxb)
{
  if (gxb)
    {
      if (gxb->dp)  free(gxb->dp);
      if (gxb->xmx) free(gxb->xmx);
      /* gxb->bnd is a reference ptr copy; memory remains caller's responsibility */
      free(gxb);
    }
}
