/* CM_P7_GMXB: a banded p7 HMM dynamic programming matrix.
 *
 * Copied from HMMER's src/p7_gmxb.c (HMMER develop commit 30ec83d4),
 * with symbols renamed into Infernal's cm_ namespace; HMMER removed the
 * file in d6356313. Functions Infernal does not use (Reinit, Reuse,
 * Dump) were not copied. Changed since the copy: Create() is now a
 * wrapper around the new CreateN(), which takes the dp cell stride,
 * and the dp/xmx allocations get one spare float so an empty band does
 * not make a zero-size request. HMMER's copyright notice:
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

/* Function:  cm_p7_gmxb_CreateN()
 * Synopsis:  Allocate a banded matrix with <nscells> floats per dp cell.
 *
 * Purpose:   Allocate a CM_P7_GMXB for band <bnd>, with <nscells>
 *            floats per banded cell in <dp> and p7G_NXCELLS specials
 *            per banded row in <xmx>. <cm_p7_gmxb_Create()> uses
 *            p7G_NSCELLS (M,I,D); the compact resident posterior of
 *            cm_p7_band.c uses 2 (M,I). The matrix records
 *            <nscells>, and the DP routines check it. <dalloc> and <xalloc>
 *            are in cells and rows. An empty band (no rows) gets one
 *            spare float in each array, so the allocation succeeds;
 *            the DP routines that fill or read the matrix do not
 *            accept an empty band.
 *
 * Returns:   the new matrix, or NULL on allocation failure.
 *
 * Throws:    <eslEINVAL> if <nscells> < 1; returns NULL.
 */
CM_P7_GMXB *
cm_p7_gmxb_CreateN(CM_P7_GBANDS *bnd, int nscells)
{
  CM_P7_GMXB *gxb = NULL;
  int         status;

  if (nscells < 1) ESL_XEXCEPTION(eslEINVAL, "cm_p7_gmxb_CreateN(): nscells = %d, must be >= 1", nscells);
  ESL_ALLOC(gxb, sizeof(CM_P7_GMXB));
  gxb->dp     = NULL;
  gxb->xmx    = NULL;
  gxb->bnd    = bnd;
  gxb->dalloc = 0;
  gxb->xalloc = 0;
  gxb->nscells = nscells;

  /* +1: Easel's ESL_ALLOC() throws on a zero-size request, and an empty
   * band (nrow == ncell == 0) asks for one. This only lets the allocation
   * succeed; the DP routines still need nrow >= 1. dalloc/xalloc stay logical. */
  ESL_ALLOC(gxb->dp,  sizeof(float) * ((int64_t) bnd->ncell * nscells    + 1));
  ESL_ALLOC(gxb->xmx, sizeof(float) * ((int64_t) bnd->nrow  * p7G_NXCELLS + 1)); /* i.e. *5, for ENJBC (0..4) */
  gxb->dalloc = bnd->ncell;
  gxb->xalloc = bnd->nrow;
  return gxb;

 ERROR:
  cm_p7_gmxb_Destroy(gxb);
  return NULL;
}

/* Function:  cm_p7_gmxb_Create()
 * Synopsis:  Allocate a banded matrix with M,I,D dp cells.
 */
CM_P7_GMXB *
cm_p7_gmxb_Create(CM_P7_GBANDS *bnd)
{
  return cm_p7_gmxb_CreateN(bnd, p7G_NSCELLS); /* i.e. *3, for MID (0..2) */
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
