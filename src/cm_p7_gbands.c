/* CM_P7_GBANDS: a band structure for banded p7 HMM dynamic programming.
 *
 * Copied from HMMER's src/p7_gbands.c (HMMER develop commit 30ec83d4),
 * with symbols renamed into Infernal's cm_ namespace; HMMER removed the
 * file in d6356313. Functions Infernal does not use (Prepend, Reverse,
 * Dump) were not copied, and GrowSegs/GrowRows are now static. HMMER's
 * copyright notice:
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

#include "cm_p7_gbands.h"

static int cm_p7_gbands_GrowSegs(CM_P7_GBANDS *bnd);
static int cm_p7_gbands_GrowRows(CM_P7_GBANDS *bnd);

CM_P7_GBANDS *
cm_p7_gbands_Create(void)
{
  CM_P7_GBANDS *bnd           = NULL;
  int           init_segalloc = 4;
  int           init_rowalloc = 64;
  int           status;

  ESL_ALLOC(bnd, sizeof(CM_P7_GBANDS));
  bnd->nseg  = 0;
  bnd->nrow  = 0;
  bnd->L     = 0;
  bnd->M     = 0;
  bnd->ncell = 0;
  bnd->imem  = NULL;
  bnd->kmem  = NULL;


  ESL_ALLOC(bnd->imem, sizeof(int) * init_segalloc * 2); /* *2: for ia, ib pairs */
  ESL_ALLOC(bnd->kmem, sizeof(int) * init_rowalloc * CM_P7_GBANDS_NK);
  bnd->segalloc = init_segalloc;
  bnd->rowalloc = init_rowalloc;

  return bnd;
  
 ERROR:
  cm_p7_gbands_Destroy(bnd);
  return NULL;
}

int
cm_p7_gbands_Reuse(CM_P7_GBANDS *bnd)
{
  bnd->nseg  = 0;
  bnd->nrow  = 0;
  bnd->L     = 0;
  bnd->M     = 0;
  bnd->ncell = 0;
  return eslOK;
}

/* Function:  cm_p7_gbands_Append()
 * Synopsis:  Add row <i> with band <ka..kb> to the end of the band structure.
 *
 * Purpose:   
 *            <cm_p7_gbands_Append()> calls must be made in ascending <i> order,
 *            from <i == 1..L>.
 */
int
cm_p7_gbands_Append(CM_P7_GBANDS *bnd, int i, int ka, int kb)
{
  int status;

  if (bnd->nseg == 0 || 
      i > 1 + bnd->imem[(bnd->nseg-1)*2 +1]) /* i > ib[cur_g] + 1; need to start a  new segment */
    {
      if (bnd->nseg == bnd->segalloc && (status = cm_p7_gbands_GrowSegs(bnd)) != eslOK) goto ERROR;
      bnd->imem[bnd->nseg*2]   = i; /* ia */
      bnd->imem[bnd->nseg*2+1] = i; /* ib */
      bnd->nseg++;
    }
  else	/* else, append i onto previous segment by incrementing ib */
    bnd->imem[(bnd->nseg-1)*2+1] += 1; /* equiv to setting = i */

  if (bnd->nrow == bnd->rowalloc && (status = cm_p7_gbands_GrowRows(bnd)) != eslOK) goto ERROR;
  bnd->kmem[bnd->nrow*CM_P7_GBANDS_NK]   = ka;
  bnd->kmem[bnd->nrow*CM_P7_GBANDS_NK+1] = kb;
  bnd->nrow  += 1;
  bnd->ncell += kb-ka+1;
  return eslOK;

 ERROR:
  return status;
}

static int
cm_p7_gbands_GrowSegs(CM_P7_GBANDS *bnd)
{
  int new_segalloc = bnd->segalloc * 2; /* grow by doubling */
  int status;

  ESL_REALLOC(bnd->imem, sizeof(int) * new_segalloc * 2);
  bnd->segalloc = new_segalloc;
  return eslOK;
  
 ERROR:
  return status;
}

static int
cm_p7_gbands_GrowRows(CM_P7_GBANDS *bnd)
{
  int new_rowalloc = bnd->rowalloc * 2;
  int status;

  ESL_REALLOC(bnd->kmem, sizeof(int) * new_rowalloc * CM_P7_GBANDS_NK);
  bnd->rowalloc = new_rowalloc;
  return eslOK;

 ERROR:
  return status;
}

void
cm_p7_gbands_Destroy(CM_P7_GBANDS *bnd)
{
  if (bnd) {
    if (bnd->imem) free(bnd->imem);
    if (bnd->kmem) free(bnd->kmem);
    free(bnd);
  }
}
