/* CM_P7_GBANDS: a band structure for banded p7 HMM dynamic programming.
 *
 * Copied from HMMER's src/p7_gbands.h (HMMER develop commit 30ec83d4),
 * with symbols renamed into Infernal's cm_ namespace; HMMER removed the
 * file in d6356313. HMMER's copyright notice:
 *
 * HMMER - Biological sequence analysis with profile hidden Markov models
 * Copyright (C) 1992-2026 Sean R. Eddy
 * Copyright (C) 2015-2026 President and Fellows of Harvard College
 * Copyright (C) 2000-2025 Howard Hughes Medical Institute
 * Copyright (C) 1995-2006 Washington University School of Medicine
 * Copyright (C) 1992-1995 MRC Laboratory of Molecular Biology
 * Distributed under the BSD three-clause license in HMMER's LICENSE file.
 */
#ifndef CM_P7_GBANDS_INCLUDED
#define CM_P7_GBANDS_INCLUDED

#include <stdint.h>

typedef struct {
  int     nseg;
  int     nrow;
  int     L;
  int     M;
  int64_t ncell;

  int *imem;
  int *kmem;
  
  int  segalloc;
  int  rowalloc;
} CM_P7_GBANDS;

#define CM_P7_GBANDS_NK 2		/* for IK banding. Or 6, for IKS banding */

extern CM_P7_GBANDS *cm_p7_gbands_Create  (void);
extern int           cm_p7_gbands_Reuse   (CM_P7_GBANDS *bnd);
extern int           cm_p7_gbands_Append  (CM_P7_GBANDS *bnd, int i, int ka, int kb);
extern void          cm_p7_gbands_Destroy (CM_P7_GBANDS *bnd);

#endif /*CM_P7_GBANDS_INCLUDED*/
