/* CM_P7_GBANDS: a band structure for banded p7 HMM dynamic programming.
 *
 * Copied from HMMER's src/p7_gbands.h (HMMER develop commit 30ec83d4),
 * with symbols renamed into Infernal's cm_ namespace; HMMER removed the
 * file in d6356313. HMMER is Copyright (C) Sean R. Eddy and others and
 * is distributed under the BSD-3 license in HMMER's LICENSE file.
 */
#ifndef CM_P7_GBANDS_INCLUDED
#define CM_P7_GBANDS_INCLUDED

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
