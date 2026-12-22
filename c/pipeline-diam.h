/*************************************************************************
 * pipeline-diam.h - exact diameter of a 3D point set:
 *                   MiniDisk -> MaxDist pipeline (C translation of
 *                   diameter.py / geom.py, project "Diametre 3D")
 *
 * Same calling convention as the methods of Malandain & Boissonnat
 * (exact-diam.h, peled-like.h).
 */

#ifndef _pipeline_diam_h_
#define _pipeline_diam_h_

#ifdef __cplusplus
extern "C" {
#endif

#include <alloc.h>
#include <util.h>

/* Squared diameter of theList[first..last] (dim must be 3).
   theDiam receives the two extremities and the squared diameter.
   theList is not modified (MaxDist works on a copy of the pointers).
   On error (dim != 3, fewer than 2 points, MiniDisk max_steps exceeded,
   allocation failure): message on stderr, exit(EXIT_FAILURE).
   With -D_PIPELINE_STATS_: one line of counters on stderr. */
extern double _PipelineDiameterInOneList( typeSegment *theDiam,
                                          double **theList,
                                          const int first,
                                          const int last,
                                          const int dim );

#ifdef __cplusplus
}
#endif

#endif
