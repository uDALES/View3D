/*subfile:  view3d.c  *********************************************************/
/*                                                                            */
/*  This file is part of View3D.                                              */
/*                                                                            */
/*  View3D is distributed in the hope that it will be useful, but             */
/*  WITHOUT ANY WARRANTY; without even the implied warranty of                */
/*  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.                      */
/*                                                                            */
/*  This file has not been substantially changed from the original            */
/*  public domain version made available with the disclaimer below,           */
/*  and is thus in the public domain.                                         */
/*                                                                            */
/*  Original NIST Disclaimer:                                                 */
/*                                                                            */
/*  This software was developed at the National Institute of Standards        */
/*  and Technology by employees of the Federal Government in the              */
/*  course of their official duties. Pursuant to title 17 Section 105         */
/*  of the United States Code this software is not subject to                 */
/*  copyright protection and is in the public domain. These programs          */
/*  are experimental systems. NIST assumes no responsibility                  */
/*  whatsoever for their use by other parties, and makes no                   */
/*  guarantees, expressed or implied, about its quality, reliability,         */
/*  or any other characteristic.  We would appreciate acknowledgment          */
/*  if the software is used. This software can be redistributed and/or        */
/*  modified freely provided that any derivative works bear some              */
/*  notice that they are derived from it, and any modified versions           */
/*  bear some notice that they have been modified.                            */
/*                                                                            */
/******************************************************************************/

#include <stdio.h>
#include <stdarg.h> /* variable argument list macro definitions */
#include <stdlib.h> /* prototype: exit */
#include <string.h> /* prototype: memcpy */
#include <math.h>   /* prototypes: fabs, sqrt */
#include <float.h>  /* define: FLT_EPSILON */
#ifdef _OPENMP
#include <omp.h>
#endif
#include "types.h"
#include "view3d.h"
#include "prtyp.h"
void ViewMethod(SRFDATNM *srfN, SRFDATNM *srfM, R8 distNM, VFCTRL *vfCtrl);
void InitViewMethod(VFCTRL *vfCtrl);

extern IX _list;    /* output control, higher value = more output */
extern FILE *_ulog; /* log file */
extern I1 _string[]; /* buffer for a character string */
extern I1 *methods[]; /* method abbreviations */

IX _row=0;  /* row number; save for error() */
IX _col=0;  /* column number; " */
R8 _sli4;   /* use SLI if rcRatio > 4 and relSep > _sli4 */
R8 _sai4;   /* use SAI if rcRatio > 4 and relSep > _sai4 */
R8 _sai10;  /* use SAI if rcRatio > 10 and relSep > _sai10 */
R8 _dai1;   /* use DAI if relSep > _dai1 */
R8 _sli1;   /* use SLI if relSep > _sli1 */

#ifdef _OPENMP
#pragma omp threadprivate(_row, _col)
#endif

#ifndef __has_feature
#define __has_feature(x) 0
#endif

#if defined(__SANITIZE_THREAD__) || __has_feature(thread_sanitizer)
/* Some OpenMP runtimes do not expose barriers to ThreadSanitizer. */
extern void __tsan_acquire(void *addr);
extern void __tsan_release(void *addr);
#define VIEW3D_TSAN_ACQUIRE(addr) __tsan_acquire((void *)(addr))
#define VIEW3D_TSAN_RELEASE(addr) __tsan_release((void *)(addr))
#else
#define VIEW3D_TSAN_ACQUIRE(addr) ((void)0)
#define VIEW3D_TSAN_RELEASE(addr) ((void)0)
#endif

#define SPARSE_VF_THRESHOLD 5.0e-7

typedef struct view3d_sparse_stats {
  UX nAF0;
  UX nAFnO;
  UX nAFwO;
  UX nObstr;
  UX bins[5][6];
  U4 usedV1LIadapt;
  U4 usedVObs;
  U4 wastedVObs;
  U4 totPoly;
  U4 totVpt;
  IX failConverge;
} VIEW3D_SPARSE_STATS;

typedef struct sparsevf_entry {
  IX row;
  IX col;
  R8 value;
} SPARSEVF_ENTRY;

typedef struct sparsevf_context {
  SPARSEVF_ENTRY *entries;
  size_t count;
  size_t capacity;
  const R4 *area;
} SPARSEVF_CONTEXT;

static SPARSEVF_CONTEXT *_sparseVF = NULL;

static IX ProjectionDirectionWithScratch(SRFDAT3D *srf, SRFDATNM *srfN,
                                         SRFDATNM *srfM, IX *probableObstr,
                                         VFCTRL *vfCtrl, const IX *nRelS,
                                         const IX *mRelS);

static R8 ComputeUnobstructedAF(SRFDATNM *srfN, SRFDATNM *srfM,
                                R8 distNM, R8 minArea, VFCTRL *vfCtrl,
                                IX row, IX col)
{
  R8 AFnm;

  vfCtrl->method = 5;
  vfCtrl->failViewALI = 0;
  ViewMethod(srfN, srfM, distNM, vfCtrl);
  vfCtrl->epsAF = minArea * vfCtrl->epsAdap;
  AFnm = ViewUnobstructed(vfCtrl, row, col);
  if(vfCtrl->failViewALI) {
    vfCtrl->failConverge = 1;
  }
  return AFnm;
}

static R8 ComputeObstructedAF(SRFDAT3D *srf, SRFDATNM *srfN,
                              SRFDATNM *srfM, IX *probableObstr,
                              const IX *projectionObstr, IX nProjectionObstr,
                              VFCTRL *vfCtrl, const IX *nRelS,
                              const IX *mRelS, IX *maxSrfT, R8 minArea,
                              IX reverseProjection, IX *nUsedObstr)
{
  SRFDAT3X subs[5];
  SRFDATNM *srf1;
  SRFDATNM *srf2;
  IX savedPrjReverse = vfCtrl->prjReverse;
  IX direction;
  IX j, nSubSrf;
  R8 calcAF = 0.0;

  memcpy(probableObstr+1, projectionObstr+1,
         nProjectionObstr*sizeof(IX));
  vfCtrl->nProbObstr = nProjectionObstr;
  if(reverseProjection) {
    vfCtrl->prjReverse = !vfCtrl->prjReverse;
  }
  if(nRelS && mRelS) {
    direction = ProjectionDirectionWithScratch(srf, srfN, srfM,
                                                probableObstr, vfCtrl,
                                                nRelS, mRelS);
  } else {
    direction = ProjectionDirection(srf, srfN, srfM,
                                    probableObstr, vfCtrl);
  }
  vfCtrl->prjReverse = savedPrjReverse;
  if(direction > 0) {
    srf1 = srfN;
    srf2 = srfM;
  } else {
    srf1 = srfM;
    srf2 = srfN;
  }

  if(vfCtrl->nProbObstr > *maxSrfT) {
    Fre_V(vfCtrl->srfOT, 0, *maxSrfT, sizeof(SRFDAT3X),
          __FILE__, __LINE__);
    *maxSrfT = vfCtrl->nProbObstr + 4;
    vfCtrl->srfOT = Alc_V(0, *maxSrfT, sizeof(SRFDAT3X),
                          __FILE__, __LINE__);
  }
  CoordTrans3D(srf, srf1, srf2, probableObstr, vfCtrl);
  *nUsedObstr = vfCtrl->nProbObstr;
  if(!*nUsedObstr) {
    return 0.0;
  }

  nSubSrf = Subsurface(&vfCtrl->srf1T, subs);
  for(vfCtrl->failRecursion=j=0; j<nSubSrf; j++) {
    vfCtrl->epsAF = minArea * vfCtrl->epsAdap;
    if(subs[j].nv == 3) {
      calcAF += ViewTP(subs[j].v, subs[j].area, 0, vfCtrl);
    } else {
      calcAF += ViewRP(subs[j].v, subs[j].area, 0, vfCtrl);
    }
  }
  if(vfCtrl->failRecursion) {
    vfCtrl->failConverge = 1;
  }
  return calcAF * srf2->rc * srf2->rc;
}

static R8 ComputeBoundedObstructedAF(
    SRFDAT3D *srf, SRFDATNM *srfN, SRFDATNM *srfM,
    IX *probableObstr, const IX *projectionObstr, IX nProjectionObstr,
    VFCTRL *vfCtrl, const IX *nRelS, const IX *mRelS, IX *maxSrfT,
    R8 distNM, R8 minArea, IX row, IX col, IX *nUsedObstr)
{
  R8 AFnm;
  R8 upperAF;
  R8 retryTolerance;

  AFnm = ComputeObstructedAF(srf, srfN, srfM,
                             probableObstr, projectionObstr,
                             nProjectionObstr, vfCtrl, nRelS, mRelS,
                             maxSrfT, minArea, 0, nUsedObstr);
  upperAF = ComputeUnobstructedAF(srfN, srfM, distNM, minArea,
                                  vfCtrl, row, col);
  if(!(upperAF >= 0.0)) {
    upperAF = 0.0;
  } else if(upperAF > minArea) {
    upperAF = minArea;
  }
  if(!*nUsedObstr) {
    return upperAF;
  }

  /* Retry the opposite projection only after a material physical violation.
     This resolves false quadrature convergence without doubling normal work. */
  retryTolerance = MAX(minArea * vfCtrl->epsAdap, 1.0e-12);
  if(!(AFnm >= 0.0) || AFnm > upperAF + retryTolerance) {
    IX nRetryObstr;
    R8 retryAF = ComputeObstructedAF(
        srf, srfN, srfM, probableObstr, projectionObstr,
        nProjectionObstr, vfCtrl, nRelS, mRelS, maxSrfT, minArea,
        1, &nRetryObstr);
    if(nRetryObstr && retryAF >= 0.0) {
      AFnm = retryAF;
      *nUsedObstr = nRetryObstr;
    }
  }

  if(!(AFnm >= 0.0)) {
    AFnm = 0.0;
  } else if(AFnm > upperAF) {
    AFnm = upperAF;
  }
  vfCtrl->method = 5;
  return AFnm;
}

static IX SparseVFCompare(const void *a, const void *b)
{
  const SPARSEVF_ENTRY *ea = (const SPARSEVF_ENTRY *)a;
  const SPARSEVF_ENTRY *eb = (const SPARSEVF_ENTRY *)b;
  if(ea->row < eb->row) {
    return -1;
  }
  if(ea->row > eb->row) {
    return 1;
  }
  if(ea->col < eb->col) {
    return -1;
  }
  if(ea->col > eb->col) {
    return 1;
  }
  return 0;
}

static void SparseVFAdd(SPARSEVF_CONTEXT *ctx, IX row, IX col, R8 value)
{
  SPARSEVF_ENTRY *entries;
  size_t newCapacity;

  if(!(value >= SPARSE_VF_THRESHOLD)) {
    return;
  }
  if(ctx->count == ctx->capacity) {
    newCapacity = ctx->capacity ? 2 * ctx->capacity : 1024;
    entries = (SPARSEVF_ENTRY *)realloc(ctx->entries,
                                        newCapacity * sizeof(SPARSEVF_ENTRY));
    if(!entries) {
      error(3, __FILE__, __LINE__, "Failed to allocate sparse view factor entries");
    }
    ctx->entries = entries;
    ctx->capacity = newCapacity;
  }
  ctx->entries[ctx->count].row = row;
  ctx->entries[ctx->count].col = col;
  ctx->entries[ctx->count].value = value;
  ctx->count += 1;
}

static void SparseVFStorePairTo(SPARSEVF_CONTEXT *ctx, const R4 *area,
                                IX n, IX m, R8 AF)
{
  if(!ctx || !(AF > 0.0)) {
    return;
  }
  SparseVFAdd(ctx, n, m, AF / (R8)area[n]);
  SparseVFAdd(ctx, m, n, AF / (R8)area[m]);
}

static void SparseVFStorePair(IX n, IX m, R8 AF)
{
  if(!_sparseVF) {
    return;
  }
  SparseVFStorePairTo(_sparseVF, _sparseVF->area, n, m, AF);
}

static void SparseVFAppend(SPARSEVF_CONTEXT *dst, SPARSEVF_CONTEXT *src)
{
  SPARSEVF_ENTRY *entries;
  size_t newCapacity;

  if(src->count == 0) {
    return;
  }
  if(dst->count > (size_t)-1 - src->count) {
    error(3, __FILE__, __LINE__, "Sparse view factor entry count overflow");
  }
  if(dst->count + src->count > dst->capacity) {
    newCapacity = dst->capacity ? dst->capacity : 1024;
    while(newCapacity < dst->count + src->count) {
      if(newCapacity > (size_t)-1 / 2) {
        newCapacity = dst->count + src->count;
        break;
      }
      newCapacity *= 2;
    }
    entries = (SPARSEVF_ENTRY *)realloc(dst->entries,
                                        newCapacity * sizeof(SPARSEVF_ENTRY));
    if(!entries) {
      error(3, __FILE__, __LINE__, "Failed to allocate merged sparse entries");
    }
    dst->entries = entries;
    dst->capacity = newCapacity;
  }
  memcpy(dst->entries + dst->count, src->entries,
         src->count * sizeof(SPARSEVF_ENTRY));
  dst->count += src->count;
  free(src->entries);
  src->entries = NULL;
  src->count = 0;
  src->capacity = 0;
}

static void SparseVFWrite(SPARSEVF_CONTEXT *ctx, const I1 *fileName)
{
  FILE *vfout;
  size_t i;

  if(ctx->count > 1) {
    qsort(ctx->entries, ctx->count, sizeof(SPARSEVF_ENTRY), SparseVFCompare);
  }

  vfout = fopen(fileName, "w");
  if(!vfout) {
    error(3, __FILE__, __LINE__, "Cannot open sparse output file \"%s\"", fileName);
  }
  for(i=0; i<ctx->count; i++) {
    fprintf(vfout, "%d %d %.6f\n",
            ctx->entries[i].row, ctx->entries[i].col, ctx->entries[i].value);
  }
  fclose(vfout);
}

#ifdef _OPENMP
static IX View3DOpenMPDisabled(void)
{
  const I1 *value = getenv("VIEW3D_DISABLE_OPENMP");
  return value && strcmp(value, "1") == 0;
}

static IX View3DRequestedThreads(void)
{
  const I1 *value = getenv("VIEW3D_NUM_THREADS");
  IX nThreads;

  if(View3DOpenMPDisabled()) {
    return 1;
  }
  if(value && *value) {
    nThreads = atoi(value);
    return nThreads > 0 ? nThreads : 1;
  }
  nThreads = omp_get_max_threads();
  return nThreads > 0 ? nThreads : 1;
}
#endif

static void SparseStatsMerge(VIEW3D_SPARSE_STATS *dst,
                             const VIEW3D_SPARSE_STATS *src)
{
  IX i, j;

  dst->nAF0 += src->nAF0;
  dst->nAFnO += src->nAFnO;
  dst->nAFwO += src->nAFwO;
  dst->nObstr += src->nObstr;
  for(i=0; i<5; i++) {
    for(j=0; j<6; j++) {
      dst->bins[i][j] += src->bins[i][j];
    }
  }
  dst->usedV1LIadapt += src->usedV1LIadapt;
  dst->usedVObs += src->usedVObs;
  dst->wastedVObs += src->wastedVObs;
  dst->totPoly += src->totPoly;
  dst->totVpt += src->totVpt;
  if(src->failConverge) {
    dst->failConverge = 1;
  }
}

static void SparseStatsFromControl(VIEW3D_SPARSE_STATS *stats,
                                   const VFCTRL *vfCtrl)
{
  stats->usedV1LIadapt = vfCtrl->usedV1LIadapt;
  stats->usedVObs = vfCtrl->usedVObs;
  stats->wastedVObs = vfCtrl->wastedVObs;
  stats->totPoly = vfCtrl->totPoly;
  stats->totVpt = vfCtrl->totVpt;
  if(vfCtrl->failConverge) {
    stats->failConverge = 1;
  }
}

static void SparseStatsLog(const VIEW3D_SPARSE_STATS *stats)
{
  UX bins4fix;

  fprintf(_ulog, "\nSurface pairs where F(i,j) must be zero: %8u\n",
          stats->nAF0);
  fprintf(_ulog, "\nSurface pairs without obstructed views:  %8u\n",
          stats->nAFnO);
  bins4fix = stats->bins[0][5] + stats->bins[1][5] +
             stats->bins[2][5] + stats->bins[3][5];
  fprintf(_ulog, "   nd %7s %7s %7s %7s %7s\n",
          methods[0], methods[1], methods[2], methods[3], methods[4]);
  fprintf(_ulog, "    2 %7u %7u %7u %7u %7u direct\n",
          stats->bins[0][2], stats->bins[1][2], stats->bins[2][2],
          stats->bins[3][2], stats->bins[4][2]);
  fprintf(_ulog, "    3 %7u %7u %7u %7u\n",
          stats->bins[0][3], stats->bins[1][3],
          stats->bins[2][3], stats->bins[3][3]);
  fprintf(_ulog, "    4 %7u %7u %7u %7u\n",
          stats->bins[0][4], stats->bins[1][4],
          stats->bins[2][4], stats->bins[3][4]);
  fprintf(_ulog, "  fix %7u %7u %7u %7u %7u fixes\n",
          stats->bins[0][5], stats->bins[1][5], stats->bins[2][5],
          stats->bins[3][5], bins4fix);
  fprintf(_ulog, "Adaptive line integral evaluations used: %8lu\n",
          (unsigned long)stats->usedV1LIadapt);
  fprintf(_ulog, "\nSurface pairs with obstructed views:   %10u\n",
          stats->nAFwO);
  if(stats->nAFwO > 0) {
    fprintf(_ulog, "Average number of obstructions per pair:   %6.2f\n",
            (R8)stats->nObstr / (R8)stats->nAFwO);
    fprintf(_ulog, "Adaptive viewpoint evaluations used:   %10lu\n",
            (unsigned long)stats->usedVObs);
    fprintf(_ulog, "Adaptive viewpoint evaluations lost:   %10lu\n",
            (unsigned long)stats->wastedVObs);
    fprintf(_ulog, "Non-zero viewpoint evaluations:        %10lu\n",
            (unsigned long)stats->totVpt);
    if(stats->totVpt) {
      fprintf(_ulog, "Average number of polygons per viewpoint:  %6.2f\n\n",
              (R8)stats->totPoly / (R8)stats->totVpt);
    }
  }
}

static void View3DComputeSparseRow(SRFDAT3D *srf, const IX *base,
                                   const IX *possibleObstr, const R4 *area,
                                   VFCTRL *vfCtrl, IX *possibleObstrN,
                                   IX *probableObstr, IX *projectionObstr,
                                   IX *nRelS, IX *mRelS, IX *maxSrfT,
                                   SPARSEVF_CONTEXT *sparseCtx,
                                   VIEW3D_SPARSE_STATS *stats, IX n)
{
  IX m;
  IX nPossN;
  IX nProb;
  IX mayView;
  SRFDATNM srfN;
  SRFDATNM srfM;
  VECTOR3D vNM;
  R8 distNM;
  R8 minArea;

  _row = n;
  nPossN = vfCtrl->nPossObstr;
  memcpy(possibleObstrN+1, possibleObstr+1, nPossN*sizeof(IX));
  nPossN = OrientationTestN(srf, n, vfCtrl, possibleObstrN, nPossN);

  for(m=1; m<n; m++) {
    R8 AFnm = 0.0;
    _col = m;

    VECTOR((&srf[n].ctd), (&srf[m].ctd), (&vNM));
    distNM = VLEN((&vNM));
    if(distNM > vfCtrl->maxD) {
      continue;
    }

    minArea = MIN(srf[n].area, srf[m].area);
    mayView = SelfObstructionTest3D(srf+n, srf+m, &srfM);
    if(mayView) {
      mayView = SelfObstructionTest3D(srf+m, srf+n, &srfN);
    }
    if(mayView) {
      if(srfN.area * srfM.area == 0.0) {
        if(srfN.area + srfM.area == 0.0) {
          IntersectionTest(&srfN, &srfM);
          SelfObstructionClip(&srfN);
          SelfObstructionClip(&srfM);
        } else if(srfN.area == 0.0) {
          SelfObstructionClip(&srfN);
        } else if(srfM.area == 0.0) {
          SelfObstructionClip(&srfM);
        }
      }

      VECTOR((&srfN.ctd), (&srfM.ctd), (&vNM));
      distNM = VLEN((&vNM));
      if(distNM < 1.0e-5 * (srfN.rc + srfM.rc)) {
        error(3, __FILE__, __LINE__, "Surfaces have same centroids in View3D");
      }

      nProb = nPossN;
      memcpy(probableObstr+1, possibleObstrN+1, nProb*sizeof(IX));

      if(srfN.area < 1.0e-4*srf[n].area ||
         srfM.area < 1.0e-4*srf[m].area) {
        nProb = 0;
      }

      if(nProb) {
        nProb = ConeRadiusTest(srf, &srfN, &srfM,
                               vfCtrl, probableObstr, nProb, distNM);
      }
      if(nProb) {
        nProb = BoxTest(srf, &srfN, &srfM, vfCtrl, probableObstr, nProb);
      }
      if(nProb) {
        nProb = OrientationTestWithScratch(srf, &srfN, &srfM, vfCtrl,
                                           probableObstr, nProb,
                                           nRelS, mRelS);
      }
      vfCtrl->nProbObstr = nProb;

      {
        IX j, k=0;
        for(j=1; j<=nProb; j++) {
          if(probableObstr[j] != n && probableObstr[j] != m) {
            probableObstr[++k] = probableObstr[j];
          }
        }
        nProb = k;
      }
      vfCtrl->nProbObstr = nProb;

      if(nProb) {
        IX nUsedObstr;

        memcpy(projectionObstr+1, probableObstr+1, nProb*sizeof(IX));
        AFnm = ComputeBoundedObstructedAF(
            srf, &srfN, &srfM, probableObstr, projectionObstr, nProb,
            vfCtrl, nRelS, mRelS, maxSrfT, distNM, minArea, n, m,
            &nUsedObstr);

        if(!nUsedObstr) {
          if(vfCtrl->method < 5) {
            stats->bins[vfCtrl->method][vfCtrl->nEdgeDiv] += 1;
          }
          stats->nAFnO += 1;
        } else {
          stats->nObstr += nUsedObstr;
          stats->nAFwO += 1;
        }
      } else {
        AFnm = ComputeUnobstructedAF(&srfN, &srfM, distNM, minArea,
                                     vfCtrl, n, m);
        if(vfCtrl->method < 5) {
          stats->bins[vfCtrl->method][vfCtrl->nEdgeDiv] += 1;
        }
        stats->nAFnO += 1;
      }
    } else {
      AFnm = 0.0;
      stats->nAF0 += 1;
      vfCtrl->method = 6;
    }

    if(srf[n].area > srf[m].area) {
      if(AFnm < 1.0e-12 * srf[n].area) {
        AFnm = 0.0;
      }
    } else {
      if(AFnm < 1.0e-12 * srf[m].area) {
        AFnm = 0.0;
      }
    }

    SparseVFStorePairTo(sparseCtx, area, n, m, AFnm);
  }
}

#ifdef _OPENMP
static void View3DSparseParallel(SRFDAT3D *srf, const IX *base,
                                 IX *possibleObstr, const R4 *area,
                                 const I1 *fileName, VFCTRL *vfCtrl,
                                 IX requestedThreads)
{
  SPARSEVF_CONTEXT merged;
  SPARSEVF_CONTEXT *threadSparse;
  VIEW3D_SPARSE_STATS *threadStats;
  VIEW3D_SPARSE_STATS mergedStats;
  I1 *threadDone;
  IX nThreads = requestedThreads;
  IX t;

  memset(&merged, 0, sizeof(SPARSEVF_CONTEXT));
  memset(&mergedStats, 0, sizeof(VIEW3D_SPARSE_STATS));
  threadSparse = calloc(nThreads, sizeof(SPARSEVF_CONTEXT));
  threadStats = calloc(nThreads, sizeof(VIEW3D_SPARSE_STATS));
  threadDone = calloc(nThreads, sizeof(I1));
  if(!threadSparse || !threadStats || !threadDone) {
    error(3, __FILE__, __LINE__, "Failed to allocate OpenMP sparse contexts");
  }

  fprintf(stderr, "Using OpenMP direct sparse output with up to %d threads\n",
          nThreads);
  fprintf(_ulog, "Using OpenMP direct sparse output with up to %d threads\n",
          nThreads);
  InitViewMethod(vfCtrl);

#pragma omp parallel num_threads(nThreads)
  {
    IX tid = omp_get_thread_num();
    IX n;
    IX maxSrfT = 4;
    IX *possibleObstrN;
    IX *probableObstr;
    IX *projectionObstr;
    IX *nRelS;
    IX *mRelS;
    IX hadTmpMem;
    VFCTRL localCtrl = *vfCtrl;

    memset(&threadStats[tid], 0, sizeof(VIEW3D_SPARSE_STATS));
    localCtrl.srfOT = NULL;
    localCtrl.nProbObstr = 0;
    localCtrl.usedV1LIadapt = 0;
    localCtrl.failViewALI = 0;
    localCtrl.failRecursion = 0;
    localCtrl.wastedVObs = 0;
    localCtrl.usedVObs = 0;
    localCtrl.totPoly = 0;
    localCtrl.totVpt = 0;
    localCtrl.failConverge = 0;

    hadTmpMem = TmpVertMemInitialized();
    if(!hadTmpMem) {
      InitTmpVertMem();
    }
    InitPolygonMem(0, 0);
    ViewsInit(4, 1);

    possibleObstrN = Alc_V(1, vfCtrl->nAllSrf, sizeof(IX),
                           __FILE__, __LINE__);
    probableObstr = Alc_V(1, vfCtrl->nAllSrf, sizeof(IX),
                          __FILE__, __LINE__);
    projectionObstr = Alc_V(1, vfCtrl->nAllSrf, sizeof(IX),
                            __FILE__, __LINE__);
    nRelS = Alc_V(1, vfCtrl->nAllSrf, sizeof(IX), __FILE__, __LINE__);
    mRelS = Alc_V(1, vfCtrl->nAllSrf, sizeof(IX), __FILE__, __LINE__);
    localCtrl.srfOT = Alc_V(0, maxSrfT, sizeof(SRFDAT3X),
                            __FILE__, __LINE__);

#pragma omp for schedule(dynamic,1)
    for(n=1; n<=vfCtrl->nRadSrf; n++) {
      View3DComputeSparseRow(srf, base, possibleObstr, area, &localCtrl,
                             possibleObstrN, probableObstr, projectionObstr,
                             nRelS, mRelS, &maxSrfT,
                             &threadSparse[tid], &threadStats[tid], n);
    }

    SparseStatsFromControl(&threadStats[tid], &localCtrl);
    Fre_V(localCtrl.srfOT, 0, maxSrfT, sizeof(SRFDAT3X),
          __FILE__, __LINE__);
    Fre_V(probableObstr, 1, vfCtrl->nAllSrf, sizeof(IX),
          __FILE__, __LINE__);
    Fre_V(projectionObstr, 1, vfCtrl->nAllSrf, sizeof(IX),
          __FILE__, __LINE__);
    Fre_V(possibleObstrN, 1, vfCtrl->nAllSrf, sizeof(IX),
          __FILE__, __LINE__);
    Fre_V(mRelS, 1, vfCtrl->nAllSrf, sizeof(IX), __FILE__, __LINE__);
    Fre_V(nRelS, 1, vfCtrl->nAllSrf, sizeof(IX), __FILE__, __LINE__);
    ViewsInit(4, 0);
    if(tid != 0) {
      FreePolygonMem();
      if(!hadTmpMem) {
        FreeTmpVertMem();
      }
    }
    VIEW3D_TSAN_RELEASE(&threadDone[tid]);
  }

  for(t=0; t<nThreads; t++) {
    VIEW3D_TSAN_ACQUIRE(&threadDone[t]);
  }
  fputc('\n', stderr);
  for(t=0; t<nThreads; t++) {
    SparseStatsMerge(&mergedStats, &threadStats[t]);
    SparseVFAppend(&merged, &threadSparse[t]);
  }
  merged.area = area;
  SparseStatsLog(&mergedStats);
  if(mergedStats.failConverge) {
    error(1, __FILE__, __LINE__,
          "Some calculations did not converge, see VIEW3D.LOG");
  }

  fprintf(stderr, "Sorting and writing %lu sparse view factor entries\n",
          (unsigned long)merged.count);
  fprintf(_ulog, "Sorting and writing %lu sparse view factor entries\n",
          (unsigned long)merged.count);
  SparseVFWrite(&merged, fileName);
  free(merged.entries);
  free(threadDone);
  free(threadStats);
  free(threadSparse);
}
#endif

void View3DSparse(SRFDAT3D *srf, const IX *base, IX *possibleObstr,
                  const R4 *area, const I1 *fileName, VFCTRL *vfCtrl)
{
  SPARSEVF_CONTEXT ctx;
#ifdef _OPENMP
  IX nThreads = View3DRequestedThreads();

  if(nThreads > 1 && vfCtrl->nRadSrf > 1) {
    View3DSparseParallel(srf, base, possibleObstr, area, fileName,
                         vfCtrl, nThreads);
    return;
  }
#endif

  memset(&ctx, 0, sizeof(SPARSEVF_CONTEXT));
  ctx.area = area;
  _sparseVF = &ctx;

  View3D(srf, base, possibleObstr, NULL, vfCtrl);

  _sparseVF = NULL;
  fprintf(stderr, "Sorting and writing %lu sparse view factor entries\n",
          (unsigned long)ctx.count);
  fprintf(_ulog, "Sorting and writing %lu sparse view factor entries\n",
          (unsigned long)ctx.count);
  SparseVFWrite(&ctx, fileName);
  free(ctx.entries);
}

/***  View3D.c  **************************************************************/

/*  Driver function to compute view factors for 3-dimensional surfaces.  */

/*  The AF array is stored in triangular form:
 *  +--------+--------+--------+--------+----
 *  | [1][1] |   -    |   -    |   -    |  -
 *  +--------+--------+--------+--------+----
 *  | [2][1] | [2][2] |   -    |   -    |  -
 *  +--------+--------+--------+--------+----
 *  | [3][1] | [3][2] | [3][3] |   -    |  -
 *  +--------+--------+--------+--------+----
 *  | [4][1] | [4][2] | [4][3] | [4][4] |  -
 *  +--------+--------+--------+--------+----
 *  |  ...   |  ...   |  ...   |  ...   | ...
 */

void View3D(SRFDAT3D *srf, const IX *base, IX *possibleObstr,
            R8 **AF, VFCTRL *vfCtrl)
/* srf    - surface / vertex data for all surfaces
 * base   - base surface numbers
 * possibleObstr - list of possible view obstructing surfaces
 * AF     - array of Area * F values
 * vfCtrl - control values consolitated into structure
 */
{
  IX n;  /* row */
  IX m;  /* column */
  IX n1=1, nn;     /* first and last rows */
  IX m1=1, mm;     /* first and last columns */
  IX *maskSrf;     /* list of mask and null surfaces */
  IX *possibleObstrN;  /* list of possible obstructions rel. to N */
  IX *probableObstr;   /* list of probable obstructions */
  IX *projectionObstr; /* probable obstructions before direction filtering */
  IX nPossN;       /* number of possible obstructions rel. to N */
  IX nProb;        /* number of probable obstructions */
  IX mayView;      /* true if surfaces may view each other */
  SRFDATNM srfN;   /* row N surface */
  SRFDATNM srfM;   /* column M surface */
  VECTOR3D vNM;    /* vector between centroids of srfN and srfM */
  R8 distNM;       /* distance between centroids of srfN and srfM */
  R8 minArea;      /* area of smaller surface */
  UX nAF0=0;       /* number of AF which must equal 0 */
  UX nAFnO=0;      /* number of AF without obstructing surfaces */
  UX nAFwO=0;      /* number of AF with obstructing surfaces */
  UX nObstr=0;     /* total number of obstructions considered */
  UX **bins;       /* for statistical summary */
  R8 nAFtot=1;     /* total number of view factors to compute */
  IX maxSrfT=4;    /* max number of participating (transformed) surfaces */

  if(!AF && vfCtrl->nMaskSrf) {
    error(3, __FILE__, __LINE__,
          "Sparse direct View3D path does not support mask/null surfaces");
  }

  maxSrfT = vfCtrl->nPossObstr + 1;
  nn = vfCtrl->nRadSrf;
  if(nn>1) {
    nAFtot = (R8)((nn-1)*nn); /* bug: this does not produce the right answer for large nn*/
  }
  if(vfCtrl->row > 0) {
    n1 = nn = vfCtrl->row;   /* can process a single row of view factors, */
    if(vfCtrl->col > 0) {
      m1 = vfCtrl->col;      /* or a single view factor, */
    }
  }

  ViewsInit(4, 1);  /* initialize Gaussian integration coefficients */
  InitViewMethod(vfCtrl);

  possibleObstrN = Alc_V(1, vfCtrl->nAllSrf, sizeof(IX), __FILE__, __LINE__);
  probableObstr = Alc_V(1, vfCtrl->nAllSrf, sizeof(IX), __FILE__, __LINE__);
  projectionObstr = Alc_V(1, vfCtrl->nAllSrf, sizeof(IX), __FILE__, __LINE__);

  vfCtrl->srfOT = Alc_V(0, maxSrfT, sizeof(SRFDAT3X), __FILE__, __LINE__);
  bins = Alc_MC(0, 4, 1, 5, sizeof(UX), __FILE__, __LINE__);
  vfCtrl->failConverge = 0;

  if(vfCtrl->nMaskSrf) { /* pre-process view masking surfaces */
    maskSrf = Alc_V(1, vfCtrl->nMaskSrf, sizeof(IX), __FILE__, __LINE__);
    for(m=1,n=vfCtrl->nRadSrf; n; n--) { /* set mask list */
      if(srf[n].type == MASK || srf[n].type == NULS) {
        maskSrf[m++] = n;
      }
    }
    DumpOS("Mask and Null surfaces:", vfCtrl->nMaskSrf, maskSrf);

    for(n=n1; n<=nn; n++) {
      if(vfCtrl->col) {
        mm = m1 + 1;
      } else {
        mm = n;
      }
      for(m=m1; m<mm; m++) { /* set all AF involving mask/null */
        if(srf[n].type == MASK || srf[n].type == NULS) {
          if(base[n] == m) {
            AF[n][m] = srf[n].area;
          } else {
            AF[n][m] = 0.0;
          }
        } else if(srf[m].type == MASK || srf[m].type == NULS) {
          AF[n][m] = 0.0;
        } else {
          AF[n][m] = -1.0;     /* set AF flag values */
        }
      }
    }
  }

  for(n=n1; n<=nn; n++) {  /* process AF values for row N */
    _row = n;
    if(vfCtrl->row == 0) { /* progress display - all surfaces */
      /*R8 pctDone = 100 * (R8)((n-1)*n) / nAFtot;*/
      R8 pctDone = 100 * (R8)(n-1)/(nn-1)*n/nn;
      fprintf(stderr, "\rSurface: %d; ~ %.1f %% complete", _row, pctDone);
    }
    if(AF) {
      AF[n][n] = 0.0;
    }
    nPossN = vfCtrl->nPossObstr;  /* remove obstructions behind N */
    memcpy(possibleObstrN+1, possibleObstr+1, nPossN*sizeof(IX));
    nPossN = OrientationTestN(srf, n, vfCtrl, possibleObstrN, nPossN);
    if(vfCtrl->col) { /* set column limits */
      mm = m1 + 1;
    } else if(vfCtrl->row > 0) {
      mm = vfCtrl->nRadSrf + 1;
    } else {
      mm = n;
    }

    for(m=m1; m<mm; m++) { /* compute view factor: row N, columns M */
      R8 AFnm = 0.0;
      if(AF && vfCtrl->nMaskSrf && AF[n][m] >= 0.0) {
        continue;
      }
      if(m == n) {
        continue;
      }
      _col = m;
      if(vfCtrl->row > 0 && vfCtrl->col == 0) { /* progress display - single surface */
        //fprintf(stderr, "\rSurface %d to surface %d", _row, _col);
      }
      if(_list>0 && vfCtrl->row) {
        fprintf(_ulog, "*ROW %d, COL %d\n", _row, _col);
      }
      if(vfCtrl->col) {
        DumpSrf3D("  srf", srf+_row);
        DumpSrf3D("  srf", srf+_col);
        fflush(_ulog);
      }

      VECTOR((&srf[n].ctd), (&srf[m].ctd), (&vNM));
      distNM = VLEN((&vNM));
      if (distNM > vfCtrl->maxD) {
         continue;
      }

      minArea = MIN(srf[n].area, srf[m].area);
      mayView = SelfObstructionTest3D(srf+n, srf+m, &srfM);
      if(mayView) {
        mayView = SelfObstructionTest3D(srf+m, srf+n, &srfN);
      }
      if(mayView) {
        if(srfN.area * srfM.area == 0.0) { /* must clip one or both surfces */
          if(srfN.area + srfM.area == 0.0) {
            IntersectionTest(&srfN, &srfM);  /* check invalid geometry */
            SelfObstructionClip(&srfN);
            SelfObstructionClip(&srfM);
          } else if(srfN.area == 0.0) {
            SelfObstructionClip(&srfN);
          } else if(srfM.area == 0.0) {
            SelfObstructionClip(&srfM);
          }
        }
        if(vfCtrl->col) {
          DumpSrfNM("srfN", &srfN);
          DumpSrfNM("srfM", &srfM);
          fflush(_ulog);
        }
        VECTOR((&srfN.ctd), (&srfM.ctd), (&vNM));
        distNM = VLEN((&vNM));
        if(distNM < 1.0e-5 * (srfN.rc + srfM.rc)) {
        error(3,__FILE__,__LINE__,"Surfaces have same centroids in View3D");
        }

        nProb = nPossN;
        memcpy(probableObstr+1, possibleObstrN+1, nProb*sizeof(IX));

        /* special test for extreme clipping; clipped surface amost
           in the plane of the other surface.  */
        if(srfN.area < 1.0e-4*srf[n].area ||
           srfM.area < 1.0e-4*srf[m].area) {
          nProb = 0;
          if(vfCtrl->col) {
            fprintf(_ulog, "Extreme Clipping\n");
          }
        }

        if(nProb) {
          nProb = ConeRadiusTest(srf, &srfN, &srfM,
                                 vfCtrl, probableObstr, nProb, distNM);
        }
        //DumpOS(" Rad LOS:", nProb, probableObstr);

        if(nProb) {
          nProb = BoxTest(srf, &srfN, &srfM, vfCtrl, probableObstr, nProb);
        }
        //DumpOS(" Box LOS:", nProb, probableObstr);

        if(nProb) {  /* test/set obstruction orientations */
          nProb = OrientationTest(srf, &srfN, &srfM,
                                  vfCtrl, probableObstr, nProb);
        }
        //DumpOS(" Orn LOS:", nProb, probableObstr);

        if(vfCtrl->nMaskSrf) { /* add masking surfaces */
          nProb = AddMaskSrf(srf, &srfN, &srfM, maskSrf, base,
                             vfCtrl, probableObstr, nProb);
        }
        vfCtrl->nProbObstr = nProb;

        {
          IX j, k=0;
          for(j=1; j<=nProb; j++) {
            if(probableObstr[j] != _row && probableObstr[j] != _col) {
              probableObstr[++k] = probableObstr[j];
            }
          }
          nProb = k;
        }
        vfCtrl->nProbObstr = nProb;
        //DumpOS(" Msk LOS:", nProb, probableObstr);

        if(nProb) {   /*** obstructed view factors ***/
          IX nUsedObstr;

          memcpy(projectionObstr+1, probableObstr+1, nProb*sizeof(IX));
          AFnm = ComputeBoundedObstructedAF(
              srf, &srfN, &srfM, probableObstr, projectionObstr, nProb,
              vfCtrl, NULL, NULL, &maxSrfT, distNM, minArea, _row, _col,
              &nUsedObstr);

          if(!nUsedObstr) {
            if(vfCtrl->method < 5) {
              bins[vfCtrl->method][vfCtrl->nEdgeDiv] += 1;
            }
            nAFnO += 1;
          } else {
            nObstr += nUsedObstr;
            nAFwO += 1;
          }
        } else {                    /*** unobstructed view factors ***/
          AFnm = ComputeUnobstructedAF(&srfN, &srfM, distNM, minArea,
                                       vfCtrl, _row, _col);
          if(vfCtrl->method<5) { // ???
            bins[vfCtrl->method][vfCtrl->nEdgeDiv] += 1;   /* count edge divisions */
          }
          nAFnO += 1;
        }
      } else {         /* view not possible */
        AFnm = 0.0;
        nAF0 += 1;
        vfCtrl->method = 6;
      }

      if(srf[n].area > srf[m].area) { /* remove very small values */
        if(AFnm < 1.0e-12 * srf[n].area) {
          AFnm = 0.0;
        }
      } else {
        if(AFnm < 1.0e-12 * srf[m].area) {
          AFnm = 0.0;
        }
      }

      if(AF) {
        AF[n][m] = AFnm;
      } else {
        SparseVFStorePair(n, m, AFnm);
      }

      if(_list>0 && vfCtrl->row) {
        fprintf(_ulog, " AF(%d,%d): %.7e %.7e %.7e %s\n", _row, _col,
                AFnm, AFnm / srf[n].area, AFnm / srf[m].area,
                methods[vfCtrl->method]);
        fflush(_ulog);
      }

    }  /* end of element M of row N */

  }  /* end of row N */
  fputc('\n', stderr);

  fprintf(_ulog, "\nSurface pairs where F(i,j) must be zero: %8u\n", nAF0);
  fprintf(_ulog, "\nSurface pairs without obstructed views:  %8u\n", nAFnO);
  bins[4][5] = bins[0][5] + bins[1][5] + bins[2][5] + bins[3][5];
  fprintf(_ulog, "   nd %7s %7s %7s %7s %7s\n",
          methods[0], methods[1], methods[2], methods[3], methods[4]);
  fprintf(_ulog, "    2 %7u %7u %7u %7u %7u direct\n",
          bins[0][2], bins[1][2], bins[2][2], bins[3][2], bins[4][2]);
  fprintf(_ulog, "    3 %7u %7u %7u %7u\n",
          bins[0][3], bins[1][3], bins[2][3], bins[3][3]);
  fprintf(_ulog, "    4 %7u %7u %7u %7u\n",
          bins[0][4], bins[1][4], bins[2][4], bins[3][4]);
  fprintf(_ulog, "  fix %7u %7u %7u %7u %7u fixes\n",
          bins[0][5], bins[1][5], bins[2][5], bins[3][5], bins[4][5]);
  ViewsInit(4, 0);
  fprintf(_ulog, "Adaptive line integral evaluations used: %8lu\n",
          (unsigned long)vfCtrl->usedV1LIadapt);
  fprintf(_ulog, "\nSurface pairs with obstructed views:   %10u\n", nAFwO);
  if(nAFwO>0) {
    fprintf(_ulog, "Average number of obstructions per pair:   %6.2f\n",
            (R8)nObstr / (R8)nAFwO);
    fprintf(_ulog, "Adaptive viewpoint evaluations used:   %10lu\n",
            (unsigned long)vfCtrl->usedVObs);
    fprintf(_ulog, "Adaptive viewpoint evaluations lost:   %10lu\n",
            (unsigned long)vfCtrl->wastedVObs);
    fprintf(_ulog, "Non-zero viewpoint evaluations:        %10lu\n",
            (unsigned long)vfCtrl->totVpt);
    /***fprintf(_ulog, "Number of 1AI point-polygon evaluations: %8u\n",
      vfCtrl->totPoly);***/
    fprintf(_ulog, "Average number of polygons per viewpoint:  %6.2f\n\n",
            (R8)vfCtrl->totPoly / (R8)vfCtrl->totVpt);
  }

  if(vfCtrl->failConverge) {
    error(1, __FILE__, __LINE__, "Some calculations did not converge, see VIEW3D.LOG");
  }

#ifdef DEBUG
  MemRem("After View3D() calculations");
#endif
  if(vfCtrl->nMaskSrf) {
    Fre_V(maskSrf, 1, vfCtrl->nMaskSrf, sizeof(IX), __FILE__, __LINE__);
  }
  Fre_MC(bins, 0, 4, 1, 5, sizeof(IX), __FILE__, __LINE__);
  Fre_V(vfCtrl->srfOT, 0, maxSrfT, sizeof(SRFDAT3X), __FILE__, __LINE__);
  Fre_V(projectionObstr, 1, vfCtrl->nAllSrf, sizeof(IX), __FILE__, __LINE__);
  Fre_V(probableObstr, 1, vfCtrl->nAllSrf, sizeof(IX), __FILE__, __LINE__);
  Fre_V(possibleObstrN, 1, vfCtrl->nAllSrf, sizeof(IX), __FILE__, __LINE__);

}  /* end of View3D */

/***  ProjectionDirection.c  *************************************************/

/*  Set direction of projection of obstruction shadows.
 *  Direction will be from surface 1 to surface 2.
 *  Want surface 2 large and distance from surface 2
 *  to obstructions to be small.
 *  Return direction indicator: 1 = N to M, -1 = M to N.
 */

static IX ProjectionRelN(SRFDAT3D *srf, const IX *nRelS, IX k)
{
  return nRelS ? nRelS[k] : srf[k].NrelS;
}

static IX ProjectionRelM(SRFDAT3D *srf, const IX *mRelS, IX k)
{
  return mRelS ? mRelS[k] : srf[k].MrelS;
}

static IX ProjectionDirectionCore(SRFDAT3D *srf, SRFDATNM *srfN,
                                  SRFDATNM *srfM, IX *probableObstr,
                                  VFCTRL *vfCtrl, const IX *nRelS,
                                  const IX *mRelS)
/* srf  - data for all surfaces.
 * srfN - data for surface N.
 * srfM - data for surface M.
 * probableObstr  - list of probable obstructing surfaces (input and revised for output).
 * vfCtrl - computation controls.
 * nRelS/mRelS - optional scratch arrays for orientation relative to S.
 */
{
  IX j, k;   /* surface number */
  VECTOR3D v;
  R8 sdtoN, sdtoM; /* minimum distances from obstruction to N and M */
  IX direction=0;  /* 1 = N is surface 1; -1 = M is surface 1 */

#ifdef DEBUG
  fprintf(_ulog, "ProjectionDirection:\n");
#endif

#ifdef XXX
  if(fabs(srfN->rc - srfM->rc) > 0.002*(srfN->rc + srfM->rc))
    if(srfN->rc <= srfM->rc)    old code
        direction = 1;
    else
      direction = -1;
  this is worse for OVERHANG.VS3
    #endif
    #ifdef XXX  // this great idea doesn't seem to work well
      if(srfM->rc > 10.0 * srfN->rc)  // 2005/11/06
      direction = 1;
  if(srfN->rc > 10.0 * srfM->rc)
    direction = -1;
#endif

  if(direction == 0) {
    /* determine distances from centroid of K to centroids of N & M */
    sdtoM = sdtoN = 1.0e9;
    for(j=1; j<=vfCtrl->nProbObstr; j++) {
      R8 dist;
      k = probableObstr[j];
      if(ProjectionRelN(srf, nRelS, k) >= 0) {
        VECTOR((&srfN->ctd), (&srf[k].ctd), (&v));
        dist = VDOT((&v), (&v));
        if(dist<sdtoN) {
          sdtoN = dist;
        }
      }
      if(ProjectionRelM(srf, mRelS, k) >= 0) {
        VECTOR((&srfM->ctd), (&srf[k].ctd), (&v));
        dist = VDOT((&v), (&v));
        if(dist<sdtoM) {
          sdtoM = dist;
        }
      }
    }
    sdtoN = sqrt(sdtoN);
    sdtoM = sqrt(sdtoM);
#ifdef DEBUG
    fprintf(_ulog, " min dist to srf %d: %e\n", srfN->nr, sdtoN);
    fprintf(_ulog, " min dist to srf %d: %e\n", srfM->nr, sdtoM);
#endif

    /* direction based on distances and areas of N & M */
    if(fabs(sdtoN - sdtoM) > 0.002*(sdtoN + sdtoM)) {
      if(sdtoN < sdtoM) {
        direction = -1;
      }
      if(sdtoN > sdtoM) {
        direction = 1;
      }
    }

#ifdef DEBUG
    fprintf(_ulog, " sdtoN %e, sdtoM %e, dir %d\n",
            sdtoN, sdtoM, direction);
#endif
  }

  if(!direction) { /* direction based on number of obstructions */
    IX nosN=0, nosM=0;   /* number of surfaces facing N or M */
    for(j=1; j<=vfCtrl->nProbObstr; j++) {
      k = probableObstr[j];
      if(ProjectionRelN(srf, nRelS, k) >= 0) {
        nosN++;
      }
      if(ProjectionRelM(srf, mRelS, k) >= 0) {
        nosM++;
      }
    }
    if(nosN > nosM) {
      direction = +1;
    } else {
      direction = -1;
    }
  }

#ifdef DEBUG
  fprintf(_ulog, " rcN %e, rcM %e, dir %d, pdir %d\n",
          srfN->rc, srfM->rc, direction, vfCtrl->prjReverse);
#endif

  if(vfCtrl->prjReverse) {     /* direction reversal parameter */
    direction *= -1;
  }

  k = 0;         /* eliminate probableObstr surfaces facing wrong direction */
  if(direction > 0) { /* projections from N toward M */
    for(j=1; j<=vfCtrl->nProbObstr; j++) {
      if(ProjectionRelM(srf, mRelS, probableObstr[j]) >= 0) {
        probableObstr[++k] = probableObstr[j];
      }
    }
  }
  if(direction < 0) { /* projections from M toward N */
    for(j=1; j<=vfCtrl->nProbObstr; j++) {
      if(ProjectionRelN(srf, nRelS, probableObstr[j]) >= 0) {
        probableObstr[++k] = probableObstr[j];
      }
    }
  }
  vfCtrl->nProbObstr = k;

  return direction;

}  /*  end of ProjectionDirectionCore  */

IX ProjectionDirection(SRFDAT3D *srf, SRFDATNM *srfN, SRFDATNM *srfM,
                       IX *probableObstr, VFCTRL *vfCtrl)
{
  return ProjectionDirectionCore(srf, srfN, srfM, probableObstr, vfCtrl,
                                 NULL, NULL);
}

static IX ProjectionDirectionWithScratch(SRFDAT3D *srf, SRFDATNM *srfN,
                                         SRFDATNM *srfM, IX *probableObstr,
                                         VFCTRL *vfCtrl, const IX *nRelS,
                                         const IX *mRelS)
{
  return ProjectionDirectionCore(srf, srfN, srfM, probableObstr, vfCtrl,
                                 nRelS, mRelS);
}

/***  ViewMethod.c  **********************************************************/

/*  Determine method to compute unobstructed view factor.  */

void ViewMethod(SRFDATNM *srfN, SRFDATNM *srfM, R8 distNM, VFCTRL *vfCtrl)
{
  SRFDATNM *srf1;  /* pointer to surface 1 (smaller surface) */
  SRFDATNM *srf2;  /* pointer to surface 2 */

  if(srfN->rc >= srfM->rc) {
    srf1 = srfM;
    srf2 = srfN;
  } else {
    srf1 = srfN;
    srf2 = srfM;
  }
  memcpy(&vfCtrl->srf1T, srf1, sizeof(SRFDAT3X));
  memcpy(&vfCtrl->srf2T, srf2, sizeof(SRFDAT3X));

  vfCtrl->rcRatio = srf2->rc / srf1->rc;
  vfCtrl->relSep = distNM / (srf1->rc + srf2->rc);

  vfCtrl->method = UNK;
  if(vfCtrl->rcRatio > 4) {
    if(srf1->shape) {
      R8 relDot = VDOTW((&srf1->ctd), (&srf2->dc));
      if(vfCtrl->rcRatio > 10.0f &&
         (vfCtrl->relSep > _sai10 || relDot > 2.0*srf1->rc)) {
        vfCtrl->method = SAI;
      } else if(vfCtrl->relSep > _sai4 || relDot > 2.0*srf1->rc) {
        vfCtrl->method = SAI;
      }
    }
    if(vfCtrl->method==UNK && vfCtrl->relSep > _sli4) {
      vfCtrl->method = SLI;
    }
  }
  if(vfCtrl->method==UNK && vfCtrl->relSep > _dai1
     && srf1->shape && srf2->shape) {
    vfCtrl->method = DAI;
  }
  if(vfCtrl->method==UNK && vfCtrl->relSep > _sli1) {
    vfCtrl->method = SLI;
  }
  if(vfCtrl->method==SLI && vfCtrl->epsAdap < 0.5e-6) {
    vfCtrl->method = ALI;
  }
  if(vfCtrl->method==UNK) {
    vfCtrl->method = ALI;
  }

  if(vfCtrl->col) {
    fprintf(_ulog, "ViewMethod %s; R-ratio %.3f, A-ratio %.3f, relSep %.4f, vertices %d %d\n",
            methods[vfCtrl->method], vfCtrl->rcRatio, srf2->area / srf1->area,
            vfCtrl->relSep, srf1->nv, srf2->nv);
  }

}  /* end ViewMethod */

/***  InitViewMethod.c  ******************************************************/

/*  Initialize ViewMethod() coefficients.  */

void InitViewMethod(VFCTRL *vfCtrl)
{
  if(vfCtrl->epsAdap < 0.99e-7) {
    _sli4 = 0.7f;
    _sai4 = 1.5f;
    _sai10 = 1.8f;
    _dai1 = 3.0f;
    _sli1 = 3.0f;
  } else if(vfCtrl->epsAdap < 0.99e-6) {
    _sli4 = 0.5f;
    _sai4 = 1.2f;
    _sai10 = 1.2f;
    _dai1 = 2.3f;
    _sli1 = 2.2f;
  } else if(vfCtrl->epsAdap < 0.99e-5) {
    _sli4 = 0.45f;
    _sai4 = 1.1f;
    _sai10 = 1.0f;
    _dai1 = 1.7f;
    _sli1 = 1.5f;
  } else if(vfCtrl->epsAdap < 0.99e-4) {
    _sli4 = 0.4f;
    _sai4 = 1.0f;
    _sai10 = 0.8f;
    _dai1 = 1.3f;
    _sli1 = 0.9f;
  } else {
    _sli4 = 0.3f;
    _sai4 = 0.9f;
    _sai10 = 0.6f;
    _dai1 = 1.0f;
    _sli1 = 0.6f;
  }

}  /* end InitViewMethod */
