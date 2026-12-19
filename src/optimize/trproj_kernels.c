/* This file is part of crest.
 * SPDX-Identifier: LGPL-3.0-or-later
 *
 * Projection of six vectors out of a packed symmetric matrix,
 *
 *     A := (1 - B B') A (1 - B B'),     A packed upper, B n x 6,
 *
 * with the bits of dsyprj (optimize_maths.f90) when that routine runs on
 * OpenBLAS 0.3.x with one thread.  dsyprj expands A to a full square, calls
 * dsymm and three times dgemm and makes two passes over the packed matrix:
 * about 23 n**2 doubles move through memory.  Here the same numbers come out
 * of one read pass and one update pass over the packed matrix (1.5 n**2
 * doubles), with nothing larger than a few vectors in between.  When several
 * optimizations run side by side and no longer fit into the cache together,
 * that memory traffic is what the projection costs.
 *
 * What has to be reproduced (level3.c and the dgemm kernels of OpenBLAS):
 *
 *   W = A B         (dsymm)   W(i,k) = sum_l A(i,l) B(l,k)
 *   X = W B'        (dgemm)   X(i,j) = sum_k W(i,k) B(j,k)
 *   A(i,j) := (A(i,j) - X(i,j)) - X(j,i)          for j <= i
 *   T = X' B        (dgemm)   T(i,k) = sum_l X(l,i) B(l,k)
 *   Y = B T'        (dgemm)   Y(i,j) = sum_k B(i,k) T(j,k)
 *   A(i,j) := A(i,j) + Y(i,j)
 *
 * - A sum over the long index l (W and T) is a chain of fused
 *   multiply-adds in the order of l, started from zero, for one block of l
 *   after the other; the blocks are added in turn to the result, which starts
 *   as +0.  The blocks follow from the length n, GEMM_Q and GEMM_UNROLL_M of
 *   the kernel family (blocks() below is the loop of level3.c).
 * - A sum over the six k (X and Y) is such a chain as well, with these
 *   exceptions in the AVX-512 kernel (dgemm_kernel_16x2_skylakex.c): it takes
 *   the rows 16 at a time and the rest in groups of 8, 4, 2 and 1, the
 *   columns 12 at a time and the rest in smaller groups; with 12 columns
 *   the groups of 4 rows keep two partial sums (even and odd k) and the
 *   groups of 2 and 1 rows four (k = 0..3 one product each, added as
 *   (p0+p1)+(p2+p3), then k = 4, 5 in turn).  Below 100**3 multiplications
 *   OpenBLAS uses other kernels on AVX-512 machines ("small matrix"): plain
 *   chains for X and Y, without the final addition to +0; for T (transposed
 *   first factor, 32 <= n <= 200) a vectorized dot product, which is not
 *   reproduced here: the routine then declines.
 * - The Haswell/Zen kernel (dgemm_kernel_4x8_haswell.S) has plain chains
 *   everywhere and no small matrix kernels.
 *
 * None of this is taken on trust: the caller (dsyprj) compares both routines
 * on a matrix of random numbers for every size before it uses this one, and
 * _bench/trproj has the program that compared all sizes up to 1300 on both
 * kernel families.  The routine declines (returns 0) for other kernel
 * families, other BLAS libraries and more than one BLAS thread.
 */
#ifndef TRPROJ_BODY

#if defined(__x86_64__) && defined(__GNUC__)

#pragma GCC optimize ("O3", "fp-contract=off", "no-math-errno", "no-trapping-math")
#pragma GCC diagnostic ignored "-Wpsabi"

#include <immintrin.h>
#include <stdlib.h>
#include <string.h>

extern char *gotoblas_corename (void) __attribute__ ((weak));
extern char *openblas_get_corename (void) __attribute__ ((weak));
extern int openblas_get_num_threads (void) __attribute__ ((weak));

enum { SEQ = 0, EVENODD = 1, QUAD = 2 };

#ifdef TRPROJ_TIME
/* test builds: time stamp counter ticks of the set-up and the three passes */
unsigned long long crest_syprj6_ticks[8];
#define TICK(k) (crest_syprj6_ticks[k] += __rdtsc () - tick0, tick0 = __rdtsc ())
#define TICK0 unsigned long long tick0 = __rdtsc ()
#else
#define TICK(k) ((void) 0)
#define TICK0 ((void) 0)
#endif

/* Work space.  "By rows": x[8*r + k], one cache line per row.  "By blocks":
   the rows in groups of the vector length VL, NB vectors per group, the
   element v of row r at x[((r/VL)*NB + v)*VL + r%VL]; a loop over the rows
   then needs one pointer for all NB vectors.  */
typedef struct
{
  int n;
  double zadd;         /* X and Y: +0 where the kernel adds the sum to a zeroed
                          result (-0 becomes +0), -0 where it stores the sum */
  const char *start;   /* start[l] != 0: l is the first index of a block */
  const int *bstart;   /* the same as a list, closed by n */
  int nblk;
  const char *rowkind; /* kind of the row group of every row (X and Y) */
  int nplain;          /* the rows from nplain on are not of the kind SEQ */
  int n12;             /* columns below n12 are in groups of 12 */
  double *br;          /* B by rows */
  double *wr;          /* W by rows */
  double *u;           /* B, W and T by blocks: 18 vectors per group */
  double *acc;         /* by blocks, 6 vectors: the chains of W */
} prj;

/* the blocks of the long index: first indices (level3.c) */
static int
blocks (int k, int q, int um, char *start, int *bstart)
{
  int nblk = 0;
  memset (start, 0, (size_t) k + 1);
  for (int ls = 0; ls < k;)
    {
      int min_l = k - ls;
      start[ls] = 1;
      bstart[nblk++] = ls;
      if (min_l >= 2 * q)
        min_l = q;
      else if (min_l > q)
        min_l = ((min_l / 2 + um - 1) / um) * um;
      ls += min_l;
    }
  bstart[nblk] = k;
  return nblk;
}

#define FMA_T __attribute__ ((target ("fma")))

/* sum_k a[k*sa] * b[k*sb] of one element of X or Y */
FMA_T static inline double
elem (int kind, double zadd, const double *a, long sa, const double *b,
      long sb)
{
  double s;
  if (kind == EVENODD)
    {
      double e = __builtin_fma (a[0], b[0], 0.0);
      double o = __builtin_fma (a[sa], b[sb], 0.0);
      e = __builtin_fma (a[2 * sa], b[2 * sb], e);
      o = __builtin_fma (a[3 * sa], b[3 * sb], o);
      e = __builtin_fma (a[4 * sa], b[4 * sb], e);
      o = __builtin_fma (a[5 * sa], b[5 * sb], o);
      s = o + e;
    }
  else if (kind == QUAD)
    {
      double p0 = __builtin_fma (a[0], b[0], 0.0);
      double p1 = __builtin_fma (a[sa], b[sb], 0.0);
      double p2 = __builtin_fma (a[2 * sa], b[2 * sb], 0.0);
      double p3 = __builtin_fma (a[3 * sa], b[3 * sb], 0.0);
      s = (p3 + p2) + (p1 + p0);
      s = __builtin_fma (a[4 * sa], b[4 * sb], s);
      s = __builtin_fma (a[5 * sa], b[5 * sb], s);
    }
  else
    {
      s = 0.0;
      for (int k = 0; k < 6; k++)
        s = __builtin_fma (a[k * sa], b[k * sb], s);
    }
  return s + zadd;
}

/* kind of the element in row i and column j of X or Y */
static inline int
kind_of (const prj *p, int i, int j)
{
  return j < p->n12 ? p->rowkind[i] : SEQ;
}

#define NU 18
#define INLINE static inline __attribute__ ((always_inline))

#define TRPROJ_BODY
#define VL 8
#define VD __m512d
#define VZERO _mm512_setzero_pd ()
#define VSET1(x) _mm512_set1_pd (x)
#define VLOAD(p) _mm512_loadu_pd (p)
#define VSTORE(p, v) _mm512_storeu_pd (p, v)
#define VFMA(a, b, c) _mm512_fmadd_pd (a, b, c)
#define VADD(a, b) _mm512_add_pd (a, b)
#define VSUB(a, b) _mm512_sub_pd (a, b)
#define FN(x) x##_avx512
#define TARGET __attribute__ ((target ("avx512f,avx512dq,avx512vl,fma,prefer-vector-width=512")))
#include "trproj_kernels.c"
#undef VL
#undef VD
#undef VZERO
#undef VSET1
#undef VLOAD
#undef VSTORE
#undef VFMA
#undef VADD
#undef VSUB
#undef FN
#undef TARGET
#define VL 4
#define VD __m256d
#define VZERO _mm256_setzero_pd ()
#define VSET1(x) _mm256_set1_pd (x)
#define VLOAD(p) _mm256_loadu_pd (p)
#define VSTORE(p, v) _mm256_storeu_pd (p, v)
#define VFMA(a, b, c) _mm256_fmadd_pd (a, b, c)
#define VADD(a, b) _mm256_add_pd (a, b)
#define VSUB(a, b) _mm256_sub_pd (a, b)
#define FN(x) x##_avx2
#define TARGET __attribute__ ((target ("avx2,fma")))
#include "trproj_kernels.c"

/* kernel family of the BLAS library: 1 AVX-512 (SkylakeX), 2 Haswell/Zen,
   0 anything else (and with CREST_SYPRJ_BLAS set in the environment, for
   comparisons of the two routes with one program) */
static int
family (void)
{
  const char *c = getenv ("CREST_SYPRJ_BLAS");
  if (c && *c)
    return 0;
  c = 0;
  if (gotoblas_corename)
    c = gotoblas_corename ();
  else if (openblas_get_corename)
    c = openblas_get_corename ();
  if (!c)
    return 0;
  if (!__builtin_cpu_supports ("fma") || !__builtin_cpu_supports ("avx2"))
    return 0;
  if (!strcmp (c, "SkylakeX") || !strcmp (c, "SKYLAKEX"))
    return __builtin_cpu_supports ("avx512f")
               && __builtin_cpu_supports ("avx512dq")
               && __builtin_cpu_supports ("avx512vl")
             ? 1
             : 0;
  if (!strcmp (c, "Haswell") || !strcmp (c, "HASWELL") || !strcmp (c, "Zen")
      || !strcmp (c, "ZEN"))
    return 2;
  return 0;
}

/* What the BLAS library does with a matrix of order n: the kernel family (0:
   not known), the block length and row unit of the long sums, and whether X
   and Y come from the blocked kernel (or from the small matrix kernel).  */
static int
plan (int n, int *q, int *um, int *regular)
{
  static int fam = -1;
  int f = fam;
  if (f < 0)
    fam = f = family ();
  if (f == 0 || n < 1 || openblas_get_num_threads == NULL)
    return 0;
  if (f == 1)
    {
      *q = 384;
      *um = 16;
      /* T by the small matrix kernel: not reproduced */
      if (n >= 32 && n <= 200)
        return 0;
      *regular = 6.0 * n * n > 1.0e6;
    }
  else
    {
      *q = 256;
      *um = 4;
      *regular = 1;
    }
  return f;
}

/* Would crest_syprj6 take a matrix of order n?  1: yes.  0: never in this
   process.  -1: not now (the BLAS library is set to several threads, which
   changes its sums).  */
int
crest_syprj6_usable (int n)
{
  int q, um, regular;
  if (!plan (n, &q, &um, &regular))
    return 0;
  return openblas_get_num_threads () == 1 ? 1 : -1;
}

/* A := (1 - B B') A (1 - B B') for the packed upper triangle a of order n and
   the six columns of b.  Returns 1 if done, 0 if this routine does not know
   how dsyprj would compute it here (a is untouched then).  */
int
crest_syprj6 (int n, const double *b, int ldb, double *a)
{
  int q, um, regular;
  const int f = plan (n, &q, &um, &regular);
  if (f == 0 || openblas_get_num_threads () != 1)
    return 0;
  TICK0;
#ifdef TRPROJ_TIME
  const int vl = getenv ("TRPROJ_VL") ? atoi (getenv ("TRPROJ_VL")) : f == 1 ? 8 : 4;
#else
  const int vl = f == 1 ? 8 : 4;
#endif

  /* work space, on cache line boundaries, zeros behind the last row */
  const size_t ng = (size_t) n / vl + 2;        /* groups of rows */
  const size_t su = ng * NU * vl * sizeof (double);
  const size_t sa = ng * 6 * vl * sizeof (double);
  const size_t sr = ((size_t) n + 8) * 8 * sizeof (double);
  const size_t si = (((size_t) n / 128 + 4) * sizeof (int) + 63) & ~(size_t) 63;
  const size_t sm = ((size_t) n + 64) & ~(size_t) 63;
  char *work = aligned_alloc (64, su + sa + 2 * sr + si + 2 * sm);
  if (!work)
    return 0;
  memset (work, 0, su + sa + 2 * sr + si + 2 * sm);
  prj p;
  p.n = n;
  p.zadd = regular ? 0.0 : -0.0;
  p.u = (double *) work;
  p.acc = (double *) (work + su);
  p.br = (double *) (work + su + sa);
  p.wr = (double *) (work + su + sa + sr);
  int *bstart = (int *) (work + su + sa + 2 * sr);
  char *start = work + su + sa + 2 * sr + si;
  char *rowkind = start + sm;
  for (int k = 0; k < 6; k++)
    for (int i = 0; i < n; i++)
      {
        double v = b[i + (size_t) k * ldb];
        p.br[8 * (size_t) i + k] = v;
        p.u[((size_t) (i / vl) * NU + k) * vl + i % vl] = v;
      }
  p.nblk = blocks (n, q, um, start, bstart);
  p.start = start;
  p.bstart = bstart;
  p.rowkind = rowkind;
  p.nplain = n;
  p.n12 = 0;
  if (f == 1 && regular)
    {
      /* rows in groups of 16, then 8, 4, 2, 1; columns in groups of 12 */
      int r = n - n % 16;
      if (n % 16 & 8)
        r += 8;
      p.nplain = r;
      if (n % 16 & 4)
        {
          memset (rowkind + r, EVENODD, 4);
          r += 4;
        }
      if (n % 16 & 2)
        {
          memset (rowkind + r, QUAD, 2);
          r += 2;
        }
      if (n % 16 & 1)
        rowkind[r] = QUAD;
      p.n12 = 12 * (n / 12);
    }

  TICK (0);
  if (vl == 8)
    {
      wpass_avx512 (&p, a);
      TICK (1);
      tpass_avx512 (&p);
      TICK (2);
      update_avx512 (&p, a);
    }
  else
    {
      wpass_avx2 (&p, a);
      TICK (1);
      tpass_avx2 (&p);
      TICK (2);
      update_avx2 (&p, a);
    }
  TICK (3);
  free (work);
  return 1;
}

#else /* not x86-64 with GCC */

int
crest_syprj6_usable (int n)
{
  (void) n;
  return 0;
}

int
crest_syprj6 (int n, const double *b, int ldb, double *a)
{
  (void) n, (void) b, (void) ldb, (void) a;
  return 0;
}

#endif

/* Fortran: integer(c_int) functions crest_syprj6_f(n, b, ldb, a) and
   crest_syprj6_usable_f(n), bind(C) */
int
crest_syprj6_f (const int *n, const double *b, const int *ldb, double *a)
{
  return crest_syprj6 (*n, b, *ldb, a);
}

int
crest_syprj6_usable_f (const int *n)
{
  return crest_syprj6_usable (*n);
}

#else /* TRPROJ_BODY: the three passes for one vector length */

#define NV (8 / VL)                               /* vectors of a row of 8 */
#define UG(u, r) ((u) + (size_t) ((r) / VL) * NU * VL)  /* the group of row r */
#define AG(a, r) ((a) + (size_t) ((r) / VL) * 6 * VL)

/* W = A B, the part of the packed columns c .. c+g-1 (g is 1 or 4, a
   constant where this is inlined).  Column c holds the terms l = 0..c of row
   c and the term l = c of the rows above; every row so receives its terms in
   the order of l.  The rows c .. c+g-1 get all their terms up to l = c+g-1
   here, g chains side by side; no block of l begins inside the group.  */
TARGET INLINE void
FN (wcols) (const prj *p, const double *col, const int c, const int g)
{
  const double *br = p->br;
  double *const u = p->u, *const acc = p->acc;
  const int *bstart = p->bstart;
  const VD zero = VZERO;
  const double *cj[4];
  cj[0] = col;
  for (int j = 1; j < g; j++)
    cj[j] = cj[j - 1] + (c + j);

  /* the rows of the group */
  VD ac[4][NV], ws[4][NV];
  for (int j = 0; j < g; j++)
    for (int v = 0; v < NV; v++)
      ac[j][v] = ws[j][v] = zero;
  for (int b = 0; bstart[b] <= c; b++)
    {
      const int le = bstart[b + 1] <= c ? bstart[b + 1] : c + 1;
      if (b > 0)
        for (int j = 0; j < g; j++)
          for (int v = 0; v < NV; v++)
            {
              ws[j][v] = VADD (ws[j][v], ac[j][v]);
              ac[j][v] = zero;
            }
      for (int l = bstart[b]; l < le; l++)
        {
          VD bl[NV];
          for (int v = 0; v < NV; v++)
            bl[v] = VLOAD (br + 8 * (size_t) l + v * VL);
          for (int j = 0; j < g; j++)
            {
              const VD x = VSET1 (cj[j][l]);
              for (int v = 0; v < NV; v++)
                ac[j][v] = VFMA (x, bl[v], ac[j][v]);
            }
        }
    }
  for (int l = c + 1; l < c + g; l++)
    {
      VD bl[NV];
      for (int v = 0; v < NV; v++)
        bl[v] = VLOAD (br + 8 * (size_t) l + v * VL);
      for (int j = 0; j < g; j++)
        {
          const int i = c + j;
          const VD x = VSET1 (l <= i ? cj[j][l] : cj[l - c][i]);
          for (int v = 0; v < NV; v++)
            ac[j][v] = VFMA (x, bl[v], ac[j][v]);
        }
    }
  for (int j = 0; j < g; j++)
    {
      const int i = c + j;
      double ta[8], tw[8];
      for (int v = 0; v < NV; v++)
        {
          VSTORE (ta + v * VL, ac[j][v]);
          VSTORE (tw + v * VL, ws[j][v]);
        }
      double *ab = AG (acc, i) + i % VL, *wb = UG (u, i) + 6 * VL + i % VL;
      for (int k = 0; k < 6; k++)
        {
          ab[k * VL] = ta[k];
          wb[k * VL] = tw[k];
        }
    }

  /* the rows above: the terms l = c .. c+g-1 */
  VD bv[4][6];
  for (int j = 0; j < g; j++)
    for (int k = 0; k < 6; k++)
      bv[j][k] = VSET1 (br[8 * (size_t) (c + j) + k]);
  int r = 0;
  double *ab = acc;
  for (; r + VL <= c; r += VL, ab += 6 * VL)
    {
      VD x[4];
      for (int j = 0; j < g; j++)
        x[j] = VLOAD (cj[j] + r);
      for (int k = 0; k < 6; k++)
        {
          VD s = VLOAD (ab + k * VL);
          for (int j = 0; j < g; j++)
            s = VFMA (x[j], bv[j][k], s);
          VSTORE (ab + k * VL, s);
        }
    }
  for (; r < c; r++)
    {
      double *as = AG (acc, r) + r % VL;
      for (int k = 0; k < 6; k++)
        {
          double s = as[k * VL];
          for (int j = 0; j < g; j++)
            s = __builtin_fma (cj[j][r], br[8 * (size_t) (c + j) + k], s);
          as[k * VL] = s;
        }
    }
}

/* W = A B in one pass over the packed matrix.  acc holds the chains of the
   current block of l, the W part of u the sum of the finished blocks.  */
TARGET static void
FN (wpass) (const prj *p, const double *a)
{
  const int n = p->n;
  const char *start = p->start;
  double *const u = p->u, *const acc = p->acc;
  const VD zero = VZERO;
  const double *col = a;
  int c = 0;
  while (c < n)
    {
      if (c > 0 && start[c])
        /* a new block begins with l = c: the rows above close theirs (the
           rows from c on hold zeros) */
        for (int r = 0; r < c; r += VL)
          {
            double *wb = UG (u, r) + 6 * VL, *ab = AG (acc, r);
            for (int k = 0; k < 6; k++)
              {
                VSTORE (wb + k * VL, VADD (VLOAD (wb + k * VL), VLOAD (ab + k * VL)));
                VSTORE (ab + k * VL, zero);
              }
          }
      if (c + 4 <= n && !start[c + 1] && !start[c + 2] && !start[c + 3])
        {
          FN (wcols) (p, col, c, 4);
          col += 4 * (size_t) c + 10;
          c += 4;
        }
      else
        {
          FN (wcols) (p, col, c, 1);
          col += c + 1;
          c += 1;
        }
    }
  for (int r = 0; r < n; r += VL)
    {
      double *wb = UG (u, r) + 6 * VL, *ab = AG (acc, r);
      for (int k = 0; k < 6; k++)
        VSTORE (wb + k * VL, VADD (VLOAD (wb + k * VL), VLOAD (ab + k * VL)));
    }
  for (int r = 0; r < n; r++)
    for (int k = 0; k < 6; k++)
      p->wr[8 * (size_t) r + k] = UG (u, r)[(6 + k) * VL + r % VL];
}

/* T = X' B: T(i,k) = sum_l X(l,i) B(l,k) in blocks of l, VL columns i at a
   time; X(l,i) = sum_k W(l,k) B(i,k) is formed on the way.  */
TARGET static void
FN (tpass) (const prj *p)
{
  const int n = p->n, nplain = p->nplain;
  const int *bstart = p->bstart;
  const double *br = p->br, *wr = p->wr;
  const VD zero = VZERO, zadd = VSET1 (p->zadd);
  for (int i0 = 0; i0 < n; i0 += VL)
    {
      double *ub = UG (p->u, i0);
      VD ts[6], ta[6], bi[6];
      for (int k = 0; k < 6; k++)
        {
          ts[k] = ta[k] = zero;
          bi[k] = VLOAD (ub + k * VL);
        }
      for (int b = 0; b < p->nblk; b++)
        {
          int l = bstart[b];
          const int le = bstart[b + 1], lp = le < nplain ? le : nplain;
          if (b > 0)
            for (int k = 0; k < 6; k++)
              {
                ts[k] = VADD (ts[k], ta[k]);
                ta[k] = zero;
              }
          for (; l < lp; l++)
            {
              const double *wl = wr + 8 * (size_t) l, *bl = br + 8 * (size_t) l;
              VD x = zero;
              for (int k = 0; k < 6; k++)
                x = VFMA (VSET1 (wl[k]), bi[k], x);
              x = VADD (x, zadd);
              for (int k = 0; k < 6; k++)
                ta[k] = VFMA (x, VSET1 (bl[k]), ta[k]);
            }
          for (; l < le; l++)
            {
              const double *wl = wr + 8 * (size_t) l, *bl = br + 8 * (size_t) l;
              double xs[VL];
              for (int v = 0; v < VL; v++)
                xs[v] = i0 + v < n
                          ? elem (kind_of (p, l, i0 + v), p->zadd, wl, 1,
                                  br + 8 * (size_t) (i0 + v), 1)
                          : 0.0;
              const VD x = VLOAD (xs);
              for (int k = 0; k < 6; k++)
                ta[k] = VFMA (x, VSET1 (bl[k]), ta[k]);
            }
        }
      for (int k = 0; k < 6; k++)
        VSTORE (ub + (12 + k) * VL, VADD (ts[k], ta[k]));
    }
}

/* A(r,c) := ((A(r,c) - X(c,r)) - X(r,c)) + Y(c,r) for r <= c, one packed
   column c after the other.  */
TARGET static void
FN (update) (const prj *p, double *a)
{
  const int n = p->n;
  const double *const u = p->u;
  const char *rowkind = p->rowkind;
  const double zs = p->zadd;
  const VD zero = VZERO, zadd = VSET1 (zs);
  double *col = a;
  for (int c = 0; c < n; c++)
    {
      /* B, W and T of row c: uc[k*VL], uc[(6+k)*VL], uc[(12+k)*VL] */
      const double *uc = UG (u, c) + c % VL;
      int r = 0;
      if (rowkind[c] == SEQ)
        {
          /* (the rows of another kind are the last ones: all r <= c are
             plain as well) */
          VD wc[6], bc[6];
          for (int k = 0; k < 6; k++)
            {
              bc[k] = VSET1 (uc[k * VL]);
              wc[k] = VSET1 (uc[(6 + k) * VL]);
            }
          const double *ub = u;
          for (; r + VL <= c + 1; r += VL, ub += NU * VL)
            {
              VD x1 = zero, x2 = zero, y = zero;
              for (int k = 0; k < 6; k++)
                {
                  x1 = VFMA (wc[k], VLOAD (ub + k * VL), x1);
                  x2 = VFMA (VLOAD (ub + (6 + k) * VL), bc[k], x2);
                  y = VFMA (bc[k], VLOAD (ub + (12 + k) * VL), y);
                }
              x1 = VADD (x1, zadd);
              x2 = VADD (x2, zadd);
              y = VADD (y, zadd);
              VSTORE (col + r, VADD (VSUB (VSUB (VLOAD (col + r), x1), x2), y));
            }
        }
      for (; r <= c; r++)
        {
          const double *ur = UG (u, r) + r % VL;
          double x1 = elem (kind_of (p, c, r), zs, uc + 6 * VL, VL, ur, VL);
          double x2 = elem (kind_of (p, r, c), zs, ur + 6 * VL, VL, uc, VL);
          double y = elem (kind_of (p, c, r), zs, uc, VL, ur + 12 * VL, VL);
          col[r] = ((col[r] - x1) - x2) + y;
        }
      col += c + 1;
    }
}

#undef NV
#undef UG
#undef AG

#endif
