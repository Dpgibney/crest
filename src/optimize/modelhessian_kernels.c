/*
 * This file is part of crest.
 *
 * Copyright (C) 2026 the crest developers
 *
 * crest is free software: you can redistribute it and/or modify it under
 * the terms of the GNU Lesser General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * crest is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public License
 * along with crest.  If not, see <https://www.gnu.org/licenses/>.
 */

/*
 * The model Hessian of ddvopt (modelhessian.f90, Lindh 1995 with the vdW
 * correction) computed a second way, with the same result bit for bit.
 *
 * An optimization builds this Hessian every 20 to 40 steps, and in the
 * Fortran loops one build costs as much as three to nine GFN-FF energy and
 * gradient calls. The time goes into scalar divisions and square roots, into
 * one call of exp() per pair, and into the packed Hessian: every term adds
 * to 45 elements of it, each addition a load, an add and a store at a
 * computed index. Here
 *
 *  - the exponentials of a row of pairs are computed together (gfnff_vexp of
 *    the GFN-FF library: the values of exp(), four at a time);
 *  - divisions and square roots of the terms of one atom or atom pair are in
 *    loops without dependencies between iterations, which the compiler turns
 *    into vector code;
 *  - the 3x3 blocks that many consecutive terms add to are kept in registers
 *    or in a small local array while those terms are added, and written to
 *    the packed Hessian afterwards; a block is updated with two or three
 *    multiplications and additions of four numbers each;
 *  - the searches (partners of an atom, atoms of a bending or torsion term)
 *    are loops without branches that depend on the geometry, and for the
 *    torsions the terms below the threshold are sorted out before anything
 *    is computed for them (with the threshold of the quasi-Newton
 *    optimizer, 1e-8, that is most of them).
 *
 * What makes the result the same: every number is computed by the same
 * sequence of IEEE operations as in the Fortran routine (each expression
 * below is written in the order of the statement it stands for, there is no
 * fused multiply-add and no reordering), and every element of the Hessian
 * receives the same contributions in the same order. Only the order between
 * different elements differs, which is not visible. A block held in a
 * register starts from the value the Hessian has for it at that point, so
 * the additions are the ones of the Fortran loop; adding a block of partial
 * sums at the end instead would round differently. A term is left out
 * exactly when the Fortran loop leaves it out: the tests that sort out atoms
 * before their terms are computed use bounds that hold for the rounded
 * products too (a rounded product of numbers that are not negative does not
 * decrease when a factor grows).
 *
 * The code is compiled three times, for x86-64 baseline (SSE2), AVX2 and
 * AVX-512. All three do the same operations, so they return the same bytes.
 * The AVX-512 or the AVX2 version is used if the CPU has it; without AVX2
 * the Fortran loops stay in use, which are then the faster ones.
 * CREST_MH_KERNELS = fortran | base | avx2 | avx512 in the environment
 * limits the choice (fortran: the loops of ddvopt themselves; base: the
 * baseline version, for tests).
 *
 * The Fortran loops are also used
 *  - with another compiler than GCC or on another architecture;
 *  - if the program is linked without the GFN-FF library (no gfnff_vexp);
 *  - for coordinates that are not finite numbers, and if memory is short.
 *
 * Time of one build on an i7-11700K, threshold 1e-8 (1e-18), in ms:
 *    atoms   Fortran loops    AVX2           AVX-512
 *      22    0.18  (0.27)     0.060 (0.111)  0.060 (0.108)
 *      52    0.86  (1.51)     0.255 (0.585)  0.253 (0.564)
 *     196    5.66  (9.56)     1.48  (3.37)   1.46  (3.28)
 *
 * -DMH_TIMING adds counters of the time stamp counter per section
 * (crest_mh_tsc), for measurements during development.
 */

#include <stddef.h>
#include <stdlib.h>
#include <string.h>
#ifdef MH_TIMING
unsigned long long crest_mh_tsc[8];
#define TICK(i) do { unsigned long long now_ = __builtin_ia32_rdtsc (); crest_mh_tsc[i] += now_ - tsc_; tsc_ = now_; } while (0)
#define TICK0 unsigned long long tsc_ = __builtin_ia32_rdtsc ()
#else
#define TICK(i)
#define TICK0
#endif

int crest_mh_level (void);
void crest_mh_set_level (int level);
int crest_mh_build (int n, const double *cart, double *hess, const int *irow,
                    const double *c6at, const double *vdwat, const double *rav,
                    const double *aav, const double *gamt, const double *par);

#if defined(__GNUC__) && !defined(__clang__) && defined(__x86_64__)

/* No a*b+c as one operation (it rounds once instead of twice); vector code
   for the loops that are marked; sqrt as an instruction; a division may be
   computed for an element whose result is not used (it changes no value).  */
#pragma GCC optimize ("O3", "fp-contract=off", "no-math-errno", "no-trapping-math")
/* vectors of four doubles are passed between inlined functions only */
#pragma GCC diagnostic ignored "-Wpsabi"
#define ALWAYS_INLINE static inline __attribute__ ((always_inline))
#define MH_AVX2 __attribute__ ((target ("avx2")))
#define MH_AVX512 \
  __attribute__ ((target ("avx512f,avx512dq,avx512vl,avx512bw,prefer-vector-width=512")))

#ifdef _OPENMP
#define SIMD_LOOP _Pragma ("omp simd")
#else
#define SIMD_LOOP _Pragma ("GCC ivdep")
#endif

/* exp of an array with the values of exp() (GFN-FF library, gfnff_vexp.c).
   Weak: the program may be built without that library.  */
extern void gfnff_vexp (int n, double *x) __attribute__ ((weak));

/* four numbers that one instruction works on: x, y, z of a vector and an
   unused element that stays zero */
typedef double v4 __attribute__ ((vector_size (32)));
typedef long long v4q __attribute__ ((vector_size (32)));

ALWAYS_INLINE v4
rot1 (v4 a) /* (y, z, x) */
{
  return __builtin_shuffle (a, (v4q){ 1, 2, 0, 3 });
}

ALWAYS_INLINE v4
rot2 (v4 a) /* (z, x, y) */
{
  return __builtin_shuffle (a, (v4q){ 2, 0, 1, 3 });
}

/* a if the mask (all bits of every element, or none) is set, b otherwise */
ALWAYS_INLINE v4
sel (v4q mask, v4 a, v4 b)
{
  return (v4) (((v4q) a & mask) | ((v4q) b & ~mask));
}

/* A 3x3 block B of the Hessian (rows: x, y, z of one atom, columns: of
   another) stored by diagonals, d0[r] = B[r][r], d1[r] = B[r][r+1],
   d2[r] = B[r][r+2] (column indices modulo 3). Then B += u v^T is
   d0 += u*v, d1 += u*rot1(v), d2 += u*rot2(v): three multiplications and
   three additions on registers, each element getting the product
   u[r]*v[c] added that the Fortran loop adds to it. For a block on the
   diagonal of the Hessian only the lower triangle is meaningful: all of
   d0, element 2 of d1, elements 1 and 2 of d2.  */
struct blk
{
  v4 d0, d1, d2;
};

#define BLK_ADD(B, u, v, v1, v2)                                              \
  do                                                                          \
    {                                                                         \
      (B).d0 += (u) * (v);                                                    \
      (B).d1 += (u) * (v1);                                                   \
      (B).d2 += (u) * (v2);                                                   \
    }                                                                         \
  while (0)

struct m33
{
  double t[3][3];
};

ALWAYS_INLINE struct blk
blk_of (struct m33 m)
{
  struct blk b;
  b.d0 = (v4){ m.t[0][0], m.t[1][1], m.t[2][2], 0.0 };
  b.d1 = (v4){ m.t[0][1], m.t[1][2], m.t[2][0], 0.0 };
  b.d2 = (v4){ m.t[0][2], m.t[1][0], m.t[2][1], 0.0 };
  return b;
}

ALWAYS_INLINE struct m33
m33_of (struct blk b)
{
  struct m33 m;
  m.t[0][0] = b.d0[0], m.t[1][1] = b.d0[1], m.t[2][2] = b.d0[2];
  m.t[0][1] = b.d1[0], m.t[1][2] = b.d1[1], m.t[2][0] = b.d1[2];
  m.t[0][2] = b.d2[0], m.t[1][0] = b.d2[1], m.t[2][1] = b.d2[2];
  return m;
}

/* The block of atoms a (rows) and x (columns), a != x, from and to the
   packed lower triangle h; ro[p] = p(p+1)/2 is the offset of row p.  */
ALWAYS_INLINE struct blk
blk_load (const double *h, const size_t *ro, int a, int x)
{
  struct m33 m;
  if (a > x)
    for (int r = 0; r < 3; r++)
      for (int c = 0; c < 3; c++)
        m.t[r][c] = h[ro[3 * a + r] + 3 * x + c];
  else
    for (int r = 0; r < 3; r++)
      for (int c = 0; c < 3; c++)
        m.t[r][c] = h[ro[3 * x + c] + 3 * a + r];
  return blk_of (m);
}

ALWAYS_INLINE void
blk_store (double *h, const size_t *ro, int a, int x, struct blk b)
{
  struct m33 m = m33_of (b);
  if (a > x)
    for (int r = 0; r < 3; r++)
      for (int c = 0; c < 3; c++)
        h[ro[3 * a + r] + 3 * x + c] = m.t[r][c];
  else
    for (int r = 0; r < 3; r++)
      for (int c = 0; c < 3; c++)
        h[ro[3 * x + c] + 3 * a + r] = m.t[r][c];
}

/* A block on the diagonal of the Hessian (an atom with itself): the six
   elements of its lower triangle, a = (B00, B11, B22, B10) and
   b = (B20, B21, unused, unused). B += w s^T, for these elements, is two
   multiplications and two additions; the element (r,c) gets w[r]*s[c]. The
   blocks of all atoms are kept in an array of their own while the Hessian
   is built and are copied to the packed array at the end.  */
struct dblk
{
  v4 a, b;
};

#define DBLK_ADD(D, w, s)                                                     \
  do                                                                          \
    {                                                                         \
      (D).a += __builtin_shuffle ((w), (v4q){ 0, 1, 2, 1 })                   \
               * __builtin_shuffle ((s), (v4q){ 0, 1, 2, 0 });                \
      (D).b += __builtin_shuffle ((w), (v4q){ 2, 2, 3, 3 }) * (s);            \
    }                                                                         \
  while (0)

/* to and from a 3x3 array, of which the lower triangle is used */
ALWAYS_INLINE struct m33
m33_of_dia (struct dblk d)
{
  struct m33 m;
  m.t[0][0] = d.a[0], m.t[1][1] = d.a[1], m.t[2][2] = d.a[2];
  m.t[1][0] = d.a[3], m.t[2][0] = d.b[0], m.t[2][1] = d.b[1];
  m.t[0][1] = m.t[0][2] = m.t[1][2] = 0.0;
  return m;
}

ALWAYS_INLINE struct dblk
dia_of_m33 (struct m33 m)
{
  struct dblk d;
  d.a = (v4){ m.t[0][0], m.t[1][1], m.t[2][2], m.t[1][0] };
  d.b = (v4){ m.t[2][0], m.t[2][1], 0.0, 0.0 };
  return d;
}

/* ------------------------------------------------------------------------- */
/* Additions to the packed Hessian as in the helper routines of ddvopt.  */

/* block (ka, kb) += u v^T, ka != kb (addouter): in the rows of the atom
   with the larger number; no branch on which one that is */
ALWAYS_INLINE void
add_outer (double *h, const size_t *ro, int ka, int kb, v4 u, v4 v)
{
  v4q gt = (v4q){ 0, 0, 0, 0 } - (long long) (ka > kb);
  v4 a = sel (gt, u, v), b = sel (gt, v, u);
  int hi = ka > kb ? ka : kb, lo = ka > kb ? kb : ka;
  double pd[12];
  v4 q0 = a * b, q1 = a * rot1 (b), q2 = a * rot2 (b);
  memcpy (pd, &q0, 32);
  memcpy (pd + 4, &q1, 32);
  memcpy (pd + 8, &q2, 32);
  double *p0 = h + ro[3 * hi] + 3 * lo, *p1 = h + ro[3 * hi + 1] + 3 * lo,
         *p2 = h + ro[3 * hi + 2] + 3 * lo;
  p0[0] += pd[0];
  p0[1] += pd[4];
  p0[2] += pd[8];
  p1[0] += pd[9];
  p1[1] += pd[1];
  p1[2] += pd[5];
  p2[0] += pd[6];
  p2[1] += pd[10];
  p2[2] += pd[2];
}

/* lower triangle of block (ka, ka) += t u u^T (adddiag) */
ALWAYS_INLINE void
add_diag (struct dblk *dg, int ka, double t, v4 u)
{
  v4 w = t * u;
  DBLK_ADD (dg[ka], w, u);
}

/* ------------------------------------------------------------------------- */
/* The bending term of three atoms on a line (the angle at m between i and j
   is 180 degrees), as in ddvopt: two directions perpendicular to the line.
   It occurs for linear molecules in idealized geometries only, so it is
   plain code that works on copies of the blocks. bmi[cm][ci] is the block
   of m and i, bmj the one of m and j, hij the three rows of the block of i
   and j in the packed Hessian (i > j), dii, dmm, djj the diagonal blocks.
   The products depend on which of the two atoms comes first in the packed
   storage (mgti: m > i, mgtj: m > j).  */

static void __attribute__ ((noinline))
bend_linear (double xmi, double ymi, double zmi, double rmi, double rmj,
             double gij, int mgti, int mgtj, double bmi[3][3],
             double bmj[3][3], double *hij0, double *hij1, double *hij2,
             double dii[3][3], double dmm[3][3], double djj[3][3])
{
  const double rzero = 1.0e-10;
  double x[2], y[2], z[2];
  double *hij[3] = { hij0, hij1, hij2 };
  if (__builtin_fabs (ymi) > rzero || __builtin_fabs (xmi) > rzero)
    {
      x[0] = -ymi, y[0] = xmi, z[0] = 0.0;
      x[1] = -xmi * zmi, y[1] = -ymi * zmi, z[1] = xmi * xmi + ymi * ymi;
    }
  else
    {
      x[0] = 1.0, y[0] = 0.0, z[0] = 0.0;
      x[1] = 0.0, y[1] = 1.0, z[1] = 0.0;
    }
  for (int q = 0; q < 2; q++)
    {
      double r1 = __builtin_sqrt (x[q] * x[q] + y[q] * y[q] + z[q] * z[q]);
      double ct[3] = { x[q] / r1, y[q] / r1, z[q] / r1 };
      double si[3], sj[3], sm[3];
      for (int c = 0; c < 3; c++)
        {
          si[c] = -ct[c] / rmi;
          sj[c] = -ct[c] / rmj;
          sm[c] = -(si[c] + sj[c]);
        }
      for (int ic = 0; ic < 3; ic++)
        for (int jc = 0; jc < 3; jc++)
          {
            if (mgti)
              bmi[ic][jc] += gij * sm[ic] * si[jc];
            else
              bmi[jc][ic] += gij * si[ic] * sm[jc];
            if (mgtj)
              bmj[ic][jc] += gij * sm[ic] * sj[jc];
            else
              bmj[jc][ic] += gij * sj[ic] * sm[jc];
            hij[ic][jc] += gij * si[ic] * sj[jc];
          }
      for (int ic = 0; ic < 3; ic++)
        for (int jc = 0; jc <= ic; jc++)
          {
            dii[ic][jc] += gij * si[ic] * si[jc];
            dmm[ic][jc] += gij * sm[ic] * sm[jc];
            djj[ic][jc] += gij * sj[ic] * sj[jc];
          }
    }
}

/* ------------------------------------------------------------------------- */
/* Memory of one build. The arrays are taken from one block that the thread
   keeps from build to build (fresh memory from the system costs a page
   fault per 4 kB, a noticeable part of a build of a molecule of this size);
   what does not fit comes from malloc, and the block is then replaced by
   one that is large enough for the build that just ended. Blocks above
   MH_KEEP bytes are not kept.  */

#define MH_NPTR 64
#define MH_KEEP ((size_t) 8 << 20)
static __thread char *mh_ws;      /* the block of this thread */
static __thread size_t mh_ws_cap; /* its size */

struct arena
{
  void *p[MH_NPTR];   /* what came from malloc */
  char *cur, *end;    /* the unused part of the block */
  size_t need;        /* bytes asked for */
  int n, fail;
};

static void
arena_init (struct arena *ar)
{
  ar->cur = mh_ws;
  ar->end = mh_ws + mh_ws_cap;
  ar->need = 0;
  ar->n = 0, ar->fail = 0;
}

static void *
arena_get (struct arena *ar, size_t count, size_t size)
{
  void *q = NULL;
  size_t bytes = (count * size + 63) & ~(size_t) 63;
  if (bytes == 0)
    bytes = 64;
  ar->need += bytes;
  if (ar->cur != NULL && (size_t) (ar->end - ar->cur) >= bytes)
    {
      q = ar->cur;
      ar->cur += bytes;
      return q;
    }
  if (ar->n >= MH_NPTR || posix_memalign (&q, 64, bytes) != 0 || q == NULL)
    {
      ar->fail = 1;
      return NULL;
    }
  ar->p[ar->n++] = q;
  return q;
}

static void
arena_free (struct arena *ar)
{
  for (int i = 0; i < ar->n; i++)
    free (ar->p[i]);
  ar->n = 0;
  if (ar->need > mh_ws_cap || mh_ws_cap > MH_KEEP)
    {
      /* a block for the next build of this size */
      void *q = NULL;
      size_t cap = ar->need + ar->need / 8;
      free (mh_ws);
      mh_ws = NULL, mh_ws_cap = 0;
      if (!ar->fail && cap <= MH_KEEP && posix_memalign (&q, 64, cap) == 0
          && q != NULL)
        mh_ws = (char *) q, mh_ws_cap = cap;
    }
}

#define GETD(ar, cnt) ((double *) arena_get ((ar), (cnt), sizeof (double)))
#define GETI(ar, cnt) ((int *) arena_get ((ar), (cnt), sizeof (int)))
#define GETV(ar, cnt) ((v4 *) arena_get ((ar), (cnt), sizeof (v4)))
#define GETB(ar, cnt) ((struct blk *) arena_get ((ar), (cnt), sizeof (struct blk)))
#define GETDB(ar, cnt) ((struct dblk *) arena_get ((ar), (cnt), sizeof (struct dblk)))

typedef const double *restrict cdp;
typedef double *restrict dp;

/* one candidate for the atom l of the torsions of a central bond */
struct lcand
{
  v4 bv, sl, sj, sk;  /* B = HxG, s_l, sums of t*s_j and t*s_k */
  double rhn, chb, t; /* 1/|H|, H.G/(B.B |H|), sum of t */
  double hg;          /* H.G */
  int atom, slot;     /* the atom, its place in the list of k */
  int ready, pad;     /* bv, sl, rhn, chb computed? */
};

/* ------------------------------------------------------------------------- */
/* The build.  par: rkf, rkt, s6, rcut, tthr, bohr, cmax2.  Returns 0 if
   hess holds the model Hessian, something else if nothing was done.  */

ALWAYS_INLINE int
mh_body (int n, const double *cart, double *hess, const int *irow,
         const double *c6at, const double *vdwat, const double *rav,
         const double *aav, const double *gamt, const double *par,
         void (*vexp) (int, double *), const int vl)
{
  const double rkf = par[0], rkt = par[1], s6 = par[2], rcut = par[3],
               tthr = par[4], bohr = par[5], cmax2 = par[6];
  const double rzero = 1.0e-10;
  struct arena ar;
  TICK0;

  /* (the limit keeps the counts of pairs within an int; a packed Hessian of
     that many atoms does not fit into memory anyway) */
  if (n < 1 || n > 40000 || vexp == NULL)
    return 1;
  for (int a = 0; a < n; a++)
    if (irow[a] < 1 || irow[a] > 3)
      return 1;
  {
    /* finite coordinates only (x - x is zero for those and for no others) */
    double bad = 0.0;
    for (int i = 0; i < 3 * n; i++)
      bad += (cart[i] - cart[i] == 0.0) ? 0.0 : 1.0;
    if (bad != 0.0)
      return 1;
  }

  arena_init (&ar);
  /* -- coordinates, row offsets of the packed triangle, kinds of atoms -- */
  const size_t np8 = (size_t) n + 8; /* a row of work space, with padding */
  dp X = GETD (&ar, np8), Y = GETD (&ar, np8), Z = GETD (&ar, np8);
  size_t *ro = (size_t *) arena_get (&ar, 3 * (size_t) n, sizeof (size_t));
  int *spec = GETI (&ar, n), *srep = GETI (&ar, n);
  if (ar.fail)
    {
      arena_free (&ar);
      return 1;
    }
  for (int a = 0; a < n; a++)
    X[a] = cart[3 * a], Y[a] = cart[3 * a + 1], Z[a] = cart[3 * a + 2];
  for (size_t p = 0; p < 3 * (size_t) n; p++)
    ro[p] = p * (p + 1) / 2;
  int ns = 0;
  for (int a = 0; a < n; a++)
    {
      int s;
      for (s = 0; s < ns; s++)
        if (irow[srep[s]] == irow[a]
            && memcmp (&c6at[srep[s]], &c6at[a], sizeof (double)) == 0
            && memcmp (&vdwat[srep[s]], &vdwat[a], sizeof (double)) == 0)
          break;
      if (s == ns)
        srep[ns++] = a;
      spec[a] = s;
    }

  /* Per kind of atom s and partner l: the numbers of the pair that depend on
     the two kinds only, as rows over l.
       t1   s6*sqrt(c6k*c6l)           ri0  1/Rv, Rv = (vdw_k + vdw_l)/bohr
       al   aAv                        gm   rkr*exp(aAv*rAv**2)
       r02  rAv**2  */
  dp T1 = GETD (&ar, (size_t) ns * n), RI0 = GETD (&ar, (size_t) ns * n),
     AL = GETD (&ar, (size_t) ns * n), GM = GETD (&ar, (size_t) ns * n),
     R02 = GETD (&ar, (size_t) ns * n);
  /* work rows */
  dp w_r2 = GETD (&ar, np8), w_i5 = GETD (&ar, np8), w_ir = GETD (&ar, np8),
     w_e1 = GETD (&ar, np8), w_e2 = GETD (&ar, np8), w_dx = GETD (&ar, np8),
     w_dy = GETD (&ar, np8), w_dz = GETD (&ar, np8), w_pe = GETD (&ar, np8);
  dp h11 = GETD (&ar, np8), h21 = GETD (&ar, np8), h31 = GETD (&ar, np8),
     h22 = GETD (&ar, np8), h32 = GETD (&ar, np8), h33 = GETD (&ar, np8);
  dp g11 = GETD (&ar, np8), g21 = GETD (&ar, np8), g31 = GETD (&ar, np8),
     g22 = GETD (&ar, np8), g32 = GETD (&ar, np8), g33 = GETD (&ar, np8);
  dp rinv = GETD (&ar, np8), cosv = GETD (&ar, np8), fiv = GETD (&ar, np8),
     fjv = GETD (&ar, np8), gijv = GETD (&ar, np8), kindv = GETD (&ar, np8);
  dp c_ex = GETD (&ar, np8), c_ei = GETD (&ar, np8), l_ex = GETD (&ar, np8);
  dp exmax = GETD (&ar, np8);
  struct dblk *dg = GETDB (&ar, n);
  int *start = GETI (&ar, n + 1), *lst = GETI (&ar, np8),
      *c_at = GETI (&ar, np8), *c_sk = GETI (&ar, np8),
      *c_sj = GETI (&ar, np8), *l_at = GETI (&ar, np8),
      *c_il = GETI (&ar, np8);
  int *pos = GETI (&ar, (size_t) n * n);
  unsigned char *nearm = (unsigned char *) arena_get (&ar, (size_t) n * n, 1);
  v4 *U = GETV (&ar, n);
  struct blk *Rm = GETB (&ar, n);
  struct dblk *Dn = GETDB (&ar, n);
  struct lcand *L
    = (struct lcand *) arena_get (&ar, n, sizeof (struct lcand));
  if (ar.fail)
    {
      arena_free (&ar);
      return 1;
    }
  for (int s = 0; s < ns; s++)
    {
      int k = srep[s], kr = irow[k] - 1;
      for (int l = 0; l < n; l++)
        {
          int lr = irow[l] - 1;
          double c66 = __builtin_sqrt (c6at[k] * c6at[l]);
          double rv = (vdwat[k] + vdwat[l]) / bohr;
          size_t q = (size_t) s * n + l;
          T1[q] = s6 * c66;
          RI0[q] = 1.0 / rv;
          AL[q] = aav[kr + 3 * lr];
          GM[q] = gamt[kr + 3 * lr];
          R02[q] = rav[kr + 3 * lr] * rav[kr + 3 * lr];
        }
    }

  TICK (0);
  /* -- pairs within the cutoff: for every atom its partners in ascending
     order, with the vector to the partner, the squared distance, the
     distance and exp(alpha*(r0**2 - r**2)); pos[a*n + b] is the place of
     partner b in the list of a, -1 if b is none, nearm[a*n + b] says the
     same in one byte -- */
  start[0] = 0;
  for (int a = 0; a < n; a++)
    {
      double xa = X[a], ya = Y[a], za = Z[a];
      int cnt = 0;
#pragma omp simd reduction(+ : cnt)
      for (int b = 0; b < n; b++)
        {
          double dx = xa - X[b], dy = ya - Y[b], dz = za - Z[b];
          double d2 = dx * dx + dy * dy + dz * dz;
          cnt += (b != a) & !(d2 > rcut);
        }
      start[a + 1] = start[a] + cnt;
    }
  int nslot = start[n];
  /* eight more than needed: loops over the partners of an atom run to the
     next multiple of the vector length (at most eight) */
  int *nbr = GETI (&ar, (size_t) nslot + 8);
  dp sx = GETD (&ar, (size_t) nslot + 8), sy = GETD (&ar, (size_t) nslot + 8),
     sz = GETD (&ar, (size_t) nslot + 8), sd2 = GETD (&ar, (size_t) nslot + 8),
     sd1 = GETD (&ar, (size_t) nslot + 8), sex = GETD (&ar, (size_t) nslot + 8);
  if (ar.fail)
    {
      arena_free (&ar);
      return 1;
    }
  for (int a = 0; a < n; a++)
    {
      double xa = X[a], ya = Y[a], za = Z[a];
      cdp al = AL + (size_t) spec[a] * n, r02 = R02 + (size_t) spec[a] * n;
      int *posa = pos + (size_t) a * n;
      unsigned char *neara = nearm + (size_t) a * n;
      SIMD_LOOP
      for (int b = 0; b < n; b++)
        {
          double dx = X[b] - xa, dy = Y[b] - ya, dz = Z[b] - za;
          double d2 = dx * dx + dy * dy + dz * dz;
          w_dx[b] = dx, w_dy[b] = dy, w_dz[b] = dz;
          w_r2[b] = d2;
          w_pe[b] = al[b] * (r02[b] - d2);
        }
      /* the partners: their numbers first, without a branch that depends
         on the distances, then their data */
      for (int b = 0; b < n; b++)
        {
          neara[b] = (unsigned char) ((b != a) & !(w_r2[b] > rcut));
          posa[b] = -1;
        }
      int s0 = start[a], s = s0;
      for (int b = 0; b < n; b++)
        {
          nbr[s] = b;
          s += neara[b];
        }
      if (s != start[a + 1])
        {
          /* the two loops over the partners disagree: cannot happen */
          arena_free (&ar);
          return 1;
        }
      for (int t = s0; t < s; t++)
        {
          int b = nbr[t];
          posa[b] = t;
          sx[t] = w_dx[b], sy[t] = w_dy[b], sz[t] = w_dz[b];
          sd2[t] = w_r2[b];
          sex[t] = w_pe[b];
        }
    }
  SIMD_LOOP
  for (int s = 0; s < nslot; s++)
    sd1[s] = __builtin_sqrt (sd2[s]);
  vexp (nslot, sex);
  for (int s = nslot; s < nslot + 8; s++)
    {
      nbr[s] = 0;
      sx[s] = sy[s] = sz[s] = sd2[s] = sd1[s] = sex[s] = 1.0;
    }
  int tiny = 0; /* partners at (nearly) the same place? */
  {
    /* What follows relies on these exponentials being finite and not
       negative (they are, for finite coordinates).  */
    double bad = 0.0;
    for (int s = 0; s < nslot; s++)
      {
        bad += (sex[s] >= 0.0 && sex[s] - sex[s] == 0.0) ? 0.0 : 1.0;
        tiny += !(sd1[s] > rzero);
      }
    if (bad != 0.0)
      {
        arena_free (&ar);
        return 1;
      }
  }
  for (int a = 0; a < n; a++)
    {
      double mx = 0.0;
      for (int s = start[a]; s < start[a + 1]; s++)
        mx = sex[s] > mx ? sex[s] : mx;
      exmax[a] = mx;
    }

  TICK (1);
  /* ----------------------------------------------------------------------
     Stretching and vdW term of every pair k > l: hst is the 3x3 matrix
     that is added to the blocks (k,k) and (l,l) and subtracted from (k,l).
     Block (k,l) is written here and nowhere before: 0 + (-hst). The
     diagonal blocks are collected in g11..g33 (one number per atom each):
     (k,k) gets the matrices of all l < k one after the other, in the order
     of l, before it gets anything else, and (l,l) one matrix per k.  */
  for (int a = 0; a < n; a++)
    g11[a] = g21[a] = g31[a] = g22[a] = g32[a] = g33[a] = 0.0;
  for (int k = 1; k < n; k++)
    {
      double xk = X[k], yk = Y[k], zk = Z[k];
      size_t q = (size_t) spec[k] * n;
      cdp t1 = T1 + q, ri0 = RI0 + q, al = AL + q, gm = GM + q;
      SIMD_LOOP
      for (int l = 0; l < k; l++)
        {
          double dx = xk - X[l], dy = yk - Y[l], dz = zk - Z[l];
          double r2 = dx * dx + dy * dy + dz * dz;
          double i5 = 1.0 / r2;
          double ir = __builtin_sqrt (i5);
          w_dx[l] = dx, w_dy[l] = dy, w_dz[l] = dz;
          w_r2[l] = r2, w_i5[l] = i5, w_ir[l] = ir;
          w_e1[l] = -(al[l] * r2);
          w_e2[l] = -(20.0 * (r2 * ir * ri0[l] - 1.0));
        }
      vexp (k, w_e1);
      vexp (k, w_e2);
      SIMD_LOOP
      for (int l = 0; l < k; l++)
        {
          double r2 = w_r2[l], i5 = w_i5[l], ir = w_ir[l], e = w_e2[l];
          double ri = ri0[l], tt = t1[l];
          double i6 = i5 * i5;
          double i7 = i6 * i6;
          double i17 = 1.0 / (1.0 + e);
          double i25 = i17 * i17;
          double ar0 = 20.0 * ri;
          double a43 = ar0 * ar0;
          double f = tt * i7
                     * (-48.0 * i5 * i17 + 260.0 * ri * e * ir * i25
                        - 2.0 * a43 * e * e * i25 * i17 + a43 * e * i25);
          double g = tt * (6.0 * i7 * i17 - ar0 * e * ir * i5 * i6 * i25);
          double gmm = gm[l] * w_e1[l];
          double hf = gmm / r2 - f;
          double dx = w_dx[l], dy = w_dy[l], dz = w_dz[l];
          h11[l] = hf * dx * dx - g;
          h21[l] = hf * dx * dy;
          h31[l] = hf * dx * dz;
          h22[l] = hf * dy * dy - g;
          h32[l] = hf * dy * dz;
          h33[l] = hf * dz * dz - g;
        }
      {
        double *p0 = hess + ro[3 * k], *p1 = hess + ro[3 * k + 1],
               *p2 = hess + ro[3 * k + 2];
        /* the sums for (k,k) in the order of l: no vector code */
        double a11 = 0.0, a21 = 0.0, a31 = 0.0, a22 = 0.0, a32 = 0.0,
               a33 = 0.0;
        for (int l = 0; l < k; l++)
          {
            double b11 = h11[l], b21 = h21[l], b31 = h31[l], b22 = h22[l],
                   b32 = h32[l], b33 = h33[l];
            p0[3 * l] = 0.0 + (-b11);
            p0[3 * l + 1] = 0.0 + (-b21);
            p0[3 * l + 2] = 0.0 + (-b31);
            p1[3 * l] = 0.0 + (-b21);
            p1[3 * l + 1] = 0.0 + (-b22);
            p1[3 * l + 2] = 0.0 + (-b32);
            p2[3 * l] = 0.0 + (-b31);
            p2[3 * l + 1] = 0.0 + (-b32);
            p2[3 * l + 2] = 0.0 + (-b33);
            a11 += b11, a21 += b21, a31 += b31;
            a22 += b22, a32 += b32, a33 += b33;
          }
        g11[k] = a11, g21[k] = a21, g31[k] = a31;
        g22[k] = a22, g32[k] = a32, g33[k] = a33;
      }
      SIMD_LOOP
      for (int l = 0; l < k; l++)
        {
          g11[l] += h11[l], g21[l] += h21[l], g31[l] += h31[l];
          g22[l] += h22[l], g32[l] += h32[l], g33[l] += h33[l];
        }
    }
  for (int a = 0; a < n; a++)
    {
      dg[a].a = (v4){ g11[a], g22[a], g33[a], g21[a] };
      dg[a].b = (v4){ g31[a], g32[a], 0.0, 0.0 };
    }

  TICK (2);
  /* ----------------------------------------------------------------------
     Bending: for every atom m, the pairs i > j of its partners that are
     partners of each other. While the terms of m are added, the blocks
     (m,x) of all partners x of m receive nothing else, so they are kept
     here (Rm, with the diagonal blocks Dn and dmm) and written back at the
     end; the blocks (m,i) and (i,i) are in registers while the terms of one
     i are added. Only the block (i,j) is added to in the packed array. For
     one i, the numbers that need divisions and a square root are computed
     for all j < i at once (up to the next multiple of the vector length vl;
     the results of the surplus are not used), then the terms are added in
     the order of j.  */
  for (int m = 0; m < n; m++)
    {
      int s0 = start[m], p = start[m + 1] - s0;
      if (p < 2)
        continue;
      cdp nx = sx + s0, ny = sy + s0, nz = sz + s0, nr = sd1 + s0,
          ne = sex + s0;
      const int *nb = nbr + s0;
      int have = 0; /* blocks loaded? */
      struct dblk dmm;
      int p8 = (p + vl - 1) & ~(vl - 1);
      SIMD_LOOP
      for (int b = 0; b < p8; b++)
        rinv[b] = 1.0 / nr[b];
      for (int a = 1; a < p; a++)
        {
          int i = nb[a];
          double xi = nx[a], yi = ny[a], zi = nz[a], ri = nr[a],
                 rii = rinv[a], emi = rkf * ne[a];
          const unsigned char *neari = nearm + (size_t) i * n;
          int a8 = (a + vl - 1) & ~(vl - 1);
          SIMD_LOOP
          for (int b = 0; b < a8; b++)
            {
              double xj = nx[b], yj = ny[b], zj = nz[b], rj = nr[b];
              double dot = xi * xj + yi * yj + zi * zj;
              double rr = ri * rj;
              double test = dot / rr;
              double c1 = yi * zj - zi * yj, c2 = zi * xj - xi * zj,
                     c3 = xi * yj - yi * xj;
              double rl2 = c1 * c1 + c2 * c2 + c3 * c3;
              double rl = rl2 < 1.0e-14 ? 0.0 : __builtin_sqrt (rl2);
              double sinphi = rl / rr;
              cosv[b] = test;
              fiv[b] = rii / sinphi;
              fjv[b] = rinv[b] / sinphi;
              gijv[b] = emi * ne[b];
              /* 0: no term, 1: the regular term, 2: three atoms on a line */
              kindv[b] = (!(test == 1.0) && rj > rzero && ri > rzero)
                           ? (sinphi > rzero ? 1.0 : 2.0)
                           : 0.0;
            }
          int nt = 0;
          for (int b = 0; b < a; b++)
            {
              int ok = (kindv[b] != 0.0) & neari[nb[b]];
              lst[nt] = b;
              nt += ok;
            }
          if (__builtin_expect (tiny != 0, 0))
            {
              /* the distance of i and j must not be (nearly) zero either */
              const int *posi = pos + (size_t) i * n;
              int nt2 = 0;
              for (int t = 0; t < nt; t++)
                if (sd1[posi[nb[lst[t]]]] > rzero)
                  lst[nt2++] = lst[t];
              nt = nt2;
            }
          if (nt == 0)
            continue;
          if (!have)
            {
              for (int b = 0; b < p; b++)
                {
                  Rm[b] = blk_load (hess, ro, m, nb[b]);
                  Dn[b] = dg[nb[b]];
                  U[b] = (v4){ nx[b] * rinv[b], ny[b] * rinv[b],
                               nz[b] * rinv[b], 0.0 };
                }
              dmm = dg[m];
              have = 1;
            }
          struct blk rmi = Rm[a];
          struct dblk dii = Dn[a];
          v4 ui = U[a];
          double *hi0 = hess + ro[3 * i], *hi1 = hess + ro[3 * i + 1],
                 *hi2 = hess + ro[3 * i + 2];
          for (int t = 0; t < nt; t++)
            {
              int b = lst[t];
              int j3 = 3 * nb[b];
              double g = gijv[b];
              if (__builtin_expect (kindv[b] == 2.0, 0))
                {
                  struct m33 bmi = m33_of (rmi), bmj = m33_of (Rm[b]),
                             mii = m33_of_dia (dii), mmm = m33_of_dia (dmm),
                             mjj = m33_of_dia (Dn[b]);
                  bend_linear (xi, yi, zi, ri, nr[b], g, m > i, m > nb[b],
                               bmi.t, bmj.t, hi0 + j3, hi1 + j3, hi2 + j3,
                               mii.t, mmm.t, mjj.t);
                  rmi = blk_of (bmi), Rm[b] = blk_of (bmj);
                  dii = dia_of_m33 (mii), dmm = dia_of_m33 (mmm),
                  Dn[b] = dia_of_m33 (mjj);
                  continue;
                }
              v4 uj = U[b];
              double c = cosv[b];
              v4 si = (ui * c - uj) * fiv[b];
              v4 sj = (c * uj - ui) * fjv[b];
              v4 sm = -si - sj;
              v4 wm = g * sm, wi = g * si, wj = g * sj;
              v4 si1 = rot1 (si), si2 = rot2 (si);
              v4 sj1 = rot1 (sj), sj2 = rot2 (sj);
              BLK_ADD (rmi, wm, si, si1, si2);
              BLK_ADD (Rm[b], wm, sj, sj1, sj2);
              DBLK_ADD (dii, wi, si);
              DBLK_ADD (dmm, wm, sm);
              DBLK_ADD (Dn[b], wj, sj);
              {
                /* block (i,j): the nine products by diagonals, then added
                   one by one */
                double pd[12];
                v4 q0 = wi * sj, q1 = wi * sj1, q2 = wi * sj2;
                memcpy (pd, &q0, 32);
                memcpy (pd + 4, &q1, 32);
                memcpy (pd + 8, &q2, 32);
                hi0[j3] += pd[0];
                hi0[j3 + 1] += pd[4];
                hi0[j3 + 2] += pd[8];
                hi1[j3] += pd[9];
                hi1[j3 + 1] += pd[1];
                hi1[j3 + 2] += pd[5];
                hi2[j3] += pd[6];
                hi2[j3 + 1] += pd[10];
                hi2[j3 + 2] += pd[2];
              }
            }
          Rm[a] = rmi, Dn[a] = dii;
        }
      if (have)
        {
          for (int b = 0; b < p; b++)
            {
              blk_store (hess, ro, m, nb[b], Rm[b]);
              dg[nb[b]] = Dn[b];
            }
          dg[m] = dmm;
        }
    }

  TICK (3);
  /* ----------------------------------------------------------------------
     Torsions: for every central bond j-k (k < j, partners), the atoms i
     and l among the common partners of j and k (see ddvopt for the
     formulas). A term has the force constant t = ei*ex(l) with
     ei = rkt*exp(p_ij)*exp(p_jk) and ex(l) = exp(p_kl), and is left out if
     t < tthr. The factors are not negative, and a rounded product does not
     decrease when a factor grows, so
       - no term of the bond passes if eub*max(ex) < tthr, where eub is ei
         with the largest exp(p_ij) and max(ex) the largest exp(p_kl) of
         all partners of j and k;
       - no term of an atom l passes if max(ei)*ex(l) < tthr,
       - no term of an atom i passes if ei*max(ex) < tthr,
         with the maxima over the common partners.
     Those bonds and atoms are dropped before anything is computed for
     them; the terms that remain are tested one by one as in ddvopt, and
     are added in its order. The geometry of an atom i or l is computed
     when its first term is.  */
  for (int j = 1; j < n; j++)
    for (int sjk = start[j]; sjk < start[j + 1]; sjk++)
      {
        int k = nbr[sjk];
        if (k > j)
          break;
        double ejk = sex[sjk];
        {
          double eub = rkt * exmax[j] * ejk;
          if (eub * exmax[k] < tthr)
            continue;
        }
        const int *posj = pos + (size_t) j * n;
        /* the common partners of j and k (the loops of this search have no
           branches that depend on the numbers) */
        int nc = 0;
        for (int s = start[k]; s < start[k + 1]; s++)
          {
            int x = nbr[s], sxj = posj[x];
            c_at[nc] = x, c_sk[nc] = s, c_sj[nc] = sxj;
            nc += sxj >= 0;
          }
        if (nc == 0)
          continue;
        double emax, lmax;
        {
          double e0 = 0.0, e1 = 0.0, m0 = 0.0, m1 = 0.0;
          int c = 0;
          for (; c + 1 < nc; c += 2)
            {
              double la = sex[c_sk[c]], lb = sex[c_sk[c + 1]];
              double ea = rkt * sex[c_sj[c]] * ejk,
                     eb = rkt * sex[c_sj[c + 1]] * ejk;
              c_ex[c] = la, c_ex[c + 1] = lb;
              c_ei[c] = ea, c_ei[c + 1] = eb;
              e0 = ea > e0 ? ea : e0, e1 = eb > e1 ? eb : e1;
              m0 = la > m0 ? la : m0, m1 = lb > m1 ? lb : m1;
            }
          if (c < nc)
            {
              double la = sex[c_sk[c]];
              double ea = rkt * sex[c_sj[c]] * ejk;
              c_ex[c] = la, c_ei[c] = ea;
              e0 = ea > e0 ? ea : e0;
              m0 = la > m0 ? la : m0;
            }
          emax = e1 > e0 ? e1 : e0;
          lmax = m1 > m0 ? m1 : m0;
        }
        if (emax * lmax < tthr)
          continue;

        /* G = r_j - r_k: the stored vector is r_k - r_j */
        double g1 = -sx[sjk], g2 = -sy[sjk], g3 = -sz[sjk];
        double gg = sd2[sjk], gn = sd1[sjk];

        /* the atoms l: angle j-k-l within range */
        int nl = 0;
        for (int c = 0; c < nc; c++)
          {
            int s = c_sk[c];
            double hg = sx[s] * g1 + sy[s] * g2 + sz[s] * g3;
            int ok = !(emax * c_ex[c] < tthr)
                     & !(hg * hg > cmax2 * (sd2[s] * gg));
            lst[nl] = c;
            w_pe[nl] = hg;
            nl += ok;
          }
        if (nl == 0)
          continue;
        for (int ql = 0; ql < nl; ql++)
          {
            int c = lst[ql];
            l_at[ql] = c_at[c], l_ex[ql] = c_ex[c];
            L[ql].atom = c_at[c], L[ql].slot = c_sk[c], L[ql].hg = w_pe[ql];
            L[ql].ready = 0, L[ql].t = 0.0;
          }
        /* the atoms i that can have a term */
        int ni = 0;
        for (int c = 0; c < nc; c++)
          {
            c_il[ni] = c;
            ni += !(c_ei[c] * lmax < tthr);
          }

        struct dblk hjj, hkk;
        struct blk hjk;
        hjj.a = hjj.b = (v4){ 0.0, 0.0, 0.0, 0.0 };
        hkk = hjj;
        hjk.d0 = hjk.d1 = hjk.d2 = hjj.a;
        int nterm = 0;
        for (int qi = 0; qi < ni; qi++)
          {
            int c = c_il[qi];
            double e = c_ei[c];
            int i = c_at[c];
            /* the atoms l of this i: partners of i, t not below tthr */
            const unsigned char *neari = nearm + (size_t) i * n;
            int np = 0;
            for (int ql = 0; ql < nl; ql++)
              {
                int ok = neari[l_at[ql]] & !(e * l_ex[ql] < tthr);
                lst[np] = ql;
                np += ok;
              }
            if (np == 0)
              continue;
            /* angle i-j-k within range */
            int s = c_sj[c];
            double fx = sx[s], fy = sy[s], fz = sz[s], ff = sd2[s];
            double fg = fx * g1 + fy * g2 + fz * g3;
            if (fg * fg > cmax2 * (ff * gg))
              continue;
            double a1 = fy * g3 - fz * g2, a2 = fz * g1 - fx * g3,
                   a3 = fx * g2 - fy * g1;
            double aa = a1 * a1 + a2 * a2 + a3 * a3;
            double ci = sd1[s] / aa;
            double cfa = fg / aa;
            v4 av = (v4){ a1, a2, a3, 0.0 };
            v4 si = -(ci * av);
            double ti = 0.0;
            v4 tsj = (v4){ 0.0, 0.0, 0.0, 0.0 }, tsk = tsj;
            for (int t = 0; t < np; t++)
              {
                struct lcand *q = &L[lst[t]];
                int l = q->atom;
                if (!q->ready)
                  {
                    int sl_ = q->slot;
                    double hx = sx[sl_], hy = sy[sl_], hz = sz[sl_];
                    double b1 = hy * g3 - hz * g2, b2 = hz * g1 - hx * g3,
                           b3 = hx * g2 - hy * g1;
                    double bb = b1 * b1 + b2 * b2 + b3 * b3;
                    double hn = sd1[sl_];
                    double gb = gn / bb;
                    q->bv = (v4){ b1, b2, b3, 0.0 };
                    q->rhn = 1.0 / hn;
                    q->chb = q->hg / (bb * hn);
                    q->sl = (v4){ gb * b1, gb * b2, gb * b3, 0.0 };
                    q->sj = (v4){ 0.0, 0.0, 0.0, 0.0 };
                    q->sk = (v4){ 0.0, 0.0, 0.0, 0.0 };
                    q->ready = 1;
                  }
                double tij = e * l_ex[lst[t]];
                v4 sl = q->sl;
                v4 sj = (ci + cfa * q->rhn) * av - q->chb * q->bv;
                v4 sk = -(si + sj + sl);
                /* block (i,l): (t*s_i) s_l^T in the rows of i if i > l,
                   (t*s_l) s_i^T in the rows of l otherwise */
                {
                  v4q il = (v4q){ 0, 0, 0, 0 } - (long long) (i > l);
                  v4 va = sel (il, si, sl), vb = sel (il, sl, si);
                  int hi = i > l ? i : l, lo = i > l ? l : i;
                  v4 w = tij * va;
                  double pd[12];
                  v4 q0 = w * vb, q1 = w * rot1 (vb), q2 = w * rot2 (vb);
                  memcpy (pd, &q0, 32);
                  memcpy (pd + 4, &q1, 32);
                  memcpy (pd + 8, &q2, 32);
                  double *ph0 = hess + ro[3 * hi] + 3 * lo,
                         *ph1 = hess + ro[3 * hi + 1] + 3 * lo,
                         *ph2 = hess + ro[3 * hi + 2] + 3 * lo;
                  ph0[0] += pd[0];
                  ph0[1] += pd[4];
                  ph0[2] += pd[8];
                  ph1[0] += pd[9];
                  ph1[1] += pd[1];
                  ph1[2] += pd[5];
                  ph2[0] += pd[6];
                  ph2[1] += pd[10];
                  ph2[2] += pd[2];
                }
                v4 vj = tij * sj, vk = tij * sk;
                ti += tij;
                tsj += vj;
                tsk += vk;
                q->t += tij;
                q->sj += vj;
                q->sk += vk;
                v4 sk1 = rot1 (sk), sk2 = rot2 (sk);
                DBLK_ADD (hjj, vj, sj);
                DBLK_ADD (hkk, vk, sk);
                BLK_ADD (hjk, vj, sk, sk1, sk2);
              }
            nterm += np;
            if (ti != 0.0)
              {
                add_diag (dg, i, ti, si);
                add_outer (hess, ro, i, j, si, tsj);
                add_outer (hess, ro, i, k, si, tsk);
              }
          }
        if (nterm == 0)
          continue;
        {
          struct m33 mjk = m33_of (hjk);
          dg[j].a += hjj.a, dg[j].b += hjj.b;
          dg[k].a += hkk.a, dg[k].b += hkk.b;
          for (int c1 = 0; c1 < 3; c1++)
            {
              double *pjk = hess + ro[3 * j + c1] + 3 * k;
              pjk[0] += mjk.t[c1][0];
              pjk[1] += mjk.t[c1][1];
              pjk[2] += mjk.t[c1][2];
            }
        }
        for (int ql = 0; ql < nl; ql++)
          {
            struct lcand *q = &L[ql];
            if (!q->ready || q->t == 0.0)
              continue;
            add_diag (dg, q->atom, q->t, q->sl);
            add_outer (hess, ro, j, q->atom, q->sj, q->sl);
            add_outer (hess, ro, k, q->atom, q->sk, q->sl);
          }
      }

  /* the blocks on the diagonal */
  for (int a = 0; a < n; a++)
    {
      struct dblk d = dg[a];
      double *p0 = hess + ro[3 * a] + 3 * a, *p1 = hess + ro[3 * a + 1] + 3 * a,
             *p2 = hess + ro[3 * a + 2] + 3 * a;
      p0[0] = d.a[0];
      p1[0] = d.a[3], p1[1] = d.a[1];
      p2[0] = d.b[0], p2[1] = d.b[1], p2[2] = d.a[2];
    }

  TICK (4);
  arena_free (&ar);
  TICK (5);
  return 0;
}

/* ------------------------------------------------------------------------- */

#define MH_PARAMS                                                             \
  (int n, const double *cart, double *hess, const int *irow,                  \
   const double *c6at, const double *vdwat, const double *rav,                \
   const double *aav, const double *gamt, const double *par)
/* the last argument: numbers that one instruction of the loops works on */
#define MH_ARGS(vl)                                                           \
  (n, cart, hess, irow, c6at, vdwat, rav, aav, gamt, par, gfnff_vexp, vl)

static int mh_base MH_PARAMS { return mh_body MH_ARGS (2); }
MH_AVX2 static int mh_avx2 MH_PARAMS { return mh_body MH_ARGS (4); }
MH_AVX512 static int mh_avx512 MH_PARAMS { return mh_body MH_ARGS (8); }

/* 0: the Fortran loops, 1: baseline, 2: AVX2, 3: AVX-512; -1: not chosen */
static int mh_level = -1;

static int
mh_choose (void)
{
  int max = 3, base = 0, level = 0;
  const char *s = getenv ("CREST_MH_KERNELS");
  if (s != NULL)
    {
      if (strcmp (s, "fortran") == 0)
        max = 0;
      else if (strcmp (s, "base") == 0)
        max = 1, base = 1;
      else if (strcmp (s, "avx2") == 0)
        max = 2;
    }
  if (gfnff_vexp == NULL)
    max = 0;
  __builtin_cpu_init ();
  if (max >= 3 && __builtin_cpu_supports ("avx512f")
      && __builtin_cpu_supports ("avx512dq")
      && __builtin_cpu_supports ("avx512vl")
      && __builtin_cpu_supports ("avx512bw"))
    level = 3;
  else if (max >= 2 && __builtin_cpu_supports ("avx2"))
    level = 2;
  else if (max >= 1 && base)
    /* Without AVX2 the Fortran loops are the faster ones (this code is
       written for registers of four numbers): the baseline version is for
       tests, on request only.  */
    level = 1;
  return level;
}

int
crest_mh_level (void)
{
  int level = __atomic_load_n (&mh_level, __ATOMIC_RELAXED);
  if (level < 0)
    {
      level = mh_choose ();
      __atomic_store_n (&mh_level, level, __ATOMIC_RELAXED);
    }
  return level;
}

/* For tests: use this version from now on (-1: choose again). A version
   the CPU does not have must not be set.  */
void
crest_mh_set_level (int level)
{
  __atomic_store_n (&mh_level, level, __ATOMIC_RELAXED);
}

int
crest_mh_build MH_PARAMS
{
  switch (crest_mh_level ())
    {
    case 3:
      return mh_avx512 (n, cart, hess, irow, c6at, vdwat, rav, aav, gamt, par);
    case 2:
      return mh_avx2 (n, cart, hess, irow, c6at, vdwat, rav, aav, gamt, par);
    case 1:
      return mh_base (n, cart, hess, irow, c6at, vdwat, rav, aav, gamt, par);
    default:
      return 1;
    }
}

#else /* another compiler or architecture: the Fortran loops */

int
crest_mh_level (void)
{
  return 0;
}

void
crest_mh_set_level (int level)
{
  (void) level;
}

int
crest_mh_build (int n, const double *cart, double *hess, const int *irow,
                const double *c6at, const double *vdwat, const double *rav,
                const double *aav, const double *gamt, const double *par)
{
  (void) n, (void) cart, (void) hess, (void) irow, (void) c6at, (void) vdwat;
  (void) rav, (void) aav, (void) gamt, (void) par;
  return 1;
}

#endif
