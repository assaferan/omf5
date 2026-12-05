/*****************************************************************
 *
 * Package : omf5 - orthogonal modular forms of rank 5
 * Filename : canonical.c
 *
 * Description: A canonical gram matrix for the isometry class
 *              of a lattice, by a deterministic Minkowski
 *              reduction.
 *
 *****************************************************************
 */

// System dependencies

#include <math.h>
#include <stdlib.h>
#include <string.h>

// Required packages dependencies

#include <flint/fmpz.h>
#include <flint/fmpz_mat.h>

// Self dependencies

#include "canonical.h"

/* The basis b_0, ..., b_4 is searched depth first. At level i, b_i runs over the vectors of least norm
   that extend b_0, ..., b_{i-1} to a basis, with both signs, and a branch stops as soon as the part of the
   gram matrix it fixed is larger than that of the least one found. The vectors for the levels 0 to 3 come
   from a list of the vectors of norm at most a bound; when a level finds no vector extending the basis
   in it, and the branch could still give the least gram matrix, the search runs again with twice the
   bound. The last vector is a closest vector problem: the vectors completing b_0, ..., b_3 to a basis
   are +-(w + span(b_0, ..., b_3)), for a w found with Bezout's identity.

   Whether a vector v extends b_0, ..., b_{i-1} is tested with a matrix P of 5 - i rows mapping Z^5 onto
   Z^(5-i) with kernel span(b_0, ..., b_{i-1}): v extends them exactly when P v is primitive. At the last
   level P is a single row, and the completions are the v with P v = +-1.

   The bounds below keep the arithmetic in 64 bits: with the entries of q at most CANON_MAX_GRAM, and those
   of the vectors, P and w at most CANON_MAX_VEC, the products in the search fit. The closest vector
   problem, whose terms are larger, is computed in 128 bits. When a bound is exceeded, the search fails.
   It also fails after CANON_MAX_NODES nodes of the enumeration of the short vectors, which in a basis far
   from reduced may otherwise take very long.

   Changing the sign of every vector of a basis does not change its gram matrix, so b_0 is only taken with
   one sign, and the bases found are counted twice.

   The bases giving the least gram matrix are g B_0 for the automorphisms g and the first of them B_0,
   so when they are kept the automorphisms are found from them: g = B_k B_0^-1. */

#define N QF_RANK
#define SEQ_LEN (N * (N + 1) / 2)

#define CANON_MAX_GRAM (((Z64)1) << 20)
#define CANON_MAX_VEC (((Z64)1) << 16)
#define CANON_MAX_BOUND (((Z64)1) << 40)
#define CANON_MAX_VECS (1 << 16)
#define CANON_MAX_NODES (1 << 22)
#define CANON_MAX_MINS 256
#define CANON_MAX_RECENTER 8
// the bases kept for the automorphisms: an automorphism group of rank 5 has order at most 3840
#define CANON_MAX_TIES 2048
// the largest entry of an automorphism, or of the inverse of a basis giving the least gram matrix
#define CANON_MAX_AUT_ENTRY (((Z64)1) << 20)

typedef struct {
  Z64 v[N];
  Z64 qv[N];   // q v
  Z64 norm;
} canon_vec_t;

typedef struct {
  const Z64 (*q)[N];
  canon_vec_t* vecs;
  int num_vecs, cap_vecs;
  slong num_nodes;
  Z64 bound;
  Z64 basis[N][N];
  Z64 qb[N][N];   // q basis[i]
  Z64 seq[SEQ_LEN];
  Z64 best[SEQ_LEN];
  Z64 best_basis[N][N];
  bool have_best;
  slong count;
  // when not NULL, the bases giving the least gram matrix found so far, num_ties of them
  Z64 (*ties)[N][N];
  slong num_ties, cap_ties;
  bool incomplete;
  bool overflow;
} canon_t;

static inline Z64 canon_abs(Z64 a)
{
  return (a < 0) ? -a : a;
}

static inline Z64 canon_dot(const Z64* u, const Z64* v)
{
  Z64 t;
  int j;

  t = 0;
  for (j = 0; j < N; j++)
    t += u[j] * v[j];

  return t;
}

/* ---- the vectors of norm at most c->bound up to sign (Fincke-Pohst), sorted by norm ---- */

static void canon_vecs_rec(canon_t* c, double A[N][N], int i, Z64* x, double partial)
{
  double center, r, lo, hi, d;
  canon_vec_t* s;
  Z64 xi, t;
  int j, k, nz;

  if (++(c->num_nodes) > CANON_MAX_NODES) {
    c->overflow = true;
    return;
  }
  center = 0;
  for (j = i+1; j < N; j++)
    center -= A[i][j] * (double)x[j];
  r = ((double)c->bound + 0.5 - partial) / A[i][i];
  if (r < 0)
    return;
  r = sqrt(r);
  lo = ceil(center - r);
  hi = floor(center + r);
  if ((lo < -(double)CANON_MAX_VEC) || (hi > (double)CANON_MAX_VEC)) {
    c->overflow = true;
    return;
  }
  for (xi = (Z64)lo; (xi <= (Z64)hi) && (!c->overflow); xi++) {
    x[i] = xi;
    if (i > 0) {
      d = (double)xi - center;
      canon_vecs_rec(c, A, i-1, x, partial + A[i][i] * d * d);
      continue;
    }
    // one of v, -v: the one with its first nonzero coordinate positive
    for (nz = 0; (nz < N) && (x[nz] == 0); nz++);
    if ((nz == N) || (x[nz] < 0))
      continue;
    if (c->num_vecs == c->cap_vecs) {
      if (c->cap_vecs == CANON_MAX_VECS) {
	c->overflow = true;
	return;
      }
      c->cap_vecs *= 2;
      s = (canon_vec_t*)realloc(c->vecs, c->cap_vecs * sizeof(canon_vec_t));
      if (s == NULL) {
	c->overflow = true;
	return;
      }
      c->vecs = s;
    }
    s = c->vecs + c->num_vecs;
    for (j = 0; j < N; j++) {
      s->v[j] = x[j];
      t = 0;
      for (k = 0; k < N; k++)
	t += c->q[j][k] * x[k];
      s->qv[j] = t;
    }
    s->norm = canon_dot(s->v, s->qv);
    // the rounding of A may let in a vector of larger norm
    if (s->norm <= c->bound)
      c->num_vecs++;
  }
  x[i] = 0;

  return;
}

static int canon_vec_cmp(const void* a, const void* b)
{
  const canon_vec_t* s = (const canon_vec_t*)a;
  const canon_vec_t* t = (const canon_vec_t*)b;
  int j;

  if (s->norm != t->norm)
    return (s->norm < t->norm) ? -1 : 1;
  for (j = 0; j < N; j++)
    if (s->v[j] != t->v[j])
      return (s->v[j] < t->v[j]) ? -1 : 1;

  return 0;
}

static void canon_vecs(canon_t* c)
{
  double A[N][N];
  Z64 x[N];
  int i, j, k;

  // q(x) = sum_i A[i][i] (x_i + sum_{j > i} A[i][j] x_j)^2
  for (i = 0; i < N; i++)
    for (j = 0; j < N; j++)
      A[i][j] = (double)c->q[i][j];
  for (i = 0; i < N; i++)
    for (j = i+1; j < N; j++) {
      A[j][i] = A[i][j];
      A[i][j] /= A[i][i];
      for (k = i+1; k <= j; k++)
	A[k][j] -= A[k][i] * A[i][j];
    }
  for (i = 0; i < N; i++)
    x[i] = 0;
  c->num_vecs = 0;
  c->num_nodes = 0;
  canon_vecs_rec(c, A, N-1, x, 0);
  if (!c->overflow)
    qsort(c->vecs, c->num_vecs, sizeof(canon_vec_t), canon_vec_cmp);

  return;
}

/* ---- the projections P ---- */

static Z64 canon_gcd(Z64 a, Z64 b)
{
  Z64 t;

  a = canon_abs(a);
  b = canon_abs(b);
  while (b != 0) {
    t = a % b;
    a = b;
    b = t;
  }

  return a;
}

static inline void canon_proj(Z64* pv, const Z64 P[N][N], int r, const Z64* v)
{
  int j;

  for (j = 0; j < r; j++)
    pv[j] = canon_dot(P[j], v);

  return;
}

static inline bool canon_is_primitive(const Z64* pv, int r)
{
  Z64 g;
  int j;

  for (j = 0; j < r; j++)
    if ((pv[j] == 1) || (pv[j] == -1))
      return true;
  g = 0;
  for (j = 0; (j < r) && (g != 1); j++)
    g = canon_gcd(g, pv[j]);

  return (g == 1);
}

/* Pn = the projection after adding v to the basis, from pv = P v primitive: unimodular row operations
   bring pv to +-e_m, and then row m is dropped. Returns false when an entry is too large. */
static bool canon_proj_next(Z64 Pn[N][N], const Z64 P[N][N], int r, const Z64* pv)
{
  Z64 c[N], q, t;
  int j, k, m, n;

  memcpy(Pn, P, r * sizeof(P[0]));
  memcpy(c, pv, r * sizeof(Z64));
  m = 0;
  do {
    m = -1;
    for (j = 0; j < r; j++)
      if ((c[j] != 0) && ((m < 0) || (canon_abs(c[j]) < canon_abs(c[m]))))
	m = j;
    n = 0;
    for (j = 0; j < r; j++)
      if ((j != m) && (c[j] != 0)) {
	q = c[j] / c[m];
	c[j] -= q * c[m];
	for (k = 0; k < N; k++) {
	  if (__builtin_mul_overflow(q, Pn[m][k], &t) || __builtin_sub_overflow(Pn[j][k], t, &(Pn[j][k])))
	    return false;
	}
	n += (c[j] != 0);
      }
  } while (n > 0);
  for (j = m; j < r-1; j++)
    memcpy(Pn[j], Pn[j+1], sizeof(Pn[0]));
  for (j = 0; j < r-1; j++)
    for (k = 0; k < N; k++)
      if (canon_abs(Pn[j][k]) > CANON_MAX_VEC)
	return false;

  return true;
}

/* ---- the search ---- */

static inline int canon_seq_cmp(const Z64* seq, const Z64* best, int len)
{
  int i;

  for (i = 0; i < len; i++)
    if (seq[i] != best[i])
      return (seq[i] < best[i]) ? -1 : 1;

  return 0;
}

static void canon_leaf(canon_t* c)
{
  Z64 (*t)[N][N];
  int cmp;

  cmp = c->have_best ? canon_seq_cmp(c->seq, c->best, SEQ_LEN) : -1;
  if (cmp < 0) {
    memcpy(c->best, c->seq, sizeof(c->best));
    memcpy(c->best_basis, c->basis, sizeof(c->best_basis));
    c->have_best = true;
    c->count = 1;
    c->num_ties = 0;
  }
  else if (cmp == 0)
    c->count++;
  else
    return;

  if (c->ties == NULL)
    return;
  if (c->num_ties == c->cap_ties) {
    if (c->cap_ties >= CANON_MAX_TIES) {
      c->overflow = true;
      return;
    }
    t = (Z64 (*)[N][N])realloc(c->ties, 2 * c->cap_ties * sizeof(c->ties[0]));
    if (t == NULL) {
      c->overflow = true;
      return;
    }
    c->ties = t;
    c->cap_ties *= 2;
  }
  memcpy(c->ties[c->num_ties], c->basis, sizeof(c->ties[0]));
  c->num_ties++;

  return;
}

/* x with sum_k x_k a_k = 1, for a of gcd 1. Returns false when an entry is too large. */
static bool canon_bezout(Z64* x, const Z64* a)
{
  Z64 g, q, t, r0, r1, s0, s1, t0, t1;
  int j, k;

  for (j = 0; j < N; j++)
    x[j] = 0;
  g = 0;
  for (k = 0; k < N; k++) {
    // s0 g + t0 a_k = gcd(g, a_k)
    r0 = g; r1 = a[k]; s0 = 1; s1 = 0; t0 = 0; t1 = 1;
    while (r1 != 0) {
      q = r0 / r1;
      t = r0 - q * r1; r0 = r1; r1 = t;
      t = s0 - q * s1; s0 = s1; s1 = t;
      t = t0 - q * t1; t0 = t1; t1 = t;
    }
    if (r0 < 0) {
      r0 = -r0; s0 = -s0; t0 = -t0;
    }
    for (j = 0; j < k; j++)
      if (__builtin_mul_overflow(x[j], s0, &(x[j])))
	return false;
    x[k] = t0;
    g = r0;
  }
  if (g != 1)
    return false;
  for (j = 0; j < N; j++)
    if (canon_abs(x[j]) > CANON_MAX_VEC)
      return false;

  return true;
}

/* The last vector: the least Q(w + sum_j x_j b_j), with the ties broken by the rest of the gram matrix.
   cof is the last projection, so the completions are the v with cof . v = +-1. */
static void canon_last(canon_t* c, const Z64* cof, int len)
{
  Z64 w[N], qw[N], G[N-1][N-1], h[N-1], x[N-1], lo[N-1], hi[N-1], r[N-1], mins[CANON_MAX_MINS][N-1];
  double A[N-1][N-1], cstar[N-1], z[N-1], partial[N], R, center, d;
  __int128 f, best_f, t;
  int i, j, k, l, lev, num_min, iter, sgn;
  bool moved;

  if (!canon_bezout(w, cof)) {
    c->overflow = true;
    return;
  }
  // f(x) = Q(w + sum_j x_j b_j) - Q(w) = x^T G x + 2 h.x
  for (i = 0; i < N-1; i++)
    for (j = 0; j < N-1; j++)
      G[i][j] = canon_dot(c->basis[i], c->qb[j]);
  // G = U^T D U, with D on the diagonal of A and U above it
  for (i = 0; i < N-1; i++)
    for (j = 0; j < N-1; j++)
      A[i][j] = (double)G[i][j];
  for (i = 0; i < N-1; i++)
    for (j = i+1; j < N-1; j++) {
      A[j][i] = A[i][j];
      A[i][j] /= A[i][i];
      for (k = i+1; k <= j; k++)
	A[k][j] -= A[k][i] * A[i][j];
    }
  // the center -G^-1 h, after moving w by the lattice vector of the rounded center while it is not
  // near 0, so that it is found accurately
  for (iter = 0; ; iter++) {
    for (i = 0; i < N-1; i++)
      h[i] = canon_dot(w, c->qb[i]);
    for (i = 0; i < N-1; i++) {
      z[i] = -(double)h[i];
      for (j = 0; j < i; j++)
	z[i] -= A[j][i] * z[j];
    }
    for (i = N-2; i >= 0; i--) {
      cstar[i] = z[i] / A[i][i];
      for (j = i+1; j < N-1; j++)
	cstar[i] -= A[i][j] * cstar[j];
    }
    moved = false;
    for (i = 0; i < N-1; i++) {
      if (fabs(cstar[i]) > (double)CANON_MAX_VEC) {
	c->overflow = true;
	return;
      }
      r[i] = (Z64)round(cstar[i]);
      moved = moved || (fabs(cstar[i]) > 0.75);
    }
    if (!moved)
      break;
    if (iter == CANON_MAX_RECENTER) {
      c->overflow = true;
      return;
    }
    for (k = 0; k < N; k++) {
      t = w[k];
      for (j = 0; j < N-1; j++)
	t += (__int128)r[j] * c->basis[j][k];
      if ((t > CANON_MAX_VEC) || (t < -CANON_MAX_VEC)) {
	c->overflow = true;
	return;
      }
      w[k] = (Z64)t;
    }
  }
  // the radius, from the rounded center
  for (i = 0; i < N-1; i++)
    z[i] = (double)r[i] - cstar[i];
  R = 0;
  for (i = 0; i < N-1; i++)
    for (j = 0; j < N-1; j++)
      R += z[i] * (double)G[i][j] * z[j];
  R += 1e-6 * (1 + R);

  // the x with (x - x*)^T G (x - x*) <= R, keeping those of least f
  best_f = 0;
  num_min = 0;
  lev = N-2;
  partial[N-1] = 0;
  for (;;) {
    center = cstar[lev];
    for (j = lev+1; j < N-1; j++)
      center -= A[lev][j] * ((double)x[j] - cstar[j]);
    d = (R - partial[lev+1]) / A[lev][lev];
    if (d < 0) {
      lo[lev] = 1;
      hi[lev] = 0;
    }
    else {
      d = sqrt(d);
      if ((center - d < -(double)CANON_MAX_VEC) || (center + d > (double)CANON_MAX_VEC)) {
	c->overflow = true;
	return;
      }
      lo[lev] = (Z64)ceil(center - d);
      hi[lev] = (Z64)floor(center + d);
    }
    x[lev] = lo[lev];
    for (;;) {
      if (x[lev] > hi[lev]) {
	lev++;
	if (lev == N-1)
	  goto enumerated;
	x[lev]++;
	continue;
      }
      center = cstar[lev];
      for (j = lev+1; j < N-1; j++)
	center -= A[lev][j] * ((double)x[j] - cstar[j]);
      d = (double)x[lev] - center;
      partial[lev] = partial[lev+1] + A[lev][lev] * d * d;
      if (lev > 0) {
	lev--;
	break;
      }
      f = 0;
      for (i = 0; i < N-1; i++) {
	t = 2 * (__int128)h[i];
	for (j = 0; j < N-1; j++)
	  t += (__int128)G[i][j] * x[j];
	f += t * x[i];
      }
      if ((num_min == 0) || (f < best_f)) {
	best_f = f;
	num_min = 0;
      }
      if (f == best_f) {
	if (num_min == CANON_MAX_MINS) {
	  c->overflow = true;
	  return;
	}
	memcpy(mins[num_min], x, sizeof(mins[0]));
	num_min++;
      }
      x[lev]++;
    }
  }
 enumerated:
  if (num_min == 0) {
    // cannot happen, as the rounded center is in the ellipsoid
    c->overflow = true;
    return;
  }

  for (k = 0; k < N; k++) {
    qw[k] = 0;
    for (j = 0; j < N; j++)
      qw[k] += c->q[k][j] * w[j];
  }
  best_f += canon_dot(w, qw);
  if ((best_f > CANON_MAX_BOUND) || (best_f <= 0)) {
    c->overflow = true;
    return;
  }
  c->seq[len] = (Z64)best_f;
  for (l = 0; l < num_min; l++) {
    for (sgn = 1; sgn >= -1; sgn -= 2) {
      for (j = 0; j < N-1; j++) {
	// B(b_j, v) for v = sgn (w + sum_k x_k b_k)
	t = h[j];
	for (k = 0; k < N-1; k++)
	  t += (__int128)G[j][k] * mins[l][k];
	if ((t > CANON_MAX_BOUND) || (t < -CANON_MAX_BOUND)) {
	  c->overflow = true;
	  return;
	}
	c->seq[len + 1 + j] = sgn * (Z64)t;
      }
      if (c->have_best && (canon_seq_cmp(c->seq, c->best, len + N) > 0))
	continue;
      // |w|, |x_k| and the entries of b_k are at most CANON_MAX_VEC = 2^16, so the entries are below 2^35
      for (k = 0; k < N; k++) {
	c->basis[N-1][k] = w[k];
	for (j = 0; j < N-1; j++)
	  c->basis[N-1][k] += mins[l][j] * c->basis[j][k];
	c->basis[N-1][k] *= sgn;
      }
      canon_leaf(c);
    }
  }

  return;
}

static void canon_dfs(canon_t* c, int i, int len, const Z64 P[N][N], int start)
{
  Z64 pv[N], Pn[N][N], target, dots[N];
  int a, b, j, s, found;
  bool have_pn;

  if (i == N-1) {
    canon_last(c, P[0], len);
    return;
  }

  // the least norm of a vector extending the basis. A vector extending b_0, ..., b_{i-1} extends
  // b_0, ..., b_{i-2}, so the vectors before the one found by the last level do not.
  found = -1;
  target = 0;
  for (a = start; (a < c->num_vecs) && (found < 0); a++) {
    canon_proj(pv, P, N-i, c->vecs[a].v);
    if (canon_is_primitive(pv, N-i)) {
      found = a;
      target = c->vecs[a].norm;
    }
  }
  if (found < 0) {
    // the bound matters, unless this branch is already worse than the best one
    if ((!c->have_best) || (canon_seq_cmp(c->seq, c->best, len) <= 0))
      c->incomplete = true;
    return;
  }

  for (a = found; (a < c->num_vecs) && (c->vecs[a].norm == target) && (!c->overflow); a++) {
    canon_proj(pv, P, N-i, c->vecs[a].v);
    if (!canon_is_primitive(pv, N-i))
      continue;
    // the products B(b_b, v) of the earlier vectors with v; with the sign s of v they are s times these
    for (b = 0; b < i; b++)
      dots[b] = canon_dot(c->basis[b], c->vecs[a].qv);
    // the next projection is found once a sign of v is not already worse than the best basis
    have_pn = false;
    for (s = 1; s >= ((i == 0) ? 1 : -1); s -= 2) {
      c->seq[len] = target;
      for (b = 0; b < i; b++)
	c->seq[len + 1 + b] = s * dots[b];
      if (c->have_best && (canon_seq_cmp(c->seq, c->best, len + 1 + i) > 0))
	continue;
      if (!have_pn) {
	if (!canon_proj_next(Pn, P, N-i, pv)) {
	  c->overflow = true;
	  return;
	}
	have_pn = true;
      }
      for (j = 0; j < N; j++) {
	c->basis[i][j] = s * c->vecs[a].v[j];
	c->qb[i][j] = s * c->vecs[a].qv[j];
      }
      canon_dfs(c, i+1, len + 1 + i, Pn, found);
    }
  }

  return;
}

/* The search, keeping the bases which give the least gram matrix when c->ties is not NULL. Returns false
   when it fails. */
static bool canon_run(canon_t* c, const square_matrix_t q)
{
  Z64 d[N], t, P[N][N];
  int i, j;

  for (i = 0; i < N; i++)
    for (j = 0; j < N; j++)
      if ((q[i][j] > CANON_MAX_GRAM) || (q[i][j] < -CANON_MAX_GRAM))
	return false;

  c->q = (const Z64 (*)[N])q;
  // the 4th least diagonal entry: the first 4 levels have a vector of norm at most it in the greedy branch
  for (i = 0; i < N; i++)
    d[i] = q[i][i];
  for (i = 0; i < N; i++)
    for (j = i+1; j < N; j++)
      if (d[j] < d[i]) {
	t = d[i];
	d[i] = d[j];
	d[j] = t;
      }
  c->bound = d[N-2];
  c->cap_vecs = 64;
  c->vecs = (canon_vec_t*)malloc(c->cap_vecs * sizeof(canon_vec_t));
  if (c->vecs == NULL)
    return false;
  c->overflow = false;
  for (i = 0; i < N; i++)
    for (j = 0; j < N; j++)
      P[i][j] = (i == j);

  for (;;) {
    canon_vecs(c);
    c->have_best = false;
    c->count = 0;
    c->num_ties = 0;
    c->incomplete = false;
    if (!c->overflow)
      canon_dfs(c, 0, 0, P, 0);
    if (c->overflow)
      break;
    if ((!c->incomplete) && c->have_best)
      break;
    if (2 * c->bound > CANON_MAX_BOUND) {
      c->overflow = true;
      break;
    }
    c->bound *= 2;
  }
  free(c->vecs);

  return !c->overflow;
}

bool square_matrix_canonical_form(square_matrix_t canon, slong* num_auts, const square_matrix_t q)
{
  square_matrix_t basis;

  return square_matrix_canonical_form_basis(canon, basis, num_auts, q);
}

bool square_matrix_canonical_form_basis(square_matrix_t canon, square_matrix_t basis, slong* num_auts,
					const square_matrix_t q)
{
  canon_t c;
  int i, j, pos;

  c.ties = NULL;
  if (!canon_run(&c, q))
    return false;

  // the gram matrix from the sequence q11; q22, q12; q33, q13, q23; ...
  pos = 0;
  for (i = 0; i < N; i++) {
    canon[i][i] = c.best[pos++];
    for (j = 0; j < i; j++) {
      canon[j][i] = c.best[pos];
      canon[i][j] = c.best[pos++];
    }
  }
  // the vectors of the basis are its columns
  for (i = 0; i < N; i++)
    for (j = 0; j < N; j++)
      basis[i][j] = c.best_basis[j][i];
  *num_auts = 2 * c.count;

  return true;
}

bool square_matrix_automorphisms(square_matrix_t** auts, slong* num_auts, const square_matrix_t q)
{
  canon_t c;
  fmpz_mat_t B, B_inv;
  fmpz_t den;
  Z64 inv[N][N];
  __int128 t;
  square_matrix_t* g;
  slong k;
  int i, j, l;
  bool ok;

  c.cap_ties = 16;
  c.ties = (Z64 (*)[N][N])malloc(c.cap_ties * sizeof(c.ties[0]));
  if (c.ties == NULL)
    return false;
  if (!canon_run(&c, q)) {
    free(c.ties);
    return false;
  }

  // the inverse of B_0, whose columns are the vectors of the first basis
  fmpz_mat_init(B, N, N);
  fmpz_mat_init(B_inv, N, N);
  fmpz_init(den);
  for (i = 0; i < N; i++)
    for (j = 0; j < N; j++)
      fmpz_set_si(fmpz_mat_entry(B, i, j), c.ties[0][j][i]);
  ok = fmpz_mat_inv(B_inv, den, B) && fmpz_is_pm1(den);
  for (i = 0; ok && (i < N); i++)
    for (j = 0; ok && (j < N); j++) {
      // B^-1 = B_inv / den
      if (!fmpz_is_one(den))
	fmpz_neg(fmpz_mat_entry(B_inv, i, j), fmpz_mat_entry(B_inv, i, j));
      ok = fmpz_fits_si(fmpz_mat_entry(B_inv, i, j));
      if (ok) {
	inv[i][j] = fmpz_get_si(fmpz_mat_entry(B_inv, i, j));
	ok = (canon_abs(inv[i][j]) <= CANON_MAX_AUT_ENTRY);
      }
    }
  fmpz_clear(den);
  fmpz_mat_clear(B_inv);
  fmpz_mat_clear(B);

  // g = B_k B_0^-1 has g^t q g = q, and so does -g
  g = NULL;
  if (ok)
    g = (square_matrix_t*)malloc(2 * c.num_ties * sizeof(square_matrix_t));
  ok = ok && (g != NULL);
  for (k = 0; ok && (k < c.num_ties); k++)
    for (i = 0; ok && (i < N); i++)
      for (j = 0; ok && (j < N); j++) {
	t = 0;
	for (l = 0; l < N; l++)
	  t += (__int128)c.ties[k][l][i] * inv[l][j];
	ok = (t <= CANON_MAX_AUT_ENTRY) && (t >= -CANON_MAX_AUT_ENTRY);
	g[k][i][j] = (Z64)t;
	g[c.num_ties + k][i][j] = -(Z64)t;
      }
  free(c.ties);
  if (!ok) {
    free(g);
    return false;
  }
  *auts = g;
  *num_auts = 2 * c.num_ties;

  return true;
}
