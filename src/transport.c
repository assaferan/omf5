/**********************************************************
 *
 * Package : omf5 - orthogonal modular forms of rank 5
 * Filename : transport.c
 *
 * Description: Hecke columns by carrying the classes and
 *              the isometries of the p-neighbors along
 *              isometries in Z[1/q] (issue #63).
 *
 * Conventions: an isometry s from q1 to q2 is S / d with
 * S^t q1 S = d^2 q2 (isometry_is_isom). As a map x -> S x / d on
 * column vectors it takes the lattice of q2 onto a lattice in the
 * space of q1. The line of a column vector v of L_i is moved by an
 * isometry g of L_i to that of g v.
 *
 * Let L = L_i, and c_v : L_j -> N_v an isometry onto the p-neighbor
 * of L at v. Let g be an isometry of the space of L, with g(L) the
 * q-neighbor of L at some line, and l_g the line of L at which
 * g^(-1)(L) is its q-neighbor. The p-neighbor of L at g v is g(N'),
 * where N' is N_v except at q, where it is g^(-1)(L). Then c_v^(-1)(N')
 * is the q-neighbor of L_j at the line w of c_v^(-1)(l_g), and with
 * t : L_{j'} -> c_v^(-1)(N') from the table of T_q at (j, w),
 * c_{gv} = g c_v t is an isometry from L_{j'} onto the p-neighbor at g v.
 * For an automorphism a of L, c_{av} = a c_v.
 *
 **********************************************************
 */

#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <flint/ulong_extras.h>

#include "arith.h"
#include "aut_grp.h"
#include "hash.h"
#include "isometry.h"
#include "nbr_data.h"
#include "neighbor.h"
#include "spinor.h"
#include "transport.h"

// ---- a set of lines mod p, by open addressing on the index of the normalized vector ----

typedef struct {
  W64* keys;
  W64 mask;
  W64 count;
} line_set_struct;

#define LINE_SET_EMPTY ((W64)(-1))

static void line_set_init(line_set_struct* S, W64 min_size)
{
  W64 cap = 16;
  W64 i;
  while (cap < 2 * min_size)
    cap <<= 1;
  S->keys = (W64*)malloc(cap * sizeof(W64));
  for (i = 0; i < cap; i++)
    S->keys[i] = LINE_SET_EMPTY;
  S->mask = cap - 1;
  S->count = 0;
}

static void line_set_clear(line_set_struct* S)
{
  free(S->keys);
}

static W64 line_set_slot(const line_set_struct* S, W64 key)
{
  W64 h = (key * 0x9E3779B97F4A7C15ULL) & S->mask;
  while ((S->keys[h] != LINE_SET_EMPTY) && (S->keys[h] != key))
    h = (h + 1) & S->mask;
  return h;
}

// inserts the key, and returns whether it was not there. The set is kept at most half full.
static bool line_set_insert(line_set_struct* S, W64 key)
{
  W64 h, i, old_cap;
  W64* old;

  h = line_set_slot(S, key);
  if (S->keys[h] == key)
    return false;
  S->keys[h] = key;
  S->count++;
  if (2 * S->count > S->mask) {
    old = S->keys;
    old_cap = S->mask + 1;
    S->mask = 2 * old_cap - 1;
    S->keys = (W64*)malloc(2 * old_cap * sizeof(W64));
    for (i = 0; i <= S->mask; i++)
      S->keys[i] = LINE_SET_EMPTY;
    for (i = 0; i < old_cap; i++)
      if (old[i] != LINE_SET_EMPTY)
	S->keys[line_set_slot(S, old[i])] = old[i];
    free(old);
  }
  return true;
}

// the normalized vector of the line of v mod p, and its index in base p
static W64 line_key(vector_t v, Z64 p)
{
  W64 key;
  int k;

  vector_mod_p(v, p);
  normalize_mod_p(v, p);
  key = 0;
  for (k = QF_RANK - 1; k >= 0; k--)
    key = key * (W64)p + (W64)v[k];
  return key;
}

// ---- the set of the isotropic lines mod p reached, as a bitmap of p^3 + p^2 + p + 1 bits (2 bits a line ----
// ---- at p = 2, and for a Gram matrix degenerate mod p) ----
//
// For a coordinate k with Q(e_k) = a != 0 mod p, Q(v) = a v_k^2 + b v_k + c, where b = sum_{i != k} G_ik v_i
// and c do not depend on v_k. An isotropic v is not a multiple of e_k, so its other four coordinates are a
// point y of P^3, and v_k is one of the two roots of this quadratic, whose sum is -b/a. The line of v is
// then the index of y among the p^3 + p^2 + p + 1 points of P^3, and one bit telling which root v_k is.
// When there is no such k (Q(e_k) = 0 mod p for each k), the lines are kept in the hash set above.

// For an odd p, the lines are instead indexed by the projection from an isotropic line P_0, with one bit a
// line: with B(P_0, P_1) = 1, Q(P_1) = 0 and W the orthogonal of P_0 and P_1, v = a P_0 + b P_1 + w has
// Q(v) = a b + Q(w). The lines with b != 0 are those of a = -Q(w) for w in W (p^3 of them, indexed by w / b),
// those with b = 0 and w != 0 are a P_0 + w for the p + 1 isotropic lines of W and any a (p (p + 1) of
// them), and the last one is P_0: p^3 + p^2 + p + 1 in all.

#define SEEN_SET_PROJ (-2)

typedef struct {
  int k;               // the coordinate solved for, -1 for the hash set, or SEEN_SET_PROJ
  Z64 p;
  Z64 minv[QF_RANK][QF_RANK]; // the coordinates (a, b, w) of v, for SEEN_SET_PROJ
  Z64 mfwd[QF_RANK][QF_RANK]; // its inverse, whose columns are P_0, P_1 and the basis of W
  W64* conic;          // the indices of the p + 1 isotropic points of P(W), increasing, for SEEN_SET_PROJ
  Z64 a_inv;           // the inverse of Q(e_k) mod p
  Z64* inv;            // the inverses mod p of 1, ..., p - 1 (inv[0] = 0)
  Z64 g[QF_RANK];      // G_ik mod p
  W64 offs[QF_RANK - 1]; // the index of the first point of P^3 whose first nonzero coordinate is the t-th
  W64* bits;
  line_set_struct hash;
  Z64 g_full[QF_RANK][QF_RANK]; // G mod 2p, for the check
  bool check;           // with OMF5_TRANSPORT_CHECK, the lines are also kept in shadow, to check the bitmap
  line_set_struct shadow;
} seen_set_struct;

// whether the Gram matrix G is nondegenerate mod p (the determinant mod p, by elimination)
static bool seen_set_nondegenerate(const square_matrix_t G, Z64 p)
{
  Z64 A[QF_RANK][QF_RANK], x, y;
  int r, c, piv, k;

  for (r = 0; r < QF_RANK; r++)
    for (c = 0; c < QF_RANK; c++)
      A[r][c] = ((G[r][c] % p) + p) % p;
  for (c = 0; c < QF_RANK; c++) {
    for (piv = c; (piv < QF_RANK) && (A[piv][c] == 0); piv++);
    if (piv == QF_RANK)
      return false;
    for (k = 0; k < QF_RANK; k++) {
      Z64 t = A[c][k];
      A[c][k] = A[piv][k];
      A[piv][k] = t;
    }
    gcdext(A[c][c], p, &x, &y);
    x = ((x % p) + p) % p;
    for (r = c + 1; r < QF_RANK; r++)
      if (A[r][c] != 0) {
	Z64 f = (A[r][c] * x) % p;
	for (k = c; k < QF_RANK; k++)
	  A[r][k] = ((A[r][k] - f * A[c][k]) % p + p) % p;
      }
  }
  return true;
}

// the k for a Gram matrix mod p, or -1
static int seen_set_chart(const square_matrix_t G, Z64 p)
{
  int k;
  for (k = QF_RANK - 1; k >= 0; k--)
    if (((G[k][k] / 2) % p) != 0)
      return k;
  return -1;
}

static W64 seen_set_num_points(Z64 p)
{
  return (W64)p * p * p + (W64)p * p + p + 1;
}

// Q(x) mod p, for the Gram matrix Gm mod p, an odd p and the inverse inv2 of 2
static Z64 seen_set_q(const Z64 Gm[QF_RANK][QF_RANK], const vector_t x, Z64 p, Z64 inv2)
{
  Z64 acc = 0;
  int r, c;

  for (r = 0; r < QF_RANK; r++) {
    Z64 row = 0;
    for (c = 0; c < QF_RANK; c++)
      row += Gm[r][c] * x[c];
    acc = (acc + (row % p) * x[r]) % p;
  }
  return (acc * inv2) % p;
}

// B(x, y) = x^t G y mod p
static Z64 seen_set_b(const Z64 Gm[QF_RANK][QF_RANK], const vector_t x, const vector_t y, Z64 p)
{
  Z64 acc = 0;
  int r, c;

  for (r = 0; r < QF_RANK; r++) {
    Z64 row = 0;
    for (c = 0; c < QF_RANK; c++)
      row += Gm[r][c] * y[c];
    acc = (acc + (row % p) * x[r]) % p;
  }
  return acc;
}

// the inverse mod p of the matrix whose columns are cols, in inv; false if it is singular
static bool seen_set_mat_inv(Z64 inv[QF_RANK][QF_RANK], const vector_t* cols, Z64 p, const Z64* invs)
{
  Z64 A[QF_RANK][2 * QF_RANK];
  int r, c, piv, rr;

  for (r = 0; r < QF_RANK; r++)
    for (c = 0; c < QF_RANK; c++) {
      A[r][c] = cols[c][r];
      A[r][QF_RANK + c] = (r == c) ? 1 : 0;
    }
  for (c = 0; c < QF_RANK; c++) {
    for (piv = c; (piv < QF_RANK) && (A[piv][c] == 0); piv++);
    if (piv == QF_RANK)
      return false;
    for (rr = 0; rr < 2 * QF_RANK; rr++) {
      Z64 t = A[c][rr];
      A[c][rr] = A[piv][rr];
      A[piv][rr] = t;
    }
    {
      Z64 s = invs[A[c][c]];
      for (rr = 0; rr < 2 * QF_RANK; rr++)
	A[c][rr] = (A[c][rr] * s) % p;
    }
    for (r = 0; r < QF_RANK; r++)
      if ((r != c) && (A[r][c] != 0)) {
	Z64 f = A[r][c];
	for (rr = 0; rr < 2 * QF_RANK; rr++)
	  A[r][rr] = ((A[r][rr] - f * A[c][rr]) % p + p) % p;
      }
  }
  for (r = 0; r < QF_RANK; r++)
    for (c = 0; c < QF_RANK; c++)
      inv[r][c] = A[r][QF_RANK + c];
  return true;
}

// the projection from an isotropic line, for an odd p (see above); false if it cannot be set up, which
// does not happen for a Gram matrix nondegenerate mod p
static bool seen_set_proj_init(seen_set_struct* S, const square_matrix_t G, Z64 p)
{
  Z64 Gm[QF_RANK][QF_RANK], inv2 = S->inv[2], GW[3][3];
  vector_t P0, P1, cols[QF_RANK], x;
  W64 n, m, num;
  int r, c, t, j, nw;

  for (r = 0; r < QF_RANK; r++)
    for (c = 0; c < QF_RANK; c++)
      Gm[r][c] = ((G[r][c] % p) + p) % p;
  // only for a Gram matrix nondegenerate mod p (p not dividing the discriminant)
  {
    vector_t gcols[QF_RANK];
    Z64 ginv[QF_RANK][QF_RANK];
    for (c = 0; c < QF_RANK; c++)
      for (r = 0; r < QF_RANK; r++)
	gcols[c][r] = Gm[r][c];
    if (!seen_set_mat_inv(ginv, (const vector_t*)gcols, p, S->inv))
      return false;
  }
  // an isotropic P_0: the first, in the order of their first nonzero coordinate t (equal to 1)
  for (t = 0; t < QF_RANK; t++) {
    W64 total = 1;
    for (r = t + 1; r < QF_RANK; r++)
      total *= (W64)p;
    for (n = 0; n < total; n++) {
      for (r = 0; r < QF_RANK; r++)
	P0[r] = 0;
      P0[t] = 1;
      for (m = n, r = t + 1; r < QF_RANK; r++, m /= (W64)p)
	P0[r] = (Z64)(m % (W64)p);
      if (seen_set_q((const Z64 (*)[QF_RANK])Gm, P0, p, inv2) == 0)
	break;
    }
    if (n < total)
      break;
  }
  if (t == QF_RANK)
    return false;
  // P_1 with B(P_0, P_1) = 1 and Q(P_1) = 0
  for (j = 0; j < QF_RANK; j++) {
    for (r = 0; r < QF_RANK; r++)
      x[r] = (r == j) ? 1 : 0;
    if (seen_set_b((const Z64 (*)[QF_RANK])Gm, P0, x, p) != 0)
      break;
  }
  if (j == QF_RANK)
    return false;
  {
    Z64 s = S->inv[seen_set_b((const Z64 (*)[QF_RANK])Gm, P0, x, p)], q1;
    for (r = 0; r < QF_RANK; r++)
      P1[r] = (x[r] * s) % p;
    q1 = seen_set_q((const Z64 (*)[QF_RANK])Gm, P1, p, inv2);
    for (r = 0; r < QF_RANK; r++)
      P1[r] = ((P1[r] - q1 * P0[r]) % p + p) % p;
  }
  // a basis of W, from the projections e_i - B(e_i, P_1) P_0 - B(e_i, P_0) P_1, independent of P_0, P_1
  vector_set(cols[0], P0);
  vector_set(cols[1], P1);
  nw = 0;
  for (j = 0; (j < QF_RANK) && (nw < 3); j++) {
    Z64 b1, b0, tmp_inv[QF_RANK][QF_RANK];
    for (r = 0; r < QF_RANK; r++)
      x[r] = (r == j) ? 1 : 0;
    b1 = seen_set_b((const Z64 (*)[QF_RANK])Gm, x, P1, p);
    b0 = seen_set_b((const Z64 (*)[QF_RANK])Gm, x, P0, p);
    for (r = 0; r < QF_RANK; r++)
      x[r] = ((x[r] - b1 * P0[r] - b0 * P1[r]) % p + 2 * p) % p;
    vector_set(cols[2 + nw], x);
    // keep it if the columns so far are independent: completed by unit vectors, the matrix is invertible
    // for some completion when they are
    {
      bool indep = false;
      int e0, e1;
      vector_t trial[QF_RANK];
      for (r = 0; r < 3 + nw; r++)
	vector_set(trial[r], cols[r]);
      for (e0 = 0; (e0 < QF_RANK) && !indep; e0++)
	for (e1 = 0; (e1 < QF_RANK) && !indep; e1++) {
	  int fill = 3 + nw;
	  if (fill < QF_RANK) {
	    for (r = 0; r < QF_RANK; r++)
	      trial[fill][r] = (r == e0) ? 1 : 0;
	    fill++;
	  }
	  if (fill < QF_RANK) {
	    for (r = 0; r < QF_RANK; r++)
	      trial[fill][r] = (r == e1) ? 1 : 0;
	    fill++;
	  }
	  indep = seen_set_mat_inv(tmp_inv, (const vector_t*)trial, p, S->inv);
	}
      if (indep)
	nw++;
    }
  }
  if ((nw < 3) || !seen_set_mat_inv(S->minv, (const vector_t*)cols, p, S->inv))
    return false;
  for (r = 0; r < QF_RANK; r++)
    for (c = 0; c < QF_RANK; c++)
      S->mfwd[r][c] = cols[c][r];
  for (r = 0; r < 3; r++)
    for (c = 0; c < 3; c++)
      GW[r][c] = seen_set_b((const Z64 (*)[QF_RANK])Gm, cols[2 + r], cols[2 + c], p);
  // the isotropic points of P(W), in the order of the normalized points (1, c_2, c_3), (0, 1, c_3), (0, 0, 1)
  num = (W64)p * p + p + 1;
  S->conic = (W64*)malloc((p + 1) * sizeof(W64));
  if (S->conic == NULL) {
    fprintf(stderr, "Error: out of memory for the lines of T_%ld in hecke_col_all_conductors_transport\n", (long)p);
    exit(EXIT_FAILURE);
  }
  j = 0;
  for (n = 0; n < num; n++) {
    Z64 w[3], acc = 0;
    int a, b;
    if (n < (W64)p * p) {
      w[0] = 1;
      w[1] = (Z64)(n % (W64)p);
      w[2] = (Z64)(n / (W64)p);
    }
    else if (n < (W64)p * p + p) {
      w[0] = 0;
      w[1] = 1;
      w[2] = (Z64)(n - (W64)p * p);
    }
    else {
      w[0] = w[1] = 0;
      w[2] = 1;
    }
    for (a = 0; a < 3; a++)
      for (b = 0; b < 3; b++)
	acc = (acc + ((GW[a][b] * w[a]) % p) * w[b]) % p;
    if (acc == 0) {
      if (j == p + 1) {
	free(S->conic);
	return false;
      }
      S->conic[j++] = n;
    }
  }
  if (j != p + 1) {
    free(S->conic);
    return false;
  }
  return true;
}

static void seen_set_init(seen_set_struct* S, const square_matrix_t G, Z64 p, int k)
{
  Z64 x, y, a;
  W64 num_words;
  int i, t;

  S->p = p;
  S->k = k;
  S->bits = NULL;
  S->check = (k != -1) && (getenv("OMF5_TRANSPORT_CHECK") != NULL);
  if (S->check) {
    int r, c;
    line_set_init(&(S->shadow), seen_set_num_points(p));
    for (r = 0; r < QF_RANK; r++)
      for (c = 0; c < QF_RANK; c++)
	S->g_full[r][c] = ((G[r][c] % (2 * p)) + 2 * p) % (2 * p);
  }
  if (k == -1) {
    line_set_init(&(S->hash), seen_set_num_points(p));
    return;
  }
  // the inverses mod p, from inv(i) = -(p / i) inv(p mod i)
  S->inv = (Z64*)malloc(p * sizeof(Z64));
  S->inv[0] = 0;
  if (p > 1)
    S->inv[1] = 1;
  for (i = 2; i < p; i++)
    S->inv[i] = (p - ((p / i) * S->inv[p % i]) % p) % p;
  if (k == SEEN_SET_PROJ) {
    if (seen_set_proj_init(S, G, p)) {
      num_words = (seen_set_num_points(p) + 63) / 64;
      S->bits = (W64*)calloc(num_words, sizeof(W64));
      if (S->bits == NULL) {
	fprintf(stderr, "Error: out of memory for the lines of T_%ld in hecke_col_all_conductors_transport\n", (long)p);
	exit(EXIT_FAILURE);
      }
      return;
    }
    // not for a Gram matrix nondegenerate mod p: the chart, or the hash set
    k = seen_set_chart(G, p);
    S->k = k;
    if (k < 0) {
      free(S->inv);
      line_set_init(&(S->hash), seen_set_num_points(p));
      return;
    }
  }
  a = ((G[k][k] / 2) % p + p) % p;
  gcdext(a, p, &x, &y);
  S->a_inv = ((x % p) + p) % p;
  for (i = 0; i < QF_RANK; i++)
    S->g[i] = ((G[i][k] % p) + p) % p;
  S->offs[0] = 0;
  for (t = 1; t < QF_RANK - 1; t++) {
    W64 n = 1;
    for (i = t; i < QF_RANK - 1; i++)
      n *= (W64)p;
    S->offs[t] = S->offs[t - 1] + n;
  }
  num_words = (2 * seen_set_num_points(p) + 63) / 64;
  S->bits = (W64*)calloc(num_words, sizeof(W64));
  if (S->bits == NULL) {
    fprintf(stderr, "Error: out of memory for the lines of T_%ld in hecke_col_all_conductors_transport\n", (long)p);
    exit(EXIT_FAILURE);
  }
}

static void seen_set_clear(seen_set_struct* S)
{
  if (S->k == -1)
    line_set_clear(&(S->hash));
  else {
    free(S->bits);
    free(S->inv);
    if (S->k == SEEN_SET_PROJ)
      free(S->conic);
  }
  if (S->check)
    line_set_clear(&(S->shadow));
}


// the bit of the line of v, for an isotropic v
static W64 seen_set_bit(const seen_set_struct* S, const vector_t v)
{
  Z64 p = S->p, y[QF_RANK - 1], x, inv, b, other;
  int i, n, t, k = S->k;
  W64 idx;

  for (i = 0, n = 0; i < QF_RANK; i++)
    if (i != k)
      y[n++] = ((v[i] % p) + p) % p;
  x = ((v[k] % p) + p) % p;
  for (t = 0; (t < QF_RANK - 1) && (y[t] == 0); t++);
  assert(t < QF_RANK - 1);
  inv = S->inv[y[t]];
  b = 0;
  for (i = 0, n = 0; i < QF_RANK; i++)
    if (i != k) {
      y[n] = (y[n] * inv) % p;
      b += S->g[i] * y[n];
      n++;
    }
  b %= p;
  x = (x * inv) % p;
  // the other root: -b/a - x
  other = ((((p - b) % p) * S->a_inv) % p - x + p) % p;
  idx = 0;
  for (i = t + 1; i < QF_RANK - 1; i++)
    idx = idx * (W64)p + (W64)y[i];
  return 2 * (S->offs[t] + idx) + ((x > other) ? 1 : 0);
}

// The lines are given to the seen set in its frame: the coordinates (a, b, w) for SEEN_SET_PROJ, and the
// standard ones otherwise. res is the vector of the frame of the vector v, reduced mod p.
static void seen_set_to_frame(vector_t res, const seen_set_struct* S, const vector_t v)
{
  Z64 p = S->p, vv[QF_RANK];
  int r, k;

  for (k = 0; k < QF_RANK; k++)
    vv[k] = ((v[k] % p) + p) % p;
  if (S->k != SEEN_SET_PROJ) {
    vector_set(res, vv);
    return;
  }
  for (r = 0; r < QF_RANK; r++) {
    Z64 acc = 0;
    for (k = 0; k < QF_RANK; k++)
      acc += S->minv[r][k] * vv[k];
    res[r] = acc % p;
  }
}

// the standard vector of the vector x of the frame
static void seen_set_from_frame(vector_t res, const seen_set_struct* S, const vector_t x)
{
  Z64 p = S->p;
  int r, k;

  if (S->k != SEEN_SET_PROJ) {
    vector_set(res, x);
    return;
  }
  for (r = 0; r < QF_RANK; r++) {
    Z64 acc = 0;
    for (k = 0; k < QF_RANK; k++)
      acc += S->mfwd[r][k] * x[k];
    res[r] = acc % p;
  }
}

// the matrix of the frame of an integral matrix A (acting on the standard vectors), mod p: M^(-1) A M
static void seen_set_mat_to_frame(square_matrix_t res, const seen_set_struct* S, const square_matrix_t A)
{
  Z64 p = S->p, tmp[QF_RANK][QF_RANK];
  int r, c, k;

  for (r = 0; r < QF_RANK; r++)
    for (c = 0; c < QF_RANK; c++)
      res[r][c] = ((A[r][c] % p) + p) % p;
  if (S->k != SEEN_SET_PROJ)
    return;
  for (r = 0; r < QF_RANK; r++)
    for (c = 0; c < QF_RANK; c++) {
      Z64 acc = 0;
      for (k = 0; k < QF_RANK; k++)
	acc += res[r][k] * S->mfwd[k][c];
      tmp[r][c] = acc % p;
    }
  for (r = 0; r < QF_RANK; r++)
    for (c = 0; c < QF_RANK; c++) {
      Z64 acc = 0;
      for (k = 0; k < QF_RANK; k++)
	acc += S->minv[r][k] * tmp[k][c];
      res[r][c] = acc % p;
    }
}

// the bit of the line of an isotropic vector, of coordinates co (in [0, p)) in the frame of the projection
static W64 seen_set_proj_bit(const seen_set_struct* S, const vector_t co)
{
  Z64 p = S->p, s;
  W64 p2 = (W64)p * p;
  int t;

  if (co[1] != 0) {
    s = S->inv[co[1]];
    return (W64)((co[2] * s) % p) + (W64)p * (W64)((co[3] * s) % p) + p2 * (W64)((co[4] * s) % p);
  }
  for (t = 2; (t < QF_RANK) && (co[t] == 0); t++);
  if (t == QF_RANK)
    return p2 * (W64)p + (W64)p * (W64)(p + 1);
  s = S->inv[co[t]];
  {
    W64 pt;
    int j;
    if (t == 2)
      pt = (W64)((co[3] * s) % p) + (W64)p * (W64)((co[4] * s) % p);
    else if (t == 3)
      pt = p2 + (W64)((co[4] * s) % p);
    else
      pt = p2 + p;
    // its position among the p + 1 isotropic points
    {
      int lo = 0, hi = (int)p;
      while (lo < hi) {
	int mid = (lo + hi) / 2;
	if (S->conic[mid] < pt)
	  lo = mid + 1;
	else
	  hi = mid;
      }
      j = lo;
    }
    assert(S->conic[j] == pt);
    return p2 * (W64)p + (W64)j * (W64)p + (W64)((co[0] * s) % p);
  }
}

// inserts the line of the vector x of the frame, and returns whether it was not there
static bool seen_set_insert(seen_set_struct* S, const vector_t x)
{
  W64 bit, m;
  vector_t w, v;

  if ((S->k != SEEN_SET_PROJ) || S->check)
    seen_set_from_frame(v, S, x);

  if (S->k == -1) {
    vector_set(w, v);
    return line_set_insert(&(S->hash), line_key(w, S->p));
  }
  bit = (S->k == SEEN_SET_PROJ) ? seen_set_proj_bit(S, x) : seen_set_bit(S, v);
  assert(bit < ((S->k == SEEN_SET_PROJ) ? 1 : 2) * seen_set_num_points(S->p));
  if (S->check) {
    Z64 qv = 0;
    int r, c;
    vector_set(w, v);
    for (r = 0; r < QF_RANK; r++)
      for (c = 0; c < QF_RANK; c++)
	qv = (qv + (((S->g_full[r][c] * ((v[r] % S->p + S->p) % S->p)) % (2 * S->p)) * ((v[c] % S->p + S->p) % S->p))) % (2 * S->p);
    if (qv % (2 * S->p) != 0)
      fprintf(stderr, "transport: a line of the bitmap is not isotropic mod %ld\n", (long)S->p);
    if (line_set_insert(&(S->shadow), line_key(w, S->p)) != !((S->bits[bit >> 6] >> (bit & 63)) & 1))
      fprintf(stderr, "transport: the bitmap of the lines differs from the hash set, p = %ld\n", (long)S->p);
  }
  m = ((W64)1) << (bit & 63);
  if (S->bits[bit >> 6] & m)
    return false;
  S->bits[bit >> 6] |= m;
  return true;
}

// res = R v mod p, for a matrix R and a vector v with entries in [0, p): the products fit in 64 bits for
// p < 2^30
static void mat_vec_mod_p(vector_t res, const square_matrix_t R, const vector_t v, Z64 p)
{
  int r, k;
  Z64 acc;

  for (r = 0; r < QF_RANK; r++) {
    acc = 0;
    for (k = 0; k < QF_RANK; k++)
      acc += R[r][k] * v[k];
    res[r] = acc % p;
  }
}

// divides the numerators and denominators of s and of its inverse by their gcd
static Z64 z64_gcd(Z64 a, Z64 b)
{
  if (a < 0) a = -a;
  if (b < 0) b = -b;
  while (b != 0) {
    Z64 t = a % b;
    a = b;
    b = t;
  }
  return a;
}

static void isometry_reduce(isometry_t s)
{
  Z64 g;
  int r, k;

  g = s->denom;
  for (r = 0; r < QF_RANK; r++)
    for (k = 0; k < QF_RANK; k++)
      g = z64_gcd(g, s->s[r][k]);
  if (g < 0) g = -g;
  if (g > 1) {
    for (r = 0; r < QF_RANK; r++)
      for (k = 0; k < QF_RANK; k++)
	s->s[r][k] /= g;
    s->denom /= g;
  }
  g = s->inv_denom;
  for (r = 0; r < QF_RANK; r++)
    for (k = 0; k < QF_RANK; k++)
      g = z64_gcd(g, s->s_inv[r][k]);
  if (g < 0) g = -g;
  if (g > 1) {
    for (r = 0; r < QF_RANK; r++)
      for (k = 0; k < QF_RANK; k++)
	s->s_inv[r][k] /= g;
    s->inv_denom /= g;
  }
}

// the line l_g of L at which g^(-1)(L) is its q-neighbor: q g^(-1) is integral, of rank 1 mod q
static void line_of_inverse(vector_t l, const isometry_t g, Z64 q)
{
  int r, k;
  Z64 d = g->inv_denom;
  bool found = false;

  for (k = 0; (k < QF_RANK) && !found; k++) {
    for (r = 0; r < QF_RANK; r++) {
      __int128 x = (__int128)g->s_inv[r][k] * q;
      assert(x % d == 0);
      x /= d;
      l[r] = (Z64)(((x % q) + q) % q);
      if (l[r] != 0)
	found = true;
    }
  }
  assert(found);
}

// ---- the p^2-neighbors (T_{p^2}), by their lattices ----
//
// A p^2-neighbor N of L is determined by N_p, and p N contains p^3 L (as in nbr_data_build_neighbor), so
// it is determined by the Z-span of the columns of a matrix B with p N = B Z^5 + p^3 L, and the key of N
// is the Hermite normal form of this span, with its entries in [0, p^3). An isometry g of L[1/q] which is
// integral at p maps it to the neighbor at g B (its denominator, a power of q, is a unit at p).

// x mod m for x < 2^62 and minv = floor((2^64 - 1) / m): the quotient x minv / 2^64 is at most 1 less
// than that of x by m
static inline W64 lattice_mod(W64 x, W64 m, W64 minv)
{
  W64 q = (W64)(((unsigned __int128)x * minv) >> 64);
  W64 r = x - q * m;
  return (r >= m) ? r - m : r;
}

// lattice_hnf_mod for m = p^3 < 2^31, modulo m. The span M of the columns of B and of m Z^5 contains
// m Z^5, so it is given by its image in (Z/m)^5, a module over the local ring Z/p^3. Over it, the
// elements of the column j of M with the columns before j zero are p^v Z/p^3, for the least valuation
// v of an entry of the column j of the rows left: this row r, scaled by a unit, is the row j of the
// Hermite form, with p^v in the column j. The other rows are cleared in the column j by multiples of
// it, and p^(3-v) r, which is 0 in the column j, is added to them. The entries and the multipliers are
// below m, so the products are below m^2 < 2^62. minv is floor((2^64 - 1) / m), and inv_p, if not
// NULL, holds the inverses modulo p.
static void lattice_hnf_local(Z64 H[QF_RANK][QF_RANK], const Z64 B[QF_RANK][QF_RANK], Z64 p, Z64 m,
			      W64 minv, const Z64* inv_p)
{
  W64 A[QF_RANK][QF_RANK];   // the rows left, zero in the columns before j
  W64 R[QF_RANK][QF_RANK];   // the rows of the Hermite form
  W64 pv[4];                 // the powers of p
  W64 um = (W64)m;
  int num, r, c, i, j, best, v, best_v;

  pv[0] = 1;
  pv[1] = (W64)p;
  pv[2] = (W64)(p * p);
  pv[3] = um;
  for (r = 0; r < QF_RANK; r++)
    for (c = 0; c < QF_RANK; c++) {
      Z64 x = B[c][r];
      if ((x < 0) || (x >= m)) {
	x %= m;
	if (x < 0)
	  x += m;
      }
      A[r][c] = (W64)x;
    }
  num = QF_RANK;
  for (j = 0; j < QF_RANK; j++) {
    // the row of least valuation in the column j
    best = -1;
    best_v = 3;
    for (i = 0; (i < num) && (best_v > 0); i++) {
      W64 x = A[i][j];
      if (x == 0)
	continue;
      for (v = 0; (v < 2) && (x % pv[1] == 0); v++)
	x /= pv[1];
      if (v < best_v) {
	best_v = v;
	best = i;
      }
    }
    for (c = 0; c < QF_RANK; c++)
      R[j][c] = 0;
    if (best < 0) {
      // the column j is 0 modulo m
      R[j][j] = um;
      continue;
    }
    // the row j of the Hermite form: the row best divided by the unit A[best][j] / p^v modulo m
    {
      W64 u = A[best][j] / pv[best_v], w;
      if (inv_p != NULL) {
	// the inverse modulo p, lifted to p^4 by two Newton steps w <- w (2 - u w)
	w = (W64)inv_p[u % pv[1]];
	w = lattice_mod(w * lattice_mod(2 + um - lattice_mod(u * w, um, minv), um, minv), um, minv);
	w = lattice_mod(w * lattice_mod(2 + um - lattice_mod(u * w, um, minv), um, minv), um, minv);
	u = w;
      }
      else
	u = n_invmod(u, um);
      for (c = j + 1; c < QF_RANK; c++)
	R[j][c] = lattice_mod(u * A[best][c], um, minv);
      R[j][j] = pv[best_v];
    }
    // the row best is replaced by p^(3-v) R[j], and the other rows are cleared in the column j
    // (A[i][c] - t R[j][c] is A[i][c] + t (m - R[j][c]) modulo m)
    for (c = j; c < QF_RANK; c++)
      A[best][c] = lattice_mod(pv[3 - best_v] * R[j][c], um, minv);
    for (i = 0; i < num; i++) {
      W64 t;
      if ((i == best) || (A[i][j] == 0))
	continue;
      t = A[i][j] / pv[best_v];
      A[i][j] = 0;
      for (c = j + 1; c < QF_RANK; c++)
	A[i][c] = lattice_mod(A[i][c] + t * (um - R[j][c]), um, minv);
    }
    // drop the rows which are 0
    for (i = 0; i < num; ) {
      for (c = j + 1; (c < QF_RANK) && (A[i][c] == 0); c++);
      if (c < QF_RANK)
	i++;
      else {
	num--;
	for (c = 0; c < QF_RANK; c++)
	  A[i][c] = A[num][c];
      }
    }
  }
  // reduce the rows above each pivot
  for (j = 1; j < QF_RANK; j++)
    for (r = 0; r < j; r++) {
      W64 t = R[r][j] / R[j][j];
      if (t != 0) {
	R[r][j] -= t * R[j][j];
	for (c = j + 1; c < QF_RANK; c++)
	  R[r][c] = lattice_mod(R[r][c] + t * (um - R[j][c]), um, minv);
      }
      // R[j][j] divides m, so R[r][j] is now in [0, R[j][j])
    }
  for (r = 0; r < QF_RANK; r++)
    for (c = 0; c < QF_RANK; c++)
      H[r][c] = (Z64)R[r][c];
}

// the Hermite normal form H (rows, upper triangular, H[r][c] in [0, H[c][c]) for r < c) of the Z-span
// of the columns of B and of m Z^5
static void lattice_hnf_mod(Z64 H[QF_RANK][QF_RANK], const Z64 B[QF_RANK][QF_RANK], Z64 m)
{
  Z64 A[2 * QF_RANK][QF_RANK];
  int r, c, i, j;

  for (r = 0; r < QF_RANK; r++)
    for (c = 0; c < QF_RANK; c++) {
      A[r][c] = ((B[c][r] % m) + m) % m;
      A[QF_RANK + r][c] = (r == c) ? m : 0;
    }
  for (j = 0; j < QF_RANK; j++) {
    // gcd of the column j of the rows j, j+1, ... into the row j
    for (i = j + 1; i < 2 * QF_RANK; i++) {
      Z64 a = A[j][j], b = A[i][j], g, x, y;
      if (b == 0)
	continue;
      if (a == 0) {
	for (c = 0; c < QF_RANK; c++) {
	  Z64 t = A[j][c];
	  A[j][c] = A[i][c];
	  A[i][c] = t;
	}
	continue;
      }
      g = gcdext(a, b, &x, &y);
      if (g < 0) { g = -g; x = -x; y = -y; }
      for (c = 0; c < QF_RANK; c++) {
	__int128 u = (__int128)x * A[j][c] + (__int128)y * A[i][c];
	__int128 v = (__int128)(a / g) * A[i][c] - (__int128)(b / g) * A[j][c];
	A[j][c] = (Z64)(((u % m) + m) % m);
	A[i][c] = (Z64)(((v % m) + m) % m);
      }
      // the pivot is g exactly (g divides m, as m is a row of the span)
      A[j][j] = g;
      A[i][j] = 0;
    }
    if (A[j][j] == 0)
      A[j][j] = m;
    // reduce the rows above
    for (r = 0; r < j; r++) {
      Z64 t = A[r][j] / A[j][j];
      if (t != 0)
	for (c = j; c < QF_RANK; c++)
	  A[r][c] = (Z64)(((((__int128)A[r][c] - (__int128)t * A[j][c]) % m) + m) % m);
      // the entries are in [0, m) and A[j][j] divides m, so A[r][j] is now in [0, A[j][j])
    }
  }
  for (r = 0; r < QF_RANK; r++)
    for (c = 0; c < QF_RANK; c++)
      H[r][c] = (c < r) ? 0 : A[r][c];
}

#define LATTICE_KEY_WORDS 8

typedef struct {
  W64* keys;     // LATTICE_KEY_WORDS * cap words
  bool* used;
  W64 mask;
  W64 count;
  int nw;        // the words of a key
  int bits;      // the bits of an entry
  Z64 p;
  Z64 m;         // p^3
  W64 minv;      // floor((2^64 - 1) / m)
  Z64* inv_p;    // the inverses modulo p, for m < 2^31 (lattice_hnf_local)
} lattice_set_struct;

static void lattice_set_init(lattice_set_struct* S, Z64 p, W64 min_size)
{
  W64 cap = 16, i;
  S->p = p;
  S->m = p * p * p;
  S->minv = UINT64_MAX / (W64)(S->m);
  S->inv_p = NULL;
  if (S->m < (((Z64)1) << 31)) {
    S->inv_p = (Z64*)malloc(p * sizeof(Z64));
    if (S->inv_p == NULL) {
      fprintf(stderr, "Error: out of memory in hecke_col_all_conductors_transport\n");
      exit(EXIT_FAILURE);
    }
    S->inv_p[0] = 0;
    for (i = 1; i < (W64)p; i++)
      S->inv_p[i] = (Z64)n_invmod((ulong)i, (ulong)p);
  }
  for (S->bits = 1; (((Z64)1) << S->bits) <= S->m; S->bits++);
  S->nw = (15 * S->bits + 63) / 64;
  assert(S->nw <= LATTICE_KEY_WORDS);
  while (cap < 2 * min_size)
    cap <<= 1;
  S->keys = (W64*)malloc(cap * S->nw * sizeof(W64));
  S->used = (bool*)malloc(cap * sizeof(bool));
  if ((S->keys == NULL) || (S->used == NULL)) {
    fprintf(stderr, "Error: out of memory for the neighbors of T_{%ld^2} in hecke_col_all_conductors_transport\n", (long)p);
    exit(EXIT_FAILURE);
  }
  for (i = 0; i < cap; i++)
    S->used[i] = false;
  S->mask = cap - 1;
  S->count = 0;
}

static void lattice_set_clear(lattice_set_struct* S)
{
  free(S->inv_p);
  free(S->keys);
  free(S->used);
}

// the key of the span of the columns of B and m Z^5: the 15 entries of its Hermite form, packed
static void lattice_key(W64 key[LATTICE_KEY_WORDS], const lattice_set_struct* S, const Z64 B[QF_RANK][QF_RANK])
{
  Z64 H[QF_RANK][QF_RANK];
  int r, c, w, pos;

  if (S->m < (((Z64)1) << 31))
    lattice_hnf_local(H, B, S->p, S->m, S->minv, S->inv_p);
  else
    lattice_hnf_mod(H, B, S->m);
  for (w = 0; w < S->nw; w++)
    key[w] = 0;
  // the entries are below 2^bits, and bits < 64; an entry starting at the bit pos of a word continues
  // in the next word when pos + bits > 64
  pos = 0;
  for (r = 0; r < QF_RANK; r++)
    for (c = r; c < QF_RANK; c++, pos += S->bits) {
      W64 x = (W64)H[r][c];
      key[pos >> 6] |= x << (pos & 63);
      if ((pos & 63) + S->bits > 64)
	key[(pos >> 6) + 1] |= x >> (64 - (pos & 63));
    }
}

static W64 lattice_set_slot(const lattice_set_struct* S, const W64* key)
{
  W64 h = 0, i;
  int w;
  for (w = 0; w < S->nw; w++)
    h = (h ^ key[w]) * 0x9E3779B97F4A7C15ULL;
  // the product carries only upwards, so the high bits are folded into the low ones, which the mask keeps
  h ^= h >> 32;
  h &= S->mask;
  for (i = h; S->used[i]; i = (i + 1) & S->mask) {
    for (w = 0; (w < S->nw) && (S->keys[i * S->nw + w] == key[w]); w++);
    if (w == S->nw)
      return i;
  }
  return i;
}

// inserts the key, and returns whether it was not there. The set is kept at most half full.
static bool lattice_set_insert(lattice_set_struct* S, const W64* key)
{
  W64 h, i, old_cap;
  W64* old_keys;
  bool* old_used;
  int w;

  h = lattice_set_slot(S, key);
  if (S->used[h])
    return false;
  S->used[h] = true;
  for (w = 0; w < S->nw; w++)
    S->keys[h * S->nw + w] = key[w];
  S->count++;
  if (2 * S->count > S->mask) {
    old_keys = S->keys;
    old_used = S->used;
    old_cap = S->mask + 1;
    S->mask = 2 * old_cap - 1;
    S->keys = (W64*)malloc(2 * old_cap * S->nw * sizeof(W64));
    S->used = (bool*)malloc(2 * old_cap * sizeof(bool));
    if ((S->keys == NULL) || (S->used == NULL)) {
      fprintf(stderr, "Error: out of memory in hecke_col_all_conductors_transport\n");
      exit(EXIT_FAILURE);
    }
    for (i = 0; i <= S->mask; i++)
      S->used[i] = false;
    for (i = 0; i < old_cap; i++)
      if (old_used[i]) {
	h = lattice_set_slot(S, old_keys + i * S->nw);
	S->used[h] = true;
	for (w = 0; w < S->nw; w++)
	  S->keys[h * S->nw + w] = old_keys[i * S->nw + w];
      }
    free(old_keys);
    free(old_used);
  }
  return true;
}

// res = S B mod m, for an integral matrix S and B with entries in [0, m)
static void mat_mat_mod(Z64 res[QF_RANK][QF_RANK], const square_matrix_t S, const Z64 B[QF_RANK][QF_RANK], Z64 m)
{
  int r, c, k;
  // for m < 2^30, the sums of 5 products of entries in [0, m) are below 2^63
  if (m < (((Z64)1) << 30)) {
    Z64 Sm[QF_RANK][QF_RANK];
    for (r = 0; r < QF_RANK; r++)
      for (k = 0; k < QF_RANK; k++) {
	Sm[r][k] = S[r][k] % m;
	if (Sm[r][k] < 0)
	  Sm[r][k] += m;
      }
    for (r = 0; r < QF_RANK; r++)
      for (c = 0; c < QF_RANK; c++) {
	Z64 acc = 0;
	for (k = 0; k < QF_RANK; k++)
	  acc += Sm[r][k] * B[k][c];
	res[r][c] = acc % m;
      }
    return;
  }
  for (r = 0; r < QF_RANK; r++)
    for (c = 0; c < QF_RANK; c++) {
      __int128 acc = 0;
      for (k = 0; k < QF_RANK; k++)
	acc += (__int128)(((S[r][k] % m) + m) % m) * B[k][c];
      res[r][c] = (Z64)(acc % m);
    }
}

// The isometry carried with a neighbor, from its class to the frame of the neighbor: s / denom, without
// its inverse, which is needed only for the line of the table at a step (transport_line), and is then
// found from the Gram matrices. The denominators are products of powers of p and q.
typedef struct {
  square_matrix_t s;
  Z64 denom;
  W64 bound;  // at least the largest absolute value of the entries of s
} transport_isom;

typedef struct {
  vector_t v;                  // the line, for T_p
  Z64 B[QF_RANK][QF_RANK];     // p times a basis of the neighbor mod p^3, for T_{p^2}
  int cls;
  W64 bits;
  int det_neg;  // 1 when the determinant of c is negative
  transport_isom c;
} transport_item;

// divides the entries x[0..n-1] and *d by the largest power of l which divides all of them (and *d,
// unless d is NULL); for l = 2 by the trailing zero bits of their bitwise or
static void transport_strip(Z64* x, int n, Z64* d, Z64 l)
{
  int i;

  if (l == 2) {
    W64 o = (d == NULL) ? 0 : (W64)(*d);
    int e;
    for (i = 0; i < n; i++)
      o |= (W64)x[i];
    if (o == 0)
      return;
    e = __builtin_ctzll(o);
    if (e == 0)
      return;
    for (i = 0; i < n; i++)
      x[i] >>= e;
    if (d != NULL)
      *d >>= e;
    return;
  }
  for (i = 0; (i < n) && (x[i] == 0); i++);
  if ((i == n) && (d == NULL))
    return;
  for (;;) {
    if ((d != NULL) && (*d % l != 0))
      return;
    for (i = 0; i < n; i++)
      if (x[i] % l != 0)
	return;
    for (i = 0; i < n; i++)
      x[i] /= l;
    if (d != NULL)
      *d /= l;
  }
}

// The exact division by a prime l: for an odd l, x is divisible by l exactly when |x| inv <= lim modulo
// 2^64, with inv the inverse of l modulo 2^64 and lim = (2^64 - 1) / l, and then x / l = x inv modulo 2^64
typedef struct {
  Z64 l;
  W64 inv;
  W64 lim;
} transport_div;

static void transport_div_init(transport_div* t, Z64 l)
{
  int i;

  t->l = l;
  t->inv = 1;
  t->lim = 0;
  if (l == 2)
    return;
  // Newton's iteration doubles the number of correct bits, from 3 (l l = 1 mod 8)
  t->inv = (W64)l;
  for (i = 0; i < 5; i++)
    t->inv *= 2 - (W64)l * t->inv;
  t->lim = UINT64_MAX / (W64)l;
}

static inline bool transport_div_divides(const transport_div* t, Z64 x)
{
  W64 a = (x < 0) ? -(W64)x : (W64)x;
  return a * t->inv <= t->lim;
}

// as transport_strip, with d not NULL and nonzero; returns the power of l by which they were divided
static Z64 transport_strip_div(Z64* x, int n, Z64* d, const transport_div* t)
{
  int i;
  Z64 D = 1;

  if (t->l == 2) {
    W64 o = (W64)(*d);
    int e;
    for (i = 0; i < n; i++)
      o |= (W64)x[i];
    e = __builtin_ctzll(o);
    if (e == 0)
      return 1;
    for (i = 0; i < n; i++)
      x[i] >>= e;
    *d >>= e;
    return ((Z64)1) << e;
  }
  for (;;) {
    if (!transport_div_divides(t, *d))
      return D;
    for (i = 0; i < n; i++)
      if (!transport_div_divides(t, x[i]))
	return D;
    for (i = 0; i < n; i++)
      x[i] = (Z64)((W64)x[i] * t->inv);
    *d = (Z64)((W64)(*d) * t->inv);
    D *= t->l;
  }
}

// the bitwise or of the absolute values of the entries of A, a bound for them
static W64 transport_bound(const square_matrix_t A)
{
  W64 o = 0;
  int r, c;

  for (r = 0; r < QF_RANK; r++)
    for (c = 0; c < QF_RANK; c++)
      o |= (W64)((A[r][c] < 0) ? -A[r][c] : A[r][c]);
  return o;
}

// res = A B, for A / dA and B / dB, whose entries are at most bA and bB in absolute value, reduced by the
// powers of p and q common to the entries and the denominator (all of its prime factors); exits if it does
// not fit in 64 bits
static void transport_isom_mul(transport_isom* res, const square_matrix_t A, Z64 dA, W64 bA,
			       const square_matrix_t B, Z64 dB, W64 bB, const transport_div* dp,
			       const transport_div* dq)
{
  __int128 acc, d;
  int r, c, k;
  W64 o = 0;

  d = (__int128)dA * dB;
  if ((d > INT64_MAX) || (d < -INT64_MAX)) {
    fprintf(stderr, "Error: a carried isometry does not fit in 64 bits\n");
    exit(EXIT_FAILURE);
  }
  // when the entries are below 2^30 in absolute value, the sums of 5 products fit in 64 bits
  if ((bA | bB) < (((W64)1) << 30)) {
    for (r = 0; r < QF_RANK; r++)
      for (c = 0; c < QF_RANK; c++) {
	Z64 acc64 = 0;
	for (k = 0; k < QF_RANK; k++)
	  acc64 += A[r][k] * B[k][c];
	res->s[r][c] = acc64;
	o |= (W64)((acc64 < 0) ? -acc64 : acc64);
      }
  }
  else
    for (r = 0; r < QF_RANK; r++)
      for (c = 0; c < QF_RANK; c++) {
	acc = 0;
	for (k = 0; k < QF_RANK; k++)
	  acc += (__int128)A[r][k] * B[k][c];
	if ((acc > INT64_MAX) || (acc < -INT64_MAX)) {
	  fprintf(stderr, "Error: a carried isometry does not fit in 64 bits\n");
	  exit(EXIT_FAILURE);
	}
	res->s[r][c] = (Z64)acc;
	o |= (W64)((acc < 0) ? -acc : acc);
      }
  res->denom = (Z64)d;
  // the entries divided by D are at most o / D
  o /= (W64)transport_strip_div(&(res->s[0][0]), QF_RANK * QF_RANK, &(res->denom), dp);
  o /= (W64)transport_strip_div(&(res->s[0][0]), QF_RANK * QF_RANK, &(res->denom), dq);
  res->bound = o;
}

// the line mod q of c^(-1) l for the isometry c = S / d from the class C to the frame X, whose inverse
// is Q_C^(-1) S^t Q_X d^(-1): with x = Q_X l and adj a nonzero integral multiple of Q_C^(-1) (from
// fmpz_mat_inv), the line of adj S^t x, divided by the power of q common to its entries (the scalars do
// not change the line)
static void transport_line(vector_t res, const transport_isom* c, const vector_t x, const square_matrix_t adj,
			   Z64 q)
{
  __int128 y[QF_RANK], z[QF_RANK];
  int r, k;

  for (r = 0; r < QF_RANK; r++) {
    y[r] = 0;
    for (k = 0; k < QF_RANK; k++)
      y[r] += (__int128)c->s[k][r] * x[k];
  }
  for (r = 0; r < QF_RANK; r++) {
    z[r] = 0;
    for (k = 0; k < QF_RANK; k++)
      z[r] += (__int128)adj[r][k] * y[k];
  }
  for (r = 0; r < QF_RANK; r++) {
    if ((z[r] > INT64_MAX) || (z[r] < -INT64_MAX)) {
      fprintf(stderr, "Error: a carried line does not fit in 64 bits\n");
      exit(EXIT_FAILURE);
    }
    res[r] = (Z64)z[r];
  }
  transport_strip(res, QF_RANK, NULL, q);
  for (r = 0; r < QF_RANK; r++)
    res[r] = ((res[r] % q) + q) % q;
}

// x = Q l, for the line l of the Gram matrix Q
static void transport_gram_line(vector_t x, const square_matrix_t Q, const vector_t l)
{
  int r, k;

  for (r = 0; r < QF_RANK; r++) {
    x[r] = 0;
    for (k = 0; k < QF_RANK; k++)
      x[r] += Q[r][k] * l[k];
  }
}

// the full isometry of a carried one, with its inverse, for the checks and the spinor bits
static void transport_isom_full(isometry_t full, const transport_isom* c)
{
  isometry_init_set_square_matrix(full, c->s, c->denom);
}

// The stack of lines to visit holds at most this many items (about 2 MB). A line reached when it is
// full is not marked as seen: it is reached again from another line, or found later as the first line of
// a new orbit, at the cost of one more isometry test. At D = 61, p = 97 this gives 48351 isometry tests
// for the 8 columns, with 10 MB, in less than the time of the orbits.
#define TRANSPORT_MAX_STACK (((slong)1) << 12)

static slong transport_memory_mb = TRANSPORT_DEFAULT_MEMORY_MB;

void hecke_transport_set_memory(slong mb)
{
  transport_memory_mb = mb;
}

// the memory of the lines of p, in bits: 1 a line with the bitmap (2 for p = 2), up to 256 with the hash set
static W64 transport_bits_needed(int p, bool bitmap)
{
  W64 lines = (W64)p * p * p + (W64)p * p + p + 1;
  return lines * (bitmap ? ((p == 2) ? 2 * TRANSPORT_BITS_PER_LINE : TRANSPORT_BITS_PER_LINE) :
		  TRANSPORT_BITS_PER_LINE_HASH);
}

bool hecke_transport_fits(int p)
{
  return transport_bits_needed(p, true) <= (((W64)transport_memory_mb) << 23);
}

int hecke_transport_max_prime(void)
{
  int p, best = 0;
  for (p = 2; hecke_transport_fits(p); p = (int)n_nextprime(p, 1))
    best = p;
  return best;
}

// the spinor bits of the isometry c : keys[i] -> keys[j], normalized to the frame of keys[0] as in
// process_isotropic_vector_nbr_data_all_conductors
static W64 transport_bits(const genus_t genus, int i, int j, const isometry_t c)
{
  isometry_t s_norm, s_inv;
  W64 bits;

  isometry_init(s_norm);
  isometry_mul(s_norm, genus->isoms[i], c);
  isometry_inv(s_inv, genus->isoms[j]);
  isometry_muleq_right(s_norm, s_inv);
  bits = spinor_norm_isom(genus->spinor, s_norm);
  isometry_clear(s_norm);
  isometry_clear(s_inv);
  return bits;
}

// A loop of the table of T_q from L back to L through other classes: L = X_0, X_1, ..., X_{n-1}, X_n = L
// with T->cls[X_t][e_t] = X_{t+1}, for n = 2 or 3. The isometry T->isom[X_t][e_t] takes the coordinates of
// X_{t+1} to those of X_t, so the generator acts by the steps g[0] = T->isom[X_{n-1}][e_{n-1}] (from L to
// X_{n-1}), ..., g[n-1] = T->isom[L][e_0] (back to L), each at its line lg[s] (transport_step). Their
// product is an isometry of L[1/q] which the isometries of the table going back to L directly may not
// give, and it can make the orbits of the lines larger, so that fewer of them are tested for isometry.
#define TRANSPORT_MAX_STEPS 3
typedef struct {
  int len;
  const isometry_struct* g[TRANSPORT_MAX_STEPS];
  vector_t lg[TRANSPORT_MAX_STEPS];
  vector_t qlg[TRANSPORT_MAX_STEPS];  // Q lg[s], for the Gram matrix Q of the frame of the step
  W64 bits[TRANSPORT_MAX_STEPS];
  W64 gb[TRANSPORT_MAX_STEPS];  // the bounds of the entries of g[s] (T->bound)
  int gneg[TRANSPORT_MAX_STEPS];  // the signs of their determinants (T->det_neg)
  square_matrix_t h;  // the numerator of the product g[len - 1] ... g[0], which moves the lines
} transport_loop;

// At most this many loops are generators: each costs a product mod p for every line reached. The loops
// of length 3 are used only while the class has fewer than TRANSPORT_FEW_GENS generators from the table
// (the isometries g and the loops of length 2).
#define TRANSPORT_MAX_LOOPS 32
#define TRANSPORT_FEW_GENS 8

// adds the loop of the steps (cls[s], e[s]), s = 0, ..., len - 1, in the order of the action, unless its
// product is an automorphism of L (as a loop which goes back along the line by which it left), which gives
// no new line
static void transport_add_loop(transport_loop* loops, slong* num_loops, int len, const int* cls,
			       const slong* e, Z64 q, W64 mask, const tq_table_t T, const square_matrix_t* keys)
{
  transport_loop* l = &(loops[*num_loops]);
  isometry_t h, tmp;
  int st;

  isometry_init(h);
  for (st = 0; st < len; st++) {
    isometry_init(tmp);
    isometry_mul(tmp, T->isom[cls[st]][e[st]], h);
    isometry_init_set(h, tmp);
    isometry_clear(tmp);
    isometry_reduce(h);
  }
  if (((h->denom == 1) || (h->denom == -1)) && ((h->inv_denom == 1) || (h->inv_denom == -1))) {
    isometry_clear(h);
    return;
  }
  square_matrix_set(l->h, h->s);
  isometry_clear(h);
  l->len = len;
  for (st = 0; st < len; st++) {
    l->g[st] = T->isom[cls[st]][e[st]];
    line_of_inverse(l->lg[st], l->g[st], q);
    transport_gram_line(l->qlg[st], keys[T->cls[cls[st]][e[st]]], l->lg[st]);
    l->bits[st] = T->spin[cls[st]][e[st]] & mask;
    l->gb[st] = T->bound[cls[st]][e[st]];
    l->gneg[st] = T->det_neg[cls[st]][e[st]];
  }
  (*num_loops)++;
}

// the image of an item under an isometry g of the table, from the q-neighbor of a class at the line l_g
// to a class: c_{gv} = g c_v t, with t from the table at (cls, line of c_v^(-1) l_g mod q)
// (the line of c_v^(-1) l_g by transport_line, from qlg = Q l_g for the Gram matrix Q of the frame of the
// item, and the integral multiples adj of the inverses of the Gram matrices of the classes)
static void transport_step(transport_item* child, const transport_item* item, const isometry_struct* g,
			   W64 bound_g, int neg_g, const vector_t qlg, W64 bits_g, W64 mask, const tq_table_t T,
			   const square_matrix_t* adj, const transport_div* dp, const transport_div* dq)
{
  transport_isom tmp;
  slong idx;
  vector_t lw;
  const isometry_struct* t;

  transport_line(lw, &(item->c), qlg, adj[item->cls], T->q);
  idx = tq_table_pos(T, item->cls, lw);
  if (idx < 0) {
    fprintf(stderr, "Error: a carried line is not in the table of T_%ld\n", (long)T->q);
    exit(EXIT_FAILURE);
  }
  t = T->isom[item->cls][idx];
  transport_isom_mul(&tmp, g->s, g->denom, bound_g, item->c.s, item->c.denom, item->c.bound, dp, dq);
  transport_isom_mul(&(child->c), tmp.s, tmp.denom, tmp.bound, t->s, t->denom, T->bound[item->cls][idx],
		     dp, dq);
  child->cls = T->cls[item->cls][idx];
  child->bits = item->bits ^ bits_g ^ (T->spin[item->cls][idx] & mask);
  child->det_neg = item->det_neg ^ neg_g ^ T->det_neg[item->cls][idx];
}

// the images of an item under the generator a, as in the comments of hecke_col_all_conductors_transport:
// c_{av} = a c_v for an automorphism, c_{gv} = g c_v t for g (transport_step), and the steps of a loop
static void transport_child(transport_item* child, const transport_item* item, int a, int num_auts,
			    int num_gs, const isometry_struct* g, const vector_t* qlgs, const W64* bits_gen,
			    const W64* bound_gen, const int* neg_gen, W64 mask, const tq_table_t T, const transport_loop* loops,
			    const square_matrix_t* adj, const transport_div* dp, const transport_div* dq)
{
  transport_item mid;

  if (a < num_auts) {
    transport_isom_mul(&(child->c), g->s, g->denom, bound_gen[a], item->c.s, item->c.denom, item->c.bound,
		       dp, dq);
    child->cls = item->cls;
    child->bits = item->bits ^ bits_gen[a];
    child->det_neg = item->det_neg ^ neg_gen[a];
  }
  else if (a < num_auts + num_gs)
    transport_step(child, item, g, bound_gen[a], neg_gen[a], qlgs[a - num_auts], bits_gen[a], mask, T, adj, dp,
		   dq);
  else {
    const transport_loop* l = &(loops[a - num_auts - num_gs]);
    int st;
    mid = *item;
    for (st = 0; st < l->len; st++) {
      transport_step(child, &mid, l->g[st], l->gb[st], l->gneg[st], l->qlg[st], l->bits[st], mask, T, adj, dp,
		     dq);
      if (st < l->len - 1)
	mid = *child;
    }
  }
}

// with OMF5_TRANSPORT_CHECK: the carried isometry is an isometry onto the class, with denominators
// products of p and q
static void transport_check_child(transport_item* child, int a, int num_auts, int num_gs, int gen_idx,
				  int p, Z64 q, const genus_t genus)
{
  isometry_t full;
  Z64 d1, d2;

  transport_isom_full(full, &(child->c));
  d1 = full->denom;
  d2 = full->inv_denom;
  if (!isometry_is_isom(full, genus->genus_reps->keys[gen_idx], genus->genus_reps->keys[child->cls]))
    fprintf(stderr, "transport: not an isometry, generator %d (%s), class %d -> %d\n", a,
	    (a < num_auts) ? "aut" : ((a < num_auts + num_gs) ? "g" : "loop"), gen_idx, child->cls);
  while (d1 % p == 0) d1 /= p;
  while (d1 % q == 0) d1 /= q;
  while (d2 % p == 0) d2 /= p;
  while (d2 % q == 0) d2 /= q;
  if ((d1 != 1 && d1 != -1) || (d2 != 1 && d2 != -1))
    fprintf(stderr, "transport: denominators %ld, %ld, generator %d (%s), class %d -> %d\n",
	    (long)full->denom, (long)full->inv_denom, a,
	    (a < num_auts) ? "aut" : ((a < num_auts + num_gs) ? "g" : "loop"), gen_idx, child->cls);
}

// the column of hecke_col_all_conductors_transport (hist not NULL) or of hecke_col_transport_visit (visit
// not NULL, k = 1)
static slong transport_col(slong* hist, transport_visit_fn visit, void* ctx, int p, int k, int gen_idx,
			   const genus_t genus, const tq_table_t T)
{
  neighbor_manager_t nbr_man;
  nbr_data_t nd;
  aut_grp_t grp;
  square_matrix_t nbr;
  isometry_t *auts, *gs, s_nbr, hash_isom;
  W64 *bits_gen, *bound_gen, mask;
  int* neg_gen;
  transport_div dp, dq;
  W64 key[LATTICE_KEY_WORDS];
  bool check, is_new, has_root;
  vector_t *lgs, *qlgs, u, w;
  square_matrix_t *adj, *rgen;
  Z64 B[QF_RANK][QF_RANK];
  slong num_gs, num_loops, idx, lc, num_items, cap_items, num_roots, num_nbrs = 0, num_all;
  int num_auts;
  transport_loop* loops;
  int len;
  int a, i, r, c, chart;
  slong num_isom;
  double theta_time, isom_time;
  Z64 q = T->q, m = (Z64)p * p * p;
  seen_set_struct seen;
  lattice_set_struct lseen;
  transport_item* stack;
  transport_item item, child;
  fmpz_mat_t nbr_fmpz, s_fmpz;
  square_matrix_t square_one;

  assert(q != p);
  transport_div_init(&dp, p);
  transport_div_init(&dq, q);
  square_matrix_one(square_one);
  assert((k == 1) || (k == 2));
  assert(gen_idx < T->num_classes);
  chart = -1;
  if (k == 1) {
    // at an odd p the lines are kept in a bitmap of the projection from an isotropic line; at p = 2, in a
    // bitmap when the Gram matrix of the class has a diagonal entry prime to 2, and otherwise in a hash
    // set, which takes more memory: then, if it does not fit, the column is left to the orbits (-1)
    if ((p != 2) && seen_set_nondegenerate(genus->genus_reps->keys[gen_idx], p))
      chart = SEEN_SET_PROJ;
    else {
      // 2 bits a line, or the hash set
      chart = seen_set_chart(genus->genus_reps->keys[gen_idx], p);
      if ((chart < 0) && (transport_bits_needed(p, false) > (((W64)transport_memory_mb) << 23)))
	return -1;
      if ((chart >= 0) && (p != 2) &&
	  (2 * transport_bits_needed(p, true) > (((W64)transport_memory_mb) << 23)))
	return -1;
    }
  }
  else {
    // the p^2-neighbors are kept in a hash set of their keys, of up to 4 slots of 8 LATTICE_KEY_WORDS
    // bytes and a flag for each of them; if it does not fit, the column is left to the neighbors (-1)
    nbr_data_init(nd, genus->genus_reps->keys[gen_idx], p, 2);
    num_nbrs = number_of_neighbors(nd, false);
    if ((W64)num_nbrs * 4 * (8 * LATTICE_KEY_WORDS + 1) > (((W64)transport_memory_mb) << 20)) {
      nbr_data_clear(nd);
      return -1;
    }
  }
  num_isom = 0;
  theta_time = isom_time = 0;

  // the generators: the automorphisms of L (grp->gens, as isometries), and the
  // isometries of the table which go back to L
  aut_grp_init_square_matrix(grp, genus->genus_reps->keys[gen_idx]);
  auts = (isometry_t*)malloc((grp->num_gens + 1) * sizeof(isometry_t));
  // the elements of nbr_process_init are the transposes of the products of grp->gens, and their
  // transposes are isometries, so the generators themselves are isometries
  for (a = 0; a < grp->num_gens; a++)
    isometry_init_set_square_matrix(auts[a], grp->gens[a], 1);
  check = (getenv("OMF5_TRANSPORT_CHECK") != NULL);
  mask = (((W64)1) << genus->spinor->num_primes) - 1;
  gs = (isometry_t*)malloc((T->num_lines[gen_idx] + 1) * sizeof(isometry_t));
  lgs = (vector_t*)malloc((T->num_lines[gen_idx] + 1) * sizeof(vector_t));
  qlgs = (vector_t*)malloc((T->num_lines[gen_idx] + 1) * sizeof(vector_t));
  num_gs = 0;
  // the spinor bits of each generator: the spinor norm is multiplicative, so the bits of a product of
  // isometries, normalized to the frame of keys[0], are the XOR of theirs
  bits_gen = (W64*)malloc((grp->num_gens + T->num_lines[gen_idx] + 1) * sizeof(W64));
  // and the bounds of their entries
  bound_gen = (W64*)malloc((grp->num_gens + T->num_lines[gen_idx] + 1) * sizeof(W64));
  // and the signs of their determinants
  neg_gen = (int*)malloc((grp->num_gens + T->num_lines[gen_idx] + 1) * sizeof(int));
  for (a = 0; a < grp->num_gens; a++) {
    bits_gen[a] = transport_bits(genus, gen_idx, gen_idx, auts[a]);
    bound_gen[a] = transport_bound(auts[a]->s);
    neg_gen[a] = tq_table_det_neg(auts[a]->s, 1);
  }
  for (idx = 0; idx < T->num_lines[gen_idx]; idx++)
    if (T->cls[gen_idx][idx] == gen_idx) {
      isometry_init_set(gs[num_gs], T->isom[gen_idx][idx]);
      line_of_inverse(lgs[num_gs], gs[num_gs], q);
      transport_gram_line(qlgs[num_gs], genus->genus_reps->keys[gen_idx], lgs[num_gs]);
      bits_gen[grp->num_gens + num_gs] = T->spin[gen_idx][idx] & mask;
      bound_gen[grp->num_gens + num_gs] = T->bound[gen_idx][idx];
      neg_gen[grp->num_gens + num_gs] = T->det_neg[gen_idx][idx];
      num_gs++;
    }
  // integral multiples of the inverses of the Gram matrices of the classes, for the lines of the steps
  // (transport_line)
  adj = (square_matrix_t*)malloc(T->num_classes * sizeof(square_matrix_t));
  for (idx = 0; idx < T->num_classes; idx++) {
    fmpz_mat_t Qf, Af;
    fmpz_t den;
    fmpz_mat_init_set_square_matrix(Qf, genus->genus_reps->keys[idx]);
    fmpz_mat_init(Af, QF_RANK, QF_RANK);
    fmpz_init(den);
    fmpz_mat_inv(Af, den, Qf);
    square_matrix_set_fmpz_mat(adj[idx], Af);
    fmpz_clear(den);
    fmpz_mat_clear(Af);
    fmpz_mat_clear(Qf);
  }
  // the loops of length 2, and then of length 3 if the class has few generators from the table, in the
  // order of the table, at most TRANSPORT_MAX_LOOPS of them
  loops = (transport_loop*)malloc(TRANSPORT_MAX_LOOPS * sizeof(transport_loop));
  num_loops = 0;
  for (len = 2; len <= TRANSPORT_MAX_STEPS; len++) {
    slong e0, e1, e2;
    if ((len == 3) && (num_gs + num_loops >= TRANSPORT_FEW_GENS))
      break;
    for (e0 = 0; (e0 < T->num_lines[gen_idx]) && (num_loops < TRANSPORT_MAX_LOOPS) &&
	   ((len == 2) || (num_gs + num_loops < TRANSPORT_FEW_GENS)); e0++) {
      int x1 = T->cls[gen_idx][e0];
      if (x1 == gen_idx)
	continue;
      for (e1 = 0; (e1 < T->num_lines[x1]) && (num_loops < TRANSPORT_MAX_LOOPS) &&
	     ((len == 2) || (num_gs + num_loops < TRANSPORT_FEW_GENS)); e1++) {
	int x2 = T->cls[x1][e1];
	if (len == 2) {
	  if (x2 == gen_idx) {
	    int cls[2] = {x1, gen_idx};
	    slong e[2] = {e1, e0};
	    transport_add_loop(loops, &num_loops, 2, cls, e, q, mask, T, genus->genus_reps->keys);
	  }
	  continue;
	}
	if (x2 == gen_idx)
	  continue;
	for (e2 = 0; (e2 < T->num_lines[x2]) && (num_gs + num_loops < TRANSPORT_FEW_GENS) &&
	       (num_loops < TRANSPORT_MAX_LOOPS); e2++)
	  if (T->cls[x2][e2] == gen_idx) {
	    int cls[3] = {x2, x1, gen_idx};
	    slong e[3] = {e2, e1, e0};
	    transport_add_loop(loops, &num_loops, 3, cls, e, q, mask, T, genus->genus_reps->keys);
	  }
      }
    }
  }

  if (k == 1)
    seen_set_init(&seen, genus->genus_reps->keys[gen_idx], p, chart);
  // the numerators of the generators mod p, which move the lines of T_p: their denominators are 1 or powers
  // of q, prime to p, and the lines are projective; in the frame of the seen set
  rgen = (square_matrix_t*)malloc((grp->num_gens + num_gs + num_loops + 1) * sizeof(square_matrix_t));
  if (k == 1)
    for (a = 0; a < grp->num_gens + num_gs + num_loops; a++)
      seen_set_mat_to_frame(rgen[a], &seen, (a < grp->num_gens) ? auts[a]->s :
			    ((a < grp->num_gens + num_gs) ? gs[a - grp->num_gens]->s : loops[a - grp->num_gens - num_gs].h));
  else {
    lattice_set_init(&lseen, p, num_nbrs);
    fmpz_mat_init(nbr_fmpz, QF_RANK, QF_RANK);
    fmpz_mat_init(s_fmpz, QF_RANK, QF_RANK);
  }
  cap_items = 1024;
  stack = (transport_item*)malloc(cap_items * sizeof(transport_item));
  num_auts = grp->num_gens;
  num_all = num_auts + num_gs + num_loops;

  lc = 0;
  num_roots = 0;
  // the neighbors, as the managers of the orbits (T_p) and of the neighbors (T_{p^2}) give them: the first
  // one of each orbit is tested for isometry, and the others are carried from it
  for (i = 0; i < ((k == 1) ? p : 1); i++) {
    if (k == 1)
      nbr_process_init(nbr_man, genus->genus_reps->keys[gen_idx], p, i, genus->isoms[gen_idx]);
    while ((k == 1) ? !nbr_process_has_ended(nbr_man) : !nbr_data_has_ended(nd)) {
      if (k == 1) {
	seen_set_to_frame(u, &seen, nbr_man->iso_vec);
	is_new = seen_set_insert(&seen, u);
	has_root = is_new && nbr_process_build_nb_and_isom(nbr, s_nbr, nbr_man);
      }
      else {
	nbr_data_build_neighbor(nbr_fmpz, s_fmpz, nd);
	for (r = 0; r < QF_RANK; r++)
	  for (c = 0; c < QF_RANK; c++)
	    B[r][c] = (Z64)(((fmpz_get_si(fmpz_mat_entry(s_fmpz, r, c)) % m) + m) % m);
	lattice_key(key, &lseen, (const Z64 (*)[QF_RANK])B);
	is_new = lattice_set_insert(&lseen, key);
	has_root = is_new;
	if (has_root) {
	  square_matrix_set_fmpz_mat(nbr, nbr_fmpz);
	  isometry_init_set_fmpz_mat(s_nbr, s_fmpz, p);
	}
      }
      if (has_root) {
	// a new orbit: its first neighbor is tested for isometry
	int j = hash_table_index_and_isom(genus->genus_reps, nbr, hash_isom, &theta_time, &isom_time,
					  &num_isom);
	num_roots++;
	if (k == 1)
	  vector_set(stack[0].v, u);
	else
	  memcpy(stack[0].B, B, sizeof(B));
	stack[0].cls = j;
	{
	  isometry_t c0;
	  isometry_init(c0);
	  isometry_mul(c0, s_nbr, hash_isom);
	  stack[0].bits = transport_bits(genus, gen_idx, j, c0);
	  stack[0].det_neg = (visit != NULL) ? tq_table_det_neg(c0->s, c0->denom) : 0;
	  transport_isom_mul(&(stack[0].c), c0->s, c0->denom, transport_bound(c0->s), square_one, 1, 1, &dp,
			     &dq);
	  isometry_clear(c0);
	}
	isometry_clear(hash_isom);
	num_items = 1;
	while (num_items > 0) {
	  item = stack[--num_items];
	  // the entry of this neighbor
	  if (check) {
	    isometry_t full;
	    transport_isom_full(full, &(item.c));
	    if (item.bits != transport_bits(genus, gen_idx, item.cls, full))
	      fprintf(stderr, "transport: carried spinor bits differ, class %d -> %d\n", gen_idx, item.cls);
	  }
	  if (check && (visit != NULL) && (item.det_neg != tq_table_det_neg(item.c.s, item.c.denom)))
	    fprintf(stderr, "transport: carried sign of the determinant differs, class %d -> %d\n", gen_idx, item.cls);
	  if (hist != NULL)
	    hist[(((W64)item.cls) << (genus->spinor->num_primes)) | item.bits]++;
	  else
	    visit(ctx, item.cls, item.bits, item.det_neg, item.c.s, item.c.denom);
	  lc++;
	  // its images under the generators. A neighbor reached when the stack is full is left for later: it
	  // is reached again from another one, or begins a new orbit. The numbers of generators do not change
	  // here, but the compiler cannot tell through the writes below, so they are read once; and the
	  // generator is found only for a new image.
	  for (a = 0; (a < num_all) && (num_items < TRANSPORT_MAX_STACK); a++) {
	    const isometry_struct* g;
	    const transport_loop* l;
	    if (k == 1) {
	      mat_vec_mod_p(w, rgen[a], item.v, p);
	      if (!seen_set_insert(&seen, w))
		continue;
	      vector_set(child.v, w);
	    }
	    g = (a < num_auts) ? auts[a] : ((a < num_auts + num_gs) ? gs[a - num_auts] : NULL);
	    l = (g == NULL) ? &(loops[a - num_auts - num_gs]) : NULL;
	    if (k != 1) {
	      mat_mat_mod(child.B, (g != NULL) ? g->s : l->h, (const Z64 (*)[QF_RANK])item.B, m);
	      lattice_key(key, &lseen, (const Z64 (*)[QF_RANK])child.B);
	      if (!lattice_set_insert(&lseen, key))
		continue;
	    }
	    transport_child(&child, &item, a, num_auts, num_gs, g, qlgs, bits_gen, bound_gen, neg_gen, mask, T,
			    loops, adj, &dp, &dq);
	    if (check)
	      transport_check_child(&child, a, grp->num_gens, num_gs, gen_idx, p, q, genus);
	    if (num_items == cap_items) {
	      cap_items *= 2;
	      stack = (transport_item*)realloc(stack, cap_items * sizeof(transport_item));
	      if (stack == NULL) {
		fprintf(stderr, "Error: out of memory in hecke_col_all_conductors_transport\n");
		exit(EXIT_FAILURE);
	      }
	    }
	    stack[num_items++] = child;
	  }
	}
	square_matrix_clear(nbr);
	isometry_clear(s_nbr);
      }
      if (k == 1)
	nbr_process_advance(nbr_man);
      else
	nbr_data_get_next_neighbor(nd);
    }
    if (k == 1)
      nbr_process_clear(nbr_man);
  }

  if (check)
    fprintf(stderr, "transport stats: class %d, p = %d, k = %d, q = %ld, %ld generators of Aut, %ld g's, %ld loops, %ld roots, %ld neighbors\n",
	    gen_idx, p, k, (long)q, (long)grp->num_gens, (long)num_gs, (long)num_loops, (long)num_roots,
	    (long)lc);
  free(stack);
  if (k == 1)
    seen_set_clear(&seen);
  else {
    lattice_set_clear(&lseen);
    fmpz_mat_clear(nbr_fmpz);
    fmpz_mat_clear(s_fmpz);
    nbr_data_clear(nd);
  }
  for (a = 0; a < grp->num_gens; a++)
    isometry_clear(auts[a]);
  free(auts);
  for (idx = 0; idx < num_gs; idx++)
    isometry_clear(gs[idx]);
  free(gs);
  free(lgs);
  free(qlgs);
  free(rgen);
  free(adj);
  free(loops);
  free(bits_gen);
  free(bound_gen);
  free(neg_gen);
  aut_grp_clear(grp);

  return lc;
}

slong hecke_col_all_conductors_transport(slong* hist, int p, int k, int gen_idx, const genus_t genus,
					 const tq_table_t T)
{
  return transport_col(hist, NULL, NULL, p, k, gen_idx, genus, T);
}

slong hecke_col_transport_visit(transport_visit_fn visit, void* ctx, int p, int gen_idx, const genus_t genus,
				const tq_table_t T)
{
  return transport_col(NULL, visit, ctx, p, 1, gen_idx, genus, T);
}
