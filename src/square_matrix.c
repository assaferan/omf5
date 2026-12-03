#include <assert.h>
#include <inttypes.h>
#include <limits.h>
#include <stdio.h>
#include <stdlib.h>

#include <carat/matrix.h>
#include <carat/symm.h>

#include <flint/fmpq.h>
#include <flint/fmpq_mat.h>
#include <flint/fmpz.h>
#include <flint/fmpz_mat.h>

#include "arith.h"
#include "square_matrix.h"

void square_matrix_init(square_matrix_t mat)
{
  // no need to allocate any thing here
  return;
}

void square_matrix_clear(square_matrix_t mat)
{
  // we didn't allocate anything
  return;
}

void square_matrix_init_set_symm_A(square_matrix_t Q, const Z64* coeff_vec)
{
  int row, col, idx;
  
  row = 0;
  col = 0;
  for (idx = 0; idx < QF_RANK*(QF_RANK+1)/2; idx++)
    {
      Q[row][col] = coeff_vec[idx];
      row++;
      if (row > col) {
	row = 0;
	col++;
      }
    }
  for (row = 0; row < QF_RANK-1; row++)
    for (col = row+1; col < QF_RANK; col++)
      Q[col][row] = Q[row][col];

  return;
}

void square_matrix_init_set_symm_GG(square_matrix_t Q, const Z64* coeff_vec)
{
  int row, col, idx;

  row = 0;
  col = 0;
  for (idx = 0; idx < QF_RANK*(QF_RANK+1)/2; idx++)
    {
      Q[row][col] = coeff_vec[idx];
      col++;
      if (col >= QF_RANK) {
	row++;
	col = row;
      }
    }
  for (row = 0; row < QF_RANK; row++)
    for (col = 0; col < row; col++)
      Q[row][col] = Q[col][row];

  for (row = 0; row < QF_RANK; row++) {
    // twice the coefficient has to fit in 64 bits
    if ((Q[row][row] > INT64_MAX / 2) || (Q[row][row] < INT64_MIN / 2)) {
      fprintf(stderr, "Error: the coefficient %" PRId64 " of a lattice is too large\n", Q[row][row]);
      exit(EXIT_FAILURE);
    }
    Q[row][row] *= 2;
  }

#ifdef DEBUG
  square_matrix_print(Q);
#endif // DEBUG
  
  return;
}

void square_matrix_init_set_symm(square_matrix_t mat, const Z64* coeff_vec, const char* alg)
{
  if (strcmp(alg,"A") == 0)
    return square_matrix_init_set_symm_A(mat, coeff_vec);
  if (strcmp(alg,"GG") == 0)
    return square_matrix_init_set_symm_GG(mat, coeff_vec);

  assert(false);
  return;
}

void square_matrix_set(square_matrix_t dest, const square_matrix_t src)
{
  int i,j;

  for (i = 0; i < QF_RANK; i++)
    for (j = 0; j < QF_RANK; j++)
      dest[i][j] = src[i][j];

  return;
}

void vector_set(vector_t dest, const vector_t src)
{
  int i;
  for (i = 0; i < QF_RANK; i++)
    dest[i] = src[i];

  return;
}

void square_matrix_set_fmpz_mat(square_matrix_t dest, const fmpz_mat_t src)
{
  int i,j;

  for (i = 0; i < QF_RANK; i++)
    for (j = 0; j < QF_RANK; j++)
      dest[i][j] = fmpz_get_si(fmpz_mat_entry(src,i,j));

  return;
}

int square_matrix_set_matrix_TYP(square_matrix_t dest, matrix_TYP* src)
{
  int i,j;
  for (i = 0; i < QF_RANK; i++)
    for (j = 0; j < QF_RANK; j++)
      dest[i][j] = src->array.SZ[i][j];

  return src->kgv;
}

void fmpz_mat_init_set_square_matrix(fmpz_mat_t dest, const square_matrix_t src)
{
  int i,j;
  fmpz_mat_init(dest, QF_RANK, QF_RANK);
  for (i = 0; i < QF_RANK; i++)
    for (j = 0; j < QF_RANK; j++)
      fmpz_init_set_si(fmpz_mat_entry(dest,i,j), src[i][j]);

  return;
}

matrix_TYP* matrix_TYP_init_set_square_matrix(const square_matrix_t mat)
{
  int i,j;
  matrix_TYP* nmat;

  nmat = init_mat(QF_RANK, QF_RANK, "");
  for (i = 0; i < QF_RANK; i++)
    for (j = 0; j < QF_RANK; j++) {
      // the entries of a matrix of CARAT are ints
      if ((mat[i][j] > INT_MAX) || (mat[i][j] < INT_MIN)) {
	fprintf(stderr, "Error: the entry %" PRId64 " of the Gram matrix of a lattice does not fit in 32 bits\n", mat[i][j]);
	exit(EXIT_FAILURE);
      }
      nmat->array.SZ[i][j] = mat[i][j];
    }

  return nmat;
}

int vector_cmp(const vector_t vL, const vector_t vR)
{
  int i;
  
  for (i = 0; i < QF_RANK; i++) {
    if (vL[i] > vR[i])
      return 1;
    if (vL[i] < vR[i])
      return -1;
  }

  return 0;
}

bool square_matrix_is_equal(const square_matrix_t mat1, const square_matrix_t mat2)
{
  int i,j;
  for (i = 0; i < QF_RANK; i++)
    for (j = 0; j < QF_RANK; j++)
      if (mat1[i][j] != mat2[i][j])
	return false;

  return true;
}

void square_matrix_zero(square_matrix_t mat)
{
  int i,j;

  for (i = 0; i < QF_RANK; i++)
    for (j = 0; j < QF_RANK; j++)
      mat[i][j] = 0;

  return;
}

void vector_zero(vector_t vec)
{
  int i;

  for (i = 0; i < QF_RANK; i++)
    vec[i] = 0;

  return;
}

void square_matrix_one(square_matrix_t mat)
{
  int i;

  square_matrix_zero(mat);
  for (i = 0; i < QF_RANK; i++)
    mat[i][i] = 1;

  return;
}

bool square_matrix_is_one(const square_matrix_t mat)
{
  int i,j;

  for (i = 0; i < QF_RANK; i++)
    for (j = 0; j < QF_RANK; j++)
      if (mat[i][j] != ((i == j) ? 1 : 0))
	return false;

  return true;
}

bool square_matrix_is_zero(const square_matrix_t mat)
{
  int i,j;

  for (i = 0; i < QF_RANK; i++)
    for (j = 0; j < QF_RANK; j++)
      if (mat[i][j] != 0)
	return false;

  return true;
}

bool vector_is_zero(const vector_t vec)
{
  int i;

  for (i = 0; i < QF_RANK; i++)
    if (vec[i] != 0)
      return false;
      
  return true;
}

// The Gram matrix of a lattice with an integral quadratic form has an even diagonal.
bool square_matrix_is_even(const square_matrix_t mat)
{
  int i;

  for (i = 0; i < QF_RANK; i++)
    if (mat[i][i] % 2 != 0)
      return false;

  return true;
}

// By Sylvester's criterion, a symmetric matrix is positive definite if and only if
// its leading principal minors are all positive. The matrix is assumed to be symmetric.
bool square_matrix_is_positive_definite(const square_matrix_t mat)
{
  fmpz_mat_t Q, minor;
  fmpz_t det;
  bool is_pos_def;
  slong n;

  fmpz_init(det);
  fmpz_mat_init_set_square_matrix(Q, mat);

  is_pos_def = true;
  for (n = 1; (n <= QF_RANK) && (is_pos_def); n++) {
    fmpz_mat_window_init(minor, Q, 0, 0, n, n);
    fmpz_mat_det(det, minor);
    fmpz_mat_window_clear(minor);
    is_pos_def = (fmpz_sgn(det) > 0);
  }

  fmpz_mat_clear(Q);
  fmpz_clear(det);
  
  return is_pos_def;
}

bool square_matrix_is_bad_prime(const square_matrix_t mat, Z64 p)
{
  fmpz_mat_t Q;
  fmpz_t det;
  bool is_bad;
  Z64 disc;

  fmpz_init(det);
  fmpz_mat_init_set_square_matrix(Q, mat);
  fmpz_mat_det(det, Q);
  disc = fmpz_get_si(det) / 2;
  
  is_bad = (disc % p == 0);

  fmpz_clear(det);
  fmpz_mat_clear(Q);
  return is_bad;
}

// !! TODO - we could do this without copying by having a view
void square_matrix_transpose(square_matrix_t tr, const square_matrix_t mat)
{
  int i,j;

  assert(tr != mat);
  
  for (i = 0; i < QF_RANK; i++)
    for (j = 0; j < QF_RANK; j++)
      tr[j][i] = mat[i][j];

  return;
}

void square_matrix_add(square_matrix_t sum, const square_matrix_t matL, const square_matrix_t matR)
{
  int i,j;

  for (i = 0; i < QF_RANK; i++)
    for (j = 0; j < QF_RANK; j++)
      sum[i][j] = matL[i][j]+matR[i][j];

  return;
}

// !! TODO - this could be made faster
void square_matrix_mul(square_matrix_t prod, const square_matrix_t matL, const square_matrix_t matR)
{
  int i,j,k;

  assert((prod != matR) && (prod != matL));
  
  for (i = 0; i < QF_RANK; i++)
    for (j = 0; j < QF_RANK; j++) {
      prod[i][j] = 0;
      for (k = 0; k < QF_RANK; k++)
	prod[i][j] += matL[i][k]*matR[k][j];
    }

  return;
}

void square_matrix_muleq_right(square_matrix_t matL, const square_matrix_t matR)
{
  square_matrix_t prod;

  square_matrix_mul(prod, matL, matR);
  square_matrix_set(matL, prod);

  return;
}
void square_matrix_muleq_left(square_matrix_t matR, const square_matrix_t matL)
{
  square_matrix_t prod;

  square_matrix_mul(prod, matL, matR);
  square_matrix_set(matR, prod);

  return;
}

// The arithmetic is modulo 2^64: greedy calls this, and may overflow (its callers check its result).
void square_matrix_mul_vec_left(vector_t prod, const vector_t vec, const square_matrix_t mat)
{
  W64 sum[QF_RANK];
  int i, j;

  for (j = 0; j < QF_RANK; j++)
    sum[j] = 0;
  
  for (i = 0; i < QF_RANK; i++)
    for (j = 0; j < QF_RANK; j++)
      sum[j] += (W64)vec[i]*(W64)mat[i][j];

  for (j = 0; j < QF_RANK; j++)
    prod[j] = (Z64)sum[j];
  
  return;
}

typedef __int128 Z128;

static Z128 z128_abs(Z128 x)
{
  return (x < 0) ? -x : x;
}

// the gcd of a and b, which are not both 0 and are below 2^127 in absolute value
static Z128 z128_gcd(Z128 a, Z128 b)
{
  Z128 t;

  a = z128_abs(a);
  b = z128_abs(b);
  while (b != 0) {
    t = a % b;
    a = b;
    b = t;
  }
  return a;
}

// The determinant of the 4 x 4 matrix of the rows and columns of mat other than row r and column c,
// whose entries are below 2^23 in absolute value, so that it is below 24 2^92.
static Z128 square_matrix_minor_4(const square_matrix_t mat, int r, int c)
{
  Z64 m[4][4];
  Z128 lo[6], hi[6];
  int i, j, ii, jj;

  for (i = 0, ii = 0; i < QF_RANK; i++) {
    if (i == r)
      continue;
    for (j = 0, jj = 0; j < QF_RANK; j++) {
      if (j == c)
	continue;
      m[ii][jj++] = mat[i][j];
    }
    ii++;
  }
  // the Laplace expansion along the first two rows: the 2 x 2 minors of the columns (0,1), (0,2),
  // (0,3), (1,2), (1,3), (2,3) in rows 0, 1 and in rows 2, 3
  lo[0] = (Z128)m[0][0]*m[1][1] - (Z128)m[0][1]*m[1][0];
  lo[1] = (Z128)m[0][0]*m[1][2] - (Z128)m[0][2]*m[1][0];
  lo[2] = (Z128)m[0][0]*m[1][3] - (Z128)m[0][3]*m[1][0];
  lo[3] = (Z128)m[0][1]*m[1][2] - (Z128)m[0][2]*m[1][1];
  lo[4] = (Z128)m[0][1]*m[1][3] - (Z128)m[0][3]*m[1][1];
  lo[5] = (Z128)m[0][2]*m[1][3] - (Z128)m[0][3]*m[1][2];
  hi[0] = (Z128)m[2][0]*m[3][1] - (Z128)m[2][1]*m[3][0];
  hi[1] = (Z128)m[2][0]*m[3][2] - (Z128)m[2][2]*m[3][0];
  hi[2] = (Z128)m[2][0]*m[3][3] - (Z128)m[2][3]*m[3][0];
  hi[3] = (Z128)m[2][1]*m[3][2] - (Z128)m[2][2]*m[3][1];
  hi[4] = (Z128)m[2][1]*m[3][3] - (Z128)m[2][3]*m[3][1];
  hi[5] = (Z128)m[2][2]*m[3][3] - (Z128)m[2][3]*m[3][2];
  return lo[0]*hi[5] - lo[1]*hi[4] + lo[2]*hi[3] + lo[3]*hi[2] - lo[4]*hi[1] + lo[5]*hi[0];
}

/* square_matrix_inv_fits in 128-bit arithmetic, for mat with entries below 2^23 in absolute value:
   the inverse of mat / denom is denom adj(mat) / det(mat), its entries are put in lowest terms, and
   the common denominator is the lcm of their denominators, as fmpq_mat_get_fmpz_mat_matwise finds it.
   Returns 1 when the inverse fits in 64 bits, 0 when it does not, and -1 when it is not decided
   here (larger entries, denom not positive, det(mat) = 0, or an intermediate value too large). */
static int square_matrix_inv_fits_128(square_matrix_t inv, Z64* inv_denom, const square_matrix_t mat, Z64 denom)
{
  Z128 num[QF_RANK][QF_RANK], den[QF_RANK][QF_RANK], adj[QF_RANK][QF_RANK], det, g, l, t;
  int i, j;

  // fmpq_set_si takes the denominator as an unsigned word, so a negative one is left to it
  if (denom <= 0)
    return -1;
  for (i = 0; i < QF_RANK; i++)
    for (j = 0; j < QF_RANK; j++)
      if ((mat[i][j] >= (1 << 23)) || (mat[i][j] <= -(1 << 23)))
	return -1;

  // adj[i][j] is the cofactor of the entry (j, i); det is below 120 2^115
  for (i = 0; i < QF_RANK; i++)
    for (j = 0; j < QF_RANK; j++) {
      adj[i][j] = square_matrix_minor_4(mat, j, i);
      if ((i + j) % 2 == 1)
	adj[i][j] = -adj[i][j];
    }
  det = 0;
  for (j = 0; j < QF_RANK; j++)
    det += (Z128)mat[0][j] * adj[j][0];
  if (det == 0)
    return -1;

  // the entry (i, j) of the inverse is denom adj[i][j] / det, in lowest terms with a positive
  // denominator
  l = 1;
  for (i = 0; i < QF_RANK; i++)
    for (j = 0; j < QF_RANK; j++) {
      if (adj[i][j] == 0) {
	num[i][j] = 0;
	den[i][j] = 1;
	continue;
      }
      g = z128_gcd(adj[i][j], det);
      num[i][j] = adj[i][j] / g;
      den[i][j] = det / g;
      g = z128_gcd(denom, den[i][j]);
      den[i][j] /= g;
      t = denom / g;
      // num[i][j] is below 24 2^92 and t below 2^63
      if ((z128_abs(num[i][j]) >= ((Z128)1 << 63)) && (z128_abs(t) > 1))
	return -1;
      if (z128_abs(t) >= ((Z128)1 << 63))
	return -1;
      num[i][j] *= t;
      if (den[i][j] < 0) {
	num[i][j] = -num[i][j];
	den[i][j] = -den[i][j];
      }
      // the lcm, which is decided to not fit once it is 2^63 or more
      g = z128_gcd(l, den[i][j]);
      if (den[i][j] / g >= (((Z128)1 << 64) / l))
	return 0;
      l = l / g * den[i][j];
      if (l >= ((Z128)1 << 63))
	return 0;
    }

  // the entries are num[i][j] l / den[i][j], with l / den[i][j] below 2^63; inv is set only when
  // they all fit, as with fmpq
  for (i = 0; i < QF_RANK; i++)
    for (j = 0; j < QF_RANK; j++) {
      t = l / den[i][j];
      if (z128_abs(num[i][j]) > ((Z128)1 << 63))
	return 0;
      t *= num[i][j];
      if ((t > (Z128)INT64_MAX) || (t < (Z128)INT64_MIN))
	return 0;
      num[i][j] = t;
    }
  for (i = 0; i < QF_RANK; i++)
    for (j = 0; j < QF_RANK; j++)
      inv[i][j] = (Z64)num[i][j];
  *inv_denom = (Z64)l;
  return 1;
}

static bool square_matrix_inv_fits_fmpq(square_matrix_t inv, Z64* inv_denom, const square_matrix_t mat, Z64 denom);

bool square_matrix_inv_fits(square_matrix_t inv, Z64* inv_denom, const square_matrix_t mat, Z64 denom)
{
  int fits;

  fits = square_matrix_inv_fits_128(inv, inv_denom, mat, denom);
#if defined(DEBUG) && !defined(NDEBUG)
  if (fits >= 0) {
    square_matrix_t inv2;
    Z64 inv_denom2;
    bool fits2;
    fits2 = square_matrix_inv_fits_fmpq(inv2, &inv_denom2, mat, denom);
    assert((fits == 1) == fits2);
    assert(!fits2 || (square_matrix_is_equal(inv, inv2) && (*inv_denom == inv_denom2)));
  }
#endif // DEBUG && !NDEBUG
  if (fits >= 0)
    return (fits == 1);
  return square_matrix_inv_fits_fmpq(inv, inv_denom, mat, denom);
}

static bool square_matrix_inv_fits_fmpq(square_matrix_t inv, Z64* inv_denom, const square_matrix_t mat, Z64 denom)
{
  fmpq_mat_t s, s_inv;
  int i, j;
  bool fits;
  fmpz_t inv_denom_Z;
  fmpz_mat_t s_inv_int;

  fmpq_mat_init(s, QF_RANK, QF_RANK);
  fmpq_mat_init(s_inv, QF_RANK, QF_RANK);
  fmpz_mat_init(s_inv_int, QF_RANK, QF_RANK);
  fmpz_init(inv_denom_Z);
  
  for (i = 0 ; i < QF_RANK; i++)
    for (j = 0; j < QF_RANK; j++) {
      fmpq_init(fmpq_mat_entry(s,i,j));
      fmpq_set_si(fmpq_mat_entry(s,i,j),mat[i][j], denom);
    }
  fmpq_mat_inv(s_inv, s);
  fmpq_mat_get_fmpz_mat_matwise(s_inv_int, inv_denom_Z, s_inv);

  // The numerators and the denominator used to be truncated when they did not
  // fit, the denominator to an int.
  fits = fmpz_fits_si(inv_denom_Z);
  for (i = 0 ; fits && (i < QF_RANK); i++)
    for (j = 0; fits && (j < QF_RANK); j++)
      fits = fmpz_fits_si(fmpz_mat_entry(s_inv_int,i,j));
  if (fits) {
    for (i = 0 ; i < QF_RANK; i++)
      for (j = 0; j < QF_RANK; j++)
	inv[i][j] = fmpz_get_si(fmpz_mat_entry(s_inv_int,i,j));
    *inv_denom = fmpz_get_si(inv_denom_Z);
  }
  
  fmpz_clear(inv_denom_Z);
  fmpz_mat_clear(s_inv_int);
  fmpq_mat_clear(s_inv);
  fmpq_mat_clear(s);

  return fits;
}

Z64 square_matrix_inv(square_matrix_t inv, const square_matrix_t mat, Z64 denom)
{
  Z64 inv_denom;

  if (!square_matrix_inv_fits(inv, &inv_denom, mat, denom)) {
    fprintf(stderr, "Error: the inverse of an isometry does not fit in 64 bits\n");
    exit(EXIT_FAILURE);
  }

  return inv_denom;
}

// old code - overflows when entries are too large
/* int square_matrix_inv(square_matrix_t inv, const square_matrix_t mat, int denom) */
/* { */
/*   // !! TODO - at the moment we just use matrix_TYP*, which can cause overflow, see if we can do better */
/*   matrix_TYP *s, *s_inv; */
/*   int inv_denom, i, j; */

/*   s = init_mat(QF_RANK,QF_RANK,""); */
/*   for (i = 0 ; i < QF_RANK; i++) */
/*     for (j = 0; j < QF_RANK; j++) */
/*       s->array.SZ[i][j] = mat[i][j]; */
/*   s->kgv = denom; */

/*   s_inv = mat_inv(s); */
/*   for (i = 0 ; i < QF_RANK; i++) */
/*     for (j = 0; j < QF_RANK; j++) */
/*       inv[i][j] = s_inv->array.SZ[i][j]; */

/*   inv_denom = s_inv->kgv; */
  
/*   free_mat(s); */
/*   free_mat(s_inv); */

/*   return inv_denom; */
/* } */

void square_matrix_div_scalar(square_matrix_t quo, const square_matrix_t mat, Z64 denom)
{
  int i,j;
  
  for (i = 0; i < QF_RANK; i++)
    for (j = 0; j < QF_RANK; j++) {
      assert(quo[i][j] % denom == 0);
      quo[i][j] = mat[i][j] / denom;
    }

  return;
}

void square_matrix_mul_scalar(square_matrix_t prod, const square_matrix_t mat, Z64 scalar)
{
  int i,j;
  
  for (i = 0; i < QF_RANK; i++)
    for (j = 0; j < QF_RANK; j++) {
      prod[i][j] = mat[i][j] * scalar;
    }

  return;
}

void vector_lin_comb(vector_t res, const vector_t v, const vector_t w, Z64 a_v, Z64 a_w)
{
  int i;

  for (i = 0; i < QF_RANK; i++)
    res[i] = a_v * v[i] + a_w * w[i];

  return;
}

void vector_mod_p(vector_t v, Z64 p)
{
  int i;
  for (i = 0; i < QF_RANK; i++) {
    v[i] %= p;
    if (v[i] < 0)
      v[i] += p;
  }

  return;
}

// assumes all coordinates of v are between 0 and p-1
void normalize_mod_p(vector_t v, Z64 p)
{
  int pivot, i;
  Z64 x,y;

  for (pivot = 0; (pivot < QF_RANK) && (v[pivot] == 0); ) pivot++;

  assert(pivot != QF_RANK);

  gcdext(v[pivot], p, &x, &y);

  assert((x*v[pivot]-1)%p == 0);

  for (i = 0; i < QF_RANK; i++) {
    v[i] = (x * v[i]) % p;
    if (v[i] < 0)
      v[i] += p;
  }
  
  return;
}
  

Z64 scalar_product(const vector_t v1, const vector_t v2)
{
  int i;
  Z64 prod = 0;

  for (i = 0; i < QF_RANK; i++)
    prod += v1[i]*v2[i];

  return prod;
}

void square_matrix_resymmetrize(square_matrix_t Q)
{
  int row, col;
  
  for (row = 0; row < QF_RANK-1; row++)
    for (col = row+1; col < QF_RANK; col++)
      Q[col][row] = Q[row][col];

  return;
}

void square_matrix_swap_elts(square_matrix_t Q, int row1, int col1, int row2, int col2)
{
  assert((row1 != row2) || (col1 != col2));

  Q[row1][col1] ^= Q[row2][col2];
  Q[row2][col2] ^= Q[row1][col1];
  Q[row1][col1] ^= Q[row2][col2];
  
  return;
}

void square_matrix_print(const square_matrix_t mat)
{
  int i,j;

  printf("[");
  for (i = 0; i < QF_RANK; i++) {
    printf("[");
    for (j = 0; j < QF_RANK; j++) {
      printf("%" PRId64 " ", mat[i][j]);
      if (j != QF_RANK - 1)
	printf(",");
    }
    printf("]");
    if (i != QF_RANK-1)
      printf(",");
  }
  printf("]");

  return;
}

void square_matrix_print_pretty(const square_matrix_t mat)
{
  int i,j;

  for (i = 0; i < QF_RANK; i++) {
    for (j = 0; j < QF_RANK; j++)
      printf("%4" PRId64 " ", mat[i][j]);
    printf("\n");
  }

  return;
}


void vector_print(const vector_t vec)
{
  int i;
  for (i = 0; i < QF_RANK; i++)
    printf("%4" PRId64 " ", vec[i]);
  printf("\n");

  return;
}
