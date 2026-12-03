#include <assert.h>
#include <inttypes.h>
#include <limits.h>
#include <math.h>
#include <stdlib.h>

#include <flint/nmod_mat.h>
#include <flint/nmod_poly.h>
#include <flint/fmpz_poly.h>
#include <flint/ulong_extras.h>

#include "flint_compat.h"

#include <flint/fmpz_lll.h>
#include <flint/fmpz_mat.h>
#include <flint/fmpz_poly_factor.h>

#include "carat/autgrp.h"
#include "carat/reduction.h"
#include "carat/symm.h"

#include "fmpq_poly.h"
#include "matrix_tools.h"
#include "nf_mat.h"
#include "typedefs.h"

/* Right now working with matrices as in CARAT package
 * using matrix_TYP.
 * May consider using instead fixed size matrices
 * (without heap allocation, always using a constant size) 
 * may also consider other implementations such as flint or eigen
*/

/* function to initialize a symmetric matrix */
matrix_TYP* init_sym_matrix_A(const int* coeff_vec)
{
  int row, col, idx;
  matrix_TYP* Q_mat;
  int** Q;
  
  Q_mat = init_mat(QF_RANK,QF_RANK,"");
  Q = Q_mat->array.SZ;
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

  return Q_mat;
}

matrix_TYP* init_sym_matrix_GG(const int* coeff_vec)
{
  int row, col, idx;
  matrix_TYP* Q_mat;
  int** Q;
  
  Q_mat = init_mat(QF_RANK,QF_RANK,"");
  Q = Q_mat->array.SZ;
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

  for (row = 0; row < QF_RANK; row++)
    Q[row][row] *= 2;

#ifdef DEBUG
  print_mat(Q_mat);
#endif // DEBUG
  
  return Q_mat;
  
}

matrix_TYP* init_sym_matrix(const int* coeff_vec, const char* alg)
{
  if (strcmp(alg,"A") == 0)
    return init_sym_matrix_A(coeff_vec);
  if (strcmp(alg,"GG") == 0)
    return init_sym_matrix_GG(coeff_vec);

  assert(false);
  return NULL;
}

/* function to print matrices nicely
 */

int num_digits(int a, int base)
{
  int num, b;

  num = 0;
  b = a;
  while (b) {
    b /= base;
    num++;
  }
  if (num == 0)
    num++;

  // the minus sign
  if (a < 0)
    num++;
  
  return num;
}

void print_mat(const matrix_TYP* Q)
{
  int row, col, width;
  int* widths;

  widths = (int *)malloc(Q->cols * sizeof(int));

  // checking width
  for (col = 0; col < Q->cols; col++) {
    widths[col] = 0;
    for (row = 0; row < Q->rows; row++) {
      width = num_digits(Q->array.SZ[row][col], 10);
      if (widths[col] < width)
	widths[col] = width;
    }
  }
  
  for (row = 0; row < Q->rows; row++) {
    for (col = 0; col < Q->cols; col++) {
      printf("%*d", widths[col] + 1, Q->array.SZ[row][col]);
    }
    printf("\n");
  }
  
  free(widths);
  return;
}

void print_mat_dense(const matrix_TYP* Q)
{
  int row, col;

  printf("[");
  for (row = 0; row < Q->rows; row++) {
    printf("[");
    for (col = 0; col < Q->cols; col++) {
      printf("%d", Q->array.SZ[row][col]);
      if (col != Q->cols - 1)
	printf(",");
      else
	printf("]");
    }
    if (row != Q->rows - 1)
      printf(",");
  }
  printf("]");

  return;
}


/* swapping, assumes they do not point to the same thing!!! */

int swap(int** Q, int row1, int col1, int row2, int col2)
{
  if ((row1 == row2) && (col1 == col2)) {
    printf("trying to swap an element with itself.\n");
    return -1;
  }
  Q[row1][col1] ^= Q[row2][col2];
  Q[row2][col2] ^= Q[row1][col1];
  Q[row1][col1] ^= Q[row2][col2];
  return 0;
}

/* resymmetrizing a matrix after working with upper triangular part */

void resymmetrize(Z64 **Q)
{
  int row, col;
  
  for (row = 0; row < QF_RANK-1; row++)
    for (col = row+1; col < QF_RANK; col++)
      Q[col][row] = Q[row][col];

  return;
}

bravais_TYP* automorphism_group(matrix_TYP* Q)
{
  bravais_TYP* grp;
  int i, Qmax;
  matrix_TYP* SV;
  int options[6] = {0};
  
  Qmax = Q->array.SZ[0][0];
  for(i=1;i < Q->cols;i++) {
    if(Q->array.SZ[i][i] > Qmax)
      Qmax = Q->array.SZ[i][i];
  }
  assert(definite_test(Q));
  SV = short_vectors(Q, Qmax, 0, 0, 0, &i);

  grp = autgrp(&Q, 1, SV, NULL, 0, options);

  free_mat(SV);
  
  return grp;
}

/* matrix_TYP* is_isometric(matrix_TYP* Q1, matrix_TYP* Q2) */
/* { */
/*   int i, Qmax; */
/*   matrix_TYP *SV1, *SV2, *isom; */
/*   int options[6] = {0}; */
  
/*   Qmax = Q1->array.SZ[0][0]; */
/*   for(i=1;i < Q1->cols;i++) { */
/*     if(Q1->array.SZ[i][i] > Qmax) */
/*       Qmax = Q1->array.SZ[i][i]; */
/*   } */
/*   SV1 = short_vectors(Q1, Qmax, 0, 0, 0, &i); */
/*   SV2 = short_vectors(Q2, Qmax, 0, 0, 0, &i); */

/*   isom = isometry(&Q1, &Q2, 1, SV1, SV2, NULL, 0, options); */
  
/*   free_mat(SV1); */
/*   free_mat(SV2); */

/*   return isom; */
/* } */

matrix_TYP* minkowski_reduce(matrix_TYP* Q)
{
  matrix_TYP *T1, *T2, *red1, *red2;

  /* printf("Trying to minkowski reduce: \n"); */
  /* print_mat(Q); */
  
  T1 = init_mat(QF_RANK, QF_RANK, "");
  red1 = pair_red(Q, T1);
  
#ifdef DEBUG_LEVEL_FULL
  printf("After pair reduce, got: \n");
  print_mat(red1);
#endif // DEBUG_LEVEL_FULL
  
  T2 = init_mat(QF_RANK, QF_RANK, "1");
  red2 = mink_red(red1, T2);

#ifdef DEBuG_LEVEL_FULL
  printf("After Minkowski reduce, got: \n");
  print_mat(red1);
#endif // DEBUG_LEVEL_FULL
  
  free_mat(T1);
  free_mat(T2);
  free_mat(red1);

  return red2;
}

// The arithmetic is modulo 2^64, as greedy may overflow (its callers check its result).
void adjugate(square_matrix_t b_out, const square_matrix_t a_in, int dim)
{
  // We will use this only for dim <= 4
  // and we write it down explicitly for each case
  // !! TODO - This is not the most effective way to do this
  W64 a[4][4], b[4][4] = {{0}};
  int i, j;

  if ((dim < 1) || (dim > 4)) {
    printf("Error! Trying to find adjugate of matrix of size %d!\n", dim);
    return;
  }

  for (i = 0; i < dim; i++)
    for (j = 0; j < dim; j++)
      a[i][j] = (W64)a_in[i][j];
  
  switch(dim) {
  case 1:
    b[0][0] = 1;
    break;
  case 2:
    b[0][0] = a[1][1];
    b[1][1] = a[0][0];
    b[0][1] = -a[0][1];
    b[1][0] = -a[1][0];
    break;
  case 3:
    b[0][0] = a[1][1]*a[2][2] - a[1][2]*a[2][1];
    b[1][0] = - a[1][0]*a[2][2] + a[1][2]*a[2][0];
    b[2][0] = a[1][0]*a[2][1] - a[1][1]*a[2][0];
    b[0][1] = - a[0][1]*a[2][2] + a[2][1]*a[0][2];
    b[1][1] = a[0][0]*a[2][2] - a[0][2]*a[2][0];
    b[2][1] = - a[0][0]*a[2][1] + a[0][1]*a[2][0];
    b[0][2] = a[0][1]*a[1][2] - a[1][1]*a[0][2];
    b[1][2] = - a[0][0]*a[1][2] + a[1][0]*a[0][2];
    b[2][2] = a[1][1]*a[0][0] - a[1][0]*a[0][1];
    break;
  case 4:
    b[0][0] = a[1][1]*(a[2][2]*a[3][3]-a[2][3]*a[3][2]);
    b[0][0] -= a[1][2]*(a[2][1]*a[3][3]-a[2][3]*a[3][1]);
    b[0][0] += a[1][3]*(a[2][1]*a[3][2]-a[2][2]*a[3][1]);
    b[0][1] = -a[1][0]*(a[2][2]*a[3][3]-a[2][3]*a[3][2]);
    b[0][1] += a[1][2]*(a[2][0]*a[3][3]-a[2][3]*a[3][0]);
    b[0][1] -= a[1][3]*(a[2][0]*a[3][2]-a[2][2]*a[3][0]);
    b[0][2] = a[1][0]*(a[2][1]*a[3][3]-a[2][3]*a[3][1]);
    b[0][2] -= a[1][1]*(a[2][0]*a[3][3]-a[2][3]*a[3][0]);
    b[0][2] += a[1][3]*(a[2][0]*a[3][1]-a[2][1]*a[3][0]);
    b[0][3] = -a[1][0]*(a[2][1]*a[3][2]-a[2][2]*a[3][1]);
    b[0][3] += a[1][1]*(a[2][0]*a[3][2]-a[2][2]*a[3][0]);
    b[0][3] -= a[1][2]*(a[2][0]*a[3][1]-a[2][1]*a[3][0]);
    b[1][0] = -a[0][1]*(a[2][2]*a[3][3]-a[2][3]*a[3][2]);
    b[1][0] += a[2][1]*(a[0][2]*a[3][3]-a[3][2]*a[0][3]);
    b[1][0] -= a[3][1]*(a[0][2]*a[2][3]-a[2][2]*a[0][3]);
    b[1][1] = a[0][0]*(a[2][2]*a[3][3]-a[2][3]*a[3][2]);
    b[1][1] -= a[0][2]*(a[2][0]*a[3][3]-a[2][3]*a[3][0]);
    b[1][1] += a[0][3]*(a[2][0]*a[3][2]-a[2][2]*a[3][0]);
    b[1][2] = -a[0][0]*(a[2][1]*a[3][3]-a[2][3]*a[3][1]);
    b[1][2] += a[0][1]*(a[2][0]*a[3][3]-a[3][0]*a[2][3]);
    b[1][2] -= a[0][3]*(a[2][0]*a[3][1]-a[3][0]*a[2][1]);
    b[1][3] = a[0][0]*(a[2][1]*a[3][2]-a[3][1]*a[2][2]);
    b[1][3] -= a[0][1]*(a[2][0]*a[3][2]-a[3][0]*a[2][2]);
    b[1][3] += a[0][2]*(a[2][0]*a[3][1]-a[2][1]*a[3][0]);
    b[2][0] = a[0][1]*(a[1][2]*a[3][3]-a[3][2]*a[1][3]);
    b[2][0] -= a[1][1]*(a[0][2]*a[3][3]-a[3][2]*a[0][3]);
    b[2][0] += a[3][1]*(a[0][2]*a[1][3]-a[1][2]*a[0][3]);
    b[2][1] = -a[0][0]*(a[1][2]*a[3][3]-a[3][2]*a[1][3]);
    b[2][1] += a[1][0]*(a[0][2]*a[3][3]-a[0][3]*a[3][2]);
    b[2][1] -= a[3][0]*(a[0][2]*a[1][3]-a[0][3]*a[1][2]);
    b[2][2] = a[0][0]*(a[1][1]*a[3][3]-a[1][3]*a[3][1]);
    b[2][2] -= a[0][1]*(a[1][0]*a[3][3]-a[1][3]*a[3][0]);
    b[2][2] += a[0][3]*(a[1][0]*a[3][1]-a[1][1]*a[3][0]);
    b[2][3] = -a[0][0]*(a[1][1]*a[3][2]-a[1][2]*a[3][1]);
    b[2][3] += a[0][1]*(a[1][0]*a[3][2]-a[3][0]*a[1][2]);
    b[2][3] -= a[0][2]*(a[1][0]*a[3][1]-a[3][0]*a[1][1]);
    b[3][0] = -a[0][1]*(a[1][2]*a[2][3]-a[2][2]*a[1][3]);
    b[3][0] += a[1][1]*(a[0][2]*a[2][3]-a[2][2]*a[0][3]);
    b[3][0] -= a[2][1]*(a[0][2]*a[1][3]-a[1][2]*a[0][3]);
    b[3][1] = a[0][0]*(a[1][2]*a[2][3]-a[1][3]*a[2][2]);
    b[3][1] -= a[1][0]*(a[0][2]*a[2][3]-a[0][3]*a[2][2]);
    b[3][1] += a[2][0]*(a[0][2]*a[1][3]-a[1][2]*a[0][3]);
    b[3][2] = -a[0][0]*(a[1][1]*a[2][3]-a[2][1]*a[1][3]);
    b[3][2] += a[1][0]*(a[0][1]*a[2][3]-a[0][3]*a[2][1]);
    b[3][2] -= a[2][0]*(a[0][1]*a[1][3]-a[0][3]*a[1][1]);
    b[3][3] = a[0][0]*(a[1][1]*a[2][2]-a[1][2]*a[2][1]);
    b[3][3] -= a[0][1]*(a[1][0]*a[2][2]-a[1][2]*a[2][0]);
    b[3][3] += a[0][2]*(a[1][0]*a[2][1]-a[1][1]*a[2][0]);
    break;
  }

  // all of b, with 0 beyond dim, which tells the compiler that what is read of b_out is set
  for (i = 0; i < 4; i++)
    for (j = 0; j < 4; j++)
      b_out[i][j] = (Z64)b[i][j];

  return;
}

void voronoi_bounds(vector_t bounds, int dim)
{
  int i;
  
  for (i = 0; i < dim; i++)
    bounds[i] = 1;
  
  return; 
}

// !! TODO - this is leaky. Should fix that, but make sure timing is not severly comrpomised
matrix_TYP* transform(matrix_TYP* g, matrix_TYP* Q)
{
  return mat_mul(tr_pose(g), mat_mul(Q, g));
}

matrix_TYP* transform_eq(matrix_TYP* g, matrix_TYP* Q)
{
  int i,j;
  
  Q = mat_muleq(Q,g);
  for (i = 0; i < QF_RANK-1; i++)
    for (j = i+1; j < QF_RANK; j++) {
      swap(Q->array.SZ, i, j, j, i);
    }
  return mat_muleq(Q, g);
  //  return mat_mul(tr_pose(g), mat_muleq(Q, g));
}

Z64 vec_len(const vector_t x, const square_matrix_t q, int dim)
{
  Z64 xqx;
  int i,j;
  
  xqx = 0;
  
  for (i = 0; i < dim; i++)
    for (j = i+1; j < dim; j++)
      xqx += q[i][j] * x[i] * x[j];
  
  xqx *= 2;

  for (i = 0; i < dim; i++)
    xqx += q[i][i] * x[i] * x[i];
  
  return xqx;
}

// The candidates x of find_x_closest with the coordinates of index at least k still to be chosen, the
// earlier ones in x and partial = Q(x) restricted to the chosen coordinates and the last one, which is
// -1. The candidates are visited in the order of the mixed radix number with the coordinate 0 the most
// significant, and the first one of smallest norm is kept. The arithmetic is modulo 2^64.
static void find_x_closest_from(vector_t x_closest, Z64* min_dist, vector_t x, int k, Z64 partial,
				const vector_t x_min, const vector_t x_max, int dim, const square_matrix_t q)
{
  W64 lin, t, c, num;
  int i;

  // dim is at most QF_RANK; the second bound tells the compiler so
  if ((k >= dim-1) || (k >= QF_RANK-1)) {
    if (partial < *min_dist) {
      *min_dist = partial;
      for (i = 0; i < dim-1; i++)
	x_closest[i] = x[i];
    }
    return;
  }

  // Q(x) gains q[k][k] t^2 + 2 t lin when the coordinate k is t
  lin = -(W64)q[k][dim-1];
  for (i = 0; i < k; i++)
    lin += (W64)q[i][k] * (W64)x[i];
  // x_min[k] <= x_max[k], at most 2 apart (find_x_closest)
  num = (W64)x_max[k] - (W64)x_min[k];
  for (c = 0; c <= num; c++) {
    t = (W64)x_min[k] + c;
    x[k] = (Z64)t;
    find_x_closest_from(x_closest, min_dist, x, k+1, (Z64)((W64)partial + t * ((W64)q[k][k] * t + 2 * lin)),
			x_min, x_max, dim, q);
  }

  return;
}

/* Sets x_closest to the vector of the candidates within voronoi[i] of y_int[i] / det, det > 0, in each
   coordinate i < dim-1, at which Q is the smallest. The arithmetic is modulo 2^64. When it overflows,
   the bounds of a coordinate may be more than 2 voronoi[i] apart, or in the wrong order: then this
   returns false and sets x_closest to 0. */
bool find_x_closest(vector_t x_closest, const vector_t y_int, const vector_t voronoi, Z64 det, int dim,
		    const square_matrix_t q)
{
  vector_t x, x_min, x_max;
  int i;
  Z64 min_dist;
  W64 tmp;

  for (i = 0; i < dim-1; i++)
    x_closest[i] = 0;

  for ( i = 0; i < dim-1; i++) {
    tmp = (W64)y_int[i] - (W64)det*(W64)voronoi[i];
    x_min[i] = (((Z64)tmp >= 0) ? (Z64)(tmp+(W64)det-1) : (Z64)tmp)/det;
  }
  for ( i = 0; i < dim-1; i++) {
    tmp = (W64)y_int[i] + (W64)det*(W64)voronoi[i];
    x_max[i] = (((Z64)tmp >= 0) ? (Z64)tmp : (Z64)(tmp-(W64)det+1))/det;
  }
  for (i = 0; i < dim-1; i++)
    if ((W64)x_max[i] - (W64)x_min[i] > 2*(W64)voronoi[i])
      return false;

  // This should be infinity
  min_dist = INT64_MAX;
  find_x_closest_from(x_closest, &min_dist, x, 0, q[dim-1][dim-1], x_min, x_max, dim, q);

#ifdef DEBUG_LEVEL_FULL
  printf("x_closest = \n");
  for (i = 0; i < dim-1; i++)
    printf("%4" PRId64 " ", x_closest[i]);
  printf("\n");
#endif // DEBUG_LEVEL_FULL

  return true;
}

// The arithmetic of this and of update_gram_closest is modulo 2^64, as greedy may overflow.
void update_isom_closest(isometry_t iso, const vector_t x_closest, int dim)
{
  W64 iso_x[QF_RANK];
  int i,j;
  
  // here xq is actually iso*x

  for (i = 0; i < QF_RANK; i++) {
    iso_x[i] = 0;
    for (j = 0; j < QF_RANK; j++) {
      iso_x[i] += (W64)x_closest[j]*(W64)iso->s[i][j];
    }
  }
  
  for (i = 0; i < QF_RANK; i++) {
    iso->s[i][dim-1] = (Z64)((W64)iso->s[i][dim-1] - iso_x[i]);
  }

  for (i = 0; i < dim - 1; i++) {
   for (j = 0; j < QF_RANK; j++) {
      iso->s_inv[i][j] = (Z64)((W64)iso->s_inv[i][j] + (W64)x_closest[i]*(W64)iso->s_inv[dim-1][j]);
    }
  }

  return;
}

void update_gram_closest(square_matrix_t q, const vector_t x_closest, int dim)
{
  vector_t xq;
  int i;
  
  square_matrix_mul_vec_left(xq, x_closest, q);
  
  for (i = 0; i < QF_RANK; i++) {
    q[i][dim-1] = (Z64)((W64)q[i][dim-1] - (W64)xq[i]);
  }

  for (i = 0; i < QF_RANK; i++) {
    q[dim-1][i] = (Z64)((W64)q[dim-1][i] - (W64)xq[i]);
  }

  for (i = 0; i < QF_RANK; i++)
    q[dim-1][dim-1] = (Z64)((W64)q[dim-1][dim-1] + (W64)x_closest[i] * (W64)xq[i]);
  
  return;
}

/* Replaces the vector dim-1 of the basis by its difference with a closest vector of the lattice of the
   first dim-1, and updates q and iso. The arithmetic is modulo 2^64, as greedy may overflow, and its
   callers check its result. Returns false, and leaves q and iso as they are, when it finds that it
   has overflowed: the determinant of the first dim-1 vectors is not positive, or the candidates of
   find_x_closest are not those of a closest vector. */
// right now using integer arithmetic. Should probably run faster with floating point arithmetic
bool closest_lattice_vector(square_matrix_t q, isometry_t iso, int dim)
{
  square_matrix_t H_int;

#ifdef DEBUG_LEVEL_FULL
  isometry_t g,min_g;
#endif // DEBUG_LEVEL_FULL
  
  vector_t x_closest;

// Attempting to prevent compiler errors when gcc thinks voronoi is maybe
// uninitialized (TODO - figure out why?)
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wmaybe-uninitialized"
#endif
  vector_t voronoi;
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC diagnostic pop
#endif
  int i,j;

  // Attempting to prevent compiler errors when gcc thinks y_int is maybe
  // uninitialized (TODO - figure out why?)
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wmaybe-uninitialized"
#endif

  vector_t y_int;
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC diagnostic pop
#endif
  vector_t v_int;
  W64 sum;
  Z64 det;

#ifdef DEBUG_LEVEL_FULL
  printf("finding closest_lattice_vector with gram:\n");
  square_matrix_print(q);
  isometry_init(g);
  isometry_init(min_g);
#endif // DEBUG_LEVEL_FULL
  
  adjugate(H_int, q, dim-1);
  
  for (i = 0; i < dim-1; i++) {
    v_int[i] = q[i][dim-1];
  }

#ifdef DEBUG_LEVEL_FULL
  printf("H_int = \n");
  square_matrix_print(H_int);

  printf("v_int = \n");
  for (i = 0; i < dim-1; i++)
    printf("%" PRId64 " ", v_int[i]);
  printf("\n");
#endif // DEBUG_LEVEL_FULL
    
  for (i = 0; i < dim-1; i++)
    y_int[i] = 0;
  y_int[dim-1] = 0;

  for (i = 0; i < dim-1; i++) {
    sum = 0;
    for (j = 0; j < dim-1; j++)
      sum += (W64)H_int[i][j] * (W64)v_int[j];
    y_int[i] = (Z64)sum;
  }

#ifdef DEBUG_LEVEL_FULL
  printf("y_int = \n");
  for (i = 0; i < dim-1; i++)
    printf("%" PRId64 " ", y_int[i]);
  printf("\n");
#endif // DEBUG_LEVEL_FULL
  
  voronoi_bounds(voronoi, dim-1);
  voronoi[dim-1] = 0;
  
  sum = 0;
  for (i = 0; i < dim - 1; i++)
    sum += (W64)H_int[0][i] * (W64)q[i][0];
  det = (Z64)sum;
  // the first dim-1 vectors span a positive definite lattice, so det > 0 unless the arithmetic has
  // overflowed (and -INT64_MIN is not a Z64)
  if (det < 0)
    det = (Z64)(-sum);
  if (det <= 0)
    return false;

  if (!find_x_closest(x_closest, y_int, voronoi, det, dim, q))
    return false;
  
  for (i = dim-1; i < QF_RANK; i++)
    x_closest[i] = 0;

  update_isom_closest(iso, x_closest, dim);

  update_gram_closest(q, x_closest, dim);
  
  return true;
}

void _swap(int* pos, int i, int j)
{
  pos[i] ^= pos[j];
  pos[j] ^= pos[i];
  pos[i] ^= pos[j];

  return;
}

static inline void swap_z64(Z64* values, int i, int j)
{
  Z64 tmp;

  tmp = values[i];
  values[i] = values[j];
  values[j] = tmp;

  return;
}

// Sorts pos by values, which are the diagonal entries of a gram matrix, so may be 2^31 or more.
void sort(Z64* values, int* pos, int n)
{
  int cmp, i, j, k;
  int sorting_network_5_idx1[9] = {1,3,1,2,1,3,2,4,3};
  int sorting_network_5_idx2[9] = {2,4,3,5,2,4,3,5,4};
  
  switch(n) {
  case 2:
    if (values[0] > values[1]) {
      _swap(pos, 0, 1);
    }
    break;
    
  case 3:
    cmp = values[0] > values[1];
    cmp |= (values[0] > values[2]) << 1;
    cmp |= (values[1] > values[2]) << 2;
    switch(cmp) {
    case 0:
      // 0 <= 1 <= 2
      break;
    case 1:
      // 1 < 0 <=2
      _swap(pos, 0, 1);
      break;
    case 2:
      // 0 <= 1 <= 2, 0 > 2 can't really happen
      printf("Error! Shouldn't happen!\n");
      break;
    case 3:
      // 1 <= 2 < 0
      _swap(pos, 0, 1);
      _swap(pos, 1, 2);
      break;
    case 4:
      // 0 <= 2 < 1
      _swap(pos, 1, 2);
      break;
    case 5:
      // 0 > 1 > 2, 0 <=2
      printf("Error! Shouldn't happen!\n");
      break;
    case 6:
      // 2 < 0 <= 1
      _swap(pos, 0, 1);
      _swap(pos, 0, 2);
      break;
    case 7:
      // 0 > 1 > 2
      _swap(pos, 0, 2);
      break;
    }
    break;
    
  case 4:
    // This might be improved - currently 5 comparisons and 10 swaps.
    // It is the minimal number of comparisons, but we might be able to save on swaps.
    if (values[0] > values[1]) {
      _swap(pos, 0, 1);
      swap_z64(values, 0, 1);
    }
    if (values[2] > values[3]) {
      _swap(pos, 2, 3);
      swap_z64(values, 2, 3);
    }
    if (values[0] > values[2]) {
      _swap(pos, 0, 2);
      swap_z64(values, 0, 2);
    }
    if (values[1] > values[3]) {
      _swap(pos, 1, 3);
      swap_z64(values, 1, 3);
    }
    if (values[1] > values[2]) {
      _swap(pos, 1, 2);
      swap_z64(values, 1, 2);
    }
    break;

  case 5:
    // This might be improved - currently 9 comparisons and 18 swaps.
    // It is the minimal number of comparisons, but we might be able to save on swaps.
    for (i = 0; i < 9; i++) {
      j = sorting_network_5_idx1[i]-1;
      k = sorting_network_5_idx2[i]-1;
      if (values[j] > values[k]) {
	_swap(pos, j, k);
	swap_z64(values, j, k);
      }
    }
    break;
  }
  
  return;
}

void updatePerm(isometry_t isom, int* perm)
{
  square_matrix_t temp;
  int i,j;
  
  for ( i = 0; i < QF_RANK; i++)
    for ( j = 0; j < QF_RANK; j++)
      temp[i][j] = isom->s[i][j];
  
  for ( i = 0; i < QF_RANK; i++)
    for ( j = 0; j < QF_RANK; j++)
      isom->s[perm[i]][j] = temp[i][j];

  for ( i = 0; i < QF_RANK; i++)
    for ( j = 0; j < QF_RANK; j++)
      temp[i][j] = isom->s_inv[i][j];

  for ( i = 0; i < QF_RANK; i++)
    for ( j = 0; j < QF_RANK; j++)
      isom->s_inv[i][j] = temp[perm[i]][j];

#ifdef DEBUG_LEVEL_FULL
  square_matrix_mul(temp, isom->s, isom->s_inv);
  assert(square_matrix_is_one(temp));
#endif // DEBUG_LEVEL_FULL
  
  return;
}

void update_isom_perm(isometry_t s, const int* perm, int dim)
{
  square_matrix_t s_tmp;
  int i,j;

  for (i = 0; i < QF_RANK; i++)
    for (j = 0; j < dim; j++)
      s_tmp[i][j] = s->s[i][perm[j]];

  for (i = 0; i < QF_RANK; i++)
    for (j = 0; j < dim; j++)
      s->s[i][j] = s_tmp[i][j];

  for (i = 0; i < dim; i++)
    for (j = 0; j < QF_RANK; j++)
      s_tmp[i][j] = s->s_inv[perm[i]][j];

  for (i = 0; i < dim; i++)
    for (j = 0; j < QF_RANK; j++)
      s->s_inv[i][j] = s_tmp[i][j];

  return;
}

void update_gram_perm(square_matrix_t gram, const int* perm, int dim)
{
  square_matrix_t gram_tmp;
  int i,j;

  for (i = 0; i < dim; i++)
    for (j = i; j < QF_RANK; j++)
      gram_tmp[i][j] = gram[perm[i]][perm[j]];

  for (i = 0; i < dim; i++)
    for (j = i; j < QF_RANK; j++)
      gram[i][j] = gram_tmp[i][j];

  for (i = 0; i < QF_RANK; i++)
    for (j = 0; j < i; j++)
      gram[i][j] = gram[j][i];
  
  return;
}

// to avoid recursive template instantiation,
// we supply a parameter defining the level of recursion
// and use only this part of the matrices
// All containers will have size n, but we will only use dim entries
// The number of passes of the loop of greedy, over all the levels of its recursion, which are left
// before greedy stops; negative for no bound. greedy_checked sets it. In a basis far from reduced,
// greedy can need a number of passes of the order of the entries; on reduced lattices and their
// neighbors it needs at most about 60.
static long greedy_passes_left = -1;
#define GREEDY_MAX_PASSES 100000

bool greedy(square_matrix_t gram, isometry_t s, int dim)
{
  Z64 perm_norm[QF_RANK];
  int perm[QF_RANK];
  int i;

#ifdef DEBUG_LEVEL_FULL
  isometry_t tmp;
  square_matrix_t gram_copy;
  isometry_t s_copy, iso;
  square_matrix_t gram_trans;
  isometry_t s0, s0_inv, s0_inv_s;
  square_matrix_t q0;

  isometry_init_set(s0, s);
  square_matrix_set(q0, gram);
#endif // DEBUG_LEVEL_FULL
    
  if (dim == 1) return true;

  do {
    // the bound of greedy_checked: stop, with gram and s consistent, as each pass changes both
    if (greedy_passes_left == 0)
      break;
    if (greedy_passes_left > 0)
      greedy_passes_left--;

#ifdef DEBUG_LEVEL_FULL
  isometry_inv(s0_inv, s0);
  isometry_mul(s0_inv_s, s0_inv, s);
  assert(isometry_is_isom(s0_inv_s, q0, gram));
#endif // DEBUG_LEVEL_FULL
    
    for (i = 0; i < dim; i++) {
      perm_norm[i] = gram[i][i];
      perm[i] = i;
    }
    sort(perm_norm, perm, dim);

    // this is to make sure we do not touch these rows
    for ( i = dim; i < QF_RANK; i++)
      perm[i] = i;

#ifdef DEBUG_LEVEL_FULL
    // temp isometry
    isometry_init(tmp);
    updatePerm(tmp, perm);
    // update isometry s = s*tmp;
    isometry_mul(iso, s, tmp);
    // isometry_init_set(s, iso);
#endif // DEBUG_LEVEL_FULL

    update_isom_perm(s, perm, dim);
 
#ifdef DEBUG_LEVEL_FULL
    // gcc 13 at -O3 takes s->s for a region of 40 bytes in the copy of greedy made for dim = QF_RANK
#if defined(__GNUC__) && !defined(__clang__) && (__GNUC__ >= 11)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wstringop-overflow"
#endif
    assert(square_matrix_is_equal(iso->s, s->s));
    assert(square_matrix_is_equal(iso->s_inv, s->s_inv));
#if defined(__GNUC__) && !defined(__clang__) && (__GNUC__ >= 11)
#pragma GCC diagnostic pop
#endif
#endif // DEBUG_LEVEL_FULL
    
    // update gram
#ifdef DEBUG_LEVEL_FULL
    isometry_transform_gram(gram_trans, tmp, gram);
#endif // DEBUG_LEVEL_FULL

    update_gram_perm(gram, perm, dim);
    /*
    for (i = 0; i < dim; i++)
      for (j = i; j < QF_RANK; j++)
	gram_tmp[i][j] = gram[perm[i]][perm[j]];

    for (i = 0; i < dim; i++)
      for (j = i; j < QF_RANK; j++)
	gram[i][j] = gram_tmp[i][j];

    for (i = 0; i < QF_RANK; i++)
      for (j = 0; j < i; j++)
	gram[i][j] = gram[j][i];
    */
    
#ifdef DEBUG_LEVEL_FULL
    assert(square_matrix_is_equal(gram_trans, gram));
    isometry_inv(s0_inv, s0);
    isometry_mul(s0_inv_s, s0_inv, s);
    assert(isometry_is_isom(s0_inv_s, q0, gram));
    square_matrix_set(gram_copy, gram);
    isometry_init_set(s_copy, s);
#endif // DEBUG_LEVEL_FULL
    
    if (!greedy(gram, s, dim-1))
      return false;

#ifdef DEBUG_LEVEL_FULL
    isometry_init(iso);
    greedy(gram_copy, iso, dim-1);
    //    s = s*iso;
    isometry_mul(tmp, s_copy, iso);
    //isometry_init_set(s, tmp);
#if defined(__GNUC__) && !defined(__clang__) && (__GNUC__ >= 11)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wstringop-overflow"
#endif
    assert(square_matrix_is_equal(s->s, tmp->s));
    assert(square_matrix_is_equal(s->s_inv, tmp->s_inv));
#if defined(__GNUC__) && !defined(__clang__) && (__GNUC__ >= 11)
#pragma GCC diagnostic pop
#endif

    isometry_inv(s0_inv, s0);
    isometry_mul(s0_inv_s, s0_inv, s);
    assert(isometry_is_isom(s0_inv_s, q0, gram));
#endif // DEBUG_LEVEL_FULL

    // !! TODO - one can use subgram to save computations
    // This transformation already happens inside greedy(dim-1)
    //     gram = iso.transform(gram);
    
    if (!closest_lattice_vector(gram, s, dim))
      return false;

#ifdef DEBUG_LEVEL_FULL
    isometry_inv(s0_inv, s0);
    isometry_mul(s0_inv_s, s0_inv, s);
    assert(isometry_is_isom(s0_inv_s, q0, gram));
#endif // DEBUG_LEVEL_FULL
    
  } while (gram[dim-1][dim-1] < gram[dim-2][dim-2]);
  
  return true;

}

// greedy is run on a matrix whose entries are below this. closest_lattice_vector adds up 24 products
// of four entries, which have to fit in 63 bits.
#define GREEDY_MAX_ENTRY (1 << 12)

// The largest diagonal entry of a square matrix.
static void fmpz_mat_max_diag(fmpz_t max, const fmpz_mat_t mat)
{
  slong i;

  fmpz_set(max, fmpz_mat_entry(mat, 0, 0));
  for (i = 1; i < fmpz_mat_nrows(mat); i++)
    if (fmpz_cmp(fmpz_mat_entry(mat, i, i), max) > 0)
      fmpz_set(max, fmpz_mat_entry(mat, i, i));

  return;
}

// Whether red is the gram matrix of the lattice of gram in the basis whose vectors are the columns
// of t: t is integral with determinant 1 or -1, and t^T * gram * t = red.
bool fmpz_mat_is_gram_in_basis(const fmpz_mat_t red, const fmpz_mat_t t, const fmpz_mat_t gram)
{
  fmpz_mat_t t_tr, prod;
  fmpz_t det;
  bool is_gram;

  fmpz_init(det);
  fmpz_mat_init(t_tr, QF_RANK, QF_RANK);
  fmpz_mat_init(prod, QF_RANK, QF_RANK);

  fmpz_mat_det(det, t);
  fmpz_mat_transpose(t_tr, t);
  fmpz_mat_mul(prod, t_tr, gram);
  fmpz_mat_mul(prod, prod, t);
  is_gram = fmpz_is_pm1(det) && fmpz_mat_equal(prod, red);

  fmpz_mat_clear(prod);
  fmpz_mat_clear(t_tr);
  fmpz_clear(det);

  return is_gram;
}

// Replaces red by a greedy reduction of it when its entries are small enough for greedy and the
// largest diagonal entry does not grow, and t, a basis in which the lattice has the gram matrix red,
// by the basis of the reduction. Returns whether they were replaced.
static bool fmpz_mat_greedy(fmpz_mat_t red, fmpz_mat_t t)
{
  square_matrix_t red_sq;
  isometry_t s;
  fmpz_mat_t greedy_red, s_mat;
  fmpz_t red_max, greedy_max;
  slong i, j;
  bool is_done, is_replaced;

  for (i = 0; i < QF_RANK; i++)
    for (j = 0; j < QF_RANK; j++)
      if ((fmpz_cmp_si(fmpz_mat_entry(red, i, j), GREEDY_MAX_ENTRY) >= 0) ||
	  (fmpz_cmp_si(fmpz_mat_entry(red, i, j), -GREEDY_MAX_ENTRY) <= 0))
	return false;

  fmpz_init(red_max);
  fmpz_init(greedy_max);
  square_matrix_init(red_sq);
  square_matrix_set_fmpz_mat(red_sq, red);
  isometry_init(s);

  is_done = greedy(red_sq, s, QF_RANK);

  fmpz_mat_init_set_square_matrix(greedy_red, red_sq);
  fmpz_mat_init_set_square_matrix(s_mat, s->s);
  fmpz_mat_max_diag(red_max, red);
  fmpz_mat_max_diag(greedy_max, greedy_red);

  // greedy checks its arithmetic only in part, so its result is checked here
  is_replaced = is_done && (s->denom == 1) && fmpz_mat_is_gram_in_basis(greedy_red, s_mat, red)
    && (fmpz_cmp(greedy_max, red_max) <= 0);

  if (is_replaced) {
    fmpz_mat_set(red, greedy_red);
    fmpz_mat_mul(t, t, s_mat);
  }

  fmpz_mat_clear(s_mat);
  fmpz_mat_clear(greedy_red);
  isometry_clear(s);
  square_matrix_clear(red_sq);
  fmpz_clear(greedy_max);
  fmpz_clear(red_max);

  return is_replaced;
}

/* Whether the basis of the positive definite gram matrix q is far from reduced: whether the
   product of its diagonal entries is more than ORTHO_DEFECT_MAX times its determinant. This
   orthogonality defect is at least 1, it is small for a reduced basis, and it bounds the ratio of
   the largest diagonal entry to the largest of the successive minima. CARAT lists the vectors up to
   the largest diagonal entry, so a large defect makes its searches slow and needs much memory. It
   is found in floating point, which is enough for this comparison, and is cheaper than a reduction. */
#define ORTHO_DEFECT_MAX 64.0
bool square_matrix_is_far_from_reduced(const square_matrix_t q)
{
  double a[QF_RANK][QF_RANK], det, prod, f, tmp;
  int i, j, k, piv;

  prod = 1;
  for (i = 0; i < QF_RANK; i++) {
    prod *= (double)q[i][i];
    for (j = 0; j < QF_RANK; j++)
      a[i][j] = (double)q[i][j];
  }

  det = 1;
  for (k = 0; k < QF_RANK; k++) {
    piv = k;
    for (i = k + 1; i < QF_RANK; i++)
      if (fabs(a[i][k]) > fabs(a[piv][k]))
	piv = i;
    if (a[piv][k] == 0)
      return true;
    if (piv != k)
      for (j = 0; j < QF_RANK; j++) {
	tmp = a[k][j]; a[k][j] = a[piv][j]; a[piv][j] = tmp;
      }
    det *= a[k][k];
    for (i = k + 1; i < QF_RANK; i++) {
      f = a[i][k] / a[k][k];
      for (j = k; j < QF_RANK; j++)
	a[i][j] -= f * a[k][j];
    }
  }

  return !(prod <= ORTHO_DEFECT_MAX * fabs(det));
}

/* Sets res to t1 * m * t2^(-1), for t1 and t2 of determinant 1 or -1, when its entries fit in 64
   bits. If s^T * r1 * s = r2 for r1 = t1^T * q1 * t1 and r2 = t2^T * q2 * t2, then res^T * q1 * res =
   q2 for res = t1 * s * t2^(-1): an isometry between reductions of two lattices gives one between the
   lattices. The entries of t1 and t2 can be large when those of res are not, so the product is found
   with big integers. Returns false, and leaves res as it is, when res does not fit. */
bool square_matrix_change_basis_fits(square_matrix_t res, const fmpz_mat_t t1, const square_matrix_t m,
				     const fmpz_mat_t t2)
{
  fmpz_mat_t M, P, t2_inv;
  fmpz_t den;
  slong i, j;
  bool fits;

  fmpz_mat_init_set_square_matrix(M, m);
  fmpz_mat_init(P, QF_RANK, QF_RANK);
  fmpz_mat_init(t2_inv, QF_RANK, QF_RANK);
  fmpz_init(den);

  // the inverse of t2 is t2_inv / den with den = 1 or -1, so it is t2_inv * den
  fits = fmpz_mat_inv(t2_inv, den, t2) && fmpz_is_pm1(den);
  if (fits) {
    fmpz_mat_scalar_mul_fmpz(t2_inv, t2_inv, den);
    fmpz_mat_mul(P, t1, M);
    fmpz_mat_mul(P, P, t2_inv);
    for (i = 0; fits && (i < QF_RANK); i++)
      for (j = 0; fits && (j < QF_RANK); j++)
	fits = fmpz_fits_si(fmpz_mat_entry(P, i, j));
  }
  if (fits)
    square_matrix_set_fmpz_mat(res, P);

  fmpz_mat_clear(M);
  fmpz_mat_clear(P);
  fmpz_mat_clear(t2_inv);
  fmpz_clear(den);

  return fits;
}

/* Whether greedy, which took the gram matrix gram0 and the isometry s0 to gram and s, kept s an
   isometry with the same denominators, now to gram, with s->s_inv its inverse, and s0^(-1) s
   unimodular (integral, with an integral inverse), so that gram is a gram matrix of the lattice. The matrix of s0^(-1) s
   is (S0inv S) / (d0inv d), so it takes gram0 to gram when (S0inv S)^T gram0 (S0inv S) =
   (d0inv d)^2 gram. Found with big integers, since greedy may have overflowed. */
static bool greedy_is_valid_fmpz(const square_matrix_t gram0, const isometry_t s0, const square_matrix_t gram,
				 const isometry_t s)
{
  fmpz_mat_t A, B, M, Mt, G0, G, P;
  fmpz_t c;
  slong i, j;
  bool valid;

  if ((s->denom != s0->denom) || (s->inv_denom != s0->inv_denom))
    return false;

  fmpz_mat_init_set_square_matrix(A, s0->s_inv);
  fmpz_mat_init_set_square_matrix(B, s->s);
  fmpz_mat_init_set_square_matrix(G0, gram0);
  fmpz_mat_init_set_square_matrix(G, gram);
  fmpz_mat_init(M, QF_RANK, QF_RANK);
  fmpz_mat_init(Mt, QF_RANK, QF_RANK);
  fmpz_mat_init(P, QF_RANK, QF_RANK);
  fmpz_init(c);

  fmpz_mat_mul(M, A, B);
  // s0^(-1) s = M / (d0inv d) is integral
  fmpz_set_si(c, s0->inv_denom);
  fmpz_mul_si(c, c, s->denom);
  valid = true;
  for (i = 0; valid && (i < QF_RANK); i++)
    for (j = 0; valid && (j < QF_RANK); j++)
      valid = fmpz_divisible(fmpz_mat_entry(M, i, j), c);
  fmpz_mat_transpose(Mt, M);
  fmpz_mat_mul(P, Mt, G0);
  fmpz_mat_mul(P, P, M);
  fmpz_set_si(c, s0->inv_denom);
  fmpz_mul_si(c, c, s->denom);
  fmpz_mul(c, c, c);
  fmpz_mat_scalar_mul_fmpz(G, G, c);
  valid = valid && fmpz_mat_equal(P, G);

  // so is its inverse s^(-1) s0 = (Sinv S0) / (dinv d0): the change of basis is unimodular
  if (valid) {
    fmpz_mat_t C, D0;
    fmpz_mat_init_set_square_matrix(C, s->s_inv);
    fmpz_mat_init_set_square_matrix(D0, s0->s);
    fmpz_mat_mul(P, C, D0);
    fmpz_set_si(c, s->inv_denom);
    fmpz_mul_si(c, c, s0->denom);
    for (i = 0; valid && (i < QF_RANK); i++)
      for (j = 0; valid && (j < QF_RANK); j++)
	valid = fmpz_divisible(fmpz_mat_entry(P, i, j), c);
    fmpz_mat_clear(C);
    fmpz_mat_clear(D0);
  }

  // s->s_inv is the inverse of s->s: S Sinv = d dinv I
  if (valid) {
    fmpz_mat_clear(A);
    fmpz_mat_init_set_square_matrix(A, s->s_inv);
    fmpz_mat_mul(M, B, A);
    fmpz_mat_one(P);
    fmpz_set_si(c, s->denom);
    fmpz_mul_si(c, c, s->inv_denom);
    fmpz_mat_scalar_mul_fmpz(P, P, c);
    valid = fmpz_mat_equal(M, P);
  }

  fmpz_clear(c);
  fmpz_mat_clear(A);
  fmpz_mat_clear(B);
  fmpz_mat_clear(M);
  fmpz_mat_clear(Mt);
  fmpz_mat_clear(G0);
  fmpz_mat_clear(G);
  fmpz_mat_clear(P);

  return valid;
}

typedef __int128 Z128;

// Whether all the entries of mat are below 2^bits in absolute value.
static bool square_matrix_is_below(const square_matrix_t mat, int bits)
{
  int i, j;

  for (i = 0; i < QF_RANK; i++)
    for (j = 0; j < QF_RANK; j++)
      if ((mat[i][j] >= ((Z64)1 << bits)) || (mat[i][j] <= -((Z64)1 << bits)))
	return false;
  return true;
}

// The product of a and b, whose entries are below 2^61 in absolute value, in 128 bits.
static void square_matrix_mul_128(Z128 prod[QF_RANK][QF_RANK], const square_matrix_t a, const square_matrix_t b)
{
  int i, j, k;

  for (i = 0; i < QF_RANK; i++)
    for (j = 0; j < QF_RANK; j++) {
      prod[i][j] = 0;
      for (k = 0; k < QF_RANK; k++)
	prod[i][j] += (Z128)a[i][k] * b[k][j];
    }
  return;
}

// Whether all the entries of prod are divisible by c, which is not 0.
static bool mat_128_is_divisible(Z128 prod[QF_RANK][QF_RANK], Z128 c)
{
  int i, j;

  for (i = 0; i < QF_RANK; i++)
    for (j = 0; j < QF_RANK; j++)
      if (prod[i][j] % c != 0)
	return false;
  return true;
}

/* greedy_is_valid in 128-bit arithmetic, when the entries are small enough for it: returns 1 when
   greedy is valid, 0 when it is not, and -1 when the bounds below do not hold. The matrix of
   s0^(-1) s is T = (S0inv S) / (d0inv d) when the latter is integral, and then the condition on the
   gram matrices is T^T gram0 T = gram. The caller has checked that s and s0 have the same
   denominators, so that these are not 0 when those of s are not. */
static int greedy_is_valid_128(const square_matrix_t gram0, const isometry_t s0, const square_matrix_t gram,
			       const isometry_t s)
{
  Z128 M[QF_RANK][QF_RANK], W[QF_RANK][QF_RANK], c, t;
  Z64 T[QF_RANK][QF_RANK];
  int i, j, k;

  if (!square_matrix_is_below(s0->s, 61) || !square_matrix_is_below(s0->s_inv, 61)
      || !square_matrix_is_below(s->s, 61) || !square_matrix_is_below(s->s_inv, 61)
      || !square_matrix_is_below(gram0, 40) || (s->denom == 0) || (s->inv_denom == 0))
    return -1;

  // s0^(-1) s = M / (d0inv d) is integral, with entries below 2^31
  square_matrix_mul_128(M, s0->s_inv, s->s);
  c = (Z128)s0->inv_denom * s->denom;
  if (!mat_128_is_divisible(M, c))
    return 0;
  for (i = 0; i < QF_RANK; i++)
    for (j = 0; j < QF_RANK; j++) {
      t = M[i][j] / c;
      if ((t >= ((Z128)1 << 31)) || (t <= -((Z128)1 << 31)))
	return -1;
      T[i][j] = (Z64)t;
    }

  // T^T gram0 T = gram; gram0 T is below 5 2^71, and the product below 5^2 2^102
  for (i = 0; i < QF_RANK; i++)
    for (j = 0; j < QF_RANK; j++) {
      W[i][j] = 0;
      for (k = 0; k < QF_RANK; k++)
	W[i][j] += (Z128)gram0[i][k] * T[k][j];
    }
  for (i = 0; i < QF_RANK; i++)
    for (j = 0; j < QF_RANK; j++) {
      t = 0;
      for (k = 0; k < QF_RANK; k++)
	t += (Z128)T[k][i] * W[k][j];
      if (t != gram[i][j])
	return 0;
    }

  // so is its inverse s^(-1) s0 = (Sinv S0) / (dinv d0): the change of basis is unimodular
  square_matrix_mul_128(M, s->s_inv, s0->s);
  c = (Z128)s->inv_denom * s0->denom;
  if (!mat_128_is_divisible(M, c))
    return 0;

  // s->s_inv is the inverse of s->s: S Sinv = d dinv I
  square_matrix_mul_128(M, s->s, s->s_inv);
  c = (Z128)s->denom * s->inv_denom;
  for (i = 0; i < QF_RANK; i++)
    for (j = 0; j < QF_RANK; j++)
      if (M[i][j] != ((i == j) ? c : 0))
	return 0;

  return 1;
}

static bool greedy_is_valid(const square_matrix_t gram0, const isometry_t s0, const square_matrix_t gram,
			    const isometry_t s)
{
  int valid;

  if ((s->denom != s0->denom) || (s->inv_denom != s0->inv_denom))
    return false;

  valid = greedy_is_valid_128(gram0, s0, gram, s);
#ifdef DEBUG
  assert((valid < 0) || ((valid == 1) == greedy_is_valid_fmpz(gram0, s0, gram, s)));
#endif // DEBUG
  if (valid >= 0)
    return (valid == 1);
  return greedy_is_valid_fmpz(gram0, s0, gram, s);
}

// a - m b, or false when it does not fit
static inline bool sub_mul_fits(Z64* res, Z64 a, Z64 m, Z64 b)
{
  Z64 t;
  return !__builtin_mul_overflow(m, b, &t) && !__builtin_sub_overflow(a, t, res);
}

#define PAIR_REDUCE_MAX_STEPS 1000

bool pair_reduce(square_matrix_t gram, isometry_t s)
{
  Z64 perm_norm[QF_RANK];
  int perm[QF_RANK];
  int i, j, k, steps;
  bool changed;
  Z64 m, qii, qij, t, u;

  for (steps = 0; steps < PAIR_REDUCE_MAX_STEPS; steps++) {
    for (i = 0; i < QF_RANK; i++) {
      if ((gram[i][i] <= 0) || (gram[i][i] > INT_MAX))
	return false;
      perm_norm[i] = gram[i][i];
      perm[i] = i;
    }
    sort(perm_norm, perm, QF_RANK);
    for (i = 0; (i < QF_RANK) && (perm[i] == i); i++);
    if (i < QF_RANK) {
      update_isom_perm(s, perm, QF_RANK);
      update_gram_perm(gram, perm, QF_RANK);
    }

    changed = false;
    for (j = 1; j < QF_RANK; j++)
      for (i = 0; i < j; i++) {
	qii = gram[i][i];
	qij = gram[i][j];
	// nothing to do when |2 qij| <= qii; otherwise m is the nearest integer to qij / qii
	if ((2 * qij <= qii) && (-2 * qij <= qii))
	  continue;
	m = (qij >= 0) ? (2 * qij + qii) / (2 * qii) : -((-2 * qij + qii) / (2 * qii));
	if (m == 0)
	  continue;
	// B(b_j - m b_i, b_j - m b_i) = q_jj - m (2 q_ij - m q_ii)
	if (!sub_mul_fits(&t, 2 * qij, m, qii) || !sub_mul_fits(&u, gram[j][j], m, t))
	  return false;
	if (u >= gram[j][j])
	  continue;
	for (k = 0; k < QF_RANK; k++)
	  if ((k != j) && !sub_mul_fits(&gram[k][j], gram[k][j], m, gram[k][i]))
	    return false;
	gram[j][j] = u;
	for (k = 0; k < QF_RANK; k++)
	  if (k != j)
	    gram[j][k] = gram[k][j];
	// the column j of s loses m times its column i, and the row i of its inverse gains m times its row j
	for (k = 0; k < QF_RANK; k++)
	  if (!sub_mul_fits(&s->s[k][j], s->s[k][j], m, s->s[k][i]) ||
	      !sub_mul_fits(&s->s_inv[i][k], s->s_inv[i][k], -m, s->s_inv[j][k]))
	    return false;
	changed = true;
      }
    if (!changed)
      break;
  }
  if (steps == PAIR_REDUCE_MAX_STEPS)
    return false;

  // the signs: the first nonzero entry above the diagonal in each column is made positive, so that the
  // forms which differ by the signs of the basis vectors are the same
  for (j = 1; j < QF_RANK; j++) {
    for (i = 0; (i < j) && (gram[i][j] == 0); i++);
    if ((i == j) || (gram[i][j] > 0))
      continue;
    for (k = 0; k < QF_RANK; k++)
      if (k != j) {
	gram[k][j] = -gram[k][j];
	gram[j][k] = -gram[j][k];
      }
    for (k = 0; k < QF_RANK; k++) {
      s->s[k][j] = -s->s[k][j];
      s->s_inv[j][k] = -s->s_inv[j][k];
    }
  }

  return true;
}

/* Replaces gram by its greedy reduction when greedy ends, its arithmetic is checked to be right and
   the result is not far from reduced, and returns whether it did; otherwise gram is not changed. It is
   much cheaper than the reduction with big integers of square_matrix_reduce. */
bool greedy_reduce_try(square_matrix_t gram)
{
  square_matrix_t gram0;
  isometry_t s, s0;
  bool is_done;

  square_matrix_set(gram0, gram);
  isometry_init(s);
  isometry_init(s0);

  greedy_passes_left = GREEDY_MAX_PASSES;
  is_done = greedy(gram, s, QF_RANK) && (greedy_passes_left != 0);
  greedy_passes_left = -1;
  is_done = is_done && greedy_is_valid(gram0, s0, gram, s) && !square_matrix_is_far_from_reduced(gram);
  if (!is_done)
    square_matrix_set(gram, gram0);

  isometry_clear(s);
  isometry_clear(s0);

  return is_done;
}

void greedy_checked(square_matrix_t gram, isometry_t s)
{
  square_matrix_t gram0;
  isometry_t s0;
  fmpz_mat_t t, t_inv, S, Sinv;
  fmpz_t den;
  slong i, j;
  bool fits, is_done;

  square_matrix_set(gram0, gram);
  isometry_init_set(s0, s);

  greedy_passes_left = GREEDY_MAX_PASSES;
  is_done = greedy(gram, s, QF_RANK) && (greedy_passes_left != 0);
  greedy_passes_left = -1;
  if (is_done && greedy_is_valid(gram0, s0, gram, s) && !square_matrix_is_far_from_reduced(gram))
    return;

  // greedy overflowed, did not end, or left the lattice far from reduced (its closest vectors overflow
  // silently, and are then wrong but still give a basis of the lattice): start again from gram0 and s0,
  // with a reduction found with big integers
  square_matrix_set(gram, gram0);
  isometry_init_set(s, s0);
  fmpz_mat_init(t, QF_RANK, QF_RANK);
  fmpz_mat_init(t_inv, QF_RANK, QF_RANK);
  fmpz_mat_init_set_square_matrix(S, s0->s);
  fmpz_mat_init_set_square_matrix(Sinv, s0->s_inv);
  fmpz_init(den);

  fits = square_matrix_reduce_basis(gram, t) && fmpz_mat_inv(t_inv, den, t) && fmpz_is_pm1(den);
  if (fits) {
    // the gram matrix is now t^T gram0 t, so s becomes s0 t, and its inverse t^(-1) s0^(-1)
    fmpz_mat_scalar_mul_fmpz(t_inv, t_inv, den);
    fmpz_mat_mul(S, S, t);
    fmpz_mat_mul(Sinv, t_inv, Sinv);
    for (i = 0; fits && (i < QF_RANK); i++)
      for (j = 0; fits && (j < QF_RANK); j++)
	fits = fmpz_fits_si(fmpz_mat_entry(S, i, j)) && fmpz_fits_si(fmpz_mat_entry(Sinv, i, j));
  }
  if (fits) {
    square_matrix_set_fmpz_mat(s->s, S);
    square_matrix_set_fmpz_mat(s->s_inv, Sinv);
    // the reduction ends with greedy when its entries are small; this one is checked too
    square_matrix_set(gram0, gram);
    isometry_init_set(s0, s);
    greedy_passes_left = GREEDY_MAX_PASSES;
    is_done = greedy(gram, s, QF_RANK) && (greedy_passes_left != 0);
    greedy_passes_left = -1;
    fits = is_done && greedy_is_valid(gram0, s0, gram, s);
  }

  fmpz_mat_clear(t);
  fmpz_mat_clear(t_inv);
  fmpz_mat_clear(S);
  fmpz_mat_clear(Sinv);
  fmpz_clear(den);

  if (!fits) {
    fprintf(stderr, "Error: the reduction of a lattice does not fit in 64 bits. With -noreduce, the basis of a lattice may be too far from reduced.\n");
    exit(EXIT_FAILURE);
  }

  return;
}

/* Replace the gram matrix q by a reduction of it, when the largest diagonal entry of the reduction
   is smaller. Returns whether q was replaced. */
bool square_matrix_reduce(square_matrix_t q)
{
  fmpz_mat_t t;
  bool is_replaced;

  fmpz_mat_init(t, QF_RANK, QF_RANK);
  is_replaced = square_matrix_reduce_basis(q, t);
  fmpz_mat_clear(t);

  return is_replaced;
}

/* The same, and t is set to the basis of the reduction, whose vectors are its columns: the gram
   matrix which is returned is t^T * q * t for the q which was given. The identity when q is not
   replaced. */
bool square_matrix_reduce_basis(square_matrix_t q, fmpz_mat_t t)
{
  fmpz_mat_t gram, red, u;
  fmpz_lll_t lll;
  fmpz_t gram_max, red_max;
  slong i, j;
  bool is_smaller;

  fmpz_mat_one(t);

  for (i = 0; i < QF_RANK; i++)
    for (j = 0; j < i; j++)
      if (q[i][j] != q[j][i])
	return false;

  if (!square_matrix_is_positive_definite(q))
    return false;

  fmpz_init(gram_max);
  fmpz_init(red_max);
  fmpz_mat_init_set_square_matrix(gram, q);
  fmpz_mat_init_set(red, gram);
  fmpz_mat_init(u, QF_RANK, QF_RANK);

  // The entries of q can be too large for greedy, which works with 64 bits and does not check them.
  // The LLL reduction of FLINT has no bound on the entries: it replaces red by u * red * u^T, and
  // makes the entries small.
  fmpz_mat_one(u);
  fmpz_lll_context_init(lll, 0.99, 0.51, GRAM, EXACT);
  fmpz_lll(red, u, lll);
  fmpz_mat_transpose(t, u);

  is_smaller = fmpz_mat_is_gram_in_basis(red, t, gram);

  // greedy, which reduces every other lattice of the genus, can lower the largest diagonal entry
  // further
  if (is_smaller)
    fmpz_mat_greedy(red, t);

  if (is_smaller) {
    fmpz_mat_max_diag(gram_max, gram);
    fmpz_mat_max_diag(red_max, red);
    is_smaller = (fmpz_cmp(red_max, gram_max) < 0);
  }

  // red is positive definite with a smaller diagonal than q, so its entries fit
  if (is_smaller)
    square_matrix_set_fmpz_mat(q, red);
  else
    fmpz_mat_one(t);

  fmpz_mat_clear(u);
  fmpz_mat_clear(red);
  fmpz_mat_clear(gram);
  fmpz_clear(red_max);
  fmpz_clear(gram_max);

  return is_smaller;
}

// assumes res is already initialized and is in the correct length
void fmpz_vec_mul_mat(fmpz_t* res, const fmpz_t* v, const fmpz_mat_t mat)
{
  slong i,j;
  fmpz_t *vT;

  vT = (fmpz_t*)malloc(fmpz_mat_ncols(mat) * sizeof(fmpz_t));
  for (j = 0; j < fmpz_mat_ncols(mat); j++) {
    fmpz_init(vT[j]);
    fmpz_zero(vT[j]);
  }
  
  for (i = 0; i < fmpz_mat_nrows(mat); i++)
    for (j = 0; j < fmpz_mat_ncols(mat); j++)
      fmpz_addmul(vT[j], v[i], fmpz_mat_entry(mat, i, j));

  for (j = 0; j < fmpz_mat_ncols(mat); j++) {
    fmpz_set(res[j], vT[j]);
    fmpz_clear(vT[j]);
  }
  
  free(vT);
  return;
}

void nf_elem_vec_mul_fmpq_mat(nf_elem_t* res, const nf_elem_t* v, const fmpq_mat_t mat, const nf_t nf)
{
  slong i,j;
  nf_elem_t tmp;

  assert(res != v);

  nf_elem_init(tmp, nf);
 
  for (j = 0; j < fmpq_mat_ncols(mat); j++) {
    nf_elem_zero(res[j], nf);
  }
  
  for (i = 0; i < fmpq_mat_nrows(mat); i++)
    for (j = 0; j < fmpq_mat_ncols(mat); j++) {
      nf_elem_scalar_mul_fmpq(tmp, v[i], fmpq_mat_entry(mat, i, j), nf);
      nf_elem_add(res[j], res[j], tmp, nf);
    }

  nf_elem_clear(tmp, nf);
  return;
}

slong get_pivot(const nf_elem_t* evec, slong dim, const nf_t nf)
{
  slong pivot;

  pivot = 0;
  while (nf_elem_is_zero(evec[pivot], nf)) {
    pivot++;
    assert(pivot < dim);
  }
  return pivot;
}

void check_eigenvector(const nf_elem_t* evec, const fmpq_mat_t M, const nf_t nf)
{
  nf_elem_t* evec_M;
  slong pivot, dim, i;
  nf_elem_t res1, res2;

  nf_elem_init(res1, nf);
  nf_elem_init(res2, nf);

  dim = fmpq_mat_nrows(M);
  pivot = get_pivot(evec, dim, nf);

  evec_M = (nf_elem_t*)malloc(dim * sizeof(nf_elem_t));
  for (i = 0; i < dim; i++)
    nf_elem_init(evec_M[i], nf);
  
  nf_elem_vec_mul_fmpq_mat(evec_M, evec, M, nf);
  
  for (i = 0; i < dim; i++) {
    nf_elem_mul(res1, evec[pivot], evec_M[i], nf);
    nf_elem_mul(res2, evec_M[pivot], evec[i], nf);
    assert(nf_elem_equal(res1, res2, nf));
  }
  
  for (i = 0; i < dim; i++)
    nf_elem_clear(evec_M[i], nf);
  free(evec_M);
  nf_elem_clear(res1, nf);
  nf_elem_clear(res2, nf);
  
  return;
}

// evec and nf should already be allocated and initialized
void mat_irred_charpoly_eigenvector(nf_elem_t* evec, const fmpq_mat_t mat, const fmpq_poly_t f, const nf_t nf)
{
  slong i, j, n, m, num_tried;
  fmpz_t denom, g;
  fmpq_t coeff, denom_scale, scale;
  nf_elem_t a, b, tmp;
  nf_elem_t *c, *u;
  fmpz_mat_t scaled_mat;
  fmpz_t *v, *vv;
  bool is_zero;
  
  n = fmpq_poly_degree(f);
  m = fmpq_mat_nrows(mat);

  assert(fmpq_poly_is_irreducible(f));
  // m could be different from n if there is an oldform with multiplicity
  // assert( (fmpq_mat_nrows(mat) == n) && (fmpq_mat_ncols(mat) == n) );
  assert(fmpq_mat_ncols(mat) == m);
  
  if (n == 1) {
    nf_elem_one(evec[0], nf);
    return;
  }

  nf_elem_init(a, nf);
  nf_elem_init(b, nf);
  nf_elem_init(tmp, nf);
  fmpq_init(coeff);
  fmpq_init(denom_scale);
  fmpq_init(scale);
  fmpz_init(denom);
  fmpz_init(g);
  fmpz_mat_init(scaled_mat, m, m);

  nf_elem_gen(a, nf);
  nf_elem_inv(b, a, nf);

  c = (nf_elem_t*) malloc(n*sizeof(nf_elem_t));
  u = (nf_elem_t*) malloc(m*sizeof(nf_elem_t));
  
  for (i = 0; i < n; i++)
    nf_elem_init(c[i], nf);

  for (i = 0; i < m; i++)
    nf_elem_init(u[i], nf);

  v = (fmpz_t*) malloc(m*sizeof(fmpz_t));
  vv = (fmpz_t*) malloc(m*sizeof(fmpz_t));

  for (i = 0; i < m; i++)
    fmpz_init(v[i]);
  
  for (i = 0; i < m; i++)
    fmpz_init(vv[i]);

  // c[0] = -b*f(0)
  fmpq_poly_get_coeff_fmpq(coeff, f, 0);
  fmpq_neg(coeff, coeff);
  nf_elem_scalar_mul_fmpq(c[0], b, coeff, nf);

  for (i = 1; i < n; i++) {
    // c[i] = (c[i-1] - coeff(f,i))*b
    fmpq_poly_get_coeff_fmpq(coeff, f, i);
    nf_elem_sub_fmpq(c[i], c[i-1], coeff, nf);
    nf_elem_mul(c[i], c[i], b, nf);
  }

  // scaling
  // denom := LCM([Denominator(x): x in Eltseq(T)]);
  // T := Matrix(S, denom*T);
  fmpq_mat_get_fmpz_mat_matwise(scaled_mat, denom, mat);
  // denom_scale = 1/denom
  fmpq_set_fmpz(denom_scale, denom);
  fmpq_inv(denom_scale, denom_scale);
  
  for (i = 0; i < m; i++)
    fmpz_zero(v[i]);

  // The eigenvector is the image of v under the polynomial f(x) / (x - a) of
  // mat, where a is the generator of the field. The vectors v are tried in a
  // fixed order, e_0, e_0 + e_1, and so on, so that the eigenvector is the
  // same in every run. When f(mat) = 0 the image of every v which is not 0
  // is not 0, since its conjugates add up to f'(mat) v, and e_0 is the one
  // which is used.
  num_tried = 0;
  do {
    i = num_tried % m;
    num_tried++;
    fmpz_add_ui(v[i],v[i],1);
    for (j = 0; j < m; j++)
      nf_elem_scalar_mul_fmpz(evec[j], c[0], v[j], nf);
    for (j = 0; j < m; j++)
      fmpz_set(vv[j], v[j]);
    fmpq_set(scale, denom_scale);
    for (i = 1; i < n; i++) {
      fmpz_vec_mul_mat(vv, vv, scaled_mat);
      if (!(fmpq_is_one(denom_scale))) {
	fmpz_zero(g);
	for (j = 0; j < m; j++)
	  fmpz_gcd(g,g,vv[j]);
	if (!(fmpz_is_one(g))) {
	  for (j = 0; j < m; j++)
	    fmpz_divexact(vv[j], vv[j], g);
	  fmpq_mul_fmpz(scale, scale, g);
	}
	for (j = 0; j < m; j++)
	  nf_elem_set_fmpz(u[j], vv[j], nf);
	for (j = 0; j < m; j++)
	  nf_elem_scalar_mul_fmpq(u[j],u[j],scale,nf);
	fmpq_mul(scale, scale, denom_scale);
      }
      else {
	for (j = 0; j < m; j++)
	  nf_elem_set_fmpz(u[j], vv[j], nf);
      }
      for (j = 0; j < m; j++) {
	nf_elem_mul(tmp, c[i], u[j], nf);
	nf_elem_add(evec[j], evec[j], tmp, nf);
      }
    }
    is_zero = true;
    for (j = 0; j < m; j++) {
      if (!(nf_elem_is_zero(evec[j], nf))) {
	is_zero = false;
	break;
      }
    }
  } while (is_zero);

#ifdef DEBUG
  check_eigenvector(evec, mat, nf);
#endif // DEBUG
  
  for (i = 0; i < m; i++)
    fmpz_clear(vv[i]);
  free(vv);
  for (i = 0; i < m; i++)
    fmpz_clear(v[i]);
  free(v);
  for (i = 0; i < m; i++)
    nf_elem_clear(u[i], nf);
  free(u);
  for (i = 0; i < n; i++)
    nf_elem_clear(c[i], nf);
  free(c);
  fmpz_mat_clear(scaled_mat);
  fmpz_clear(g);
  fmpz_clear(denom);
  fmpq_clear(scale);
  fmpq_clear(denom_scale);
  fmpq_clear(coeff);
  nf_elem_clear(tmp, nf);
  nf_elem_clear(b, nf);
  nf_elem_clear(a, nf);
  
  return;
}

void check_restrict(const fmpq_mat_t T_W, const fmpq_mat_t T, const fmpq_mat_t W)
{
  fmpq_mat_t WT, T_W_W;

  fmpq_mat_init(WT, fmpq_mat_nrows(W), fmpq_mat_ncols(T));
  fmpq_mat_init(T_W_W, fmpq_mat_nrows(T_W), fmpq_mat_ncols(W));
  
  fmpq_mat_mul(WT, W, T);
  fmpq_mat_mul(T_W_W, T_W, W);

  assert(fmpq_mat_equal(WT, T_W_W));

  fmpq_mat_clear(WT);
  fmpq_mat_clear(T_W_W);
  return;
}

// This is what we do in magma. Could be faster to work with the integral matrices whenever we can
// assumes res_T is initialized
void restrict_mat(fmpq_mat_t res_T, const fmpq_mat_t T, const fmpq_mat_t basis_W)
{
  fmpq_mat_t B_t;
  fmpq_mat_t BA, BA_t;
  fmpq_mat_t B_BA_t, B_B_t;
  
  if (fmpq_mat_nrows(basis_W) == 0) {
    return;
  }

  assert(fmpq_mat_ncols(T) > 0);
  assert(fmpq_mat_nrows(basis_W) > 0);
  fmpq_mat_init(BA, fmpq_mat_nrows(basis_W), fmpq_mat_ncols(T));
  fmpq_mat_init(BA_t, fmpq_mat_ncols(T), fmpq_mat_nrows(basis_W));
  fmpq_mat_mul(BA, basis_W, T);
  // we transpose, since we solve for the other direction
  fmpq_mat_transpose(BA_t, BA);
  fmpq_mat_init(B_t, fmpq_mat_ncols(basis_W), fmpq_mat_nrows(basis_W));
  fmpq_mat_transpose(B_t, basis_W);
  // transofrming to square matrices so flint will be able to solve it
  assert(fmpq_mat_ncols(B_t) > 0);
  fmpq_mat_init(B_B_t, fmpq_mat_ncols(B_t), fmpq_mat_ncols(B_t));
  fmpq_mat_mul(B_B_t, basis_W, B_t);
  assert(fmpq_mat_ncols(BA_t) > 0);
  fmpq_mat_init(B_BA_t, fmpq_mat_ncols(B_t), fmpq_mat_ncols(BA_t));
  fmpq_mat_mul(B_BA_t, basis_W, BA_t);
  
  // fmpq_mat_solve_fraction_free(res_T, B_t, BA_t);
  fmpq_mat_solve_fraction_free(res_T, B_B_t, B_BA_t);

  // assert (!fmpq_mat_is_zero(res_T));
  
  fmpq_mat_transpose(res_T, res_T);

#ifdef DEBUG
  check_restrict(res_T, T, basis_W);
#endif // DEBUG
  

  fmpq_mat_clear(B_B_t);
  fmpq_mat_clear(B_BA_t);
  fmpq_mat_clear(BA_t);
  fmpq_mat_clear(BA);
  fmpq_mat_clear(B_t);

  return;
}

// initializes nf and evec (assumes evec is allocated)
void get_eigenvector(nf_elem_t* evec, nf_t nf, const fmpq_mat_t T)
{
  slong i, dim;

  dim = fmpq_mat_nrows(T);
  
  assert(dim == fmpq_mat_ncols(T));
  
  for (i = 0; i < dim; i++)
    nf_elem_init(evec[i], nf);

  // !! TODO - we can get rid of the poly parameter, as it is stored in nf
  mat_irred_charpoly_eigenvector(evec, T, nf->pol, nf);

#ifdef DEBUG
  check_eigenvector(evec, T, nf);
#endif // DEBUG
  
  return;
}

// T modulo the prime ell, if no denominator of T is divisible by ell
static bool fmpq_mat_get_nmod_mat(nmod_mat_t Tl, const fmpq_mat_t T, ulong ell)
{
  slong i, j;
  ulong d, u;

  for (i = 0; i < fmpq_mat_nrows(T); i++)
    for (j = 0; j < fmpq_mat_ncols(T); j++) {
      d = fmpz_fdiv_ui(fmpq_mat_entry_den(T, i, j), ell);
      if (d == 0)
	return false;
      u = fmpz_fdiv_ui(fmpq_mat_entry_num(T, i, j), ell);
      nmod_mat_entry(Tl, i, j) = n_mulmod2_preinv(u, n_invmod(d, ell), ell, Tl->mod.ninv);
    }
  return true;
}

void hecke_charpoly(fmpq_poly_t f, const fmpq_mat_t T)
{
  slong n, i, j;
  fmpq_t row, col, t;
  fmpz_t bound, mod;
  fmpz_poly_t res;
  nmod_mat_t Tl;
  nmod_poly_t cl, rl;
  ulong ell;
  bool checked, ok;

  n = fmpq_mat_nrows(T);
  assert(n == fmpq_mat_ncols(T));
  if (n == 0) {
    fmpq_poly_one(f);
    return;
  }

  // Every eigenvalue is at most B in absolute value, B the smaller of the largest sum of the absolute values
  // of a row and of a column, so the coefficient of x^(n-k) of f is at most binomial(n, k) B^k, and all are
  // at most (B + 1)^n.
  fmpq_init(row);
  fmpq_init(col);
  fmpq_init(t);
  fmpz_init(bound);
  fmpz_init(mod);
  {
    fmpq_t rmax, cmax;
    fmpq_init(rmax);
    fmpq_init(cmax);
    for (i = 0; i < n; i++) {
      fmpq_zero(row);
      fmpq_zero(col);
      for (j = 0; j < n; j++) {
	fmpq_abs(t, fmpq_mat_entry(T, i, j));
	fmpq_add(row, row, t);
	fmpq_abs(t, fmpq_mat_entry(T, j, i));
	fmpq_add(col, col, t);
      }
      if (fmpq_cmp(row, rmax) > 0)
	fmpq_set(rmax, row);
      if (fmpq_cmp(col, cmax) > 0)
	fmpq_set(cmax, col);
    }
    if (fmpq_cmp(cmax, rmax) < 0)
      fmpq_set(rmax, cmax);
    fmpz_cdiv_q(bound, fmpq_numref(rmax), fmpq_denref(rmax));
    fmpq_clear(rmax);
    fmpq_clear(cmax);
  }
  fmpz_add_ui(bound, bound, 1);
  fmpz_pow_ui(bound, bound, n);
  fmpz_mul_ui(bound, bound, 2);

  fmpz_poly_init(res);
  fmpz_one(mod);
  ell = UWORD(1) << (FLINT_BITS - 2);
  checked = false;
  ok = true;
  while (!checked) {
    ell = n_nextprime(ell, 1);
    nmod_mat_init(Tl, n, n, ell);
    if (fmpq_mat_get_nmod_mat(Tl, T, ell)) {
      nmod_poly_init(cl, ell);
      nmod_mat_charpoly(cl, Tl);
      if (fmpz_cmp(mod, bound) <= 0) {
	fmpz_poly_CRT_ui(res, res, mod, cl, 1);
	fmpz_mul_ui(mod, mod, ell);
      }
      else {
	// the check, at one more prime
	nmod_poly_init(rl, ell);
	fmpz_poly_get_nmod_poly(rl, res);
	ok = nmod_poly_equal(rl, cl);
	nmod_poly_clear(rl);
	checked = true;
      }
      nmod_poly_clear(cl);
    }
    nmod_mat_clear(Tl);
  }

  if (ok)
    fmpq_poly_set_fmpz_poly(f, res);
  else {
    fprintf(stderr, "hecke_charpoly: the characteristic polynomial is not in Z[x]; computed over Q\n");
    fmpq_mat_charpoly(f, T);
  }

  fmpz_poly_clear(res);
  fmpz_clear(mod);
  fmpz_clear(bound);
  fmpq_clear(t);
  fmpq_clear(col);
  fmpq_clear(row);
  return;
}

// tries to get an eigenvecetor for T over the subspace W
bool matrix_tools_quiet = false;
bool matrix_tools_skip_eigenvector = false;

bool get_eigenvector_on_subspace(nf_elem_t* evec, nf_t nf, const fmpq_mat_t T,
				 const fmpq_mat_t basis_W)
{
  slong i, dim_W, dim;
  fmpq_mat_t T_W;
  fmpq_poly_t f;
  nf_elem_t* evec_W;
  bool is_irred;
  fmpq_poly_factor_t fac;
  
  dim_W = fmpq_mat_nrows(basis_W);
  dim = fmpq_mat_ncols(basis_W);

  assert ((dim == fmpq_mat_nrows(T)) && (dim == fmpq_mat_ncols(T)) );

  fmpq_mat_init(T_W, dim_W, dim_W);
  restrict_mat(T_W, T, basis_W);
  fmpq_poly_init(f);
  hecke_charpoly(f, T_W);

  if (!matrix_tools_quiet) {
    fprintf(stderr, "constructing eigenvector for poly\n");
    fmpq_poly_fprint_pretty(stderr, f, "x");
    fprintf(stderr, "\n");
  }
  
  is_irred = fmpq_poly_is_irreducible(f);

  if (is_irred && matrix_tools_skip_eigenvector) {
    nf_init(nf, f);
    for (i = 0; i < dim; i++) {
      nf_elem_init(evec[i], nf);
      nf_elem_zero(evec[i], nf);
    }
  }
  else if (is_irred) {
    nf_init(nf, f);
    evec_W = (nf_elem_t*) malloc(dim_W * sizeof(nf_elem_t));
    get_eigenvector(evec_W, nf, T_W);
    for (i = 0; i < dim; i++)
      nf_elem_init(evec[i], nf);
    nf_elem_vec_mul_fmpq_mat(evec, evec_W, basis_W, nf);
#ifdef DEBUG
    check_eigenvector(evec, T, nf);
#endif // DEBUG
    for (i = 0; i < dim_W; i++)
      nf_elem_clear(evec_W[i], nf);
    free(evec_W);
  }
  else {
    fmpq_poly_factor(fac, f);
    assert(fac->num == 1);
    nf_init(nf, &(fac->p[0]));
    evec_W = (nf_elem_t*) malloc(dim_W * sizeof(nf_elem_t));
    // !! TODO : This might not work
    get_eigenvector(evec_W, nf, T_W);
    for (i = 0; i < dim; i++)
      nf_elem_init(evec[i], nf);
    nf_elem_vec_mul_fmpq_mat(evec, evec_W, basis_W, nf);
#ifdef DEBUG
    check_eigenvector(evec, T, nf);
#endif // DEBUG
    for (i = 0; i < dim_W; i++)
      nf_elem_clear(evec_W[i], nf);
    free(evec_W);
    fmpq_poly_factor_clear(fac);
  }
  
  fmpq_poly_clear(f);
  
  fmpq_mat_clear(T_W);
  
  return is_irred;
}

/* // initializes the kernel */
/* void fmpq_mat_left_kernel(fmpq_mat_t kernel, const fmpq_mat_t mat) */
/* { */
/*   fmpq_mat_t echelon, trans; */
/*   slong rank, row, col; */

/*   fmpq_mat_init_set(echelon, mat); */
/*   fmpq_mat_init(trans, fmpq_mat_nrows(mat), fmpq_mat_ncols(mat)); */

/*   rank = fmpq_mat_rref_classical(echelon, echelon); */
  
/*   // getting the zero rows */
/*   fmpq_mat_init(kernel, fmpq_mat_nrows(mat)-rank, fmpq_mat_nrows(mat)); */

/*   // !! TODO - we could optimize this by using windows */
/*   for (row = rank; row < fmpq_mat_nrows(mat); row++) */
/*     for (col = 0; col < fmpq_mat_nrows(mat); col++) */
/*       fmpq_set(fmpq_mat_entry(kernel,row-rank,col), fmpq_mat_entry(trans,row,col)); */
  
/*   fmpq_mat_clear(echelon); */
/*   fmpq_mat_clear(trans); */
   
/*   return; */
/* } */

// void fmpq_mat_left_kernel(fmpq_mat_t ker, const fmpq_mat_t mat)
void fmpq_mat_kernel(fmpq_mat_t ker, const fmpq_mat_t mat)
{
  fmpz_mat_t num, int_ker;
  fmpz_t den, mat_gcd;
  slong rank, row, col;

  fmpz_init(den);
  fmpz_init(mat_gcd);
  fmpz_mat_init(num, fmpq_mat_nrows(mat), fmpq_mat_ncols(mat));
  fmpz_mat_init(int_ker, fmpq_mat_ncols(mat), fmpq_mat_ncols(mat));

  fmpq_mat_get_fmpz_mat_matwise(num, den, mat);
  rank = fmpz_mat_nullspace(int_ker, num);

  if (rank != 0) {
    fmpz_mat_content(mat_gcd, int_ker);
    fmpz_mat_scalar_divexact_fmpz(int_ker, int_ker, mat_gcd);
  }
  
  //fmpq_mat_init(ker, fmpq_mat_ncols(mat), rank);
  fmpq_mat_init(ker, rank, fmpq_mat_ncols(mat)); 

  // fmpq_mat_set_fmpz_mat(ker, int_ker);
  for (row = 0; row < fmpq_mat_ncols(mat); row++)
    for (col = 0; col < rank; col++)
      fmpq_set_fmpz(fmpq_mat_entry(ker,col,row), fmpz_mat_entry(int_ker,row,col));
  
  fmpz_mat_clear(int_ker);
  fmpz_mat_clear(num);
  fmpz_clear(mat_gcd);
  fmpz_clear(den);

  return;
}

// not sure now if we are doing left kernel or right kernel. 
// void fmpq_mat_kernel(fmpq_mat_t ker, const fmpq_mat_t mat)
void fmpq_mat_left_kernel(fmpq_mat_t ker, const fmpq_mat_t mat)
{
  fmpq_mat_t tr_mat;

  fmpq_mat_init(tr_mat, fmpq_mat_ncols(mat), fmpq_mat_nrows(mat));
  
  fmpq_mat_transpose(tr_mat, mat);
  //  fmpq_mat_left_kernel(ker, tr_mat);
  fmpq_mat_kernel(ker, tr_mat);

  fmpq_mat_clear(tr_mat);
  
  return;
}

void print_content_and_coeff_size(const fmpq_mat_t A, const char* name)
{
  fmpz_mat_t num;
  fmpz_t mat_gcd, denom;
  flint_bitcnt_t coeff_size;
  slong i,j;

  fmpz_init(mat_gcd);
  fmpz_init(denom);
  
  fmpz_mat_init(num, fmpq_mat_nrows(A), fmpq_mat_ncols(A));
  fmpq_mat_get_fmpz_mat_matwise(num, denom, A);
  fmpz_mat_content(mat_gcd, num);
  coeff_size = 0;
  for (i = 0; i < fmpz_mat_nrows(num); i++)
    for (j = 0; j < fmpz_mat_ncols(num); j++)
      if (fmpz_bits(fmpz_mat_entry(num, i,j)) > coeff_size)
	coeff_size = fmpz_bits(fmpz_mat_entry(num, i,j));
  printf("content of %s is %ld, size of coefficients is %lu\n", name, fmpz_get_si(mat_gcd), coeff_size);
  
  fmpz_clear(mat_gcd);
  fmpz_clear(denom);
  fmpz_mat_clear(num);
  return;
}

// initializes ker
void kernel_on(fmpq_mat_t ker, const fmpq_mat_t A, const fmpq_mat_t B)
{
  fmpq_mat_t ker_A;
#ifdef DEBUG_LEVEL_FULL
  print_content_and_coeff_size(A, "A");
  print_content_and_coeff_size(B, "B");
#endif // DEBUG_LEVEL_FULL
  
  // fmpq_mat_kernel(ker, A);
  fmpq_mat_left_kernel(ker_A, A);

#ifdef DEBUG
  print_content_and_coeff_size(ker_A, "ker(A)");
#endif // DEBUG

  fmpq_mat_init(ker, fmpq_mat_nrows(ker_A), fmpq_mat_ncols(B));
  fmpq_mat_mul(ker, ker_A, B);

#ifdef DEBUG
  print_content_and_coeff_size(ker, "ker(A)*B");
#endif // DEBUG

  fmpq_mat_clear(ker_A);
  return;
}

void fmpq_mat_init_set_matrix_TYP(fmpq_mat_t M, const matrix_TYP* mat)
{
  slong row, col;
  
  fmpq_mat_init(M, mat->rows, mat->cols);

  for (row = 0; row < mat->rows; row++)
    for (col = 0; col  < mat->cols; col++)
      fmpq_set_si(fmpq_mat_entry(M, row, col), mat->array.SZ[row][col], 1);

  return;
}

void fmpz_mat_init_set_matrix_TYP(fmpz_mat_t M, const matrix_TYP* mat)
{
  slong row, col;
  
  fmpz_mat_init(M, mat->rows, mat->cols);

  for (row = 0; row < mat->rows; row++)
    for (col = 0; col  < mat->cols; col++)
      fmpz_set_si(fmpz_mat_entry(M, row, col), mat->array.SZ[row][col]);

  return;
}

void matrix_TYP_init_set_fmpz_mat(matrix_TYP** M, const fmpz_mat_t mat)
{
  slong row, col;
  
  *M = init_mat(fmpz_mat_nrows(mat), fmpz_mat_ncols(mat), "");

  for (row = 0; row < fmpz_mat_nrows(mat); row++)
    for (col = 0; col  < fmpz_mat_ncols(mat); col++)
      (*M)->array.SZ[row][col] = fmpz_get_si(fmpz_mat_entry(mat, row, col));

  return;
}

void nmod_mat_init_set_fmpz_mat(nmod_mat_t dest, const fmpz_mat_t mat, ulong n)
{
  slong row, col;
  slong q, r;

  nmod_mat_init(dest, fmpz_mat_nrows(mat), fmpz_mat_ncols(mat), n);
  
  for (row = 0; row < fmpz_mat_nrows(mat); row++)
    for (col = 0; col < fmpz_mat_ncols(mat); col++) {
      // Here we have to make some effort, as the conversion is through unsigned
      r = fmpz_get_si(fmpz_mat_entry(mat, row, col));
      if (r < 0) {
	q = (-r) / n;
	r += (q+1) * n;
      }
      nmod_mat_entry(dest, row, col) =  r % n;
    }

#ifdef DEBUG_LEVEL_FULL
  printf("Taking reisdues we obtain the form: \n");
  nmod_mat_print_pretty(dest);
  printf("\n");
#endif // DEBUG_LEVEL_FULL  
  
  return;
}

