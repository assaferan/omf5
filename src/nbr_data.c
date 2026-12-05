#include <assert.h>
#include <stdio.h>
#include <stdlib.h>

#include <flint/nmod_mat.h>
#include <flint/nmod_poly.h>
#include <flint/nmod_vec.h>

#include "carat/matrix.h"

#include "flint/fq_nmod.h"
#include "flint/fq_nmod_mat.h"
#include "flint/fq_nmod_mpoly.h"

#include "fq_nmod_mat.h"
#include "fq_nmod_mpoly.h"
#include "fq_nmod_quad.h"
#include "matrix_tools.h"

#include "flint_compat.h"
#include "nbr_data.h"
#include "typedefs.h"

/*****************************************************************************
 * This file implements p^2-neighbors
 * Since we care a lot about performance of p-neighbors,
 * and slightly less about p^2-neighbors, we separate the implementations
 * This implementation is more amenable to generalization, but less efficient
 *****************************************************************************/

void nbr_data_init(nbr_data_t nbr_man, const square_matrix_t q, slong p_int, slong k)
{
  slong idx, k_idx;
  fmpz_t p, tmp;
#ifdef DEBUG_LEVEL_FULL
  fq_nmod_t value;
#endif // DEBUG_LEVEL_FULL

  assert(k > 0); // no perestroika operators in odd dimension

  // The lift of the isotropic subspaces to p^2 (nbr_data_lift_subspace, nbr_data_update_skew_space) and
  // the basis of the neighbor (nbr_data_build_neighbor) keep sums of at most 2k <= 4 products of residues
  // modulo p^2 in words, which fit when 4 p^4 < 2^64, that is p^2 < 2^31. Larger p would need about p^3
  // neighbors or more, far beyond any computation, so they are refused rather than computed wrongly.
  if ((p_int < 2) || (p_int > NBR_DATA_MAX_PRIME)) {
    fprintf(stderr, "Error: the p-neighbors are computed only for primes p <= %d (p^2 < 2^31), not for p = %ld\n",
	    NBR_DATA_MAX_PRIME, (long)p_int);
    exit(EXIT_FAILURE);
  }
  
  fmpz_init_set_si(p, p_int);
  assert(fmpz_is_prime(p));
  fmpz_mat_init_set_square_matrix(nbr_man->q, q);
  for (idx = 0; idx < QF_RANK; idx++)
    for (k_idx = 0; k_idx < QF_RANK; k_idx++)
      nbr_man->q_word[idx][k_idx] = q[idx][k_idx];
  fmpz_init(nbr_man->disc);
  fmpz_mat_det(nbr_man->disc, nbr_man->q);
  // (half) discriminant = det/2 when QF_RANK = 5 
  fmpz_divexact_si(nbr_man->disc, nbr_man->disc, 2);

  fq_nmod_ctx_init(nbr_man->GF, p, 1, "1");
  fq_nmod_mat_init_set_fmpz_mat(nbr_man->b, nbr_man->q, nbr_man->GF);
  if (p_int == 2) {
    fmpz_init(tmp);
    for (idx = 0; idx < QF_RANK; idx++) {
      fmpz_divexact_si(tmp, fmpz_mat_entry(nbr_man->q, idx, idx), 2); 
      fq_nmod_set_fmpz(fq_nmod_mat_entry(nbr_man->b,idx,idx), tmp, nbr_man->GF);
    }
    fmpz_clear(tmp);
  }
  nmod_mat_init_set_fmpz_mat(nbr_man->quot_gram, nbr_man->q, p_int*p_int);

  fq_nmod_mat_init(nbr_man->vec, 1, QF_RANK, nbr_man->GF);
#ifdef DEBUG
  fq_nmod_quad_isotropic_vector(nbr_man->vec, nbr_man->b, nbr_man->GF, 0, true);
#else
  fq_nmod_quad_isotropic_vector(nbr_man->vec, nbr_man->b, nbr_man->GF, 0, false);
#endif // DEBUG

#ifdef DEBUG_LEVEL_FULL
  fq_nmod_init(value, nbr_man->GF);
  fq_nmod_quad_evaluate(value, nbr_man->b, nbr_man->vec, nbr_man->GF);
  printf("b = \n");
  fq_nmod_mat_print_pretty(nbr_man->b, nbr_man->GF);
  printf("\n");
  printf("vec = \n");
  fq_nmod_mat_print_pretty(nbr_man->vec, nbr_man->GF);
  printf("\n");
  printf("value = ");
  fq_nmod_print(value, nbr_man->GF);
  printf("\n");
  assert(fq_nmod_is_zero(value, nbr_man->GF));
#endif // DEBUG_LEVEL_FULL

  fq_nmod_mat_init(nbr_man->p_std_gram, QF_RANK, QF_RANK, nbr_man->GF);
  fq_nmod_mat_init(nbr_man->p_basis, QF_RANK, QF_RANK, nbr_man->GF);
  fq_nmod_mat_init(nbr_man->p_skew, k, k, nbr_man->GF);

  nbr_man->is_skew_init = true;

#ifdef DEBUG
  fq_nmod_quad_decompose(nbr_man->p_std_gram, nbr_man->p_basis, nbr_man->b, nbr_man->GF, true);
#else
  fq_nmod_quad_decompose(nbr_man->p_std_gram, nbr_man->p_basis, nbr_man->b, nbr_man->GF, false);  
#endif // DEBUG

  fq_nmod_mpoly_ctx_init(nbr_man->p_q_std_ctx, QF_RANK, ORD_DEGREVLEX, nbr_man->GF);
  fq_nmod_mpoly_init(nbr_man->p_q_std,nbr_man->p_q_std_ctx);
  fq_nmod_poly_set_fq_nmod_quad(nbr_man->p_q_std, nbr_man->p_std_gram, nbr_man->GF, nbr_man->p_q_std_ctx);

#ifdef DEBUG_LEVEL_FULL
  printf("Performed Witt Decomposition on\n");
  fq_nmod_mat_print_pretty(nbr_man->b,nbr_man->GF);
  printf("\n");
  printf("Resulting gram matrix is \n");
  fq_nmod_mat_print_pretty(nbr_man->p_std_gram,nbr_man->GF);
  printf("\n");
  printf("Resulting basis is \n");
  fq_nmod_mat_print_pretty(nbr_man->p_basis,nbr_man->GF);
  printf("\n");
#endif // DEBUG_LEVEL_FULL

  // Count the rows at the end of the matrix which are exactly zero.
  idx = QF_RANK;
  while ((idx >= 1) && fq_nmod_mat_is_zero_row(nbr_man->p_std_gram,idx-1,nbr_man->GF)) idx--;

  // The dimension of the radical.
  nbr_man->rad_dim = QF_RANK - idx;

  // Determine the dimension of the totally hyperbolic subspace.
  idx = 1;
  while ((idx <= QF_RANK - nbr_man->rad_dim) && fq_nmod_is_zero(fq_nmod_mat_entry(nbr_man->p_std_gram,idx-1,idx-1),nbr_man->GF)) idx++;

  // Dimension of the anistotropic subspace.
  nbr_man->aniso_dim = QF_RANK - nbr_man->rad_dim - idx + 1;

  // The number of hyperbolic planes in the Witt decomposition.
  nbr_man->witt_index = (idx - 1) / 2;

  pivot_data_init(nbr_man->pivots, QF_RANK - nbr_man->rad_dim, nbr_man->aniso_dim, k);
  nbr_man->pivots->pivot_ptr = 0;
  nbr_man->k = k;
  nbr_man->skew_dim = k*(k-1)/2;
  nbr_man->is_done = false;
  nbr_man->pivots->num_params = 0;

  nbr_data_next_isotropic_subspace(nbr_man);

  nmod_mat_init(nbr_man->X, nbr_man->k, QF_RANK, p_int*p_int);
  nmod_mat_init(nbr_man->Z, nbr_man->k, QF_RANK, p_int*p_int);
  nmod_mat_init(nbr_man->U, QF_RANK - 2*nbr_man->k, QF_RANK, p_int*p_int);
  nbr_data_lift_subspace(nbr_man);

  nmod_mat_init(nbr_man->X_skew, nbr_man->k, QF_RANK, p_int*p_int);
  if (!(nbr_man->is_done))
    nmod_mat_set(nbr_man->X_skew, nbr_man->X);
  
#ifdef DEBUG_LEVEL_FULL
  fq_nmod_clear(value, nbr_man->GF);
#endif // DEBUG_LEVEL_FULL
  fmpz_clear(p);
  
  return;
}

void nbr_data_clear(nbr_data_t nbr_man)
{
  nmod_mat_clear(nbr_man->X_skew);
  nmod_mat_clear(nbr_man->X);
  nmod_mat_clear(nbr_man->Z);
  nmod_mat_clear(nbr_man->U);
  if (nbr_man->pivots->is_params_init)
    pivot_data_params_clear(nbr_man->pivots);
  pivot_data_clear(nbr_man->pivots);
  fq_nmod_mpoly_clear(nbr_man->p_q_std,nbr_man->p_q_std_ctx);
  fq_nmod_mpoly_ctx_clear(nbr_man->p_q_std_ctx);
  fq_nmod_mat_clear(nbr_man->p_std_gram, nbr_man->GF);
  fq_nmod_mat_clear(nbr_man->p_basis, nbr_man->GF);
  fq_nmod_mat_clear(nbr_man->p_skew, nbr_man->GF);
  fq_nmod_mat_clear(nbr_man->vec, nbr_man->GF);
  nmod_mat_clear(nbr_man->quot_gram);
  fq_nmod_mat_clear(nbr_man->b,nbr_man->GF);
  fq_nmod_ctx_clear(nbr_man->GF);
  fmpz_clear(nbr_man->disc);
  fmpz_mat_clear(nbr_man->q);
}

#ifdef DEBUG_LEVEL_FULL
static void nbr_data_print_iso_subspace(const nbr_data_t nbr_man)
{
  slong i, j;

  printf("[");
  for (i = 0; i < nbr_man->k; i++) {
    printf("[");
    for (j = 0; j < QF_RANK; j++)
      printf((j == 0) ? "%lu" : " %lu", nbr_man->iso_subspace[i][j]);
    printf("]");
  }
  printf("]");
  return;
}
#endif // DEBUG_LEVEL_FULL

// GCC 11 and later warn wrongly about the reads of the field context in the functions below.
#if defined(__GNUC__) && !defined(__clang__) && (__GNUC__ >= 11)
#pragma GCC diagnostic ignored "-Wstringop-overread"
#endif
void nbr_data_next_isotropic_subspace(nbr_data_t nbr_man)
{
  slong i, j, t, v, e, pos, n, nfv;
  ulong val, term, x;
  ulong params[QF_RANK*QF_RANK];
  bool all_zero;
  fq_nmod_t one;
  nmod_t mod_p;
  pivot_data* piv;
#ifdef DEBUG_LEVEL_FULL
  const char* var_names[10] = {"x1", "x2", "x3", "x4", "x5", "x6", "x7", "x8", "x9", "x10"};
#endif // DEBUG_LEVEL_FULL

  n = fmpz_mat_nrows(nbr_man->q);
  assert(n == fmpz_mat_ncols(nbr_man->q));
  
  if (nbr_man->pivots->num_params == 0) {
    // Move to the next pivot.
    nbr_man->pivots->pivot_ptr++;

    // If we've exceeded the list of pivots, we're done.
    if (nbr_man->pivots->pivot_ptr > nbr_man->pivots->total_len) {
      // Reset the pivot pointer so that we can loop through
      //  the isotropic subspaces again if needed.
      nbr_man->pivots->pivot_ptr = 0;
      nbr_man->is_done = true;
      return;
    }
    // Initialize the new pivot.
    if (nbr_man->pivots->is_params_init)
      pivot_data_params_clear(nbr_man->pivots);
    nbr_data_params_init(nbr_man->pivots, nbr_man);
  }

  assert(nbr_man->pivots->is_params_init);
  
  // Produce the isotropic subspace corresponding to the current
  //  parameters, by evaluating the parametrization at them, the other variables being 0.
  piv = nbr_man->pivots;
  nfv = piv->num_free_vars;
  assert(piv->num_params == nfv);
  assert(nfv <= QF_RANK*QF_RANK);
  nmod_init(&mod_p, FQ_NMOD_CTX_PRIME_UI(nbr_man->GF));
  for (v = 0; v < nfv; v++)
    params[v] = nmod_poly_get_coeff_ui(piv->params[v], 0);
  for (i = 0; i < nbr_man->k; i++) {
    for (j = 0; j < n; j++) {
      val = 0;
      for (t = piv->term_start[i*n+j]; t < piv->term_start[i*n+j+1]; t++) {
	term = piv->term_coeff[t];
	for (v = 0; v < nfv; v++) {
	  x = params[v];
	  for (e = piv->term_exp[t*nfv+v]; e > 0; e--)
	    term = nmod_mul(term, x, mod_p);
	}
	val = nmod_add(val, term, mod_p);
      }
      nbr_man->iso_subspace[i][j] = val;
    }
  }

#ifdef DEBUG_LEVEL_FULL
  printf("params = ");
  for (i = 0; i < nbr_man->pivots->num_params; i++)
    fq_nmod_print_pretty(nbr_man->pivots->params[i], nbr_man->GF);
  printf("\n");
  printf("free vars = ");
  for (i = 0; i < nbr_man->pivots->num_free_vars; i++)
    printf("%ld ", nbr_man->pivots->free_vars[i]);
  printf("\n");
  printf("isotropic_param = ");
  fq_nmod_mpoly_mat_print(nbr_man->pivots->p_isotropic_param, var_names, nbr_man->pivots->R);
  printf("\n");
  printf("isotropic_subspace = ");
  nbr_data_print_iso_subspace(nbr_man);
  printf("\n");
#endif // DEBUG_LEVEL_FULL

  if (nbr_man->pivots->num_free_vars != 0) {
    fq_nmod_init(one, nbr_man->GF);
    fq_nmod_one(one, nbr_man->GF);
    // The current position in the parameterization.
    pos = 0;
    // Terminate loop once we found the next new subspace, or we
    //  hit the end of the list.
    do {
      // Increment position.
      pos++;
      // Manually move to the next element.
      assert(pos <= nbr_man->pivots->num_params);
      fq_nmod_add(nbr_man->pivots->params[pos-1], nbr_man->pivots->params[pos-1], one, nbr_man->GF);
    } while((pos != nbr_man->pivots->num_free_vars) && (fq_nmod_is_zero(nbr_man->pivots->params[pos-1], nbr_man->GF)) );
    fq_nmod_clear(one, nbr_man->GF);
  }

  // If we've hit the end of the list, indicate we need to move on to the
  //  next pivot.
  all_zero = true;
  for (i = 0; i < nbr_man->pivots->num_params; i++)
    if (!fq_nmod_is_zero(nbr_man->pivots->params[i], nbr_man->GF)) {
      all_zero = false;
      break;
    }

  if (all_zero) {
    pivot_data_params_clear(nbr_man->pivots);
  }
  
  return;
}

void nbr_data_params_init(pivot_data_t pivots, const nbr_data_t nbr_man)
{
  slong* pivot;
  slong rank, row, col, remove_idx, remove_size, rows, i, j, c, data_idx, vec_idx, n, num_terms, t;
  ulong* exp;
  fq_nmod_t coeff;
  // Keep a list of non-free variables from which we will determine the
  //  free variables when we are done.
  slong* remove;
  fq_nmod_mpoly_mat_t data;
  // fq_nmod_mpoly_mat_t eval_list;
  fq_nmod_mpoly_struct** eval_list;
  // fq_nmod_mpoly_mat_t vec;
  fq_nmod_mpoly_struct** vec;
  
  fq_nmod_mat_t mat, trans, l;
  fq_nmod_mpoly_t f, g;
  bool appears;

#ifdef DEBUG_LEVEL_FULL
  // TODO - find a better way to do that
  const char* var_names[10] = {"x1","x2","x3","x4","x5","x6","x7","x8","x9","x10"};
#endif // DEBUG_LEVEL_FULL
  
  assert(pivots->pivot_ptr >= 1);

  n = fmpz_mat_nrows(nbr_man->q);
  assert(n == fmpz_mat_ncols(nbr_man->q));
  
  pivot = pivots->pivots[pivots->pivot_ptr-1];
  rank = nbr_man->k * n;

  // Initialize matrix that will determine parameterization.
  fq_nmod_mpoly_ctx_init(pivots->R, rank, ORD_DEGREVLEX, nbr_man->GF);
  /* fq_nmod_mpoly_mat_init(data, 1, rank, pivots->R); */
  /* for (i = 0; i < rank; i++) */
  /*   fq_nmod_mpoly_gen(fq_nmod_mpoly_mat_entry(data,0,i),i,pivots->R); */

  /* fq_nmod_mpoly_mat_init_set_fq_nmod_mpoly_vec(pivots->p_isotropic_param, data, nbr_man->k, n, pivots->R); */

  fq_nmod_mpoly_mat_init(pivots->p_isotropic_param, nbr_man->k, n, pivots->R);
  i = 0;
  for (row = 0; row < nbr_man->k; row++)
    for (col = 0; col < n; col++)
      fq_nmod_mpoly_gen(fq_nmod_mpoly_mat_entry(pivots->p_isotropic_param,row,col),i++,pivots->R);

  // Setup the columns corresponding to the pivots.
  remove_size = (nbr_man->k)*(nbr_man->k);
  for (row = 0; row < nbr_man->k; row++) {
    remove_size += pivot[row];
    if (pivot[row] >= nbr_man->witt_index)
      remove_size += nbr_man->aniso_dim;
  }

  // Determine the number of rows of the matrix that we'll echelonize.
  rows = nbr_man->k * (nbr_man->k + 1) / 2;

  remove_size += rows;
  remove_size += rank; // We fill in only some of these
  
  remove = (slong*)malloc(remove_size*sizeof(slong));
  remove_idx = 0;
  for (row = 0; row < nbr_man->k; row++)
    for (col = 0; col < nbr_man->k; col++) {
      if (row == col)
	fq_nmod_mpoly_one(fq_nmod_mpoly_mat_entry(pivots->p_isotropic_param, row, pivot[col]), pivots->R);
      else
	fq_nmod_mpoly_zero(fq_nmod_mpoly_mat_entry(pivots->p_isotropic_param, row, pivot[col]), pivots->R);
      remove[remove_idx++] = row*n+pivot[col];
    }

  // Clear the rows prior to the pivot positions (but not the radical).
  for (row = 0; row < nbr_man->k; row++)
    for (col = 0; col < pivot[row]; col++) {
      fq_nmod_mpoly_zero(fq_nmod_mpoly_mat_entry(pivots->p_isotropic_param, row, col), pivots->R);
      remove[remove_idx++] = row*n+col;
    }

  // Check if one or more of the anisotropic coordinates need to be zero.
  for (row = 0; row < nbr_man->k; row++) {
    if (pivot[row] >= nbr_man->witt_index) {
      for (col = 0; col < nbr_man->aniso_dim; col++) {
	fq_nmod_mpoly_zero(fq_nmod_mpoly_mat_entry(pivots->p_isotropic_param, row, n-1-nbr_man->rad_dim-col), pivots->R);
	remove[remove_idx++] = (row+1)*n - 1 - nbr_man->rad_dim-col;
      }
    }
  }

  // Here we will save the quadratic polynomials
  fq_nmod_mpoly_mat_init(data, 1, rows, pivots->R);

  // The matrix that we're going to echelonize.
  fq_nmod_mat_init(mat, rows, rank, nbr_man->GF);

  // fq_nmod_mpoly_mat_init(vec, 1, rows*n, pivots->R);
  vec = (fq_nmod_mpoly_struct**)malloc(n*sizeof(fq_nmod_mpoly_struct*));
  for (vec_idx = 0; vec_idx < n; vec_idx++) {
    vec[vec_idx] = (fq_nmod_mpoly_struct*)malloc(sizeof(fq_nmod_mpoly_struct));
    fq_nmod_mpoly_init(vec[vec_idx], pivots->R);
  }
  
  fq_nmod_mat_init(l, 1, rank, nbr_man->GF);
  fq_nmod_mpoly_init(f, pivots->R);

#ifdef DEBUG_LEVEL_FULL
  printf("isotropic_param = \n");
  fq_nmod_mpoly_mat_print(pivots->p_isotropic_param, var_names, pivots->R);
  printf("\n");
#endif // DEBUG_LEVEL_FULL
  
  data_idx = 0;
  row = 0;
  for (i = 0; i < nbr_man->k; i++)
    for (j = i; j < nbr_man->k; j++) {
      // The appropriate vector that we want to be isotropic.
      for (vec_idx = 0; vec_idx < n; vec_idx++) {
	fq_nmod_mpoly_set(vec[vec_idx], fq_nmod_mpoly_mat_entry(pivots->p_isotropic_param,i,vec_idx), pivots->R);
	if (i != j)
	  fq_nmod_mpoly_add(vec[vec_idx],
			    vec[vec_idx], fq_nmod_mpoly_mat_entry(pivots->p_isotropic_param,j,vec_idx), pivots->R);
      }
#ifdef DEBUG_LEVEL_FULL
      printf("Substituting vec = ");
      for (vec_idx = 0; vec_idx < n; vec_idx++) {
	fq_nmod_mpoly_print_pretty(vec[vec_idx], var_names, pivots->R);
	printf(" ");
      }
      printf(" in q_std = ");
      fq_nmod_mpoly_print_pretty(nbr_man->p_q_std, var_names, nbr_man->p_q_std_ctx);
#endif // DEBUG_LEVEL_FULL
      fq_nmod_mpoly_compose_fq_nmod_mpoly(f, nbr_man->p_q_std, vec, nbr_man->p_q_std_ctx, pivots->R);
#ifdef DEBUG_LEVEL_FULL
      printf(" yields f = ");
      fq_nmod_mpoly_print_pretty(f, var_names, pivots->R);
      printf("\n");
#endif // DEBUG_LEVEL_FULL
      // Degree 2 terms are inhomogenous.
      fq_nmod_mpoly_quadratic_part(fq_nmod_mpoly_mat_entry(data,0,data_idx), f, pivots->R);
#ifdef DEBUG_LEVEL_FULL
      printf("Quadratic part = ");
      fq_nmod_mpoly_print_pretty(fq_nmod_mpoly_mat_entry(data,0,data_idx), var_names, pivots->R);
      printf("\n");
#endif // DEBUG_LEVEL_FULL
      fq_nmod_mpoly_neg(fq_nmod_mpoly_mat_entry(data,0,data_idx), fq_nmod_mpoly_mat_entry(data,0,data_idx), pivots->R);
      data_idx++;
      // The other terms are linear
      // so fill in the matrix accordingly.
      fq_nmod_mpoly_linear_part(l, f, pivots->R);
      for (vec_idx = 0; vec_idx < rank; vec_idx++)
	fq_nmod_set(fq_nmod_mat_entry(mat, row, vec_idx), fq_nmod_mat_entry(l, 0, vec_idx), nbr_man->GF);
      // Move on to the next row.
      row++;
      // Silly question. Isn't row == i?
    }

#ifdef DEBUG_LEVEL_FULL
  printf("The matrix before echelon is mat = \n");
  fq_nmod_mat_print_pretty(mat, nbr_man->GF);
  printf("\n");
  printf("The last entry is the quadratic data = \n");
  for (i = 0; i < rows; i++) {
    fq_nmod_mpoly_print_pretty(fq_nmod_mpoly_mat_entry(data,0,i), var_names, pivots->R);
    printf(" ");
  }
  printf("\n");
#endif // DEBUG_LEVEL_FULL

  // Compute the Echelon form of the matrix.
  fq_nmod_mat_init(trans, rows, rows, nbr_man->GF);
  // fq_nmod_mat_rref(mat, trans, nbr_man->GF);
  fq_nmod_mat_rref_trans(mat, trans, nbr_man->GF);

#ifdef DEBUG_LEVEL_FULL
  printf("The matrix after echelon is mat = \n");
  fq_nmod_mat_print_pretty(mat, nbr_man->GF);
  printf("\n");
#endif // DEBUG_LEVEL_FULL

  // The evaluation list for replacing variables with their dependence
  //  relations.

  // fq_nmod_mpoly_mat_init(eval_list, 1, rank, pivots->R);
  eval_list = (fq_nmod_mpoly_struct**)malloc(rank*sizeof(fq_nmod_mpoly_struct*));
  for (i = 0; i < rank; i++) {
    eval_list[i] = (fq_nmod_mpoly_struct*)malloc(sizeof(fq_nmod_mpoly_struct));
    fq_nmod_mpoly_init(eval_list[i], pivots->R);
    fq_nmod_mpoly_gen(eval_list[i],i,pivots->R);
  }

  fq_nmod_mpoly_init(g, pivots->R);
  
  for (i = 0; i < rows; i++) {
    // Find the pivot in the i-th row.
    c = 0;
    while ((c < rank) && (!fq_nmod_is_one(fq_nmod_mat_entry(mat,i,c), nbr_man->GF))) c++;
    // Add this pivot to the list of non-free variables.
    remove[remove_idx++] = c;

    // If the row is entirely zero, skip it.
    if (c >= rank) continue;

    // Build the multinomial for which x_c is dependent.
    fq_nmod_mpoly_zero(f, pivots->R);
    for (j = 0; j < rows; j++) {
      fq_nmod_mpoly_scalar_mul_fq_nmod(g, fq_nmod_mpoly_mat_entry(data,0,j), fq_nmod_mat_entry(trans,i,j), pivots->R);
      fq_nmod_mpoly_add(f, f, g, pivots->R);
    }
    for (j = 0; j < rank; j++) {
      if (j != c) {
	fq_nmod_mpoly_gen(g, j, pivots->R);
	fq_nmod_mpoly_scalar_mul_fq_nmod(g, g, fq_nmod_mat_entry(mat,i,j), pivots->R);
	fq_nmod_mpoly_sub(f, f, g, pivots->R);
      }
    }
    fq_nmod_mpoly_set(eval_list[c], f, pivots->R);
  }

  // The matrix whose rows parameterize all isotropic subspaces.
  for (row = 0; row < fq_nmod_mpoly_mat_nrows(pivots->p_isotropic_param); row++)
    for (col = 0; col < fq_nmod_mpoly_mat_ncols(pivots->p_isotropic_param); col++)
      fq_nmod_mpoly_compose_fq_nmod_mpoly(fq_nmod_mpoly_mat_entry(pivots->p_isotropic_param, row, col),
					  fq_nmod_mpoly_mat_entry(pivots->p_isotropic_param, row, col), eval_list, pivots->R, pivots->R);

#ifdef DEBUG
  // Verify that we didn't screw up somewhere along the line.
#ifdef DEBUG_LEVEL_FULL
  printf("testing parametrization\n");
  printf("p_isotropic_param = \n");
  fq_nmod_mpoly_mat_print(pivots->p_isotropic_param, var_names, pivots->R);
  printf("\n");
#endif // DEBUG_LEVEL_FULL
  for (i = 0; i < nbr_man->k; i++)
    for (j = i; j < nbr_man->k; j++) {
      for (vec_idx = 0; vec_idx < n; vec_idx++) {
	fq_nmod_mpoly_set(vec[vec_idx], fq_nmod_mpoly_mat_entry(pivots->p_isotropic_param,i,vec_idx), pivots->R);
	if (i != j)
	  fq_nmod_mpoly_add(vec[vec_idx],
			    vec[vec_idx], fq_nmod_mpoly_mat_entry(pivots->p_isotropic_param,j,vec_idx), pivots->R);
      }
  
#ifdef DEBUG_LEVEL_FULL
      printf("Substituting vec = ");
      for (vec_idx = 0; vec_idx < n; vec_idx++) {
	fq_nmod_mpoly_print_pretty(vec[vec_idx], var_names, pivots->R);
	printf(" ");
      }
      printf(" in q_std = ");
      fq_nmod_mpoly_print_pretty(nbr_man->p_q_std, var_names, nbr_man->p_q_std_ctx);
#endif // DEBUG_LEVEL_FULL
      
      fq_nmod_mpoly_compose_fq_nmod_mpoly(f, nbr_man->p_q_std, vec, nbr_man->p_q_std_ctx, pivots->R);
#ifdef DEBUG_LEVEL_FULL
      printf(" yields f = ");
      fq_nmod_mpoly_print_pretty(f, var_names, pivots->R);
      printf("\n");
#endif // DEBUG_LEVEL_FULL
      
      assert(fq_nmod_mpoly_is_zero(f,pivots->R));
    }
#endif // DEBUG

  // !! TODO - needs to enlarge remove!!!
  // Determine the free variables.
  for (i = 0; i < rank; i++) {
    appears = false;
    for (row = 0; row < fq_nmod_mpoly_mat_nrows(pivots->p_isotropic_param); row++)
      for (col = 0; col < fq_nmod_mpoly_mat_ncols(pivots->p_isotropic_param); col++)
	if (fq_nmod_mpoly_degree_si(fq_nmod_mpoly_mat_entry(pivots->p_isotropic_param,row,col),i,pivots->R) > 0) {
	  appears = true;
	  break;
	}
    if (!appears)
      remove[remove_idx++] = i;
  }

  if (pivots->is_params_init)
    free(pivots->free_vars);
  pivots->free_vars = (slong*)malloc(rank*sizeof(slong)); // not using all of them
  pivots->params = (fq_nmod_t*)malloc(rank*sizeof(fq_nmod_t));
  pivots->num_free_vars = 0;
  pivots->num_params = 0;
  for (i = 0; i < rank; i++) {
    appears = false;
    for (j = 0; j < remove_idx; j++) {
      if (remove[j] == i) {
	appears = true;
	break;
      }
    }
    if (!appears) {
      pivots->free_vars[pivots->num_free_vars++] = i;
      fq_nmod_init(pivots->params[pivots->num_params],nbr_man->GF);
      fq_nmod_zero(pivots->params[pivots->num_params++], nbr_man->GF);
    }
  }

  // Keep the terms of the parametrization in the free variables, as the other variables are set to 0.
  pivots->term_start = (slong*)malloc((rank+1)*sizeof(slong));
  num_terms = 0;
  for (i = 0; i < rank; i++)
    num_terms += fq_nmod_mpoly_length(fq_nmod_mpoly_mat_entry(pivots->p_isotropic_param, i / n, i % n), pivots->R);
  pivots->term_coeff = (ulong*)malloc(num_terms*sizeof(ulong));
  pivots->term_exp = (ulong*)malloc((num_terms*(pivots->num_free_vars)+1)*sizeof(ulong));
  exp = (ulong*)malloc(rank*sizeof(ulong));
  fq_nmod_init(coeff, nbr_man->GF);
  num_terms = 0;
  for (i = 0; i < rank; i++) {
    pivots->term_start[i] = num_terms;
    for (t = 0; t < fq_nmod_mpoly_length(fq_nmod_mpoly_mat_entry(pivots->p_isotropic_param, i / n, i % n), pivots->R); t++) {
      fq_nmod_mpoly_get_term_exp_ui(exp, fq_nmod_mpoly_mat_entry(pivots->p_isotropic_param, i / n, i % n), t, pivots->R);
      fq_nmod_mpoly_get_term_coeff_fq_nmod(coeff, fq_nmod_mpoly_mat_entry(pivots->p_isotropic_param, i / n, i % n), t, pivots->R);
      appears = false;
      for (j = 0, c = 0; j < rank; j++) {
	if ((c < pivots->num_free_vars) && (pivots->free_vars[c] == j))
	  pivots->term_exp[num_terms*(pivots->num_free_vars) + c++] = exp[j];
	else if (exp[j] != 0)
	  appears = true;
      }
      if (appears) continue;
      pivots->term_coeff[num_terms++] = nmod_poly_get_coeff_ui(coeff, 0);
    }
  }
  pivots->term_start[rank] = num_terms;
  fq_nmod_clear(coeff, nbr_man->GF);
  free(exp);

  pivots->is_params_init = true;
  
  for (i = 0; i < rank; i++) {
    fq_nmod_mpoly_clear(eval_list[i], pivots->R);
    free(eval_list[i]);
  }
  
  free(eval_list);
  
  fq_nmod_mpoly_clear(g, pivots->R);

  fq_nmod_mat_clear(trans, nbr_man->GF);
  
  fq_nmod_mat_clear(l, nbr_man->GF);
  fq_nmod_mpoly_clear(f, pivots->R);

  for (i = 0; i < n; i++) {
    fq_nmod_mpoly_clear(vec[i], pivots->R);
    free(vec[i]);
  }
  free(vec);
  
  fq_nmod_mat_clear(mat,nbr_man->GF);
    
  free(remove);

  fq_nmod_mpoly_mat_clear(data, pivots->R);
  
  return;
}

/* The gram matrix B q B^t modulo mod.n of the first n rows of B, for B and q reduced modulo mod.n:
   it is the same residue modulo mod.n for any order of the operations. */
static void gram_mod(ulong gram[QF_RANK][QF_RANK], ulong B[QF_RANK][QF_RANK], const nmod_mat_t q, slong n, nmod_t mod)
{
  ulong Bq[QF_RANK][QF_RANK];
  ulong sum;
  slong i, j, l;

  for (i = 0; i < n; i++)
    for (j = 0; j < n; j++) {
      sum = 0;
      for (l = 0; l < n; l++)
	sum = nmod_add(sum, nmod_mul(B[i][l], nmod_mat_entry(q, l, j), mod), mod);
      Bq[i][j] = sum;
    }

  for (i = 0; i < n; i++)
    for (j = 0; j < n; j++) {
      sum = 0;
      for (l = 0; l < n; l++)
	sum = nmod_add(sum, nmod_mul(Bq[i][l], B[j][l], mod), mod);
      gram[i][j] = sum;
    }

  return;
}

/* The gram matrix B q B^t of the first n rows of B over the integers, each entry truncated to a word. */
static void gram_exact(ulong gram[QF_RANK][QF_RANK], ulong B[QF_RANK][QF_RANK], const fmpz_mat_t q, slong n)
{
  fmpz_mat_t B_fmpz, Bq, B_t, gram_fmpz;
  slong i, j;

  fmpz_mat_init(B_fmpz, n, n);
  fmpz_mat_init(gram_fmpz, n, n);
  fmpz_mat_init(Bq, n, n);
  fmpz_mat_init(B_t, n, n);

  for (i = 0; i < n; i++)
    for (j = 0; j < n; j++)
      fmpz_set_si(fmpz_mat_entry(B_fmpz,i,j), B[i][j]);

  fmpz_mat_mul(Bq, B_fmpz, q);
  fmpz_mat_transpose(B_t, B_fmpz);
  fmpz_mat_mul(gram_fmpz, Bq, B_t);

  for (i = 0; i < n; i++)
    for (j = 0; j < n; j++)
      gram[i][j] = fmpz_get_si(fmpz_mat_entry(gram_fmpz,i,j));

  fmpz_mat_clear(B_t);
  fmpz_mat_clear(Bq);
  fmpz_mat_clear(B_fmpz);
  fmpz_mat_clear(gram_fmpz);
  return;
}

#ifdef DEBUG_LEVEL_FULL
static void print_rows(ulong M[QF_RANK][QF_RANK], slong rows, slong cols)
{
  slong i, j;

  printf("[");
  for (i = 0; i < rows; i++) {
    printf("[");
    for (j = 0; j < cols; j++)
      printf((j == 0) ? "%lu" : " %lu", M[i][j]);
    printf("]");
  }
  printf("]");
  return;
}
#endif // DEBUG_LEVEL_FULL

void nbr_data_lift_subspace(nbr_data_t nbr_man)
{
  slong p;
  slong* pivots;
  slong paired[QF_RANK];
  slong j = 0;
  slong i, l, u_idx, n;
  slong h_dim, delta, a, half, gram2, scalar;
  bool excluded[QF_RANK];
  // The basis modulo p, and the coordinates, gram matrix and lifts modulo p^2.
  ulong basis[QF_RANK][QF_RANK];
  ulong B[QF_RANK][QF_RANK], gram[QF_RANK][QF_RANK], X_new[QF_RANK][QF_RANK], Z_new[QF_RANK][QF_RANK];
  nmod_t mod_p, mod_pp;

#ifdef DEBUG
  ulong temp[QF_RANK][QF_RANK];
#endif // DEBUG

#ifdef DEBUG_LEVEL_FULL
  slong num_pivots;
#endif // DEBUG_LEVEL_FULL
  
  if (nbr_man->is_done) return;

  n = fmpz_mat_nrows(nbr_man->q);
  assert(n == fmpz_mat_ncols(nbr_man->q));
  assert(n <= QF_RANK);
  
  p = (slong)FQ_NMOD_CTX_PRIME_UI(nbr_man->GF);
  nmod_init(&mod_p, p);
  nmod_init(&mod_pp, p*p);

  assert(nbr_man->pivots->pivot_ptr >= 1);

  // Get the pivots for the bases of the isotropic subspaces.
  pivots = nbr_man->pivots->pivots[nbr_man->pivots->pivot_ptr-1];

#ifdef DEBUG_LEVEL_FULL
#if defined(__GNUC__) && !defined(__clang__) && (__GNUC__ >= 11)
#pragma GCC diagnostic ignored "-Wstringop-overread"
#endif
  num_pivots = nbr_man->pivots->pivot_lens[nbr_man->pivots->pivot_ptr-1];
  printf("before lifting, p_basis is \n");
  fq_nmod_mat_print_pretty(nbr_man->p_basis, nbr_man->GF);
  printf("\n");
  printf("iso_subspace is \n");
  nbr_data_print_iso_subspace(nbr_man);
  printf("\n");
  printf("pivots = ");
  for (i = 0; i < num_pivots; i++)
    printf("%ld", pivots[i]);
  printf("\n");
#endif // DEBUG_LEVEL_FULL

  // Set up the correct basis vectors: add to the column of each pivot the columns after it, with the
  // coefficients of the isotropic subspace.
  for (i = 0; i < n; i++)
    for (j = 0; j < n; j++)
      basis[i][j] = nmod_poly_get_coeff_ui(fq_nmod_mat_entry(nbr_man->p_basis,i,j),0);
  for (i = 0; i < nbr_man->k; i++)
    for (j = pivots[i] + 1; j < n; j++)
      for (l = 0; l < n; l++)
	basis[l][pivots[i]] = nmod_add(basis[l][pivots[i]], nmod_mul(basis[l][j], nbr_man->iso_subspace[i][j], mod_p), mod_p);
  
#ifdef DEBUG_LEVEL_FULL
  printf("the correct basis vectors are \n");
  print_rows(basis, n, n);
  printf("\n");
#endif // DEBUG_LEVEL_FULL

  // Our target isotropic subspace modulo p is in the columns at the pivots, the hyperbolic complement
  // in the columns paired with them, and the remaining basis vectors in the other columns.
  h_dim = 2 * nbr_man->witt_index;
  for (i = 0 ; i < nbr_man->k; i++)
    paired[i] = h_dim - 1 - pivots[nbr_man->k-1-i];

  for (i = 0; i < n; i++)
    excluded[i] = true;
  for (i = 0; i < nbr_man->k; i++) {
    excluded[pivots[i]] = false;
    excluded[paired[i]] = false;
  }

  // Convert to coordinates modulo p^2.
  // Build the coordinate matrix.
  // !! TODO - the mod p is not necessary, good for debugging
  for (i = 0; i < nbr_man->k; i++)
    for (j = 0; j < n; j++) {
      B[i][j] = nmod_mat_entry(nbr_man->X,i,j) = basis[j][pivots[i]] % p;
    }

  for (i = 0; i < nbr_man->k; i++)
    for (j = 0; j < n; j++)
       B[nbr_man->k+i][j] =
	 nmod_mat_entry(nbr_man->Z,i,j) = basis[j][paired[i]] % p;

  u_idx = 0;
  for (i = 0; i < n; i++)
    if (excluded[i]) {
      for (j = 0; j < n; j++)
	B[2*nbr_man->k+u_idx][j] =
	  nmod_mat_entry(nbr_man->U,u_idx,j) = basis[j][i] % p;
      u_idx++;
    }
  assert(u_idx == n-2*nbr_man->k);

#ifdef DEBUG_LEVEL_FULL
  printf("X = ");
  nmod_mat_print(nbr_man->X);
  printf("Z = ");
  nmod_mat_print(nbr_man->Z);
  printf("U = ");
  nmod_mat_print(nbr_man->U);
#endif // DEBUG_LEVEL_FULL

  // Compute the Gram matrix of the subspace with respect to the spaces
  //  we will perform the following computations upon.

  gram_mod(gram, B, nbr_man->quot_gram, n, mod_pp);

  // Lift Z so that it is in a hyperbolic pair with X modulo p^2.
  for (i = 0; i < nbr_man->k; i++) {
    for (j = 0; j < n; j++)
      Z_new[i][j] = nmod_mat_entry(nbr_man->Z,i,j);
    for (j = 0; j < nbr_man->k; j++) {
      delta = (i == j) ? 1 : 0;
      // we split the operation due to signed type issues
      a = gram[nbr_man->k-j-1][i + nbr_man->k];
      // a nonnegative value with the same residue mod p*p
      // !!! TODO - we might be able to get rid of that
      a = (a / (p*p) + 1)*p*p-a+delta;
      if (a >= (p*p))
	a -= p*p;
      for (l = 0; l < n; l++)
        Z_new[i][l] += a * nmod_mat_entry(nbr_man->Z,j,l);
    }
  }

  for (i = 0; i < nbr_man->k; i++)
    for (j = 0; j < n; j++)
      nmod_mat_entry(nbr_man->Z,i,j) = Z_new[i][j] % (p*p);

#ifdef DEBUG_LEVEL_FULL
  printf("after setting <X,Z> = 1\n");
  printf("Z = ");
  nmod_mat_print(nbr_man->Z);
#endif // DEBUG_LEVEL_FULL

#ifdef DEBUG
  // Verify that X and Z form a hyperbolic pair.
  // Compute the Gram matrix thusfar.
  for (i = 0; i < nbr_man->k; i++)
    for (j = 0; j < n; j++)
      B[nbr_man->k+i][j] = nmod_mat_entry(nbr_man->Z,i,j);

  gram_mod(temp, B, nbr_man->quot_gram, n, mod_pp);
  for (i = 0; i < nbr_man->k; i++)
    for (j = 0; j < nbr_man->k; j++)
      // This is beacuse negative % is negative
      assert((temp[i][nbr_man->k+j] - ((i+j == nbr_man->k-1) ? 1 : 0)) % (p*p) == 0);
#endif // DEBUG

  if (p == 2) {
    for (i = 0; i < nbr_man->k; i++)
      for (j = 0; j < n; j++)
	B[nbr_man->k+i][j] = nmod_mat_entry(nbr_man->Z,i,j);
    gram_exact(gram, B, nbr_man->q, n);
  }
  // Lift X so that it is isotropic modulo p^2.
  half = (p*p + 1)/2;
  for (i = 0; i < nbr_man->k; i++) {
    for (l = 0; l < n; l++)
      X_new[i][l] = nmod_mat_entry(nbr_man->X,i,l);
    gram2 = gram[i][i];
    gram2 = gram2/2 + (((gram[i][i] % 2) == 0) ? 0 : half);
    for (j = nbr_man->k-1-i; j < nbr_man->k; j++) {
      scalar = (i+j == nbr_man->k-1) ? gram2 : gram[i][nbr_man->k-1-j];
      scalar = (scalar / (p*p) + 1)*p*p-scalar;
      if (scalar >= p*p)
	scalar -= p*p;
      for (l = 0; l < n; l++)
	X_new[i][l] += scalar * nmod_mat_entry(nbr_man->Z, j, l);
    }
  }

  // we are reducing to keep the sizes small
  for (i = 0; i < nbr_man->k; i++)
    for (j = 0; j < n; j++)
      nmod_mat_entry(nbr_man->X,i,j) = X_new[i][j] % (p*p);
  
#ifdef DEBUG_LEVEL_FULL
  printf("after setting <X,X> = 0\n");
  printf("X = ");
  nmod_mat_print(nbr_man->X);
#endif // DEBUG_LEVEL_FULL

#ifdef DEBUG
  // Verify that X is isotropic modulo p^2.
  for (i = 0; i < nbr_man->k; i++)
    for (j = 0; j < n; j++)
      B[i][j] = nmod_mat_entry(nbr_man->X,i,j);

  // The Gram matrix on this basis.
  gram_mod(temp, B, nbr_man->quot_gram, n, mod_pp);

  // Verify all is well.
  for ( i = 0; i < nbr_man->k; i++)
    for ( j = 0; j < nbr_man->k; j++)
      assert(temp[i][j] % (p*p) == 0);

#endif // DEBUG

  // Lift Z so that it is isotropic modulo p^2.
  for (i = 0; i < nbr_man->k; i++) {
    for (l = 0; l < n; l++)
      Z_new[i][l] = nmod_mat_entry(nbr_man->Z, i, l);
    for (j = nbr_man->k-1-i; j < nbr_man->k; j++) {
      scalar = gram[nbr_man->k+i][2*nbr_man->k-1-j];
      if (i + j == nbr_man->k-1)
	scalar = (scalar/2) + (((scalar % 2) == 0) ? 0 : half);
      scalar = (scalar / (p*p) + 1)*p*p-scalar;
      if (scalar >= p*p)
	scalar -= p*p;
      for (l = 0; l < n; l++)
	Z_new[i][l] += scalar * nmod_mat_entry(nbr_man->X,j,l);
    }
  }

  for (i = 0; i < nbr_man->k; i++)
    for (j = 0; j < n; j++)
      nmod_mat_entry(nbr_man->Z,i,j) = Z_new[i][j] % (p*p);

#ifdef DEBUG_LEVEL_FULL
  printf("after setting <Z,Z> = 0\n");
  printf("Z = ");
  nmod_mat_print(nbr_man->Z);
#endif // DEBUG_LEVEL_FULL

#ifdef DEBUG
  // Verify that Z is isotropic modulo p^2.
  for (i = 0; i < nbr_man->k; i++)
    for (j = 0; j < n; j++)
      B[nbr_man->k+i][j] = nmod_mat_entry(nbr_man->Z,i,j);

  // The Gram matrix on this basis.
  gram_mod(temp, B, nbr_man->quot_gram, n, mod_pp);

  // Verify all is well.
  for ( i = 0; i < nbr_man->k; i++)
    for ( j = 0; j < nbr_man->k; j++)
      assert(temp[nbr_man->k+i][nbr_man->k+j] % (p*p) == 0);

#endif // DEBUG

  // The Gram matrix thusfar.
  for (i = 0; i < nbr_man->k; i++)
    for (j = 0; j < n; j++)
      B[i][j] = nmod_mat_entry(nbr_man->X,i,j);
  
  for (i = 0; i < nbr_man->k; i++)
    for (j = 0; j < n; j++)
      B[nbr_man->k + i][j] = nmod_mat_entry(nbr_man->Z,i,j);

  gram_mod(gram, B, nbr_man->quot_gram, n, mod_pp);

  // Make U orthogonal to X+Z.
  for (i = 0; i < nbr_man->k; i++)
    for (j = 0; j < n - 2*nbr_man->k; j++) {
      // Clear components corresponding to X.
      scalar = gram[2*nbr_man->k-1-i][2*nbr_man->k+j];
      scalar = (scalar / (p*p) + 1)*p*p-scalar;
      if (scalar >= p*p)
	scalar -= p*p;
      for (l = 0; l < n; l++)
	nmod_mat_entry(nbr_man->U,j,l) += scalar * nmod_mat_entry(nbr_man->X,i,l);

      // Clear components corresponding to Z.
      scalar = gram[nbr_man->k-1-i][2*nbr_man->k+j];
      scalar = (scalar / (p*p) + 1)*p*p-scalar;
      if (scalar >= p*p)
	scalar -= p*p;
      for (l = 0; l < n; l++)
	nmod_mat_entry(nbr_man->U,j,l) += scalar * nmod_mat_entry(nbr_man->Z,i,l);
    }

  // make sure that all the entries of U are between 0 and p^2
  for (i = 0; i < n - 2*nbr_man->k; i++)
    for (j = 0; j < n; j++)
      nmod_mat_entry(nbr_man->U,i,j) = nmod_mat_entry(nbr_man->U,i,j) % (p*p);

#ifdef DEBUG_LEVEL_FULL
  printf("after setting <U,X+Z> = 0\n");
  printf("U = ");
  nmod_mat_print(nbr_man->U);
#endif // DEBUG_LEVEL_FULL

#ifdef DEBUG
  // Verify that U is now orthogonal to X+Z.
  for (i = 0; i < n-2*nbr_man->k; i++)
    for (j = 0; j < n; j++)
      B[2*nbr_man->k+i][j] = nmod_mat_entry(nbr_man->U,i,j);

  // The Gram matrix on this basis.
  gram_mod(temp, B, nbr_man->quot_gram, n, mod_pp);

  // Verify all is well.
  for ( i = 0; i < 2*nbr_man->k; i++)
    for ( j = 2*nbr_man->k; j < n; j++)
      assert(temp[i][j] % (p*p) == 0);
#endif // DEBUG

  return;
}

void nbr_data_update_skew_matrix(nbr_data_t nbr_man, slong* row, slong* col)
{
  bool done;
  fq_nmod_t one;

  fq_nmod_init(one, nbr_man->GF);
  fq_nmod_one(one, nbr_man->GF);

#ifdef DEBUG_LEVEL_FULL
  printf("skew_matrix is: \n");
  fq_nmod_mat_print_pretty(nbr_man->p_skew, nbr_man->GF);
  printf("\n");
  printf("Updating row = %ld, col = %ld..\n", *row, *col);
#endif // DEBUG_LEVEL_FULL
  
  do {
    // Flag for determining whether we are done updating
    //  the skew matrix.
    done = true;
     
    // Increment value of the (row,col) position.
    fq_nmod_add(fq_nmod_mat_entry(nbr_man->p_skew,*row,*col), fq_nmod_mat_entry(nbr_man->p_skew,*row,*col), one, nbr_man->GF);
      
    // Update the coefficient of the skew matrix reflected
    //  across the anti-diagonal.
    fq_nmod_set(fq_nmod_mat_entry(nbr_man->p_skew, nbr_man->k-1-(*col), nbr_man->k-1-(*row)),
		fq_nmod_mat_entry(nbr_man->p_skew, *row, *col), nbr_man->GF);
    fq_nmod_neg(fq_nmod_mat_entry(nbr_man->p_skew, nbr_man->k-1-(*col), nbr_man->k-1-(*row)),
		fq_nmod_mat_entry(nbr_man->p_skew, nbr_man->k-1-(*col), nbr_man->k-1-(*row)), nbr_man->GF);
      
    // If we've rolled over, move on to the next position.
    if (fq_nmod_is_zero(fq_nmod_mat_entry(nbr_man->p_skew,*row,*col),nbr_man->GF)) {
      // The next column of our skew matrix.
      (*col)++;
      // Are we at the end of the column?
      if ((*row)+(*col) == nbr_man->k-1) {
	// Yes. Move to the next row.
	(*row)++;
	// And reset the column.
	*col = 0;
      }
      // Indicate we should repeat another iteration.
      done = false;
    }
  } while ((!done) && ((*row)+(*col) != nbr_man->k-1));

#ifdef DEBUG_LEVEL_FULL
  printf("skew_matrix is now: \n");
  fq_nmod_mat_print_pretty(nbr_man->p_skew, nbr_man->GF);
  printf("\n");
  printf("Updated row = %ld, col = %ld..\n", *row, *col);
#endif // DEBUG_LEVEL_FULL
  
  fq_nmod_clear(one, nbr_man->GF);
  return;
}

void nbr_data_update_skew_space(nbr_data_t nbr_man)
{
  slong i,j,l,n;
  slong p, val;
#ifdef DEBUG
  fmpz_mat_t B, temp, B_t, Bq;
#endif // DEBUG
  
  assert(nmod_mat_nrows(nbr_man->X) == nbr_man->k);
  assert(nmod_mat_nrows(nbr_man->Z) == nbr_man->k);
  assert(nbr_man->is_skew_init);

#ifdef DEBUG_LEVEL_FULL
  printf("X = ");
  nmod_mat_print(nbr_man->X);
  printf("Z = ");
  nmod_mat_print(nbr_man->Z);
  printf("skew = ");
  fq_nmod_mat_print(nbr_man->p_skew, nbr_man->GF);
#endif // DEBUG_LEVEL_FULL

  n = fmpz_mat_nrows(nbr_man->q);
  assert(n == fmpz_mat_ncols(nbr_man->q));
  
  p = (slong)FQ_NMOD_CTX_PRIME_UI(nbr_man->GF);
  // Update the skew space.
  for (i = 0; i < nbr_man->k; i++) {
    for (l = 0; l < n; l++)
      nmod_mat_entry(nbr_man->X_skew, i, l) = nmod_mat_entry(nbr_man->X, i, l);
    for (j = 0; j < nbr_man->k; j++) {
      val = nmod_poly_get_coeff_ui(fq_nmod_mat_entry(nbr_man->p_skew,i,j),0);
      for (l = 0; l < n; l++)
	nmod_mat_entry(nbr_man->X_skew,i,l) += p * val * nmod_mat_entry(nbr_man->Z,j,l);
    }
    for (l = 0; l < n; l++)
      nmod_mat_entry(nbr_man->X_skew, i, l) %= (p*p);
  }

#ifdef DEBUG_LEVEL_FULL
  printf("X_skew = ");
  nmod_mat_print(nbr_man->X_skew);
#endif // DEBUG_LEVEL_FULL

#ifdef DEBUG
  fmpz_mat_init(B, n, n);
  fmpz_mat_init(B_t, n, n);
  fmpz_mat_init(Bq, n, n);
  fmpz_mat_init(temp, n, n);

  // Verify that X_skew is isotropic modulo p^2.
  for (i = 0; i < nbr_man->k; i++)
    for (j = 0; j < n; j++)
      fmpz_set_si(fmpz_mat_entry(B,i,j),nmod_mat_entry(nbr_man->X_skew, i, j));

  fmpz_mat_transpose(B_t, B);
  fmpz_mat_mul(Bq, B, nbr_man->q);
  // The Gram matrix on this basis.
  fmpz_mat_mul(temp, Bq, B_t);
  
  // Verify all is well.
  for (i = 0; i < nbr_man->k; i++)
    for (j = 0; j < nbr_man->k; j++)
      assert(fmpz_get_si(fmpz_mat_entry(temp,i,j)) % (p*p) == 0);

  fmpz_mat_clear(B);
  fmpz_mat_clear(B_t);
  fmpz_mat_clear(Bq);
  fmpz_mat_clear(temp);
#endif // DEBUG
  
  return;
}

void nbr_data_get_next_neighbor(nbr_data_t nbr_man)
{
  slong row, col;

  // The starting position of the skew vector to update.
  row = 0;
  col = 0;
  // Update the skew matrix (only for k >= 2).
  if (nbr_man->skew_dim != 0) {
    nbr_data_update_skew_matrix(nbr_man, &row, &col);
  }

  // If we haven't rolled over, update the skew space and return...
  if (row + col < nbr_man->k-1) {
    nbr_data_update_skew_space(nbr_man);
    return;
  }

  // ...otherwise, get the next isotropic subspace modulo p.
  nbr_data_next_isotropic_subspace(nbr_man);

  // Lift the subspace if we haven't reached the end of the list.
  if (!(nbr_man->is_done)) {
    nbr_data_lift_subspace(nbr_man);
    nmod_mat_set(nbr_man->X_skew, nbr_man->X);
  }
  
  return;
}

/* s^t g s / scale^2 in words, for a gram matrix g and an isometry s of rank 5 with entries below 2^31 in
   absolute value: the products are then below 2^127. Returns false, with res not set, when it does not
   apply, the division is not exact, or an entry of the result does not fit in a word. */
static bool quad_transform_small(slong res[QF_RANK][QF_RANK], const slong g[QF_RANK][QF_RANK],
				 const slong s[QF_RANK][QF_RANK], slong scale)
{
  slong out[QF_RANK][QF_RANK];
  __int128 sg[QF_RANK][QF_RANK], t;
  slong i, j, k, max_g, max_s;
  const slong bound = ((slong)1) << 31;

  if (scale == 0)
    return false;
  max_g = max_s = 0;
  for (i = 0; i < QF_RANK; i++)
    for (j = 0; j < QF_RANK; j++) {
      if ((g[i][j] >= bound) || (g[i][j] <= -bound) || (s[i][j] >= bound) || (s[i][j] <= -bound))
	return false;
      if ((g[i][j] > max_g) || (-g[i][j] > max_g))
	max_g = (g[i][j] < 0) ? -g[i][j] : g[i][j];
      if ((s[i][j] > max_s) || (-s[i][j] > max_s))
	max_s = (s[i][j] < 0) ? -s[i][j] : s[i][j];
    }
  // the same in words when the sums 25 max_s^2 max_g of the second product, and scale^2, are below 2^62
  if (((__int128)25 * max_s * max_s * max_g < ((__int128)1 << 62)) && ((__int128)scale * scale < ((__int128)1 << 62))) {
    slong sg64[QF_RANK][QF_RANK], t64, sc2 = scale * scale;
    for (i = 0; i < QF_RANK; i++)
      for (j = 0; j < QF_RANK; j++) {
	t64 = 0;
	for (k = 0; k < QF_RANK; k++)
	  t64 += s[k][i] * g[k][j];
	sg64[i][j] = t64;
      }
    for (i = 0; i < QF_RANK; i++)
      for (j = 0; j < QF_RANK; j++) {
	t64 = 0;
	for (k = 0; k < QF_RANK; k++)
	  t64 += sg64[i][k] * s[k][j];
	if (t64 % sc2 != 0)
	  return false;
	out[i][j] = t64 / sc2;
      }
    for (i = 0; i < QF_RANK; i++)
      for (j = 0; j < QF_RANK; j++)
	res[i][j] = out[i][j];
    return true;
  }
  // s^t g, with entries below 5 * 2^62
  for (i = 0; i < QF_RANK; i++)
    for (j = 0; j < QF_RANK; j++) {
      t = 0;
      for (k = 0; k < QF_RANK; k++)
	t += (__int128)s[k][i] * g[k][j];
      sg[i][j] = t;
    }
  // (s^t g) s / scale^2, from sums below 25 * 2^93
  for (i = 0; i < QF_RANK; i++)
    for (j = 0; j < QF_RANK; j++) {
      t = 0;
      for (k = 0; k < QF_RANK; k++)
	t += sg[i][k] * s[k][j];
      // the division is exact, as in fmpz_mat_scalar_divexact_si; otherwise the big integers decide
      if (t % ((__int128)scale * scale) != 0)
	return false;
      t /= (__int128)scale * scale;
      if ((t > (__int128)WORD_MAX) || (t < (__int128)WORD_MIN))
	return false;
      out[i][j] = (slong)t;
    }
  for (i = 0; i < QF_RANK; i++)
    for (j = 0; j < QF_RANK; j++)
      res[i][j] = out[i][j];

  return true;
}

/* fmpz_quad_transform in words (quad_transform_small). Returns false, with new_gram not set, when it
   does not apply. */
static bool fmpz_quad_transform_word(fmpz_mat_t new_gram, const fmpz_mat_t gram, const fmpz_mat_t isom, slong scale)
{
  slong g[QF_RANK][QF_RANK], s[QF_RANK][QF_RANK], res[QF_RANK][QF_RANK];
  slong i, j;

  if ((fmpz_mat_nrows(gram) != QF_RANK) || (fmpz_mat_ncols(gram) != QF_RANK) ||
      (fmpz_mat_nrows(isom) != QF_RANK) || (fmpz_mat_ncols(isom) != QF_RANK))
    return false;
  for (i = 0; i < QF_RANK; i++)
    for (j = 0; j < QF_RANK; j++) {
      if (!fmpz_fits_si(fmpz_mat_entry(gram, i, j)) || !fmpz_fits_si(fmpz_mat_entry(isom, i, j)))
	return false;
      g[i][j] = fmpz_get_si(fmpz_mat_entry(gram, i, j));
      s[i][j] = fmpz_get_si(fmpz_mat_entry(isom, i, j));
    }
  if (!quad_transform_small(res, (const slong (*)[QF_RANK])g, (const slong (*)[QF_RANK])s, scale))
    return false;
  for (i = 0; i < QF_RANK; i++)
    for (j = 0; j < QF_RANK; j++)
      fmpz_set_si(fmpz_mat_entry(new_gram, i, j), res[i][j]);

  return true;
}

void fmpz_quad_transform(fmpz_mat_t new_gram, const fmpz_mat_t gram, const fmpz_mat_t isom, slong scale)
{
  fmpz_mat_t isom_gram, isom_t;
  slong n;

  n = fmpz_mat_nrows(gram);
  assert(n == fmpz_mat_ncols(gram));

  if (fmpz_quad_transform_word(new_gram, gram, isom, scale)) {
#ifdef DEBUG
    fmpz_mat_t check;
    fmpz_mat_init(check, n, n);
    fmpz_mat_init(isom_gram, n, n);
    fmpz_mat_init(isom_t, n, n);
    fmpz_mat_transpose(isom_t, isom);
    fmpz_mat_mul(isom_gram, isom_t, gram);
    fmpz_mat_mul(check, isom_gram, isom);
    fmpz_mat_scalar_divexact_si(check, check, scale*scale);
    assert(fmpz_mat_equal(check, new_gram));
    fmpz_mat_clear(check);
    fmpz_mat_clear(isom_gram);
    fmpz_mat_clear(isom_t);
#endif // DEBUG
    return;
  }
  
  fmpz_mat_init(isom_gram, n, n);
  fmpz_mat_init(isom_t, n, n);
  
  fmpz_mat_transpose(isom_t, isom);
  //  fmpz_mat_mul(isom_gram, isom, gram);
  // fmpz_mat_mul(new_gram, isom_gram, isom_t);
  fmpz_mat_mul(isom_gram, isom_t, gram);
  fmpz_mat_mul(new_gram, isom_gram, isom);

  fmpz_mat_scalar_divexact_si(new_gram, new_gram, scale*scale);
  
  fmpz_mat_clear(isom_gram);
  fmpz_mat_clear(isom_t);
  
  return;
}
// The Hermite form of the rows of s together with d times the identity, with big integers.
static void fmpz_mat_hermite_form_fmpz(fmpz_mat_t H, const fmpz_mat_t s, slong d)
{
  slong row, pivot, col, j, n;
  fmpz_t a,b,x,y,g,q,q_a,q_b, prod1, prod2, scalar;
  fmpz_mat_t g_h_prime, b_primes;

  fmpz_init(a);
  fmpz_init(b);
  fmpz_init(x);
  fmpz_init(y);
  fmpz_init(g);
  fmpz_init(q);
  fmpz_init(q_a);
  fmpz_init(q_b);
  fmpz_init(prod1);
  fmpz_init(prod2);
  fmpz_init(scalar);

  n = fmpz_mat_nrows(s);
  assert(n == fmpz_mat_ncols(s));
  
  fmpz_mat_init(g_h_prime, 1, n);
  fmpz_mat_init(b_primes, 1, n);
  
  fmpz_mat_one(H);
  fmpz_mat_scalar_mul_si(H, H, d);
  for (row = 0; row < n; row++) {
    for (col = 0; col < n; col++) {
      fmpz_set(fmpz_mat_entry(b_primes,0,col), fmpz_mat_entry(s, row, col));
    }
    // Here we compute the HNF of H and this row and store it in H
    for (pivot = 0; pivot < n; pivot++) {
      fmpz_set(a,fmpz_mat_entry(H,pivot,pivot));
      fmpz_set(b,fmpz_mat_entry(b_primes,0,pivot));
      fmpz_xgcd(g, x, y, a, b);
      fmpz_divexact(q_a, a, g);
      fmpz_divexact(q_b, b, g);
      for (col = 0; col < n; col++) {
	fmpz_mul(prod1, x, fmpz_mat_entry(H, pivot, col));
	fmpz_mul(prod2, y, fmpz_mat_entry(b_primes, 0, col));
	fmpz_add(fmpz_mat_entry(g_h_prime,0,col),prod1,prod2);
      }
      for (col = 0; col < n; col++) {
	fmpz_mul(prod1, q_a, fmpz_mat_entry(b_primes, 0, col));
	fmpz_mul(prod2, q_b, fmpz_mat_entry(H, pivot, col));
	fmpz_sub(fmpz_mat_entry(b_primes,0,col),prod1,prod2);
      }
      for (j = pivot; j < n; j++) {
	// !! TODO - check if this should be divexact
	fmpz_tdiv_q(scalar, fmpz_mat_entry(b_primes, 0, j), fmpz_mat_entry(H, j, j));
	for (col = 0; col < n; col++) {
	  fmpz_mul(prod1, scalar, fmpz_mat_entry(H,j,col));
	  fmpz_sub(fmpz_mat_entry(b_primes,0,col), fmpz_mat_entry(b_primes,0,col), prod1);
	}
      }
      for (col = 0; col < n; col++)
	fmpz_set(fmpz_mat_entry(H, pivot, col), fmpz_mat_entry(g_h_prime,0,col));
    }
    for (pivot = n-1; pivot > 0; pivot--) {
      for (col = pivot; col < n; col++) {
	fmpz_tdiv_q(q, fmpz_mat_entry(H, pivot-1, col), fmpz_mat_entry(H, col, col));
	for (j = col; j < n; j++) {
	  fmpz_mul(prod1, q, fmpz_mat_entry(H, col, j));
	  fmpz_sub(fmpz_mat_entry(H, pivot-1, j), fmpz_mat_entry(H, pivot-1, j), prod1);
	}
      }
    }
  }

  fmpz_mat_clear(b_primes);
  fmpz_mat_clear(g_h_prime);

  fmpz_clear(scalar);
  fmpz_clear(prod2);
  fmpz_clear(prod1);
  fmpz_clear(a);
  fmpz_clear(b);
  fmpz_clear(x);
  fmpz_clear(y);
  fmpz_clear(g);
  fmpz_clear(q);
  fmpz_clear(q_a);
  fmpz_clear(q_b);
  return;
}

// Sets *r to x when it fits in a signed word, and returns whether it does.
static inline bool z128_get_si(slong* r, __int128 x)
{
  if ((x > (__int128)WORD_MAX) || (x < (__int128)WORD_MIN))
    return false;
  *r = (slong)x;
  return true;
}

/* gcd(x, y) and *s with s x = gcd(x, y) mod y and 0 <= s < y, for 0 <= x < y < 2^62, as fmpz_gcdinv finds
   them for such words: when x = 0 they are y and 0, and otherwise s comes from Euclid's algorithm (the
   quotients of n_gcdinv are those of Euclid's algorithm), moved into [0, y). */
static inline slong word_gcdinv(slong* s, slong x, slong y)
{
  slong v1, v2, t, r, q;

  if (x == 0) {
    *s = 0;
    return y;
  }
  v1 = 0;
  v2 = 1;
  r = x;
  x = y;
  while (r != 0) {
    q = x / r;
    t = x - q * r;
    x = r;
    r = t;
    t = v2;
    v2 = v1 - q * v2;
    v1 = t;
  }
  if (v1 < 0)
    v1 += y;
  *s = v1;

  return x;
}

/* fmpz_xgcd for words of absolute value below 2^62, with the same result: g = gcd(f, g) >= 0 and
   *a f + *b g = g. Returns false when it does not apply. */
static inline bool word_xgcd(slong* d, slong* a, slong* b, slong f, slong g)
{
  slong f1, g1, t;
  __int128 u;

  if ((f >= ((slong)1 << 62)) || (f <= -((slong)1 << 62)) || (g >= ((slong)1 << 62)) || (g <= -((slong)1 << 62)))
    return false;
  if (f == 0) {
    *d = (g < 0) ? -g : g;
    *a = 0;
    *b = (g > 0) - (g < 0);
    return true;
  }
  f1 = (f < 0) ? -f : f;
  g1 = (g < 0) ? -g : g;
  if (f1 == g1) {
    *d = f1;
    *a = (f > 0) ? 1 : -1;
    *b = 0;
    return true;
  }
  // the cofactor (d - s x) / y, exact, in a word when s x fits (d and s x are then in [0, 2^63))
  if (f1 < g1) {
    *d = word_gcdinv(a, f1, g1);
    if (!__builtin_mul_overflow(*a, f1, &t))
      *b = (*d - t) / g1;
    else {
      u = ((__int128)(*d) - (__int128)(*a) * f1) / g1;
      *b = (slong)u;
    }
  }
  else {
    *d = word_gcdinv(&t, g1, f1);
    *b = t;
    if (!__builtin_mul_overflow(t, g1, &t))
      *a = (*d - t) / f1;
    else {
      u = ((__int128)(*d) - (__int128)(*b) * g1) / f1;
      *a = (slong)u;
    }
  }
  if (f < 0)
    *a = -*a;
  if (g < 0)
    *b = -*b;

  return true;
}

// r = x u + y v in a word, returning false when it overflows
static inline bool word_mul2_add(slong* r, slong x, slong u, slong y, slong v)
{
  slong t1, t2;

  return !__builtin_mul_overflow(x, u, &t1) && !__builtin_mul_overflow(y, v, &t2) && !__builtin_add_overflow(t1, t2, r);
}

// r = r - x u in a word, returning false when it overflows
static inline bool word_submul(slong* r, slong x, slong u)
{
  slong t;

  return !__builtin_mul_overflow(x, u, &t) && !__builtin_sub_overflow(*r, t, r);
}

/* The steps of fmpz_mat_hermite_form_fmpz on the rows s of words, with every product in a word and the
   Bezout coefficients of word_xgcd, so that the result is the same. A row operation whose multiplier is
   0 changes nothing, and is skipped. Returns false when a product does not fit in a word, or a pivot is 0,
   leaving h unspecified. */
static bool hermite_form_small(slong h[QF_RANK][QF_RANK], slong s[QF_RANK][QF_RANK], slong d)
{
  slong b_primes[QF_RANK], g_h_prime[QF_RANK];
  slong row, pivot, col, j, a, b, x, y, g, q_a, q_b, scalar, q;
  const slong n = QF_RANK;

  for (row = 0; row < n; row++)
    for (col = 0; col < n; col++)
      h[row][col] = (row == col) ? d : 0;

  for (row = 0; row < n; row++) {
    for (col = 0; col < n; col++)
      b_primes[col] = s[row][col];
    // Here we compute the HNF of H and this row and store it in H
    for (pivot = 0; pivot < n; pivot++) {
      a = h[pivot][pivot];
      b = b_primes[pivot];
      if (!word_xgcd(&g, &x, &y, a, b) || (g <= 0))
	return false;
      // g > 0 divides a and b, so the divisions are exact
      q_a = a / g;
      q_b = b / g;
      if ((x != 1) || (y != 0)) {
	for (col = 0; col < n; col++)
	  if (!word_mul2_add(&g_h_prime[col], x, h[pivot][col], y, b_primes[col]))
	    return false;
      }
      else
	for (col = 0; col < n; col++)
	  g_h_prime[col] = h[pivot][col];
      if ((q_a != 1) || (q_b != 0)) {
	for (col = 0; col < n; col++)
	  // |q_b| <= |b| < 2^62, so -q_b fits
	  if (!word_mul2_add(&b_primes[col], q_a, b_primes[col], -q_b, h[pivot][col]))
	    return false;
      }
      for (j = pivot; j < n; j++) {
	if (h[j][j] == 0)
	  return false;
	// truncated as fmpz_tdiv_q; it overflows only for WORD_MIN / -1
	if ((b_primes[j] == WORD_MIN) && (h[j][j] == -1))
	  return false;
	scalar = b_primes[j] / h[j][j];
	if (scalar == 0)
	  continue;
	for (col = 0; col < n; col++)
	  if (!word_submul(&b_primes[col], scalar, h[j][col]))
	    return false;
      }
      for (col = 0; col < n; col++)
	h[pivot][col] = g_h_prime[col];
    }
    for (pivot = n-1; pivot > 0; pivot--) {
      for (col = pivot; col < n; col++) {
	if ((h[col][col] == 0) || ((h[pivot-1][col] == WORD_MIN) && (h[col][col] == -1)))
	  return false;
	q = h[pivot-1][col] / h[col][col];
	if (q == 0)
	  continue;
	for (j = col; j < n; j++)
	  if (!word_submul(&h[pivot-1][j], q, h[col][j]))
	    return false;
      }
    }
  }

  return true;
}

/* fmpz_mat_hermite_form_fmpz with the entries in words: the same steps, with the products in 128
   bits, and fmpz_xgcd for the Bezout coefficients, so that the result is the same. Returns false,
   with H not set, when an entry does not fit in a word or a pivot is 0. */
static bool fmpz_mat_hermite_form_word(fmpz_mat_t H, const fmpz_mat_t s, slong d)
{
  slong h[QF_RANK][QF_RANK], s_w[QF_RANK][QF_RANK], b_primes[QF_RANK], g_h_prime[QF_RANK];
  slong row, pivot, col, j, n, a, b, x, y, g, q_a, q_b, scalar, q;
  fmpz_t a_z, b_z, x_z, y_z, g_z;
  bool ok;

  n = fmpz_mat_nrows(s);
  if ((n != QF_RANK) || (fmpz_mat_ncols(s) != n))
    return false;
  for (row = 0; row < n; row++)
    for (col = 0; col < n; col++)
      if (!fmpz_fits_si(fmpz_mat_entry(s, row, col)))
	return false;

  // first with the products in words
  for (row = 0; row < n; row++)
    for (col = 0; col < n; col++)
      s_w[row][col] = fmpz_get_si(fmpz_mat_entry(s, row, col));
  if (hermite_form_small(h, s_w, d)) {
    for (row = 0; row < n; row++)
      for (col = 0; col < n; col++)
	fmpz_set_si(fmpz_mat_entry(H, row, col), h[row][col]);
    return true;
  }

  fmpz_init(a_z);
  fmpz_init(b_z);
  fmpz_init(x_z);
  fmpz_init(y_z);
  fmpz_init(g_z);

  for (row = 0; row < n; row++)
    for (col = 0; col < n; col++)
      h[row][col] = (row == col) ? d : 0;

  ok = true;
  for (row = 0; ok && (row < n); row++) {
    for (col = 0; col < n; col++)
      b_primes[col] = fmpz_get_si(fmpz_mat_entry(s, row, col));
    // Here we compute the HNF of H and this row and store it in H
    for (pivot = 0; ok && (pivot < n); pivot++) {
      a = h[pivot][pivot];
      b = b_primes[pivot];
      fmpz_set_si(a_z, a);
      fmpz_set_si(b_z, b);
      fmpz_xgcd(g_z, x_z, y_z, a_z, b_z);
      ok = fmpz_fits_si(g_z) && fmpz_fits_si(x_z) && fmpz_fits_si(y_z) && (fmpz_sgn(g_z) > 0);
      if (!ok)
	break;
      g = fmpz_get_si(g_z);
      x = fmpz_get_si(x_z);
      y = fmpz_get_si(y_z);
      // g > 0 divides a and b, so the divisions are exact and fit in a word
      q_a = a / g;
      q_b = b / g;
      for (col = 0; ok && (col < n); col++)
	ok = z128_get_si(&g_h_prime[col], (__int128)x * h[pivot][col] + (__int128)y * b_primes[col]);
      for (col = 0; ok && (col < n); col++)
	ok = z128_get_si(&b_primes[col], (__int128)q_a * b_primes[col] - (__int128)q_b * h[pivot][col]);
      for (j = pivot; ok && (j < n); j++) {
	if (h[j][j] == 0) {
	  ok = false;
	  break;
	}
	// truncated as fmpz_tdiv_q; it overflows only for WORD_MIN / -1
	if ((b_primes[j] == WORD_MIN) && (h[j][j] == -1)) {
	  ok = false;
	  break;
	}
	scalar = b_primes[j] / h[j][j];
	for (col = 0; ok && (col < n); col++)
	  ok = z128_get_si(&b_primes[col], (__int128)b_primes[col] - (__int128)scalar * h[j][col]);
      }
      for (col = 0; ok && (col < n); col++)
	h[pivot][col] = g_h_prime[col];
    }
    for (pivot = n-1; ok && (pivot > 0); pivot--) {
      for (col = pivot; ok && (col < n); col++) {
	if ((h[col][col] == 0) || ((h[pivot-1][col] == WORD_MIN) && (h[col][col] == -1))) {
	  ok = false;
	  break;
	}
	q = h[pivot-1][col] / h[col][col];
	for (j = col; ok && (j < n); j++)
	  ok = z128_get_si(&h[pivot-1][j], (__int128)h[pivot-1][j] - (__int128)q * h[col][j]);
      }
    }
  }

  if (ok)
    for (row = 0; row < n; row++)
      for (col = 0; col < n; col++)
	fmpz_set_si(fmpz_mat_entry(H, row, col), h[row][col]);

  fmpz_clear(a_z);
  fmpz_clear(b_z);
  fmpz_clear(x_z);
  fmpz_clear(y_z);
  fmpz_clear(g_z);

  return ok;
}

// The Hermite form of the rows of s together with d times the identity, in words when the entries
// fit, and otherwise with big integers.
void fmpz_mat_hermite_form(fmpz_mat_t H, const fmpz_mat_t s, slong d)
{
  if (!fmpz_mat_hermite_form_word(H, s, d))
    fmpz_mat_hermite_form_fmpz(H, s, d);

#ifdef DEBUG
  {
    fmpz_mat_t H2;
    fmpz_mat_init(H2, fmpz_mat_nrows(H), fmpz_mat_ncols(H));
    fmpz_mat_hermite_form_fmpz(H2, s, d);
    assert(fmpz_mat_equal(H, H2));
    fmpz_mat_clear(H2);
  }
#endif // DEBUG

  return;
}

void nbr_data_build_neighbor(fmpz_mat_t nbr, fmpz_mat_t s, const nbr_data_t nbr_man)
{
  slong p, p2, p3;
  slong i, j, n;
  fmpz_mat_t hermite;

  p = (slong)FQ_NMOD_CTX_PRIME_UI(nbr_man->GF);
  p2 = p*p;
  p3 = p2*p;

  n = fmpz_mat_nrows(nbr_man->q);
  assert(n == fmpz_mat_ncols(nbr_man->q));
  
  fmpz_mat_init(hermite, n, n);
  // fill the isomtery by the X,Z,U
  // if lift_subspace was successful,
  // <X,X>, <X,U>,<Z,Z>,<Z,U> in p^2 and <X,Z> = 1 mod p^2

  // For now, we follow the magma implementation
  // start by scaling the basis

  for (i = 0; i < nbr_man->k; i++)
    for (j = 0; j < n; j++)
      fmpz_set_si(fmpz_mat_entry(s,i,j),nmod_mat_entry(nbr_man->X_skew,i,j));

  for (i = 0; i < nbr_man->k; i++)
    for (j = 0; j < n; j++)
      fmpz_set_si(fmpz_mat_entry(s,nbr_man->k+i,j), p2 * nmod_mat_entry(nbr_man->Z,i,j));

  for (i = 0; i < n - 2  * nbr_man->k; i++)
    for (j = 0; j < n; j++)
      fmpz_set_si(fmpz_mat_entry(s,2*nbr_man->k+i,j), p * nmod_mat_entry(nbr_man->U,i,j));

#ifdef DEBUG_LEVEL_FULL
  printf("Before hnf, s = \n");
  fmpz_mat_print_pretty(s);
  printf("\n");
#endif // DEBUG_LEVEL_FULL

  // !! TODO - replace by the already implemented hnf in flint
  fmpz_mat_hermite_form(hermite, s, p3);

#ifdef DEBUG_LEVEL_FULL
  printf("After hnf, hermite = \n");
  fmpz_mat_print_pretty(hermite);
  printf("\n");
#endif // DEBUG_LEVEL_FULL

  fmpz_mat_transpose(s, hermite);

  // need to adjust determinant for s to be in SO
  // This transforms using the isometry (and rescales already)
  fmpz_quad_transform(nbr, nbr_man->q, s, p);

  fmpz_mat_clear(hermite);
  
  return;
}

/* nbr_data_build_neighbor in words: the same steps on the same entries, the Hermite form by
   hermite_form_small and the gram matrix by quad_transform_small. Returns false, with nothing set, when one
   of them does not apply; nbr_data_build_neighbor then gives the result with big integers. */
static bool nbr_data_build_neighbor_word(square_matrix_t nbr, square_matrix_t s, const nbr_data_t nbr_man)
{
  slong p, p2, p3, i, j, k, n;
  slong sw[QF_RANK][QF_RANK], h[QF_RANK][QF_RANK], st[QF_RANK][QF_RANK], g[QF_RANK][QF_RANK];
  slong res[QF_RANK][QF_RANK];

  n = fmpz_mat_nrows(nbr_man->q);
  if (n != QF_RANK)
    return false;
  p = (slong)FQ_NMOD_CTX_PRIME_UI(nbr_man->GF);
  p2 = p*p;
  p3 = p2*p;
  k = nbr_man->k;

  // the rows of nbr_data_build_neighbor, with the same conversions to slong
  for (i = 0; i < k; i++)
    for (j = 0; j < n; j++)
      sw[i][j] = (slong)nmod_mat_entry(nbr_man->X_skew, i, j);
  for (i = 0; i < k; i++)
    for (j = 0; j < n; j++)
      sw[k+i][j] = (slong)(p2 * nmod_mat_entry(nbr_man->Z, i, j));
  for (i = 0; i < n - 2*k; i++)
    for (j = 0; j < n; j++)
      sw[2*k+i][j] = (slong)(p * nmod_mat_entry(nbr_man->U, i, j));

  if (!hermite_form_small(h, sw, p3))
    return false;
  for (i = 0; i < n; i++)
    for (j = 0; j < n; j++) {
      st[i][j] = h[j][i];
      g[i][j] = nbr_man->q_word[i][j];
    }
  if (!quad_transform_small(res, (const slong (*)[QF_RANK])g, (const slong (*)[QF_RANK])st, p))
    return false;
  for (i = 0; i < n; i++)
    for (j = 0; j < n; j++) {
      nbr[i][j] = res[i][j];
      s[i][j] = st[i][j];
    }

  return true;
}

void nbr_data_build_neighbor_square(square_matrix_t nbr, square_matrix_t s, const nbr_data_t nbr_man)
{
  fmpz_mat_t nbr_fmpz, s_fmpz;
  bool is_word;
#ifdef DEBUG
  square_matrix_t nbr2, s2;
#endif // DEBUG

  is_word = nbr_data_build_neighbor_word(nbr, s, nbr_man);
#ifndef DEBUG
  if (is_word)
    return;
#endif // DEBUG

  fmpz_mat_init(nbr_fmpz, QF_RANK, QF_RANK);
  fmpz_mat_init(s_fmpz, QF_RANK, QF_RANK);
  nbr_data_build_neighbor(nbr_fmpz, s_fmpz, nbr_man);
#ifdef DEBUG
  if (is_word) {
    // the words give what the big integers give
    square_matrix_set_fmpz_mat(nbr2, nbr_fmpz);
    square_matrix_set_fmpz_mat(s2, s_fmpz);
    assert(square_matrix_is_equal(nbr, nbr2) && square_matrix_is_equal(s, s2));
  }
#endif // DEBUG
  if (!is_word) {
    square_matrix_set_fmpz_mat(nbr, nbr_fmpz);
    square_matrix_set_fmpz_mat(s, s_fmpz);
  }
  fmpz_mat_clear(s_fmpz);
  fmpz_mat_clear(nbr_fmpz);

  return;
}

bool nbr_data_has_ended(const nbr_data_t nbr_man)
{
  return nbr_man->is_done;
}


slong number_of_isotropic_subspaces(slong q, slong r, slong a, slong f, slong k, bool rad_cnt)
{
  fmpz_t q_z, prod1, prod;
  slong i, num;

  fmpz_init_set_si(q_z,q);
  fmpz_init(prod1);
  fmpz_init(prod);

  fmpz_pow_ui(prod, q_z, k*f);

  // There are no such subspaces when k is larger than the Witt index r,
  // and the exponent r+a-i below can then be negative.
  if (k > r)
    fmpz_zero(prod);
  
  for (i = 1; (i <= k) && (k <= r); i++) {
    fmpz_pow_ui(prod1, q_z, r-i+1);
    fmpz_sub_si(prod1, prod1, 1);
    fmpz_mul(prod, prod, prod1);
    fmpz_pow_ui(prod1, q_z, r+a-i);
    fmpz_add_si(prod1, prod1, 1);
    fmpz_mul(prod, prod, prod1);
  }

  for (i = 1; (i <= k) && (k <= r); i++) {
    fmpz_pow_ui(prod1, q_z, i);
    fmpz_sub_si(prod1, prod1, 1);
    fmpz_divexact(prod, prod, prod1);
  }

  num = fmpz_get_si(prod);

  if (rad_cnt) {
    // in this case we also consider the isotropic subspaces in the radical
    // these are all the k-dimensionl spaces inside the radical
    fmpz_one(prod);
    for (i = 1; i <= k; i++) {
      fmpz_pow_ui(prod1, q_z, f-i+1);
      fmpz_sub_si(prod1, prod1, 1);
      fmpz_mul(prod, prod, prod1);
    }
    for (i = 1; i <= k; i++) {
      fmpz_pow_ui(prod1, q_z, i);
      fmpz_sub_si(prod1, prod1, 1);
      fmpz_divexact(prod, prod, prod1);
    }
    num += fmpz_get_si(prod);
  }
  
  fmpz_clear(q_z);
  fmpz_clear(prod1);
  fmpz_clear(prod);
  
  return num;
}

slong number_of_neighbors(const nbr_data_t nbr_man, bool rad_cnt)
{
  slong p, num;

  p = (slong)FQ_NMOD_CTX_PRIME_UI(nbr_man->GF);
  num = number_of_isotropic_subspaces(p, nbr_man->witt_index, nbr_man->aniso_dim,
				      nbr_man->rad_dim, nbr_man->k, rad_cnt);
  if (nbr_man->k == 2)
    num *= p;

  return num;
}

