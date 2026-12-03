/*****************************************************************
 *
 * Package : omf5 - orthogonal modular forms of rank 5
 * Filename : matrix_tools.h
 *
 * Description: Functions for handling matrices.
 *
 *****************************************************************
 */

#ifndef __MATRIX_TOOLS_H__
#define __MATRIX_TOOLS_H__

// External packages dependencies

#include "flint_compat.h"

#include <carat/matrix.h>

#include <flint/fmpz_mat.h>
#include <flint/fmpq_mat.h>
#include <flint/fmpq_poly.h>
#include <flint/fq_nmod.h>
#include <flint/fq_nmod_mat.h>

// Internal dependencies

#include "isometry.h"
#include "square_matrix.h"

/***************************************************************************
 *
 * Function: init_sym_matrix
 *
 * Description: create a symmetric matrix from an array of integers,
 *              that describe the matrix according to a given input type.
 *              Possible input types are:
 *              "A" - the array is the upper triangular part of the matrix
 *                    in column major order (1st column, 2nd column,...)
 *              "GG" - the array is the upper triangular part of the matrix
 *                    in row major order (1st row, 2nd row, ....), with the
 *                    items on the diagonal being halved
 *              If a different input type is specified, returns NULL.
 *
 * Arguments:
 *     + coeff_vec (const int*) - the array of integers
 *     + inp_type (const char*) - the input type ("A" or "GG")
 *
 * Returns:
 *     + (matrix_TYP*) - the symmetric matrix
 *
 ***************************************************************************
 */

/* function to initialize a symmetric matrix from a vector of coefficients */
matrix_TYP* init_sym_matrix(const int* coeff_vec, const char* inp_type);

/***************************************************************************
 *
 * Function: print_mat
 *
 * Description: prints out a matrix nicely as a 2-d array to stdout.
 *
 * Arguments:
 *     + Q (const matrix_TYP*) - a matrix
 *
 ***************************************************************************
 */

/* function to print matrices nicely*/
void print_mat(const matrix_TYP* Q);

/***************************************************************************
 *
 * Function: print_mat_dense
 *
 * Description: prints out a matrix as an array of arrays, for
 *              loading in python or magma.
 *
 * Arguments:
 *     + Q (const matrix_TYP*) - a matrix
 *
 ***************************************************************************
 */

void print_mat_dense(const matrix_TYP* Q);

/***************************************************************************
 *
 * Function: swap
 *
 * Description: Modifies a matrix,
 *              by swapping two entries in the matrix.
 *              Assumes the first and the second entry are
 *              at different indices. 
 *
 * Arguments:
 *     + Q (int**) - a matrix, given as an array of arrays of integers
 *     + row1 (int) - row of first entry
 *     + col1 (int) - column of first entry
 *     + row2 (int) - row of second entry
 *     + col2 (int) - column of second entry
 *
 * Returns:
 *     + (int) - Returns 0. If (row1,col1) = (row2,col2) (illegal action),
 *               returns -1.
 *
 ***************************************************************************
 */

/* swapping, assumes they do not point to the same thing!!! */
int swap(int** Q, int row1, int col1, int row2, int col2);

/***************************************************************************
 *
 * Function: resymmetrize
 *
 * Description: Given a matrix of 64-bit integers,
 *              reflect its upper triangular part to the lower triangular
 *              part to create a symmetric matrix.
 *              (Useful in order to act only on the upper half, and then
 *               reflect, to save operations)
 *
 * Arguments:
 *     + Q (Z64**) - a matrix, given as an array of arrays of 64-bit
 *                   signed integers
 *
 ***************************************************************************
 */

/* resymmetrizing a matrix after working with upper triangular part */
void resymmetrize(Z64 **Q);

/***************************************************************************
 *
 * Function: automorphism_group
 *
 * Description: Returns the automorphism group of a lattice.
 *              This wraps some functionality of CARAT into a
 *              single function.
 *
 * Arguments:
 *     + Q (matrix_TYP*) - the gram matrix of a lattice L
 *
 * Returns:
 *     + (bravais_TYP*) - the automorphism group of L, Aut(L),
 *                        as a CARAT type
 *
 ***************************************************************************
 */

bravais_TYP* automorphism_group(matrix_TYP* Q);

// This function is obsolete for testing isometry, the new funciton is in isometry.h
// matrix_TYP* is_isometric(matrix_TYP* Q1, matrix_TYP* Q2);

/***************************************************************************
 *
 * Function: minkowski_reduce
 *
 * Description: Returns a Minkowski reduction of a symmetric p.d. matrix,
 *              i.e. a reduced representative, lying on the boundary of
 *              the Minkowski domain.
 *              This wraps functionality from CARAT into a single
 *              function.
 *
 * Arguments:
 *     + Q (matrix_TYP*) - a symmetric p.d. matrix
 *
 * Returns:
 *     + (matrix_TYP*) - a reduced symmetric p.d. matrix isometric to Q
 *
 ***************************************************************************
 */

matrix_TYP* minkowski_reduce(matrix_TYP* Q);

/***************************************************************************
 *
 * Function: greedy
 *
 * Description: Returns a greedy reduction of a symmetric p.d. matrix,
 *              according to the algorithm of [Nguyen, Stelhe].
 *              This does not always yield a Minkowski-reduced lattice,
 *              but it is good enough to test for isometries.
 *
 * Arguments:
 *     + gram (square_matrix_t) - a symmetric p.d. matrix
 *     + s (isometry_t) - a basis in which the lattice has this gram matrix
 *     + dim (int) - dimension of the lattice (up to 5), specifies dimension
 *                   of a submatrix to consider, i.e. we only reduce
 *                   the submatrix gram[:dim,:dim]
 *
 * Returns:
 *     + gram (square_matrix_t) - the reduced gram matrix
 *     + s (isometry_t) - a basis in which the lattice has this gram matrix
 *     + (bool) - false when greedy finds that its arithmetic, which is
 *                modulo 2^64, has overflowed, and then stops. It does not
 *                find every overflow: with true, gram and s may still be
 *                wrong, and greedy_checked checks them.
 *
 ***************************************************************************
 */

bool greedy(square_matrix_t gram, isometry_t s, int dim);

/****************************************************************************
 *
 * Function: greedy_checked
 *
 * Description: greedy(gram, s, QF_RANK), whose arithmetic is checked
 *              afterwards. greedy works modulo 2^64 and checks only in part
 *              for overflow, so in a basis far from reduced it can overflow and
 *              return a matrix which is not a gram matrix of the lattice,
 *              or need a number of passes of the order of the entries. It
 *              is stopped after 100000 passes (reduced lattices and their
 *              neighbors need at most about 60). In both cases the
 *              lattice is reduced with big integers, by
 *              square_matrix_reduce_basis, and s is changed by the same
 *              basis. If that does not fit in 64 bits either, the program
 *              exits with an error.
 *
 * Arguments:
 *     + gram (square_matrix_t) - a gram matrix, replaced by its reduction
 *     + s (isometry_t) - an isometry to gram, replaced by the isometry to
 *                        the reduction
 *
 ***************************************************************************
 */

void greedy_checked(square_matrix_t gram, isometry_t s);

/* A cheap reduction of gram: its basis is sorted by norm and each vector is reduced against the
   shorter ones, b_j -= round(B(b_i,b_j)/B(b_i,b_i)) b_i, until no such step shortens a vector; then the
   signs of the vectors are chosen so that the first nonzero entry above the diagonal in each column is
   positive. s, an isometry to gram, is changed by the same basis. The arithmetic is exact; returns
   false, with gram and s in some intermediate state, when it would not fit in 64 bits or does not end.
   The result is less reduced than that of greedy, and much cheaper. */
bool pair_reduce(square_matrix_t gram, isometry_t s);

/* Replaces gram by its greedy reduction when greedy ends, its arithmetic is right and the result is not
   far from reduced, and returns whether it did; otherwise gram is not changed. */
bool greedy_reduce_try(square_matrix_t gram);

/****************************************************************************
 *
 * Function: fmpz_mat_is_gram_in_basis
 *
 * Description: Checks that a matrix is the gram matrix of a lattice in
 *              another basis: that t is integral with determinant 1 or
 *              -1, and that t^T * gram * t = red.
 *
 * Arguments:
 *     + red (fmpz_mat_t) - the matrix which is checked
 *     + t (fmpz_mat_t) - the vectors of the basis, as columns
 *     + gram (fmpz_mat_t) - the gram matrix of the lattice
 *
 * Returns:
 *     + (bool) - whether red is the gram matrix in the basis t
 *
 ***************************************************************************
 */

bool fmpz_mat_is_gram_in_basis(const fmpz_mat_t red, const fmpz_mat_t t, const fmpz_mat_t gram);

/****************************************************************************
 *
 * Function: square_matrix_reduce
 *
 * Description: Replaces a gram matrix by a reduction of it, when the
 *              largest diagonal entry of the reduction is smaller.
 *              An isometry test lists the vectors of a lattice up to the
 *              largest diagonal entry of a gram matrix, so a basis of
 *              long vectors makes it slow.
 *              The reduction is the LLL reduction of FLINT, which has
 *              no bound on the entries, and then greedy when the entries
 *              are small enough for it. Each step is checked in exact
 *              arithmetic, and is not used if the check fails.
 *              The matrix is left as it is when it is not symmetric or
 *              not positive definite.
 *
 * Arguments:
 *     + q (square_matrix_t) - a square matrix
 *
 * Returns:
 *     + q (square_matrix_t) - the gram matrix of the same lattice in the
 *                             reduced basis, if it was replaced
 *     + (bool) - whether q was replaced
 *
 ***************************************************************************
 */

bool square_matrix_reduce(square_matrix_t q);

/****************************************************************************
 *
 * Function: square_matrix_reduce_basis
 *
 * Description: The same as square_matrix_reduce, with the basis of the
 *              reduction.
 *
 * Arguments:
 *     + q (square_matrix_t) - a square matrix
 *
 * Returns:
 *     + q (square_matrix_t) - the gram matrix of the same lattice in the
 *                             reduced basis, if it was replaced
 *     + t (fmpz_mat_t) - the vectors of the reduced basis, as columns, in
 *                        the basis which was given: the matrix which is
 *                        returned is t^T * q * t for the q which was
 *                        given, and t has determinant 1 or -1. Its entries
 *                        need not fit in 64 bits. The identity if q was
 *                        not replaced. It has to be initialized.
 *     + (bool) - whether q was replaced
 *
 ***************************************************************************
 */

bool square_matrix_reduce_basis(square_matrix_t q, fmpz_mat_t t);

/****************************************************************************
 *
 * Function: square_matrix_is_far_from_reduced
 *
 * Description: Whether the product of the diagonal entries of a positive
 *              definite gram matrix is more than 64 times its determinant.
 *              CARAT lists the vectors up to the largest diagonal entry, so
 *              its searches need much memory in such a basis.
 *
 ***************************************************************************
 */

bool square_matrix_is_far_from_reduced(const square_matrix_t q);

/****************************************************************************
 *
 * Function: square_matrix_change_basis_fits
 *
 * Description: Moves a matrix of an isometry between two lattices from the
 *              bases of square_matrix_reduce_basis back to the bases in
 *              which the lattices were given.
 *
 * Arguments:
 *     + t1, t2 (fmpz_mat_t) - matrices of determinant 1 or -1, as returned
 *                             by square_matrix_reduce_basis for the two
 *                             lattices
 *     + m (square_matrix_t) - the matrix in the reduced bases
 *
 * Returns:
 *     + res (square_matrix_t) - t1 * m * t2^(-1), when its entries fit in
 *                               64 bits; left as it is otherwise
 *     + (bool) - whether the entries fit
 *
 ***************************************************************************
 */

bool square_matrix_change_basis_fits(square_matrix_t res, const fmpz_mat_t t1, const square_matrix_t m,
				     const fmpz_mat_t t2);

/****************************************************************************
 *
 * Function: get_eigenvector_on_subspace
 *
 * Description: Computes an eigenvector of a rational matrix T on a linear
 *              invariant subspace W, indicated by basis vectors.
 *              Assumes the subspace W is invariant under T and irreducible. 
 *
 * Arguments:
 *     + T (const fmpq_mat_t) - a square matrix of rationals
 *     + basis_W (const fmpq_mat_t) - a matrix whose rows are the basis
 *                                    vectors of the subspace W
 *
 * Returns:
 *     + (bool) - true if W is irreducible, false otherwise
 *     + evec (nf_elem_t*) - an array of number field elements,
 *                           which is an eigenvector of T on W
 *     + nf (nf_t) - the number field over which evec is defined
 *
 ****************************************************************************
 */

// When set, get_eigenvector_on_subspace does not print the characteristic polynomials on stderr (for an
// eigenvector computed a second time, as the right eigenvectors of the forms of a weight).
extern bool matrix_tools_quiet;
// With it, get_eigenvector_on_subspace finds only the field when the characteristic polynomial is
// irreducible, and leaves the vector zero (for -embeddings, which does not use it)
extern bool matrix_tools_skip_eigenvector;

bool get_eigenvector_on_subspace(nf_elem_t* evec, nf_t nf, const fmpq_mat_t T, const fmpq_mat_t basis_W);

void fmpq_mat_init_set_matrix_TYP(fmpq_mat_t M, const matrix_TYP* mat);
void fmpz_mat_init_set_matrix_TYP(fmpz_mat_t M, const matrix_TYP* mat);
void matrix_TYP_init_set_fmpz_mat(matrix_TYP** mat, const fmpz_mat_t M);
void nmod_mat_init_set_fmpz_mat(nmod_mat_t dest, const fmpz_mat_t mat, ulong n);
void fq_nmod_mat_init_set_fmpz_mat(fq_nmod_mat_t dest, const fmpz_mat_t mat, const fq_nmod_ctx_t F);

void restrict_mat(fmpq_mat_t res_T, const fmpq_mat_t T, const fmpq_mat_t basis_W);

// f = the characteristic polynomial of T, a matrix whose eigenvalues are algebraic integers (a Hecke operator,
// normalized so that its eigenvalues are, on a subspace which it preserves), so that f is in Z[x]. It is
// computed modulo primes until their product exceeds twice a bound on its coefficients, and checked at
// one more prime; if the check fails, it is computed by fmpq_mat_charpoly, and a line on stderr says so.
// The result is proven only when f is in Z[x]: that is assumed, and the check at one more prime is not a
// proof of it.
void hecke_charpoly(fmpq_poly_t f, const fmpq_mat_t T);

// res = v * mat, for a row vector v over the number field nf.
// The entries of res are initialized, and res is not v.
void nf_elem_vec_mul_fmpq_mat(nf_elem_t* res, const nf_elem_t* v, const fmpq_mat_t mat, const nf_t nf);

void kernel_on(fmpq_mat_t ker, const fmpq_mat_t A, const fmpq_mat_t B);

void fmpq_mat_kernel(fmpq_mat_t ker, const fmpq_mat_t mat);
void fmpq_mat_left_kernel(fmpq_mat_t ker, const fmpq_mat_t mat);

#endif // __MATRIX_TOOLS_H__
