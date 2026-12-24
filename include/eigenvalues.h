/**********************************************************
 *
 * Package : omf5 - orthogonal modular forms of rank 5
 * Filename : eigenvalues.h
 *
 * Description: data of eigenforms and their eigenvalues
 *              for a space of orthogonal modular forms.
 *
 **********************************************************
 */

#ifndef __EIGENVALUES_H__
#define __EIGENVALUES_H__

// Required packages dependencies

#include "flint_compat.h"

#include <carat/typedef.h>

#include <flint/fmpz.h>
#include <flint/fmpq_mat.h>

// Self dependencies

#include "genus.h"
#include "typedefs.h"

// The types of the forms are determined at this many primes p not dividing the discriminant at least: those
// with p^2 <= L for -prec=L, or the first ones at the weight 0 if there are fewer. With two primes, forms
// which are not lifts were typed as Yoshida lifts on the lattices of discriminant 50 and 63 with the
// weight (1, 1); among the forms of discriminant at most 83 with -prec=200, none which is not a lift has a
// factor of a lift at three of the first primes.
#define LIFT_TYPE_MIN_PRIMES 3

// At the weight 0 without -weight (eigenvalues_set_lifts), a form which has the factors of a Yoshida lift
// at all of these primes is checked at this many more primes not dividing the discriminant, after the last
// of them, and is of type G if it does not have them at one of these. The eigenvalues there are computed
// for that form only. With -weight the types are still decided at LIFT_TYPE_MIN_PRIMES primes, where
// T_{p^2} at larger primes costs much more. With -prec=100, forms of the weight 0 which are not lifts
// have such factors at the three primes 3, 7, 13 on the lattices of discriminant 440 (not at 17) and at
// 5, 7, 11 for 456 (not at 13).
#define YOSHIDA_EXTRA_PRIMES 4

/****************************************************************
 *
 * Type: aut_type
 *
 * Description: automorphic type of an eigenform.
 *
 * An eigenform f gives rise to a automorphic representation pi,
 * whose type is one of F (Eisenstein), P (Saito-Kurokawa),
 * Y (Yoshida), or G (in the orthogonal complement of the above).
 * We added the type O to indicate oldforms.
 *
 ****************************************************************
 */

typedef enum {
  G,
  Y, // I thought we were not supposed to see Yoshida lifts, because paramodular ?
  // we see them in the spaces of orthogonal modular forms, but they do not correspond to paramodular forms
  P,
  F,
  O, // oldform
  U // undetermined: without -prec the program does not compute the eigenvalues it would need
} aut_type;

/****************************************************************
 *
 * Type: eigenvalues_t
 *
 * Description: this struct holds data for the eigenforms
 *              and their eigenvalues at a specific prime. 
 *
 * Fields:
 *     + nfs (nf_t*) - a list of the number fields K(f), over
 *                     which the Hecke eigenvalues of f are
 *                     defined
 *     + eigenvals (nf_elem_t*) - a list of Hecke eigenvalues,
 *                                storing the eigenvalue of a
 *                                single Hecke operator
 *     + eigenvecs (nf_elem_t**) - a list of vectors,
 *                                 representing the eigenforms
 *                                 in the basis of indicator
 *                                 functions for the genus
 *     + num (slong) - number of eigenforms
 *     + dim (slong) - dimension of the space
 *     + lift_type (aut_type*) - automorphic type of the form
 *     + is_old (bool*) - whether no eigenvector was found for
 *                        the form. The vector is then an
 *                        eigenvector of the operator of the
 *                        decomposition whose irreducible
 *                        factor on the space has the largest
 *                        degree (the last one, unless an
 *                        earlier one has a factor of larger
 *                        degree), or of a combination of
 *                        these operators when its factor has
 *                        a larger degree still (see
 *                        hecke_eigenforms), in a space which
 *                        the operators of the decomposition
 *                        do not split, and it need not be an
 *                        eigenvector of the other Hecke
 *                        operators. The form has the type O,
 *                        unless it was given another one.
 *     + old_basis (fmpq_mat_t*) - for a form with is_old, the
 *                        rows are a basis of the space which
 *                        was not split. Not initialized for
 *                        the other forms.
 *     + old_hecke (fmpq_mat_t*) - for a form with is_old, the
 *                        operator of the decomposition, or
 *                        the combination of them, of which
 *                        the vector is an eigenvector,
 *                        on that space, in that basis. The
 *                        generator of the field of the form
 *                        acts on the space as this matrix.
 *                        Not initialized for the other forms.
 *
 * Used to hold the data of eigenforms and their eigenvalues,
 ****************************************************************
 */

typedef struct {
  nf_t* nfs;
  nf_elem_t* eigenvals; // right now only stores the eigenvalue of the Hecke operator used to construct it. rethink that
  nf_elem_t** eigenvecs; 
  slong num;
  slong dim;
  // bool* is_lift;
  aut_type* lift_type;
  bool* is_old;
  fmpq_mat_t* old_basis;
  fmpq_mat_t* old_hecke;
} eigenvalues;

typedef eigenvalues eigenvalues_t[1];

/****************************************************************
 *
 * Type: all_eigen
 *
 * Description: Data for all eigenvalues.
 *
 * Fields:
 *     + evs (eigenvalues_t*) - a list of eigenvalue structures,
 *                              one for each prime
 *     + num (slong) - number of eigenvalues
 *
 ****************************************************************
 */

typedef struct {
  eigenvalues_t* evs;
  slong num;
} all_eigen;

/******************************************************************
 *
 * Function: eigenvalues_init
 *
 * Description: Allocates memory for an eigenvalue struct.
 *
 * Arguments:
 *     + num (slong) - number of eigenvectors
 *     + dim (slong) - dimension of the space (length of vectors)
 *
 * Returns:
 *     + evs (eigenvalues_t) - the empty eigenvalues data
 *
 ******************************************************************
 */

void eigenvalues_init(eigenvalues_t evs, slong num, slong dim);

/*********************************************************************
 *
 * Function: eigenvalues_init_set_mat
 *
 * Description: Get eigenvectors and eigenvalues of a matrix.
 *
 * Arguments:
 *     + mat (matrix_TYP*) - the matrix (CARAT type)
 *
 * Returns:
 *     + evs (eigenvalues_t) - the eigenvectors and eigenvalues data
 *
 *********************************************************************
 */

void eigenvalues_init_set_mat(eigenvalues_t evs, matrix_TYP* mat);

/*********************************************************************
 *
 * Function: eigenvalues_set_lifts
 *
 * Description: Find which eigenforms are lifts,
 *              and set the automorphic types accordingly.
 *              Done by considering factorization of L-polynomials.
 *
 * Arguments:
 *     + evs (eigenvalues_t) - the eigenvectors
 *     + prec (slong) - number of primes at which to test the L-poly
 *                      (a form still of type Y is tested at YOSHIDA_EXTRA_PRIMES more)
 *     + c (slong) - the conductor
 *     + genus (const genus_t) - the genus 
 *
 * Returns:
 *     + evs (eigenvalues_t) - the eigenvectors with the aut_type set
 *
 *********************************************************************
 */

void eigenvalues_set_lifts(eigenvalues_t evs, slong prec, slong c, const genus_t genus);

/*********************************************************************
 *
 * Function: lpoly_type
 *
 * Description: The type (G, Y, P or F) of a form of the weight (a, b),
 *              from its eigenvalues of T_p and T_{p^2} at a prime p
 *              not dividing the discriminant, normalized by p^a and
 *              p^(2a), by the factorization of its L-polynomial at p.
 *              P only when b = 0, F only when a = 0.
 *
 * Arguments:
 *     + Tp (const nf_elem_t) - the eigenvalue of T_p
 *     + Tp2 (const nf_elem_t) - the eigenvalue of T_{p^2}
 *     + p (slong) - the prime
 *     + a, b (int) - the weight, (0, 0) for the trivial weight
 *     + K (const nf_t) - the field of the eigenvalues
 *
 * Returns:
 *     + the type
 *
 *********************************************************************
 */

aut_type lpoly_type(const nf_elem_t Tp, const nf_elem_t Tp2, slong p, int a, int b, const nf_t K);

/*********************************************************************
 *
 * Function: ev_get_pivot
 *
 * Description: Find a nonzero entry in the vector
 *              representing the eigenform, such that the
 *              corresponding lattice in the genus has a
 *              maximal number of automorphisms.
 *
 * Arguments:
 *     + evec (const nf_elem_t*) - the eigenvector representing f
 *     + K (nf_t) - the number field K(f)
 *     + genus (const genus_t) - the genus 
 *     + cond (slong) - the conductor
 *
 * Returns:
 *     + (slong) - index of the entry.
 *
 *********************************************************************
 */

slong ev_get_pivot(const nf_elem_t* evec, const nf_t K, const genus_t genus, slong cond);

/******************************************************************
 *
 * Function: ev_is_scalar_on_old_space
 *
 * Description: For a form for which no eigenvector was found
 *              (see is_old), tests whether an operator acts on
 *              the space of the form as an element of the field
 *              of the form. The space is a vector space over the
 *              field, and the vector which is kept for the form
 *              is one of many: it depends on the basis of the
 *              lattice. When the operator is such a scalar, every
 *              one of these vectors is an eigenvector of it, with
 *              the same eigenvalue. When it is not, the number
 *              found from the vector depends on the vector.
 *
 * Arguments:
 *     + evs (const eigenvalues_t) - the eigenvalues data
 *     + ev_idx (slong) - the index of the form, with is_old
 *     + T (const fmpq_mat_t) - the operator on the whole space,
 *                              acting on row vectors
 *
 * Returns:
 *     + (bool) - true if T preserves the space of the form and
 *                acts on it as an element of the field
 *
 ******************************************************************
 */

bool ev_is_scalar_on_old_space(const eigenvalues_t evs, slong ev_idx, const fmpq_mat_t T);

/******************************************************************
 *
 * Function: ev_old_space_eigenvalue
 *
 * Description: The test of ev_is_scalar_on_old_space, from the
 *              operator on the space W of the form alone. When it
 *              is a scalar, sets lambda to the eigenvalue, the one
 *              found from the vector of the form.
 *
 * Arguments:
 *     + lambda (nf_elem_t) - initialized in the field of the form
 *     + evs (const eigenvalues_t) - the eigenvalues data
 *     + ev_idx (slong) - the index of the form, with is_old
 *     + T_W (const fmpq_mat_t) - the operator on W in the basis
 *                                old_basis: W T = T_W W
 *     + coords (const nf_elem_t*) - the coordinates c of the
 *                                   vector v of the form in that
 *                                   basis: v = c W
 *
 * Returns:
 *     + (bool) - true if T_W acts on W as an element of the field
 *
 ******************************************************************
 */

bool ev_old_space_eigenvalue(nf_elem_t lambda, const eigenvalues_t evs, slong ev_idx, const fmpq_mat_t T_W,
			     const nf_elem_t* coords);

/******************************************************************
 *
 * Function: eigenvalues_clear
 *
 * Description: Deallocates memory for an eigenvalues struct.
 *
 * Arguments:
 *     + evs (eigenvalues_t) - the eigenvalues data
 *
 ******************************************************************
 */

void eigenvalues_clear(eigenvalues_t evs);

/******************************************************************
 *
 * Function: nf_elem_is_square
 *
 * Description: Tests whether an element of a number field is a
 *              square, by factoring a polynomial of twice the
 *              degree of the field over the rationals.
 *
 * Arguments:
 *     + x (const nf_elem_t) - the element
 *     + K (const nf_t) - the number field
 *
 * Returns:
 *     + (bool) - true if and only if x is a square in K
 *
 ******************************************************************
 */

bool nf_elem_is_square(const nf_elem_t x, const nf_t K);

/******************************************************************
 *
 * Function: nf_elem_is_square_fast
 *
 * Description: Tests whether an element of a number field is a
 *              square, by reducing it modulo small primes.
 *              An element which is found not to be a square is
 *              not one, when the polynomial which defines the
 *              field is monic with integer coefficients, as for
 *              the fields of the forms. An element which is not
 *              a square can be found to be one:
 *              nf_elem_is_square decides.
 *
 * Arguments:
 *     + x (const nf_elem_t) - the element
 *     + K (const nf_t) - the number field
 *
 * Returns:
 *     + (bool) - false if x is found not to be a square in K
 *
 ******************************************************************
 */

bool nf_elem_is_square_fast(const nf_elem_t x, const nf_t K);

#endif // __EIGENVALUES_H__
