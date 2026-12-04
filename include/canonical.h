/*****************************************************************
 *
 * Package : omf5 - orthogonal modular forms of rank 5
 * Filename : canonical.h
 *
 * Description: A canonical gram matrix for the isometry class
 *              of a lattice, by a deterministic Minkowski
 *              reduction.
 *
 *****************************************************************
 */

#ifndef __CANONICAL_H__
#define __CANONICAL_H__

// Required packages dependencies

#include <flint/flint.h>

// Self dependencies

#include "square_matrix.h"
#include "typedefs.h"

/**********************************************************************
 *
 * Function: square_matrix_canonical_form
 *
 * Description: The canonical gram matrix of the lattice of q: two
 *              lattices are isometric exactly when their canonical
 *              gram matrices are equal. Its basis is chosen as in
 *              Minkowski's reduction, each vector b_i of least norm
 *              among the vectors extending b_1, ..., b_{i-1} to a basis,
 *              and every tie is broken by the least gram matrix in the
 *              order q11; q22, q12; q33, q13, q23; ...
 *              The bases giving it differ by the automorphisms of the
 *              lattice, so it also counts them.
 *
 * Arguments:
 *     + canon (square_matrix_t) - the canonical gram matrix
 *     + num_auts (slong*) - the order of the automorphism group of q
 *                           (with -1)
 *     + q (const square_matrix_t) - the gram matrix of a positive
 *                                   definite lattice. It is faster for
 *                                   a reduced q.
 *
 * Returns:
 *     + (bool) - false when the arithmetic would not fit in 64 bits,
 *                or the search is too long (in a basis far from
 *                reduced); then canon and num_auts are not set
 *
 **********************************************************************
 */

bool square_matrix_canonical_form(square_matrix_t canon, slong* num_auts, const square_matrix_t q);

/**********************************************************************
 *
 * Function: square_matrix_canonical_form_basis
 *
 * Description: The same as square_matrix_canonical_form, with a basis
 *              giving the canonical gram matrix.
 *
 * Arguments:
 *     + canon (square_matrix_t) - the canonical gram matrix
 *     + basis (square_matrix_t) - a basis, as columns, with
 *                                 basis^t * q * basis = canon: an isometry
 *                                 from q to canon
 *     + num_auts (slong*) - the order of the automorphism group of q
 *     + q (const square_matrix_t) - the gram matrix of a positive
 *                                   definite lattice
 *
 * Returns:
 *     + (bool) - false as for square_matrix_canonical_form; then canon,
 *                basis and num_auts are not set
 *
 **********************************************************************
 */

bool square_matrix_canonical_form_basis(square_matrix_t canon, square_matrix_t basis, slong* num_auts,
					const square_matrix_t q);

/**********************************************************************
 *
 * Function: square_matrix_automorphisms
 *
 * Description: The automorphisms of the lattice of q, from the bases
 *              giving its canonical gram matrix.
 *
 * Arguments:
 *     + auts (square_matrix_t**) - a new array (to be freed) of all
 *                                  the g with g^t * q * g = q. The
 *                                  first is the identity, and the second
 *                                  half are the negatives of the first.
 *     + num_auts (slong*) - their number
 *     + q (const square_matrix_t) - the gram matrix of a positive
 *                                   definite lattice
 *
 * Returns:
 *     + (bool) - false as for square_matrix_canonical_form, or when an
 *                entry of an automorphism is larger than 2^20; then
 *                auts and num_auts are not set
 *
 **********************************************************************
 */

bool square_matrix_automorphisms(square_matrix_t** auts, slong* num_auts, const square_matrix_t q);

#endif // __CANONICAL_H__
