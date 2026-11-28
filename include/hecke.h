/*****************************************************************
 *
 * Package : omf5 - orthogonal modular forms of rank 5
 * Filename : hecke.h
 *
 * Description: Functions for computing Hecke operators.
 *
 *****************************************************************
 */

#ifndef __HECKE_H__
#define __HECKE_H__

// Required packages dependencies

#include <carat/matrix.h>

#include "flint_compat.h"

// Self dependencies

#include "decomposition.h"
#include "eigenvalues.h"
#include "genus.h"
#include "matrix_tools.h"
#include "nbr_data.h"
#include "neighbor.h"
#include "tq_table.h"

// !! TODO - merge these when we finish debugging

/**********************************************************************
 *
 * Function: process_isotropic_vector_nbr_data
 *
 * Description: Update the values of the Hecke operator,
 *              given an isotropic vector, corresponding to a neighbor.
 *              In this version the neighbor manager is of type nbr_data.
 *
 * Arguments:
 *     + nbr_man (nbr_data_t) - a neighbor manager
 *     + T (slong*) - a column of the matrix representing the Hecke operator
 *                  corresponding to the lattice whose neighbors we
 *                  are enumerating over
 *     + genus (const genus_t) - the associated genus
 *
 * Returns:
 *     + (int) - always returns 0
 *     + theta_time (double*) - time spent computing theta series
 *     + isom_time (double*) - time spent checking isometries
 *     + total_time (double*) - total time spent
 *     + num_isom (slong*) - number of isometry tests done
 *
 **********************************************************************
 */

int process_isotropic_vector_nbr_data(nbr_data_t nbr_man, slong* T, const genus_t genus, 
				      double* theta_time, double* isom_time, double* total_time, slong* num_isom);

/**********************************************************************
 *
 * Function: process_isotropic_vector
 *
 * Description: Update the values of the Hecke operator,
 *              given an isotropic vector, corresopnding to a neighbor.
 *              In this version the neighbor manager is of type
 *              neighbor_manager.
 *
 * Arguments:
 *     + nbr_man (neighbor_manager_t) - a neighbor manager
 *     + T (slong*) - a column of the matrix representing the Hecke operator
 *                  corresponding to the lattice whose neighbors we
 *                  are enumerating over
 *     + genus (const genus_t) - the associated genus
 *
 * Returns:
 *     + (int) - returns the size of the orbit of the isotropic vector
 *               under the automorphism group (number of neighbors covered)
 *     + theta_time (double*) - time spent computing theta series
 *     + isom_time (double*) - time spent checking isometries
 *     + total_time (double*) - total time spent
 *     + num_isom (slong*) - number of isometry tests done
 *
 **********************************************************************
 */

int process_isotropic_vector(neighbor_manager_t nbr_man, slong* T, const genus_t genus,
			     double* theta_time, double* isom_time, double* total_time, slong* num_isom);

/**********************************************************************
 *
 * Function: process_neighbour_chunk
 *
 * Description: Update the values of the Hecke operator,
 *              on a chunk of neighbours, referred to by an index.
 *              In this version the neighbor manager is of type
 *              neighbor_manager.
 *
 * Arguments:
 *     + T (slong*) - a column of the matrix representing the Hecke operator
 *                  corresponding to the lattice whose neighbors we
 *                  are enumerating over
 *     + p (int) - the prime (computing T_p)
 *     + i (int) - index of the chunk, specifying isotropic vectors
 *     + gen_idx (int) - the index in the genus of the lattice for
 *                       which we are computing the Hecke column
 *     + genus (const genus_t) - the associated genus
 *
 * Returns:
 *     + (int) - returns the number of neighbors processed
 *     + theta_time (double*) - time spent computing theta series
 *     + isom_time (double*) - time spent checking isometries
 *     + total_time (double*) - total time spent
 *     + num_isom (slong*) - number of isometry tests done
 *
 **********************************************************************
 */

slong process_neighbour_chunk(slong* T, int p, int i, int gen_idx, const genus_t genus,
			    double* theta_time, double* isom_time, double* total_time, slong* num_isom);

/**********************************************************************
 *
 * Function: process_neighbour_chunk_nbr_data
 *
 * Description: Update the values of the Hecke operator,
 *              on all neighbours.
 *              In this version the neighbor manager is of type
 *              nbr_data.
 *
 * Arguments:
 *     + T (slong*) - a column of the matrix representing the Hecke operator
 *                  corresponding to the lattice whose neighbors we
 *                  are enumerating over
 *     + p (int) - the prime
 *     + k (int) - the index of the Hecke operator (computing T_{p,k})
 *     + gen_idx (int) - the index in the genus of the lattice for
 *                       which we are computing the Hecke column
 *     + genus (const genus_t) - the associated genus
 *
 * Returns:
 *     + (int) - returns the number of neighbors processed
 *     + theta_time (double*) - time spent computing theta series
 *     + isom_time (double*) - time spent checking isometries
 *     + total_time (double*) - total time spent
 *     + num_isom (slong*) - number of isometry tests done
 *
 **********************************************************************
 */

slong process_neighbour_chunk_nbr_data(slong* T, int p, int k, int gen_idx, const genus_t genus, 
				     double* theta_time, double* isom_time, double* total_time, slong* num_isom);

/*****************************************************************************
 *
 * Function: hecke_col_nbr_data
 *
 * Description: Compute a column of a Hecke operator for trivial conductor.
 *              In this version, the neighbor manager used is of type
 *              nbr_data.
 *
 * Arguments:
 *     + p (int) - the prime
 *     + k (int) - the index of hte Hecke operator (computing T_{p,k})
 *     + gen_idx (int) - the index in the genus of the lattice for
 *                       which we are computing the Hecke column
 *     + genus (const genus_t) - the associated genus
 *
 * Returns:
 *     + T (slong*) - the column of the matrix representing the
 *                  Hecke operator T_{p,k}
 *                  corresponding to the lattice whose neighbors we
 *                  are enumerating over (genus[gen_idx])
 *
 *****************************************************************************
 */

void hecke_col_nbr_data(slong* T, int p, int k, int gen_idx, const genus_t genus);

/***************************************************************************
 *
 * Function: hecke_col_nbr_data_all_conductors
 *
 * Description: Compute a column of a Hecke operator for every conductor.
 *              In this version, the neighbor manager used is of type
 *              nbr_data.
 *
 * Arguments:
 *     + p (int) - the prime
 *     + k (int) - the index of hte Hecke operator (computing T_{p,k})
 *     + gen_idx (int) - the index in the genus of the lattice for
 *                       which we are computing the Hecke column
 *     + genus (const genus_t) - the associated genus
 *
 * Returns:
 *     + (slong) - number of neighbors processed
 *     + spin_vals (W64*) - a vector, where for every neighbor, we
 *                          store all the values of the spinor norm
 *                          as a 64-bit word - lit bits are for primes
 *                          where the spinor norm is -1. 
 *
 **************************************************************************
 */

slong hecke_col_nbr_data_all_conductors(W64* spin_vals, int p, int k, int gen_idx, const genus_t genus);

/***************************************************************************
 *
 * Function: hecke_col
 *
 * Description: Compute a column of a Hecke operator for trivial conductor.
 *              In this version, the neighbor manager used is of type
 *              neighbor_manager.
 *
 * Arguments:
 *     + p (int) - the prime
 *     + gen_idx (int) - the index in the genus of the lattice for
 *                       which we are computing the Hecke column
 *     + genus (const genus_t) - the associated genus
 *
 * Returns:
 *     + T (slong*) - the column of the matrix representing the
 *                  Hecke operator T_{p,1}
 *                  corresponding to the lattice whose neighbors we
 *                  are enumerating over (genus[gen_idx])
 *
 **************************************************************************
 */

void hecke_col(slong* T, int p, int gen_idx, const genus_t genus);

/***************************************************************************
 *
 * Function: hecke_col_all_conductors
 *
 * Description: Compute a column of a Hecke operator for every conductor.
 *              In this version, the neighbor manager used is of type
 *              neighbor_manager.
 *
 * Arguments:
 *     + p (int) - the prime
 *     + gen_idx (int) - the index in the genus of the lattice for
 *                       which we are computing the Hecke column
 *     + genus (const genus_t) - the associated genus
 *
 * Returns:
 *     + (slong) - number of neighbors processed
 *     + spin_vals (W64*) - a vector, where for every neighbor, we
 *                          store all the values of the spinor norm
 *                          as a 64-bit word - lit bits are for primes
 *                          where the spinor norm is -1. 
 *
 **************************************************************************
 */

slong hecke_col_all_conductors(W64* spin_vals, int p, int gen_idx, const genus_t genus);

// With a table T of T_q (not NULL), the Hecke matrices and eigenvalues of T_p for every conductor carry the
// classes along isometries in Z[1/q] (hecke_col_all_conductors_transport) at the primes p other than q;
// hecke_col_all_conductors and hecke_col_nbr_data_all_conductors themselves do not. NULL restores the
// orbits and the neighbors.
void hecke_set_transport_table(const tq_table_struct* T);

// The table of T_q set by hecke_set_transport_table when T_p is to be computed with it (as for the weight
// 0: p is not q and its lines fit in the memory bound), and NULL otherwise.
const tq_table_struct* hecke_transport_table_for(int p);

// The columns of the Hecke operators computed for the eigenvalues (get_hecke_ev*) are kept for the
// genus, so that the forms whose pivot is in the same class share one. genus_clear frees them.
void hecke_ev_cache_clear(const genus_struct* genus);

/***************************************************************************
 *
 * Function: hecke_col_all_conds_sparse
 *
 * Description: Compute a column of a Hecke operator for every conductor.
 *              In this version, the neighbor manager used is of type
 *              neighbor_manager.
 *
 * Arguments:
 *     + p (int) - the prime
 *     + col_idx (int) - the index in the genus of the lattice for
 *                       which we are computing the Hecke column
 *     + genus (const genus_t) - the associated genus
 *
 * Returns:
 *     + (int**) - An array of columns, indexed by conductors.
 *                 at index c, it is
 *                 the column of the matrix representing the
 *                 Hecke operator T_{p,1}
 *                 corresponding to the lattice whose neighbors we
 *                 are enumerating over (genus[col_idx])
 *                 on the space with conductor cond[c]
 *
 **************************************************************************
 */

slong** hecke_col_all_conds_sparse(int p, int col_idx, const genus_t genus);

/***************************************************************************
 *
 * Function: hecke_matrices_all_conductors
 *
 * Description: Compute the Hecke operator for every conductor.
 *              In this version, the neighbor manager used is of type
 *              neighbor_manager.
 *
 * Arguments:
 *     + genus (const genus_t) - the associated genus
 *     + p (int) - the prime
 *
 * Returns:
 *     + (matrix_TYP**) - An array of matrices, indexed by conductors.
 *                        at index c, it is
 *                        the matrix representing the
 *                        Hecke operator T_{p,1}
 *                        on the space with conductor cond[c]
 *
 **************************************************************************
 */

matrix_TYP** hecke_matrices_all_conductors(const genus_t genus, int p);

/***************************************************************************
 *
 * Function: hecke_matrices_nbr_data_all_conductors
 *
 * Description: Compute the Hecke operator T_{p,k} for every conductor.
 *              In this version, the neighbor manager used is of type
 *              nbr_data.
 *
 * Arguments:
 *     + genus (const genus_t) - the associated genus
 *     + p (int) - the prime, which may divide the discriminant
 *     + k (int) - the dimension of the isotropic subspaces (1 or 2)
 *
 * Returns:
 *     + (matrix_TYP**) - An array of matrices, indexed by conductors.
 *                        at index c, it is
 *                        the matrix representing the
 *                        Hecke operator T_{p,k}
 *                        on the space with conductor cond[c]
 *
 **************************************************************************
 */

matrix_TYP** hecke_matrices_nbr_data_all_conductors(const genus_t genus, int p, int k);

/***************************************************************************
 *
 * Function: get_hecke_ev_nbr_data
 *
 * Description: Compute the Hecke eigenvalue of an eigenform
 *              for trivial conductor.
 *              In this version, the neighbor manager used is of type
 *              nbr_data.
 *
 * Arguments:
 *     + genus (const genus_t) - the associated genus
 *     + evs (const eigenvalues_t) - the eigenvectors data
 *     + p (int) - the prime
 *     + k (int) - the type of Hecke operator (T_{p,k})
 *     + ev_idx (int) - the index for the eigenvector in evs
 *
 * Returns:
 *     + e (nf_elem_t) - a number field element e such that
 *                       T_{p,k} (evs[ev_idx]) = e * evs[ev_idx]
 *
 **************************************************************************
 */

void get_hecke_ev_nbr_data(nf_elem_t e, const genus_t genus, const eigenvalues_t evs, int p, int k, int ev_idx);

/***************************************************************************
 *
 * Function: get_hecke_ev_nbr_data_all_conductors
 *
 * Description: Compute the Hecke eigenvalue of an eigenform
 *              for a non-trivial conductor.
 *              In this version, the neighbor manager used is of type
 *              nbr_data.
 *
 * Arguments:
 *     + genus (const genus_t) - the associated genus
 *     + evs (const eigenvalues_t) - the eigenvectors data
 *     + p (int) - the prime
 *     + k (int) - the type of Hecke operator (T_{p,k})
 *     + ev_idx (int) - the index for the eigenvector in evs
 *     + c (slong) - the index of the conductor
 *
 * Returns:
 *     + e (nf_elem_t) - a number field element e such that
 *                       T_{p,k} (evs[ev_idx]) = e * evs[ev_idx]
 *
 **************************************************************************
 */

void get_hecke_ev_nbr_data_all_conductors(nf_elem_t e, const genus_t genus, const eigenvalues_t evs, int p, int k, int ev_idx, slong c);

/***************************************************************************
 *
 * Function: get_hecke_ev
 *
 * Description: Compute the Hecke eigenvalue of an eigenform
 *              for trivial conductor.
 *              In this version, the neighbor manager used is of type
 *              neighbor_manager.
 *
 * Arguments:
 *     + genus (const genus_t) - the associated genus
 *     + evs (const eigenvalues_t) - the eigenvectors data
 *     + p (int) - the prime
 *     + ev_idx (int) - the index for the eigenvector in evs
 *
 * Returns:
 *     + e (nf_elem_t) - a number field element e such that
 *                       T_{p,1} (evs[ev_idx]) = e * evs[ev_idx]
 *
 **************************************************************************
 */

void get_hecke_ev(nf_elem_t e, const genus_t genus, const eigenvalues_t evs, int p, int ev_idx);

/***************************************************************************
 *
 * Function: get_hecke_ev_all_conductors
 *
 * Description: Compute the Hecke eigenvalue of an eigenform
 *              for a non-trivial conductor.
 *              In this version, the neighbor manager used is of type
 *              neighbor_manager.
 *
 * Arguments:
 *     + genus (const genus_t) - the associated genus
 *     + evs (const eigenvalues_t) - the eigenvectors data
 *     + p (int) - the prime
 *     + ev_idx (int) - the index for the eigenvector in evs
 *     + ev_cond (slong) - the index of the conductor
 *
 * Returns:
 *     + e (nf_elem_t) - a number field element e such that
 *                       T_{p,k} (evs[ev_idx]) = e * evs[ev_idx]
 *
 **************************************************************************
 */

void get_hecke_ev_all_conductors(nf_elem_t e, const genus_t genus,
				 const eigenvalues_t evs,
				 int p, int ev_idx, slong ev_cond);

/***************************************************************************
 *
 * Function: hecke_matrix
 *
 * Description: Compute the Hecke matrix T_{p,1} for trivial conductor.
 *
 * Arguments:
 *     + genus (const genus_t) - the associated genus
 *     + p (int) - the prime
 *
 * Returns:
 *     + (matrix_TYP*) - the matrix representing T_{p,1} in the basis
 *                       specified by genus.
 *
 **************************************************************************
 */

matrix_TYP* hecke_matrix(const genus_t genus, int p);

/***************************************************************************
 *
 * Function: get_hecke_fmpq_mat_all_conductors
 *
 * Description: Compute the Hecke matrix T_{p,k} for every conductor.
 *              Return them as the flint type fmpq_mat_t.
 *
 * Arguments:
 *     + genus (const genus_t) - the associated genus
 *     + p (int) - the prime
 *     + k (int) - type of Hecke operator (T_{p,k})
 *
 * Returns:
 *     + hecke_fmpq_mat (fmpq_mat_t*) - an array of matrices,
 *                                      indexed by conductor, of
 *                                      the matrices T_{p,k}
 *
 **************************************************************************
 */

void get_hecke_fmpq_mat_all_conductors(fmpq_mat_t* hecke_fmpq_mat, const genus_t genus, int p, int k);

/***************************************************************************
 *
 * Function: hecke_eigenforms
 *
 * Description: Compute the Hecke eigenforms for a single conductor.
 *
 * Arguments:
 *     + D (const decomposition_t) - a decomposition of the space to
 *                                   Hecke invariant subspaces
 *     + genus (const genus_t) - the associated genus
 *     + c (slong) - index of the conductor
 *
 * Returns:
 *     + evs (eigenvalues_t) - the eigenvectors (see eigenvalues.h)
 *
 **************************************************************************
 */

void hecke_eigenforms(eigenvalues_t evs, const decomposition_t D, const genus_t genus, slong c);

/***************************************************************************
 *
 * Function: hecke_eigenforms_all_conductors
 *
 * Description: Compute the Hecke eigenforms for every conductor.
 *
 * Arguments:
 *     + genus (const genus_t) - the associated genus
 *
 * Returns:
 *     + (eigenvalues_t*) - an array of eigenvectors data,
 *                          indexed by conductor (see eigenvalues.h)
 *
 **************************************************************************
 */

eigenvalues_t* hecke_eigenforms_all_conductors(const genus_t genus);

#endif // __HECKE_H__
