#ifndef __NEIGHBOR_H__
#define __NEIGHBOR_H__

#include <carat/matrix.h>

#include "aut_grp.h"
#include "isometry.h"
#include "spinor.h"
#include "square_matrix.h"
#include "typedefs.h"

typedef struct {
  vector_t iso_vec;
  vector_t v;
  vector_t w;
  vector_t b;
  square_matrix_t Q;
  Z64 iso_j;
  int i; // the i from Gonzalo's code
  Z64 p;
  bool first_iter;
  square_matrix_t* auts;
  isometry_t* conj_auts;
  slong num_auts;
  slong aut_cache_gen; // the automorphisms are those of this generation of the cache in neighbor.c
  // room for the orbit of a line under the automorphisms (hecke.c), num_auts entries
  slong* orbit_aut;
  // When orbit_fast, every sum_i v[i] A[i][k] with 0 <= v[i] < p and A in auts is at least -orbit_bias, and
  // below 2^32 - orbit_bias, orbit_bias is a multiple of p and p < 2^16, so hecke.c reduces these sums mod p
  // with orbit_M = floor((2^64 - 1) / p) + 1, by the method of Lemire, Kaser and Kurz, without dividing.
  bool orbit_fast;
  W64 orbit_bias;
  W64 orbit_M;
  // a hash set of the keys of the lines of an orbit (hecke.c), with 2^orbit_hash_bits >= 2 num_auts slots:
  // a slot holds a key of the current orbit when its entry of orbit_hash_gen is orbit_gen
  int orbit_hash_bits;
  W64* orbit_hash_key;
  W32* orbit_hash_gen;
  W32 orbit_gen;
} neighbor_manager;

typedef neighbor_manager neighbor_manager_t[1];

void nbr_process_init(neighbor_manager_t nbr_man, const square_matrix_t Q, Z64 p, int i, const isometry_t isom);

void nbr_process_advance(neighbor_manager_t nbr_man);

void nbr_process_clear(neighbor_manager_t nbr_man);

/* The spinor norm of nbr_man->conj_auts[idx], or of the identity when idx is -1, computed once for
   all the batches of isotropic lines of the same lattice */
W64 nbr_process_conj_aut_spinor_norm(const neighbor_manager_t nbr_man, slong idx, const spinor_t spinor);

/* Compute one p-neighbour for Q_orig corresponding to vector x 
*/
bool nbr_process_build_nb(square_matrix_t Q, const neighbor_manager_t nbr_man);

bool nbr_process_build_nb_and_isom(square_matrix_t Q, isometry_t s, const neighbor_manager_t nbr_man);

/* find an isotropic vector for Q mod p */
/* return a row vector 1x5 */
bool get_isotropic_vector(vector_t x, const square_matrix_t Q, Z64 p);

/* get isotropic vector , correposnding to the pivot vector w. */
bool get_next_isotropic_vector(neighbor_manager_t nbr_man);

/* update the pivot vector v */
void update_pivot(vector_t v, Z64 p, int i);

/* get the next isotropic vector */
void update_isotropic_vector(square_matrix_t Q, Z64 p, vector_t v);

bool nbr_process_has_ended(const neighbor_manager_t nbr_man);

#endif // __NEIGHBOR_H__
