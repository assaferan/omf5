/*****************************************************************
 *
 * Package : omf5 - orthogonal modular forms of rank 5
 * Filename : hecke.c
 *
 * Description: Functions for computing Hecke operators.
 *
 *****************************************************************
 */

// System dependencies

#include <assert.h>
#include <limits.h>
#include <string.h>

// Required packages dependencies

#include <carat/matrix.h>

#include <flint/fmpz_mat.h>

// Self dependencies

#include <time.h>

#include "nbr_data.h"
#include "neighbor.h"

#include "arith.h"
#include "decomposition.h"
#include "fmpq_poly.h"
#include "hecke.h"
#include "transport.h"
#include "matrix_tools.h"

#include "typedefs.h"

// macros for faster branching when unpacking spinor norm information

#define likely(x)   __builtin_expect(!!(x), 1)
#define unlikely(x) __builtin_expect(!!(x), 0)

// Whether the prime p divides the discriminant disc and p^2 does not.
// At such a prime the eigenvalue of T_p is reported as T_p + 1, negated when p
// divides the conductor of the form, which is the number lambda for which
// the factor of the L-function at p is
// (1 - (lambda + eps p) x + p^3 x^2) (1 + eps p x) for a sign eps.
// When p^2 divides the discriminant the eigenvalues of T_p and of T_{p^2} are
// reported as they are. When the radical of the lattice modulo p is a line the
// factor was 1 - T_p x + (p^3 + p T_{p^2} / 2) x^2 in the examples checked
// against the functional equation.
static bool divides_exactly_once(const fmpz_t disc, int p)
{
  fmpz_t rem;
  bool once;

  fmpz_init(rem);
  once = (fmpz_fdiv_ui(disc, p) == 0);
  if (once) {
    fmpz_divexact_si(rem, disc, p);
    once = (fmpz_fdiv_ui(rem, p) != 0);
  }
  fmpz_clear(rem);

  return once;
}

/* update Hecke column (and timings for profiling) given a single isotropic vector,
   using nbr_data type as a neighbor manager - only for trivial conductor */
int process_isotropic_vector_nbr_data(nbr_data_t nbr_man, slong* T, const genus_t genus,
				      double* theta_time, double* isom_time, double* total_time, slong* num_isom)
{
  int i;
  clock_t cputime;
  square_matrix_t nbr;
  fmpz_mat_t nbr_fmpz, nbr_isom;

  assert(genus->genus_reps->num_stored > 0);
  
  fmpz_mat_init(nbr_fmpz, QF_RANK, QF_RANK);
  fmpz_mat_init(nbr_isom, QF_RANK, QF_RANK);
  
  nbr_data_build_neighbor(nbr_fmpz, nbr_isom, nbr_man);
  square_matrix_set_fmpz_mat(nbr, nbr_fmpz);

  cputime = clock();
  i = hash_table_indexof(genus->genus_reps, nbr, 0, theta_time, isom_time, num_isom);
  (*total_time) += clock() - cputime;

  assert( (i >= 0) && (i <= genus->dims[0]));

  T[i]++;

  fmpz_mat_clear(nbr_fmpz);
  fmpz_mat_clear(nbr_isom);

  square_matrix_clear(nbr);
  
  return 0;
}

/* update Hecke column (and timings for profiling) given a single isotropic vector,
   using nbr_data type as a neighbor manager - for all conductors at once.
   Data is stored bit-sliced in spin_vals */
int process_isotropic_vector_nbr_data_all_conductors(nbr_data_t nbr_man, W64* spin_vals,
						     const genus_t genus,
						     double* theta_time, double* isom_time,
						     double* total_time, slong* num_isom, int gen_idx)
{
  int i;
  clock_t cputime;
  square_matrix_t nbr;
  isometry_t s_nbr, s_inv;
  isometry_t hash_isom;
  fmpz_mat_t nbr_fmpz, nbr_isom;

  assert(genus->genus_reps->num_stored > 0);
  
  fmpz_mat_init(nbr_fmpz, QF_RANK, QF_RANK);
  fmpz_mat_init(nbr_isom, QF_RANK, QF_RANK);
  
  nbr_data_build_neighbor(nbr_fmpz, nbr_isom, nbr_man);
  square_matrix_set_fmpz_mat(nbr, nbr_fmpz);
  // s_nbr is only composed and read by spinor_norm_isom below
  isometry_init_set_fmpz_mat_no_inv(s_nbr, nbr_isom, (slong)FQ_NMOD_CTX_PRIME_UI(nbr_man->GF));
  assert(gen_idx < genus->genus_reps->num_stored);
#ifdef DEBUG_LEVEL_FULL
  assert(isometry_is_isom(s_nbr, genus->genus_reps->keys[gen_idx], nbr));
#endif // DEBUG_LEVEL_FULL
  
  cputime = clock();
  i = hash_table_index_and_isom_pair(genus->genus_reps, nbr, hash_isom, theta_time, isom_time, num_isom);
  (*total_time) += clock() - cputime;

  assert( (0 <= i) && (i < genus->genus_reps->num_stored) );

  // TODO - compute only the upper half, and complete using hermitian property
  // Determine which subspaces this representative contributes.

  assert(gen_idx < genus->genus_reps->num_stored);
#ifdef DEBUG_LEVEL_FULL
  assert(isometry_is_isom(s_nbr, genus->genus_reps->keys[gen_idx], nbr));
  assert(isometry_is_isom(genus->isoms[gen_idx], genus->genus_reps->keys[0],
			  genus->genus_reps->keys[gen_idx]));
#endif // DEBUG_LEVEL_FULL
  isometry_muleq_left(s_nbr, genus->isoms[gen_idx]);
#ifdef DEBUG_LEVEL_FULL
  assert(isometry_is_isom(s_nbr, genus->genus_reps->keys[0], nbr));
  assert(isometry_is_isom(hash_isom, nbr, genus->genus_reps->keys[i]));
#endif // DEBUG_LEVEL_FULL
  isometry_muleq_right(s_nbr, hash_isom);
#ifdef DEBUG_LEVEL_FULL
  assert(isometry_is_isom(s_nbr, genus->genus_reps->keys[0], genus->genus_reps->keys[i]));
  assert(isometry_is_isom(genus->isoms[i], genus->genus_reps->keys[0],
			  genus->genus_reps->keys[i]));
#endif // DEBUG_LEVEL_FULL
  isometry_inv(s_inv, genus->isoms[i]);
#ifdef DEBUG_LEVEL_FULL
  assert(isometry_is_isom(s_inv, genus->genus_reps->keys[i],
			  genus->genus_reps->keys[0]));
#endif // DEBUG_LEVEL_FULL
  isometry_muleq_right(s_nbr, s_inv);
#ifdef DEBUG_LEVEL_FULL
  assert(isometry_is_isom(s_nbr, genus->genus_reps->keys[0],
			  genus->genus_reps->keys[0]));
#endif // DEBUG_LEVEL_FULL
  
  *spin_vals = ((i << (genus->spinor->num_primes)) | spinor_norm_isom(genus->spinor, s_nbr));

  isometry_clear(s_nbr);
  isometry_clear(s_inv);
  isometry_clear(hash_isom);
  
  fmpz_mat_clear(nbr_fmpz);
  fmpz_mat_clear(nbr_isom);

  square_matrix_clear(nbr);
  
  return 0;
}

// The inverses mod p of 0 < a < p (and 0 at a = 0), for the last prime p asked, when the lines mod p fit in a
// word as the keys of line_key (p^QF_RANK < 2^64, that is p <= 7131), and NULL otherwise.
static const Z64* inverses_mod_p(Z64 p)
{
  static Z64* inv = NULL;
  static Z64 inv_p = 0;
  W64 pk;
  Z64 a;
  int k;
  bool fits;

  if (p == inv_p)
    return inv;
  free(inv);
  inv = NULL;
  inv_p = p;
  pk = 1;
  fits = (p >= 2);
  for (k = 0; fits && (k < QF_RANK); k++)
    fits = !__builtin_mul_overflow(pk, (W64)p, &pk);
  if (!fits)
    return NULL;
  inv = (Z64*)malloc(p * sizeof(Z64));
  inv[0] = 0;
  if (p > 1)
    inv[1] = 1;
  // p = (p / a) a + p % a
  for (a = 2; a < p; a++)
    inv[a] = (p - ((p / a) * inv[p % a]) % p) % p;
  return inv;
}

// x mod p for 0 <= x < 2^32 and 2 <= p < 2^16, with M = floor((2^64 - 1) / p) + 1 (Lemire, Kaser and Kurz,
// Faster remainder by direct computation, 2019).
static inline W64 mod_p_fast(W64 x, W64 M, W64 p)
{
  return (W64)(((unsigned __int128)(M * x) * p) >> 64);
}

// The line of v A mod p, for v with coordinates in [0, p), as the integer sum_k w_k p^(QF_RANK - 1 - k), where w
// is the vector of the line whose first nonzero coordinate is 1 (normalize_mod_p): two lines compare as these
// vectors do under vector_cmp. inv is inverses_mod_p(p). The key of a line whose first nonzero coordinate is at
// k is in [p^(QF_RANK - 1 - k), 2 p^(QF_RANK - 1 - k)), so a later first nonzero coordinate is a smaller key. When
// that coordinate of v A is after min_pivot, returns 0 without finding the key, and when it is before min_pivot
// and skip_before, returns 2^64 - 1. These are less, and greater, than the key of any line whose first nonzero
// coordinate is at min_pivot.
static inline W64 line_key(const vector_t v, const square_matrix_t A, const neighbor_manager_t nbr_man,
			   const Z64* inv, int min_pivot, bool skip_before)
{
  W64 w[QF_RANK];
  W64 key, M, p, bias;
  Z64 c, x;
  int i, k;

  p = (W64)nbr_man->p;
  if (nbr_man->orbit_fast) {
    M = nbr_man->orbit_M;
    bias = nbr_man->orbit_bias;
    for (k = 0; k < QF_RANK; k++) {
      x = 0;
      for (i = 0; i < QF_RANK; i++)
	x += v[i] * A[i][k];
      w[k] = mod_p_fast((W64)x + bias, M, p);
    }
  }
  else {
    M = 0;
    for (k = 0; k < QF_RANK; k++) {
      x = 0;
      for (i = 0; i < QF_RANK; i++)
	x += v[i] * A[i][k];
      x %= (Z64)p;
      w[k] = (W64)((x < 0) ? x + (Z64)p : x);
    }
  }
  for (k = 0; (k < QF_RANK) && (w[k] == 0); k++);
  assert(k < QF_RANK);
  if (k > min_pivot)
    return 0;
  if ((k < min_pivot) && skip_before)
    return ~(W64)0;
  c = inv[w[k]];
  assert((c * (Z64)w[k]) % (Z64)p == 1);
  key = 1;
  if (nbr_man->orbit_fast)
    for (k++; k < QF_RANK; k++)
      key = key * p + mod_p_fast(w[k] * (W64)c, M, p);
  else
    for (k++; k < QF_RANK; k++)
      key = key * p + (w[k] * (W64)c) % p;
  return key;
}

// Starts an empty hash set of keys in nbr_man.
static inline void orbit_hash_clear(neighbor_manager_t nbr_man)
{
  if (nbr_man->orbit_hash_key == NULL) {
    nbr_man->orbit_hash_key = (W64*)malloc(((size_t)1 << nbr_man->orbit_hash_bits) * sizeof(W64));
    nbr_man->orbit_hash_gen = (W32*)calloc((size_t)1 << nbr_man->orbit_hash_bits, sizeof(W32));
    nbr_man->orbit_gen = 0;
  }
  nbr_man->orbit_gen++;
  if (nbr_man->orbit_gen == 0) {
    memset(nbr_man->orbit_hash_gen, 0, ((size_t)1 << nbr_man->orbit_hash_bits) * sizeof(W32));
    nbr_man->orbit_gen = 1;
  }
  return;
}

// Adds key to the hash set of nbr_man, and returns whether it was not there. The set has fewer than half as
// many keys as slots.
static inline bool orbit_hash_insert(neighbor_manager_t nbr_man, W64 key)
{
  W64 mask, slot;

  mask = ((W64)1 << nbr_man->orbit_hash_bits) - 1;
  slot = (key * UINT64_C(0x9E3779B97F4A7C15)) >> (64 - nbr_man->orbit_hash_bits);
  while (nbr_man->orbit_hash_gen[slot] == nbr_man->orbit_gen) {
    if (nbr_man->orbit_hash_key[slot] == key)
      return false;
    slot = (slot + 1) & mask;
  }
  nbr_man->orbit_hash_gen[slot] = nbr_man->orbit_gen;
  nbr_man->orbit_hash_key[slot] = key;
  return true;
}

// The orbit of the line of nbr_man->iso_vec under the automorphisms nbr_man->auts, whose lines are ordered by
// their vectors whose first nonzero coordinate is 1, under vector_cmp. Sets nbr_man->iso_vec to that vector of
// its line. Returns 0 when another line of the orbit is less than that of nbr_man->iso_vec, and the size of the
// orbit otherwise. Then, unless orbit_aut is NULL, orbit_aut[j] is the index in nbr_man->auts of an automorphism
// taking the line of nbr_man->iso_vec to the j-th line of the orbit, in the order found, and -1 for the
// identity at j = 0.
static slong nbr_aut_orbit(neighbor_manager_t nbr_man, slong* orbit_aut)
{
  const Z64* inv;
  Z64 p;
  W64 key, key0;
  vector_t* orbit;
  vector_t g_vec;
  slong i, j, orb_size, stab_size;
  int vec_cmp, pivot;
  Z64 c;

  p = nbr_man->p;
  vector_mod_p(nbr_man->iso_vec, p);

  inv = inverses_mod_p(p);
  stab_size = 0;
  orb_size = 1;
  if (inv != NULL) {
    // normalize_mod_p, with the inverse from inv
    for (pivot = 0; (pivot < QF_RANK) && (nbr_man->iso_vec[pivot] == 0); pivot++);
    assert(pivot < QF_RANK);
    c = inv[nbr_man->iso_vec[pivot]];
    for (j = pivot; j < QF_RANK; j++)
      nbr_man->iso_vec[j] = (nbr_man->iso_vec[j] * c) % p;
    key0 = 0;
    for (j = 0; j < QF_RANK; j++)
      key0 = key0 * (W64)p + (W64)(nbr_man->iso_vec[j]);
    if (orbit_aut != NULL)
      orbit_hash_clear(nbr_man);
    for (i = 0; i < nbr_man->num_auts; i++) {
      // without the orbit, a line greater than that of iso_vec is not needed
      key = line_key(nbr_man->iso_vec, nbr_man->auts[i], nbr_man, inv, pivot, orbit_aut == NULL);
      if (key < key0)
	return 0;
      if (key == key0)
	stab_size++;
      else if ((orbit_aut != NULL) && orbit_hash_insert(nbr_man, key)) {
	orbit_aut[orb_size] = i;
	orb_size++;
      }
    }
  }
  else {
    normalize_mod_p(nbr_man->iso_vec, p);
    orbit = (orbit_aut == NULL) ? NULL : (vector_t*)malloc(nbr_man->num_auts * sizeof(vector_t));
    for (i = 0; i < nbr_man->num_auts; i++) {
      square_matrix_mul_vec_left(g_vec, nbr_man->iso_vec, nbr_man->auts[i]);
      vector_mod_p(g_vec, p);
      normalize_mod_p(g_vec, p);
      vec_cmp = vector_cmp(g_vec, nbr_man->iso_vec);
      if (vec_cmp < 0) {
	free(orbit);
	return 0;
      }
      if (vec_cmp == 0)
	stab_size++;
      else if (orbit != NULL) {
	for (j = 1; (j < orb_size) && (vector_cmp(g_vec, orbit[j]) != 0); j++);
	if (j == orb_size) {
	  vector_set(orbit[orb_size], g_vec);
	  orbit_aut[orb_size] = i;
	  orb_size++;
	}
      }
    }
    free(orbit);
  }
  assert(stab_size > 0);
  if (orbit_aut != NULL) {
    orbit_aut[0] = -1;
    assert(orb_size == nbr_man->num_auts / stab_size);
  }
  return nbr_man->num_auts / stab_size;
}

/* update Hecke column (and timings for profiling) given a single isotropic vector,
   using neighbor_manager type as a neighbor manager - for all conductors at once.
   Data is stored bit-sliced in spin_vals */
int process_isotropic_vector_all_conductors(neighbor_manager_t nbr_man, W64* spin_vals,
					    const genus_t genus,
					    double* theta_time, double* isom_time,
					    double* total_time, slong* num_isom, int gen_idx)
{
  int i, j;
  clock_t cputime;
  square_matrix_t nbr;
  isometry_t s_nbr, s_inv;
  isometry_t hash_isom;
  bool non_singular;
  slong orb_size;
  slong* orbit_aut;
  W64 spinorm;
#ifdef DEBUG_LEVEL_FULL
  isometry_t* orbit_isom;
  isometry_t* orbit_isom_orig;
  square_matrix_t aut_tr;
#endif // DEBUG_LEVEL_FULL

  cputime = clock();
  
  assert(genus->genus_reps->num_stored > gen_idx);

  // orbit_aut[j] is the index in nbr_man->conj_auts of an automorphism taking the line of the isotropic vector to
  // the j-th line of its orbit, and -1 for the identity
  orbit_aut = nbr_man->orbit_aut;
  orb_size = nbr_aut_orbit(nbr_man, orbit_aut);
  if (orb_size == 0)
    return 0;

#ifdef DEBUG_LEVEL_FULL
  orbit_isom = (isometry_t*)malloc(nbr_man->num_auts * sizeof(isometry_t));
  orbit_isom_orig = (isometry_t*)malloc(nbr_man->num_auts * sizeof(isometry_t));
  isometry_init(orbit_isom[0]);
  isometry_init(orbit_isom_orig[0]);
  for (j = 1; j < orb_size; j++) {
    square_matrix_transpose(aut_tr, nbr_man->auts[orbit_aut[j]]);
    isometry_init_set_square_matrix(orbit_isom_orig[j], aut_tr, 1);
    isometry_init_set(orbit_isom[j], nbr_man->conj_auts[orbit_aut[j]]);
  }
#endif // DEBUG_LEVEL_FULL
  
  non_singular = nbr_process_build_nb_and_isom(nbr, s_nbr, nbr_man);

  if (!non_singular) {
#ifdef DEBUG_LEVEL_FULL
    free(orbit_isom);
    free(orbit_isom_orig);
#endif // DEBUG_LEVEL_FULL
    return 0;
  }

#ifdef DEBUG_LEVEL_FULL
  assert(isometry_is_isom(s_nbr, genus->genus_reps->keys[gen_idx], nbr));
#endif // DEBUG_LEVEL_FULL
  

  i = hash_table_index_and_isom_pair(genus->genus_reps, nbr, hash_isom, theta_time, isom_time, num_isom);

  assert( (i >= 0) && (i <= genus->dims[0]) );

  // TODO - compute only the upper half, and complete using hermitian property
  // Determine which subspaces this representative contributes.

  // TODO - reduce the number of actual computations required here

#ifdef DEBUG_LEVEL_FULL
  assert(isometry_is_isom(s_nbr, genus->genus_reps->keys[gen_idx], nbr));
  for (j = 0; j < orb_size; j++)
    assert(isometry_is_isom(orbit_isom_orig[j], genus->genus_reps->keys[gen_idx], genus->genus_reps->keys[gen_idx]));
  assert(isometry_is_isom(genus->isoms[gen_idx], genus->genus_reps->keys[0],
			  genus->genus_reps->keys[gen_idx]));
#endif // DEBUG_LEVEL_FULL
  
  // s_nbr is only composed and read by spinor_norm_isom below
  isometry_drop_inv(s_nbr);
  isometry_muleq_left(s_nbr, genus->isoms[gen_idx]);
  // now the automorphisms are already conjugated
#ifdef DEBUG_LEVEL_FULL
  for (j = 0; j < orb_size; j++)
     isometry_muleq_left(orbit_isom_orig[j], genus->isoms[gen_idx]);
  assert(isometry_is_isom(s_nbr, genus->genus_reps->keys[0], nbr));
  for (j = 0; j < orb_size; j++)
     assert(isometry_is_isom(orbit_isom_orig[j], genus->genus_reps->keys[0], genus->genus_reps->keys[gen_idx]));
  isometry_inv(s_inv, genus->isoms[gen_idx]);
  for (j = 0; j < orb_size; j++)
     isometry_muleq_right(orbit_isom_orig[j], s_inv);
  for (j = 0; j < orb_size; j++)
    assert(isometry_is_isom(orbit_isom_orig[j], genus->genus_reps->keys[0],
			    genus->genus_reps->keys[0]));
  
  assert(isometry_is_isom(hash_isom, nbr, genus->genus_reps->keys[i]));
  for (j = 0; j < orb_size; j++)
    assert(isometry_is_equal(orbit_isom_orig[j], orbit_isom[j]));
#endif // DEBUG_LEVEL_FULL
  
  isometry_muleq_right(s_nbr, hash_isom);

#ifdef DEBUG_LEVEL_FULL
  assert(isometry_is_isom(s_nbr, genus->genus_reps->keys[0], genus->genus_reps->keys[i]));
  assert(isometry_is_isom(genus->isoms[i], genus->genus_reps->keys[0],
			  genus->genus_reps->keys[i]));
#endif // DEBUG_LEVEL_FULL
  
  isometry_inv(s_inv, genus->isoms[i]);

#ifdef DEBUG_LEVEL_FULL
  assert(isometry_is_isom(s_inv, genus->genus_reps->keys[i],
			  genus->genus_reps->keys[0]));
#endif // DEBUG_LEVEL_FULL
  
  isometry_muleq_right(s_nbr, s_inv);

#ifdef DEBUG_LEVEL_FULL
  assert(isometry_is_isom(s_nbr, genus->genus_reps->keys[0],
			  genus->genus_reps->keys[0]));
#endif // DEBUG_LEVEL_FULL
  
  spinorm = spinor_norm_isom(genus->spinor, s_nbr);
  for (j = 0; j < orb_size; j++) {
    *(spin_vals+j) = ((i << (genus->spinor->num_primes)) |
		      (spinorm ^ nbr_process_conj_aut_spinor_norm(nbr_man, orbit_aut[j], genus->spinor)));
  }

  isometry_clear(s_nbr);
  isometry_clear(s_inv);
  isometry_clear(hash_isom);

  square_matrix_clear(nbr);

#ifdef DEBUG_LEVEL_FULL
  free(orbit_isom);
  free(orbit_isom_orig);
#endif // DEBUG_LEVEL_FULL

  (*total_time) += clock() - cputime;
  
  return orb_size;
}

/* update Hecke column (and timings for profiling) given a single isotropic vector,
   using neighbor_manager type as a neighbor manager - only for trivial conductor */
int process_isotropic_vector(neighbor_manager_t nbr_man, slong* T, const genus_t genus,
			     double* theta_time, double* isom_time, double* total_time, slong* num_isom)

{

  int i;
  clock_t cputime;
  square_matrix_t nbr;
  bool non_singular;
  slong orbit_size;

  orbit_size = nbr_aut_orbit(nbr_man, NULL);
  if (orbit_size == 0)
    return 0;
  
  non_singular = nbr_process_build_nb(nbr, nbr_man);
  if (!non_singular)
    return 0;

  cputime = clock();
  i = hash_table_indexof(genus->genus_reps, nbr, 0, theta_time, isom_time, num_isom);
  (*total_time) += clock() - cputime;

  assert((i >= 0) && (i <= genus->dims[0]));

  T[i] += orbit_size;
  
  return 1;
}


/* update Hecke column (and timings for profiling) given a chunk of isotropic vectorsm specified by i,
   using neighbor_manager type as a neighbor manager - only for trivial conductor */
// !! TODO - use i to cut the parameters to chunks, need to convert from a number to a vector in the parameter space
slong process_neighbour_chunk(slong* T, int p, int i, int gen_idx, const genus_t genus,
			    double* theta_time, double* isom_time, double* total_time, slong* num_isom)
{
  square_matrix_t Q;
  neighbor_manager_t nbr_man;
  slong lc;
  
  lc = 0;

  assert(gen_idx < genus->genus_reps->num_stored);
  square_matrix_set(Q,genus->genus_reps->keys[gen_idx]);

#ifdef DEBUG_LEVEL_FULL
  printf("initialized Q: \n");
  square_matrix_print(Q);
#endif // DEBUG_LEVEL_FULL

  nbr_process_init(nbr_man, Q, p, i, genus->isoms[gen_idx]);

  while (!(nbr_process_has_ended(nbr_man))) {
    lc += process_isotropic_vector(nbr_man, T, genus, theta_time, isom_time, total_time, num_isom);
    nbr_process_advance(nbr_man);
  }

  nbr_process_clear(nbr_man);
 
  return lc;
}

/* compute Hecke column,
   using nbr_data type as a neighbor manager - for all conductors at once.
   Data is stored bit-sliced in spin_vals */
// the table of T_q with which hecke_col_add_rows (for T_p) carries the classes, or NULL (see transport.h)
static const tq_table_struct* hecke_transport_table = NULL;

void hecke_set_transport_table(const tq_table_struct* T)
{
  hecke_transport_table = T;
}

// Whether T_p is computed by hecke_col_all_conductors_transport. When a table is set but p is q or does
// not fit in the memory bound, this is said once for each prime.
static bool hecke_use_transport(int p)
{
  static int reported_p = 0;

  if (hecke_transport_table == NULL)
    return false;
  if ((hecke_transport_table->q != p) && hecke_transport_fits(p))
    return true;
  if (p != reported_p) {
    if (hecke_transport_table->q == p)
      fprintf(stderr, "-transport: T_%d is computed without it, since %d is the prime q of its table\n", p, p);
    else
      fprintf(stderr, "-transport: T_%d is computed without it, since its lines would need more memory than the bound (the largest prime within it is %d)\n", p, hecke_transport_max_prime());
    reported_p = p;
  }
  return false;
}

const tq_table_struct* hecke_transport_table_for(int p)
{
  return hecke_use_transport(p) ? hecke_transport_table : NULL;
}

// As hecke_col_nbr_data_all_conductors, but when hist is not NULL the neighbors are counted in
// hist[(class << num_primes) | spinor bits] instead of written to spin_vals (which is then not used).
static slong hecke_col_nbr_data_all_conductors_count(W64* spin_vals, slong* hist, int p, int k, int gen_idx,
						     const genus_t genus)
{
  W64 val;
  square_matrix_t Q;
  nbr_data_t nbr_man;
  slong lc;
  slong num_isom;
  double theta_time, isom_time, total_time;

  num_isom = lc = 0;
  theta_time = isom_time = total_time = 0;

  lc = 0;
  
  assert(gen_idx < genus->genus_reps->num_stored);
  square_matrix_set(Q,genus->genus_reps->keys[gen_idx]);

#ifdef DEBUG_LEVEL_FULL
  printf("initialized Q: \n");
  square_matrix_print(Q);
#endif // DEBUG_LEVEL_FULL

  assert(k > 0);
  
  nbr_data_init(nbr_man, Q, p, k);

  while (!(nbr_data_has_ended(nbr_man))) {
    process_isotropic_vector_nbr_data_all_conductors(nbr_man, (hist == NULL) ? &(spin_vals[lc]) : &val, genus,
						     &theta_time, &isom_time, &total_time,
						     &num_isom, gen_idx);
    if (hist != NULL)
      hist[val]++;
    nbr_data_get_next_neighbor(nbr_man);
    lc++;
  }

#ifdef DEBUG
  printf("theta_time = %f, isom_time = %f, total_time = %f, num_isom = %ld / %ld \n",
	 theta_time/lc, isom_time/lc, total_time, num_isom, lc);
#endif // DEBUG
  
  nbr_data_clear(nbr_man);

  return lc;
}

slong hecke_col_nbr_data_all_conductors(W64* spin_vals, int p, int k, int gen_idx, const genus_t genus)
{
  return hecke_col_nbr_data_all_conductors_count(spin_vals, NULL, p, k, gen_idx, genus);
}

/* compute Hecke column,
   using neighbor_manager type as a neighbor manager - for all conductors at once.
   Data is stored bit-sliced in spin_vals */
// As hecke_col_all_conductors, but when hist is not NULL the neighbors are counted in
// hist[(class << num_primes) | spinor bits] instead of written to spin_vals (which is then not used): only
// the values of one orbit of the automorphisms are kept at a time.
static slong hecke_col_all_conductors_count(W64* spin_vals, slong* hist, int p, int gen_idx, const genus_t genus)
{
  W64* orbit_vals = NULL;
  slong n, j;
  square_matrix_t Q;
  neighbor_manager_t nbr_man;
  slong lc;
  int i;
  slong num_isom;
  double theta_time, isom_time, total_time;

  num_isom = lc = 0;
  theta_time = isom_time = total_time = 0;

  lc = 0;

  assert(gen_idx < genus->genus_reps->num_stored);
  square_matrix_set(Q,genus->genus_reps->keys[gen_idx]);

#ifdef DEBUG_LEVEL_FULL
  printf("initialized Q: \n");
  square_matrix_print(Q);
#endif // DEBUG_LEVEL_FULL

  for (i = 0; i < p; i++) {
    nbr_process_init(nbr_man, Q, p, i, genus->isoms[gen_idx]);

    while (!(nbr_process_has_ended(nbr_man))) {
      if ((hist != NULL) && (orbit_vals == NULL)) {
	// an orbit has at most as many lines as there are automorphisms
	orbit_vals = (W64*)malloc((nbr_man->num_auts + 1) * sizeof(W64));
	if (orbit_vals == NULL) {
	  fprintf(stderr, "Error: out of memory in hecke_col_all_conductors\n");
	  exit(EXIT_FAILURE);
	}
      }
      n = process_isotropic_vector_all_conductors(nbr_man, (hist == NULL) ? &(spin_vals[lc]) : orbit_vals, genus,
						  &theta_time, &isom_time, &total_time,
						  &num_isom, gen_idx);
      if (hist != NULL)
	for (j = 0; j < n; j++)
	  hist[orbit_vals[j]]++;
      lc += n;
      nbr_process_advance(nbr_man);
    }
    nbr_process_clear(nbr_man);
  }
  free(orbit_vals);

#ifdef DEBUG
  printf("theta_time = %f, isom_time = %f, total_time = %f, num_isom = %ld / %ld \n",
	 theta_time/lc, isom_time/lc, total_time, num_isom, lc);
#endif // DEBUG

  return lc;
}

slong hecke_col_all_conductors(W64* spin_vals, int p, int gen_idx, const genus_t genus)
{
  return hecke_col_all_conductors_count(spin_vals, NULL, p, gen_idx, genus);
}

/* update Hecke column by a chunk of neighbors,
   using nbr_data type as a neighbor manager - only for trivial conductor */
slong process_neighbour_chunk_nbr_data(slong* T, int p, int k, int gen_idx, const genus_t genus,
				     double* theta_time, double* isom_time, double* total_time, slong* num_isom)
{
  square_matrix_t Q;
  nbr_data_t nbr_man;
  slong lc;

  lc = 0;

  assert(gen_idx < genus->genus_reps->num_stored);
  square_matrix_set(Q,genus->genus_reps->keys[gen_idx]);

#ifdef DEBUG_LEVEL_FULL
  printf("initialized Q: \n");
  square_matrix_print(Q);
#endif // DEBUG_LEVEL_FULL

  nbr_data_init(nbr_man, Q, p, k);

  while (!(nbr_data_has_ended(nbr_man))) {
    process_isotropic_vector_nbr_data(nbr_man, T, genus, theta_time, isom_time, total_time, num_isom);
    nbr_data_get_next_neighbor(nbr_man);
    lc++;
  }

  nbr_data_clear(nbr_man);
 
  return lc;
}

/* Compute hecke column for trivial conductor, using nbr_data as a neighbor manager. */
// assumes T is initialized to zeros

void hecke_col_nbr_data(slong* T, int p, int k, int gen_idx, const genus_t genus)
{
  slong num_isom, lc;
  double theta_time, isom_time, total_time;
  
  num_isom = lc = 0;
  theta_time = isom_time = total_time = 0;

  lc += process_neighbour_chunk_nbr_data(T, p, k, gen_idx, genus, 
					 &theta_time, &isom_time, &total_time, &num_isom);

#ifdef DEBUG
  printf("theta_time = %f, isom_time = %f, total_time = %f, num_isom = %ld / %ld \n", theta_time/lc, isom_time/lc, total_time, num_isom, lc);
#endif // DEBUG

  return;
}

/* Compute hecke column for trivial conductor, using neighbor_manager as a neighbor manager. */
void hecke_col(slong* T, int p, int gen_idx, const genus_t genus)
{
  slong i;
  int num;
  slong num_isom, lc;
  double theta_time, isom_time, total_time;
  num_isom = lc = 0;
  theta_time = isom_time = total_time = 0;

  if (genus->dims[0] == 0)
    return;
  
  for (i = 0; i < genus->dims[0]; i++) {
    T[i] = 0;
  }
  
  for (num = 0; num < p; num++) {
    lc += process_neighbour_chunk(T, p, num, gen_idx, genus, &theta_time, &isom_time, &total_time, &num_isom);
  }

#ifdef DEBUG
  printf("theta_time = %f, isom_time = %f, total_time = %f, num_isom = %ld / %ld \n", theta_time/lc, isom_time/lc, total_time, num_isom, lc);
#endif // DEBUG

  return;
}

// lookup table for the spinor norm - (-1)^popcnt,
// so returns the product of the spinor norm over the primes dividing the conductor
int char_vals[256] = {
  1, -1, -1,  1, -1,  1,  1, -1, -1,  1,  1, -1,  1, -1, -1,  1, -1,  1,
  1, -1,  1, -1, -1,  1,  1, -1, -1,  1, -1,  1,  1, -1, -1,  1,  1, -1,
  1, -1, -1,  1,  1, -1, -1,  1, -1,  1,  1, -1,  1, -1, -1,  1, -1,  1,
  1, -1, -1,  1,  1, -1,  1, -1, -1,  1, -1,  1,  1, -1,  1, -1, -1,  1,
  1, -1, -1,  1, -1,  1,  1, -1,  1, -1, -1,  1, -1,  1,  1, -1, -1,  1,
  1, -1,  1, -1, -1,  1,  1, -1, -1,  1, -1,  1,  1, -1, -1,  1,  1, -1,
  1, -1, -1,  1, -1,  1,  1, -1,  1, -1, -1,  1,  1, -1, -1,  1, -1,  1,
  1, -1, -1,  1,  1, -1,  1, -1, -1,  1,  1, -1, -1,  1, -1,  1,  1, -1,
  1, -1, -1,  1, -1,  1,  1, -1, -1,  1,  1, -1,  1, -1, -1,  1,  1, -1,
  -1,  1, -1,  1,  1, -1, -1,  1,  1, -1,  1, -1, -1,  1, -1,  1,  1, -1,
  1, -1, -1,  1,  1, -1, -1,  1, -1,  1,  1, -1,  1, -1, -1,  1, -1,  1,
  1, -1, -1,  1,  1, -1,  1, -1, -1,  1, -1,  1,  1, -1,  1, -1, -1,  1,
  1, -1, -1,  1, -1,  1,  1, -1, -1,  1,  1, -1,  1, -1, -1,  1,  1, -1,
  -1,  1, -1,  1,  1, -1,  1, -1, -1,  1, -1,  1,  1, -1, -1,  1,  1, -1,
  1, -1, -1,  1
};

// use the lookup table to find the value for a 64-bit word
int char_val(W64 x)
{
  if (x <= 0xff) return char_vals[x];
  int value = 1;
  while (x) {
    value *= char_vals[x&0xff];
    x >>= 8;
  }
  return value;
}

/* Adds the column of the class gen_idx of T_{p,k} (by the neighbors of nbr_data, or by the orbits of the
   automorphisms when orbits is set) to rows[c], for each conductor c whose space contains the class
   (lut_positions[c][gen_idx] != -1; the others are not used). num_nbrs is the number of neighbors. The
   neighbors are counted by class and spinor bits, without a word for each of them; with a table of T_q
   (-transport) and k = 1 or 2, they are found by transport. */
static void hecke_col_add_rows(slong** rows, int p, int k, bool orbits, int gen_idx, const genus_t genus,
			       slong num_nbrs)
{
  slong c, rpos, b, nb, n;
  slong* lut;
  slong* hist;
  int np = genus->spinor->num_primes;

  nb = ((slong)genus->genus_reps->num_stored) << np;
  hist = (slong*)calloc(nb, sizeof(slong));
  if (hist == NULL) {
    fprintf(stderr, "Error: out of memory in hecke_col_add_rows\n");
    exit(EXIT_FAILURE);
  }
  n = -1;
  if (((k == 1) || (k == 2)) && hecke_use_transport(p))
    n = hecke_col_all_conductors_transport(hist, p, k, gen_idx, genus, hecke_transport_table);
  if (n < 0) {
    memset(hist, 0, nb * sizeof(slong));
    if (orbits)
      n = hecke_col_all_conductors_count(NULL, hist, p, gen_idx, genus);
    else
      n = hecke_col_nbr_data_all_conductors_count(NULL, hist, p, k, gen_idx, genus);
  }
#ifdef DEBUG
  assert(n == num_nbrs);
#endif // DEBUG
  (void)n;
  (void)num_nbrs;
  for (b = 0; b < nb; b++) {
    if (hist[b] == 0) continue;
    for (c = 0; c < genus->num_conductors; c++) {
      lut = genus->lut_positions[c];
      if (unlikely(lut[gen_idx] == -1)) continue;
      rpos = lut[b >> np];
      if (unlikely(rpos == -1)) continue;
      rows[c][rpos] += hist[b] * char_val(((W64)b) & c);
    }
  }
  free(hist);
}

/* Compute columns of the Hecke operators T_{p,1} for all conductors.
   This processes the data that was stored bit-sliced in 64-bit words and outputs it sparsely. */
slong** hecke_col_all_conds_sparse(int p, int col_idx, const genus_t genus)
{
  slong c, i;

  nbr_data_t nbr_man;
  
  slong** hecke;
  slong num_nbrs;
  bool only_trivial;

  hecke = (slong**)malloc(genus->num_conductors * sizeof(slong*));

  only_trivial = genus_is_trivial_cond(genus);

  for (c = 0; c < genus->num_conductors; c++) {
    hecke[c] = (slong*)malloc(genus->dims[c] * sizeof(slong));
    for (i = 0; i < genus->dims[c]; i++)
      hecke[c][i] = 0;
  }

  if (only_trivial) {
    hecke_col(hecke[0], p, col_idx, genus);
    return hecke;
  }

  assert(genus->genus_reps->num_stored > 0);
  nbr_data_init(nbr_man, genus->genus_reps->keys[0], p, 1);
  // in neighbor_manager we also go over the radical
  // Maybe fixed that
  num_nbrs = number_of_neighbors(nbr_man, false);
  nbr_data_clear(nbr_man);
  
  hecke_col_add_rows(hecke, p, 1, true, col_idx, genus, num_nbrs);
 
  return hecke;
}

/* Sets the row r of the CARAT matrix m, whose entries are int, to the entries of v. Exits with an error if
   one of them does not fit in an int, which can happen for T_p at p above about 1290: the eigenvalues,
   with -p=p or -prec=L, are computed without these matrices. */
static void hecke_set_matrix_row(matrix_TYP* m, int r, const slong* v, int p)
{
  int j;

  for (j = 0; j < m->cols; j++) {
    if ((v[j] > INT_MAX) || (v[j] < INT_MIN)) {
      fprintf(stderr, "Error: an entry of the Hecke matrix of T_%d is %ld, which does not fit in the integers of its matrix. Its eigenvalues can be computed with -p=%d.\n", p, v[j], p);
      exit(EXIT_FAILURE);
    }
    m->array.SZ[r][j] = (int)v[j];
  }
}

/* Compute the matrices for the Hecke operators T_{p,k} at all conductors */
matrix_TYP** hecke_matrices_nbr_data_all_conductors(const genus_t genus, int p, int k)
{
  matrix_TYP** hecke;
  nbr_data_t nbr_man;
  int gen_idx;
  slong c, num_nbrs;
  slong** rows;
  int* hecke_ptr;

  hecke = (matrix_TYP**)malloc(genus->num_conductors * sizeof(matrix_TYP*));
  hecke_ptr = (int*)malloc(genus->num_conductors * sizeof(int));

  for (c = 0; c < genus -> num_conductors; c++) {
    // hecke_ptr[c] = (slong*)malloc(genus->dims[c] * genus->dims[c] * sizeof(slong));
    hecke[c] = init_mat(genus->dims[c], genus->dims[c], "");
    hecke_ptr[c] = 0;
  }

  // an empty genus has no lattice to count the neighbors of
  if (genus->genus_reps->num_stored == 0) {
    free(hecke_ptr);
    return hecke;
  }

  // just computing the number of neighbors, to collect all the spin values at once
  nbr_data_init(nbr_man, genus->genus_reps->keys[0], p, k);
  // nbr_data only goes over the isotropic vectors that are not in the radical
  num_nbrs = number_of_neighbors(nbr_man, false);
  rows = (slong**)malloc(genus->num_conductors * sizeof(slong*));
  for (c = 0; c < genus->num_conductors; c++)
    rows[c] = (slong*)malloc((genus->dims[c] + 1) * sizeof(slong));
  nbr_data_clear(nbr_man);
  
  for (gen_idx = 0; gen_idx < genus->genus_reps->num_stored; gen_idx++) {
    for (c = 0; c < genus->num_conductors; c++)
      memset(rows[c], 0, (genus->dims[c] + 1) * sizeof(slong));
    hecke_col_add_rows(rows, p, k, false, gen_idx, genus, num_nbrs);
    for (c = 0; c < genus->num_conductors; c++)
      if (genus->lut_positions[c][gen_idx] != -1) {
	hecke_set_matrix_row(hecke[c], hecke_ptr[c], rows[c], p);
	hecke_ptr[c]++;
      }
    
  }
  free(hecke_ptr);
  for (c = 0; c < genus->num_conductors; c++)
    free(rows[c]);
  free(rows);
  return hecke;
}

/* Compute the matrices for the Hecke operators T_{p,1} at all conductors */
matrix_TYP** hecke_matrices_all_conductors(const genus_t genus, int p)
{
  matrix_TYP** hecke;
  nbr_data_t nbr_man;
  int gen_idx;
  slong c, num_nbrs;
  slong** rows;
  int* hecke_ptr;
  bool only_trivial;

  hecke = (matrix_TYP**)malloc(genus->num_conductors * sizeof(matrix_TYP*));

  // with a table of T_q (-transport), the columns of every conductor come from hecke_col_all_conductors
  only_trivial = genus_is_trivial_cond(genus) &&
    !hecke_use_transport(p);

  if (only_trivial)
    hecke[0] = hecke_matrix(genus, p);
  else
    hecke[0] = init_mat(genus->dims[0], genus->dims[0], "");

  for (c = 1; c < genus -> num_conductors; c++)
    hecke[c] = init_mat(genus->dims[c], genus->dims[c], "");

  if (only_trivial)
    return hecke;

  hecke_ptr = (int*)malloc(genus->num_conductors * sizeof(int));
  
  for (c = 0; c < genus -> num_conductors; c++)
    hecke_ptr[c] = 0;

  // just computing the number of neighbors, to collect all the spin values at once
  if (genus->dims[0] == 0)
    num_nbrs = 0;
  else {
    assert(genus->genus_reps->num_stored > 0);
    nbr_data_init(nbr_man, genus->genus_reps->keys[0], p, 1);
    num_nbrs = number_of_neighbors(nbr_man, false);
    nbr_data_clear(nbr_man);
  }
  
  rows = (slong**)malloc(genus->num_conductors * sizeof(slong*));
  for (c = 0; c < genus->num_conductors; c++)
    rows[c] = (slong*)malloc((genus->dims[c] + 1) * sizeof(slong));
  
  for (gen_idx = 0; gen_idx < genus->genus_reps->num_stored; gen_idx++) {
    for (c = 0; c < genus->num_conductors; c++)
      memset(rows[c], 0, (genus->dims[c] + 1) * sizeof(slong));
    hecke_col_add_rows(rows, p, 1, true, gen_idx, genus, num_nbrs);
    for (c = 0; c < genus->num_conductors; c++)
      if (genus->lut_positions[c][gen_idx] != -1) {
	hecke_set_matrix_row(hecke[c], hecke_ptr[c], rows[c], p);
	hecke_ptr[c]++;
      }
    
  }
  free(hecke_ptr);
  for (c = 0; c < genus->num_conductors; c++)
    free(rows[c]);
  free(rows);
  return hecke;
}

/* Compute the Hecke matrix T_{p,1} at trivial conductor */
matrix_TYP* hecke_matrix(const genus_t genus, int p)
{
  matrix_TYP* hecke;
  int gen_idx;
  slong* col;

  hecke = init_mat(genus->genus_reps->num_stored, genus->genus_reps->num_stored, "");
  col = (slong*)malloc((genus->genus_reps->num_stored + 1) * sizeof(slong));

  for (gen_idx = 0; gen_idx < genus->genus_reps->num_stored; gen_idx++) {
    hecke_col(col, p, gen_idx, genus);
    hecke_set_matrix_row(hecke, gen_idx, col, p);
  }
  free(col);
  
  return hecke;
}

// The columns of T_{p,k} computed for the eigenvalues (get_hecke_ev*), kept so that the forms whose
// pivot is the same class share one column: the eigenvalues at p of all the forms, and the types,
// which need T_p and T_{p^2} again, then cost a column for each class used instead of one for each form.
// An entry holds the rows of every conductor (all), or the row of the trivial conductor only.
// The entries belong to a genus and are freed by hecke_ev_cache_clear, which genus_clear calls.
typedef struct {
  const genus_struct* genus;
  int p;
  int k;
  slong gen_idx;
  bool all;
  slong** rows;
} hecke_ev_cache_entry;

static hecke_ev_cache_entry* hecke_ev_cache = NULL;
static slong hecke_ev_cache_num = 0;
static slong hecke_ev_cache_cap = 0;
static size_t hecke_ev_cache_bytes = 0;

// Beyond this many bytes of columns, a new column is computed and freed as before.
#define HECKE_EV_CACHE_MAX_BYTES (((size_t)256) << 20)

void hecke_ev_cache_clear(const genus_struct* genus)
{
  slong i, j, c, num_rows;

  j = 0;
  for (i = 0; i < hecke_ev_cache_num; i++) {
    if (hecke_ev_cache[i].genus == genus) {
      num_rows = hecke_ev_cache[i].all ? genus->num_conductors : 1;
      for (c = 0; c < num_rows; c++) {
	hecke_ev_cache_bytes -= (c == 0 ? genus->genus_reps->num_stored : genus->dims[c]) * sizeof(slong);
	free(hecke_ev_cache[i].rows[c]);
      }
      free(hecke_ev_cache[i].rows);
    }
    else
      hecke_ev_cache[j++] = hecke_ev_cache[i];
  }
  hecke_ev_cache_num = j;
  if (hecke_ev_cache_num == 0) {
    free(hecke_ev_cache);
    hecke_ev_cache = NULL;
    hecke_ev_cache_cap = 0;
    hecke_ev_cache_bytes = 0;
  }
}

// The column of T_{p,k} at the class gen_idx in the cache, or NULL. With all, only an entry with the
// rows of every conductor will do.
static slong** hecke_ev_cache_find(const genus_t genus, int p, int k, slong gen_idx, bool all)
{
  slong i;

  for (i = 0; i < hecke_ev_cache_num; i++)
    if ((hecke_ev_cache[i].genus == genus) && (hecke_ev_cache[i].p == p) && (hecke_ev_cache[i].k == k) &&
	(hecke_ev_cache[i].gen_idx == gen_idx) && (hecke_ev_cache[i].all || !all))
      return hecke_ev_cache[i].rows;

  return NULL;
}

// The pivot of the eigenvector of evs[ev_idx], as a position in the space of the conductor c, and its
// class in gen_idx. This is a nonzero entry whose class has a column of T_{p,k} in the cache, with the
// most automorphisms among those, and otherwise the entry chosen by ev_get_pivot. Any nonzero entry
// gives the same eigenvalue.
static slong hecke_ev_pivot(slong* gen_idx, const genus_t genus, const eigenvalues_t evs, int ev_idx,
			    slong c, int p, int k, bool all)
{
  slong i, pos, pivot, max_aut;

  pivot = -1;
  max_aut = 0;
  for (i = 0; i < genus->genus_reps->num_stored; i++) {
    pos = genus->lut_positions[c][i];
    if ((pos == -1) || nf_elem_is_zero(evs->eigenvecs[ev_idx][pos], evs->nfs[ev_idx]))
      continue;
    if ((genus->num_auts[c][pos] > max_aut) && (hecke_ev_cache_find(genus, p, k, i, all) != NULL)) {
      max_aut = genus->num_auts[c][pos];
      pivot = pos;
      *gen_idx = i;
    }
  }
  if (pivot != -1)
    return pivot;

  pivot = ev_get_pivot(evs->eigenvecs[ev_idx], evs->nfs[ev_idx], genus, c);
  for (*gen_idx = 0; *gen_idx < genus->dims[0];) {
    if (pivot == genus->lut_positions[c][*gen_idx])
      break;
    (*gen_idx)++;
  }

  return pivot;
}

// The column of T_{p,k} at the class gen_idx: rows[c] for every conductor c when all, and rows[0] for the
// trivial conductor otherwise, from the cache or computed (with orbits, by hecke_col for k = 1 and
// hecke_col_add_rows with orbits for all). It is put in the cache when it fits; otherwise *to_free is
// set, and the caller frees it with hecke_ev_column_free.
static slong** hecke_ev_column(bool* to_free, const genus_t genus, int p, int k, slong gen_idx, bool all,
			       bool orbits)
{
  slong** rows;
  slong c, num_rows, len;
  slong num_nbrs;
  size_t bytes;
  nbr_data_t nbr_man;

  *to_free = false;
  rows = hecke_ev_cache_find(genus, p, k, gen_idx, all);
  if (rows != NULL)
    return rows;

  num_rows = all ? genus->num_conductors : 1;
  rows = (slong**)malloc(num_rows * sizeof(slong*));
  bytes = 0;
  for (c = 0; c < num_rows; c++) {
    len = (c == 0) ? genus->genus_reps->num_stored : genus->dims[c];
    rows[c] = (slong*)calloc(len > 0 ? len : 1, sizeof(slong));
    bytes += len * sizeof(slong);
  }

  if (all) {
    assert(genus->genus_reps->num_stored > 0);
    nbr_data_init(nbr_man, genus->genus_reps->keys[0], p, k);
    num_nbrs = number_of_neighbors(nbr_man, false);
    nbr_data_clear(nbr_man);
    hecke_col_add_rows(rows, p, k, orbits, gen_idx, genus, num_nbrs);
  }
  else if ((k == 1) && orbits)
    hecke_col(rows[0], p, gen_idx, genus);
  else
    hecke_col_nbr_data(rows[0], p, k, gen_idx, genus);

  if (hecke_ev_cache_bytes + bytes > HECKE_EV_CACHE_MAX_BYTES) {
    *to_free = true;
    return rows;
  }
  if (hecke_ev_cache_num == hecke_ev_cache_cap) {
    hecke_ev_cache_cap = (hecke_ev_cache_cap == 0) ? 16 : 2 * hecke_ev_cache_cap;
    hecke_ev_cache = (hecke_ev_cache_entry*)realloc(hecke_ev_cache,
						     hecke_ev_cache_cap * sizeof(hecke_ev_cache_entry));
  }
  hecke_ev_cache[hecke_ev_cache_num].genus = genus;
  hecke_ev_cache[hecke_ev_cache_num].p = p;
  hecke_ev_cache[hecke_ev_cache_num].k = k;
  hecke_ev_cache[hecke_ev_cache_num].gen_idx = gen_idx;
  hecke_ev_cache[hecke_ev_cache_num].all = all;
  hecke_ev_cache[hecke_ev_cache_num].rows = rows;
  hecke_ev_cache_num++;
  hecke_ev_cache_bytes += bytes;

  return rows;
}

static void hecke_ev_column_free(slong** rows, const genus_t genus, bool all)
{
  slong c;

  for (c = 0; c < (all ? genus->num_conductors : 1); c++)
    free(rows[c]);
  free(rows);
}

/* get the Hecke eigenvalue of T_{p,k} on an eigenform (evs[ev_idx]) with trivial conductor */
void get_hecke_ev_nbr_data(nf_elem_t e, const genus_t genus, const eigenvalues_t evs,
			   int p, int k, int ev_idx)
{
  // with a table of T_q (-transport), through the column of every conductor, at the trivial one
  if (((k == 1) || (k == 2)) && hecke_use_transport(p)) {
    get_hecke_ev_nbr_data_all_conductors(e, genus, evs, p, k, ev_idx, 0);
    return;
  }

  nf_elem_t e_new;
  slong* a;
  slong** rows;
  slong gen_idx;
  bool to_free;
  int i, pivot;
#ifdef DEBUG
  int num;
#endif // DEBUG
  nf_elem_t prod;
  fmpz_mat_t q;
  fmpz_t disc;

  nf_elem_init(e, evs->nfs[ev_idx]);
  nf_elem_init(prod, evs->nfs[ev_idx]);

  pivot = hecke_ev_pivot(&gen_idx, genus, evs, ev_idx, 0, p, k, false);
#ifdef DEBUG
  clock_t cpuclock;
  double cputime;
  
  cpuclock = clock();
#endif // DEBUG
  
  rows = hecke_ev_column(&to_free, genus, p, k, gen_idx, false, false);
  a = rows[0];

#ifdef DEBUG
  cpuclock = clock() - cpuclock;
  cputime = cpuclock / CLOCKS_PER_SEC;
#endif // DEBUG
  
  nf_elem_zero(e, evs->nfs[ev_idx]);
  for (i = 0; i < evs->dim; i++) {
    nf_elem_set_si(prod, a[i], evs->nfs[ev_idx]);
    nf_elem_mul(prod, prod, evs->eigenvecs[ev_idx][i], evs->nfs[ev_idx]);
    nf_elem_add(e, e, prod, evs->nfs[ev_idx]);
  }
  // this line is leaky, so we do it cautiously
  nf_elem_init(e_new, evs->nfs[ev_idx]);
  nf_elem_div(e_new, e, evs->eigenvecs[ev_idx][pivot], evs->nfs[ev_idx]);
  nf_elem_set(e, e_new, evs->nfs[ev_idx]);

  nf_elem_clear(e_new, evs->nfs[ev_idx]);

  // handling the case p divides the discriminant exactly once.
  // The adjustment is for T_p only. The eigenvalue of T_{p^2} is reported
  // unchanged, and so is that of T_p when p^2 divides the discriminant.
  if ((k == 1) && (genus->genus_reps->num_stored > 0)) {
    fmpz_mat_init_set_square_matrix(q, genus->genus_reps->keys[0]);
    fmpz_init(disc);
    fmpz_mat_det(disc, q);
    fmpz_divexact_si(disc,disc,2);
    if (divides_exactly_once(disc, p)) {
      nf_elem_add_si(e, e, 1, evs->nfs[ev_idx]);
    }
    fmpz_mat_clear(q);
    fmpz_clear(disc);
  }

#ifdef DEBUG
  printf("%4d ", p);
  nf_elem_print_pretty(e, evs->nfs[ev_idx], "a");
  printf(" - ");
  for (num = 0; num < genus->genus_reps->num_stored; num++)
    printf("%10ld ", a[num]);
  
  printf("- %10f\n", cputime);
#endif // DEBUG

  nf_elem_clear(prod, evs->nfs[ev_idx]);
  if (to_free)
    hecke_ev_column_free(rows, genus, false);
  
  return;
}

/* get the Hecke eigenvalue of T_{p,k} on an eigenform (evs[ev_idx]) with nontrivial conductor */
void get_hecke_ev_nbr_data_all_conductors(nf_elem_t e, const genus_t genus,
					  const eigenvalues_t evs,
					  int p, int k, int ev_idx, slong ev_cond)
{
  nf_elem_t e_new;
  slong** hecke;
  bool to_free;
  int i, pivot;
  slong gen_idx;
  nf_elem_t prod;
  fmpz_mat_t q;
  fmpz_t disc;
#ifdef DEBUG
  int num;
  clock_t cpuclock;
  double cputime;
  
  cpuclock = clock();
#endif // DEBUG
  
  nf_elem_init(e, evs->nfs[ev_idx]);
  nf_elem_init(prod, evs->nfs[ev_idx]);

  pivot = hecke_ev_pivot(&gen_idx, genus, evs, ev_idx, ev_cond, p, k, true);
  hecke = hecke_ev_column(&to_free, genus, p, k, gen_idx, true, false);

#ifdef DEBUG
  cpuclock = clock() - cpuclock;
  cputime = cpuclock / CLOCKS_PER_SEC;
#endif // DEBUG
  
  nf_elem_zero(e, evs->nfs[ev_idx]);
  for (i = 0; i < evs->dim; i++) {
    nf_elem_set_si(prod, hecke[ev_cond][i], evs->nfs[ev_idx]);
    nf_elem_mul(prod, prod, evs->eigenvecs[ev_idx][i], evs->nfs[ev_idx]);
    nf_elem_add(e, e, prod, evs->nfs[ev_idx]);
  }
  // this line is leaky, so we do it cautiously
  nf_elem_init(e_new, evs->nfs[ev_idx]);
  nf_elem_div(e_new, e, evs->eigenvecs[ev_idx][pivot], evs->nfs[ev_idx]);
  nf_elem_set(e, e_new, evs->nfs[ev_idx]);

  nf_elem_clear(e_new, evs->nfs[ev_idx]);

  // handling the case p divides the discriminant exactly once.
  // The adjustment is for T_p only. The eigenvalue of T_{p^2} is reported
  // unchanged, and so is that of T_p when p^2 divides the discriminant.
  if ((k == 1) && (genus->genus_reps->num_stored > 0)) {
    fmpz_mat_init_set_square_matrix(q, genus->genus_reps->keys[0]);
    fmpz_init(disc);
    fmpz_mat_det(disc, q);
    fmpz_divexact_si(disc,disc,2);
    if (divides_exactly_once(disc, p)) {
      // As in get_hecke_ev_all_conductors: (T_p + 1), negated if p divides the conductor.
      nf_elem_add_si(e, e, 1, evs->nfs[ev_idx]);
      nf_elem_scalar_mul_si(e, e, (genus->conductors[ev_cond] % p == 0) ? -1 : 1, evs->nfs[ev_idx]);
    }
    fmpz_mat_clear(q);
    fmpz_clear(disc);
  }

#ifdef DEBUG
  printf("%4d ", p);
  nf_elem_print_pretty(e, evs->nfs[ev_idx], "a");
  printf(" - ");
  for (num = 0; num < genus->dims[ev_cond]; num++)
    printf("%10ld ", hecke[ev_cond][num]);
  
  printf("- %10f\n", cputime);
#endif // DEBUG

  nf_elem_clear(prod, evs->nfs[ev_idx]);
  if (to_free)
    hecke_ev_column_free(hecke, genus, true);
  
  return;
}

/* get the Hecke eigenvalue of T_{p,1} on an eigenform (evs[ev_idx]) with nontrivial conductor */
void get_hecke_ev_all_conductors(nf_elem_t e, const genus_t genus,
				 const eigenvalues_t evs,
				 int p, int ev_idx, slong ev_cond)
{
  nf_elem_t e_new;
  slong** hecke;
  bool to_free;
  int i, pivot;
  slong gen_idx;
  nf_elem_t prod;
  fmpz_mat_t q;
  fmpz_t disc;
#ifdef DEBUG
  int num;
  clock_t cpuclock;
  double cputime;
  
  cpuclock = clock();
#endif // DEBUG
  
  nf_elem_init(e, evs->nfs[ev_idx]);
  nf_elem_init(prod, evs->nfs[ev_idx]);

  pivot = hecke_ev_pivot(&gen_idx, genus, evs, ev_idx, ev_cond, p, 1, true);
  hecke = hecke_ev_column(&to_free, genus, p, 1, gen_idx, true, true);

#ifdef DEBUG
  cpuclock = clock() - cpuclock;
  cputime = cpuclock / CLOCKS_PER_SEC;
#endif // DEBUG
  
  nf_elem_zero(e, evs->nfs[ev_idx]);
  for (i = 0; i < evs->dim; i++) {
    nf_elem_set_si(prod, hecke[ev_cond][i], evs->nfs[ev_idx]);
    nf_elem_mul(prod, prod, evs->eigenvecs[ev_idx][i], evs->nfs[ev_idx]);
    nf_elem_add(e, e, prod, evs->nfs[ev_idx]);
  }
  // this line is leaky, so we do it cautiously
  nf_elem_init(e_new, evs->nfs[ev_idx]);
  nf_elem_div(e_new, e, evs->eigenvecs[ev_idx][pivot], evs->nfs[ev_idx]);
  nf_elem_set(e, e_new, evs->nfs[ev_idx]);

  nf_elem_clear(e_new, evs->nfs[ev_idx]);

  // handling the case p divides the discriminant
  if (genus->genus_reps->num_stored > 0) {
    fmpz_mat_init_set_square_matrix(q, genus->genus_reps->keys[0]);
    fmpz_init(disc);
    fmpz_mat_det(disc, q);
    fmpz_divexact_si(disc,disc,2);
    if (divides_exactly_once(disc, p)) {
      nf_elem_add_si(e, e, 1, evs->nfs[ev_idx]);
      nf_elem_scalar_mul_si(e, e, (genus->conductors[ev_cond] % p == 0) ? -1 : 1, evs->nfs[ev_idx]); 
    }
    fmpz_mat_clear(q);
    fmpz_clear(disc);
  }

#ifdef DEBUG
  printf("%4d ", p);
  nf_elem_print_pretty(e, evs->nfs[ev_idx], "a");
  printf(" - ");
  for (num = 0; num < genus->dims[ev_cond]; num++)
    printf("%10ld ", hecke[ev_cond][num]);
  
  printf("- %10f\n", cputime);
#endif // DEBUG

  nf_elem_clear(prod, evs->nfs[ev_idx]);
  if (to_free)
    hecke_ev_column_free(hecke, genus, true);
  
  return;
}

/* get the Hecke eigenvalue of T_{p,1} on an eigenform (evs[ev_idx]) with trivial conductor */
void get_hecke_ev(nf_elem_t e, const genus_t genus, const eigenvalues_t evs, int p, int ev_idx)
{
  // with a table of T_q (-transport), through the column of every conductor, at the trivial one
  if (hecke_use_transport(p)) {
    get_hecke_ev_all_conductors(e, genus, evs, p, ev_idx, 0);
    return;
  }

  nf_elem_t e_new;
  slong* a;
  slong** rows;
  slong gen_idx;
  bool to_free;
  int i, pivot;
#ifdef DEBUG
  int num;
#endif // DEBUG
  nf_elem_t prod;
  fmpz_mat_t q;
  fmpz_t disc;

  nf_elem_init(e, evs->nfs[ev_idx]);
  nf_elem_init(prod, evs->nfs[ev_idx]);

  pivot = hecke_ev_pivot(&gen_idx, genus, evs, ev_idx, 0, p, 1, false);
#ifdef DEBUG
  clock_t cpuclock;
  double cputime;
  
  cpuclock = clock();
#endif // DEBUG
  
  rows = hecke_ev_column(&to_free, genus, p, 1, gen_idx, false, true);
  a = rows[0];

#ifdef DEBUG
  cpuclock = clock() - cpuclock;
  cputime = cpuclock / CLOCKS_PER_SEC;
#endif // DEBUG
  
  nf_elem_zero(e, evs->nfs[ev_idx]);
  for (i = 0; i < evs->dim; i++) {
    nf_elem_set_si(prod, a[i], evs->nfs[ev_idx]);
    nf_elem_mul(prod, prod, evs->eigenvecs[ev_idx][i], evs->nfs[ev_idx]);
    nf_elem_add(e, e, prod, evs->nfs[ev_idx]);
  }
  // this line is leaky, so we do it cautiously
  nf_elem_init(e_new, evs->nfs[ev_idx]);
  nf_elem_div(e_new, e, evs->eigenvecs[ev_idx][pivot], evs->nfs[ev_idx]);
  nf_elem_set(e, e_new, evs->nfs[ev_idx]);

  nf_elem_clear(e_new, evs->nfs[ev_idx]);

#ifdef DEBUG
  printf("%4d ", p);
  nf_elem_print_pretty(e, evs->nfs[ev_idx], "a");
  printf(" - ");
  for (num = 0; num < genus->genus_reps->num_stored; num++)
    printf("%10ld ", a[num]);
  
  printf("- %10f\n", cputime);
#endif // DEBUG

  if (genus->genus_reps->num_stored > 0) {
    fmpz_mat_init_set_square_matrix(q, genus->genus_reps->keys[0]);
    fmpz_init(disc);
    fmpz_mat_det(disc, q);
    fmpz_divexact_si(disc,disc,2);
    if (divides_exactly_once(disc, p)) {
      nf_elem_add_si(e, e, 1, evs->nfs[ev_idx]);
    }
    fmpz_mat_clear(q);
    fmpz_clear(disc);
  }

  nf_elem_clear(prod, evs->nfs[ev_idx]);
  if (to_free)
    hecke_ev_column_free(rows, genus, false);
  
  return;
}

/* get the Hecke matrix T_{p,1} on trivial conductor, as an fmpq_mat */
void get_hecke_fmpq_mat(fmpq_mat_t hecke_fmpq_mat, const genus_t genus, int p)
{
  matrix_TYP* hecke_mat;
   
  hecke_mat = hecke_matrix(genus, p);
  fmpq_mat_init_set_matrix_TYP(hecke_fmpq_mat, hecke_mat);
  // we transpose to match with our conventions
  fmpq_mat_transpose(hecke_fmpq_mat, hecke_fmpq_mat);

  free_mat(hecke_mat);
  return;
}

/* get the Hecke matrix T_{p,1} on all conductors, as an array of fmpq_mat */
void get_hecke_fmpq_mat_all_conductors(fmpq_mat_t* hecke_fmpq_mat, const genus_t genus, int p, int k)
{
  matrix_TYP** hecke_matrices;
  slong c;

  assert(hecke_fmpq_mat != NULL);
  hecke_matrices = hecke_matrices_nbr_data_all_conductors(genus, p, k);
  for (c = 0; c < genus->num_conductors; c++) {
    fmpq_mat_init_set_matrix_TYP(hecke_fmpq_mat[c], hecke_matrices[c]);
    // we transpose to match with our conventions
    fmpq_mat_transpose(hecke_fmpq_mat[c], hecke_fmpq_mat[c]);
    free_mat(hecke_matrices[c]);
  }
  free(hecke_matrices);
  
  return;
}

// The degree of the irreducible factor of the characteristic polynomial of
// T on the space spanned by the rows of basis_W, or 0 if it has more than one.
static slong factor_degree_on_subspace(const fmpq_mat_t T, const fmpq_mat_t basis_W)
{
  fmpq_mat_t T_W;
  fmpq_poly_t f;
  fmpq_poly_factor_t fac;
  slong deg;

  fmpq_mat_init(T_W, fmpq_mat_nrows(basis_W), fmpq_mat_nrows(basis_W));
  restrict_mat(T_W, T, basis_W);
  fmpq_poly_init(f);
  hecke_charpoly(f, T_W);
  fmpq_poly_factor(fac, f);
  deg = (fac->num == 1) ? fmpq_poly_degree(&(fac->p[0])) : 0;
  fmpq_poly_factor_clear(fac);
  fmpq_poly_clear(f);
  fmpq_mat_clear(T_W);

  return deg;
}

/* Compute the Hecke eigenformson the space with conductor c, given the decomposition to Hecke subspaces */
void hecke_eigenforms(eigenvalues_t evs, const decomposition_t D, const genus_t genus, slong c)
{
  slong i, j, p_idx, best_idx, best_deg, k;
  bool ev_init, use_comb;
  fmpq_mat_t comb, term;
  fmpz_t coeff;
  const fmpq_mat_struct* chosen;

  eigenvalues_init(evs, D->num[c], (D->dims != NULL) ? D->dims[c] : genus->dims[c]);
  
  for (i = 0; i < D->num[c]; i++) {
    p_idx = 0;
    ev_init = false;
    best_idx = 0;
    best_deg = 0;
    use_comb = false;
    do {
      // The field and the eigenvector are initialized by every attempt,
      // so those of the attempt which failed are cleared before the next one.
      if (p_idx > 0) {
	for (j = 0; j < evs->dim; j++)
	  nf_elem_clear(evs->eigenvecs[i][j], evs->nfs[i]);
	nf_clear(evs->nfs[i]);
      }
      ev_init = get_eigenvector_on_subspace(evs->eigenvecs[i], evs->nfs[i],
					    D->hecke[p_idx][c], D->bases[c][i]);
      // the operator whose irreducible factor on the space has the largest degree
      if (fmpq_poly_degree(evs->nfs[i]->pol) > best_deg) {
	best_deg = fmpq_poly_degree(evs->nfs[i]->pol);
	best_idx = p_idx;
      }
      p_idx++;
    } while ((!ev_init) && (p_idx < D->num_primes));
    // For a space which was not split, the field is taken from the last
    // operator, unless an earlier one has a factor of larger degree: its
    // eigenvalues generate more of the field of the forms of the space. When
    // the space holds Galois conjugate forms with multiplicity, an operator
    // with a rational eigenvalue on it would give the field Q, and the vector
    // would not be an eigenvector of the others. When the last operator has
    // a factor of the largest degree, it is kept, so the output is the same
    // as before for these forms.
    // No single operator need generate the field of the forms, as when T_5
    // gives Q(sqrt 5) and T_7 gives Q(sqrt 2) on a space of dimension 4 whose
    // forms have the field Q(sqrt 2, sqrt 5). The combination
    // T_{p_1} + 2 T_{p_2} + ... of the operators of the decomposition then has
    // a factor of larger degree, and it is used instead. If its factor has
    // multiplicity one, its eigenvector is an eigenvector of every operator,
    // and the form is not old.
    fmpq_mat_init(comb, evs->dim, evs->dim);
    if (!ev_init) {
      fmpq_mat_init(term, evs->dim, evs->dim);
      fmpz_init(coeff);
      for (k = 0; k < D->num_primes; k++) {
	fmpz_set_si(coeff, k+1);
	fmpq_mat_scalar_mul_fmpz(term, D->hecke[k][c], coeff);
	fmpq_mat_add(comb, comb, term);
      }
      fmpz_clear(coeff);
      fmpq_mat_clear(term);
      use_comb = (factor_degree_on_subspace(comb, D->bases[c][i]) > best_deg);
    }
    if ((!ev_init) && (use_comb || (fmpq_poly_degree(evs->nfs[i]->pol) < best_deg))) {
      for (j = 0; j < evs->dim; j++)
	nf_elem_clear(evs->eigenvecs[i][j], evs->nfs[i]);
      nf_clear(evs->nfs[i]);
      ev_init = get_eigenvector_on_subspace(evs->eigenvecs[i], evs->nfs[i],
					    use_comb ? comb : D->hecke[best_idx][c],
					    D->bases[c][i]);
      if (!use_comb)
	p_idx = best_idx + 1;
    }
    chosen = use_comb ? comb : D->hecke[p_idx-1][c];
    if (ev_init) {
      nf_elem_init(evs->eigenvals[i], evs->nfs[i]);
      nf_elem_gen(evs->eigenvals[i], evs->nfs[i]);
      evs->lift_type[i] = G; // default
    }
    else {
      nf_elem_init(evs->eigenvals[i], evs->nfs[i]);
      nf_elem_gen(evs->eigenvals[i], evs->nfs[i]);
      evs->lift_type[i] = O; // it's an old form
      evs->is_old[i] = true;
      // The space which was not split is kept, with the operator chosen
      // above on it: the vector is an eigenvector of this operator, and the
      // eigenvalue is the generator of the field.
      fmpq_mat_init_set(evs->old_basis[i], D->bases[c][i]);
      fmpq_mat_init(evs->old_hecke[i], fmpq_mat_nrows(D->bases[c][i]),
		    fmpq_mat_nrows(D->bases[c][i]));
      restrict_mat(evs->old_hecke[i], chosen, D->bases[c][i]);
    }
    fmpq_mat_clear(comb);
  }
  
  return;
}

/* Compute the Hecke Eigenforms for all spaces of orthogonal modular forms based on this genus */
eigenvalues_t* hecke_eigenforms_all_conductors(const genus_t genus)
{
  eigenvalues_t* all_evs;
  decomposition_t D;
  slong c;

  decomposition_init(D, genus->num_conductors);
 
  all_evs = (eigenvalues_t*)malloc(genus->num_conductors * sizeof(eigenvalues_t));
  for (c = 0; c < genus->num_conductors; c++) {
#ifdef DEBUG
    fprintf(stderr, "decomposing conductor %ld\n", genus->conductors[c]);
#endif // DEBUG
    decompose(D, genus, c);
#ifdef DEBUG
    fprintf(stderr, "computing eigenvectors\n");
#endif // DEBUG
    hecke_eigenforms(all_evs[c], D, genus, c);
  }

  decomposition_clear(D);
  return all_evs;
}
