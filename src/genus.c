/**********************************************************
 *
 * Package : omf5 - orthogonal modular forms of rank 5
 * Filename : genus.c
 *
 * Description: Genus of a lattice.
 *              Used also to record relevant data about
 *              the space of orthogonal modular forms
 *              supported on this genus with different
 *              conductors.
 *
 **********************************************************
 */

// System dependencies

#include <assert.h>
#include <string.h>
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>

// Required packages dependencies

#include <carat/matrix.h>

#include <flint/fmpq.h>
#include <flint/fmpz.h>

// Self dependencies

#include "arith.h"
#include "aut_grp.h"
#include "canonical.h"
#include "genus.h"
#include "hash.h"
#include "hecke.h"
#include "io.h"
#include "isometry.h"
#include "mass.h"
#include "matrix_tools.h"
#include "nbr_data.h"
#include "neighbor.h"
#include "square_matrix.h"
#include "typedefs.h"

// a look up table of bit counts for numbers up to 8 bits, for quick popcount

int bitcounts[256] = {
  0, 1, 1, 2, 1, 2, 2, 3, 1, 2, 2, 3, 2, 3, 3, 4, 1, 2, 2, 3, 2, 3, 3, 4, 2,
  3, 3, 4, 3, 4, 4, 5, 1, 2, 2, 3, 2, 3, 3, 4, 2, 3, 3, 4, 3, 4, 4, 5, 2, 3,
  3, 4, 3, 4, 4, 5, 3, 4, 4, 5, 4, 5, 5, 6, 1, 2, 2, 3, 2, 3, 3, 4, 2, 3, 3,
  4, 3, 4, 4, 5, 2, 3, 3, 4, 3, 4, 4, 5, 3, 4, 4, 5, 4, 5, 5, 6, 2, 3, 3, 4,
  3, 4, 4, 5, 3, 4, 4, 5, 4, 5, 5, 6, 3, 4, 4, 5, 4, 5, 5, 6, 4, 5, 5, 6, 5,
  6, 6, 7, 1, 2, 2, 3, 2, 3, 3, 4, 2, 3, 3, 4, 3, 4, 4, 5, 2, 3, 3, 4, 3, 4,
  4, 5, 3, 4, 4, 5, 4, 5, 5, 6, 2, 3, 3, 4, 3, 4, 4, 5, 3, 4, 4, 5, 4, 5, 5,
  6, 3, 4, 4, 5, 4, 5, 5, 6, 4, 5, 5, 6, 5, 6, 6, 7, 2, 3, 3, 4, 3, 4, 4, 5,
  3, 4, 4, 5, 4, 5, 5, 6, 3, 4, 4, 5, 4, 5, 5, 6, 4, 5, 5, 6, 5, 6, 6, 7, 3,
  4, 4, 5, 4, 5, 5, 6, 4, 5, 5, 6, 5, 6, 6, 7, 4, 5, 5, 6, 5, 6, 6, 7, 5, 6,
  6, 7, 6, 7, 7, 8
};

/* computes the popcount of a 64-bit word (number of lit bits) */
int popcnt(W64 x)
{
  if (x <= 0xff) return bitcounts[x];
  
  int count = 0;
  while (x)
    {
      count += bitcounts[x&0xff];
      x >>= 8;
    }
  return count;
}

/* compute the discriminant of a lattice from its gram matrix  */
void disc_init_set(fmpz_t disc, const square_matrix_t q)
{
  fmpz_mat_t q_fmpz;
  
  fmpz_init(disc);
  fmpz_mat_init_set_square_matrix(q_fmpz, q);
  fmpz_mat_det(disc, q_fmpz);
  fmpz_divexact_si(disc, disc, 2);
  
  fmpz_mat_clear(q_fmpz);
  
  return;
}

/* Estimate the number of genus representatives based on its mass.
   This is only a rough estimate, in order to allocate memory initially */
size_t genus_size_estimate(const fmpq_t mass)
{
  fmpz_t genus_size_fmpz;
  size_t genus_size;
  
  fmpz_init(genus_size_fmpz);
  fmpz_set(genus_size_fmpz, fmpq_denref(mass));
  genus_size = fmpz_get_si(genus_size_fmpz);
  fmpz_clear(genus_size_fmpz);
  genus_size = (4 * genus_size) / 3; // load factor

  return genus_size;
}

/* Initialize the possible conductors for the spinor norm (all square-free divisors of the discriminant).
   Allocates memory and initializes values for the relevant parts of the genus structure */
void conductors_init(genus_t genus)
{
  slong c, value;
  size_t bits, mask;
  
  genus->num_conductors = 1LL << genus->spinor->num_primes;
  
  genus->conductors = (slong*)malloc((genus->num_conductors) * sizeof(slong));
  genus->conductors[0] = 1;
  
  bits = 0;
  mask = 1;
  for (c = 1; c < genus->num_conductors; c++) {
    if (c == 2*mask) {
      ++bits;
      mask = 1LL << bits;
    }
    value = genus->spinor->primes[bits].n;
    if (value == 4)
      value = 2;
    value *= genus->conductors[c ^ mask];
    genus->conductors[c] = value;
  }  

  return;
}

// Determine which subspaces this representative contributes.
// sets the ignore flags and returns the order of the automorphism group
slong ignore_set(bool* ignore, const genus_t genus, slong genus_idx)
{
  slong c, gen_idx, order;
  isometry_t s;
  aut_grp_t aut_grp;
  W64 vals;

  aut_grp_init_square_matrix(aut_grp, genus->genus_reps->keys[genus_idx]);
  
  for (c = 0; c < genus->num_conductors; c++)
    ignore[c] = false;

  for (gen_idx = 0; gen_idx < aut_grp->num_gens; gen_idx++) {
#ifdef DEBUG_LEVEL_FULL
    isometry_init_set_square_matrix(s, aut_grp->gens[gen_idx], 1);
    assert(isometry_is_isom(s, genus->genus_reps->keys[genus_idx], genus->genus_reps->keys[genus_idx]));
    isometry_clear(s);
#endif // DEBUG_LEVEL_FULL

    isometry_init(s);
    isometry_inv(s, genus->isoms[genus_idx]);
    isometry_mul_mateq_left(s, aut_grp->gens[gen_idx], 1);
    isometry_muleq_left(s, genus->isoms[genus_idx]);

#ifdef DEBUG_LEVEL_FULL
    assert(isometry_is_isom(s, genus->genus_reps->keys[0], genus->genus_reps->keys[0]));
#endif // DEBUG_LEVEL_FULL
	
    vals = spinor_norm_isom(genus->spinor, s);
    // !! TODO - we can break the loop after we find one, right?
    for (c = 0; c < genus->num_conductors; c++)
      if (!ignore[c] && (popcnt(vals & c) & 1))
	ignore[c] = true;
    isometry_clear(s);	
  }

  order = aut_grp->order;

  aut_grp_clear(aut_grp);
  
  return order;
}

/* Compute the dimensions of each space of orthogonal modular forms based on this genus.
   Also initializes the look up tables lut_positions and the number of automorphisms num_auts accordingly. */
void dimensions_init(genus_t genus)
{
  slong c, genus_idx, order;
  bool* ignore;
  
  // Initialize the dimensions to zero, we will compute these values below.
  genus->dims = (slong*)malloc((genus->num_conductors)*sizeof(slong));
  for (c = 0; c < genus->num_conductors; c++)
    genus->dims[c] = 0;

  // Create the lookup table values for each genus rep at each conductor.
  genus->lut_positions = (slong**)malloc((genus->num_conductors)*sizeof(slong*));
  for (c = 0; c < genus->num_conductors; c++) {
    genus->lut_positions[c] = (slong*)malloc((genus->genus_reps->num_stored) * sizeof(slong));
    for (genus_idx = 0; genus_idx < genus->genus_reps->num_stored; genus_idx++)
      genus->lut_positions[c][genus_idx] = -1;
  }

  // allocate the ignore flags and the sizes of automorphism groups
  ignore = (bool*)malloc((genus->num_conductors)*sizeof(bool));
  genus->num_auts = (slong**)malloc((genus->num_conductors)*sizeof(slong*));
  for (c = 0; c < genus->num_conductors; c++)
    genus->num_auts[c] = (slong*)malloc((genus->genus_reps->num_stored)*sizeof(slong));

  for (genus_idx = 0; genus_idx < genus->genus_reps->num_stored; genus_idx++) {
    order = ignore_set(ignore, genus, genus_idx);

    for (c = 0; c < genus->num_conductors; c++) {
      if (!ignore[c]) {
	genus->lut_positions[c][genus_idx] = genus->dims[c];
	genus->num_auts[c][genus->dims[c]] = order;
      }
      genus->dims[c] += (ignore[c] ? 0 : 1);
    }

  }

  free(ignore);
  
  return;
}

/* Check whether the lattices found so far are the whole genus, */
/* which is when their masses add up to the mass of the genus. */
/* If they add up to more than that, then either the mass or one of */
/* the lattices is wrong, and the enumeration would never stop. */
static bool mass_is_reached(const fmpq_t acc_mass, const fmpq_t mass)
{
  int cmp;

  cmp = fmpq_cmp(acc_mass, mass);
  if (cmp > 0) {
    fprintf(stderr, "Error: the lattices found in the genus have mass ");
    fmpq_fprint(stderr, acc_mass);
    fprintf(stderr, ", which is more than the mass ");
    fmpq_fprint(stderr, mass);
    fprintf(stderr, " of the genus\n");
    exit(EXIT_FAILURE);
  }

  return (cmp == 0);
}

/* A set of gram matrices, for genus_search: the greedy reductions of the neighbors met, and the canonical
   gram matrices of the classes found. A neighbor with the reduction of one met before has the same gram
   matrix as it, so it is in the same class, and genus_search takes for it the decision it took then,
   without looking it up. The set stops growing at 2^(max_bits - 1) elements. */
#define RED_SET_MAX_BITS 18

typedef struct {
  square_matrix_t* keys;
  int* slots;
  int bits, num, max_bits;
} red_set_t;

static void red_set_init(red_set_t* set, int max_bits)
{
  int i;

  set->max_bits = max_bits;
  set->bits = 10;
  set->num = 0;
  set->keys = (square_matrix_t*)malloc(((size_t)1 << (set->bits - 1)) * sizeof(square_matrix_t));
  set->slots = (int*)malloc(((size_t)1 << set->bits) * sizeof(int));
  for (i = 0; i < (1 << set->bits); i++)
    set->slots[i] = -1;

  return;
}

static void red_set_clear(red_set_t* set)
{
  free(set->keys);
  free(set->slots);

  return;
}

static W64 red_set_hash(const square_matrix_t q)
{
  W64 h;
  int i, j;

  h = 1469598103934665603ULL;
  for (i = 0; i < QF_RANK; i++)
    for (j = i; j < QF_RANK; j++)
      h = (h ^ (W64)q[i][j]) * 1099511628211ULL;

  return h;
}

// the slot of q, or of the empty slot where it would go
static int red_set_slot(const red_set_t* set, const square_matrix_t q, W64 h)
{
  int idx;

  idx = (int)(h >> (64 - set->bits));
  while ((set->slots[idx] != -1) && (!square_matrix_is_equal(set->keys[set->slots[idx]], q)))
    idx = (idx + 1) & ((1 << set->bits) - 1);

  return idx;
}

static bool red_set_contains(const red_set_t* set, const square_matrix_t q)
{
  return (set->slots[red_set_slot(set, q, red_set_hash(q))] != -1);
}

// adds q, which is not in the set, while the set has fewer than 2^(set->max_bits - 1) elements
static void red_set_add(red_set_t* set, const square_matrix_t q)
{
  int i;

  if (2 * (set->num + 1) > (1 << set->bits)) {
    if (set->bits == set->max_bits)
      return;
    set->bits++;
    set->keys = (square_matrix_t*)realloc(set->keys, ((size_t)1 << (set->bits - 1)) * sizeof(square_matrix_t));
    set->slots = (int*)realloc(set->slots, ((size_t)1 << set->bits) * sizeof(int));
    for (i = 0; i < (1 << set->bits); i++)
      set->slots[i] = -1;
    for (i = 0; i < set->num; i++)
      set->slots[red_set_slot(set, set->keys[i], red_set_hash(set->keys[i]))] = i;
  }
  square_matrix_set(set->keys[set->num], q);
  set->slots[red_set_slot(set, q, red_set_hash(q))] = set->num;
  set->num++;

  return;
}

#define CANON_SET_MAX_BITS 30

// the canonical gram matrix of the lattice of red, the result of greedy_reduce_try. When greedy did not
// reduce it, it is reduced as in hash_form.
static bool genus_canonical_form(square_matrix_t canon, const square_matrix_t red)
{
  square_matrix_t q;
  slong num_auts;

  if (!square_matrix_is_far_from_reduced(red))
    return square_matrix_canonical_form(canon, &num_auts, red);
  square_matrix_set(q, red);
  square_matrix_reduce(q);

  return square_matrix_canonical_form(canon, &num_auts, q);
}

/* The search for the classes of the genus of q by neighbors, into slow_genus (initialized here) and
   genus->isoms, until their mass is mass (h = -1) or there are h of them. With canonical, a neighbor is in a
   class found already when it has the canonical gram matrix of one; otherwise, when it is isometric to one
   with the same hash. Both are exactly when it is isometric to one, so the classes, their order and their
   isometries are the same. Returns false when a canonical gram matrix could not be found, or the classes
   found by them have more than the mass (which would mean two of them are isometric); the search then
   stops, and runs again without canonical. */
static bool genus_search(genus_t genus, hash_table_t slow_genus, const square_matrix_t q, int h,
			 const fmpq_t mass, size_t genus_size, bool canonical)
{
  square_matrix_t nbr, genus_rep, nbr_red, canon;
  isometry_t s, isom;
  fmpq_t acc_mass, mass_form;
  fmpz_t prime;
  int p, current, key_num;
  hash_t nbr_hash;
  bool found, is_isom, genus_full, failed;
  red_set_t red_set, canon_set;
  
#ifndef NBR_DATA
  neighbor_manager_t nbr_man;
  int i;
#else
  nbr_data_t nbr_man;
  square_matrix_t nbr_isom;
#endif // NBR_DATA


  hash_table_init(slow_genus, genus_size);
  hash_table_add(slow_genus, q);
  red_set_init(&red_set, RED_SET_MAX_BITS);
  red_set_init(&canon_set, CANON_SET_MAX_BITS);
  failed = false;
  if (canonical) {
    square_matrix_set(nbr_red, q);
    greedy_reduce_try(nbr_red);
    failed = !genus_canonical_form(canon, nbr_red);
    if (!failed)
      red_set_add(&canon_set, canon);
  }

  genus->isoms = (isometry_t*)malloc((slow_genus->capacity) * sizeof(isometry_t));

  isometry_init(genus->isoms[0]);
  
  fmpq_init(mass_form);
  fmpq_init(acc_mass);
  // 1 / #Aut(q), which the table keeps
  fmpq_set(acc_mass, slow_genus->probs[0]);

#ifdef DEBUG_LEVEL_FULL
  printf("acc_mass = ");
  fmpq_print(acc_mass);
  printf("\n");
#endif // DEBUG_LEVEL_FULL
  
  fmpz_init(prime);
  fmpz_set_ui(prime, 1);

  if (failed)
    genus_full = true;
  else if (h == -1)
    genus_full = mass_is_reached(acc_mass, mass);
  else
    genus_full = (h == slow_genus->num_stored);
  
  while (!genus_full) {
    current = 0;
#ifdef DEBUG
    if (h == -1)
      assert(fmpq_cmp(acc_mass, mass) <= 0);
#endif // DEBUG
    /* !! TODO - we don't really need to restrict to good primes here, */
    /* but let's check these first */
    do {
      fmpz_nextprime(prime, prime, true);
      p = fmpz_get_ui(prime);
    }
    while (square_matrix_is_bad_prime(q,p));

    while ((current < slow_genus->num_stored) && (!genus_full)){
#ifdef DEBUG_LEVEL_FULL
      printf("current = %d\n", current);
#endif // DEBUG_LEVEL_FULL

#ifndef NBR_DATA
      i = 0;
      
      /* Right now all the isotropic vectors are paritioned to p */
      /* sets, by index as Gonzalo did */
      
      while ((i < p) && (!genus_full)) {
	nbr_process_init(nbr_man, slow_genus->keys[current], p, i, genus->isoms[current]);
	while ((!(nbr_process_has_ended(nbr_man))) && (!genus_full)) {
	  nbr_process_build_nb_and_isom(nbr, s, nbr_man);
#else
	nbr_data_init(nbr_man, slow_genus->keys[current], p, 1);
	while ((!(nbr_data_has_ended(nbr_man))) && (!genus_full)) {
	  nbr_data_build_neighbor_square(nbr, nbr_isom, nbr_man);
#endif // NBR_DATA
	  
#ifdef DEBUG_LEVEL_FULL
	  printf("nbr = \n");
	  square_matrix_print(nbr);
#endif // DEBUG_LEVEL_FULL
	  
	  key_num = -1;
	  nbr_hash = 0;

	  // a neighbor with the reduction of one met before is in a class found already
	  square_matrix_set(nbr_red, nbr);
	  greedy_reduce_try(nbr_red);
	  found = true;
	  is_isom = red_set_contains(&red_set, nbr_red);
	  if ((!is_isom) && canonical) {
	    found = false;
	    failed = !genus_canonical_form(canon, nbr_red) || (2 * (canon_set.num + 1) > (1 << CANON_SET_MAX_BITS));
	    if (failed) {
	      is_isom = true;
	      genus_full = true;
	    }
	    else {
	      red_set_add(&red_set, nbr_red);
	      is_isom = red_set_contains(&canon_set, canon);
	      if (!is_isom) {
		red_set_add(&canon_set, canon);
		// the place of nbr in the table, which is not looked up by its hash
		nbr_hash = (hash_t)red_set_hash(canon);
	      }
	    }
	  }
	  else if (!is_isom) {
	    red_set_add(&red_set, nbr_red);
	    // the hash does not depend on the basis, and is cheaper to find in a reduced one
	    nbr_hash = hash_form(nbr_red, slow_genus->theta_prec);
	  }
      
	  while ((found) && (!is_isom)) {
#ifdef DEBUG_LEVEL_FULL
	    printf("checking if it is already in the genus...\n");
#endif // DEBUG_LEVEL_FULL
	    found = hash_table_get_key(genus_rep, slow_genus, nbr_hash, &key_num);
	    if (found) {
#ifdef DEBUG_LEVEL_FULL
	      printf("Found candidate :\n");
	      square_matrix_print(genus_rep);
	      printf("Checking for isometry...\n");
#endif // DEBUG_LEVEL_FULL
	      is_isom = is_isometric(isom, genus_rep, nbr);
	    }
	  }
	  
	  if (!is_isom) {
#ifdef DEBUG_LEVEL_FULL
	    printf("no Isometry found, adding neighbor...\n");
#endif // DEBUG_LEVEL_FULL
#ifdef NBR_DATA
	    isometry_init_set_square_matrix(s, nbr_isom, p);
#endif // NBR_DATA
#ifdef DEBUG_LEVEL_FULL
	    assert(isometry_is_isom(s, slow_genus->keys[current], nbr));
#endif // DEBUG_LEVEL_FULL
	    
	    greedy_checked(nbr, s);
#ifdef DEBUG_LEVEL_FULL
	    assert(isometry_is_isom(s, slow_genus->keys[current], nbr));
#endif // DEBUG_LEVEL_FULL

	    // rellocating to have enough room
	    if (slow_genus->num_stored == slow_genus->capacity)
	      genus->isoms = (isometry_t*)realloc(genus->isoms, (slow_genus->capacity << 1) * sizeof(isometry_t));
	    
	    // nbr is not isometric to any lattice of the table (with its hash, which greedy_checked does not
	    // change)
	    hash_table_add_new(slow_genus, nbr, nbr_hash);
	    
	    // The genus rep isometries were initialized only to contain the
	    // isometry between the parent and its child, we now want to update
	    // these isometries so that they are rational isometries between the
	    // "mother" quadratic form and the genus rep.
	    isometry_mul(genus->isoms[slow_genus->num_stored-1], genus->isoms[current], s);

#ifdef DEBUG_LEVEL_FULL
	    assert(isometry_is_isom(genus->isoms[slow_genus->num_stored-1], q, nbr));
#endif // DEBUG_LEVEL_FULL
	    
	    isometry_clear(s);
	    
	    // 1 / #Aut(nbr), which the table keeps
	    fmpq_set(mass_form, slow_genus->probs[slow_genus->num_stored-1]);
	    fmpq_add(acc_mass, acc_mass, mass_form);
	    if (canonical && (fmpq_cmp(acc_mass, mass) > 0)) {
	      failed = true;
	      genus_full = true;
	    }
	    else if (h == -1)
	      genus_full = mass_is_reached(acc_mass, mass);
	    else
	      genus_full = (h == slow_genus->num_stored);
	    
#ifdef DEBUG_LEVEL_FULL
	    printf("acc_mass = ");
	    fmpq_print(acc_mass);
	    printf("\n");
#endif // DEBUG_LEVEL_FULL
	  }
	  
#ifndef NBR_DATA
	  nbr_process_advance(nbr_man);
#else
	  nbr_data_get_next_neighbor(nbr_man);
#endif // NBR_DATA
	}
	
#ifndef NBR_DATA
	i++;
	nbr_process_clear(nbr_man);
	}
#else
	nbr_data_clear(nbr_man);
#endif // NBR_DATA
	current++;
      }
      
    }

  red_set_clear(&red_set);
  red_set_clear(&canon_set);
  fmpq_clear(acc_mass);
  fmpq_clear(mass_form);
  fmpz_clear(prime);
    

  return !failed;
}

/* compute the genus of a quadratic form */
// genus_init_square_matrix, which with_dims false does not find the automorphism groups and the dimensions
// of the spaces of the conductors: for a genus used only for its classes and isometries. dims, lut_positions
// and num_auts are then allocated, so that genus_clear frees them, with no classes in the spaces.
static void genus_init_square_matrix_dims(genus_t genus, const square_matrix_t q, int h, bool with_dims);

void genus_init_square_matrix(genus_t genus, const square_matrix_t q, int h)
{
  genus_init_square_matrix_dims(genus, q, h, true);
}

static void genus_init_square_matrix_dims(genus_t genus, const square_matrix_t q, int h, bool with_dims)
{
  fmpq_t mass;
  size_t genus_size;
  hash_table_t slow_genus;
  int i;

  // the neighbors of a lattice and its isometries are computed only for a positive definite one
  if (!square_matrix_is_positive_definite(q)) {
    fprintf(stderr, "Error: the lattice is not positive definite\n");
    exit(EXIT_FAILURE);
  }
  // and its discriminant is half of the determinant of its Gram matrix
  if (!square_matrix_is_even(q)) {
    fprintf(stderr, "Error: the lattice is not even, the diagonal of its Gram matrix has an odd entry\n");
    exit(EXIT_FAILURE);
  }

  disc_init_set(genus->disc, q);

  fmpq_init(mass);
  get_mass(mass, q);
  
#ifdef DEBUG_LEVEL_FULL
  printf("mass = ");
  fmpq_print(mass);
  printf("\n");
#endif // DEBUG_LEVEL_FULL

  spinor_init_square_matrix(genus->spinor, q);

  genus_size = genus_size_estimate(mass);

  // initializing the conductors
  conductors_init(genus);

  // by the canonical gram matrices, and when one of them cannot be found, with isometry tests
  if (!genus_search(genus, slow_genus, q, h, mass, genus_size, true)) {
    for (i = 0; i < slow_genus->num_stored; i++)
      isometry_clear(genus->isoms[i]);
    free(genus->isoms);
    hash_table_clear(slow_genus);
    genus_search(genus, slow_genus, q, h, mass, genus_size, false);
  }

  if (with_dims) {
    hash_table_recalibrate(genus->genus_reps, slow_genus);
    hash_table_clear(slow_genus);
  }
  else
    // the table of the search is kept as it is: it is used only to find the classes and isometries
    memcpy(genus->genus_reps, slow_genus, sizeof(hash_table));

  assert(genus->genus_reps->num_stored > 0);

  if (with_dims)
    dimensions_init(genus);
  else {
    slong c;
    genus->dims = (slong*)calloc(genus->num_conductors, sizeof(slong));
    genus->lut_positions = (slong**)malloc(genus->num_conductors * sizeof(slong*));
    genus->num_auts = (slong**)malloc(genus->num_conductors * sizeof(slong*));
    for (c = 0; c < genus->num_conductors; c++) {
      genus->lut_positions[c] = (slong*)malloc(genus->genus_reps->num_stored * sizeof(slong));
      genus->num_auts[c] = (slong*)malloc(genus->genus_reps->num_stored * sizeof(slong));
    }
  }

  fmpq_clear(mass);
  
  return;
}

/* clear the memory allocated for the genus */
void genus_clear(genus_t genus)
{
  slong c;

  hecke_ev_cache_clear(genus);
  fmpz_clear(genus->disc);
  
  for (c = 0; c < genus->num_conductors; c++)
    free(genus->num_auts[c]);
  for (c = 0; c < genus->genus_reps->num_stored; c++)
    isometry_clear(genus->isoms[c]);
  
  if (genus->genus_reps->num_stored > 0)
    free(genus->isoms);
  
  for (c = 0; c < genus->num_conductors; c++)
    free(genus->lut_positions[c]);

  if (genus->num_conductors > 0) {
    free(genus->num_auts);
    free(genus->lut_positions);
    free(genus->dims);
    free(genus->conductors);
    spinor_clear(genus->spinor);
  }
  
  hash_table_clear(genus->genus_reps);
  return;
}

/* Check whether two lattices, given by their gram matrices, are isometric over Q.
   If so, construct an isometry between them. */
// !! TODO - right now we are doing it very naively, by constructing neighbors
// We should replace it by proper Gram-Schmidt
bool square_matrix_is_Q_isometric(isometry_t isom, const square_matrix_t A, const square_matrix_t B)
{
  isometry_t isom_A, isom_B, isom_B_inv;
  neighbor_manager_t nbr_man;
  square_matrix_t nbr;
  int i, p;
  fmpz_t prime;
  bool found = false;
  
  fmpz_init(prime);
  isometry_init(isom_A);
  isometry_init(isom_B);
  isometry_init(isom_B_inv);
  square_matrix_init(nbr);

  p = 2;
  i = 0;
  while (!found) {
    nbr_process_init(nbr_man, A, p, i, isom_A);
    while (!nbr_process_has_ended(nbr_man)) {
      nbr_process_build_nb_and_isom(nbr, isom_A, nbr_man);
      found = is_isometric(isom_B, B, nbr);
#ifdef DEBUG_LEVEL_FULL
      assert(isometry_is_isom(isom_A, A, nbr));
#endif // DEBUG_LEVEL_FULL
      if (found) {
	isometry_inv(isom_B_inv, isom_B);
#ifdef DEBUG_LEVEL_FULL
	assert(isometry_is_isom(isom_B, B, nbr));
	assert(isometry_is_isom(isom_B_inv, nbr, B));
#endif // DEBUG_LEVEL_FULL
	isometry_mul(isom, isom_A, isom_B_inv);
#ifdef DEBUG_LEVEL_FULL
	assert(isometry_is_isom(isom, A, B));
#endif // DEBUG_LEVEL_FULL
	break;
      }
      nbr_process_advance(nbr_man);
    }
    nbr_process_clear(nbr_man);
    i++;
    if (i == p) {
      fmpz_nextprime(prime, prime, true);
      p = fmpz_get_si(prime);
      i = 0;
    }
  }

  square_matrix_clear(nbr);
  isometry_clear(isom_A);
  isometry_clear(isom_B);
  isometry_clear(isom_B_inv);
  fmpz_clear(prime);
  
  return found;
}
 
/* Find isometries from the lattice whose gram matrix is A to each of the h lattices whose gram matrices are the
   elements of the list B. Return the isometries in isoms, for which memory is assumed to be allocated.
   Exits with an error if one of the lattices of B is not in the genus of A. */
// for now, this is faster (do one round and collect all)
// assumes isoms are initialized and that B and isoms are of length h
void square_matrix_find_isometries(isometry_t* isoms, const square_matrix_t A, const square_matrix_t* B, int h)
{
  genus_t genus;
  isometry_t isom_B, isom_B_inv;
  slong i, rep_idx;
  double theta_time, isom_time;
  slong num_isom = 0;

  theta_time = isom_time = 0;
  
  // The genus of A is found from its mass, and not by looking for h lattices, since the lattices
  // of B might not all be in it. Then there could be less than h lattices in the genus.
  // only the classes and the isometries of this genus are used
  genus_init_square_matrix_dims(genus, A, -1, false);
  isometry_init(isom_B);

  for (i = 0; i < h; i++) {
    rep_idx = hash_table_index_and_isom(genus->genus_reps, B[i], isom_B, &theta_time, &isom_time, &num_isom);
    if (rep_idx < 0) {
      fprintf(stderr, "Error: the lattice at index %ld of the genus is not in the genus of the first lattice\n", i);
      exit(EXIT_FAILURE);
    }
#ifdef DEBUG_LEVEL_FULL
    assert(isometry_is_isom(isom_B, B[i], genus->genus_reps->keys[rep_idx]));
    assert(isometry_is_isom(genus->isoms[rep_idx], A, genus->genus_reps->keys[rep_idx]));
#endif // DEBUG_LEVEL_FULL
    isometry_inv(isom_B_inv, isom_B);
    isometry_mul(isoms[i], genus->isoms[rep_idx], isom_B_inv);
#ifdef DEBUG_LEVEL_FULL
    assert(isometry_is_isom(isoms[i], A, B[i]));
#endif // DEBUG_LEVEL_FULL
  }
  
  isometry_clear(isom_B);
  genus_clear(genus);
  
  return;
}

/* Add the h lattices of reps to the table, as the classes of a genus. Exits with an error if they cannot be
   the classes of a genus: if one of them is not positive definite or not even, if they do not all have the same
   discriminant, if two of them are isometric, or if their mass is not the mass of the genus of the first one.
   This does not check that they are all in the genus of the first one. */
static void hash_table_add_genus_reps(hash_table_t table, const square_matrix_t* reps, size_t h)
{
  fmpz_t disc, rep_disc;
  fmpq_t mass, acc_mass;
  size_t i;

  fmpq_init(mass);
  fmpq_init(acc_mass);
  fmpq_zero(acc_mass);

  for (i = 0; i < h; i++) {
    // the hash of a lattice and its isometries are computed only for a positive definite one
    if (!square_matrix_is_positive_definite(reps[i])) {
      fprintf(stderr, "Error: the lattice at index %zu of the genus is not positive definite\n", i);
      exit(EXIT_FAILURE);
    }
    // its discriminant is half of the determinant of its Gram matrix
    if (!square_matrix_is_even(reps[i])) {
      fprintf(stderr, "Error: the lattice at index %zu of the genus is not even, the diagonal of its Gram matrix has an odd entry\n", i);
      exit(EXIT_FAILURE);
    }
    if (i == 0)
      disc_init_set(disc, reps[0]);
    disc_init_set(rep_disc, reps[i]);
    if (!fmpz_equal(rep_disc, disc)) {
      fprintf(stderr, "Error: the lattice at index %zu of the genus has discriminant ", i);
      fmpz_fprint(stderr, rep_disc);
      fprintf(stderr, ", and the first lattice has discriminant ");
      fmpz_fprint(stderr, disc);
      fprintf(stderr, "\n");
      exit(EXIT_FAILURE);
    }
    fmpz_clear(rep_disc);
    // a lattice which is isometric to one in the table is not added to it
    if (!hash_table_add(table, reps[i])) {
      fprintf(stderr, "Error: the lattice at index %zu of the genus is isometric to one of the lattices before it\n", i);
      exit(EXIT_FAILURE);
    }
    // the table has the inverse of the number of automorphisms of the lattice
    fmpq_add(acc_mass, acc_mass, table->probs[i]);
  }

  get_mass(mass, reps[0]);
  if (!fmpq_equal(acc_mass, mass)) {
    fprintf(stderr, "Error: the lattices of the genus have mass ");
    fmpq_fprint(stderr, acc_mass);
    fprintf(stderr, ", and the mass of the genus of the first lattice is ");
    fmpq_fprint(stderr, mass);
    fprintf(stderr, "\n");
    exit(EXIT_FAILURE);
  }

  fmpz_clear(disc);
  fmpq_clear(mass);
  fmpq_clear(acc_mass);

  return;
}

/* Initialize a genus from a list of gram matrices for the genus representatives.
   Exits with an error if these are not the classes of a genus. */
void genus_init_set_square_matrix_vec(genus_t genus, const square_matrix_t* reps, size_t h)
{
  size_t genus_size;
  hash_table_t slow_genus;

  assert(h > 0);

  genus_size = (4 * h) / 3; // load factor

  hash_table_init(slow_genus, genus_size);

  hash_table_add_genus_reps(slow_genus, reps, h);

  disc_init_set(genus->disc, reps[0]);

  spinor_init_square_matrix(genus->spinor, reps[0]);

  hash_table_recalibrate(genus->genus_reps, slow_genus);

  hash_table_clear(slow_genus);

  // constructing isometries between the forms
  genus->isoms = (isometry_t*)malloc(h * sizeof(isometry_t));

  // this also checks that the lattices are all in the genus of the first one
  square_matrix_find_isometries(genus->isoms, reps[0], reps, h);
  
  // initializing the conductors
  
  conductors_init(genus);

  assert(genus->genus_reps->num_stored > 0);

  dimensions_init(genus);
      
  return;
}

/* Initialize a genus from a list of gram matrices for the genus representatives, and a list of specific isometries
   from the firt representative to all the others. Exits with an error if these cannot be the classes of a genus,
   or if one of the isometries is not an isometry from the first representative to the one it is given for.
   This does not check that the representatives are all in the genus of the first one. */
void genus_init_set_square_matrix_vec_and_isoms(genus_t genus, const square_matrix_t* reps,
						const isometry_t* isoms, size_t h)
{
  size_t genus_size;
  hash_table_t slow_genus;
  fmpz_t denom_gcd;
  
  size_t i;

  assert(h > 0);

  genus_size = (4 * h) / 3; // load factor

  hash_table_init(slow_genus, genus_size);

  hash_table_add_genus_reps(slow_genus, reps, h);

  disc_init_set(genus->disc, reps[0]);

  spinor_init_square_matrix(genus->spinor, reps[0]);

  hash_table_recalibrate(genus->genus_reps, slow_genus);

  hash_table_clear(slow_genus);

  // constructing isometries between the forms
  genus->isoms = (isometry_t*)malloc(h * sizeof(isometry_t));
  fmpz_init(denom_gcd);
  for (i = 0; i < h; i++) {
    isometry_init_set(genus->isoms[i], isoms[i]);
    if (!isometry_is_isom(genus->isoms[i], reps[0], reps[i])) {
      fprintf(stderr, "Error: the isometry at index %zu of the genus is not an isometry from the first lattice to the lattice at that index\n", i);
      exit(EXIT_FAILURE);
    }
    // The isometries of the genus are multiplied by those to the neighbors,
    // and the character at a prime dividing the discriminant is found for
    // the product. When that prime divides the denominator of the product it
    // is found for a product which takes the lattice to a neighbor of it at
    // that prime, and not for any isometry.
    fmpz_gcd_ui(denom_gcd, genus->disc, genus->isoms[i]->denom);
    if (!fmpz_is_one(denom_gcd)) {
      fprintf(stderr, "Error: the denominator %" PRId64 " of the isometry at index %zu of the genus is not prime to the discriminant\n",
	      genus->isoms[i]->denom, i);
      exit(EXIT_FAILURE);
    }
  }
  fmpz_clear(denom_gcd);
  
  // initializing the conductors
  
  conductors_init(genus);

  assert(genus->genus_reps->num_stored > 0);

  dimensions_init(genus);
      
  return;
}

/* Sets res to the isometry inv(L) * isom * R, for L and R which are integral with determinant 1 or
   -1. When isom is an isometry from A to B, L is one from A to A' and R is one from B to B', this is
   the isometry from A' to B'. The product is found with big integers, since the entries of L and R
   can be large when those of the product are not. Returns false, and leaves res as it is, when the
   product or its inverse does not fit in 64 bits. */
static bool isometry_change_bases(isometry_t res, const fmpz_mat_t L, const isometry_t isom, const fmpz_mat_t R)
{
  fmpz_mat_t M, P;
  fmpz_t den;
  square_matrix_t num, inv;
  Z64 inv_denom;
  int i, j;
  bool fits;

  fmpz_mat_init_set_square_matrix(M, isom->s);
  fmpz_mat_init(P, QF_RANK, QF_RANK);
  fmpz_init(den);

  // the inverse of L is P / den
  fits = fmpz_mat_inv(P, den, L) && fmpz_is_pm1(den);
  if (fits) {
    fmpz_mat_scalar_mul_fmpz(P, P, den);
    fmpz_mat_mul(P, P, M);
    fmpz_mat_mul(P, P, R);
    for (i = 0; fits && (i < QF_RANK); i++)
      for (j = 0; fits && (j < QF_RANK); j++)
	fits = fmpz_fits_si(fmpz_mat_entry(P, i, j));
  }
  if (fits) {
    square_matrix_set_fmpz_mat(num, P);
    fits = square_matrix_inv_fits(inv, &inv_denom, num, isom->denom);
  }
  if (fits) {
    square_matrix_set(res->s, num);
    square_matrix_set(res->s_inv, inv);
    res->denom = isom->denom;
    res->inv_denom = inv_denom;
  }

  fmpz_mat_clear(M);
  fmpz_mat_clear(P);
  fmpz_clear(den);

  return fits;
}

/* Replace each of the h lattices of reps by a reduction of it, when that lowers the largest diagonal
   entry of its gram matrix: every lattice which is found by the Hecke operators is tested for an
   isometry with these, and the test lists the vectors up to this entry. If isoms is not NULL it has
   an isometry from the first lattice to each of the lattices, and these are replaced by the same
   isometries in the reduced bases. If one of them does not fit in 64 bits in these bases, the
   lattices and the isometries are all left as they are. Returns whether a lattice was replaced.
   If isoms is NULL the isometries are found later, from the reduced bases. They are isometries
   over the rationals, which are determined only up to the isometries of the rational quadratic
   space, and the ones which are found depend on the bases. */
static bool genus_reps_reduce(square_matrix_t* reps, isometry_t* isoms, size_t h)
{
  square_matrix_t* red;
  isometry_t* red_isoms;
  fmpz_mat_t* t;
  size_t i;
  bool fits, is_replaced;

  red = (square_matrix_t*)malloc(h * sizeof(square_matrix_t));
  t = (fmpz_mat_t*)malloc(h * sizeof(fmpz_mat_t));
  red_isoms = (isometry_t*)malloc(h * sizeof(isometry_t));

  is_replaced = false;
  for (i = 0; i < h; i++) {
    square_matrix_set(red[i], reps[i]);
    fmpz_mat_init(t[i], QF_RANK, QF_RANK);
    if (square_matrix_reduce_basis(red[i], t[i]))
      is_replaced = true;
  }

  fits = true;
  if (isoms != NULL)
    for (i = 0; fits && (i < h); i++)
      fits = isometry_change_bases(red_isoms[i], t[0], isoms[i], t[i]);

  is_replaced = is_replaced && fits;

  if (is_replaced)
    for (i = 0; i < h; i++) {
      square_matrix_set(reps[i], red[i]);
      if (isoms != NULL)
	isometry_init_set(isoms[i], red_isoms[i]);
    }

  for (i = 0; i < h; i++)
    fmpz_mat_clear(t[i]);
  free(red);
  free(t);
  free(red_isoms);

  return is_replaced;
}

/* Initialize the genus from a file */
void genus_init_file(genus_t genus, const char* genus_fname, size_t disc, bool with_isom, bool reduce)
{
  square_matrix_t* genus_reps = NULL;
  isometry_t* isoms = NULL;
  size_t genus_size;

  if (with_isom)
    genus_size = read_genus_and_isom(&genus_reps, &isoms, genus_fname, disc);
  else
    genus_size = read_genus(&genus_reps, genus_fname, disc);

  // The eigenvalues do not depend on the bases of the lattices. With isometries which are given, the
  // Hecke matrices and the eigenvectors do not either. Without them the isometries are found from
  // the bases, and on a space of nontrivial conductor the signs of the entries depend on them.
  if (reduce && (genus_size > 0) && genus_reps_reduce(genus_reps, with_isom ? isoms : NULL, genus_size))
    fprintf(stderr, "The bases of the lattices of the genus were reduced. With -noreduce they are used as they are given.\n");

  if ((genus_size > 0) && (with_isom))
    genus_init_set_square_matrix_vec_and_isoms(genus, genus_reps, isoms, genus_size);
  else if (genus_size > 0)
    genus_init_set_square_matrix_vec(genus, genus_reps, genus_size);
  else {
    // The spaces of an empty genus are found from its discriminant, which
    // cannot be 0.
    if (disc == 0) {
      fprintf(stderr, "Error: in the genus file %s, the genus of discriminant 0 is empty\n", genus_fname);
      exit(EXIT_FAILURE);
    }
    genus_init_empty(genus, disc);
  }
  
  free(genus_reps);
  free(isoms);
  return;
}

/* Write the classes of the genus as the genus of a genus file for -isom: a list of [gram matrix, isometry],
   with the gram matrices of the classes as the genus keeps them and the isometries from the first one which it
   uses, so that the genus read back from it with -isom has the same classes and isometries. */
void genus_fprint_isom(FILE* f, const genus_t genus)
{
  slong i, r, c;
  Z64 num, den, g, x, y;

  fprintf(f, "[");
  for (i = 0; i < genus->genus_reps->num_stored; i++) {
    fprintf(f, "%s[[", (i > 0) ? "," : "");
    for (r = 0; r < QF_RANK; r++) {
      fprintf(f, "%s[", (r > 0) ? "," : "");
      for (c = 0; c < QF_RANK; c++)
	fprintf(f, "%s%" PRId64, (c > 0) ? "," : "", genus->genus_reps->keys[i][r][c]);
      fprintf(f, "]");
    }
    fprintf(f, "],[");
    for (r = 0; r < QF_RANK; r++) {
      fprintf(f, "%s[", (r > 0) ? "," : "");
      for (c = 0; c < QF_RANK; c++) {
	num = genus->isoms[i]->s[r][c];
	den = genus->isoms[i]->denom;
	if (den < 0) {
	  num = -num;
	  den = -den;
	}
	g = gcdext(num, den, &x, &y);
	if (g < 0)
	  g = -g;
	if (g > 1) {
	  num /= g;
	  den /= g;
	}
	if (den == 1)
	  fprintf(f, "%s%" PRId64, (c > 0) ? "," : "", num);
	else
	  fprintf(f, "%s%" PRId64 "/%" PRId64, (c > 0) ? "," : "", num, den);
      }
      fprintf(f, "]");
    }
    fprintf(f, "]]");
  }
  fprintf(f, "]");

  return;
}

/* Initialize an empty genus, only from the discriminant */
void genus_init_empty(genus_t genus, size_t disc)
{
  fmpz_init_set_ui(genus->disc,disc);

  hash_table_init(genus->genus_reps, 0);

  spinor_init_fmpz(genus->spinor, genus->disc);

  conductors_init(genus);

  dimensions_init(genus);
  
  return;
}

/* check whether the genus is trivial */
bool genus_is_trivial_cond(const genus_t genus)
{
  bool only_trivial;
  slong c;
  
  only_trivial = true;
  for (c = 1; c < genus->num_conductors; c++) {
    if ((c > 0) && (genus->dims[c] > 0))
      only_trivial = false;
  }

  return only_trivial;
}
