/*****************************************************************
 *
 * Package : omf5 - orthogonal modular forms of rank 5
 * Filename : hash.c
 *
 * Description: Hash table for quickly testing
 *              isometry between lattices.
 *
 *****************************************************************
 */

// System dependencies

#include <assert.h>
#include <stdlib.h>
#include <math.h>

// Required packages dependencies

#include <carat/symm.h>
#include <flint/ulong_extras.h>

// Self dependencies

#include <time.h>

#include "aut_grp.h"
#include "canonical.h"
#include "hash.h"
#include "isometry.h"
#include "matrix_tools.h"
#include "nbr_data.h"
#include "neighbor.h"

// an initial number of terms to use from the theta series
// TODO : We should be able to determine thes in a smarter way

#define INITIAL_THETA_PREC  25

/* hash_vec is a hash function on a vector of integers */
// hash_vec is defined in the end, as different choices of hash functions might lead to extremely
// different performance times
hash_t hash_vec(const int* vec, unsigned int n);

/* a helper function to add an entry to the table */
int _add(hash_table_t table, const square_matrix_t key, hash_t val, int do_push_back);

/* the lookup by canonical gram matrices, below */
static int canon_index_find(isometry_t isom, const hash_table_t table, const square_matrix_t key);

/* Adds to cnt[n] the number of vectors x of the reduced gram matrix q, up to sign, with x q x^t = n, for
   1 <= n <= bound, by the enumeration of Fincke and Pohst on q = R^t R. The bounds of each coordinate are found
   in floating point with a margin, and the norm of each vector is computed exactly. */
static void count_short_rec(int* cnt, int bound, const square_matrix_t q, double m[QF_RANK][QF_RANK], int i,
			    Z64* x, double rem, bool zero_above)
{
  double c, r;
  Z64 t, lo, hi, nrm;
  int j, k;

  if (i < 0) {
    if (zero_above)
      return;
    nrm = 0;
    for (j = 0; j < QF_RANK; j++)
      for (k = 0; k < QF_RANK; k++)
	nrm += x[j] * q[j][k] * x[k];
    if ((nrm >= 1) && (nrm <= bound))
      cnt[nrm]++;
    return;
  }
  c = 0;
  for (j = i + 1; j < QF_RANK; j++)
    c -= m[i][j] * (double)x[j];
  r = (rem > 0) ? sqrt(rem / m[i][i]) : 0;
  lo = (Z64)ceil(c - r - 1e-6);
  hi = (Z64)floor(c + r + 1e-6);
  // up to sign: the last nonzero coordinate (the first one fixed) is positive
  if (zero_above && (lo < 0))
    lo = 0;
  for (t = lo; t <= hi; t++) {
    x[i] = t;
    count_short_rec(cnt, bound, q, m, i - 1, x, rem - m[i][i] * ((double)t - c) * ((double)t - c) + 1e-9 * (1 + rem),
		    zero_above && (t == 0));
  }
  x[i] = 0;
}

/* counts[k] = the number of vectors x, up to sign, with x Q x^t = 2(k+1), for k < num_norms, and, when num_diag
   is not NULL, *num_diag = the number with 1 <= x Q x^t <= diag, for the reduced gram matrix red: the numbers
   that short_vectors(Q, n, n, 0, 1, ...) and short_vectors(Q, diag, 1, 0, 1, ...) count, from one enumeration
   of the vectors of norm at most the largest of these bounds, which keeps no vector. */
static void count_short_by_norm(int* counts, int num_norms, int* num_diag, int diag, const square_matrix_t red)
{
  double m[QF_RANK][QF_RANK];
  Z64 x[QF_RANK];
  int* cnt;
  int bound, i, j, k;

  bound = 2 * num_norms;
  if ((num_diag != NULL) && (diag > bound))
    bound = diag;
  for (i = 0; i < num_norms; i++)
    counts[i] = 0;
  if (num_diag != NULL)
    *num_diag = 0;
  if (bound < 1)
    return;
  // m: the coefficients of q(x) = sum_i m_ii (x_i + sum_{j > i} m_ij x_j)^2
  for (i = 0; i < QF_RANK; i++)
    for (j = 0; j < QF_RANK; j++)
      m[i][j] = (double)red[i][j];
  for (i = 0; i < QF_RANK; i++) {
    for (j = i + 1; j < QF_RANK; j++)
      m[i][j] /= m[i][i];
    for (j = i + 1; j < QF_RANK; j++)
      for (k = j; k < QF_RANK; k++)
	m[j][k] -= m[i][j] * m[i][k] * m[i][i];
  }
  cnt = (int*)calloc(bound + 1, sizeof(int));
  for (i = 0; i < QF_RANK; i++)
    x[i] = 0;
  count_short_rec(cnt, bound, red, m, QF_RANK - 1, x, (double)bound + 1e-6, true);
  for (i = 0; i < num_norms; i++)
    counts[i] = cnt[2 * (i + 1)];
  if (num_diag != NULL)
    for (i = 1; i <= diag; i++)
      *num_diag += cnt[i];
  free(cnt);
#ifdef DEBUG
  {
    matrix_TYP *Q = matrix_TYP_init_set_square_matrix(red), *SV;
    int c;
    for (i = 0; i < num_norms; i++) {
      SV = short_vectors(Q, 2 * (i + 1), 2 * (i + 1), 0, 1, &c);
      free_mat(SV);
      assert(c == counts[i]);
    }
    if (num_diag != NULL) {
      SV = short_vectors(Q, diag, 1, 0, 1, &c);
      free_mat(SV);
      assert(c == *num_diag);
    }
    free_mat(Q);
  }
#endif // DEBUG
}

/* hash a form using its theta series */
// This should be the declaration, but for some reason short_vectors doesn't restrict the pointer to be constant
// Since we don't want to copy the matrix, we leave it at that.
hash_t hash_form(const square_matrix_t q, W32 theta_prec)
{
  square_matrix_t red;
  hash_t x;
  int* num_short;

  assert(square_matrix_is_positive_definite(q));
  // The numbers of vectors of each norm do not depend on the basis, and the search for them is very
  // slow in a basis which is far from reduced, so they are counted in a reduced basis.
  square_matrix_set(red, q);
  if (square_matrix_is_far_from_reduced(q) && !greedy_reduce_try(red))
    square_matrix_reduce(red);
  num_short = (int*)malloc((theta_prec > 0 ? theta_prec : 1) * sizeof(int));
  count_short_by_norm(num_short, theta_prec, NULL, 0, red);

  x = hash_vec(num_short, theta_prec);

  free(num_short);
  
  return x;
}

/* initialize a hash table of given size */
void hash_table_init(hash_table_t table, hash_t hash_size)
{
  hash_t i, log_hash_size, n;

  log_hash_size = 0;
  n = hash_size;
  while (n >>= 1) {
    log_hash_size++;
  }

  // It is easier to work with powers of 2 for memory allocation
  table->capacity = 1LL << log_hash_size;
  table->mask = (1LL << (log_hash_size + 1)) - 1;
  table->keys = (square_matrix_t*) malloc(table->capacity * sizeof(square_matrix_t));
  table->vals = (hash_t*) malloc(table->capacity * sizeof(hash_t));
  table->key_ptr = (hash_t*) malloc(2*table->capacity * sizeof(int));
  table->counts = (W32*) malloc(2*table->capacity * sizeof(int));
  table->probs = (fmpq_t*) malloc(table->capacity * sizeof(fmpq_t));
  for (i = 0; i < table->capacity; i++)
    fmpq_init(table->probs[i]);
  table->num_stored = 0;
  table->theta_prec = INITIAL_THETA_PREC;
  table->red_on_isom = TRUE;
  table->isom_cache = NULL;
  table->pair_cache = NULL;
  table->canon_index = NULL;

  for (i = 0; i < 2*table->capacity; i++) {
    table->key_ptr[i] = -1;
    table->counts[i] = 0;
  }
  
  return;
}

// The number of terms of the theta series in the hash, theta_prec, is the one of the smallest expected cost
// of looking up a lattice: computing the theta series, and then testing it for isometry against the
// classes of the same hash. These costs are counted in short vectors rather than measured, so that the
// choice, and with it the path of the program, depends only on the genus. For a reduced lattice, the
// theta series to theta_prec terms costs about the V vectors of norm at most 2 theta_prec which it
// enumerates, and CALIB_PREC_COST for each term; an isometry test costs about
// CALIB_ISOM_FACTOR S^CALIB_ISOM_EXP, with S the average over the classes of the number of vectors of
// norm at most the largest diagonal entry of their reduced Gram matrix, which the test enumerates. The
// constants were fitted to timings of the discriminants up to 1000, where S predicts the time of a test
// (correlation 0.87 of the logarithms) and the choice costs at most 1% more on average than the best one.
#define CALIB_MAX_THETA_PREC 14
#define CALIB_PREC_COST 24.0
#define CALIB_ISOM_FACTOR 6.8
#define CALIB_ISOM_EXP 1.12

// the numbers of vectors of norms 2, 4, ..., 2 CALIB_MAX_THETA_PREC of q, as hash_form counts them, and
// the number of vectors of norm at most the largest diagonal entry, both in a reduced basis
static void calib_counts(int* num_short, int* num_diag, const square_matrix_t q)
{
  square_matrix_t red;
  int d, r;

  square_matrix_set(red, q);
  if (square_matrix_is_far_from_reduced(q) && !greedy_reduce_try(red))
    square_matrix_reduce(red);
  d = 0;
  for (r = 0; r < QF_RANK; r++)
    if (red[r][r] > d)
      d = red[r][r];
  count_short_by_norm(num_short, CALIB_MAX_THETA_PREC, num_diag, d, red);
  return;
}

/*  recalibrate the hash table to use a different number of terms from the theta series, to optimize performance. */
void hash_table_recalibrate(hash_table_t new_table, const hash_table_t table)
{
  hash_t offset, i, n;
  W32 theta_prec, k;
  int* num_short;
  int num_diag;
  double vecs, isom_cost, coll, cost, best_cost;
  fmpq_t* wt_cnts;
  fmpq_t mass;

  n = table->num_stored;
  fmpq_init(mass);
  fmpq_zero(mass);

  hash_table_init(new_table, table->capacity);
  
  wt_cnts = (fmpq_t*) malloc(2*table->capacity*sizeof(fmpq_t));
  for (i = 0; i < 2 * table->capacity; i++) {
    fmpq_init(wt_cnts[i]);
  }

  for (offset = 0; offset < n; offset++) {
    fmpq_add(mass, mass, table->probs[offset]);
  }

  for (offset = 0; offset < n; offset++) {
    fmpq_div(new_table->probs[offset], table->probs[offset], mass);
  }

  // the theta series of each class to CALIB_MAX_THETA_PREC terms; the hash with k terms is that of the
  // first k of them
  num_short = (int*)malloc((n > 0 ? n : 1) * CALIB_MAX_THETA_PREC * sizeof(int));
  isom_cost = 0;
  for (offset = 0; offset < n; offset++) {
    calib_counts(num_short + offset * CALIB_MAX_THETA_PREC, &num_diag, table->keys[offset]);
    isom_cost += num_diag;
  }
  if (n > 0)
    isom_cost /= n;
  isom_cost = CALIB_ISOM_FACTOR * pow(isom_cost, CALIB_ISOM_EXP);

  theta_prec = 0;
  best_cost = 0;
  vecs = 0;
  for (k = 0; k <= CALIB_MAX_THETA_PREC; k++) {
    // the expected number of isometry tests of a lookup, from the collisions of the hashes weighted by
    // the masses of the classes
    for (i = 0; i < 2*table->capacity; i++) {
      fmpq_zero(wt_cnts[i]);
      new_table->counts[i] = 0;
    }
    for (offset = 0; offset < n; offset++) {
      hash_t idx = hash_vec(num_short + offset * CALIB_MAX_THETA_PREC, k) & table->mask;
      fmpq_add(wt_cnts[idx], wt_cnts[idx], new_table->probs[offset]);
      new_table->counts[idx]++;
      if (k > 0)
	vecs += num_short[offset * CALIB_MAX_THETA_PREC + k - 1];
    }
    coll = 0;
    for (i = 0; i < 2*table->capacity; i++)
      coll += new_table->counts[i] * fmpq_get_d(wt_cnts[i]);
    coll -= 1;
    cost = ((n > 0) ? vecs / n : 0) + CALIB_PREC_COST * k + coll * isom_cost;
    if ((k == 0) || (cost < best_cost)) {
      best_cost = cost;
      theta_prec = k;
    }
  }

#ifdef DEBUG_LEVEL_FULL
  printf("Recalibrated with theta_prec = %u\n", theta_prec);
#endif // DEBUG_LEVEL_FULL
  
  new_table->theta_prec = theta_prec;

  // revert the used counts
  for (i = 0; i < 2*new_table->capacity; i++) {
    new_table->counts[i] = 0;
  }
  
  // adding all keys
  for (offset = 0; offset < n; offset++)
    hash_table_add(new_table, table->keys[offset]);

  for (i = 0; i < 2 * table->capacity; i++)
    fmpq_clear(wt_cnts[i]);
  free(wt_cnts);
  fmpq_clear(mass);
  free(num_short);
  return;
}

/* insert a key to the hash table at a specific index */
// key is non-const to prevent copying the matrices
int hash_table_insert(hash_table_t table, const square_matrix_t key, hash_t val,
		      int index, int do_push_back)
{
  int offset;
  
  if (table->num_stored == table->capacity) {
    hash_table_expand(table);
    return _add(table, key, val, do_push_back);
  }

  offset = table->num_stored;
  ++table->num_stored;

  if (do_push_back) {
    square_matrix_set(table->keys[offset],key);
    table->vals[offset] = val;
    fmpq_set_si(table->probs[offset], 1, aut_grp_order(key));
  }

  table->key_ptr[index] = offset;
  table->counts[(val & table->mask)]++;
  
  return 1; 
}

/* a helper function to add an entry to the hash table */
int _add(hash_table_t table, const square_matrix_t key, hash_t val, int do_push_back)
{
  int offset, i;
  hash_t index;
  isometry_t isom;

  index = val & table->mask;
  i = 0;
  while (i <= table->counts[val & table->mask]) {
    offset = table->key_ptr[index];
    if (offset == -1) 
      return hash_table_insert(table, key, val, index, do_push_back);
    // we first check equal hashes before testing an isometry
    if ((table->vals[offset] & table->mask) == (val & table->mask)) {
      i++;
      if (table->vals[offset] == val) {
	if (is_isometric(isom, table->keys[offset], key))
	  return 0;
      }
    }
    index = (index + 1) & table->mask;
  }

  offset = table->key_ptr[index];
  while (offset != -1) {
    index = (index + 1) & table->mask;
    offset = table->key_ptr[index];
  }
  return hash_table_insert(table, key, val, index, do_push_back);
  
}

/* add a lattice to the table */
int hash_table_add(hash_table_t table, const square_matrix_t key)
{
  return _add(table, key, hash_form(key, table->theta_prec), 1);
}

/* Add a lattice with the hash val to the table, when it is known not to be isometric to any lattice of
   the table with this hash. It takes the place hash_table_add would give it, without its isometry tests. */
void hash_table_add_new(hash_table_t table, const square_matrix_t key, hash_t val)
{
  hash_t index;

  index = val & table->mask;
  while (table->key_ptr[index] != -1)
    index = (index + 1) & table->mask;
  hash_table_insert(table, key, val, index, 1);

  return;
}

/* a modified version of exists to be able to run over all with the same
hash value */
bool hash_table_get_key(square_matrix_t new_key, const hash_table_t table, hash_t value, int* index)
{
  int offset;

  if (*index == -1) 
    *index = value & table->mask;
  else
    *index = (*index + 1) & table->mask;
  
  offset = table->key_ptr[*index];
  if (offset == -1)
    return false;

  // the hash of each key is kept in vals
  while (table->vals[offset] != value) {
    *index = (*index + 1) & table->mask;
    offset = table->key_ptr[*index];
    if (offset == -1)
      return false;
  }

  square_matrix_set(new_key, table->keys[offset]);
  
  return true;
}

/* Checks whether there exists a lattice with the same hash in the table.
   If check_isom is set, checks whether there is an isometric one. */
int hash_table_exists(const hash_table_t table, const square_matrix_t key, int check_isom)
{
  int offset, i;
  hash_t index, value;
  isometry_t isom;

  value = hash_form(key, table->theta_prec);
  
  index = value & table->mask;
  i = 0;
  while (i < table->counts[value & table->mask]) {
    offset = table->key_ptr[index];
    if (offset == -1)
      return 0;
    if ((table->vals[offset] & table->mask) == (value & table->mask)) {
      if ((table->counts[value & table->mask] == i + 1) && (!check_isom))
	return 1;
      i++;
      if (table->vals[offset] == value) {
	if (is_isometric(isom, table->keys[offset], key))
	   return 1;
      }
    }

    index = (index + 1) & table->mask;
  }

  return 0;
}

/* Returns the index in the hash table of a lattice with the same hash value,
   or an isometric lattice if check_isom is set. */

int hash_table_indexof(const hash_table_t table, const square_matrix_t key, int check_isom, double* theta_time, double* isom_time, slong* num_isom)
{
  int offset, i;
  hash_t index, value;
  clock_t cputime;
  isometry_t s;
  square_matrix_t key_copy;
  bool is_reduced;

  cputime = clock();
  // a key which is far from reduced is reduced once, for its theta series (which does not depend on
  // the basis) and for the isometry tests; another only when it is tested for isometry
  square_matrix_set(key_copy, key);
  is_reduced = false;
  if (table->red_on_isom && square_matrix_is_far_from_reduced(key)) {
    isometry_init(s);
    greedy_checked(key_copy, s);
    isometry_clear(s);
    is_reduced = true;
  }
  value = hash_form(key_copy, table->theta_prec);
  (*theta_time) += clock() - cputime;
  // when the hash does not determine the class, it is found by the canonical gram matrices if they can
  // be used, and otherwise by the isometry tests
  if (check_isom || (table->counts[value & table->mask] > 1)) {
    cputime = clock();
    offset = canon_index_find(NULL, table, key_copy);
    (*isom_time) += clock() - cputime;
    if (offset >= 0)
      return offset;
  }
  index = value & table->mask;
  i = 0;
  while (i < table->counts[value & table->mask]) {
    offset = table->key_ptr[index];
    assert(offset != -1);
    if ((table->vals[offset] & table->mask) == (value & table->mask)) {
      if ((table->counts[value & table->mask] == i + 1) && (!check_isom))
	return offset;
      i++;
      if (table->vals[offset] == value) {
	(*num_isom)++;
	cputime = clock();
	if (table->red_on_isom && !is_reduced) {
	  isometry_init(s);
	  greedy_checked(key_copy, s);
	  isometry_clear(s);
	  is_reduced = true;
	}
	if (is_isometric(s, table->keys[offset], key_copy)) {
	  (*isom_time) += clock() - cputime;
	  return offset;
	}
	(*isom_time) += clock() - cputime;
      }
    }

    index = (index + 1) & table->mask;
  }

  assert(false);

  return -1;
}

// ---- The cache of hash_table_index_and_isom ----
//
// The neighbors of the lattices of a genus reduce to few forms: at D = 148 and the weight (2, 1), 4.4
// million neighbors with -prec=100 reduce to 397 forms. The class of a form is unique, and the isometry
// found from it to a key of the table (by the canonical gram matrices, or by is_isometric) depends only
// on the two forms, so the cache keeps, for each reduced form found, the offset of its class and that
// isometry: the lookup then gives what the search gives. It holds at most ISOM_CACHE_MAX forms (about 35 MB), and is cleared with the table.
// is_isometric gives CARAT no automorphisms, so its search does not use rand() and depends on nothing but
// the two forms; if it is ever given generators of a group, the cache has to be checked again.

#define ISOM_CACHE_MAX (1 << 16)
// The forms of pair_reduce are many more (between 2^17 and 2^18 at D = 150 with -prec=100), and are kept
// in a cache of their own, so that they do not take the place of those of greedy; with at most 2^14 of
// them, the time is that of a cache of 2^16, for 20 MB.
#define PAIR_CACHE_MAX (1 << 14)
#define ISOM_CACHE_LEN (QF_RANK * (QF_RANK + 1) / 2)

typedef struct {
  slong cap, n;
  Z64* forms;              // ISOM_CACHE_LEN entries for each slot, the upper triangle of the form
  int* offsets;            // the offset of the class, or -1 for an empty slot
  isometry_struct* isoms;  // the isometry from the form to the key of the class
} isom_cache_struct;

static void isom_cache_form(Z64* v, const square_matrix_t q)
{
  int r, c, k = 0;
  for (r = 0; r < QF_RANK; r++)
    for (c = r; c < QF_RANK; c++)
      v[k++] = q[r][c];
}

static slong isom_cache_slot(const isom_cache_struct* C, const Z64* v)
{
  ulong h = UWORD(1469598103934665603);
  slong slot;
  int k;
  for (k = 0; k < ISOM_CACHE_LEN; k++)
    h = (h ^ (ulong)v[k]) * UWORD(1099511628211);
  for (slot = (slong)(h & (ulong)(C->cap - 1)); C->offsets[slot] >= 0; slot = (slot + 1) & (C->cap - 1)) {
    for (k = 0; (k < ISOM_CACHE_LEN) && (C->forms[ISOM_CACHE_LEN * slot + k] == v[k]); k++);
    if (k == ISOM_CACHE_LEN)
      break;
  }
  return slot;
}

static void isom_cache_alloc(isom_cache_struct* C, slong cap)
{
  slong i;
  C->cap = cap;
  C->n = 0;
  C->forms = (Z64*)malloc(cap * ISOM_CACHE_LEN * sizeof(Z64));
  C->offsets = (int*)malloc(cap * sizeof(int));
  C->isoms = (isometry_struct*)malloc(cap * sizeof(isometry_struct));
  for (i = 0; i < cap; i++)
    C->offsets[i] = -1;
}

static void isom_cache_free(isom_cache_struct* C)
{
  free(C->forms);
  free(C->offsets);
  free(C->isoms);
}

static void isom_cache_clear(void** cache)
{
  if (*cache != NULL) {
    isom_cache_free((isom_cache_struct*)(*cache));
    free(*cache);
    *cache = NULL;
  }
}

// the offset of the class of the reduced form q and the isometry from q to its key, or -1
static int isom_cache_find(isometry_t isom, const void* cache, const square_matrix_t q)
{
  const isom_cache_struct* C = (const isom_cache_struct*)cache;
  Z64 v[ISOM_CACHE_LEN];
  slong slot;
  if (C == NULL)
    return -1;
  isom_cache_form(v, q);
  slot = isom_cache_slot(C, v);
  if (C->offsets[slot] < 0)
    return -1;
  isom[0] = C->isoms[slot];
  return C->offsets[slot];
}

// keeps q with the offset of its class and the isometry, when the cache holds fewer than max forms. The
// table is const for its keys; the caches it points to are not, so cache is the address of one of them.
static void isom_cache_add(void* const* cache, slong max, const square_matrix_t q, int offset, const isometry_t isom)
{
  isom_cache_struct* C = (isom_cache_struct*)(*cache);
  Z64 v[ISOM_CACHE_LEN];
  slong slot, i;
  int k;
  if (C == NULL) {
    C = (isom_cache_struct*)malloc(sizeof(isom_cache_struct));
    isom_cache_alloc(C, 1024);
    *(void**)cache = C;
  }
  if (2 * (C->n + 1) > C->cap) {
    // at most half full: twice as many slots, up to twice max
    isom_cache_struct D;
    if (C->cap >= 2 * max)
      return;
    isom_cache_alloc(&D, 2 * C->cap);
    for (i = 0; i < C->cap; i++)
      if (C->offsets[i] >= 0) {
	slot = isom_cache_slot(&D, C->forms + ISOM_CACHE_LEN * i);
	for (k = 0; k < ISOM_CACHE_LEN; k++)
	  D.forms[ISOM_CACHE_LEN * slot + k] = C->forms[ISOM_CACHE_LEN * i + k];
	D.offsets[slot] = C->offsets[i];
	D.isoms[slot] = C->isoms[i];
	D.n++;
      }
    isom_cache_free(C);
    *C = D;
  }
  isom_cache_form(v, q);
  slot = isom_cache_slot(C, v);
  if (C->offsets[slot] >= 0)
    return;
  for (k = 0; k < ISOM_CACHE_LEN; k++)
    C->forms[ISOM_CACHE_LEN * slot + k] = v[k];
  C->offsets[slot] = offset;
  C->isoms[slot] = isom[0];
  C->n++;
}

// ---- The lookup by canonical gram matrices ----
//
// Two lattices are isometric exactly when they have the same canonical gram matrix (canonical.c), and the
// bases giving it give an isometry between them, so a key is looked up without its theta series and the
// isometry tests. The isometry differs from the one is_isometric finds by an automorphism of the key of
// the table, which does not change the Hecke matrices (their spaces are invariant under the
// automorphisms). The index keeps, for each key of the table, its canonical gram matrix and the inverse
// of the isometry from the key to it. It is built at the first lookup, again when keys were added since,
// and is not used when the canonical gram matrix of a key cannot be found.

typedef struct {
  hash_t num;              // the number of keys it was built from
  bool usable;
  slong cap;
  Z64* forms;              // ISOM_CACHE_LEN entries for each key
  int* slots;              // the offset of a key, or -1 for an empty slot
  isometry_struct* isoms;  // the isometry from the canonical gram matrix to the key
} canon_index_struct;

static void canon_index_free(canon_index_struct* C)
{
  free(C->forms);
  free(C->slots);
  free(C->isoms);
}

static void canon_index_clear(void** index)
{
  if (*index != NULL) {
    canon_index_free((canon_index_struct*)(*index));
    free(*index);
    *index = NULL;
  }
}

// the slot of the canonical gram matrix v, or of the empty slot where it would go
static slong canon_index_slot(const canon_index_struct* C, const Z64* v)
{
  ulong h = UWORD(1469598103934665603);
  slong slot;
  int k;
  for (k = 0; k < ISOM_CACHE_LEN; k++)
    h = (h ^ (ulong)v[k]) * UWORD(1099511628211);
  for (slot = (slong)(h & (ulong)(C->cap - 1)); C->slots[slot] >= 0; slot = (slot + 1) & (C->cap - 1)) {
    for (k = 0; (k < ISOM_CACHE_LEN) && (C->forms[ISOM_CACHE_LEN * C->slots[slot] + k] == v[k]); k++);
    if (k == ISOM_CACHE_LEN)
      break;
  }
  return slot;
}

// the index of the keys of table, which is const for its keys; the index it points to is not
static const canon_index_struct* canon_index_get(const hash_table_t table)
{
  canon_index_struct* C = (canon_index_struct*)(table->canon_index);
  square_matrix_t canon, basis, red;
  isometry_t isom, t;
  slong num_auts, slot;
  hash_t offset;

  if ((C != NULL) && (C->num == table->num_stored))
    return C;
  canon_index_clear((void**)&(table->canon_index));
  C = (canon_index_struct*)malloc(sizeof(canon_index_struct));
  C->num = table->num_stored;
  C->usable = true;
  for (C->cap = 16; C->cap < 2 * (slong)(C->num); C->cap <<= 1);
  C->forms = (Z64*)malloc((C->num + 1) * ISOM_CACHE_LEN * sizeof(Z64));
  C->slots = (int*)malloc(C->cap * sizeof(int));
  C->isoms = (isometry_struct*)malloc((C->num + 1) * sizeof(isometry_struct));
  for (slot = 0; slot < C->cap; slot++)
    C->slots[slot] = -1;
  for (offset = 0; (offset < C->num) && C->usable; offset++) {
    // t takes the key to its reduction red, and the basis red to canon
    square_matrix_set(red, table->keys[offset]);
    isometry_init(t);
    greedy_checked(red, t);
    C->usable = square_matrix_canonical_form_basis(canon, basis, &num_auts, red);
    if (!C->usable)
      break;
    isom_cache_form(C->forms + ISOM_CACHE_LEN * offset, canon);
    slot = canon_index_slot(C, C->forms + ISOM_CACHE_LEN * offset);
    // two keys of the same class
    if (C->slots[slot] >= 0) {
      C->usable = false;
      break;
    }
    C->slots[slot] = offset;
    isometry_init_set_square_matrix(isom, basis, 1);
    isometry_muleq_left(isom, t);
    isometry_inv(&(C->isoms[offset]), isom);
    isometry_clear(isom);
    isometry_clear(t);
  }
  *(void**)&(table->canon_index) = C;

  return C;
}

/* The offset of the class of key in the table and an isometry from key to its key, or -1 when it is not
   in the table, by the canonical gram matrices; -2 when they cannot be used. key is reduced. */
static int canon_index_find(isometry_t isom, const hash_table_t table, const square_matrix_t key)
{
  const canon_index_struct* C;
  square_matrix_t canon, basis;
  Z64 v[ISOM_CACHE_LEN];
  isometry_t s;
  slong num_auts, slot;

  C = canon_index_get(table);
  if (!C->usable)
    return -2;
  if (!square_matrix_canonical_form_basis(canon, basis, &num_auts, key))
    return -2;
  isom_cache_form(v, canon);
  slot = canon_index_slot(C, v);
  if (C->slots[slot] < 0)
    return -1;
  if (isom != NULL) {
    // key -> canon -> the key of the table
    isometry_init_set_square_matrix(s, basis, 1);
    isometry_mul(isom, s, &(C->isoms[C->slots[slot]]));
  }

  return C->slots[slot];
}

/* Returns also an isometry between the lattices */

int hash_table_index_and_isom(const hash_table_t table, const square_matrix_t key, isometry_t isom,
			      double* theta_time, double* isom_time, slong* num_isom)
{
  int offset, i;
  hash_t index, value;
  clock_t cputime;
  isometry_t s;
  square_matrix_t key_copy;

  cputime = clock();
  // the key is reduced once, for its theta series (which does not depend on the basis) and for the
  // isometry tests; s takes key to key_copy
  square_matrix_set(key_copy, key);
  if (table->red_on_isom) {
    isometry_init(s);
    greedy_checked(key_copy, s);
#ifdef DEBUG_LEVEL_FULL
    assert(isometry_is_isom(s, key, key_copy));
#endif // DEBUG_LEVEL_FULL
  }
  offset = isom_cache_find(isom, table->isom_cache, key_copy);
  if (offset >= 0) {
    (*num_isom)++;
    if (table->red_on_isom) {
      isometry_muleq_left(isom, s);
      isometry_clear(s);
    }
    (*theta_time) += clock() - cputime;
    return offset;
  }
  // by the canonical gram matrices when they can be used; when they do not find the key, the search
  // below decides
  offset = canon_index_find(isom, table, key_copy);
  if (offset >= 0) {
    (*isom_time) += clock() - cputime;
    (*num_isom)++;
    isom_cache_add(&(table->isom_cache), ISOM_CACHE_MAX, key_copy, offset, isom);
    if (table->red_on_isom) {
      isometry_muleq_left(isom, s);
      isometry_clear(s);
    }
#ifdef DEBUG_LEVEL_FULL
    assert(isometry_is_isom(isom, key, table->keys[offset]));
#endif // DEBUG_LEVEL_FULL
    return offset;
  }
  value = hash_form(key_copy, table->theta_prec);
  (*theta_time) += clock() - cputime;
  index = value & table->mask;
  i = 0;
  while (i < table->counts[value & table->mask]) {
    offset = table->key_ptr[index];
    assert(offset != -1);
    if ((table->vals[offset] & table->mask) == (value & table->mask)) {
      i++;
      if (table->vals[offset] == value) {
	(*num_isom)++;
	cputime = clock();
	if (is_isometric(isom, key_copy, table->keys[offset])) {
#ifdef DEBUG_LEVEL_FULL
	  assert(isometry_is_isom(isom, key_copy, table->keys[offset]));
#endif // DEBUG_LEVEL_FULL
	  isom_cache_add(&(table->isom_cache), ISOM_CACHE_MAX, key_copy, offset, isom);
	  if (table->red_on_isom) {
	    isometry_muleq_left(isom, s);
#ifdef DEBUG_LEVEL_FULL
	    assert(isometry_is_isom(isom, key, table->keys[offset]));
#endif // DEBUg_LEVEL_FULL
	    isometry_clear(s);
	  }
	  (*isom_time) += clock() - cputime;
	  return offset;
	}
	(*isom_time) += clock() - cputime;
      }
    }

    index = (index + 1) & table->mask;
  }

  if (table->red_on_isom)
    isometry_clear(s);

  // the key is not in the table
  return -1;
}

int hash_table_index_and_isom_pair(const hash_table_t table, const square_matrix_t key, isometry_t isom,
				   double* theta_time, double* isom_time, slong* num_isom)
{
  square_matrix_t q;
  isometry_t s;
  int offset;

  if (!table->red_on_isom)
    return hash_table_index_and_isom(table, key, isom, theta_time, isom_time, num_isom);

  square_matrix_set(q, key);
  isometry_init(s);
  if (!pair_reduce(q, s))
    return hash_table_index_and_isom(table, key, isom, theta_time, isom_time, num_isom);

  offset = isom_cache_find(isom, table->pair_cache, q);
  if (offset >= 0)
    (*num_isom)++;
  else {
    // the class of q and an isometry from q to its key, found from the reduction of q by greedy
    offset = hash_table_index_and_isom(table, q, isom, theta_time, isom_time, num_isom);
    if (offset < 0)
      return offset;
    isom_cache_add(&(table->pair_cache), PAIR_CACHE_MAX, q, offset, isom);
  }
  // s takes key to q
  isometry_muleq_left(isom, s);
#ifdef DEBUG_LEVEL_FULL
  assert(isometry_is_isom(isom, key, table->keys[offset]));
#endif // DEBUG_LEVEL_FULL

  return offset;
}

/* Expand the size of the table in order to support more entries. */

void hash_table_expand(hash_table_t table)
{
  int i, stored;
  
  table->capacity <<= 1;
  table->mask = (table->capacity << 1)-1;
  // problem - this might invalidate existing references to the HashMap (e.g. mother)
  table->keys = (square_matrix_t*)realloc(table->keys, (table->capacity)*sizeof(square_matrix_t));
  table->vals = (hash_t*)realloc(table->vals, (table->capacity)*sizeof(hash_t));
  table->probs = (fmpq_t*)realloc(table->probs, (table->capacity)*sizeof(fmpq_t));

  // initializing the new ones
  for (i = (table->capacity)>>1; i < table->capacity; i++)
    fmpq_init(table->probs[i]);
  
  free(table->key_ptr);
  table->key_ptr = (hash_t*)malloc((table->capacity << 1)*sizeof(hash_t));
  free(table->counts);
  table->counts = (W32*)malloc((table->capacity << 1)*sizeof(W32));

  for (i = 0; i < 2*table->capacity; i++)
    table->key_ptr[i] = -1;

  for (i = 0; i < 2*table->capacity; i++)
    table->counts[i] = 0;

  stored = table->num_stored;
  table->num_stored = 0;

  for (i=0; i<stored; i++)
    _add(table, table->keys[i], table->vals[i], 0);

  return;
}

/* clear the memory allocated for the table */

void hash_table_clear(hash_table_t table)
{
  hash_t i;
  
  free(table->key_ptr);
  free(table->vals);
  free(table->keys);
  for (i = 0; i < table->capacity; i++)
    fmpq_clear(table->probs[i]);
  free(table->probs);
  free(table->counts);
  isom_cache_clear(&(table->isom_cache));
  isom_cache_clear(&(table->pair_cache));
  canon_index_clear(&(table->canon_index));

  return;
}

/*************************************************************************************
 * Here we list several different hash functions that can be used for the hash_table
 *
 *************************************************************************************/

hash_t RSHash(const int* vec, unsigned int n)
{
  hash_t b = 378551;
  hash_t a = 63689;
  hash_t hash = 0;
  unsigned int i = 0;
  for (i = 0; i < n; i++) {
    hash = hash * a + vec[i];
    a *= b;
  }
  return hash;
}

hash_t hash_vec(const int* vec, unsigned int n)
{
  return RSHash(vec, n);
}

/* hash_t hash_vec(int* vec, int n) */
/* { */
/*   hash_t fnv = FNV_OFFSET; */
/*   for (int i = 0; i < n; i++) */
/*     // too slow */
/*     // fnv = (fnv ^ vec[i]) * FNV_PRIME; */
/*     // This one follows a hashing scheme by D J Bernstein */
/*     fnv = ((fnv << 5) + fnv) + vec[i]; */
/*   return fnv; */
/* } */
