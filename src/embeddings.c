/**********************************************************
 * Package : omf5 - orthogonal modular forms of rank 5
 * Filename : embeddings.c
 * Description: the real embeddings of the Hecke eigenvalues
 *              of a Galois orbit, and their exact
 *              characteristic polynomials (see embeddings.h).
 **********************************************************
 */

#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "embeddings.h"

#ifdef OMF5_HAS_EMBEDDINGS

#include <flint/acb.h>
#include <flint/fmpz_vec.h>
#include <flint/nmod.h>
#include <flint/acb_mat.h>
#include <flint/nmod_mat.h>
#include <flint/nmod_poly.h>
#include <flint/nmod_poly_factor.h>
#include <flint/ulong_extras.h>

void emb_init(emb_t E, const fmpq_mat_t A, const fmpz_poly_t f, const fmpq* c, slong nq)
{
  slong d = fmpq_mat_nrows(A), j;

  assert((fmpq_mat_ncols(A) == d) && (fmpz_poly_degree(f) == d) && fmpz_is_one(f->coeffs + d));
  E->d = d;
  E->nq = nq;
  fmpz_poly_init(E->f);
  fmpz_poly_set(E->f, f);
  fmpq_mat_init_set(E->A, A);
  fmpq_mat_init(E->c, 1, d);
  for (j = 0; j < d; j++)
    fmpq_set(fmpq_mat_entry(E->c, 0, j), c + j);
  fmpq_mat_init(E->S, (nq > 0) ? nq : 1, d);
  E->has_row = (bool*)calloc((nq > 0) ? nq : 1, sizeof(bool));
  E->separated = false;
  E->prec = 0;
  E->digits = 0;
  E->alpha = _arb_vec_init(d);
  E->lam = _arb_vec_init((nq > 0) ? nq * d : 1);
}

void emb_clear(emb_t E)
{
  fmpz_poly_clear(E->f);
  fmpq_mat_clear(E->A);
  fmpq_mat_clear(E->c);
  fmpq_mat_clear(E->S);
  free(E->has_row);
  _arb_vec_clear(E->alpha, E->d);
  _arb_vec_clear(E->lam, (E->nq > 0) ? E->nq * E->d : 1);
}

void emb_set_row(emb_t E, slong n, const fmpq* s)
{
  slong j;

  for (j = 0; j < E->d; j++)
    fmpq_set(fmpq_mat_entry(E->S, n, j), s + j);
  E->has_row[n] = true;
}

void emb_shift_row(emb_t E, slong n, const fmpz_t t, int sign)
{
  slong j;
  fmpq_t x;

  fmpq_init(x);
  for (j = 0; j < E->d; j++) {
    fmpq_mul_fmpz(x, fmpq_mat_entry(E->c, 0, j), t);
    fmpq_add(fmpq_mat_entry(E->S, n, j), fmpq_mat_entry(E->S, n, j), x);
    if (sign < 0)
      fmpq_neg(fmpq_mat_entry(E->S, n, j), fmpq_mat_entry(E->S, n, j));
  }
  fmpq_clear(x);
}

// whether the ball x has the accuracy of bits bits: a radius at most 2^-bits, or that relative to |x|
static bool emb_accurate(const arb_t x, slong bits)
{
  if (mag_cmp_2exp_si(arb_radref(x), -bits) <= 0)
    return true;
  return (arb_rel_accuracy_bits(x) >= bits);
}

void emb_compute(emb_t E, slong digits)
{
  slong d = E->d, bits, prec, max_prec, next_prec, worst, j, k, n, t;
  acb_mat_t Aa, Ra, R;
  acb_ptr Ea, Ev, cy;
  acb_t sy, z;
  slong* ord;
  bool ok;
  int stage;

  bits = (slong)ceil(digits * 3.3219280948873623) + 8;
  // 128 more bits than asked: the eigenvalues lose up to 21 bits to cancellation at the discriminant 503 with
  // the weight 1 (orbits of degree 94 and 269), and each attempt at that size costs about 50 s
  prec = bits + 128;
  max_prec = 16 * prec;
  E->separated = false;
  E->digits = digits;
  ord = (slong*)malloc(d * sizeof(slong));
  acb_init(sy);
  acb_init(z);
  for (; (prec <= max_prec) && !E->separated; prec = next_prec) {
    // doubled, unless only the accuracy of the eigenvalues fails: then by the bits which are missing
    next_prec = 2 * prec;
    worst = bits;
    acb_mat_init(Aa, d, d);
    acb_mat_init(Ra, d, d);
    acb_mat_init(R, d, d);
    Ea = _acb_vec_init(d);
    Ev = _acb_vec_init(d);
    cy = _acb_vec_init(d);
    for (j = 0; j < d; j++)
      for (k = 0; k < d; k++)
	acb_set_fmpq(acb_mat_entry(Aa, j, k), fmpq_mat_entry(E->A, j, k), prec);
    acb_mat_approx_eig_qr(Ea, NULL, Ra, Aa, NULL, 0, prec);
    ok = acb_mat_eig_simple_vdhoeven_mourrain(Ev, NULL, R, Aa, Ea, Ra, prec);
    stage = 0;
    if (ok) {
      stage = 1;
      // the embeddings of alpha, ascending, and separated as real numbers
      for (k = 0; k < d; k++)
	ord[k] = k;
      for (k = 1; k < d; k++)
	for (t = k; (t > 0) && (arf_cmp(arb_midref(acb_realref(Ev + ord[t])),
				       arb_midref(acb_realref(Ev + ord[t - 1]))) < 0); t--) {
	  slong u = ord[t];
	  ord[t] = ord[t - 1];
	  ord[t - 1] = u;
	}
      for (k = 0; ok && (k + 1 < d); k++)
	ok = arb_lt(acb_realref(Ev + ord[k]), acb_realref(Ev + ord[k + 1]));
    }
    if (ok) {
      stage = 2;
      for (k = 0; k < d; k++) {
	acb_zero(cy + k);
	for (j = 0; j < d; j++) {
	  acb_set_fmpq(z, fmpq_mat_entry(E->c, 0, j), prec);
	  acb_addmul(cy + k, z, acb_mat_entry(R, j, k), prec);
	}
	ok = ok && !acb_contains_zero(cy + k);
      }
    }
    if (ok)
      stage = 3;
    for (n = 0; ok && (n < E->nq); n++) {
      if (!E->has_row[n])
	continue;
      for (k = 0; ok && (k < d); k++) {
	acb_zero(sy);
	for (j = 0; j < d; j++) {
	  if (fmpq_is_zero(fmpq_mat_entry(E->S, n, j)))
	    continue;
	  acb_set_fmpq(z, fmpq_mat_entry(E->S, n, j), prec);
	  acb_addmul(sy, z, acb_mat_entry(R, j, ord[k]), prec);
	}
	acb_div(z, sy, cy + ord[k], prec);
	// lambda is real
	arb_set(E->lam + n * d + k, acb_realref(z));
	if (!emb_accurate(E->lam + n * d + k, bits)) {
	  slong acc = arb_rel_accuracy_bits(E->lam + n * d + k);
	  slong aacc = -mag_get_d_log2_approx(arb_radref(E->lam + n * d + k));
	  if (aacc > acc)
	    acc = aacc;
	  if (acc < worst)
	    worst = acc;
	}
      }
    }
    // all the eigenvalues are tried, to know how many bits are missing
    if (ok && (worst < bits)) {
      ok = false;
      if (prec + (bits - worst) + 32 < next_prec)
	next_prec = prec + (bits - worst) + 32;
    }
    if (ok) {
      for (k = 0; k < d; k++) {
	arb_set(E->alpha + k, acb_realref(Ev + ord[k]));
	ok = ok && emb_accurate(E->alpha + k, bits);
      }
    }
    if (ok) {
      E->separated = true;
      E->prec = prec;
    }
    else
      fprintf(stderr, "-embeddings: degree %ld: not certified at %ld bits (%s)\n", (long)d, (long)prec,
	      (stage == 0) ? "the eigenvectors" : (stage == 1) ? "the order of the embeddings" :
	      (stage == 2) ? "c y is not separated from 0" : "the accuracy of the eigenvalues");
    acb_mat_clear(Aa);
    acb_mat_clear(Ra);
    acb_mat_clear(R);
    _acb_vec_clear(Ea, d);
    _acb_vec_clear(Ev, d);
    _acb_vec_clear(cy, d);
  }
  acb_clear(sy);
  acb_clear(z);
  free(ord);
}

// x modulo ell, if ell does not divide its denominator
static bool emb_fmpq_mod(ulong* r, const fmpq_t x, ulong ell)
{
  ulong den = fmpz_fdiv_ui(fmpq_denref(x), ell);

  if (den == 0)
    return false;
  *r = n_mulmod2_preinv(fmpz_fdiv_ui(fmpq_numref(x), ell), n_invmod(den, ell), ell, n_preinvert_limb(ell));
  return true;
}

// mu[n] = mu modulo ell (mu[n] initialized modulo ell) for the operators n with want[n], and fl = f modulo
// ell; false if ell divides a denominator of A, c or a row, or Kc is singular modulo ell.
static bool emb_mu_mod(nmod_poly_struct* mu, nmod_poly_t fl, const emb_t E, const bool* want, ulong ell)
{
  slong d = E->d, j, k, n, m, cnt;
  nmod_mat_t Al, Kt, St, Xt, r, rA;
  bool ok = true;
  ulong x;

  fmpz_poly_get_nmod_poly(fl, E->f);
  for (cnt = 0, n = 0; n < E->nq; n++)
    if (want[n] && E->has_row[n])
      cnt++;
  if (cnt == 0)
    return true;
  nmod_mat_init(Al, d, d, ell);
  for (j = 0; ok && (j < d); j++)
    for (k = 0; ok && (k < d); k++) {
      ok = emb_fmpq_mod(&x, fmpq_mat_entry(E->A, j, k), ell);
      nmod_mat_entry(Al, j, k) = x;
    }
  // Kt: the columns c^T, (c A)^T, ..., from the rows c A^k, k < d, by doubling: with the rows for k < m
  // and P = A^m, those for m <= k < 2m are the first ones times P
  nmod_mat_init(Kt, d, d, ell);
  nmod_mat_init(r, d, d, ell);
  nmod_mat_init(rA, d, d, ell);
  for (j = 0; ok && (j < d); j++) {
    ok = emb_fmpq_mod(&x, fmpq_mat_entry(E->c, 0, j), ell);
    nmod_mat_entry(r, 0, j) = x;
  }
  if (ok) {
    nmod_mat_t P, top, prod, P2;
    slong have = 1;
    nmod_mat_init_set(P, Al);
    while (have < d) {
      slong add = (2 * have <= d) ? have : d - have;
      nmod_mat_init(top, add, d, ell);
      nmod_mat_init(prod, add, d, ell);
      for (k = 0; k < add; k++)
	for (j = 0; j < d; j++)
	  nmod_mat_entry(top, k, j) = nmod_mat_entry(r, k, j);
      nmod_mat_mul(prod, top, P);
      for (k = 0; k < add; k++)
	for (j = 0; j < d; j++)
	  nmod_mat_entry(r, have + k, j) = nmod_mat_entry(prod, k, j);
      nmod_mat_clear(top);
      nmod_mat_clear(prod);
      have += add;
      if (have < d) {
	nmod_mat_init(P2, d, d, ell);
	nmod_mat_mul(P2, P, P);
	nmod_mat_swap(P, P2);
	nmod_mat_clear(P2);
      }
    }
    nmod_mat_clear(P);
    nmod_mat_transpose(Kt, r);
  }
  nmod_mat_init(St, d, cnt, ell);
  nmod_mat_init(Xt, d, cnt, ell);
  for (m = 0, n = 0; ok && (n < E->nq); n++) {
    if (!(want[n] && E->has_row[n]))
      continue;
    for (j = 0; ok && (j < d); j++) {
      ok = emb_fmpq_mod(&x, fmpq_mat_entry(E->S, n, j), ell);
      nmod_mat_entry(St, j, m) = x;
    }
    m++;
  }
  ok = ok && nmod_mat_solve(Xt, Kt, St);
  for (m = 0, n = 0; ok && (n < E->nq); n++) {
    if (!(want[n] && E->has_row[n]))
      continue;
    nmod_poly_zero(mu + n);
    for (j = 0; j < d; j++)
      nmod_poly_set_coeff_ui(mu + n, j, nmod_mat_entry(Xt, j, m));
    m++;
  }
  nmod_mat_clear(Al);
  nmod_mat_clear(Kt);
  nmod_mat_clear(r);
  nmod_mat_clear(rA);
  nmod_mat_clear(St);
  nmod_mat_clear(Xt);
  return ok;
}

// cp = the characteristic polynomial of g(alpha) modulo ell, from the traces tr[j] = Tr(alpha^j), j < d
static void emb_charpoly_mod(nmod_poly_t cp, const nmod_poly_t g, const nmod_poly_t fl, const nmod_poly_t tr,
			     slong d)
{
  nmod_poly_t h, Q;
  slong j, k;
  ulong s;
  nmod_t mod = fl->mod;

  nmod_poly_t finv;

  nmod_poly_init_mod(h, mod);
  nmod_poly_init_mod(Q, mod);
  nmod_poly_init_mod(finv, mod);
  // the inverse of the reverse of fl, for the products modulo fl
  nmod_poly_reverse(finv, fl, d + 1);
  nmod_poly_inv_series(finv, finv, d + 1);
  nmod_poly_one(h);
  nmod_poly_set_coeff_ui(Q, 0, d % mod.n);
  for (k = 1; k <= d; k++) {
    nmod_poly_mulmod_preinv(h, h, g, fl, finv);
    s = 0;
    for (j = 0; j < nmod_poly_length(h); j++)
      s = nmod_add(s, nmod_mul(nmod_poly_get_coeff_ui(h, j), nmod_poly_get_coeff_ui(tr, j), mod), mod);
    nmod_poly_set_coeff_ui(Q, k, s);
  }
  nmod_poly_power_sums_to_poly(cp, Q);
  nmod_poly_clear(h);
  nmod_poly_clear(Q);
  nmod_poly_clear(finv);
}

// the first prime after ell
static ulong emb_next_prime(ulong ell)
{
  if (ell == 0)
    ell = UWORD(1) << (FLINT_BITS - 2);
  return n_nextprime(ell, 1);
}

// When separated, B = prod (1 + |lambda_j|) over the embeddings, from the balls, which bounds every
// coefficient of the characteristic polynomial. Otherwise B = sum_j |mu_j| R^j, a bound on |lambda| at every
// embedding, R the smaller of the largest sums of absolute values of a row and of a column of A, which bounds
// |alpha|; then the coefficients are at most (B + 1)^d.
static void emb_value_bound(fmpz_t B, const emb_t E, slong n, const fmpq_poly_struct* mu_exact)
{
  slong d = E->d, i, j;
  arf_t u, m;
  fmpq_t row, col, t, R, s, Rj;

  if (E->separated) {
    // |e_k(lambda)| <= e_k(|lambda|) <= prod (1 + |lambda_j|), for every coefficient e_k
    arf_init(u);
    arf_init(m);
    arf_one(m);
    for (j = 0; j < d; j++) {
      arb_get_abs_ubound_arf(u, E->lam + n * d + j, 64);
      arf_add_ui(u, u, 1, 64, ARF_RND_UP);
      arf_mul(m, m, u, 64, ARF_RND_UP);
    }
    arf_get_fmpz(B, m, ARF_RND_CEIL);
    arf_clear(u);
    arf_clear(m);
    return;
  }
  fmpq_init(row);
  fmpq_init(col);
  fmpq_init(t);
  fmpq_init(R);
  fmpq_init(s);
  fmpq_init(Rj);
  // |alpha| <= min(max row sum, max column sum) of |A|; s holds the max column sum here
  fmpq_zero(R);
  fmpq_zero(s);
  for (i = 0; i < d; i++) {
    fmpq_zero(row);
    fmpq_zero(col);
    for (j = 0; j < d; j++) {
      fmpq_abs(t, fmpq_mat_entry(E->A, i, j));
      fmpq_add(row, row, t);
      fmpq_abs(t, fmpq_mat_entry(E->A, j, i));
      fmpq_add(col, col, t);
    }
    if (fmpq_cmp(row, R) > 0)
      fmpq_set(R, row);
    if (fmpq_cmp(col, s) > 0)
      fmpq_set(s, col);
  }
  if (fmpq_cmp(s, R) < 0)
    fmpq_set(R, s);
  fmpq_zero(s);
  fmpq_one(Rj);
  for (j = 0; j < d; j++) {
    fmpq_poly_get_coeff_fmpq(t, mu_exact + n, j);
    fmpq_abs(t, t);
    fmpq_addmul(s, t, Rj);
    fmpq_mul(Rj, Rj, R);
  }
  fmpz_cdiv_q(B, fmpq_numref(s), fmpq_denref(s));
  fmpq_clear(row);
  fmpq_clear(col);
  fmpq_clear(t);
  fmpq_clear(R);
  fmpq_clear(s);
  fmpq_clear(Rj);
}

void emb_charpolys(fmpz_poly_struct* cp, emb_t E)
{
  slong d = E->d, n, left, j;
  fmpz_t B;
  fmpz *bound, *mod;
  bool *need;
  fmpq_poly_struct* mu_exact = NULL;
  nmod_poly_struct* mu;
  nmod_poly_t fl, tr, c;
  ulong ell;

  if (!E->separated) {
    mu_exact = (fmpq_poly_struct*)malloc(((E->nq > 0) ? E->nq : 1) * sizeof(fmpq_poly_struct));
    for (n = 0; n < E->nq; n++)
      fmpq_poly_init(mu_exact + n);
    emb_exact(mu_exact, E);
  }
  fmpz_init(B);
  bound = _fmpz_vec_init((E->nq > 0) ? E->nq : 1);
  mod = _fmpz_vec_init((E->nq > 0) ? E->nq : 1);
  need = (bool*)calloc((E->nq > 0) ? E->nq : 1, sizeof(bool));
  left = 0;
  for (n = 0; n < E->nq; n++) {
    fmpz_poly_zero(cp + n);
    if (!E->has_row[n])
      continue;
    emb_value_bound(B, E, n, mu_exact);
    if (E->separated)
      fmpz_set(bound + n, B);
    else {
      // the coefficient of x^(d-k) is at most binomial(d, k) B^k <= (B + 1)^d
      fmpz_add_ui(bound + n, B, 1);
      fmpz_pow_ui(bound + n, bound + n, d);
    }
    fmpz_mul_ui(bound + n, bound + n, 2);
    fmpz_one(mod + n);
    need[n] = true;
    left++;
  }
  mu = (nmod_poly_struct*)malloc(((E->nq > 0) ? E->nq : 1) * sizeof(nmod_poly_struct));
  ell = 0;
  while (left > 0) {
    ell = emb_next_prime(ell);
    for (n = 0; n < E->nq; n++)
      nmod_poly_init(mu + n, ell);
    nmod_poly_init(fl, ell);
    if (emb_mu_mod(mu, fl, E, need, ell)) {
      nmod_poly_init(tr, ell);
      nmod_poly_init(c, ell);
      nmod_poly_power_sums(tr, fl, d);
      for (n = 0; n < E->nq; n++) {
	if (!need[n])
	  continue;
	emb_charpoly_mod(c, mu + n, fl, tr, d);
	fmpz_poly_CRT_ui(cp + n, cp + n, mod + n, c, 1);
	fmpz_mul_ui(mod + n, mod + n, ell);
	if (fmpz_cmp(mod + n, bound + n) > 0) {
	  need[n] = false;
	  left--;
	}
      }
      nmod_poly_clear(tr);
      nmod_poly_clear(c);
    }
    nmod_poly_clear(fl);
    for (n = 0; n < E->nq; n++)
      nmod_poly_clear(mu + n);
  }
  free(mu);

  // the trace, against the sum of the balls
  if (E->separated)
    for (n = 0; n < E->nq; n++) {
      arb_t sum;
      fmpz_t tr0;
      if (!E->has_row[n])
	continue;
      arb_init(sum);
      fmpz_init(tr0);
      for (j = 0; j < d; j++)
	arb_add(sum, sum, E->lam + n * d + j, E->prec);
      fmpz_poly_get_coeff_fmpz(tr0, cp + n, d - 1);
      fmpz_neg(tr0, tr0);
      if (!arb_contains_fmpz(sum, tr0)) {
	fprintf(stderr, "Error: -embeddings: the trace ");
	fmpz_fprint(stderr, tr0);
	fprintf(stderr, " of the characteristic polynomial of an eigenvalue is not in the sum of its embeddings, ");
	arb_fprintn(stderr, sum, 20, 0);
	fprintf(stderr, "\n");
	exit(EXIT_FAILURE);
      }
      arb_clear(sum);
      fmpz_clear(tr0);
    }

  if (mu_exact != NULL) {
    for (n = 0; n < E->nq; n++)
      fmpq_poly_clear(mu_exact + n);
    free(mu_exact);
  }
  free(need);
  _fmpz_vec_clear(bound, (E->nq > 0) ? E->nq : 1);
  _fmpz_vec_clear(mod, (E->nq > 0) ? E->nq : 1);
  fmpz_clear(B);
}

void emb_exact(fmpq_poly_struct* mu, const emb_t E)
{
  slong d = E->d, j, k, n, m, cnt;
  fmpq_mat_t Kt, St, Xt, r, rA;

  for (cnt = 0, n = 0; n < E->nq; n++) {
    fmpq_poly_zero(mu + n);
    if (E->has_row[n])
      cnt++;
  }
  if (cnt == 0)
    return;
  fmpq_mat_init(Kt, d, d);
  fmpq_mat_init(r, 1, d);
  fmpq_mat_init(rA, 1, d);
  fmpq_mat_set(r, E->c);
  for (k = 0; k < d; k++) {
    for (j = 0; j < d; j++)
      fmpq_set(fmpq_mat_entry(Kt, j, k), fmpq_mat_entry(r, 0, j));
    if (k + 1 < d) {
      fmpq_mat_mul(rA, r, E->A);
      fmpq_mat_swap(r, rA);
    }
  }
  fmpq_mat_init(St, d, cnt);
  fmpq_mat_init(Xt, d, cnt);
  for (m = 0, n = 0; n < E->nq; n++) {
    if (!E->has_row[n])
      continue;
    for (j = 0; j < d; j++)
      fmpq_set(fmpq_mat_entry(St, j, m), fmpq_mat_entry(E->S, n, j));
    m++;
  }
  if (!fmpq_mat_solve_dixon(Xt, Kt, St)) {
    fprintf(stderr, "Error: -embeddings: the Krylov matrix of a form is singular\n");
    exit(EXIT_FAILURE);
  }
  for (m = 0, n = 0; n < E->nq; n++) {
    if (!E->has_row[n])
      continue;
    for (j = 0; j < d; j++)
      fmpq_poly_set_coeff_fmpq(mu + n, j, fmpq_mat_entry(Xt, j, m));
    m++;
  }
  fmpq_mat_clear(Kt);
  fmpq_mat_clear(r);
  fmpq_mat_clear(rA);
  fmpq_mat_clear(St);
  fmpq_mat_clear(Xt);
}

// whether v, an algebraic integer of K given by its balls at the d embeddings, is 0: 1 if it is, 0 if it is
// not, -1 if the balls decide neither (a nonzero v has |N(v)| >= 1)
static int emb_is_zero(arb_srcptr v, slong d, slong prec)
{
  slong k;
  arb_t prod;
  arf_t u;
  int res;

  for (k = 0; k < d; k++)
    if (!arb_contains_zero(v + k))
      return 0;
  arb_init(prod);
  arf_init(u);
  arb_one(prod);
  for (k = 0; k < d; k++) {
    arb_t x;
    arb_init(x);
    arb_get_abs_ubound_arf(u, v + k, prec);
    arb_set_arf(x, u);
    arb_mul(prod, prod, x, prec);
    arb_clear(x);
  }
  res = -1;
  {
    arb_t one;
    arb_init(one);
    arb_one(one);
    if (arb_lt(prod, one))
      res = 1;
    arb_clear(one);
  }
  arb_clear(prod);
  arf_clear(u);
  return res;
}

// emb_lpoly_type at the current balls: U if they do not decide the Saito-Kurokawa test
static aut_type emb_lpoly_type_at(emb_t E, slong n1, slong n2, slong p, int a, int b, bool* proven)
{
  slong d = E->d, k, prec = E->prec, tries, f_i;
  arb_ptr disc, v;
  arb_t t, x, pa;
  fmpz_t X;
  int z;
  aut_type res = G;
  bool *want, refuted;
  ulong ell;

  assert(a >= 0 && E->separated && E->has_row[n1] && E->has_row[n2]);
  disc = _arb_vec_init(d);
  v = _arb_vec_init(d);
  arb_init(t);
  arb_init(x);
  arb_init(pa);
  fmpz_init(X);

  // disc = Tp^2 - 4 p (Tp2 + p^(2a) (1 - p^2))
  fmpz_set_si(X, p);
  fmpz_pow_ui(X, X, 2 * a);
  fmpz_mul_si(X, X, 1 - p * p);
  for (k = 0; k < d; k++) {
    arb_add_fmpz(t, E->lam + n2 * d + k, X, prec);
    arb_mul_si(t, t, 4 * p, prec);
    arb_mul(disc + k, E->lam + n1 * d + k, E->lam + n1 * d + k, prec);
    arb_sub(disc + k, disc + k, t, prec);
  }

  // Saito-Kurokawa: disc = (Tp - x)^2, x = 2 p^(a+1) (p + 1)
  if (b == 0) {
    fmpz_set_si(X, p);
    fmpz_pow_ui(X, X, a + 1);
    fmpz_mul_si(X, X, 2 * (p + 1));
    for (k = 0; k < d; k++) {
      arb_sub_fmpz(t, E->lam + n1 * d + k, X, prec);
      arb_mul(t, t, t, prec);
      arb_sub(v + k, t, disc + k, prec);
    }
    z = emb_is_zero(v, d, prec);
    if (z < 0)
      res = U;
    if (z == 1)
      res = P;
    // Siegel-Eisenstein, the constant functions of the weight 0: Tp = p^3 + p^2 + p + 1, as in lpoly_type
    if ((res == P) && (a == 0)) {
      for (k = 0; k < d; k++)
	arb_sub_si(v + k, E->lam + n1 * d + k, p * p * p + p * p + p + 1, prec);
      z = emb_is_zero(v, d, prec);
      if (z < 0)
	res = U;
      if (z == 1)
	res = F;
    }
  }

  if (res == U) {
    _arb_vec_clear(disc, d);
    _arb_vec_clear(v, d);
    arb_clear(t);
    arb_clear(x);
    arb_clear(pa);
    fmpz_clear(X);
    return U;
  }

  // Yoshida: disc is a square in K. It is not if it is negative at some embedding, or if it is not a square
  // modulo a prime ideal: modulo ell, for f squarefree modulo ell, at an irreducible factor g of f, the norm
  // of disc to F_ell, Res(g, disc), is not a square.
  if ((res != P) && (res != F)) {
    refuted = false;
    for (k = 0; (k < d) && !refuted; k++)
      refuted = arb_is_negative(disc + k);
    z = refuted ? 0 : emb_is_zero(disc, d, prec);
    if (z == 1)
      res = Y;
    else if (!refuted) {
      want = (bool*)calloc(E->nq, sizeof(bool));
      want[n1] = want[n2] = true;
      ell = 0;
      for (tries = 0; (tries < EMB_SQUARE_PRIMES) && !refuted; ) {
	nmod_poly_struct* mu;
	nmod_poly_t fl, df, gc, dl, r;
	nmod_poly_factor_t fac;
	slong n;
	ell = emb_next_prime(ell);
	mu = (nmod_poly_struct*)malloc(E->nq * sizeof(nmod_poly_struct));
	for (n = 0; n < E->nq; n++)
	  nmod_poly_init(mu + n, ell);
	nmod_poly_init(fl, ell);
	nmod_poly_init(df, ell);
	nmod_poly_init(gc, ell);
	nmod_poly_init(dl, ell);
	nmod_poly_init(r, ell);
	if (emb_mu_mod(mu, fl, E, want, ell)) {
	  nmod_poly_derivative(df, fl);
	  nmod_poly_gcd(gc, fl, df);
	  if (nmod_poly_degree(gc) == 0) {
	    ulong c0, pl = n_mod2_preinv(p, ell, n_preinvert_limb(ell));
	    tries++;
	    // dl = mu1^2 - 4 p (mu2 + p^(2a) (1 - p^2)) modulo fl
	    nmod_poly_mulmod(dl, mu + n1, mu + n1, fl);
	    nmod_poly_set(r, mu + n2);
	    {
	      fmpz_t C;
	      fmpz_init(C);
	      fmpz_set_si(C, p);
	      fmpz_pow_ui(C, C, 2 * a);
	      fmpz_mul_si(C, C, 1 - p * p);
	      c0 = fmpz_fdiv_ui(C, ell);
	      fmpz_clear(C);
	    }
	    nmod_poly_set_coeff_ui(r, 0, nmod_add(nmod_poly_get_coeff_ui(r, 0), c0, fl->mod));
	    nmod_poly_scalar_mul_nmod(r, r, nmod_mul(4 % ell, pl, fl->mod));
	    nmod_poly_sub(dl, dl, r);
	    nmod_poly_factor_init(fac);
	    nmod_poly_factor(fac, fl);
	    for (f_i = 0; (f_i < fac->num) && !refuted; f_i++) {
	      ulong N;
	      nmod_poly_rem(r, dl, fac->p + f_i);
	      N = nmod_poly_resultant(fac->p + f_i, r);
	      refuted = (N != 0) && (n_jacobi((slong)N, ell) == -1);
	    }
	    nmod_poly_factor_clear(fac);
	  }
	}
	nmod_poly_clear(fl);
	nmod_poly_clear(df);
	nmod_poly_clear(gc);
	nmod_poly_clear(dl);
	nmod_poly_clear(r);
	for (n = 0; n < E->nq; n++)
	  nmod_poly_clear(mu + n);
	free(mu);
      }
      free(want);
      if (!refuted) {
	res = Y;
	*proven = false;
	fprintf(stderr, "Warning: -embeddings: the discriminant at p = %ld of a form of degree %ld is a square modulo %d primes, so the form is typed Y; this is not proven\n",
		(long)p, (long)d, EMB_SQUARE_PRIMES);
      }
    }
  }

  _arb_vec_clear(disc, d);
  _arb_vec_clear(v, d);
  arb_clear(t);
  arb_clear(x);
  arb_clear(pa);
  fmpz_clear(X);
  return res;
}

// The balls decide the Saito-Kurokawa test at a high enough precision: v = (Tp - x)^2 - disc is an
// algebraic integer, nonzero at every embedding if it is not 0, and of balls whose radii go to 0 if it is.
aut_type emb_lpoly_type(emb_t E, slong n1, slong n2, slong p, int a, int b, slong digits, bool* proven)
{
  aut_type res;
  int tries;

  // the balls may have more digits already, from the type at an earlier prime
  if (digits < E->digits)
    digits = E->digits;
  for (tries = 0; ; tries++) {
    res = emb_lpoly_type_at(E, n1, n2, p, a, b, proven);
    if (res != U)
      return res;
    if (tries == EMB_TYPE_DOUBLINGS)
      break;
    digits *= 2;
    fprintf(stderr, "-embeddings: the balls do not decide the type of a form of degree %ld at p = %ld; computing them to %ld digits\n",
	    (long)E->d, (long)p, (long)digits);
    emb_compute(E, digits);
    if (!E->separated)
      break;
  }
  fprintf(stderr, "Error: -embeddings: the balls do not decide the type of a form at p = %ld\n", (long)p);
  exit(EXIT_FAILURE);
}

#endif // OMF5_HAS_EMBEDDINGS
