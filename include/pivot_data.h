#ifndef __PIVOT_DATA_H__
#define __PIVOT_DATA_H__

#include "flint/flint.h"

#include "fq_nmod_mpoly_mat.h"
#include "typedefs.h"

typedef struct
{
  slong** pivots;
  slong* pivot_lens;
  slong total_len;
  slong pivot_ptr;

  slong* free_vars;
  fq_nmod_t* params;

  slong num_free_vars;
  slong num_params;
  
  fq_nmod_mpoly_mat_t p_isotropic_param;

  fq_nmod_mpoly_ctx_t R; // polynomial ring for p_isotropic_param

  // The terms of the entries of p_isotropic_param in the free variables, for evaluating them:
  // entry e has the terms term_start[e] to term_start[e+1]-1, the term t has coefficient
  // term_coeff[t] and the exponent term_exp[t*num_free_vars+v] in the free variable v.
  slong* term_start;
  ulong* term_coeff;
  ulong* term_exp;

  bool is_params_init;
  
} pivot_data;

typedef pivot_data pivot_data_t[1];

void pivot_data_init(pivot_data_t pivots, slong dim, slong aniso_dim, slong k);
void pivot_data_clear(pivot_data_t pivots);
void pivot_data_params_clear(pivot_data_t pivots);

#endif // __PIVOT_DATA_H__
