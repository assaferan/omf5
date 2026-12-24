/*******************************************************
 *
 * Package : omf5 - orthogonal modular forms of rank 5
 * Filename : omf5.c
 *
 * Description: main executable
 *
 *******************************************************
 */

// System dependencies

#include <assert.h>
#include <errno.h>
#include <limits.h>
#include <math.h>
#include <stdlib.h>
#include <sys/stat.h>

// Required packages dependencies

#include <carat/typedef.h>
#include <flint/ulong_extras.h>

// Self dependencies

#include "arith.h"
#include "io.h"
#include "tests.h"
#include "hecke.h"
#include "nbr_data.h"
#include "tq_table.h"
#include "transport.h"
#include "weight.h"
#include "embeddings.h"

#define MAX_STR_LEN 256 // used to prevent buffer overflow from input

// functions to handle parameter inputs

/*************************************************************
 *
 * Function: handle_flag_int
 *
 * Description: Checks whether the input string specifies a
 *              parameter which is of type int, and retrieve
 *              its value.
 *
 * Arguments:
 *     + flag_name (const char*) - name of parameter
 *     + param_str (const char*) - the input string
 *     + flag_val (int*)         - retrieved value
 *
 * Returns:
 *     + bool - true if param_str is of the form
 *              "-{flag_name}={flag_val}", in which case
 *              *flag_val will contain the value.
 *              If the value is not an integer, reports
 *              it and returns false.
 *
 ************************************************************
 */
bool handle_flag_int(const char* flag_name, const char* param_str, int* flag_val);

/*************************************************************
 *
 * Function: handle_flag_int_seq
 *
 * Description: Checks whether the input string specifies a
 *              parameter which is a comma-separated sequence
 *              of integers, and retrieve their values.
 *
 * Arguments:
 *     + flag_name (const char*) - name of parameter
 *     + param_str (const char*) - the input string
 *     + flag_val (int**)        - retrieved values
 *     + num_vals (int*)         - number of values
 *
 * Returns:
 *     + bool - true if param_str is of the form
 *              "-{flag_name}={val0},{val1},...,{valn}",
 *              in which case *flag_val will contain the
 *              values, and *num_vals the number of values.
 *              If one of the values is not an integer,
 *              reports it and returns false.
 *
 ************************************************************
 */
bool handle_flag_int_seq(const char* flag_name, const char* param_str, int** flag_val, int* num_vals);

/*************************************************************
 *
 * Function: print_param_desc
 *
 * Description: Prints usage description of the program.
 *
 * Arguments:
 *     + argv (char* []) - arguments from command line.
 * 
 * Returns:
 *     + int - always returns -1, to specify wrong input.
 *
 ************************************************************
 */

int print_param_desc(char* argv[]);

/*************************************************************
 *
 * Function: main
 *
 * Description: Runs the programf from command line.
 *
 * Arguments:
 *     + argc (int)      - number of arguments
 *     + argv (char* []) - arguments from command line.
 * 
 * Returns:
 *     + int - -1 for wrong arguments,
 *              0 (SUCCESS) for success
 *              a nonzero number represents a failure code,
 *              which depends on the input.
 *              Generally, the location of the bits which
 *              are lit (set to 1) are the ordinals of the
 *              failed operations. Only the low 8 bits are
 *              the exit status, and 1 is returned for a
 *              failure which does not show in them.
 *
 ************************************************************
 */

int main(int argc, char* argv[])
{
  int prec, p, c, disc;
  Z64 Q_coeffs[15];
  STATUS test_res;
  char* input_type;
  char* genus_fname;
  char* write_isom_fname;
  int max_args;
  bool do_tests, is_valid, is_prec, is_format, is_p, is_c, is_genus, is_disc, is_idxs;
  bool has_quad, has_format, has_prec, has_p, has_hecke, has_c;
  bool has_genus, has_disc, has_large, has_row, has_isom, has_nonlifts, has_idxs, has_square;
  bool has_transport;
  bool has_embeddings;
  int emb_digits, emb_bound;
  int* combo_vals;
  int num_combo_vals;
  tq_table_t transport_table;
  int transport_q;
  bool has_noreduce, has_weight, is_weight;
  int weight, weight_b;
  int* weight_vals;
  int num_weight_vals;
  int i, j;
  genus_t genus;
  int* idxs;
  int num_idxs;

  idxs = NULL;
  input_type = NULL;
  genus_fname = NULL;
  write_isom_fname = NULL;
  max_args = 10;
  num_idxs = 0;
  
  if ((argc > max_args) || (argc == 1)) {
    // print correct usage
    return print_param_desc(argv);
  }

  do_tests = false;
  has_quad = has_format = has_prec  = has_p = has_hecke = has_c = false;
  has_row = has_genus = has_disc = has_large = has_isom = has_nonlifts = has_idxs = false;
  has_square = has_noreduce = has_weight = false;
  has_transport = false;
  has_embeddings = false;
  emb_digits = 30;
  emb_bound = 20;
  combo_vals = NULL;
  num_combo_vals = 0;
  weight = weight_b = 0;
  weight_vals = NULL;
  num_weight_vals = 0;
  
  for (i = 1; i < argc; i++) {
    is_valid = false;
    
    // checkng to see if the flag is -tests
    if (strcmp(argv[i], "-tests") == 0) {
      do_tests = true;
      is_valid = true;
    }

    if (strcmp(argv[i], "-hecke") == 0) {
      has_hecke = true;
      is_valid = true;
    }

    if (strcmp(argv[i], "-isom") == 0) {
      has_isom = true;
      is_valid = true;
    }

    // -write-isom=FILE: write the genera of the genus file with their isometries, in the format of -isom
    if (strncmp(argv[i], "-write-isom=", 12) == 0) {
      write_isom_fname = argv[i] + 12;
      if (*write_isom_fname == '\0') {
	fprintf(stderr, "Error: -write-isom needs the name of the file to write\n");
	return EXIT_FAILURE;
      }
      continue;
    }

    if (strcmp(argv[i], "-nonlifts") == 0) {
      has_nonlifts = true;
      is_valid = true;
    }
    
    if (strcmp(argv[i], "-large") == 0) {
      has_large = true;
      is_valid = true;
    }

    if (strcmp(argv[i], "-row") == 0) {
      has_row = true;
      is_valid = true;
    }

    if ((strncmp(argv[i], "-transport", 10) == 0) && ((argv[i][10] == '\0') || (argv[i][10] == '='))) {
      has_transport = true;
      if (argv[i][10] == '=') {
	char* end;
	long mb = strtol(argv[i] + 11, &end, 10);
	if ((*end != '\0') || (mb <= 0)) {
	  fprintf(stderr, "Error: the memory bound in %s is not a positive number of MB\n", argv[i]);
	  return EXIT_FAILURE;
	}
	hecke_transport_set_memory(mb);
      }
      continue;
    }
    // -embeddings[=digits[,bound]]
    if ((strncmp(argv[i], "-embeddings", 11) == 0) && ((argv[i][11] == '\0') || (argv[i][11] == '='))) {
      has_embeddings = true;
      if (argv[i][11] == '=') {
	int* vals = NULL;
	int num_vals = 0;
	char* flag = (char*)malloc(strlen(argv[i]) + 1);
	strcpy(flag, argv[i]);
	if (!handle_flag_int_seq("embeddings", flag, &vals, &num_vals) || (num_vals > 2) || (vals[0] <= 0) ||
	    ((num_vals == 2) && (vals[1] < 0))) {
	  fprintf(stderr, "Error: %s is not -embeddings=digits or -embeddings=digits,bound with digits > 0 and bound >= 0\n", argv[i]);
	  free(flag);
	  free(vals);
	  return EXIT_FAILURE;
	}
	emb_digits = vals[0];
	if (num_vals == 2)
	  emb_bound = vals[1];
	free(flag);
	free(vals);
      }
      continue;
    }

    // -combo=q1,...,qk, with -embeddings
    if (strncmp(argv[i], "-combo=", 7) == 0) {
      free(combo_vals);
      combo_vals = NULL;
      if (!handle_flag_int_seq("combo", argv[i], &combo_vals, &num_combo_vals) || (num_combo_vals > WEIGHT_COMBO_MAX)) {
	fprintf(stderr, "Error: %s is not -combo=q1,...,qk with at most %d primes\n", argv[i], WEIGHT_COMBO_MAX);
	free(combo_vals);
	return EXIT_FAILURE;
      }
      for (j = 0; j < num_combo_vals; j++)
	if ((combo_vals[j] < 2) || !n_is_prime(combo_vals[j])) {
	  fprintf(stderr, "Error: %d in %s is not a prime\n", combo_vals[j], argv[i]);
	  free(combo_vals);
	  return EXIT_FAILURE;
	}
      continue;
    }

    if (strcmp(argv[i], "-square") == 0) {
      has_square = true;
      is_valid = true;
    }

    if (strcmp(argv[i], "-noreduce") == 0) {
      has_noreduce = true;
      is_valid = true;
    }

    // checking whether this is a matrix input
    if (strncmp(argv[i], "-quad=", 6) == 0) {
      is_valid = parse_matrix(Q_coeffs, argv[i]+6);
      has_quad = is_valid;
      if (!is_valid)
	fprintf(stderr, "Error: -quad=%s is not a comma-separated list of 15 integers\n",
		argv[i]+6);
    }

    // checking for format of the matrix input
    if (strncmp(argv[i], "-format=", 8) == 0) {
      input_type = argv[i]+8;
      is_format = strncmp(input_type,"GG",2) || strncmp(input_type, "A", 1);
      if (is_format)
	has_format = true;
      is_valid = (is_valid) || (is_format);
    }

    // checking for a file with the genus representatives
    if (strncmp(argv[i], "-genus=", 7) == 0) {
      genus_fname = argv[i]+7;
      is_genus = true;
      has_genus = true;
      is_valid = (is_valid) || (is_genus);
    }

    is_prec = handle_flag_int("prec", argv[i], &prec);
    if ((is_prec) && (prec < 0)) {
      fprintf(stderr, "Error: the precision in %s is negative\n", argv[i]);
      is_prec = false;
    }
    is_valid = (is_valid) || (is_prec);
    if (is_prec)
      has_prec = true;

    is_p = handle_flag_int("p", argv[i], &p);
    if ((is_p) && ((p < 2) || (!n_is_prime(p)))) {
      fprintf(stderr, "Error: %s is not a prime\n", argv[i]);
      is_p = false;
    }
    is_valid = (is_valid) || (is_p);
    if (is_p)
      has_p = true;

    // -weight=a for the weight (a, 0), or -weight=a,b for (a, b), a >= b >= 0
    is_weight = handle_flag_int_seq("weight", argv[i], &weight_vals, &num_weight_vals);
    if (is_weight) {
      weight = weight_vals[0];
      weight_b = (num_weight_vals > 1) ? weight_vals[1] : 0;
      if ((num_weight_vals > 2) || (weight_b < 0) || (weight < weight_b)) {
	fprintf(stderr, "Error: the weight in %s is not a or a,b with a >= b >= 0\n", argv[i]);
	is_weight = false;
      }
      free(weight_vals);
      weight_vals = NULL;
    }
    is_valid = (is_valid) || (is_weight);
    if (is_weight)
      has_weight = true;

    is_c = handle_flag_int("cond", argv[i], &c);
    is_valid = (is_valid) || (is_c);
    if (is_c)
      has_c = true;

    is_disc = handle_flag_int("disc", argv[i], &disc);
    // the discriminant is the index of the genus in the genus file
    if ((is_disc) && (disc < 0)) {
      fprintf(stderr, "Error: the discriminant in %s is negative\n", argv[i]);
      is_disc = false;
    }
    is_valid = (is_valid) || (is_disc);
    if (is_disc)
      has_disc = true;

    is_idxs = handle_flag_int_seq("idxs", argv[i], &idxs, &num_idxs);
    is_valid = (is_valid) || (is_idxs);
    if (is_idxs) {
      has_idxs = true;
      fprintf(stderr, "Read %d indices. These are their values:", num_idxs);
      for (j = 0; j < num_idxs; j++)
	fprintf(stderr, "%d,", idxs[j]);
      fprintf(stderr, "\b\n");
    }

    if (!is_valid)
      return print_param_desc(argv);
  }

  // -write-isom: the genus file with the isometries omf5 finds, so that the runs with it and -isom give the
  // same output as without -isom, without searching each genus again for its isometries. All the genera are
  // written, to a temporary file which replaces FILE only at the end, so that a failure leaves no partial FILE.
  if (write_isom_fname != NULL) {
    FILE* f;
    char* tmp_fname;
    struct stat st_in, st_out;
    size_t d, num_genera, size;
    square_matrix_t* reps;
    if ((!has_genus) || has_isom || has_quad || has_disc) {
      fprintf(stderr, "Error: -write-isom is for a genus file given by -genus=g, without -isom and -disc: it writes all its genera\n");
      return print_param_desc(argv);
    }
    if ((strcmp(write_isom_fname, genus_fname) == 0) ||
	((stat(write_isom_fname, &st_out) == 0) && (stat(genus_fname, &st_in) == 0) &&
	 (st_out.st_dev == st_in.st_dev) && (st_out.st_ino == st_in.st_ino))) {
      fprintf(stderr, "Error: -write-isom would write over the genus file %s which it reads\n", genus_fname);
      return EXIT_FAILURE;
    }
    num_genera = count_genera(genus_fname);
    tmp_fname = (char*)malloc(strlen(write_isom_fname) + 5);
    sprintf(tmp_fname, "%s.tmp", write_isom_fname);
    f = fopen(tmp_fname, "w");
    if (f == NULL) {
      fprintf(stderr, "Error: could not open %s for writing\n", tmp_fname);
      free(tmp_fname);
      return EXIT_FAILURE;
    }
    fprintf(f, "[");
    for (d = 0; d < num_genera; d++) {
      if (d > 0)
	fprintf(f, ",\n");
      size = read_genus(&reps, genus_fname, d);
      free(reps);
      if (size > 0) {
	genus_init_file(genus, genus_fname, d, false, !has_noreduce);
	genus_fprint_isom(f, genus);
	genus_clear(genus);
      }
      else
	fprintf(f, "[]");
    }
    fprintf(f, "]\n");
    if ((fclose(f) != 0) || (rename(tmp_fname, write_isom_fname) != 0)) {
      fprintf(stderr, "Error: could not write %s\n", write_isom_fname);
      free(tmp_fname);
      return EXIT_FAILURE;
    }
    free(tmp_fname);
    return EXIT_SUCCESS;
  }

  // T_{p^2} is found at a given prime, and its matrix as a whole
  if (has_square && (!has_p || has_prec || has_row)) {
    fprintf(stderr, "Error: -square is for the prime of -p=p, without -prec and without -row\n");
    return print_param_desc(argv);
  }

  // the p^2-neighbors of T_{p^2} are computed for p up to NBR_DATA_MAX_PRIME (see nbr_data_init)
  if (has_square && (p > NBR_DATA_MAX_PRIME)) {
    fprintf(stderr, "Error: -square is supported for primes p <= %d (p^2 < 2^31), not for p = %d\n",
	    NBR_DATA_MAX_PRIME, p);
    return print_param_desc(argv);
  }

  test_res = SUCCESS;
  
  if (do_tests) {
    test_res <<= 1;
    test_res |= test_greedy_overflow();
    test_res <<= 1;
    test_res |= test_reduce();
    test_res <<= 1;
    test_res |= test_canonical();
    test_res <<= 1;
    test_res |= test_parse_matrix();
    test_res <<= 1;
    test_res |= test_is_square();
    test_res <<= 1;
    test_res |= test_mass();
    test_res <<= 1;
    test_res |= test_isometry_mul();
    test_res <<= 1;
    test_res |= test_radical_mod_4();
    test_res <<= 1;
    test_res |= test_hecke_bad_primes();
    test_res <<= 1;
    test_res |= test_hecke_square_bad_primes();
    test_res <<= 1;
    test_res |= test_old_space_scalars();
    test_res <<= 1;
    test_res |= test_61();
    test_res <<= 1;
    test_res |= test_69();
    test_res <<= 1;
    test_res |= test_weight();
    test_res <<= 1;
    test_res |= test_tq_table();
    test_res <<= 1;
    test_res |= test_embeddings();
  }

  // a weight (a, b) with b > 0 whose representation is too large is rejected before the genus is computed
  if (has_weight && (weight_b > 0) && (weight_rep_matrix_size(weight, weight_b) > WEIGHT_MAX_MATRIX_SIZE)) {
    fprintf(stderr, "Error: the weight (%d, %d) is too large: its representation would need matrices with %.3g entries, more than %.3g\n",
	    weight, weight_b, weight_rep_matrix_size(weight, weight_b), WEIGHT_MAX_MATRIX_SIZE);
    if (has_idxs)
      free(idxs);
    return EXIT_FAILURE;
  }

  if (has_quad && has_format)
    compute_genus(genus, Q_coeffs, input_type, !has_noreduce);
  else if (has_genus && has_disc)
    genus_init_file(genus, genus_fname, disc, has_isom, !has_noreduce);

  has_genus = (has_quad && has_format) || (has_genus && has_disc);

  // -transport: the Hecke columns at p carry the classes along isometries in Z[1/q], with the table of T_q
  // for the smallest prime q which does not divide the discriminant and is not p (issue #63); with a
  // weight, only for T_p (weight_moments), along with the isometries themselves
  transport_q = 0;
  if (has_genus && has_transport) {
    for (transport_q = 2; (fmpz_fdiv_ui(genus->disc, transport_q) == 0) || (has_p && (transport_q == p)) ||
	   !n_is_prime(transport_q); transport_q++);
    tq_table_init(transport_table, genus, transport_q);
    hecke_set_transport_table(transport_table);
    fprintf(stderr, "-transport: q = %d; T_p is computed with it for the primes p up to %d, whose lines fit in the memory bound\n",
	    transport_q, hecke_transport_max_prime());
  }

  if (has_genus && fmpz_is_even(genus->disc) && !spinor_has_prime(genus->spinor, 2))
    fprintf(stderr, "Warning: the bilinear form of the lattice is 0 modulo 2. The forms whose conductor is even are not computed.\n");

  if ((num_combo_vals > 0) && !has_embeddings) {
    fprintf(stderr, "Error: -combo is supported only with -embeddings\n");
    if (has_genus)
      genus_clear(genus);
    return EXIT_FAILURE;
  }
  if (has_embeddings) {
#ifdef OMF5_HAS_EMBEDDINGS
    if (!has_weight || has_hecke || !(has_p || has_prec)) {
      fprintf(stderr, "Error: -embeddings is supported only with -weight and -p=p or -prec=L, without -hecke\n");
      if (has_genus)
	genus_clear(genus);
      return EXIT_FAILURE;
    }
    weight_set_embeddings(emb_digits, emb_bound);
    weight_set_combo(combo_vals, num_combo_vals);
#else
    (void)emb_digits;
    (void)emb_bound;
    fprintf(stderr, "Error: -embeddings needs omf5 built with FLINT 3\n");
    if (has_genus)
      genus_clear(genus);
    return EXIT_FAILURE;
#endif
  }

  if (has_genus && has_weight && ((weight > 0) || has_embeddings)) {
    // weights (a, b) with a > 0
    // the Hecke matrices of T_p (of T_{p^2} with -square) with -hecke -p=p, the eigenvalues of T_p
    // (and of T_{p^2} with -square) with -p=p, or of T_p at the primes up to L and of T_{p^2} at the
    // primes up to sqrt(L), prime to the discriminant, with -prec=L
    if (!(has_p || has_prec) || (has_hecke && !has_p) || (has_hecke && has_prec) || has_row ||
	has_c || has_large || has_nonlifts || has_idxs) {
      fprintf(stderr, "Error: a nonzero -weight is supported only with -hecke -p=p, with -p=p or with -prec=L, without -row, -cond, -large, -nonlifts and -idxs\n");
      genus_clear(genus);
      return EXIT_FAILURE;
    }
    test_res <<= 1;
    if (has_hecke)
      test_res |= print_hecke_matrices_weight(genus, weight, weight_b, p, has_square ? 2 : 1);
    else if (has_p && !has_prec)
      test_res |= print_eigenvalues_weight(genus, weight, weight_b, &p, 1, &p, has_square ? 1 : 0, false);
    else {
      int *wps, *wps2;
      int num_wps, num_wps2;
      num_wps = primes_up_to_prime_to(&wps, prec, fmpz_get_si(genus->disc));
      num_wps2 = primes_up_to_prime_to(&wps2, floor(sqrt(prec)), fmpz_get_si(genus->disc));
      test_res |= print_eigenvalues_weight(genus, weight, weight_b, wps, num_wps, wps2, num_wps2, true);
      free(wps);
      free(wps2);
    }
  }
  else if (has_genus) {
    // Without -prec the program computes only what was asked for, and not the eigenvalues at other
    // primes which the types of the forms need.
    if (!has_prec && !has_hecke && has_nonlifts && !has_idxs) {
      fprintf(stderr, "Error: -nonlifts needs -prec=L, which determines the types of the forms\n");
      genus_clear(genus);
      return EXIT_FAILURE;
    }
    if (!has_prec && !has_hecke && !has_idxs)
      fprintf(stderr, "Warning: without -prec the types of the forms are not determined: they are printed as U, and as O for the old forms. Use -prec=L to determine them.\n");
    test_res <<= 1;
    if (has_prec)
      test_res |= compute_eigenvalues_up_to(genus, prec, has_nonlifts, num_idxs, idxs);
    else
      if (has_p)
	if (has_hecke) {
	  if (has_row) {
	    // !! TODO - right now it doesn't matter which column we take,
	    // so we take 0 index,
	    // might change in the future.
	    if (has_c)
	      test_res |= compute_hecke_col(genus, p, c);
	    else
	      test_res |= compute_hecke_col_all_conds(genus, p, 0);
	  } else {
	    if (has_square)
	      test_res |= compute_hecke_square_matrix(genus, p, has_c, c);
	    else if (has_c)
	      test_res |= compute_hecke_matrix(genus, p, c);
	    else
	      test_res |= compute_hecke_matrix_all_conds(genus, p);
	  }
	}
	else
	  test_res |= compute_eigenvalues(genus, p, has_square, has_nonlifts, num_idxs, idxs);
      else {
	if (has_hecke)
	  if (has_large)
	    test_res |= compute_first_large_hecke(genus);
	  else
	    test_res |= compute_first_hecke_matrix_all_conds(genus);
	else
	  test_res |= compute_eigenvectors(genus, has_nonlifts, num_idxs, idxs);
      }
  }
  else {
    if (!do_tests)
      return print_param_desc(argv);
  }

  if (transport_q > 0) {
    hecke_set_transport_table(NULL);
    tq_table_clear(transport_table);
  }

  if (has_genus)
    genus_clear(genus);

  if (has_idxs)
    free(idxs);
  free(combo_vals);

  // The exit status is the low 8 bits of the value returned, and the results
  // of -tests take more bits than that. A failure which shows only in the
  // higher bits is not returned as 0.
  if ((test_res != 0) && ((test_res & 0xff) == 0))
    return EXIT_FAILURE;

  return test_res;
}

// implementation of functions

bool handle_flag_int(const char* flag_name, const char* param_str, int* flag_val)
{
  size_t flag_len;
  char* full_flag_name;
  char* end;
  long val;
  
  flag_len = strlen(flag_name) + 2;
  full_flag_name = (char*)malloc((flag_len+1)*sizeof(char));

  if (full_flag_name == NULL) {
    printf("Error, flag name is too long!\n");
    return false;
  }

  strncpy(full_flag_name, "-", 2);
  strncat(full_flag_name, flag_name, MAX_STR_LEN);
  strncat(full_flag_name, "=", 2);

  assert(flag_len == strlen(full_flag_name));

  // checks whether param_str starts with -{flag_name}=
  if (strncmp(param_str, full_flag_name, flag_len) == 0) {
    free(full_flag_name);
    errno = 0;
    val = strtol(param_str + flag_len, &end, 10);
    // The value has to be an integer, with nothing after it.
    if ((end == param_str + flag_len) || (*end != '\0') ||
	(errno == ERANGE) || (val > INT_MAX) || (val < INT_MIN)) {
      fprintf(stderr, "Error: the value of %s is not an integer\n", param_str);
      return false;
    }
    *flag_val = (int)val;
    return true;
  }

  free(full_flag_name);
  return false;
}

bool handle_flag_int_seq(const char* flag_name, const char* param_str, int** flag_val, int* num_vals)
{
  size_t flag_len;
  char* full_flag_name;
  const char* str;
  char* end;
  long val;
  // number of values to allocate memory for at first
  size_t INITIAL_NUM_VALS_ALLOC = 8;
  size_t num_allocated = 0;
  
  flag_len = strlen(flag_name) + 2;
  full_flag_name = (char*)malloc((flag_len+1)*sizeof(char));

  if (full_flag_name == NULL) {
    printf("Error, flag name is too long!\n");
    return false;
  }

  strncpy(full_flag_name, "-", 2);
  strncat(full_flag_name, flag_name, MAX_STR_LEN);
  strncat(full_flag_name, "=", 2);

  assert(flag_len == strlen(full_flag_name));

  // checks whether param_str starts with -{flag_name}=
  if (strncmp(param_str, full_flag_name, flag_len) == 0) {
    *num_vals = 0;
    *flag_val = (int *)malloc(INITIAL_NUM_VALS_ALLOC*sizeof(int));
    num_allocated = INITIAL_NUM_VALS_ALLOC;
    str = param_str + flag_len;
    // we read off the numbers one by one, until the string ends
    while (true) {
      errno = 0;
      val = strtol(str, &end, 10);
      // Every entry has to be an integer, followed by a comma or by the end
      // of the string. In particular, the list cannot be empty.
      if ((end == str) || ((*end != ',') && (*end != '\0')) ||
	  (errno == ERANGE) || (val > INT_MAX) || (val < INT_MIN)) {
	fprintf(stderr, "Error: %s%s is not a comma-separated list of integers\n",
		full_flag_name, param_str + flag_len);
	free(*flag_val);
	*flag_val = NULL;
	*num_vals = 0;
	free(full_flag_name);
	return false;
      }
      assert((*num_vals) < num_allocated);
      (*flag_val)[(*num_vals)] = (int)val;
      (*num_vals)++;
      if ((*num_vals) >= num_allocated) {
	num_allocated *= 2;
	*flag_val = (int *)realloc(*flag_val, num_allocated*sizeof(int));
      }
      if (*end == '\0')
	break;
      // skipping the comma
      str = end + 1;
    }
    free(full_flag_name);
    return true;
  }

  free(full_flag_name);
  return false;
}

int print_param_desc(char* argv[])
{
  fprintf(stderr, "Usage: %s [-tests] [-quad=Q] [-format=f] [-prec=L] [-hecke] [-row] [-p=p] [-square] [-genus=g] [-isom] [-write-isom=FILE] [-disc=d] [-cond=c] [-nonlifts] [-idxs=form_idxs] [-noreduce] [-transport[=M]] [-weight=a[,b]] [-embeddings[=D[,B]]] [-combo=q1,...,qk] \n", argv[0]);
  fprintf(stderr, "The genus can be specified in one of two ways. Either via Q and f - \n");
  fprintf(stderr, "[Q] is the quinary quadratic form (lattice) given as 15 comma-separated integers in a format specified by f,\n");
  fprintf(stderr, "[f] is either 'GG' or 'A', the former for the format in Rama-Toranria webpage, the latter for the Magma format,\n");
  fprintf(stderr, "in which case, the genus will be computed using p-neighbors, or via g and d - \n");
  fprintf(stderr, "[g] is the name of a file containing the list of genera,\n");
  fprintf(stderr, "[d] is the discriminant of the lattice, so that g[d] is the relevant genus,\n");
  fprintf(stderr, "[p] is a prime at which to compute the Hecke matrix/eigenvalue, \n"); 
  fprintf(stderr, "[L] is the preicision up to which to compute the hecke matrices/eigenvalues (a_p for p <= L and a_{p^2} for p^2 <= L),\n");
  fprintf(stderr, "[c] is the conductor of the spinor norm character. If not specified, the program will compute all of them. At the moment, only relevant for computing a column of the Hecke matrix.");
  fprintf(stderr, "If the flag -hecke is supplied, computes a column of the Hecke matrix, otherwise computes the Hecke eigenvalues of forms that are non-lifts. If p is not supplied, computes the Hecke matrix of the first prime not dividing the discriminant.\n");
  fprintf(stderr, "[form_idxs] is a comma-separated list of indices of forms in the space for which to compute the hecke eigenvalues. If not specified, computes for all of them.\n");
  fprintf(stderr, "If either L or p is not supplied, only decomposes the space, and finds Hecke eigenvectors.\n");
  fprintf(stderr, "If the flag -row is supplied in addition to -hecke, computes a single row.\n");
  fprintf(stderr, "If the flag -write-isom=FILE is supplied with -genus=g, writes all the genera of the genus file g to FILE in the format of -isom, with the bases of the lattices and the isometries from the first lattice of each genus that the program uses, and computes nothing else. A run with FILE and -isom gives the same output as with g without -isom, without searching each genus again for these isometries, when FILE was written without -noreduce; when it was written with -noreduce, a run with FILE, -isom and -noreduce gives the output of g with -noreduce.\n");
  fprintf(stderr, "If the flag -square is supplied in addition to -p=p, computes also the eigenvalues of T_{p^2}, or with -hecke the Hecke matrix of T_{p^2} instead of that of T_p. The prime p may divide the discriminant, and is at most 46337.\n");
  fprintf(stderr, "If the flag -isom is supplied in addition to -genus=g, the genus includes the isometries.\n");
  fprintf(stderr, "If the flag -tests is supplied, additionally runs standard tests.\n");
  fprintf(stderr, "If the flag -nonlifts is supplied, computes eigenvalues only for the forms which are not lifts. It needs -prec=L, which determines the types of the forms, unless -idxs is supplied. Without -prec the types are printed as U (O for the old forms).\n");
  fprintf(stderr, "If the flag -transport[=M] is supplied, -hecke, -p=p and -prec=L find the classes of the p-neighbors for T_p (and of the p^2-neighbors for T_{p^2}) by carrying them along isometries with entries in Z[1/q], from the q-neighbors of the classes, for the smallest prime q not dividing the discriminant and other than p: only a few neighbors of each class are tested for isometry, and the output is the same. At the weight 0 it is used for T_p and for T_{p^2}, and with -weight for T_p only, carrying the isometries onto the classes as well; the about p^4 p^2-neighbors of T_{p^2} take up to 260 bytes each, so with M = 256 T_{p^2} uses it for p up to about 31. It keeps a bitmap of the lines mod p which it reaches, of 1 bit for each of the about p^3 lines, in at most M MB (256 by default, enough for p up to 1289); at larger primes T_p is computed as without the flag.\n");
  fprintf(stderr, "If the flag -noreduce is supplied, the lattice Q, or the lattices of the genus file, are used in the bases in which they are given. Otherwise a basis is reduced when this lowers the largest diagonal entry of the Gram matrix.\n");
  fprintf(stderr, "If the flag -weight=a,b is supplied with a >= b >= 0 and a > 0 (-weight=a for b = 0), computes the forms of weight (a, b) of the special orthogonal group, which correspond to paramodular forms of weight (a - b + 3, 2b): with -hecke -p=p the Hecke matrices, with -p=p or -prec=L the eigenforms and their eigenvalues, and with -square those of T_{p^2}. With -prec=L the primes are those not dividing the discriminant, as without the weight, and -p=p may divide it. T_p is normalized by p^a and T_{p^2} by p^(2a), so that their eigenvalues are algebraic integers and the factor at p of the spin L-function is 1 - T_p x + p (T_{p^2} + p^(2a) (p^2 + 1)) x^2 - p^(2a+3) T_p x^3 + p^(4a+6) x^4. At a prime p dividing the discriminant exactly once, the eigenvalue of T_p is reported as T_p + p^a, negated when p divides the conductor, as T_p + 1 is without the weight. With -prec=L the types are determined from these factors as without the weight, P (Saito-Kurokawa, only for b = 0), Y (Yoshida) or G, at the primes p with p^2 <= L which do not divide the discriminant, or at the first three of them if there are fewer (without the four more primes at which the weight 0 without -weight checks a Yoshida type).\n");
  fprintf(stderr, "If the flag -embeddings[=D[,B]] is supplied with a nonzero -weight and -p=p or -prec=L (it needs omf5 built with FLINT 3), the eigenvalues of each Galois orbit of forms which are not old, of degree more than B (20 by default), are printed as balls [m +/- r] of D digits (30 by default) at the real embeddings of its field, in the ascending order of the embeddings of the generator, field_embeddings, instead of exactly; and for every form the exact characteristic polynomials of its eigenvalues, from the constant coefficient, and the traces of lambda_p^2. The embeddings come from eigenvectors certified by ball arithmetic, the characteristic polynomials from the eigenvalues modulo primes, as many as a bound which the balls prove needs. The forms of degree at most B, and the old forms, keep their exact eigenvalues. With -combo=q1,...,qk (at most 8 primes), it also prints charpoly_combo, the characteristic polynomial of T_{q1} + 2 T_{q2} + ... + k T_{qk}, of the eigenvalues as they are printed (T_q + q^a, negated when q divides the conductor, at a prime q dividing the discriminant exactly once).\n");
  return -1;
}
