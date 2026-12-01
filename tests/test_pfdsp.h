/* tests/test_pfdsp.h -- what the parts of test_pfdsp share.
 *
 * pf_mixer.h, pf_carrier.h and pf_cic.h each define struct complexf_s, so
 * no file includes two of them (GitHub issue #152): each group of functions
 * is checked in a file of its own (test_pfdsp_mixer.c, test_pfdsp_carrier.c,
 * test_pfdsp_cic.c), and this header includes none of them. A group calls
 * the functions through a table of pointers (pfdsp_test_mixer_fns, ...),
 * opaque here: the group's file fills it from the library's public symbols
 * (pfdsp_test_*_public), and the driver, test_pfdsp.c, hands that table to
 * the group's checks, which can so run on another table of the same
 * functions as well. */
#ifndef TEST_PFDSP_H
#define TEST_PFDSP_H

#include <stdint.h>

typedef struct pfdsp_test_mixer_fns pfdsp_test_mixer_fns;
typedef struct pfdsp_test_carrier_fns pfdsp_test_carrier_fns;
typedef struct pfdsp_test_cic_fns pfdsp_test_cic_fns;

/* The library's own functions: a table that lives as long as the program. */
const pfdsp_test_mixer_fns *pfdsp_test_mixer_public(void);
const pfdsp_test_carrier_fns *pfdsp_test_carrier_public(void);
const pfdsp_test_cic_fns *pfdsp_test_cic_public(void);

/* Each runs every check of its group on the functions of fns, prints a
 * line per function and per bit-for-bit check, labelled variant, and
 * returns the number of checks that failed (-1: out of memory). */
int pfdsp_test_mixer(const pfdsp_test_mixer_fns *fns, const char *variant);
int pfdsp_test_carrier(const pfdsp_test_carrier_fns *fns, const char *variant);
int pfdsp_test_cic(const pfdsp_test_cic_fns *fns, const char *variant);

/* In test_pfdsp.c, as the functions below. Prints a function's largest
 * error and its bound; returns 1 if the error is above the bound or not a
 * number, else 0. */
int pfdsp_test_error(const char *variant, const char *fn, double max_err, double bound);
/* Prints the outcome of a check that holds or not (bit for bit); returns
 * 1 if it failed, else 0. */
int pfdsp_test_check(const char *variant, const char *what, int ok);

/* The larger of m and e; a value that is not a number wins, and stays. */
double pfdsp_test_max(double m, double e);

/* The same pseudo-random numbers on every system (unlike rand()): 24 bits,
 * and uniform in [-1, 1). */
uint32_t pfdsp_test_rand(uint32_t *state);
double pfdsp_test_uniform(uint32_t *state);

#endif
