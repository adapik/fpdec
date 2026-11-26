/*
 * Copyright (c) 2026, Alexander Danilov
 * SPDX-License-Identifier: BSD-3-Clause
 */
#ifndef FPDEC_H
#define FPDEC_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* Modes. Any other value means shortest. */
enum {
	FPDEC_SHORTEST = 0,  /* shortest string that reads back as the same double */
	FPDEC_PRECISION = 1, /* ndigits significant digits */
	FPDEC_FIXED = 2      /* ndigits digits after the point, may be negative */
};

/* Large enough for the digits of any double in any mode, plus NUL. */
#define FPDEC_BUFSIZE 1297

/* Value of *decpt for infinities and NaNs. */
#define FPDEC_SPECIAL 9999

typedef struct fpdec_allocator {
	void *(*alloc)(void *ctx, size_t size); /* returns NULL on failure */
	void (*release)(void *ctx, void *ptr);
	void *ctx;
} fpdec_allocator;

/* Writes the digits into buf and returns their number. Never allocates.
 * The value is 0.d1d2d3... * 10^*decpt, negated if *sign is nonzero.
 * Trailing zeros are removed. */
int fpdec_dtoa_buf(double value, int mode, int ndigits, char buf[FPDEC_BUFSIZE],
		int *decpt, int *sign);

/* Same, but returns an allocated string. A NULL allocator means malloc/free.
 * On allocation failure returns NULL and sets errno to ENOMEM. */
char *fpdec_dtoa(const fpdec_allocator *a, double value, int mode, int ndigits,
		int *decpt, int *sign, char **end);

void fpdec_free(const fpdec_allocator *a, char *s);

/* Reads [space][+-]digits[.digits][(e|E)[+-]digits], rounding to nearest, ties
 * to even. Does not read "inf", "nan" or hexadecimal, and ignores the locale.
 * Sets errno to ERANGE if the result overflows to infinity or a nonzero input
 * underflows to zero; otherwise leaves errno alone. If nothing can be read,
 * returns 0.0 and sets *end to s. Does not allocate. */
double fpdec_strtod(const char *s, const char **end);

#ifdef __cplusplus
}
#endif

#endif
