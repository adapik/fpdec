/*
 * Copyright (c) 2026, Alexander Danilov
 * SPDX-License-Identifier: BSD-3-Clause
 */

/* Conversions between IEEE 754 binary64 and decimal digits, in integer
 * arithmetic. There is no mutable global state: every function is thread-safe.
 * double and uint64_t must have the same byte order. */

#include "fpdec.h"

#include <errno.h>
#include <float.h>
#include <limits.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#if defined(_MSC_VER) && (defined(_M_X64) || defined(_M_ARM64))
# include <intrin.h>
#endif

#if defined(_MSC_VER)
# define FPDEC_INLINE __forceinline
#elif defined(__GNUC__)
# define FPDEC_INLINE __inline__ __attribute__((__always_inline__))
#else
# define FPDEC_INLINE
#endif

#include "fpdec_pow10_table.h"

static FPDEC_INLINE uint64_t fpdec_mulhi(uint64_t a, uint64_t b)
{
#if defined(__SIZEOF_INT128__)
	__extension__ typedef unsigned __int128 u128;

	return (uint64_t) (((u128) a * b) >> 64);
#elif defined(_MSC_VER) && (defined(_M_X64) || defined(_M_ARM64))
	return __umulh(a, b);
#else
	uint64_t a0 = (uint32_t) a, a1 = a >> 32, b0 = (uint32_t) b, b1 = b >> 32;
	uint64_t p00 = a0 * b0, p01 = a0 * b1, p10 = a1 * b0, p11 = a1 * b1;
	uint64_t mid = (p00 >> 32) + (uint32_t) p01 + (uint32_t) p10;

	return p11 + (p01 >> 32) + (p10 >> 32) + (mid >> 32);
#endif
}

static FPDEC_INLINE int fpdec_floordiv_pow2(int64_t x, int n)
{
	return (int) (x >= 0 ? x >> n : ~(~x >> n));
}

static FPDEC_INLINE int fpdec_log10_pow2(int e)
{
	return fpdec_floordiv_pow2((int64_t) e * 661971961083, 41);
}

static FPDEC_INLINE int fpdec_log10_3_4_pow2(int e)
{
	return fpdec_floordiv_pow2((int64_t) e * 661971961083 - 274743187321, 41);
}

static FPDEC_INLINE int fpdec_log2_pow10(int e)
{
	return fpdec_floordiv_pow2((int64_t) e * 913124641741, 38);
}

static FPDEC_INLINE uint64_t fpdec_scale(uint64_t g1, uint64_t g0, uint64_t cp)
{
	const uint64_t mask63 = (UINT64_C(1) << 63) - 1;
	uint64_t x1 = fpdec_mulhi(g0, cp);
	uint64_t y0 = g1 * cp;
	uint64_t y1 = fpdec_mulhi(g1, cp);
	uint64_t z = (y0 >> 1) + x1;
	uint64_t vbp = y1 + (z >> 63);

	return vbp | (((z & mask63) + mask63) >> 63);
}

static int fpdec_digits(uint64_t f, int e10, char *buf, int *decpt)
{
	static const char pairs[] =
		"0001020304050607080910111213141516171819"
		"2021222324252627282930313233343536373839"
		"4041424344454647484950515253545556575859"
		"6061626364656667686970717273747576777879"
		"8081828384858687888990919293949596979899";
	char tmp[20];
	char *p = tmp + sizeof(tmp);
	int n, len;

	while (f >= 100) {
		unsigned r = (unsigned) (f % 100);

		f /= 100;
		p -= 2;
		p[0] = pairs[2 * r];
		p[1] = pairs[2 * r + 1];
	}
	if (f >= 10) {
		p -= 2;
		p[0] = pairs[2 * f];
		p[1] = pairs[2 * f + 1];
	} else {
		*--p = (char) ('0' + f);
	}
	n = (int) (tmp + sizeof(tmp) - p);
	*decpt = n + e10;
	for (len = n; len > 1 && p[len - 1] == '0'; len--) {
	}
	memcpy(buf, p, len);
	buf[len] = '\0';
	return len;
}

static int fpdec_shortest(uint64_t bits, char *buf, int *decpt)
{
	const uint64_t hidden = UINT64_C(1) << 52;
	int biased = (int) (bits >> 52);
	uint64_t frac = bits & (hidden - 1);
	uint64_t c, cb, cbl, cbr, vb, vbl, vbr, s, t, out, g1, g0;
	int q, k, h, irregular;

	if (biased != 0) {
		c = hidden | frac;
		q = biased - 1075;
		if (q < 0 && q > -53) {
			uint64_t f = c >> -q;

			if ((f << -q) == c) {
				return fpdec_digits(f, 0, buf, decpt);
			}
		}
	} else {
		c = frac;
		q = -1074;
	}

	irregular = frac == 0 && biased > 1;
	cb = c << 2;
	cbr = cb + 2;
	cbl = cb - (irregular ? 1 : 2);
	k = irregular ? fpdec_log10_3_4_pow2(q) : fpdec_log10_pow2(q);
	h = q + fpdec_log2_pow10(-k) + 2;
	g1 = fpdec_pow10[k - FPDEC_K_MIN][0];
	g0 = fpdec_pow10[k - FPDEC_K_MIN][1];
	vb = fpdec_scale(g1, g0, cb << h);
	vbl = fpdec_scale(g1, g0, cbl << h);
	vbr = fpdec_scale(g1, g0, cbr << h);

	out = c & 1;

	s = vb >> 2;
	t = s + 1;
	if (s >= 10) {
		uint64_t s10 = s - s % 10;
		uint64_t t10 = s10 + 10;

		if (vbl + out <= s10 << 2) {
			return fpdec_digits(s10, k, buf, decpt);
		}
		if ((t10 << 2) + out <= vbr) {
			return fpdec_digits(t10, k, buf, decpt);
		}
	}
	{
		int u_in = vbl + out <= s << 2;
		int w_in = (t << 2) + out <= vbr;

		if (u_in != w_in) {
			return fpdec_digits(u_in ? s : t, k, buf, decpt);
		}
	}
	if (vb != (s + t) << 1) {
		return fpdec_digits(vb < (s + t) << 1 ? s : t, k, buf, decpt);
	}
	return fpdec_digits((s & 1) == 0 ? s : t, k, buf, decpt);
}

static int fpdec_scaled(uint64_t c, int q, int e, uint64_t *n)
{
	uint64_t p[3], hi, lo, frac;
	int sh, i, b;

	if (e > -FPDEC_K_MIN || e < -FPDEC_K_MAX) {
		return 0;
	}
	hi = fpdec_pow10[-e - FPDEC_K_MIN][0] >> 1;
	lo = (fpdec_pow10[-e - FPDEC_K_MIN][0] << 63) | fpdec_pow10[-e - FPDEC_K_MIN][1];
	p[0] = c * lo;
	p[1] = fpdec_mulhi(c, lo) + c * hi;
	p[2] = fpdec_mulhi(c, hi) + (p[1] < c * hi);
	sh = -(q + fpdec_log2_pow10(e) - 125);
	if (sh < 116) {
		return 0;
	}
	if (sh > 190) {
		*n = 0;
		return 1;
	}
	i = sh >> 6;
	b = sh & 63;
	*n = (p[i] >> b) | (b && i < 2 ? p[i + 1] << (64 - b) : 0);
	i = (sh - 62) >> 6;
	b = (sh - 62) & 63;
	frac = ((p[i] >> b) | (b && i < 2 ? p[i + 1] << (64 - b) : 0)) & ((UINT64_C(1) << 62) - 1);
	if (frac + 2 - (UINT64_C(1) << 61) <= 4) {
		return 0;
	}
	return frac > (UINT64_C(1) << 61) ? 2 : 1;
}

static int fpdec_fixed(uint64_t c, int bl, int q, int mode, int ndigits, char *buf, int *decpt)
{
	uint64_t n, lo = 1;
	int r, keep, e, d;

	if (mode == FPDEC_FIXED) {
		r = fpdec_scaled(c, q, ndigits, &n);
		if (!r || n >= UINT64_C(1000000000000000000)) {
			return -1;
		}
		n += r == 2;
		if (n == 0) {
			*decpt = -ndigits;
			return 0;
		}
		return fpdec_digits(n, -ndigits, buf, decpt);
	}
	keep = ndigits > 1 ? ndigits : 1;
	if (keep > 17) {
		return -1;
	}
	for (e = 1; e < keep; e++) {
		lo *= 10;
	}
	d = fpdec_log10_pow2(q + bl - 1) + 1;
	r = fpdec_scaled(c, q, keep - d, &n);
	if (r && n >= lo * 10) {
		d++;
		r = fpdec_scaled(c, q, keep - d, &n);
	}
	if (!r || n < lo || n >= lo * 10) {
		return -1;
	}
	return fpdec_digits(n + (r == 2), d - keep, buf, decpt);
}

#define FPDEC_LIMBS 144

static void fpdec_mul(uint32_t *a, int *n, uint32_t f)
{
	uint64_t carry = 0;
	int i;

	for (i = 0; i < *n; i++) {
		uint64_t x = (uint64_t) a[i] * f + carry;

		a[i] = (uint32_t) (x % 1000000000);
		carry = x / 1000000000;
	}
	for (; carry; carry /= 1000000000) {
		a[(*n)++] = (uint32_t) (carry % 1000000000);
	}
}

static void fpdec_mul_pow2(uint32_t *a, int *n, int64_t e)
{
	for (; e >= 31; e -= 31) {
		fpdec_mul(a, n, UINT32_C(1) << 31);
	}
	if (e) {
		fpdec_mul(a, n, UINT32_C(1) << e);
	}
}

static void fpdec_mul_pow5(uint32_t *a, int *n, int64_t e)
{
	static const uint32_t pow5[] = {1, 5, 25, 125, 625, 3125, 15625, 78125,
		390625, 1953125, 9765625, 48828125, 244140625, 1220703125};

	for (; e >= 13; e -= 13) {
		fpdec_mul(a, n, pow5[13]);
	}
	if (e) {
		fpdec_mul(a, n, pow5[e]);
	}
}

static int fpdec_exact(uint64_t c, int q, char *buf, int *decpt)
{
	uint32_t a[FPDEC_LIMBS];
	int n = 0, m = 0, i, len;
	char *p = buf;

	while (q < 0 && !(c & 1)) {
		c >>= 1;
		q++;
	}
	for (; c; c /= 1000000000) {
		a[n++] = (uint32_t) (c % 1000000000);
	}
	if (q >= 0) {
		fpdec_mul_pow2(a, &n, q);
	} else {
		m = -q;
		fpdec_mul_pow5(a, &n, m);
	}

	for (i = n - 1; i >= 0; i--) {
		uint32_t x = a[i];

		for (p += 9, len = 0; len < 9; len++, x /= 10) {
			p[-1 - len] = (char) ('0' + x % 10);
		}
	}
	len = (int) (p - buf);
	for (i = 0; buf[i] == '0'; i++) {
	}
	len -= i;
	memmove(buf, buf + i, len);
	*decpt = len - m;
	return len;
}

static int fpdec_round(char *digits, int len, int keep, int *decpt)
{
	int up;

	while (len > 0 && digits[len - 1] == '0') {
		len--;
	}
	if (keep < len) {
		if (keep < 0) {
			return 0;
		}
		up = digits[keep] > '5';
		if (digits[keep] == '5') {
			up = keep + 1 < len || (keep > 0 && ((digits[keep - 1] - '0') & 1));
		}
		len = keep;
		if (up) {
			while (len > 0 && digits[len - 1] == '9') {
				len--;
			}
			if (len > 0) {
				digits[len - 1]++;
			} else {
				digits[len++] = '1';
				(*decpt)++;
			}
		}
	}
	while (len > 0 && digits[len - 1] == '0') {
		len--;
	}
	return len;
}

int fpdec_dtoa_buf(double value, int mode, int ndigits, char buf[FPDEC_BUFSIZE],
		int *decpt, int *sign)
{
	uint64_t bits;
	int len, biased;

	memcpy(&bits, &value, sizeof(bits));
	*sign = (int) (bits >> 63);
	bits &= ~(UINT64_C(1) << 63);
	biased = (int) (bits >> 52);

	if (biased == 0x7ff) {
		*decpt = FPDEC_SPECIAL;
		if (bits & ((UINT64_C(1) << 52) - 1)) {
			memcpy(buf, "NaN", 4);
			return 3;
		}
		memcpy(buf, "Infinity", 9);
		return 8;
	}
	if (bits == 0) {
		*decpt = 1;
		memcpy(buf, "0", 2);
		return 1;
	}

	if (mode == FPDEC_PRECISION || mode == FPDEC_FIXED) {
		uint64_t c = biased ? (UINT64_C(1) << 52) | (bits & ((UINT64_C(1) << 52) - 1)) : bits;
		int q = (biased ? biased : 1) - 1075, bl = 53;

		if (!biased) {
			for (bl = 0; c >> bl; bl++) {
			}
		}
		len = fpdec_fixed(c, bl, q, mode, ndigits, buf, decpt);
		if (len >= 0) {
			buf[len] = '\0';
			return len;
		}
		len = fpdec_exact(c, q, buf, decpt);
		len = fpdec_round(buf, len, mode == FPDEC_PRECISION ? (ndigits > 1 ? ndigits : 1)
			: (ndigits > 1100 ? 1100 : ndigits < -1100 ? -1100 : ndigits) + *decpt, decpt);
		if (len == 0) {
			*decpt = ndigits == INT_MIN ? INT_MAX : -ndigits;
		}
	} else {
		len = fpdec_shortest(bits, buf, decpt);
	}
	buf[len] = '\0';
	return len;
}

char *fpdec_dtoa(const fpdec_allocator *a, double value, int mode, int ndigits,
		int *decpt, int *sign, char **end)
{
	char buf[FPDEC_BUFSIZE];
	int len = fpdec_dtoa_buf(value, mode, ndigits, buf, decpt, sign);
	char *s = (char *) (a ? a->alloc(a->ctx, (size_t) len + 1) : malloc((size_t) len + 1));

	if (!s) {
		errno = ENOMEM;
		return NULL;
	}
	memcpy(s, buf, (size_t) len + 1);
	if (end) {
		*end = s + len;
	}
	return s;
}

void fpdec_free(const fpdec_allocator *a, char *s)
{
	if (!s) {
		return;
	}
	if (a) {
		a->release(a->ctx, s);
	} else {
		free(s);
	}
}

static FPDEC_INLINE int fpdec_read_clz(uint64_t x)
{
#if defined(__GNUC__)
	return __builtin_clzll(x);
#else
	int n = 0;

	for (; !(x >> 63); x <<= 1) {
		n++;
	}
	return n;
#endif
}

static FPDEC_INLINE uint64_t fpdec_read_bits(const uint64_t *p, int pos)
{
	int i = pos >> 6, b = pos & 63;

	return (p[i] >> b) | (b && i < 2 ? p[i + 1] << (64 - b) : 0);
}

static int fpdec_read_approx(uint64_t w, int q, uint64_t *m, int *u)
{
	const uint64_t g1 = fpdec_pow10[-q - FPDEC_K_MIN][0];
	const uint64_t g_hi = g1 >> 1, g_lo = (g1 << 63) | fpdec_pow10[-q - FPDEC_K_MIN][1];
	uint64_t p[3], t, frac;
	int lz = fpdec_read_clz(w), len, e, nb, sh;

	w <<= lz;
	p[0] = w * g_lo;
	t = w * g_hi;
	p[1] = fpdec_mulhi(w, g_lo) + t;
	p[2] = fpdec_mulhi(w, g_hi) + (p[1] < t);
	len = 189 + (int) (p[2] >> 61);
	e = len - 1 + fpdec_log2_pow10(q) - 125 - lz;
	if (e >= -1022) {
		nb = 53;
		*u = e - 52;
	} else {
		nb = e + 1075;
		*u = -1074;
		if (nb < 0) {
			*m = 0;
			return 0;
		}
	}
	sh = len - nb;
	*m = fpdec_read_bits(p, sh);
	frac = fpdec_read_bits(p, sh - 62) & ((UINT64_C(1) << 62) - 1);
	if (frac + 2 - (UINT64_C(1) << 61) <= 4) {
		return 2;
	}
	return frac > (UINT64_C(1) << 61);
}

static uint64_t fpdec_read_pack(uint64_t m, int u)
{
	if (m >> 53) {
		m >>= 1;
		u++;
	}
	if (m >> 52) {
		if (u + 1075 >= 2047) {
			return UINT64_C(0x7ff) << 52;
		}
		return ((uint64_t) (u + 1075) << 52) | (m & ((UINT64_C(1) << 52) - 1));
	}
	return m;
}

#define FPDEC_READ_MAXDIG 768

static int fpdec_read_above_half(const char *s, int64_t expo, uint64_t m, int u)
{
	char dig[FPDEC_READ_MAXDIG + 1];
	uint32_t lhs[FPDEC_LIMBS], rhs[FPDEC_LIMBS];
	int nd = 0, nl, nr = 0, i, g, dot = 0, tail = 0;
	int64_t x = expo, a1 = 0, b1 = 0, a2 = 0, b2 = 0, c;

	for (; ; s++) {
		unsigned d = (unsigned char) *s - '0';

		if (d > 9) {
			if (*s != '.' || dot) {
				break;
			}
			dot = 1;
		} else if (nd || d) {
			if (nd < FPDEC_READ_MAXDIG) {
				dig[nd++] = (char) *s;
				x -= dot;
			} else {
				tail |= d != 0;
				x += !dot;
			}
		} else {
			x -= dot;
		}
	}
	if (tail) {
		dig[nd++] = '1';
		x--;
	}

	nl = (nd + 8) / 9;
	for (i = nl - 1, g = 0; i >= 0; i--) {
		int len = i == nl - 1 ? nd - 9 * (nl - 1) : 9;

		for (lhs[i] = 0; len--; g++) {
			lhs[i] = lhs[i] * 10 + (uint32_t) (dig[g] - '0');
		}
	}
	for (m = 2 * m + 1; m; m /= 1000000000) {
		rhs[nr++] = (uint32_t) (m % 1000000000);
	}
	if (x >= 0) {
		a1 = b1 = x;
	} else {
		a2 = b2 = -x;
	}
	if (u > 0) {
		b2 += u - 1;
	} else {
		b1 += 1 - u;
	}
	c = b1 < b2 ? b1 : b2;
	fpdec_mul_pow5(lhs, &nl, a1);
	fpdec_mul_pow2(lhs, &nl, b1 - c);
	fpdec_mul_pow5(rhs, &nr, a2);
	fpdec_mul_pow2(rhs, &nr, b2 - c);

	if (nl != nr) {
		return nl > nr;
	}
	for (i = nl - 1; i >= 0; i--) {
		if (lhs[i] != rhs[i]) {
			return lhs[i] > rhs[i];
		}
	}
	return -1;
}

double fpdec_strtod(const char *s00, const char **se)
{
	const char *s = s00, *start;
	uint64_t w = 0, bits = 0, m, m2;
	int64_t q = 0, e = 0;
	int nd = 0, any = 0, dot = 0, neg = 0, sticky = 0, u, u2, r, r2;
	double d;

	while (*s == ' ' || (*s >= '\t' && *s <= '\r')) {
		s++;
	}
	if (*s == '-' || *s == '+') {
		neg = *s++ == '-';
	}
	start = s;
	for (; ; s++) {
		unsigned c = (unsigned char) *s - '0';

		if (c > 9) {
			if (*s != '.' || dot) {
				break;
			}
			dot = 1;
			continue;
		}
		any = 1;
		if (nd < 19) {
			if (nd || c) {
				w = w * 10 + c;
				nd++;
			}
			q -= dot;
		} else {
			sticky |= c != 0;
			q += !dot;
		}
	}
	if (!any) {
		if (se) {
			*se = s00;
		}
		return 0.0;
	}
	if (*s == 'e' || *s == 'E') {
		const char *p = s + 1;
		int esign = 0;

		if (*p == '-' || *p == '+') {
			esign = *p++ == '-';
		}
		if ((unsigned) (*p - '0') <= 9) {
			for (; (unsigned) (*p - '0') <= 9; p++) {
				if (e < 100000000) {
					e = e * 10 + (*p - '0');
				}
			}
			s = p;
			if (esign) {
				e = -e;
			}
		}
	}
	if (se) {
		*se = s;
	}

	if (w == 0) {
		bits = 0;
	} else if (q + e < -343) {
		bits = 0;
		errno = ERANGE;
	} else if (q + e > 308) {
		bits = UINT64_C(0x7ff) << 52;
		errno = ERANGE;
	} else {
		q += e;
#if defined(FLT_EVAL_METHOD) && FLT_EVAL_METHOD == 0
		if (w >> 53 == 0 && !sticky && q >= -22 && q <= 22) {
			static const double pow10[] = {1e0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10, 1e11,
				1e12, 1e13, 1e14, 1e15, 1e16, 1e17, 1e18, 1e19, 1e20, 1e21, 1e22};

			d = (double) w;
			d = q < 0 ? d / pow10[-q] : d * pow10[q];
			return neg ? -d : d;
		}
#endif
		r = fpdec_read_approx(w, (int) q, &m, &u);
		if (r != 2 && sticky) {
			r2 = fpdec_read_approx(w + 1, (int) q, &m2, &u2);
			if (r2 == 2 || fpdec_read_pack(m2 + r2, u2) != fpdec_read_pack(m + r, u)) {
				r = 2;
			}
		}
		if (r == 2) {
			r = fpdec_read_above_half(start, e, m, u);
			r = r < 0 ? (int) (m & 1) : r;
		}
		bits = fpdec_read_pack(m + r, u);
		if (bits == 0 || bits == UINT64_C(0x7ff) << 52) {
			errno = ERANGE;
		}
	}
	memcpy(&d, &bits, sizeof(d));
	return neg ? -d : d;
}
