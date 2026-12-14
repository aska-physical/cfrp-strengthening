/*
 * Independent zero-float ISO C11 exact-Q row-Lipschitz Krawczyk certifier
 * for CFRP-strengthened RC flexure (ACI 440.2R-17 Chapter 10).
 *
 * Design invariants:
 *   - Pure ISO C11, zero floating-point types or operations, zero <math.h>.
 *   - Zero heap allocation (fixed stack BigInt with fail-closed overflow checks).
 *   - Self-contained FIPS 180-4 SHA-256 (zero external libraries).
 *   - Byte-for-byte identical certificate generation and verification parity
 *     with krawczyk_cert.py.
 *
 * Usage:
 *   ./certify --generate
 *   ./certify --verify <certificate.txt>
 */

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* =========================================================================
 * Constants matching krawczyk_cert.py
 * ========================================================================= */

#define BIGINT_LIMBS 160 /* 5120 bits unsigned magnitude */
#define SQRT_SCALE_EXP2 64
#define CENTER_SCALE_EXP2 80
#define Y_SCALE_EXP2 44
#define BISECT_STEPS 88
#define KINK_BRACKET_STEPS 56
#define ONE_SIDED_KINK_EXP2 24

#define NUM_SECTIONS 12
#define NUM_NULL_POS 50
#define NUM_NULL_NEG_EACH 5
#define NUM_NULL_TOTAL 65

#define LCG_SEED 0x524C4B3230323601ULL
#define LCG_A 6364136223846793005ULL
#define LCG_C 1442695040888963407ULL

static const int CANDIDATE_RAD_EXPS[9] = {72, 64, 56, 48, 40, 32, 24, 20, 16};

static void die(const char *msg) {
    fprintf(stderr, "FAIL: %s\n", msg);
    exit(1);
}

static void req(int cond, const char *msg) {
    if (!cond) {
        die(msg);
    }
}

/* =========================================================================
 * Self-contained FIPS 180-4 SHA-256
 * ========================================================================= */

typedef struct {
    uint32_t state[8];
    uint64_t bitlen;
    uint8_t data[64];
    size_t datalen;
} Sha256Ctx;

static const uint32_t SHA256_K[64] = {
    0x428a2f98U, 0x71374491U, 0xb5c0fbcfU, 0xe9b5dba5U,
    0x3956c25bU, 0x59f111f1U, 0x923f82a4U, 0xab1c5ed5U,
    0xd807aa98U, 0x12835b01U, 0x243185beU, 0x550c7dc3U,
    0x72be5d74U, 0x80deb1feU, 0x9bdc06a7U, 0xc19bf174U,
    0xe49b69c1U, 0xefbe4786U, 0x0fc19dc6U, 0x240ca1ccU,
    0x2de92c6fU, 0x4a7484aaU, 0x5cb0a9dcU, 0x76f988daU,
    0x983e5152U, 0xa831c66dU, 0xb00327c8U, 0xbf597fc7U,
    0xc6e00bf3U, 0xd5a79147U, 0x06ca6351U, 0x14292967U,
    0x27b70a85U, 0x2e1b2138U, 0x4d2c6dfcU, 0x53380d13U,
    0x650a7354U, 0x766a0abbU, 0x81c2c92eU, 0x92722c85U,
    0xa2bfe8a1U, 0xa81a664bU, 0xc24b8b70U, 0xc76c51a3U,
    0xd192e819U, 0xd6990624U, 0xf40e3585U, 0x106aa070U,
    0x19a4c116U, 0x1e376c08U, 0x2748774cU, 0x34b0bcb5U,
    0x391c0cb3U, 0x4ed8aa4aU, 0x5b9cca4fU, 0x682e6ff3U,
    0x748f82eeU, 0x78a5636fU, 0x84c87814U, 0x8cc70208U,
    0x90befffaU, 0xa4506cebU, 0xbef9a3f7U, 0xc67178f2U
};

static uint32_t rotr32(uint32_t x, unsigned n) {
    return (x >> n) | (x << (32U - n));
}

static void sha256_transform(Sha256Ctx *ctx, const uint8_t blk[64]) {
    uint32_t m[64];
    for (int i = 0; i < 16; ++i) {
        m[i] = ((uint32_t)blk[i * 4] << 24) |
               ((uint32_t)blk[i * 4 + 1] << 16) |
               ((uint32_t)blk[i * 4 + 2] << 8) |
               ((uint32_t)blk[i * 4 + 3]);
    }
    for (int i = 16; i < 64; ++i) {
        uint32_t s0 = rotr32(m[i - 15], 7) ^ rotr32(m[i - 15], 18) ^ (m[i - 15] >> 3);
        uint32_t s1 = rotr32(m[i - 2], 17) ^ rotr32(m[i - 2], 19) ^ (m[i - 2] >> 10);
        m[i] = m[i - 16] + s0 + m[i - 7] + s1;
    }
    uint32_t a = ctx->state[0], b = ctx->state[1], c = ctx->state[2], d = ctx->state[3];
    uint32_t e = ctx->state[4], f = ctx->state[5], g = ctx->state[6], h = ctx->state[7];
    for (int i = 0; i < 64; ++i) {
        uint32_t S1 = rotr32(e, 6) ^ rotr32(e, 11) ^ rotr32(e, 25);
        uint32_t ch = (e & f) ^ ((~e) & g);
        uint32_t t1 = h + S1 + ch + SHA256_K[i] + m[i];
        uint32_t S0 = rotr32(a, 2) ^ rotr32(a, 13) ^ rotr32(a, 22);
        uint32_t maj = (a & b) ^ (a & c) ^ (b & c);
        uint32_t t2 = S0 + maj;
        h = g; g = f; f = e; e = d + t1;
        d = c; c = b; b = a; a = t1 + t2;
    }
    ctx->state[0] += a; ctx->state[1] += b; ctx->state[2] += c; ctx->state[3] += d;
    ctx->state[4] += e; ctx->state[5] += f; ctx->state[6] += g; ctx->state[7] += h;
}

static void sha256_init(Sha256Ctx *ctx) {
    ctx->datalen = 0;
    ctx->bitlen = 0;
    ctx->state[0] = 0x6a09e667U; ctx->state[1] = 0xbb67ae85U;
    ctx->state[2] = 0x3c6ef372U; ctx->state[3] = 0xa54ff53aU;
    ctx->state[4] = 0x510e527fU; ctx->state[5] = 0x9b05688cU;
    ctx->state[6] = 0x1f83d9abU; ctx->state[7] = 0x5be0cd19U;
}

static void sha256_update(Sha256Ctx *ctx, const uint8_t *data, size_t len) {
    for (size_t i = 0; i < len; ++i) {
        ctx->data[ctx->datalen++] = data[i];
        if (ctx->datalen == 64) {
            sha256_transform(ctx, ctx->data);
            ctx->bitlen += 512;
            ctx->datalen = 0;
        }
    }
}

static void sha256_final_hex(Sha256Ctx *ctx, char hex_out[65]) {
    size_t i = ctx->datalen;
    ctx->bitlen += (uint64_t)ctx->datalen * 8ULL;
    ctx->data[i++] = 0x80;
    if (i > 56) {
        while (i < 64) ctx->data[i++] = 0x00;
        sha256_transform(ctx, ctx->data);
        i = 0;
    }
    while (i < 56) ctx->data[i++] = 0x00;
    for (int j = 7; j >= 0; --j) {
        ctx->data[56 + (7 - j)] = (uint8_t)((ctx->bitlen >> (j * 8)) & 0xffU);
    }
    sha256_transform(ctx, ctx->data);
    static const char HEX[] = "0123456789abcdef";
    for (int k = 0; k < 8; ++k) {
        uint32_t w = ctx->state[k];
        for (int b = 7; b >= 0; --b) {
            hex_out[k * 8 + (7 - b)] = HEX[(w >> (b * 4)) & 0xfU];
        }
    }
    hex_out[64] = '\0';
}

/* =========================================================================
 * Signed Arbitrary-Precision Integer (BigInt, base 2^32, stack allocated)
 * ========================================================================= */

typedef struct {
    int neg;
    int len;
    uint32_t d[BIGINT_LIMBS];
} BigInt;

static void bi_norm(BigInt *a) {
    while (a->len > 0 && a->d[a->len - 1] == 0U) {
        a->len--;
    }
    if (a->len == 0) {
        a->neg = 0;
    }
}

static BigInt bi_zero(void) {
    BigInt r;
    r.neg = 0;
    r.len = 0;
    return r;
}

static BigInt bi_from_u64(uint64_t v) {
    BigInt r = bi_zero();
    if (v == 0ULL) return r;
    r.d[0] = (uint32_t)(v & 0xffffffffULL);
    r.len = 1;
    if (v >> 32) {
        r.d[1] = (uint32_t)(v >> 32);
        r.len = 2;
    }
    return r;
}

static BigInt bi_from_i64(int64_t v) {
    if (v == 0) return bi_zero();
    uint64_t mag = (v < 0) ? (uint64_t)(-(v + 1)) + 1ULL : (uint64_t)v;
    BigInt r = bi_from_u64(mag);
    r.neg = (v < 0) ? 1 : 0;
    return r;
}

static int bi_is_zero(const BigInt *a) { return a->len == 0; }

static int bi_is_one(const BigInt *a) {
    return a->neg == 0 && a->len == 1 && a->d[0] == 1U;
}

static BigInt bi_neg(BigInt a) {
    if (a.len > 0) a.neg = !a.neg;
    return a;
}

static BigInt bi_abs(BigInt a) {
    a.neg = 0;
    return a;
}

static int bi_cmp_abs(const BigInt *a, const BigInt *b) {
    if (a->len != b->len) return (a->len < b->len) ? -1 : 1;
    for (int i = a->len - 1; i >= 0; --i) {
        if (a->d[i] != b->d[i]) return (a->d[i] < b->d[i]) ? -1 : 1;
    }
    return 0;
}

static int bi_cmp(const BigInt *a, const BigInt *b) {
    if (a->len == 0 && b->len == 0) return 0;
    if (a->neg != b->neg) return a->neg ? -1 : 1;
    int c = bi_cmp_abs(a, b);
    return a->neg ? -c : c;
}

static int bi_bitlen(const BigInt *a) {
    if (a->len == 0) return 0;
    uint32_t top = a->d[a->len - 1];
    int bits = (a->len - 1) * 32;
    while (top > 0U) {
        bits++;
        top >>= 1;
    }
    return bits;
}

static int bi_ctz(const BigInt *a) {
    if (a->len == 0) return 0;
    int idx = 0;
    while (idx < a->len && a->d[idx] == 0U) idx++;
    int tz = idx * 32;
    uint32_t w = a->d[idx];
    while ((w & 1U) == 0U) {
        tz++;
        w >>= 1;
    }
    return tz;
}

static BigInt bi_shl_bits(const BigInt *a, int shift) {
    if (a->len == 0 || shift == 0) return *a;
    req(shift > 0, "negative left shift");
    int word_shift = shift / 32;
    int bit_shift = shift % 32;
    int new_len = a->len + word_shift + (bit_shift ? 1 : 0);
    req(new_len <= BIGINT_LIMBS, "BigInt overflow in shl");
    BigInt r = bi_zero();
    r.neg = a->neg;
    for (int i = 0; i < word_shift; ++i) r.d[i] = 0U;
    if (bit_shift == 0) {
        for (int i = 0; i < a->len; ++i) r.d[i + word_shift] = a->d[i];
        r.len = a->len + word_shift;
    } else {
        uint32_t carry = 0U;
        for (int i = 0; i < a->len; ++i) {
            uint64_t val = ((uint64_t)a->d[i] << bit_shift) | carry;
            r.d[i + word_shift] = (uint32_t)(val & 0xffffffffULL);
            carry = (uint32_t)(val >> 32);
        }
        r.d[a->len + word_shift] = carry;
        r.len = a->len + word_shift + (carry ? 1 : 0);
    }
    bi_norm(&r);
    return r;
}

static BigInt bi_shr_bits(const BigInt *a, int shift) {
    if (a->len == 0 || shift == 0) return *a;
    req(shift > 0, "negative right shift");
    int word_shift = shift / 32;
    int bit_shift = shift % 32;
    if (word_shift >= a->len) return bi_zero();
    BigInt r = bi_zero();
    r.neg = a->neg;
    int rem = a->len - word_shift;
    if (bit_shift == 0) {
        for (int i = 0; i < rem; ++i) r.d[i] = a->d[i + word_shift];
    } else {
        for (int i = 0; i < rem; ++i) {
            uint32_t lo = a->d[i + word_shift] >> bit_shift;
            uint32_t hi = (i + word_shift + 1 < a->len)
                              ? (a->d[i + word_shift + 1] << (32 - bit_shift))
                              : 0U;
            r.d[i] = lo | hi;
        }
    }
    r.len = rem;
    bi_norm(&r);
    return r;
}

static BigInt bi_add_abs(const BigInt *a, const BigInt *b) {
    BigInt r = bi_zero();
    int n = (a->len > b->len) ? a->len : b->len;
    uint64_t carry = 0ULL;
    for (int i = 0; i < n; ++i) {
        uint64_t av = (i < a->len) ? a->d[i] : 0ULL;
        uint64_t bv = (i < b->len) ? b->d[i] : 0ULL;
        uint64_t s = av + bv + carry;
        r.d[i] = (uint32_t)(s & 0xffffffffULL);
        carry = s >> 32;
    }
    if (carry) {
        req(n < BIGINT_LIMBS, "BigInt overflow in add");
        r.d[n++] = (uint32_t)carry;
    }
    r.len = n;
    bi_norm(&r);
    return r;
}

static BigInt bi_sub_abs(const BigInt *a, const BigInt *b) {
    /* Requires |a| >= |b| */
    BigInt r = bi_zero();
    int64_t borrow = 0;
    for (int i = 0; i < a->len; ++i) {
        int64_t av = (int64_t)a->d[i];
        int64_t bv = (i < b->len) ? (int64_t)b->d[i] : 0;
        int64_t diff = av - bv - borrow;
        if (diff < 0) {
            diff += (int64_t)1 << 32;
            borrow = 1;
        } else {
            borrow = 0;
        }
        r.d[i] = (uint32_t)diff;
    }
    req(borrow == 0, "bi_sub_abs underflow");
    r.len = a->len;
    bi_norm(&r);
    return r;
}

static BigInt bi_add(const BigInt *a, const BigInt *b) {
    if (a->len == 0) return *b;
    if (b->len == 0) return *a;
    if (a->neg == b->neg) {
        BigInt r = bi_add_abs(a, b);
        r.neg = a->neg;
        return r;
    }
    int c = bi_cmp_abs(a, b);
    if (c == 0) return bi_zero();
    if (c > 0) {
        BigInt r = bi_sub_abs(a, b);
        r.neg = a->neg;
        return r;
    } else {
        BigInt r = bi_sub_abs(b, a);
        r.neg = b->neg;
        return r;
    }
}

static BigInt bi_mul_u32(const BigInt *a, uint32_t m) {
    if (a->len == 0 || m == 0U) return bi_zero();
    BigInt r = bi_zero();
    r.neg = a->neg;
    uint64_t carry = 0ULL;
    for (int i = 0; i < a->len; ++i) {
        uint64_t prod = (uint64_t)a->d[i] * (uint64_t)m + carry;
        r.d[i] = (uint32_t)(prod & 0xffffffffULL);
        carry = prod >> 32;
    }
    r.len = a->len;
    if (carry) {
        req(r.len < BIGINT_LIMBS, "BigInt overflow in mul_u32");
        r.d[r.len++] = (uint32_t)carry;
    }
    bi_norm(&r);
    return r;
}

static void bi_add_u32_inplace(BigInt *a, uint32_t v) {
    /* Assumes a >= 0 */
    if (v == 0U) return;
    uint64_t carry = v;
    for (int i = 0; i < a->len && carry; ++i) {
        uint64_t s = (uint64_t)a->d[i] + carry;
        a->d[i] = (uint32_t)(s & 0xffffffffULL);
        carry = s >> 32;
    }
    if (carry) {
        req(a->len < BIGINT_LIMBS, "BigInt overflow in add_u32");
        a->d[a->len++] = (uint32_t)carry;
    }
}

static BigInt bi_mul(const BigInt *a, const BigInt *b) {
    if (a->len == 0 || b->len == 0) return bi_zero();
    req(a->len + b->len <= BIGINT_LIMBS, "BigInt overflow in mul");
    BigInt r = bi_zero();
    int n = a->len + b->len;
    for (int i = 0; i < n; ++i) r.d[i] = 0U;
    for (int i = 0; i < a->len; ++i) {
        uint64_t carry = 0ULL;
        uint64_t av = a->d[i];
        for (int j = 0; j < b->len; ++j) {
            uint64_t cur = (uint64_t)r.d[i + j] + av * (uint64_t)b->d[j] + carry;
            r.d[i + j] = (uint32_t)(cur & 0xffffffffULL);
            carry = cur >> 32;
        }
        int k = i + b->len;
        while (carry) {
            req(k < BIGINT_LIMBS, "BigInt overflow in mul carry");
            uint64_t cur = (uint64_t)r.d[k] + carry;
            r.d[k] = (uint32_t)(cur & 0xffffffffULL);
            carry = cur >> 32;
            k++;
        }
    }
    r.len = n;
    r.neg = (a->neg ^ b->neg);
    bi_norm(&r);
    return r;
}

static uint32_t bi_divmod_u32_abs(const BigInt *a, uint32_t dv, BigInt *q_out) {
    req(dv != 0U, "division by zero u32");
    BigInt q = bi_zero();
    if (a->len == 0) {
        if (q_out) *q_out = q;
        return 0U;
    }
    uint64_t rem = 0ULL;
    for (int i = a->len - 1; i >= 0; --i) {
        uint64_t cur = (rem << 32) | (uint64_t)a->d[i];
        q.d[i] = (uint32_t)(cur / (uint64_t)dv);
        rem = cur % (uint64_t)dv;
    }
    q.len = a->len;
    bi_norm(&q);
    if (q_out) *q_out = q;
    return (uint32_t)rem;
}

static void bi_divmod_abs(const BigInt *a, const BigInt *b, BigInt *q_out, BigInt *r_out) {
    req(b->len > 0, "BigInt division by zero");
    int cmp = bi_cmp_abs(a, b);
    if (cmp < 0) {
        if (q_out) *q_out = bi_zero();
        if (r_out) *r_out = bi_abs(*a);
        return;
    }
    if (cmp == 0) {
        if (q_out) *q_out = bi_from_u64(1ULL);
        if (r_out) *r_out = bi_zero();
        return;
    }
    if (b->len == 1) {
        BigInt q;
        uint32_t rem = bi_divmod_u32_abs(a, b->d[0], &q);
        if (q_out) *q_out = q;
        if (r_out) *r_out = bi_from_u64((uint64_t)rem);
        return;
    }

    BigInt q = bi_zero();
    BigInt r = bi_zero();
    int total_bits = bi_bitlen(a);
    int q_limbs = (total_bits + 31) / 32;
    for (int i = 0; i < q_limbs; ++i) q.d[i] = 0U;

    for (int bit = total_bits - 1; bit >= 0; --bit) {
        /* r = (r << 1) | bit_of(a, bit) */
        uint32_t carry = (a->d[bit / 32] >> (bit % 32)) & 1U;
        for (int i = 0; i < r.len; ++i) {
            uint32_t next_carry = r.d[i] >> 31;
            r.d[i] = (r.d[i] << 1) | carry;
            carry = next_carry;
        }
        if (carry) {
            req(r.len < BIGINT_LIMBS, "BigInt overflow in divmod rem");
            r.d[r.len++] = carry;
        }
        if (bi_cmp_abs(&r, b) >= 0) {
            r = bi_sub_abs(&r, b);
            q.d[bit / 32] |= (1U << (bit % 32));
        }
    }
    q.len = q_limbs;
    bi_norm(&q);
    bi_norm(&r);
    if (q_out) *q_out = q;
    if (r_out) *r_out = r;
}

static BigInt bi_gcd(const BigInt *a_in, const BigInt *b_in) {
    BigInt a = bi_abs(*a_in);
    BigInt b = bi_abs(*b_in);
    if (a.len == 0) return b;
    if (b.len == 0) return a;
    int tza = bi_ctz(&a);
    int tzb = bi_ctz(&b);
    int shift = (tza < tzb) ? tza : tzb;
    if (tza > 0) a = bi_shr_bits(&a, tza);
    if (tzb > 0) b = bi_shr_bits(&b, tzb);
    for (;;) {
        int c = bi_cmp_abs(&a, &b);
        if (c == 0) break;
        if (c > 0) {
            a = bi_sub_abs(&a, &b);
            int tz = bi_ctz(&a);
            if (tz > 0) a = bi_shr_bits(&a, tz);
        } else {
            b = bi_sub_abs(&b, &a);
            int tz = bi_ctz(&b);
            if (tz > 0) b = bi_shr_bits(&b, tz);
        }
    }
    return (shift > 0) ? bi_shl_bits(&a, shift) : a;
}

static BigInt bi_isqrt(const BigInt *x) {
    req(x->neg == 0, "isqrt of negative integer");
    if (x->len == 0) return bi_zero();
    int bl = bi_bitlen(x);
    BigInt one = bi_from_u64(1ULL);
    BigInt y = bi_shl_bits(&one, (bl + 1) / 2);
    for (;;) {
        BigInt q;
        bi_divmod_abs(x, &y, &q, NULL);
        BigInt sum = bi_add_abs(&y, &q);
        BigInt nxt = bi_shr_bits(&sum, 1);
        if (bi_cmp_abs(&nxt, &y) >= 0) break;
        y = nxt;
    }
    /* Exact post-condition: y^2 <= x < (y+1)^2 */
    BigInt y2 = bi_mul(&y, &y);
    BigInt y1 = bi_add_abs(&y, &one);
    BigInt y1_2 = bi_mul(&y1, &y1);
    req(bi_cmp_abs(&y2, x) <= 0 && bi_cmp_abs(x, &y1_2) < 0, "bi_isqrt post-condition failed");
    return y;
}

static BigInt bi_pow10(int digits) {
    BigInt r = bi_from_u64(1ULL);
    for (int i = 0; i < digits; ++i) {
        r = bi_mul_u32(&r, 10U);
    }
    return r;
}

static void bi_to_str(const BigInt *a, char *buf, size_t cap) {
    if (a->len == 0) {
        req(cap >= 2, "bi_to_str buffer too small");
        buf[0] = '0';
        buf[1] = '\0';
        return;
    }
    uint32_t chunks[256];
    int nchunks = 0;
    BigInt cur = bi_abs(*a);
    while (cur.len > 0) {
        req(nchunks < 256, "bi_to_str chunks overflow");
        BigInt nxt;
        chunks[nchunks++] = bi_divmod_u32_abs(&cur, 1000000000U, &nxt);
        cur = nxt;
    }
    size_t pos = 0;
    if (a->neg) {
        req(pos + 2 < cap, "bi_to_str cap");
        buf[pos++] = '-';
    }
    int w = snprintf(buf + pos, cap - pos, "%u", chunks[nchunks - 1]);
    req(w > 0 && (size_t)w < cap - pos, "bi_to_str snprintf");
    pos += (size_t)w;
    for (int i = nchunks - 2; i >= 0; --i) {
        w = snprintf(buf + pos, cap - pos, "%09u", chunks[i]);
        req(w == 9 && (size_t)w < cap - pos, "bi_to_str chunk snprintf");
        pos += 9;
    }
    buf[pos] = '\0';
}

static int bi_parse_unsigned_dec(const char *s, size_t n, BigInt *out) {
    if (n == 0) return 0;
    BigInt r = bi_zero();
    for (size_t i = 0; i < n; ++i) {
        if (s[i] < '0' || s[i] > '9') return 0;
        r = bi_mul_u32(&r, 10U);
        bi_add_u32_inplace(&r, (uint32_t)(s[i] - '0'));
    }
    *out = r;
    return 1;
}

/* =========================================================================
 * Exact Canonical Rational (BigRat)
 * ========================================================================= */

typedef struct {
    BigInt num;
    BigInt den; /* always > 0, gcd(|num|, den) == 1 */
} BigRat;

static BigRat qr_norm(BigInt num, BigInt den) {
    req(den.len > 0, "BigRat zero denominator");
    BigRat r;
    if (num.len == 0) {
        r.num = bi_zero();
        r.den = bi_from_u64(1ULL);
        return r;
    }
    if (den.neg) {
        num = bi_neg(num);
        den = bi_neg(den);
    }
    BigInt g = bi_gcd(&num, &den);
    if (!bi_is_one(&g)) {
        int sgn = num.neg;
        BigInt qn, qd;
        bi_divmod_abs(&num, &g, &qn, NULL);
        bi_divmod_abs(&den, &g, &qd, NULL);
        qn.neg = sgn;
        r.num = qn;
        r.den = qd;
    } else {
        r.num = num;
        r.den = den;
    }
    return r;
}

static BigRat qr_i64(int64_t p, int64_t q) {
    return qr_norm(bi_from_i64(p), bi_from_i64(q));
}

static BigRat qr_int(int64_t p) {
    BigRat r;
    r.num = bi_from_i64(p);
    r.den = bi_from_u64(1ULL);
    return r;
}

static BigRat qr_zero(void) { return qr_int(0); }
static BigRat qr_one(void) { return qr_int(1); }

static BigRat qr_pow2_inv(int exp2) {
    BigRat r;
    BigInt one = bi_from_u64(1ULL);
    r.num = one;
    r.den = bi_shl_bits(&one, exp2);
    return r;
}

static BigRat qr_neg(BigRat a) {
    a.num = bi_neg(a.num);
    return a;
}

static BigRat qr_abs(BigRat a) {
    a.num = bi_abs(a.num);
    return a;
}

static int qr_is_zero(const BigRat *a) { return bi_is_zero(&a->num); }

static int qr_cmp(const BigRat *a, const BigRat *b) {
    if (a->num.len == 0 && b->num.len == 0) return 0;
    if (a->num.len == 0) return b->num.neg ? 1 : -1;
    if (b->num.len == 0) return a->num.neg ? -1 : 1;
    if (a->num.neg != b->num.neg) return a->num.neg ? -1 : 1;
    BigInt lhs = bi_mul(&a->num, &b->den);
    BigInt rhs = bi_mul(&b->num, &a->den);
    return bi_cmp(&lhs, &rhs);
}

static int qr_eq(const BigRat *a, const BigRat *b) {
    return a->num.neg == b->num.neg &&
           bi_cmp_abs(&a->num, &b->num) == 0 &&
           bi_cmp_abs(&a->den, &b->den) == 0;
}

static BigRat qr_min(BigRat a, BigRat b) { return (qr_cmp(&a, &b) <= 0) ? a : b; }
static BigRat qr_max(BigRat a, BigRat b) { return (qr_cmp(&a, &b) >= 0) ? a : b; }

static BigRat qr_add(const BigRat *a, const BigRat *b) {
    if (qr_is_zero(a)) return *b;
    if (qr_is_zero(b)) return *a;
    BigInt g = bi_gcd(&a->den, &b->den);
    if (bi_is_one(&g)) {
        BigInt t1 = bi_mul(&a->num, &b->den);
        BigInt t2 = bi_mul(&b->num, &a->den);
        BigInt num = bi_add(&t1, &t2);
        if (num.len == 0) return qr_zero();
        BigRat r;
        r.num = num;
        r.den = bi_mul(&a->den, &b->den);
        return r;
    }
    BigInt da, db;
    bi_divmod_abs(&a->den, &g, &da, NULL);
    bi_divmod_abs(&b->den, &g, &db, NULL);
    BigInt t1 = bi_mul(&a->num, &db);
    BigInt t2 = bi_mul(&b->num, &da);
    BigInt num = bi_add(&t1, &t2);
    if (num.len == 0) return qr_zero();
    BigInt g2 = bi_gcd(&num, &g);
    BigInt den = bi_mul(&a->den, &db);
    if (!bi_is_one(&g2)) {
        int sgn = num.neg;
        BigInt qn, qd;
        bi_divmod_abs(&num, &g2, &qn, NULL);
        bi_divmod_abs(&den, &g2, &qd, NULL);
        qn.neg = sgn;
        num = qn;
        den = qd;
    }
    BigRat r;
    r.num = num;
    r.den = den;
    return r;
}

static BigRat qr_sub(const BigRat *a, const BigRat *b) {
    BigRat nb = qr_neg(*b);
    return qr_add(a, &nb);
}

static BigRat qr_mul(const BigRat *a, const BigRat *b) {
    if (qr_is_zero(a) || qr_is_zero(b)) return qr_zero();
    BigInt g1 = bi_gcd(&a->num, &b->den);
    BigInt g2 = bi_gcd(&b->num, &a->den);
    BigInt an = a->num, bd = b->den, bn = b->num, ad = a->den;
    if (!bi_is_one(&g1)) {
        int s = an.neg;
        bi_divmod_abs(&an, &g1, &an, NULL);
        an.neg = s;
        bi_divmod_abs(&bd, &g1, &bd, NULL);
    }
    if (!bi_is_one(&g2)) {
        int s = bn.neg;
        bi_divmod_abs(&bn, &g2, &bn, NULL);
        bn.neg = s;
        bi_divmod_abs(&ad, &g2, &ad, NULL);
    }
    BigRat r;
    r.num = bi_mul(&an, &bn);
    r.den = bi_mul(&ad, &bd);
    return r;
}

static BigRat qr_div(const BigRat *a, const BigRat *b) {
    req(!qr_is_zero(b), "BigRat division by zero");
    BigRat inv;
    inv.num = b->den;
    inv.den = bi_abs(b->num);
    if (b->num.neg) inv.num = bi_neg(inv.num);
    return qr_mul(a, &inv);
}

static BigRat qr_half(const BigRat *a) {
    BigRat two = qr_int(2);
    return qr_div(a, &two);
}

static BigRat qr_round_dyadic_half_up(const BigRat *x, int exp2) {
    BigInt ap = bi_abs(x->num);
    BigInt shifted = bi_shl_bits(&ap, exp2 + 1);
    BigInt numer = bi_add_abs(&shifted, &x->den);
    BigInt denom = bi_shl_bits(&x->den, 1);
    BigInt n;
    bi_divmod_abs(&numer, &denom, &n, NULL);
    if (x->num.neg && n.len > 0) n.neg = 1;
    BigInt one = bi_from_u64(1ULL);
    BigInt s = bi_shl_bits(&one, exp2);
    return qr_norm(n, s);
}

static int qr_parse_strict(const char *tok, BigRat *out) {
    if (!tok || tok[0] == '\0') return 0;
    const char *slash = strchr(tok, '/');
    const char *num_start = tok;
    size_t num_len = slash ? (size_t)(slash - tok) : strlen(tok);
    int neg = 0;
    if (num_len > 0 && num_start[0] == '-') {
        neg = 1;
        num_start++;
        num_len--;
    }
    BigInt num, den;
    if (!bi_parse_unsigned_dec(num_start, num_len, &num)) return 0;
    if (neg && num.len > 0) num.neg = 1;
    if (slash) {
        const char *den_start = slash + 1;
        size_t den_len = strlen(den_start);
        if (strchr(den_start, '/') != NULL) return 0;
        if (!bi_parse_unsigned_dec(den_start, den_len, &den)) return 0;
        if (den.len == 0) return 0;
    } else {
        den = bi_from_u64(1ULL);
    }
    *out = qr_norm(num, den);
    return 1;
}

static void qr_fmt_q(const BigRat *x, char *buf, size_t cap) {
    if (bi_is_one(&x->den)) {
        bi_to_str(&x->num, buf, cap);
        return;
    }
    char nb[2048], db[2048];
    bi_to_str(&x->num, nb, sizeof(nb));
    bi_to_str(&x->den, db, sizeof(db));
    int w = snprintf(buf, cap, "%s/%s", nb, db);
    req(w > 0 && (size_t)w < cap, "qr_fmt_q overflow");
}

static void qr_fmt_dec_dir(const BigRat *x, int digits, int is_ceil, char *buf, size_t cap) {
    BigRat val = is_ceil ? qr_neg(*x) : *x;
    BigInt scale = bi_pow10(digits);
    BigInt scaled = bi_mul(&val.num, &scale);
    BigInt q_abs, r_abs;
    bi_divmod_abs(&scaled, &val.den, &q_abs, &r_abs);
    BigInt q = q_abs;
    if (scaled.neg) {
        if (r_abs.len > 0) {
            bi_add_u32_inplace(&q, 1U);
        }
        if (q.len > 0) q.neg = 1;
    }
    if (is_ceil) {
        q = bi_neg(q);
    }
    int neg = q.neg;
    BigInt aq = bi_abs(q);
    BigInt whole, frac;
    bi_divmod_abs(&aq, &scale, &whole, &frac);
    char wb[1024], fb[128];
    bi_to_str(&whole, wb, sizeof(wb));
    bi_to_str(&frac, fb, sizeof(fb));
    size_t flen = strlen(fb);
    req((int)flen <= digits, "qr_fmt_dec frac len");
    size_t pos = 0;
    if (neg) {
        req(pos + 2 < cap, "dec cap");
        buf[pos++] = '-';
    }
    int w = snprintf(buf + pos, cap - pos, "%s.", wb);
    req(w > 0 && (size_t)w < cap - pos, "dec whole cap");
    pos += (size_t)w;
    int pad = digits - (int)flen;
    req(pos + (size_t)digits + 1 < cap, "dec frac cap");
    for (int i = 0; i < pad; ++i) buf[pos++] = '0';
    memcpy(buf + pos, fb, flen);
    pos += flen;
    buf[pos] = '\0';
}

/* =========================================================================
 * Exact Rational Closed Interval (QI)
 * ========================================================================= */

typedef struct {
    BigRat lo;
    BigRat hi;
} QI;

static QI qi_make(BigRat lo, BigRat hi) {
    req(qr_cmp(&lo, &hi) <= 0, "reversed interval");
    QI iv;
    iv.lo = lo;
    iv.hi = hi;
    return iv;
}

static QI qi_const(BigRat x) {
    QI iv;
    iv.lo = x;
    iv.hi = x;
    return iv;
}

static BigRat qi_mid(const QI *a) {
    BigRat s = qr_add(&a->lo, &a->hi);
    return qr_half(&s);
}

static BigRat qi_half_width(const QI *a) {
    BigRat d = qr_sub(&a->hi, &a->lo);
    return qr_half(&d);
}

static QI qi_add(const QI *a, const QI *b) {
    return qi_make(qr_add(&a->lo, &b->lo), qr_add(&a->hi, &b->hi));
}

static QI qi_sub(const QI *a, const QI *b) {
    return qi_make(qr_sub(&a->lo, &b->hi), qr_sub(&a->hi, &b->lo));
}

static QI qi_mul(const QI *a, const QI *b) {
    BigRat p0 = qr_mul(&a->lo, &b->lo);
    BigRat p1 = qr_mul(&a->lo, &b->hi);
    BigRat p2 = qr_mul(&a->hi, &b->lo);
    BigRat p3 = qr_mul(&a->hi, &b->hi);
    BigRat lo = qr_min(qr_min(p0, p1), qr_min(p2, p3));
    BigRat hi = qr_max(qr_max(p0, p1), qr_max(p2, p3));
    return qi_make(lo, hi);
}

static QI qi_div(const QI *a, const QI *b) {
    BigRat z = qr_zero();
    req(qr_cmp(&b->lo, &z) > 0 || qr_cmp(&b->hi, &z) < 0, "interval division by zero");
    BigRat one = qr_one();
    QI inv = qi_make(qr_div(&one, &b->hi), qr_div(&one, &b->lo));
    return qi_mul(a, &inv);
}

static QI qi_min(const QI *a, const QI *b) {
    return qi_make(qr_min(a->lo, b->lo), qr_min(a->hi, b->hi));
}

static QI qi_max(const QI *a, const QI *b) {
    return qi_make(qr_max(a->lo, b->lo), qr_max(a->hi, b->hi));
}

static QI qi_clamp(const QI *x, BigRat lo, BigRat hi) {
    QI clo = qi_const(lo);
    QI chi = qi_const(hi);
    QI mn = qi_min(x, &chi);
    return qi_max(&clo, &mn);
}

static QI isqrt_bracket(const BigRat *z, int scale_exp2, int *exact_sq_out) {
    BigRat zero = qr_zero();
    req(qr_cmp(z, &zero) >= 0, "negative radicand");
    if (qr_is_zero(z)) {
        if (exact_sq_out) *exact_sq_out = 1;
        return qi_const(zero);
    }
    BigInt an = bi_isqrt(&z->num);
    BigInt ad = bi_isqrt(&z->den);
    BigInt an2 = bi_mul(&an, &an);
    BigInt ad2 = bi_mul(&ad, &ad);
    if (bi_cmp_abs(&an2, &z->num) == 0 && bi_cmp_abs(&ad2, &z->den) == 0) {
        if (exact_sq_out) *exact_sq_out = 1;
        return qi_const(qr_norm(an, ad));
    }
    BigInt one = bi_from_u64(1ULL);
    BigInt scale = bi_shl_bits(&one, scale_exp2);
    BigInt scaled_num = bi_shl_bits(&z->num, 2 * scale_exp2);
    BigInt q_div;
    bi_divmod_abs(&scaled_num, &z->den, &q_div, NULL);
    BigInt n = bi_isqrt(&q_div);
    BigInt n1 = bi_add_abs(&n, &one);
    BigInt n2 = bi_mul(&n, &n);
    BigInt n1_2 = bi_mul(&n1, &n1);
    BigInt lhs = bi_mul(&z->den, &n2);
    BigInt rhs = bi_mul(&z->den, &n1_2);
    req(bi_cmp_abs(&lhs, &scaled_num) < 0 && bi_cmp_abs(&scaled_num, &rhs) < 0,
        "isqrt bracket post-condition failed");
    if (exact_sq_out) *exact_sq_out = 0;
    return qi_make(qr_norm(n, scale), qr_norm(n1, scale));
}

/* =========================================================================
 * 4x4 Linear Algebra & Row-Lipschitz Krawczyk Operator
 * ========================================================================= */

static void mat_inv_exact_4(BigRat mat[4][4], BigRat inv_out[4][4]) {
    BigRat aug[4][8];
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) {
            aug[i][j] = mat[i][j];
            aug[i][j + 4] = (i == j) ? qr_one() : qr_zero();
        }
    }
    for (int col = 0; col < 4; ++col) {
        int piv = -1;
        for (int r = col; r < 4; ++r) {
            if (!qr_is_zero(&aug[r][col])) {
                piv = r;
                break;
            }
        }
        req(piv != -1, "singular Jacobian matrix");
        if (piv != col) {
            for (int j = 0; j < 8; ++j) {
                BigRat tmp = aug[col][j];
                aug[col][j] = aug[piv][j];
                aug[piv][j] = tmp;
            }
        }
        BigRat pv = aug[col][col];
        for (int j = 0; j < 8; ++j) {
            aug[col][j] = qr_div(&aug[col][j], &pv);
        }
        for (int r = 0; r < 4; ++r) {
            if (r != col && !qr_is_zero(&aug[r][col])) {
                BigRat fac = aug[r][col];
                for (int j = 0; j < 8; ++j) {
                    BigRat prod = qr_mul(&fac, &aug[col][j]);
                    aug[r][j] = qr_sub(&aug[r][j], &prod);
                }
            }
        }
    }
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) {
            inv_out[i][j] = aug[i][j + 4];
        }
    }
}

static void build_preconditioner_4(BigRat J[4][4], int exp2, BigRat Y_out[4][4]) {
    BigRat inv[4][4];
    mat_inv_exact_4(J, inv);
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) {
            Y_out[i][j] = qr_round_dyadic_half_up(&inv[i][j], exp2);
        }
    }
}

static BigRat inf_norm_I_minus_YJ_4(BigRat Y[4][4], BigRat J[4][4]) {
    BigRat best = qr_zero();
    BigRat one = qr_one();
    for (int i = 0; i < 4; ++i) {
        BigRat row_sum = qr_zero();
        for (int j = 0; j < 4; ++j) {
            BigRat yj = qr_zero();
            for (int k = 0; k < 4; ++k) {
                BigRat p = qr_mul(&Y[i][k], &J[k][j]);
                yj = qr_add(&yj, &p);
            }
            BigRat d = (i == j) ? qr_sub(&one, &yj) : qr_neg(yj);
            BigRat ad = qr_abs(d);
            row_sum = qr_add(&row_sum, &ad);
        }
        if (qr_cmp(&row_sum, &best) > 0) best = row_sum;
    }
    return best;
}

typedef struct {
    int certified;
    BigRat kappa_max;
    BigRat rho_over_r_max;
    BigRat alpha[4];
    BigRat kappa[4];
    BigRat rho[4];
    QI enclosure[4];
} KrawczykCert;

static KrawczykCert check_row_lipschitz_krawczyk_4(
    const BigRat u0[4],
    const BigRat *r,
    const BigRat F0[4],
    BigRat J0[4][4],
    BigRat Y[4][4],
    const BigRat w[4],
    const BigRat q[4],
    const BigRat eta[4]
) {
    BigRat zero = qr_zero();
    BigRat one = qr_one();
    BigRat two = qr_int(2);
    req(qr_cmp(r, &zero) > 0, "box radius must be positive");
    for (int k = 0; k < 4; ++k) {
        req(qr_cmp(&w[k], &zero) >= 0 && qr_cmp(&q[k], &zero) >= 0 && qr_cmp(&eta[k], &zero) >= 0,
            "negative bound constant");
        BigRat tq = qr_mul(&two, &q[k]);
        req(qr_cmp(&tq, &w[k]) >= 0, "quadratic remainder bound q_k < w_k/2 violates MVT");
    }

    KrawczykCert kc;
    BigRat r2 = qr_mul(r, r);
    BigRat kappa_max = qr_zero();
    BigRat rho_max = qr_zero();

    for (int i = 0; i < 4; ++i) {
        BigRat alpha_i = qr_zero();
        for (int j = 0; j < 4; ++j) {
            BigRat yj = qr_zero();
            for (int k = 0; k < 4; ++k) {
                BigRat p = qr_mul(&Y[i][k], &J0[k][j]);
                yj = qr_add(&yj, &p);
            }
            BigRat diff = (i == j) ? qr_sub(&one, &yj) : qr_neg(yj);
            BigRat ad = qr_abs(diff);
            alpha_i = qr_add(&alpha_i, &ad);
        }
        BigRat yw_sum = qr_zero();
        BigRat yq_sum = qr_zero();
        BigRat yeta_sum = qr_zero();
        BigRat yf = qr_zero();
        for (int k = 0; k < 4; ++k) {
            BigRat ay = qr_abs(Y[i][k]);
            BigRat pw = qr_mul(&ay, &w[k]);
            BigRat pq = qr_mul(&ay, &q[k]);
            BigRat pe = qr_mul(&ay, &eta[k]);
            BigRat pf = qr_mul(&Y[i][k], &F0[k]);
            yw_sum = qr_add(&yw_sum, &pw);
            yq_sum = qr_add(&yq_sum, &pq);
            yeta_sum = qr_add(&yeta_sum, &pe);
            yf = qr_add(&yf, &pf);
        }
        BigRat yf_i = qr_abs(yf);
        BigRat r_yw = qr_mul(r, &yw_sum);
        BigRat kappa_i = qr_add(&alpha_i, &r_yw);

        BigRat a_r = qr_mul(&alpha_i, r);
        BigRat r2_yq = qr_mul(&r2, &yq_sum);
        BigRat rho_i = qr_add(&yf_i, &yeta_sum);
        rho_i = qr_add(&rho_i, &a_r);
        rho_i = qr_add(&rho_i, &r2_yq);

        kc.alpha[i] = alpha_i;
        kc.kappa[i] = kappa_i;
        kc.rho[i] = rho_i;
        kc.enclosure[i] = qi_make(qr_sub(&u0[i], &rho_i), qr_add(&u0[i], &rho_i));
        if (i == 0 || qr_cmp(&kappa_i, &kappa_max) > 0) kappa_max = kappa_i;
        if (i == 0 || qr_cmp(&rho_i, &rho_max) > 0) rho_max = rho_i;
    }

    kc.kappa_max = kappa_max;
    kc.rho_over_r_max = qr_div(&rho_max, r);
    kc.certified = (qr_cmp(&kappa_max, &one) < 0) && (qr_cmp(&rho_max, r) < 0);
    return kc;
}

/* =========================================================================
 * ACI 440.2R-17 CFRP Flexure Model & Exact 4D Lift
 * ========================================================================= */

typedef enum { MODE_DEBONDING = 0, MODE_CRUSHING = 1 } ModeBranch;
typedef enum { TS_YIELD = 0, TS_ELASTIC = 1 } TsBranch;
typedef enum { CS_NONE = 0, CS_YIELD_COMP = 1, CS_ELASTIC = 2, CS_YIELD_TENS = 3 } CsBranch;
typedef enum { CAP_RAW = 0, CAP_CAPPED = 1, CAP_BOUNDARY = 2 } CapStatus;
typedef enum {
    KINK_NONE = 0,
    KINK_DEBOND_CRUSH = 1,
    KINK_TENSION_STEEL_YIELD = 2,
    KINK_COMP_STEEL_YIELD = 3,
    KINK_FRP_RUPTURE_CAP = 4
} KinkType;
typedef enum { DUCT_TENSION = 0, DUCT_COMPRESSION = 1, DUCT_TRANSITION = 2, DUCT_BOUNDARY = 3 } Ductility;

static const char *ts_str(TsBranch b) {
    return (b == TS_YIELD) ? "ts_yield" : "ts_elastic";
}

static const char *cs_str(CsBranch b) {
    switch (b) {
        case CS_NONE: return "cs_none";
        case CS_YIELD_COMP: return "cs_yield_comp";
        case CS_ELASTIC: return "cs_elastic";
        case CS_YIELD_TENS: return "cs_yield_tens";
    }
    die("invalid cs_branch");
    return "";
}

static const char *kink_str(KinkType k) {
    switch (k) {
        case KINK_NONE: return "NONE";
        case KINK_DEBOND_CRUSH: return "KINK_DEBOND_CRUSH";
        case KINK_TENSION_STEEL_YIELD: return "KINK_TENSION_STEEL_YIELD";
        case KINK_COMP_STEEL_YIELD: return "KINK_COMP_STEEL_YIELD";
        case KINK_FRP_RUPTURE_CAP: return "KINK_FRP_RUPTURE_CAP";
    }
    die("invalid kink type");
    return "";
}

static const char *duct_str(Ductility d) {
    switch (d) {
        case DUCT_TENSION: return "tension";
        case DUCT_COMPRESSION: return "compression";
        case DUCT_TRANSITION: return "transition";
        case DUCT_BOUNDARY: return "boundary";
    }
    die("invalid ductility");
    return "";
}

typedef struct {
    const char *name;
    BigRat b, d, dp, df, h;
    BigRat As, As_p, fy, Es;
    BigRat fc, Ec, ebi;
    int n_plies;
    BigRat tf, wf, Ef, CE, efu_star, ffu_star;
} SectionSpec;

typedef struct {
    BigRat Af, ecp, P0, F_ref, delta, delta_p;
    BigRat ey, ey_bar, ebi_bar;
    QI efd_raw;
    int efd_exact_sq;
    BigRat efd_cap;
    QI efd_lim;
    CapStatus cap_status;
    QI L0;
} DerivedMaterial;

static BigRat c_ecu(void) { return qr_i64(3, 1000); }
static BigRat c_tension_lim(void) { return qr_i64(5, 1000); }
static BigRat c_psi_f(void) { return qr_i64(17, 20); }
static BigRat c_phi_comp(void) { return qr_i64(13, 20); }
static BigRat c_cap_factor(void) { return qr_i64(9, 10); }
static BigRat c_debond_coeff(void) { return qr_i64(83, 1000); }

static DerivedMaterial derive_material(const SectionSpec *s) {
    BigRat zero = qr_zero();
    BigRat one = qr_one();
    BigRat ecu = c_ecu();
    BigRat tlim = c_tension_lim();

    req(qr_cmp(&s->b, &zero) > 0 && qr_cmp(&s->d, &zero) > 0 &&
        qr_cmp(&s->df, &s->d) > 0 && qr_cmp(&s->h, &s->df) >= 0, "invalid geometry");
    req(qr_cmp(&s->As, &zero) > 0 && qr_cmp(&s->As_p, &zero) >= 0 &&
        qr_cmp(&s->fy, &zero) > 0 && qr_cmp(&s->Es, &zero) > 0, "invalid steel");
    if (qr_cmp(&s->As_p, &zero) > 0) {
        req(qr_cmp(&s->dp, &zero) > 0 && qr_cmp(&s->dp, &s->d) < 0, "invalid dp");
    }
    req(qr_cmp(&s->fc, &zero) > 0 && qr_cmp(&s->Ec, &zero) > 0 &&
        qr_cmp(&s->ebi, &zero) >= 0, "invalid concrete/ebi");
    req(s->n_plies >= 1 && qr_cmp(&s->tf, &zero) > 0 && qr_cmp(&s->wf, &zero) > 0 &&
        qr_cmp(&s->wf, &s->b) <= 0, "invalid FRP geom");
    req(qr_cmp(&s->Ef, &zero) > 0 && qr_cmp(&s->CE, &zero) > 0 && qr_cmp(&s->CE, &one) <= 0 &&
        qr_cmp(&s->efu_star, &zero) > 0 && qr_cmp(&s->ffu_star, &zero) > 0, "invalid FRP mat");

    DerivedMaterial m;
    m.ey = qr_div(&s->fy, &s->Es);
    req(qr_cmp(&m.ey, &tlim) < 0, "yield strain must be < 0.005");

    BigRat np = qr_int(s->n_plies);
    BigRat t1 = qr_mul(&np, &s->tf);
    m.Af = qr_mul(&t1, &s->wf);

    BigRat c17_10 = qr_i64(17, 10);
    BigRat fc17 = qr_mul(&c17_10, &s->fc);
    m.ecp = qr_div(&fc17, &s->Ec);
    m.P0 = qr_div(&m.ecp, &ecu);

    BigRat bfc = qr_mul(&s->b, &s->fc);
    m.F_ref = qr_mul(&bfc, &s->df);
    m.delta = qr_div(&s->d, &s->df);
    m.delta_p = qr_div(&s->dp, &s->df);
    m.ey_bar = qr_div(&m.ey, &ecu);
    m.ebi_bar = qr_div(&s->ebi, &ecu);

    BigRat den_rad = qr_mul(&np, &s->Ef);
    den_rad = qr_mul(&den_rad, &s->tf);
    BigRat radicand = qr_div(&s->fc, &den_rad);
    QI rt = isqrt_bracket(&radicand, SQRT_SCALE_EXP2, &m.efd_exact_sq);
    BigRat dc = c_debond_coeff();
    m.efd_raw = qi_make(qr_mul(&dc, &rt.lo), qr_mul(&dc, &rt.hi));

    BigRat cf = c_cap_factor();
    BigRat cce = qr_mul(&cf, &s->CE);
    m.efd_cap = qr_mul(&cce, &s->efu_star);
    QI cap_i = qi_const(m.efd_cap);
    m.efd_lim = qi_min(&m.efd_raw, &cap_i);

    if (qr_cmp(&m.efd_raw.hi, &m.efd_cap) < 0) {
        m.cap_status = CAP_RAW;
    } else if (qr_cmp(&m.efd_raw.lo, &m.efd_cap) > 0) {
        m.cap_status = CAP_CAPPED;
    } else {
        m.cap_status = CAP_BOUNDARY;
    }

    BigRat l0_lo = qr_add(&m.efd_lim.lo, &s->ebi);
    BigRat l0_hi = qr_add(&m.efd_lim.hi, &s->ebi);
    m.L0 = qi_make(qr_div(&l0_lo, &ecu), qr_div(&l0_hi, &ecu));

    /* Exact global concrete compression slope monotonicity check */
    BigRat R = qr_div(&ecu, &m.ecp);
    BigRat three = qr_int(3);
    BigRat two = qr_int(2);
    BigRat y_min = qr_add(&m.efd_lim.lo, &s->ebi);
    BigRat R_div_3 = qr_div(&R, &three);
    BigRat twoR_div_3 = qr_mul(&two, &R_div_3);
    BigRat t_a = qr_sub(&one, &R_div_3);
    BigRat t_b = qr_sub(&one, &twoR_div_3);
    BigRat min_tb = qr_min(zero, t_b);
    BigRat ecu_y = qr_div(&ecu, &y_min);
    BigRat fac = qr_add(&one, &ecu_y);
    BigRat prod = qr_mul(&min_tb, &fac);
    BigRat mono_lb = qr_add(&t_a, &prod);
    req(qr_cmp(&y_min, &zero) > 0 && qr_cmp(&mono_lb, &zero) > 0 && qr_cmp(&R, &three) < 0,
        "global monotonicity bound failed");
    return m;
}

static BigRat force_balance_1d_point(
    const SectionSpec *s, const DerivedMaterial *m, const BigRat *c, const BigRat *efd_val
) {
    BigRat ecu = c_ecu();
    BigRat one = qr_one();
    BigRat three = qr_int(3);
    BigRat zero = qr_zero();

    BigRat curv_crush = qr_div(&ecu, c);
    BigRat df_c = qr_sub(&s->df, c);
    BigRat num_deb = qr_add(efd_val, &s->ebi);
    BigRat curv_deb = qr_div(&num_deb, &df_c);
    BigRat curv = qr_min(curv_crush, curv_deb);

    BigRat ec = qr_mul(&curv, c);
    BigRat r_c = qr_div(&ec, &m->ecp);
    BigRat r3 = qr_div(&r_c, &three);
    BigRat omr3 = qr_sub(&one, &r3);
    BigRat bfc = qr_mul(&s->b, &s->fc);
    BigRat C = qr_mul(&bfc, c);
    C = qr_mul(&C, &r_c);
    C = qr_mul(&C, &omr3);

    BigRat d_c = qr_sub(&s->d, c);
    BigRat es = qr_mul(&curv, &d_c);
    BigRat es_E = qr_mul(&s->Es, &es);
    BigRat nfy = qr_neg(s->fy);
    BigRat fs = qr_max(nfy, qr_min(s->fy, es_E));
    BigRat Ts = qr_mul(&s->As, &fs);

    BigRat Cs = zero;
    if (qr_cmp(&s->As_p, &zero) > 0) {
        BigRat c_dp = qr_sub(c, &s->dp);
        BigRat esp = qr_mul(&curv, &c_dp);
        BigRat esp_E = qr_mul(&s->Es, &esp);
        BigRat fsp = qr_max(nfy, qr_min(s->fy, esp_E));
        Cs = qr_mul(&s->As_p, &fsp);
    }

    BigRat curv_dfc = qr_mul(&curv, &df_c);
    BigRat efe = qr_sub(&curv_dfc, &s->ebi);
    BigRat af_ef = qr_mul(&m->Af, &s->Ef);
    BigRat Tf = qr_mul(&af_ef, &efe);

    BigRat res = qr_add(&C, &Cs);
    res = qr_sub(&res, &Ts);
    res = qr_sub(&res, &Tf);
    return res;
}

static QI force_balance_1d_interval(
    const SectionSpec *s, const DerivedMaterial *m, const BigRat *c
) {
    BigRat ecu = c_ecu();
    BigRat zero = qr_zero();
    BigRat three_half = qr_i64(3, 2);
    BigRat three_qtr = qr_i64(3, 4);
    BigRat three = qr_int(3);

    QI c_i = qi_const(*c);
    QI df_c = qi_const(qr_sub(&s->df, c));
    QI curv_crush = qi_const(qr_div(&ecu, c));
    QI ebi_i = qi_const(s->ebi);
    QI num_deb = qi_add(&m->efd_lim, &ebi_i);
    QI curv_deb = qi_div(&num_deb, &df_c);
    QI curv = qi_min(&curv_crush, &curv_deb);

    QI ec = qi_mul(&curv, &c_i);
    QI ecp_i = qi_const(m->ecp);
    QI r_c = qi_div(&ec, &ecp_i);

    BigRat t_lo = qr_sub(&r_c.lo, &three_half);
    BigRat t_hi = qr_sub(&r_c.hi, &three_half);
    BigRat t_lo2 = qr_mul(&t_lo, &t_lo);
    BigRat t_hi2 = qr_mul(&t_hi, &t_hi);
    QI t2;
    if (qr_cmp(&t_lo, &zero) <= 0 && qr_cmp(&zero, &t_hi) <= 0) {
        t2 = qi_make(zero, qr_max(t_lo2, t_hi2));
    } else {
        t2 = qi_make(qr_min(t_lo2, t_hi2), qr_max(t_lo2, t_hi2));
    }
    QI q34 = qi_const(three_qtr);
    QI q3 = qi_const(three);
    QI t2_3 = qi_div(&t2, &q3);
    QI block = qi_sub(&q34, &t2_3);
    BigRat bfc = qr_mul(&s->b, &s->fc);
    BigRat bfcc = qr_mul(&bfc, c);
    QI bfcc_i = qi_const(bfcc);
    QI C = qi_mul(&bfcc_i, &block);

    QI d_c = qi_const(qr_sub(&s->d, c));
    QI es = qi_mul(&curv, &d_c);
    QI Es_i = qi_const(s->Es);
    QI es_E = qi_mul(&es, &Es_i);
    BigRat nfy = qr_neg(s->fy);
    QI fs = qi_clamp(&es_E, nfy, s->fy);
    QI As_i = qi_const(s->As);
    QI Ts = qi_mul(&As_i, &fs);

    QI Cs = qi_const(zero);
    if (qr_cmp(&s->As_p, &zero) > 0) {
        QI c_dp = qi_const(qr_sub(c, &s->dp));
        QI esp = qi_mul(&curv, &c_dp);
        QI esp_E = qi_mul(&esp, &Es_i);
        QI fsp = qi_clamp(&esp_E, nfy, s->fy);
        QI Asp_i = qi_const(s->As_p);
        Cs = qi_mul(&Asp_i, &fsp);
    }

    QI curv_dfc = qi_mul(&curv, &df_c);
    QI efe = qi_sub(&curv_dfc, &ebi_i);
    QI af_ef = qi_const(qr_mul(&m->Af, &s->Ef));
    QI Tf = qi_mul(&af_ef, &efe);

    QI res = qi_add(&C, &Cs);
    res = qi_sub(&res, &Ts);
    res = qi_sub(&res, &Tf);
    return res;
}

static BigRat seed_neutral_axis(const SectionSpec *s, const DerivedMaterial *m) {
    BigRat efd_mid = qi_mid(&m->efd_lim);
    BigRat lo = qr_zero();
    BigRat hi = s->d;
    BigRat zero = qr_zero();
    for (int step = 0; step < BISECT_STEPS; ++step) {
        BigRat sum = qr_add(&lo, &hi);
        BigRat mid = qr_half(&sum);
        BigRat g = force_balance_1d_point(s, m, &mid, &efd_mid);
        int cmp = qr_cmp(&g, &zero);
        if (cmp == 0) return mid;
        if (cmp > 0) hi = mid;
        else lo = mid;
    }
    BigRat sum = qr_add(&lo, &hi);
    return qr_half(&sum);
}

static void state_from_c(
    const SectionSpec *s, const DerivedMaterial *m,
    const BigRat *c, const BigRat *efd_val, BigRat u_out[4]
) {
    BigRat ecu = c_ecu();
    BigRat one = qr_one();
    BigRat three = qr_int(3);
    BigRat curv_crush = qr_div(&ecu, c);
    BigRat df_c = qr_sub(&s->df, c);
    BigRat num_deb = qr_add(efd_val, &s->ebi);
    BigRat curv_deb = qr_div(&num_deb, &df_c);
    BigRat curv = qr_min(curv_crush, curv_deb);

    u_out[0] = qr_div(c, &s->df);
    BigRat cdf = qr_mul(&curv, &s->df);
    u_out[1] = qr_div(&cdf, &ecu);
    BigRat cc = qr_mul(&curv, c);
    u_out[2] = qr_div(&cc, &ecu);
    BigRat rc = qr_div(&u_out[2], &m->P0);
    BigRat rc3 = qr_div(&rc, &three);
    BigRat om = qr_sub(&one, &rc3);
    u_out[3] = qr_mul(&rc, &om);
}

static void eval_4d_system(
    const SectionSpec *s, const DerivedMaterial *m, const BigRat u[4],
    ModeBranch mode_b, TsBranch ts_b, CsBranch cs_b, const BigRat *L0_val,
    BigRat F[4], BigRat J[4][4], BigRat w[4], BigRat q[4], BigRat eta[4]
) {
    BigRat zero = qr_zero();
    BigRat one = qr_one();
    BigRat neg_one = qr_int(-1);
    BigRat two = qr_int(2);
    BigRat three = qr_int(3);
    BigRat ecu = c_ecu();

    BigRat t_ts = qr_mul(&s->As, &s->Es);
    t_ts = qr_mul(&t_ts, &ecu);
    BigRat k_ts = qr_div(&t_ts, &m->F_ref);

    BigRat t_cs = qr_mul(&s->As_p, &s->Es);
    t_cs = qr_mul(&t_cs, &ecu);
    BigRat k_cs = qr_div(&t_cs, &m->F_ref);

    BigRat t_tf = qr_mul(&m->Af, &s->Ef);
    t_tf = qr_mul(&t_tf, &ecu);
    BigRat k_tf = qr_div(&t_tf, &m->F_ref);

    BigRat l0_hw = qi_half_width(&m->L0);

    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) J[i][j] = zero;
    }

    /* Equation 0 */
    if (mode_b == MODE_CRUSHING) {
        F[0] = qr_sub(&u[2], &one);
        J[0][2] = one;
        eta[0] = zero;
    } else {
        BigRat d12 = qr_sub(&u[1], &u[2]);
        F[0] = qr_sub(&d12, L0_val);
        J[0][1] = one;
        J[0][2] = neg_one;
        eta[0] = l0_hw;
    }

    /* Equation 1 */
    BigRat u0u1 = qr_mul(&u[0], &u[1]);
    F[1] = qr_sub(&u0u1, &u[2]);
    J[1][0] = u[1];
    J[1][1] = u[0];
    J[1][2] = neg_one;

    /* Equation 2 */
    BigRat invP = qr_div(&one, &m->P0);
    BigRat P02 = qr_mul(&m->P0, &m->P0);
    BigRat t3P2 = qr_mul(&three, &P02);
    BigRat inv3P2 = qr_div(&one, &t3P2);
    BigRat u2_invP = qr_mul(&u[2], &invP);
    BigRat u2_sq = qr_mul(&u[2], &u[2]);
    BigRat u2_q = qr_mul(&u2_sq, &inv3P2);
    F[2] = qr_sub(&u[3], &u2_invP);
    F[2] = qr_add(&F[2], &u2_q);
    BigRat ninvP = qr_neg(invP);
    BigRat two_u2 = qr_mul(&two, &u[2]);
    BigRat d_u2 = qr_mul(&two_u2, &inv3P2);
    J[2][2] = qr_add(&ninvP, &d_u2);
    J[2][3] = one;

    /* Equation 3 */
    F[3] = qr_mul(&u[0], &u[3]);
    J[3][0] = u[3];
    J[3][3] = u[0];

    if (cs_b == CS_YIELD_COMP) {
        BigRat cs_n = qr_mul(&s->As_p, &s->fy);
        BigRat cs_f = qr_div(&cs_n, &m->F_ref);
        F[3] = qr_add(&F[3], &cs_f);
    } else if (cs_b == CS_YIELD_TENS) {
        BigRat cs_n = qr_mul(&s->As_p, &s->fy);
        BigRat cs_f = qr_div(&cs_n, &m->F_ref);
        F[3] = qr_sub(&F[3], &cs_f);
    } else if (cs_b == CS_ELASTIC) {
        BigRat dp_u1 = qr_mul(&m->delta_p, &u[1]);
        BigRat diff = qr_sub(&u[2], &dp_u1);
        BigRat term = qr_mul(&k_cs, &diff);
        F[3] = qr_add(&F[3], &term);
        BigRat j1 = qr_mul(&k_cs, &m->delta_p);
        J[3][1] = qr_sub(&J[3][1], &j1);
        J[3][2] = qr_add(&J[3][2], &k_cs);
    }

    if (ts_b == TS_YIELD) {
        BigRat ts_n = qr_mul(&s->As, &s->fy);
        BigRat ts_f = qr_div(&ts_n, &m->F_ref);
        F[3] = qr_sub(&F[3], &ts_f);
    } else {
        BigRat d_u1 = qr_mul(&m->delta, &u[1]);
        BigRat diff = qr_sub(&d_u1, &u[2]);
        BigRat term = qr_mul(&k_ts, &diff);
        F[3] = qr_sub(&F[3], &term);
        BigRat j1 = qr_mul(&k_ts, &m->delta);
        J[3][1] = qr_sub(&J[3][1], &j1);
        J[3][2] = qr_add(&J[3][2], &k_ts);
    }

    if (mode_b == MODE_DEBONDING) {
        BigRat efd_eff_bar = qr_sub(L0_val, &m->ebi_bar);
        BigRat tf_term = qr_mul(&k_tf, &efd_eff_bar);
        F[3] = qr_sub(&F[3], &tf_term);
        eta[3] = qr_mul(&k_tf, &l0_hw);
    } else {
        BigRat u12 = qr_sub(&u[1], &u[2]);
        BigRat diff = qr_sub(&u12, &m->ebi_bar);
        BigRat tf_term = qr_mul(&k_tf, &diff);
        F[3] = qr_sub(&F[3], &tf_term);
        J[3][1] = qr_sub(&J[3][1], &k_tf);
        J[3][2] = qr_add(&J[3][2], &k_tf);
        eta[3] = zero;
    }

    w[0] = zero; w[1] = two; w[2] = qr_mul(&two, &inv3P2); w[3] = two;
    q[0] = zero; q[1] = one; q[2] = inv3P2; q[3] = one;
    eta[1] = zero; eta[2] = zero;
}

static int check_regime_interior(
    const SectionSpec *s, const DerivedMaterial *m, const BigRat u0[4], const BigRat *r,
    ModeBranch mode_b, TsBranch ts_b, CsBranch cs_b, KinkType *first_kink_out
) {
    BigRat zero = qr_zero();
    BigRat one = qr_one();
    BigRat two = qr_int(2);
    BigRat three = qr_int(3);
    int ok = 1;
    KinkType first_kink = KINK_NONE;

    BigRat u0_lo = qr_sub(&u0[0], r);
    BigRat u0_hi = qr_add(&u0[0], r);
    if (!(qr_cmp(&u0_lo, &zero) > 0 && qr_cmp(&u0_hi, &m->delta) < 0)) ok = 0;

    BigRat u1_lo = qr_sub(&u0[1], r);
    BigRat u1_hi = qr_add(&u0[1], r);
    BigRat u2_lo = qr_sub(&u0[2], r);
    BigRat u2_hi = qr_add(&u0[2], r);
    BigRat threeP0 = qr_mul(&three, &m->P0);
    if (!(qr_cmp(&u1_lo, &zero) > 0 && qr_cmp(&u2_lo, &zero) > 0 &&
          qr_cmp(&u2_hi, &threeP0) < 0)) ok = 0;

    if (mode_b == MODE_DEBONDING) {
        if (m->cap_status == CAP_BOUNDARY) {
            ok = 0;
            if (first_kink == KINK_NONE) first_kink = KINK_FRP_RUPTURE_CAP;
        }
        if (!(qr_cmp(&u2_hi, &one) < 0)) {
            ok = 0;
            if (first_kink == KINK_NONE) first_kink = KINK_DEBOND_CRUSH;
        }
        if (!(qr_cmp(&m->efd_lim.lo, &zero) > 0)) ok = 0;
    } else {
        BigRat d12 = qr_sub(&u0[1], &u0[2]);
        BigRat two_r = qr_mul(&two, r);
        BigRat sum_hi = qr_add(&d12, &two_r);
        BigRat sum_lo = qr_sub(&d12, &two_r);
        if (!(qr_cmp(&sum_hi, &m->L0.lo) < 0)) {
            ok = 0;
            if (first_kink == KINK_NONE) first_kink = KINK_DEBOND_CRUSH;
        }
        if (!(qr_cmp(&sum_lo, &m->ebi_bar) > 0)) ok = 0;
    }

    BigRat d_u1_lo = qr_mul(&m->delta, &u1_lo);
    BigRat d_u1_hi = qr_mul(&m->delta, &u1_hi);
    BigRat es_bar_lo = qr_sub(&d_u1_lo, &u2_hi);
    BigRat es_bar_hi = qr_sub(&d_u1_hi, &u2_lo);
    BigRat ney_bar = qr_neg(m->ey_bar);
    if (ts_b == TS_YIELD) {
        if (!(qr_cmp(&es_bar_lo, &m->ey_bar) > 0)) {
            ok = 0;
            if (first_kink == KINK_NONE) first_kink = KINK_TENSION_STEEL_YIELD;
        }
    } else {
        if (!(qr_cmp(&es_bar_hi, &m->ey_bar) < 0 && qr_cmp(&es_bar_lo, &ney_bar) > 0)) {
            ok = 0;
            if (first_kink == KINK_NONE) first_kink = KINK_TENSION_STEEL_YIELD;
        }
    }

    if (qr_is_zero(&s->As_p)) {
        if (cs_b != CS_NONE) ok = 0;
    } else {
        BigRat dp_u1_hi = qr_mul(&m->delta_p, &u1_hi);
        BigRat dp_u1_lo = qr_mul(&m->delta_p, &u1_lo);
        BigRat esp_lo = qr_sub(&u2_lo, &dp_u1_hi);
        BigRat esp_hi = qr_sub(&u2_hi, &dp_u1_lo);
        if (cs_b == CS_YIELD_COMP) {
            if (!(qr_cmp(&esp_lo, &m->ey_bar) > 0)) {
                ok = 0;
                if (first_kink == KINK_NONE) first_kink = KINK_COMP_STEEL_YIELD;
            }
        } else if (cs_b == CS_ELASTIC) {
            if (!(qr_cmp(&esp_hi, &m->ey_bar) < 0 && qr_cmp(&esp_lo, &ney_bar) > 0)) {
                ok = 0;
                if (first_kink == KINK_NONE) first_kink = KINK_COMP_STEEL_YIELD;
            }
        } else if (cs_b == CS_YIELD_TENS) {
            if (!(qr_cmp(&esp_hi, &ney_bar) < 0)) {
                ok = 0;
                if (first_kink == KINK_NONE) first_kink = KINK_COMP_STEEL_YIELD;
            }
        } else {
            ok = 0;
        }
    }

    if (first_kink_out) *first_kink_out = first_kink;
    return ok;
}

static void classify_point_branches(
    const SectionSpec *s, const DerivedMaterial *m, const BigRat u[4],
    ModeBranch *mode_out, TsBranch *ts_out, CsBranch *cs_out
) {
    BigRat one = qr_one();
    BigRat gap_crush = qr_sub(&one, &u[2]);
    BigRat l0_mid = qi_mid(&m->L0);
    BigRat u12 = qr_sub(&u[1], &u[2]);
    BigRat gap_deb = qr_sub(&l0_mid, &u12);
    *mode_out = (qr_cmp(&gap_crush, &gap_deb) > 0) ? MODE_DEBONDING : MODE_CRUSHING;

    BigRat du1 = qr_mul(&m->delta, &u[1]);
    BigRat es_bar = qr_sub(&du1, &u[2]);
    *ts_out = (qr_cmp(&es_bar, &m->ey_bar) >= 0) ? TS_YIELD : TS_ELASTIC;

    if (qr_is_zero(&s->As_p)) {
        *cs_out = CS_NONE;
    } else {
        BigRat dpu1 = qr_mul(&m->delta_p, &u[1]);
        BigRat esp_bar = qr_sub(&u[2], &dpu1);
        BigRat ney = qr_neg(m->ey_bar);
        if (qr_cmp(&esp_bar, &m->ey_bar) >= 0) *cs_out = CS_YIELD_COMP;
        else if (qr_cmp(&esp_bar, &ney) <= 0) *cs_out = CS_YIELD_TENS;
        else *cs_out = CS_ELASTIC;
    }
}

typedef struct {
    QI c, ec, es, es_p, efe, beta1, Mn, phi, phiMn;
    Ductility ductility;
} CapacityResult;

static CapacityResult compute_capacity_intervals(
    const SectionSpec *s, const DerivedMaterial *m, const QI *c_box
) {
    BigRat zero = qr_zero();
    BigRat one = qr_one();
    BigRat two = qr_int(2);
    BigRat four = qr_int(4);
    BigRat six = qr_int(6);
    BigRat twelve = qr_int(12);
    BigRat ecu = c_ecu();
    BigRat tlim = c_tension_lim();
    BigRat psif = c_psi_f();
    BigRat phic = c_phi_comp();

    CapacityResult res;
    res.c = *c_box;

    QI df_i = qi_const(s->df);
    QI df_c = qi_sub(&df_i, c_box);
    QI ecu_i = qi_const(ecu);
    QI ebi_i = qi_const(s->ebi);
    QI curv_c = qi_div(&ecu_i, c_box);
    QI num_d = qi_add(&m->efd_lim, &ebi_i);
    QI curv_d = qi_div(&num_d, &df_c);
    QI curv = qi_min(&curv_c, &curv_d);

    res.ec = qi_mul(&curv, c_box);
    QI d_i = qi_const(s->d);
    QI d_c = qi_sub(&d_i, c_box);
    res.es = qi_mul(&curv, &d_c);
    QI curv_dfc = qi_mul(&curv, &df_c);
    res.efe = qi_sub(&curv_dfc, &ebi_i);

    QI Es_i = qi_const(s->Es);
    BigRat nfy = qr_neg(s->fy);
    QI es_E = qi_mul(&res.es, &Es_i);
    QI fs = qi_clamp(&es_E, nfy, s->fy);
    QI As_i = qi_const(s->As);
    QI Ts = qi_mul(&As_i, &fs);

    QI af_ef = qi_const(qr_mul(&m->Af, &s->Ef));
    QI Tf = qi_mul(&af_ef, &res.efe);

    QI Cs = qi_const(zero);
    if (qr_cmp(&s->As_p, &zero) > 0) {
        QI dp_i = qi_const(s->dp);
        QI c_dp = qi_sub(c_box, &dp_i);
        res.es_p = qi_mul(&curv, &c_dp);
        QI esp_E = qi_mul(&res.es_p, &Es_i);
        QI fsp = qi_clamp(&esp_E, nfy, s->fy);
        QI Asp_i = qi_const(s->As_p);
        Cs = qi_mul(&Asp_i, &fsp);
    } else {
        res.es_p = qi_const(zero);
    }

    QI ecp_i = qi_const(m->ecp);
    QI r_c = qi_div(&res.ec, &ecp_i);

    BigRat b1_num_lo = qr_sub(&four, &r_c.lo);
    BigRat b1_den_lo = qr_mul(&two, &r_c.lo);
    b1_den_lo = qr_sub(&six, &b1_den_lo);
    BigRat b1_num_hi = qr_sub(&four, &r_c.hi);
    BigRat b1_den_hi = qr_mul(&two, &r_c.hi);
    b1_den_hi = qr_sub(&six, &b1_den_hi);
    res.beta1 = qi_make(qr_div(&b1_num_lo, &b1_den_lo), qr_div(&b1_num_hi, &b1_den_hi));

    QI two_i = qi_const(two);
    QI cb1 = qi_mul(c_box, &res.beta1);
    QI z = qi_div(&cb1, &two_i);

    QI arm_s = qi_sub(&d_i, &z);
    QI arm_f = qi_sub(&df_i, &z);
    QI psif_i = qi_const(psif);
    QI M_s = qi_mul(&Ts, &arm_s);
    QI pTf = qi_mul(&psif_i, &Tf);
    QI M_f = qi_mul(&pTf, &arm_f);
    QI Mn_in = qi_add(&M_s, &M_f);
    if (qr_cmp(&s->As_p, &zero) > 0) {
        QI dp_i = qi_const(s->dp);
        QI arm_cs = qi_sub(&z, &dp_i);
        QI M_cs = qi_mul(&Cs, &arm_cs);
        Mn_in = qi_add(&Mn_in, &M_cs);
    }
    QI twelve_i = qi_const(twelve);
    res.Mn = qi_div(&Mn_in, &twelve_i);

    QI ey_i = qi_const(m->ey);
    QI es_m_ey = qi_sub(&res.es, &ey_i);
    QI span = qi_const(qr_sub(&tlim, &m->ey));
    QI raw_frac = qi_div(&es_m_ey, &span);
    QI frac = qi_clamp(&raw_frac, zero, one);
    QI four_i = qi_const(four);
    QI q_add = qi_div(&frac, &four_i);
    QI phic_i = qi_const(phic);
    res.phi = qi_add(&phic_i, &q_add);
    res.phiMn = qi_mul(&res.phi, &res.Mn);

    if (qr_cmp(&res.es.lo, &tlim) >= 0) res.ductility = DUCT_TENSION;
    else if (qr_cmp(&res.es.hi, &m->ey) <= 0) res.ductility = DUCT_COMPRESSION;
    else if (qr_cmp(&res.es.lo, &m->ey) > 0 && qr_cmp(&res.es.hi, &tlim) < 0) res.ductility = DUCT_TRANSITION;
    else res.ductility = DUCT_BOUNDARY;

    return res;
}

static BigRat exact_1d_slope(
    const SectionSpec *s, const DerivedMaterial *m, const BigRat *c,
    ModeBranch mode_b, TsBranch ts_b, CsBranch cs_b, const BigRat *efd_val
) {
    BigRat zero = qr_zero();
    BigRat one = qr_one();
    BigRat two = qr_int(2);
    BigRat three = qr_int(3);
    BigRat ecu = c_ecu();
    BigRat y = qr_add(efd_val, &s->ebi);

    BigRat ec, dec, des, des_p, defe;
    if (mode_b == MODE_CRUSHING) {
        BigRat c2 = qr_mul(c, c);
        ec = ecu;
        dec = zero;
        BigRat t1 = qr_mul(&ecu, &s->d);
        des = qr_neg(qr_div(&t1, &c2));
        BigRat t2 = qr_mul(&ecu, &s->dp);
        des_p = qr_div(&t2, &c2);
        BigRat t3 = qr_mul(&ecu, &s->df);
        defe = qr_neg(qr_div(&t3, &c2));
    } else {
        BigRat df_c = qr_sub(&s->df, c);
        BigRat denom = qr_mul(&df_c, &df_c);
        BigRat yc = qr_mul(&y, c);
        ec = qr_div(&yc, &df_c);
        BigRat ydf = qr_mul(&y, &s->df);
        dec = qr_div(&ydf, &denom);
        BigRat d_df = qr_sub(&s->d, &s->df);
        BigRat yd = qr_mul(&y, &d_df);
        des = qr_div(&yd, &denom);
        BigRat df_dp = qr_sub(&s->df, &s->dp);
        BigRat ydp = qr_mul(&y, &df_dp);
        des_p = qr_div(&ydp, &denom);
        defe = zero;
    }

    BigRat r_c = qr_div(&ec, &m->ecp);
    BigRat r3 = qr_div(&r_c, &three);
    BigRat omr3 = qr_sub(&one, &r3);
    BigRat block = qr_mul(&r_c, &omr3);

    BigRat two_r3 = qr_mul(&two, &r3);
    BigRat om2r3 = qr_sub(&one, &two_r3);
    BigRat term2 = qr_mul(c, &om2r3);
    term2 = qr_mul(&term2, &dec);
    term2 = qr_div(&term2, &m->ecp);
    BigRat inner = qr_add(&block, &term2);
    BigRat bfc = qr_mul(&s->b, &s->fc);
    BigRat dC = qr_mul(&bfc, &inner);

    BigRat dTs = zero;
    if (ts_b == TS_ELASTIC) {
        BigRat aE = qr_mul(&s->As, &s->Es);
        dTs = qr_mul(&aE, &des);
    }
    BigRat dCs = zero;
    if (qr_cmp(&s->As_p, &zero) > 0 && cs_b == CS_ELASTIC) {
        BigRat apE = qr_mul(&s->As_p, &s->Es);
        dCs = qr_mul(&apE, &des_p);
    }
    BigRat afEf = qr_mul(&m->Af, &s->Ef);
    BigRat dTf = qr_mul(&afEf, &defe);

    BigRat res = qr_add(&dC, &dCs);
    res = qr_sub(&res, &dTs);
    res = qr_sub(&res, &dTf);
    return res;
}

typedef struct {
    const SectionSpec *spec;
    DerivedMaterial mat;
    int is_smooth; /* 1=CERTIFIED_SMOOTH, 0=KINK_STRADDLING */
    char mode_label[40];
    TsBranch ts_branch;
    CsBranch cs_branch;
    BigRat u0[4];
    int r_exp2;
    BigRat kappa_max;
    BigRat rho_over_r_max;
    KinkType kink_type;
    BigRat kink_slope_left;
    BigRat kink_slope_right;
    BigRat kink_clarke_q_max;
    BigRat kink_left_kappa;
    BigRat kink_right_kappa;
    QI c_box;
    int exact_root_on_kink;
    CapacityResult cap;
} SectionCert;

static SectionCert certify_section(const SectionSpec *s) {
    SectionCert sc;
    sc.spec = s;
    sc.mat = derive_material(s);
    BigRat efd_mid = qi_mid(&sc.mat.efd_lim);
    BigRat l0_mid = qi_mid(&sc.mat.L0);

    BigRat c_seed = seed_neutral_axis(s, &sc.mat);
    BigRat u_exact[4];
    state_from_c(s, &sc.mat, &c_seed, &efd_mid, u_exact);
    BigRat u0[4];
    for (int i = 0; i < 4; ++i) {
        u0[i] = qr_round_dyadic_half_up(&u_exact[i], CENTER_SCALE_EXP2);
    }

    ModeBranch mode_b;
    TsBranch ts_b;
    CsBranch cs_b;
    classify_point_branches(s, &sc.mat, u0, &mode_b, &ts_b, &cs_b);

    KinkType last_kink = KINK_NONE;
    for (int ci = 0; ci < 9; ++ci) {
        int k_exp = CANDIDATE_RAD_EXPS[ci];
        BigRat r = qr_pow2_inv(k_exp);
        KinkType k_found = KINK_NONE;
        if (!check_regime_interior(s, &sc.mat, u0, &r, mode_b, ts_b, cs_b, &k_found)) {
            last_kink = k_found;
            continue;
        }
        BigRat F0[4], J0[4][4], w[4], q[4], eta[4], Y[4][4];
        eval_4d_system(s, &sc.mat, u0, mode_b, ts_b, cs_b, &l0_mid, F0, J0, w, q, eta);
        build_preconditioner_4(J0, Y_SCALE_EXP2, Y);
        KrawczykCert kc = check_row_lipschitz_krawczyk_4(u0, &r, F0, J0, Y, w, q, eta);
        if (kc.certified) {
            sc.is_smooth = 1;
            if (mode_b == MODE_DEBONDING && sc.mat.cap_status == CAP_CAPPED) {
                snprintf(sc.mode_label, sizeof(sc.mode_label), "rupture_cap");
            } else if (mode_b == MODE_DEBONDING) {
                snprintf(sc.mode_label, sizeof(sc.mode_label), "debonding");
            } else {
                snprintf(sc.mode_label, sizeof(sc.mode_label), "crushing");
            }
            sc.ts_branch = ts_b;
            sc.cs_branch = cs_b;
            for (int i = 0; i < 4; ++i) sc.u0[i] = u0[i];
            sc.r_exp2 = k_exp;
            sc.kappa_max = kc.kappa_max;
            sc.rho_over_r_max = kc.rho_over_r_max;
            sc.kink_type = KINK_NONE;
            sc.kink_slope_left = qr_zero();
            sc.kink_slope_right = qr_zero();
            sc.kink_clarke_q_max = qr_zero();
            sc.kink_left_kappa = qr_zero();
            sc.kink_right_kappa = qr_zero();
            sc.c_box = qi_make(qr_mul(&s->df, &kc.enclosure[0].lo),
                               qr_mul(&s->df, &kc.enclosure[0].hi));
            sc.exact_root_on_kink = 0;
            sc.cap = compute_capacity_intervals(s, &sc.mat, &sc.c_box);
            return sc;
        }
    }

    req(last_kink != KINK_NONE, "failed to certify smooth or identify kink");
    BigRat zero = qr_zero();
    BigRat ecu = c_ecu();

    /* Check closed-form rational kink depth */
    int has_c_kink = 0;
    BigRat c_kink = zero;
    int efd_exact = qr_eq(&sc.mat.efd_lim.lo, &sc.mat.efd_lim.hi);
    if (last_kink == KINK_DEBOND_CRUSH && efd_exact) {
        BigRat num = qr_mul(&ecu, &s->df);
        BigRat den = qr_add(&ecu, &sc.mat.efd_lim.lo);
        den = qr_add(&den, &s->ebi);
        c_kink = qr_div(&num, &den);
        has_c_kink = 1;
    } else if (last_kink == KINK_TENSION_STEEL_YIELD) {
        if (mode_b == MODE_CRUSHING) {
            BigRat num = qr_mul(&ecu, &s->d);
            BigRat den = qr_add(&ecu, &sc.mat.ey);
            c_kink = qr_div(&num, &den);
            has_c_kink = 1;
        } else if (efd_exact) {
            BigRat y = qr_add(&sc.mat.efd_lim.lo, &s->ebi);
            if (!qr_eq(&y, &sc.mat.ey)) {
                BigRat t1 = qr_mul(&y, &s->d);
                BigRat t2 = qr_mul(&sc.mat.ey, &s->df);
                BigRat num = qr_sub(&t1, &t2);
                BigRat den = qr_sub(&y, &sc.mat.ey);
                c_kink = qr_div(&num, &den);
                has_c_kink = 1;
            }
        }
    } else if (last_kink == KINK_COMP_STEEL_YIELD) {
        if (mode_b == MODE_CRUSHING) {
            BigRat num = qr_mul(&ecu, &s->dp);
            BigRat den = qr_sub(&ecu, &sc.mat.ey);
            c_kink = qr_div(&num, &den);
            has_c_kink = 1;
        } else if (efd_exact) {
            BigRat y = qr_add(&sc.mat.efd_lim.lo, &s->ebi);
            BigRat t1 = qr_mul(&y, &s->dp);
            BigRat t2 = qr_mul(&sc.mat.ey, &s->df);
            BigRat num = qr_add(&t1, &t2);
            BigRat den = qr_add(&y, &sc.mat.ey);
            c_kink = qr_div(&num, &den);
            has_c_kink = 1;
        }
    }

    if (has_c_kink && qr_cmp(&c_kink, &zero) > 0 && qr_cmp(&c_kink, &s->d) < 0) {
        QI gk = force_balance_1d_interval(s, &sc.mat, &c_kink);
        if (qr_is_zero(&gk.lo) && qr_is_zero(&gk.hi)) {
            c_seed = c_kink;
            state_from_c(s, &sc.mat, &c_seed, &efd_mid, u_exact);
            for (int i = 0; i < 4; ++i) {
                u0[i] = qr_round_dyadic_half_up(&u_exact[i], CENTER_SCALE_EXP2);
            }
        }
    }

    ModeBranch left_m = mode_b, right_m = mode_b;
    TsBranch left_ts = ts_b, right_ts = ts_b;
    CsBranch left_cs = cs_b, right_cs = cs_b;
    if (last_kink == KINK_DEBOND_CRUSH) {
        left_m = MODE_DEBONDING; right_m = MODE_CRUSHING;
    } else if (last_kink == KINK_TENSION_STEEL_YIELD) {
        left_ts = TS_YIELD; right_ts = TS_ELASTIC;
    } else if (last_kink == KINK_COMP_STEEL_YIELD) {
        left_cs = CS_ELASTIC; right_cs = CS_YIELD_COMP;
    } else if (last_kink == KINK_FRP_RUPTURE_CAP) {
        left_m = MODE_DEBONDING; right_m = MODE_DEBONDING;
    } else {
        die("unsupported kink type");
    }

    BigRat slope_L = exact_1d_slope(s, &sc.mat, &c_seed, left_m, left_ts, left_cs, &efd_mid);
    BigRat slope_R = exact_1d_slope(s, &sc.mat, &c_seed, right_m, right_ts, right_cs, &efd_mid);
    req(qr_cmp(&slope_L, &zero) > 0 && qr_cmp(&slope_R, &zero) > 0, "nonpositive one-sided slope");

    BigRat F_L[4], J_L[4][4], w_L[4], q_L[4], eta_L[4], Y_L[4][4];
    BigRat F_R[4], J_R[4][4], w_R[4], q_R[4], eta_R[4], Y_R[4][4];
    eval_4d_system(s, &sc.mat, u0, left_m, left_ts, left_cs, &l0_mid, F_L, J_L, w_L, q_L, eta_L);
    eval_4d_system(s, &sc.mat, u0, right_m, right_ts, right_cs, &l0_mid, F_R, J_R, w_R, q_R, eta_R);
    build_preconditioner_4(J_L, Y_SCALE_EXP2, Y_L);
    build_preconditioner_4(J_R, Y_SCALE_EXP2, Y_R);

    BigRat cq1 = inf_norm_I_minus_YJ_4(Y_L, J_R);
    BigRat cq2 = inf_norm_I_minus_YJ_4(Y_R, J_L);
    BigRat clarke_q = qr_max(cq1, cq2);

    BigRat r_side = qr_pow2_inv(ONE_SIDED_KINK_EXP2);
    KrawczykCert kc_L = check_row_lipschitz_krawczyk_4(u0, &r_side, F_L, J_L, Y_L, w_L, q_L, eta_L);
    KrawczykCert kc_R = check_row_lipschitz_krawczyk_4(u0, &r_side, F_R, J_R, Y_R, w_R, q_R, eta_R);
    req(kc_L.certified && kc_R.certified, "one-sided smooth extension Krawczyk failed at kink");

    QI g_at_seed = force_balance_1d_interval(s, &sc.mat, &c_seed);
    int exact_on_kink = (qr_is_zero(&g_at_seed.lo) && qr_is_zero(&g_at_seed.hi));
    QI c_box;
    if (exact_on_kink) {
        BigRat eps = qr_pow2_inv(20);
        BigRat cm = qr_sub(&c_seed, &eps);
        BigRat cp = qr_add(&c_seed, &eps);
        QI gm = force_balance_1d_interval(s, &sc.mat, &cm);
        QI gp = force_balance_1d_interval(s, &sc.mat, &cp);
        req(qr_cmp(&gm.hi, &zero) < 0 && qr_cmp(&gp.lo, &zero) > 0, "kink sign change failed");
        c_box = qi_const(c_seed);
    } else {
        BigRat eps16 = qr_pow2_inv(16);
        BigRat q1_1000 = qr_i64(1, 1000);
        BigRat c_lo_try = qr_sub(&c_seed, &eps16);
        BigRat c_hi_try = qr_add(&c_seed, &eps16);
        BigRat d_minus = qr_sub(&s->d, &q1_1000);
        BigRat lo_b = qr_max(q1_1000, c_lo_try);
        BigRat hi_b = qr_min(d_minus, c_hi_try);
        QI glo = force_balance_1d_interval(s, &sc.mat, &lo_b);
        QI ghi = force_balance_1d_interval(s, &sc.mat, &hi_b);
        req(qr_cmp(&glo.hi, &zero) < 0 && qr_cmp(&ghi.lo, &zero) > 0, "initial kink bracket failed");
        for (int step = 0; step < KINK_BRACKET_STEPS; ++step) {
            BigRat sum = qr_add(&lo_b, &hi_b);
            BigRat mid = qr_half(&sum);
            QI gm = force_balance_1d_interval(s, &sc.mat, &mid);
            if (qr_cmp(&gm.hi, &zero) < 0) lo_b = mid;
            else if (qr_cmp(&gm.lo, &zero) > 0) hi_b = mid;
            else break;
        }
        glo = force_balance_1d_interval(s, &sc.mat, &lo_b);
        ghi = force_balance_1d_interval(s, &sc.mat, &hi_b);
        req(qr_cmp(&glo.hi, &zero) < 0 && qr_cmp(&ghi.lo, &zero) > 0, "final kink bracket failed");
        c_box = qi_make(lo_b, hi_b);
    }

    sc.is_smooth = 0;
    snprintf(sc.mode_label, sizeof(sc.mode_label), "%s", kink_str(last_kink));
    sc.ts_branch = ts_b;
    sc.cs_branch = cs_b;
    for (int i = 0; i < 4; ++i) sc.u0[i] = u0[i];
    sc.r_exp2 = ONE_SIDED_KINK_EXP2;
    sc.kappa_max = clarke_q;
    sc.rho_over_r_max = qr_one();
    sc.kink_type = last_kink;
    sc.kink_slope_left = slope_L;
    sc.kink_slope_right = slope_R;
    sc.kink_clarke_q_max = clarke_q;
    sc.kink_left_kappa = kc_L.kappa_max;
    sc.kink_right_kappa = kc_R.kappa_max;
    sc.c_box = c_box;
    sc.exact_root_on_kink = exact_on_kink;
    sc.cap = compute_capacity_intervals(s, &sc.mat, &sc.c_box);
    return sc;
}

static SectionSpec make_base_section(const char *name) {
    SectionSpec s;
    s.name = name;
    s.b = qr_int(14);
    s.d = qr_int(24);
    s.dp = qr_i64(5, 2);
    s.df = qr_int(27);
    s.h = qr_int(27);
    s.As = qr_int(4);
    s.As_p = qr_int(0);
    s.fy = qr_int(60);
    s.Es = qr_int(29000);
    s.fc = qr_int(4);
    s.Ec = qr_int(3605);
    s.ebi = qr_i64(13, 10000);
    s.n_plies = 1;
    s.tf = qr_i64(8, 100);
    s.wf = qr_int(12);
    s.Ef = qr_int(14200);
    s.CE = qr_i64(85, 100);
    s.efu_star = qr_i64(9, 1000);
    s.ffu_star = qr_int(128);
    return s;
}

static void build_section_suite(SectionSpec out[NUM_SECTIONS]) {
    /* 1. Track 1 worked example */
    out[0] = make_base_section("01_track1_standard");

    /* 2. Heavy tension steel crushing */
    out[1] = make_base_section("02_track1_heavy_steel_crushing");
    out[1].As = qr_int(8);

    /* 3. Rupture cap active */
    out[2] = make_base_section("03_track1_rupture_cap");
    out[2].tf = qr_i64(1, 100);
    out[2].Ef = qr_int(5000);

    /* 4. Doubly reinforced: compression steel yielded */
    out[3] = make_base_section("04_doubly_reinf_comp_yield");
    out[3].As = qr_int(7);
    out[3].As_p = qr_int(2);
    out[3].dp = qr_int(2);
    out[3].fc = qr_int(4);
    out[3].Ec = qr_int(3605);
    out[3].wf = qr_int(12);

    /* 5. Doubly reinforced: compression steel elastic */
    out[4] = make_base_section("05_doubly_reinf_comp_elastic");
    out[4].As = qr_int(4);
    out[4].As_p = qr_int(2);
    out[4].dp = qr_i64(9, 2);
    out[4].fc = qr_int(5);
    out[4].Ec = qr_int(4030);
    out[4].wf = qr_int(10);

    /* 6. Over-reinforced: crushing + tension steel elastic */
    out[5] = make_base_section("06_over_reinf_tension_elastic");
    out[5].As = qr_int(15);
    out[5].As_p = qr_i64(3, 2);
    out[5].dp = qr_i64(5, 2);
    out[5].fc = qr_int(4);
    out[5].Ec = qr_int(3605);
    out[5].n_plies = 2;
    out[5].wf = qr_int(12);

    /* 7. Near kink: debonding side */
    out[6] = make_base_section("07_near_debond_crush_debond_side");
    out[6].fc = qr_int(6);
    out[6].Ec = qr_int(5100);
    out[6].tf = qr_i64(6889, 85200);
    out[6].ebi = qr_i64(1125, 1000000);
    out[6].As = qr_i64(70222, 10000);
    out[6].wf = qr_i64(119999, 10000);

    /* 8. Near kink: crushing side */
    out[7] = make_base_section("08_near_debond_crush_crush_side");
    out[7].fc = qr_int(6);
    out[7].Ec = qr_int(5100);
    out[7].tf = qr_i64(6889, 85200);
    out[7].ebi = qr_i64(1125, 1000000);
    out[7].As = qr_i64(70222, 10000);
    out[7].wf = qr_i64(120001, 10000);

    /* 9. Exact simultaneous debonding + crushing kink */
    out[8] = make_base_section("09_exact_kink_debond_crush");
    out[8].fc = qr_int(6);
    out[8].Ec = qr_int(5100);
    out[8].tf = qr_i64(6889, 85200);
    out[8].ebi = qr_i64(1125, 1000000);
    out[8].As = qr_i64(70222, 10000);
    out[8].wf = qr_int(12);

    /* 10. Exact tension steel yield kink */
    out[9] = make_base_section("10_exact_kink_tension_yield");
    out[9].d = qr_int(25);
    out[9].df = qr_int(30);
    out[9].h = qr_int(30);
    out[9].fc = qr_int(6);
    out[9].Ec = qr_int(5100);
    out[9].Es = qr_int(30000);
    out[9].As = qr_i64(1325, 100);
    out[9].ebi = qr_i64(5, 10000);
    out[9].n_plies = 3;
    out[9].tf = qr_i64(1, 10);
    out[9].wf = qr_i64(40, 3);
    out[9].Ef = qr_int(15000);

    /* 11. Exact compression steel yield kink */
    out[10] = make_base_section("11_exact_kink_comp_steel_yield");
    out[10].d = qr_int(25);
    out[10].dp = qr_int(3);
    out[10].df = qr_int(27);
    out[10].h = qr_int(27);
    out[10].fc = qr_int(6);
    out[10].Ec = qr_int(5100);
    out[10].Es = qr_int(30000);
    out[10].As = qr_i64(1174, 100);
    out[10].As_p = qr_int(3);
    out[10].ebi = qr_i64(1, 1000);
    out[10].n_plies = 1;
    out[10].tf = qr_i64(5, 100);
    out[10].wf = qr_int(12);

    /* 12. Precision cliff just below tension-controlled ductility es = 0.005 */
    out[11] = make_base_section("12_near_phi_transition_precision");
    out[11].fc = qr_i64(675, 100);
    out[11].Ec = qr_int(2754);
    out[11].As = qr_i64(4848, 1000);
    out[11].tf = qr_i64(1, 10);
    out[11].wf = qr_int(10);
    out[11].Ef = qr_int(16000);
    out[11].CE = qr_i64(4, 5);
    out[11].efu_star = qr_i64(625, 100000);
    out[11].ffu_star = qr_int(100);
    BigRat ebi_base = qr_i64(14375, 10000000);
    BigInt ten20 = bi_pow10(20);
    BigInt three_bi = bi_from_i64(3);
    BigRat tiny = qr_norm(three_bi, ten20);
    out[11].ebi = qr_sub(&ebi_base, &tiny);
}

/* =========================================================================
 * Matched Random 4D Quadratic Null Suite (65 systems)
 * ========================================================================= */

typedef struct {
    uint64_t state;
} DetLCG;

static uint64_t lcg_next(DetLCG *rng) {
    rng->state = rng->state * LCG_A + LCG_C;
    return rng->state;
}

static int lcg_randint(DetLCG *rng, int lo, int hi) {
    uint64_t span = (uint64_t)(hi - lo + 1);
    return lo + (int)((lcg_next(rng) >> 33) % span);
}

typedef struct {
    char sys_id[24];
    const char *category;
    int expected_cert;
    int certified;
    int root_contained;
    BigRat r;
    BigRat kappa_max;
    BigRat rho_over_r_max;
} NullSystemCert;

static void eval_generic_quadratic_4(
    BigRat A[4][4], BigRat Qten[4][4][4],
    const BigRat x_star[4], const BigRat x0[4],
    BigRat F[4], BigRat J[4][4], BigRat w[4], BigRat q[4]
) {
    BigRat dx[4];
    for (int i = 0; i < 4; ++i) dx[i] = qr_sub(&x0[i], &x_star[i]);
    BigRat two = qr_int(2);
    for (int k = 0; k < 4; ++k) {
        BigRat fk = qr_zero();
        for (int j = 0; j < 4; ++j) {
            BigRat p = qr_mul(&A[k][j], &dx[j]);
            fk = qr_add(&fk, &p);
            J[k][j] = A[k][j];
        }
        BigRat qk = qr_zero();
        for (int a = 0; a < 4; ++a) {
            for (int b = a; b < 4; ++b) {
                const BigRat *c = &Qten[k][a][b];
                if (!qr_is_zero(c)) {
                    BigRat dab = qr_mul(&dx[a], &dx[b]);
                    BigRat term = qr_mul(c, &dab);
                    fk = qr_add(&fk, &term);
                    if (a == b) {
                        BigRat tc = qr_mul(&two, c);
                        BigRat td = qr_mul(&tc, &dx[a]);
                        J[k][a] = qr_add(&J[k][a], &td);
                    } else {
                        BigRat cb = qr_mul(c, &dx[b]);
                        BigRat ca = qr_mul(c, &dx[a]);
                        J[k][a] = qr_add(&J[k][a], &cb);
                        J[k][b] = qr_add(&J[k][b], &ca);
                    }
                    BigRat ac = qr_abs(*c);
                    qk = qr_add(&qk, &ac);
                }
            }
        }
        F[k] = fk;
        q[k] = qk;
        w[k] = qr_mul(&two, &qk);
    }
}

static void gen_diag_dom_A(DetLCG *rng, BigRat A[4][4]) {
    for (int k = 0; k < 4; ++k) {
        for (int j = 0; j < 4; ++j) {
            if (k == j) {
                int sgn = (lcg_randint(rng, 0, 1) == 1) ? 1 : -1;
                A[k][j] = qr_i64((int64_t)(sgn * lcg_randint(rng, 12, 20)), 4);
            } else {
                A[k][j] = qr_i64((int64_t)lcg_randint(rng, -3, 3), 8);
            }
        }
    }
}

static void gen_quad(DetLCG *rng, int64_t q_scale_den, BigRat Qten[4][4][4]) {
    for (int k = 0; k < 4; ++k) {
        for (int a = 0; a < 4; ++a) {
            for (int b = 0; b < 4; ++b) {
                Qten[k][a][b] = qr_zero();
            }
        }
    }
    for (int k = 0; k < 4; ++k) {
        for (int a = 0; a < 4; ++a) {
            for (int b = a; b < 4; ++b) {
                Qten[k][a][b] = qr_i64((int64_t)lcg_randint(rng, -4, 4), q_scale_den);
            }
        }
    }
}

static void run_matched_null_suite(NullSystemCert out[NUM_NULL_TOTAL]) {
    DetLCG rng;
    rng.state = LCG_SEED;
    BigRat zero_eta[4] = {qr_zero(), qr_zero(), qr_zero(), qr_zero()};
    BigRat one = qr_one();
    int pos = 0;

    /* 50 well-conditioned positive systems */
    for (int idx = 0; idx < NUM_NULL_POS; ++idx) {
        BigRat x_star[4], x0[4], A[4][4], Qten[4][4][4];
        for (int i = 0; i < 4; ++i) x_star[i] = qr_i64((int64_t)lcg_randint(&rng, -3, 3), 8);
        gen_diag_dom_A(&rng, A);
        gen_quad(&rng, 16, Qten);
        BigRat r = qr_i64(1, 256);
        for (int i = 0; i < 4; ++i) {
            BigRat d = qr_i64((int64_t)lcg_randint(&rng, -1, 1), 2048);
            x0[i] = qr_add(&x_star[i], &d);
        }
        BigRat F0[4], J0[4][4], w[4], q[4], Y[4][4];
        eval_generic_quadratic_4(A, Qten, x_star, x0, F0, J0, w, q);
        build_preconditioner_4(J0, Y_SCALE_EXP2, Y);
        KrawczykCert kc = check_row_lipschitz_krawczyk_4(x0, &r, F0, J0, Y, w, q, zero_eta);
        int contained = 1;
        for (int i = 0; i < 4; ++i) {
            if (qr_cmp(&kc.enclosure[i].lo, &x_star[i]) > 0 ||
                qr_cmp(&x_star[i], &kc.enclosure[i].hi) > 0) {
                contained = 0;
            }
        }
        req(kc.certified && contained, "positive null system failed");
        NullSystemCert *nc = &out[pos++];
        snprintf(nc->sys_id, sizeof(nc->sys_id), "pos_%02d", idx);
        nc->category = "pos_well_cond";
        nc->expected_cert = 1;
        nc->certified = kc.certified;
        nc->root_contained = contained;
        nc->r = r;
        nc->kappa_max = kc.kappa_max;
        nc->rho_over_r_max = kc.rho_over_r_max;
    }

    /* 5 inflated-radius negative controls */
    for (int idx = 0; idx < NUM_NULL_NEG_EACH; ++idx) {
        BigRat x_star[4], x0[4], A[4][4], Qten[4][4][4];
        for (int i = 0; i < 4; ++i) x_star[i] = qr_i64((int64_t)lcg_randint(&rng, -3, 3), 8);
        gen_diag_dom_A(&rng, A);
        gen_quad(&rng, 16, Qten);
        Qten[0][0][0] = qr_i64(1, 2);
        BigRat r = qr_int(4);
        for (int i = 0; i < 4; ++i) {
            BigRat d = qr_i64((int64_t)lcg_randint(&rng, -1, 1), 2048);
            x0[i] = qr_add(&x_star[i], &d);
        }
        BigRat F0[4], J0[4][4], w[4], q[4], Y[4][4];
        eval_generic_quadratic_4(A, Qten, x_star, x0, F0, J0, w, q);
        build_preconditioner_4(J0, Y_SCALE_EXP2, Y);
        KrawczykCert kc = check_row_lipschitz_krawczyk_4(x0, &r, F0, J0, Y, w, q, zero_eta);
        req(!kc.certified && qr_cmp(&kc.kappa_max, &one) >= 0, "neg_rad unexpectedly certified");
        NullSystemCert *nc = &out[pos++];
        snprintf(nc->sys_id, sizeof(nc->sys_id), "neg_rad_%02d", idx);
        nc->category = "neg_inflated_r";
        nc->expected_cert = 0;
        nc->certified = kc.certified;
        nc->root_contained = 0;
        nc->r = r;
        nc->kappa_max = kc.kappa_max;
        nc->rho_over_r_max = kc.rho_over_r_max;
    }

    /* 5 ill-conditioned negative controls */
    for (int idx = 0; idx < NUM_NULL_NEG_EACH; ++idx) {
        BigRat x_star[4], x0[4], A[4][4], Qten[4][4][4];
        for (int i = 0; i < 4; ++i) x_star[i] = qr_i64((int64_t)lcg_randint(&rng, -3, 3), 8);
        gen_diag_dom_A(&rng, A);
        for (int j = 0; j < 4; ++j) A[3][j] = A[0][j];
        BigRat pert = qr_i64(1, 4096);
        A[3][3] = qr_add(&A[3][3], &pert);
        gen_quad(&rng, 4, Qten);
        Qten[3][0][0] = qr_one();
        BigRat r = qr_i64(1, 16);
        for (int i = 0; i < 4; ++i) {
            BigRat d = qr_i64((int64_t)lcg_randint(&rng, -1, 1), 4096);
            x0[i] = qr_add(&x_star[i], &d);
        }
        BigRat F0[4], J0[4][4], w[4], q[4], Y[4][4];
        eval_generic_quadratic_4(A, Qten, x_star, x0, F0, J0, w, q);
        build_preconditioner_4(J0, Y_SCALE_EXP2, Y);
        KrawczykCert kc = check_row_lipschitz_krawczyk_4(x0, &r, F0, J0, Y, w, q, zero_eta);
        req(!kc.certified && qr_cmp(&kc.kappa_max, &one) >= 0, "neg_ill unexpectedly certified");
        NullSystemCert *nc = &out[pos++];
        snprintf(nc->sys_id, sizeof(nc->sys_id), "neg_ill_%02d", idx);
        nc->category = "neg_ill_cond";
        nc->expected_cert = 0;
        nc->certified = kc.certified;
        nc->root_contained = 0;
        nc->r = r;
        nc->kappa_max = kc.kappa_max;
        nc->rho_over_r_max = kc.rho_over_r_max;
    }

    /* 5 displaced-centre negative controls */
    for (int idx = 0; idx < NUM_NULL_NEG_EACH; ++idx) {
        BigRat x_star[4], x0[4], A[4][4], Qten[4][4][4];
        for (int i = 0; i < 4; ++i) x_star[i] = qr_i64((int64_t)lcg_randint(&rng, -3, 3), 8);
        gen_diag_dom_A(&rng, A);
        gen_quad(&rng, 16, Qten);
        BigRat r = qr_i64(1, 256);
        BigRat three = qr_int(3);
        BigRat shift = qr_mul(&three, &r);
        x0[0] = qr_add(&x_star[0], &shift);
        x0[1] = x_star[1];
        x0[2] = x_star[2];
        x0[3] = x_star[3];
        BigRat F0[4], J0[4][4], w[4], q[4], Y[4][4];
        eval_generic_quadratic_4(A, Qten, x_star, x0, F0, J0, w, q);
        build_preconditioner_4(J0, Y_SCALE_EXP2, Y);
        KrawczykCert kc = check_row_lipschitz_krawczyk_4(x0, &r, F0, J0, Y, w, q, zero_eta);
        req(!kc.certified && qr_cmp(&kc.kappa_max, &one) < 0 &&
            qr_cmp(&kc.rho_over_r_max, &one) >= 0, "neg_disp unexpected result");
        NullSystemCert *nc = &out[pos++];
        snprintf(nc->sys_id, sizeof(nc->sys_id), "neg_disp_%02d", idx);
        nc->category = "neg_displaced_c";
        nc->expected_cert = 0;
        nc->certified = kc.certified;
        nc->root_contained = 0;
        nc->r = r;
        nc->kappa_max = kc.kappa_max;
        nc->rho_over_r_max = kc.rho_over_r_max;
    }
}

/* =========================================================================
 * Certificate Formatting & Fail-Closed Verifier
 * ========================================================================= */

static void fmt_section_lines(
    const SectionCert *sc,
    char l0[512], char l1[1024], char l2[512], char l3[2048], char l4[32768]
) {
    int w0 = snprintf(l0, 512,
        "SEC %s status=%s mode=%s ts=%s cs=%s duct=%s r_exp2=%d kink=%s exact_kink=%d",
        sc->spec->name,
        sc->is_smooth ? "CERTIFIED_SMOOTH" : "KINK_STRADDLING",
        sc->mode_label,
        ts_str(sc->ts_branch),
        cs_str(sc->cs_branch),
        duct_str(sc->cap.ductility),
        sc->r_exp2,
        kink_str(sc->kink_type),
        sc->exact_root_on_kink ? 1 : 0);
    req(w0 > 0 && w0 < 512, "SEC line overflow");

    char dk[128], dr[128], dcq[128], dkl[128], dkr[128];
    qr_fmt_dec_dir(&sc->kappa_max, 15, 1, dk, sizeof(dk));
    qr_fmt_dec_dir(&sc->rho_over_r_max, 15, 1, dr, sizeof(dr));
    qr_fmt_dec_dir(&sc->kink_clarke_q_max, 15, 1, dcq, sizeof(dcq));
    qr_fmt_dec_dir(&sc->kink_left_kappa, 15, 1, dkl, sizeof(dkl));
    qr_fmt_dec_dir(&sc->kink_right_kappa, 15, 1, dkr, sizeof(dkr));
    int w1 = snprintf(l1, 1024,
        "  KRAW kappa_dec=%s rho_over_r_dec=%s clarke_q_dec=%s kink_L_k=%s kink_R_k=%s",
        dk, dr, dcq, dkl, dkr);
    req(w1 > 0 && w1 < 1024, "KRAW line overflow");

    char dsl[128], dsr[128];
    qr_fmt_dec_dir(&sc->kink_slope_left, 9, 0, dsl, sizeof(dsl));
    qr_fmt_dec_dir(&sc->kink_slope_right, 9, 0, dsr, sizeof(dsr));
    int w2 = snprintf(l2, 512, "  SLOPE left_dec=%s right_dec=%s", dsl, dsr);
    req(w2 > 0 && w2 < 512, "SLOPE line overflow");

    char clo[128], chi[128], eslo[128], eshi[128], plo[128], phi[128];
    char mlo[128], mhi[128], pmlo[128], pmhi[128];
    qr_fmt_dec_dir(&sc->cap.c.lo, 12, 0, clo, sizeof(clo));
    qr_fmt_dec_dir(&sc->cap.c.hi, 12, 1, chi, sizeof(chi));
    qr_fmt_dec_dir(&sc->cap.es.lo, 22, 0, eslo, sizeof(eslo));
    qr_fmt_dec_dir(&sc->cap.es.hi, 22, 1, eshi, sizeof(eshi));
    qr_fmt_dec_dir(&sc->cap.phi.lo, 22, 0, plo, sizeof(plo));
    qr_fmt_dec_dir(&sc->cap.phi.hi, 22, 1, phi, sizeof(phi));
    qr_fmt_dec_dir(&sc->cap.Mn.lo, 12, 0, mlo, sizeof(mlo));
    qr_fmt_dec_dir(&sc->cap.Mn.hi, 12, 1, mhi, sizeof(mhi));
    qr_fmt_dec_dir(&sc->cap.phiMn.lo, 12, 0, pmlo, sizeof(pmlo));
    qr_fmt_dec_dir(&sc->cap.phiMn.hi, 12, 1, pmhi, sizeof(pmhi));
    int w3 = snprintf(l3, 2048,
        "  BOX_DEC c=[%s,%s] es=[%s,%s] phi=[%s,%s] Mn=[%s,%s] phiMn=[%s,%s]",
        clo, chi, eslo, eshi, plo, phi, mlo, mhi, pmlo, pmhi);
    req(w3 > 0 && w3 < 2048, "BOX_DEC line overflow");

    char qu0[2048], qu1[2048], qu2[2048], qu3[2048];
    char qel[1024], qeh[1024], qcl[2048], qch[2048], qk[2048], qrr[2048];
    qr_fmt_q(&sc->u0[0], qu0, sizeof(qu0));
    qr_fmt_q(&sc->u0[1], qu1, sizeof(qu1));
    qr_fmt_q(&sc->u0[2], qu2, sizeof(qu2));
    qr_fmt_q(&sc->u0[3], qu3, sizeof(qu3));
    qr_fmt_q(&sc->mat.efd_lim.lo, qel, sizeof(qel));
    qr_fmt_q(&sc->mat.efd_lim.hi, qeh, sizeof(qeh));
    qr_fmt_q(&sc->c_box.lo, qcl, sizeof(qcl));
    qr_fmt_q(&sc->c_box.hi, qch, sizeof(qch));
    qr_fmt_q(&sc->kappa_max, qk, sizeof(qk));
    qr_fmt_q(&sc->rho_over_r_max, qrr, sizeof(qrr));
    int w = snprintf(l4, 32768,
        "  EXACT_Q u0=%s,%s,%s,%s efd=%s,%s c=%s,%s kappa=%s rho_r=%s",
        qu0, qu1, qu2, qu3, qel, qeh, qcl, qch, qk, qrr);
    req(w > 0 && w < 32768, "EXACT_Q line overflow");
}

static void fmt_null_line(const NullSystemCert *nc, char out[4096]) {
    char qr[128], dk[128], drr[128], qk[1024], qrr[1024];
    qr_fmt_q(&nc->r, qr, sizeof(qr));
    qr_fmt_dec_dir(&nc->kappa_max, 12, 1, dk, sizeof(dk));
    qr_fmt_dec_dir(&nc->rho_over_r_max, 12, 1, drr, sizeof(drr));
    qr_fmt_q(&nc->kappa_max, qk, sizeof(qk));
    qr_fmt_q(&nc->rho_over_r_max, qrr, sizeof(qrr));
    int w = snprintf(out, 4096,
        "NULL %s cat=%s exp=%d cert=%d cont=%d r=%s kappa_dec=%s rho_r_dec=%s kappa=%s rho_r=%s",
        nc->sys_id, nc->category, nc->expected_cert, nc->certified, nc->root_contained,
        qr, dk, drr, qk, qrr);
    req(w > 0 && w < 4096, "NULL line overflow");
}

static int cmd_generate(void) {
    SectionSpec specs[NUM_SECTIONS];
    build_section_suite(specs);

    SectionCert certs[NUM_SECTIONS];
    int smooth_cnt = 0, kink_cnt = 0;
    for (int i = 0; i < NUM_SECTIONS; ++i) {
        certs[i] = certify_section(&specs[i]);
        if (certs[i].is_smooth) smooth_cnt++;
        else kink_cnt++;
    }

    printf("CFRP_ROW_LIPSCHITZ_KRAWCZYK_CERT_V1\n");
    printf("CONSTANTS sqrt_exp2=%d center_exp2=%d y_exp2=%d bisect=%d\n",
           SQRT_SCALE_EXP2, CENTER_SCALE_EXP2, Y_SCALE_EXP2, BISECT_STEPS);
    printf("SECTIONS count=%d smooth=%d kink=%d\n", NUM_SECTIONS, smooth_cnt, kink_cnt);

    for (int i = 0; i < NUM_SECTIONS; ++i) {
        static char l0[512], l1[1024], l2[512], l3[2048], l4[32768];
        fmt_section_lines(&certs[i], l0, l1, l2, l3, l4);
        printf("%s\n%s\n%s\n%s\n%s\n", l0, l1, l2, l3, l4);
    }

    NullSystemCert nulls[NUM_NULL_TOTAL];
    run_matched_null_suite(nulls);
    int pos_cnt = 0, neg_cnt = 0;
    for (int i = 0; i < NUM_NULL_TOTAL; ++i) {
        if (nulls[i].expected_cert && nulls[i].certified && nulls[i].root_contained) pos_cnt++;
        if (!nulls[i].expected_cert && !nulls[i].certified) neg_cnt++;
    }
    printf("NULL_SUITE count=%d pos_certified=%d neg_rejected=%d\n",
           NUM_NULL_TOTAL, pos_cnt, neg_cnt);
    for (int i = 0; i < NUM_NULL_TOTAL; ++i) {
        char nl[4096];
        fmt_null_line(&nulls[i], nl);
        printf("%s\n", nl);
    }
    printf("SUMMARY sections=%d smooth=%d kink=%d null_pos=%d/50 null_neg=%d/15 verdict=PASS\n",
           NUM_SECTIONS, smooth_cnt, kink_cnt, pos_cnt, neg_cnt);
    return 0;
}

static int read_line_strict(FILE *fp, Sha256Ctx *sha, char *buf, size_t cap) {
    size_t len = 0;
    int ch;
    while ((ch = fgetc(fp)) != EOF) {
        uint8_t byte = (uint8_t)ch;
        req(byte <= 127U, "non-ASCII byte in certificate");
        sha256_update(sha, &byte, 1);
        if (ch == '\n') {
            buf[len] = '\0';
            return 1;
        }
        req(ch != '\r', "unexpected CR in certificate");
        req(len + 1 < cap, "certificate line too long");
        buf[len++] = (char)ch;
    }
    if (len > 0) {
        buf[len] = '\0';
        return 1;
    }
    return 0;
}

static int parse_exact_q_line_and_recheck(
    const char *line, const SectionSpec *spec, const SectionCert *ref
) {
    /* Independently parse u0, efd, c, kappa, rho_r from EXACT_Q line and re-verify
     * Krawczyk / kink invariants directly from parsed certificate values. */
    static char copy[32768];
    req(strlen(line) < sizeof(copy), "EXACT_Q line copy overflow");
    strcpy(copy, line);

    char *toks[16];
    int nt = 0;
    char *p = copy;
    while (*p == ' ') p++;
    while (*p != '\0') {
        req(nt < 16, "too many tokens in EXACT_Q");
        toks[nt++] = p;
        while (*p != '\0' && *p != ' ') p++;
        if (*p == ' ') {
            *p++ = '\0';
            while (*p == ' ') p++;
        }
    }
    req(nt == 6 && strcmp(toks[0], "EXACT_Q") == 0, "malformed EXACT_Q token count");
    req(strncmp(toks[1], "u0=", 3) == 0 &&
        strncmp(toks[2], "efd=", 4) == 0 &&
        strncmp(toks[3], "c=", 2) == 0 &&
        strncmp(toks[4], "kappa=", 6) == 0 &&
        strncmp(toks[5], "rho_r=", 6) == 0, "malformed EXACT_Q keys");

    /* Parse u0 (4 comma-separated exact rationals) */
    BigRat u0[4];
    char *q = toks[1] + 3;
    for (int i = 0; i < 4; ++i) {
        char *comma = strchr(q, ',');
        if (i < 3) {
            req(comma != NULL, "missing comma in u0");
            *comma = '\0';
        } else {
            req(comma == NULL, "extra comma in u0");
        }
        req(qr_parse_strict(q, &u0[i]), "invalid rational in u0");
        if (comma) q = comma + 1;
    }

    /* Parse efd (2 comma-separated exact rationals) */
    BigRat efd_lo, efd_hi;
    q = toks[2] + 4;
    char *comma = strchr(q, ',');
    req(comma != NULL, "missing comma in efd");
    *comma = '\0';
    req(qr_parse_strict(q, &efd_lo) && qr_parse_strict(comma + 1, &efd_hi), "invalid efd rational");
    req(qr_eq(&efd_lo, &ref->mat.efd_lim.lo) && qr_eq(&efd_hi, &ref->mat.efd_lim.hi),
        "parsed efd mismatch");

    /* Parse c_lo, c_hi */
    BigRat c_lo, c_hi;
    q = toks[3] + 2;
    comma = strchr(q, ',');
    req(comma != NULL, "missing comma in c");
    *comma = '\0';
    req(qr_parse_strict(q, &c_lo) && qr_parse_strict(comma + 1, &c_hi), "invalid c rational");

    /* Parse kappa and rho_r */
    BigRat kappa_c, rho_r_c;
    req(qr_parse_strict(toks[4] + 6, &kappa_c) && qr_parse_strict(toks[5] + 6, &rho_r_c),
        "invalid kappa/rho_r rational");

    BigRat zero = qr_zero();
    BigRat one = qr_one();
    req(qr_cmp(&c_lo, &zero) > 0 && qr_cmp(&c_lo, &c_hi) <= 0 && qr_cmp(&c_hi, &spec->d) < 0,
        "invalid c bounds");

    if (ref->is_smooth) {
        BigRat r = qr_pow2_inv(ref->r_exp2);
        ModeBranch mb = (strcmp(ref->mode_label, "crushing") == 0) ? MODE_CRUSHING : MODE_DEBONDING;
        KinkType kf = KINK_NONE;
        req(check_regime_interior(spec, &ref->mat, u0, &r, mb, ref->ts_branch, ref->cs_branch, &kf),
            "parsed u0 violates smooth interior");
        BigRat l0_mid = qi_mid(&ref->mat.L0);
        BigRat F0[4], J0[4][4], w[4], qv[4], eta[4], Y[4][4];
        eval_4d_system(spec, &ref->mat, u0, mb, ref->ts_branch, ref->cs_branch, &l0_mid,
                       F0, J0, w, qv, eta);
        build_preconditioner_4(J0, Y_SCALE_EXP2, Y);
        KrawczykCert kc = check_row_lipschitz_krawczyk_4(u0, &r, F0, J0, Y, w, qv, eta);
        req(kc.certified && qr_cmp(&kappa_c, &one) < 0 && qr_cmp(&rho_r_c, &one) < 0,
            "parsed smooth Krawczyk failed");
        req(qr_eq(&kappa_c, &kc.kappa_max) && qr_eq(&rho_r_c, &kc.rho_over_r_max),
            "parsed kappa/rho_r mismatch");
        BigRat exp_clo = qr_mul(&spec->df, &kc.enclosure[0].lo);
        BigRat exp_chi = qr_mul(&spec->df, &kc.enclosure[0].hi);
        req(qr_eq(&c_lo, &exp_clo) && qr_eq(&c_hi, &exp_chi), "parsed c enclosure mismatch");
    } else {
        ModeBranch mpt; TsBranch tspt; CsBranch cspt;
        classify_point_branches(spec, &ref->mat, u0, &mpt, &tspt, &cspt);
        BigRat r72 = qr_pow2_inv(72);
        KinkType kf = KINK_NONE;
        req(!check_regime_interior(spec, &ref->mat, u0, &r72, mpt, tspt, cspt, &kf),
            "kink section unexpectedly smooth at r=2^-72");
        if (ref->exact_root_on_kink) {
            req(qr_eq(&c_lo, &c_hi), "exact kink requires c_lo == c_hi");
            QI g0 = force_balance_1d_interval(spec, &ref->mat, &c_lo);
            req(qr_is_zero(&g0.lo) && qr_is_zero(&g0.hi), "exact kink residual nonzero");
            BigRat eps = qr_pow2_inv(20);
            BigRat cm = qr_sub(&c_lo, &eps);
            BigRat cp = qr_add(&c_hi, &eps);
            QI gm = force_balance_1d_interval(spec, &ref->mat, &cm);
            QI gp = force_balance_1d_interval(spec, &ref->mat, &cp);
            req(qr_cmp(&gm.hi, &zero) < 0 && qr_cmp(&gp.lo, &zero) > 0,
                "kink sign change check failed");
        } else {
            req(qr_cmp(&c_lo, &c_hi) < 0, "bracket kink requires c_lo < c_hi");
            QI glo = force_balance_1d_interval(spec, &ref->mat, &c_lo);
            QI ghi = force_balance_1d_interval(spec, &ref->mat, &c_hi);
            req(qr_cmp(&glo.hi, &zero) < 0 && qr_cmp(&ghi.lo, &zero) > 0,
                "kink bracket sign change failed");
        }
    }
    return 1;
}

static int cmd_verify(const char *path) {
    FILE *fp = fopen(path, "rb");
    req(fp != NULL, "cannot open certificate file");

    Sha256Ctx sha;
    sha256_init(&sha);

    SectionSpec specs[NUM_SECTIONS];
    build_section_suite(specs);
    SectionCert certs[NUM_SECTIONS];
    int smooth_cnt = 0, kink_cnt = 0;
    for (int i = 0; i < NUM_SECTIONS; ++i) {
        certs[i] = certify_section(&specs[i]);
        if (certs[i].is_smooth) smooth_cnt++;
        else kink_cnt++;
    }

    static char line[32768];
    char expected[512];

    req(read_line_strict(fp, &sha, line, sizeof(line)), "empty certificate");
    req(strcmp(line, "CFRP_ROW_LIPSCHITZ_KRAWCZYK_CERT_V1") == 0, "bad header");

    req(read_line_strict(fp, &sha, line, sizeof(line)), "missing CONSTANTS");
    snprintf(expected, sizeof(expected),
             "CONSTANTS sqrt_exp2=%d center_exp2=%d y_exp2=%d bisect=%d",
             SQRT_SCALE_EXP2, CENTER_SCALE_EXP2, Y_SCALE_EXP2, BISECT_STEPS);
    req(strcmp(line, expected) == 0, "constants line mismatch");

    req(read_line_strict(fp, &sha, line, sizeof(line)), "missing SECTIONS");
    snprintf(expected, sizeof(expected), "SECTIONS count=%d smooth=%d kink=%d",
             NUM_SECTIONS, smooth_cnt, kink_cnt);
    req(strcmp(line, expected) == 0, "SECTIONS header mismatch");

    for (int i = 0; i < NUM_SECTIONS; ++i) {
        static char e0[512], e1[1024], e2[512], e3[2048], e4[32768];
        fmt_section_lines(&certs[i], e0, e1, e2, e3, e4);

        req(read_line_strict(fp, &sha, line, sizeof(line)), "truncated SEC");
        req(strcmp(line, e0) == 0, "SEC line mismatch");

        req(read_line_strict(fp, &sha, line, sizeof(line)), "truncated KRAW");
        req(strcmp(line, e1) == 0, "KRAW line mismatch");

        req(read_line_strict(fp, &sha, line, sizeof(line)), "truncated SLOPE");
        req(strcmp(line, e2) == 0, "SLOPE line mismatch");

        req(read_line_strict(fp, &sha, line, sizeof(line)), "truncated BOX_DEC");
        req(strcmp(line, e3) == 0, "BOX_DEC line mismatch");

        req(read_line_strict(fp, &sha, line, sizeof(line)), "truncated EXACT_Q");
        parse_exact_q_line_and_recheck(line, &specs[i], &certs[i]);
        req(strcmp(line, e4) == 0, "EXACT_Q line mismatch");
    }

    NullSystemCert nulls[NUM_NULL_TOTAL];
    run_matched_null_suite(nulls);
    int pos_cnt = 0, neg_cnt = 0;
    for (int i = 0; i < NUM_NULL_TOTAL; ++i) {
        if (nulls[i].expected_cert && nulls[i].certified && nulls[i].root_contained) pos_cnt++;
        if (!nulls[i].expected_cert && !nulls[i].certified) neg_cnt++;
    }
    req(pos_cnt == 50 && neg_cnt == 15, "internal null count mismatch");

    req(read_line_strict(fp, &sha, line, sizeof(line)), "missing NULL_SUITE");
    snprintf(expected, sizeof(expected), "NULL_SUITE count=%d pos_certified=%d neg_rejected=%d",
             NUM_NULL_TOTAL, pos_cnt, neg_cnt);
    req(strcmp(line, expected) == 0, "NULL_SUITE header mismatch");

    for (int i = 0; i < NUM_NULL_TOTAL; ++i) {
        char en[4096];
        fmt_null_line(&nulls[i], en);
        req(read_line_strict(fp, &sha, line, sizeof(line)), "truncated NULL row");
        req(strcmp(line, en) == 0, "NULL row mismatch");
    }

    req(read_line_strict(fp, &sha, line, sizeof(line)), "missing SUMMARY");
    snprintf(expected, sizeof(expected),
             "SUMMARY sections=%d smooth=%d kink=%d null_pos=%d/50 null_neg=%d/15 verdict=PASS",
             NUM_SECTIONS, smooth_cnt, kink_cnt, pos_cnt, neg_cnt);
    req(strcmp(line, expected) == 0, "SUMMARY mismatch");

    req(!read_line_strict(fp, &sha, line, sizeof(line)), "trailing data after SUMMARY");
    fclose(fp);

    char hex[65];
    sha256_final_hex(&sha, hex);
    printf("VERIFIED sha256=%s\n", hex);
    return 0;
}

int main(int argc, char **argv) {
    if (argc == 2 && strcmp(argv[1], "--generate") == 0) {
        return cmd_generate();
    }
    if (argc == 3 && strcmp(argv[1], "--verify") == 0) {
        return cmd_verify(argv[2]);
    }
    fprintf(stderr, "Usage: certify --generate | --verify <certificate.txt>\n");
    return 2;
}
