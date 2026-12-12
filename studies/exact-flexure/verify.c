/* Independent integer verifier for the rectangular flexure witnesses.
   Length ticks are um. Strains are in per mille times S or P. */
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef __int128 I;
enum { S = 100000000, P = 1000000, Q = 1000, D = 500000, H = 550000 };
enum { IC = 1, NINETY, RUPTURE, CRUSH };
typedef struct { I n, w, steel; int policy; } Case;
typedef struct { I f, steel, z; } Bounds;

static void require(bool valid)
{
    if (!valid) {
        fputs("invalid certificate\n", stderr);
        exit(1);
    }
}

static bool add_ok(I x, I y, I *z) { return !__builtin_add_overflow(x, y, z); }
static bool sub_ok(I x, I y, I *z) { return !__builtin_sub_overflow(x, y, z); }
static bool mul_ok(I x, I y, I *z) { return !__builtin_mul_overflow(x, y, z); }

static I add(I x, I y) { I z; require(add_ok(x, y, &z)); return z; }
static I sub(I x, I y) { I z; require(sub_ok(x, y, &z)); return z; }
static I mul(I x, I y) { I z; require(mul_ok(x, y, &z)); return z; }
static I sq(I x) { return mul(x, x); }
static I min(I x, I y) { return x < y ? x : y; }

static I divide(I x, I y, bool up)
{
    require(x >= 0 && y > 0);
    return add(x / y, up && x % y != 0);
}

/* All legitimate fields are nonnegative. Reject negative spellings too. */
static I field(FILE *f, int delimiter)
{
    int c = fgetc(f);
    require(c >= '0' && c <= '9');
    if (c == '0') {
        require(fgetc(f) == delimiter);
        return 0;
    }
    I v = 0;
    do {
        v = add(mul(v, 10), c - '0');
        c = fgetc(f);
    } while (c >= '0' && c <= '9');
    require(c == delimiter);
    return v;
}

static void expect(FILE *f, I value) { require(field(f, ' ') == value); }
static void last(FILE *f, I value) { require(field(f, '\n') == value); }

/* In per mille squared the raw bound is 410^2 (483/17) / (40000 n).
   Check strict isolation, including on rows where the cap is inactive. */
static I radical(I n)
{
    I l = 0, r = 12*S;
    I target = mul(mul(sq(410), 483), sq(S));
    I den = mul(17 * 40000, n);
    while (sub(r, l) > 1) {
        I m = add(l, r) / 2;
        if (mul(den, sq(m)) < target) l = m;
        else r = m;
    }
    require(mul(den, sq(l)) < target && target < mul(den, sq(r)));
    return l;
}

/* Width in 10^-5 mm at simultaneous bond and compression limits.
   c = 3300 S / (7 S + 2 e), steel yielded throughout this box. */
static I balance_width(I e, bool up)
{
    I j = add(7*S, mul(2, e));
    I num = sub(mul(34776 * 3300, S), mul(5 * 840000, j));
    require(mul(8 * 3300, S) < mul(3 * 500, j));
    return divide(mul(mul(num, S), 100000), mul(400, mul(j, e)), up);
}

static void cusp(FILE *f)
{
    expect(f, 0); expect(f, 2); expect(f, 2100); expect(f, 0);
    I e = radical(2);
    require(add(e, 1) < 9*S);
    I l = balance_width(add(e, 1), false), r = balance_width(e, true);
    require(29400000 < l && l < r && r < 29500000);
    expect(f, l); expect(f, r);
    expect(f, divide(mul(l, 100000), 425000, false));
    last(f, divide(mul(r, 100000), 425000, true));
}

/* Compare the trial FRP strain with the cap without dividing by c. */
static I trial(I c, I e)
{
    return sub(mul(3300*Q, S), mul(c, add(7*S, mul(2, e))));
}

/* C - T with positive denominators cleared. On the crushing branch
   multiply by 5 Q c. The elastic and yielded branches are quadratic. */
static I quadratic(Case t, I c)
{
    I steel = mul(mul(200, t.steel), min(mul(3, sub(D, c)), mul(2, c)));
    I frp = mul(mul(20, mul(t.n, t.w)), sub(3300*Q, mul(7, c)));
    return sub(mul(34776, sq(c)), mul(5*Q, add(steel, frp)));
}

/* Bond or tensile limit. The strain ratio x = N/Z and Z = 5 S (H-c).
   Clear the cubic with Q Z^2 / 10. Choose cap bounds ec for compression
   and et for tension independently to certify either sign of the residual. */
static I cubic(Case t, I c, I ec, I et)
{
    I span = sub(H, c), z = mul(5*S, span);
    I n = mul(add(mul(2, ec), S), c);
    require(mul(5, n) < mul(6, z));
    I comp = mul(mul(322, c), mul(n, sub(mul(3, z), n)));
    I strain = min(mul(add(et, S/2), sub(D, c)), mul(2*S, span));
    I steel = mul(mul(200, t.steel), strain);
    I frp = mul(mul(40, mul(t.n, t.w)), mul(et, span));
    return sub(comp, mul(mul(Q/2, z), add(steel, frp)));
}

/* Increasing c lowers both tensile strains but raises the centroid.
   'up' selects the upper bound of all three quantities. */
static Bounds bound(I a, I b, I e, bool crush, bool up)
{
    I c = up ? a : b, j = up ? b : a;
    Bounds v;
    if (crush) {
        v.f = divide(mul(P, sub(3300*Q, mul(7, c))), mul(2, c), up);
        v.steel = divide(mul(3*P, sub(D, c)), c, up);
        v.z = divide(mul(36, j), 85, up);
    } else {
        v.f = divide(e, S/P, up);
        v.steel = divide(mul(add(e, S/2), sub(D, c)), mul(S/P, sub(H, c)), up);
        I z = mul(5*S, sub(H, j)), n = mul(add(mul(2, e), S), j);
        v.z = divide(mul(j, sub(mul(4, z), n)), sub(mul(12, z), mul(4, n)), up);
    }
    return v;
}

static I phi(I s, bool up)
{
    if (s <= 2*P) return 650000;
    if (s >= 5*P) return 900000;
    return add(650000, divide(sub(s, 2*P), 12, up));
}

static I moment(Case t, Bounds v, I z, I p, bool up)
{
    I steel = mul(mul(200, t.steel), min(2*P, v.steel));
    I frp = mul(mul(34, mul(t.n, t.w)), v.f); /* 0.85 times 40 */
    I mn = add(mul(steel, sub(D, z)), mul(frp, sub(H, z)));
    return divide(mul(p, mn), mul(sq(P), 1000*Q), up);
}

static void section(FILE *f, Case t)
{
    expect(f, t.n); expect(f, t.w); expect(f, t.steel); expect(f, t.policy);
    I raw = radical(t.n);
    expect(f, raw);
    I mode = field(f, ' '), a = field(f, ' '), b = field(f, ' ');
    require(a > 0 && b >= a && b <= 400*Q && sub(b, a) <= 1);
    bool ic = t.policy == 0 && raw < 9*S;
    I l = ic ? raw : (t.policy == 2 ? 10*S : 9*S);
    I h = ic ? add(l, 1) : l;
    require(!ic || h < 9*S);
    bool crush = trial(a, l) < 0;
    require(crush || trial(b, h) > 0);
    require(mode == (crush ? CRUSH : ic ? IC : t.policy == 2 ? RUPTURE : NINETY));

    I left = crush ? quadratic(t, a) : cubic(t, a, h, l);
    I right = crush ? quadratic(t, b) : cubic(t, b, l, h);
    if (a == b) require(left == 0 && right == 0);
    else require(left < 0 && right > 0);

    Bounds low = bound(a, b, l, crush, false), high = bound(a, b, h, crush, true);
    expect(f, low.f); expect(f, high.f);
    expect(f, low.steel); expect(f, high.steel);
    require(high.steel < 2*P || low.steel >= 2*P);
    require(high.steel < 5*P || low.steel >= 5*P);
    I pl = phi(low.steel, false), ph = phi(high.steel, true);
    expect(f, pl); expect(f, ph);
    I ml = moment(t, low, high.z, pl, false), mh = moment(t, high, low.z, ph, true);
    require(ml > 0 && ml <= mh && (ml >= 400000 || mh < 400000));
    expect(f, ml); expect(f, mh);
    expect(f, low.steel >= 2*P); expect(f, low.steel >= 5*P);
    last(f, ml >= 400000);
}

static void verify(const char *path)
{
    FILE *f = fopen(path, "rb");
    require(f != NULL);
    cusp(f);
    for (int n = 1; n <= 35; ++n)
        for (int policy = 0; policy <= 1; ++policy)
            section(f, (Case){n, 50, 2100, policy});
    for (int n = 1; n <= 26; ++n)
        section(f, (Case){n, 340, 3500, 0});
    section(f, (Case){2, 294, 2100, 0});
    section(f, (Case){2, 295, 2100, 0});
    section(f, (Case){2, 340, 2100, 0});
    for (int a = 3246; a <= 3248; ++a) section(f, (Case){1, 25, a, 0});
    for (int a = 5210; a <= 5212; ++a) section(f, (Case){1, 27, a, 0});
    section(f, (Case){1, 20, 2100, 0});
    section(f, (Case){1, 20, 2100, 2});
    require(fgetc(f) == EOF && !ferror(f));
    require(fclose(f) == 0);
}

static void self_test(void)
{
    I half = (I)1 << 126, top = add(half, sub(half, 1)), bottom = sub(-half, half), z;
    require(!add_ok(top, 1, &z) && !sub_ok(bottom, 1, &z));
    require(!mul_ok(bottom, -1, &z) && !mul_ok(half, 2, &z));
    require(add(top, bottom) == -1 && mul(-half, 2) == bottom);
    require(phi(2*P, false) == 650000 && phi(5*P, true) == 900000);
    require(phi(2*P+1, true) == 650001 && phi(5*P-1, false) == 899999);
}

int main(int argc, char **argv)
{
    if (argc == 2 && !strcmp(argv[1], "--self-test")) {
        self_test();
        return 0;
    }
    require(argc > 1);
    for (int i = 1; i < argc; ++i) verify(argv[i]);
    puts("verified 107 sections and the two-ply balance point");
    return 0;
}
