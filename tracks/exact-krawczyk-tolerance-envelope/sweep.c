/* Fixed synthetic grid, in, ksi and kip-ft. Double precision nominates
   candidates. The independent rational replay must check every row. */
#include <math.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

enum { systems = 2, plies = 3, w_min = 4, w_max = 14, anchors = 2,
       count = systems * plies * (w_max - w_min + 1) * anchors };

static const struct fabric {
    int mils;
    double modulus, strength;
} fabrics[systems] = {{80, 14200, 128}, {60, 17000, 153}};

static const double b = 14, d = 24, df = 27, fc = 6, Ec = 4400;
static const double As = 4, fy = 60, Es = 29000, ebi = 0.0013;
static const double ecu = 0.003, CE = 0.85, psi = 0.85;
static const double dead = 1.222, live = 2.746, span = 25, service = 310;

typedef struct {
    int system, n, width, anchor, area_thousandths;
    bool feasible, frontier;
    double capacity, gain;
    long gain_bin;
} Row;

typedef struct {
    double imbalance, steel_strain, ts, tf, ratio;
} State;

static double phi(double strain)
{
    const double y = fy / Es;
    if (strain >= 0.005) return 0.90;
    if (strain <= y) return 0.65;
    return 0.65 + 0.25 * (strain - y) / (0.005 - y);
}

/* Curvature compatible with both limiting strains. The product of
   the two block factors depends on r = concrete strain / peak strain. */
static State section(double c, double stiffness, double limit)
{
    double curvature = fmin(ecu / c, (limit + ebi) / (df - c));
    double r = curvature * c * Ec / (1.7 * fc);
    double es = curvature * (d - c);
    double ts = As * fmin(fy, Es * es);
    double tf = stiffness * (curvature * (df - c) - ebi);
    double compression = b * c * fc * r * (1 - r / 3);
    return (State){compression - ts - tf, es, ts, tf, r};
}

static bool service_pass(double stiffness, struct fabric f)
{
    double steel = As * Es;
    double x = (steel + stiffness) / (b * Ec);
    double kd = sqrt(x * x + 2 * (steel * d + stiffness * df) / (b * Ec)) - x;
    double lf = df - kd / 3;
    double curvature = (12 * service + ebi * stiffness * lf)
        / (steel * (d - kd / 3) * (d - kd) + stiffness * lf * (df - kd));
    double fs = Es * curvature * (d - kd);
    double ff = f.modulus * (curvature * (df - kd) - ebi);
    double concrete = Ec * curvature * kd;
    return fs <= 0.80 * fy && ff <= 0.55 * CE * f.strength && concrete <= 0.60 * fc;
}

static bool evaluate(Row *row)
{
    struct fabric f = fabrics[row->system];
    row->area_thousandths = row->n * f.mils * row->width;
    double stiffness = row->area_thousandths * f.modulus / 1000;
    double raw = 0.083 * sqrt(fc * 1000 / (row->n * f.modulus * f.mils));
    /* The optional multiplier is a sensitivity assumption. */
    double limit = fmin((row->anchor ? 1.10 : 1) * raw, 0.9 * CE * 0.009);
    double lo = 0.05, hi = df * ecu / (ecu + ebi);
    if (!(section(lo, stiffness, limit).imbalance < 0 &&
          section(hi, stiffness, limit).imbalance > 0)) return false;
    for (int step = 0; step < 52; ++step) {
        double mid = (lo + hi) / 2;
        if (section(mid, stiffness, limit).imbalance > 0) hi = mid;
        else lo = mid;
    }
    double c = (lo + hi) / 2;
    State st = section(c, stiffness, limit);
    if (!(fabs(st.imbalance) < 1e-9 && st.tf > 0 && st.ratio < 3)) return false;
    double centroid = c * (4 - st.ratio) / (12 - 4 * st.ratio);
    double moment = st.ts * (d - centroid) + psi * st.tf * (df - centroid);
    row->capacity = phi(st.steel_strain) * moment / 12;

    double a = As * fy / (0.85 * fc * b);
    double c0 = a / (0.85 - 0.05 * (fc - 4));  /* fixed fc = 6 */
    double strain0 = ecu * (d - c0) / c0;
    double nominal = As * fy * (d - a / 2) / 12;
    double existing = phi(strain0) * nominal;
    row->gain = row->capacity - existing;
    double minimum = fmax(200, 3 * sqrt(1000 * fc)) * b * d / (1000 * fy);
    double reserve = (1.1 * dead + 0.75 * live) * span * span / 8;
    double demand = (1.2 * dead + 1.6 * live) * span * span / 8;
    /* Assumed retained fraction and scenario loads only, no thermal model. */
    double fire = fmax(dead + live, 1.2 * dead + 0.5 * live) * span * span / 8;
    row->feasible = As >= minimum && strain0 >= fy / Es && existing >= reserve
        && 0.80 * nominal >= fire && st.steel_strain >= 0.005 && row->capacity >= demand
        && service_pass(stiffness, f);
    /* Use integer dominance only after assigning a candidate bin.
       The replay proves membership in [bin,bin+1) in micro kip-ft. */
    if (!isfinite(row->gain) || fabs(row->gain) > 2000) return false;
    row->gain_bin = (long)floor(1000000 * row->gain);
    return true;
}

static bool sweep(Row rows[count])
{
    int i = 0;
    for (int s = 0; s < systems; ++s)
        for (int n = 1; n <= plies; ++n)
            for (int w = w_min; w <= w_max; ++w)
                for (int a = 0; a < anchors; ++a) {
                    rows[i] = (Row){.system=s, .n=n, .width=w, .anchor=a};
                    if (!evaluate(&rows[i++])) return false;
                }

    for (int j = 0; j < count; ++j) {
        Row *p = &rows[j];
        p->frontier = p->feasible;
        for (int k = 0; k < count && p->feasible; ++k) {
            const Row *q = &rows[k];
            if (j == k || !q->feasible) continue;
            if (q->gain_bin == p->gain_bin) return false; /* unresolved tie */
            if (q->area_thousandths <= p->area_thousandths && q->gain_bin > p->gain_bin)
                p->frontier = false;
        }
    }
    return true;
}

static int benchmark(Row rows[count])
{
    enum { rounds = 2000 };
    /* Re-read the function pointer on each repetition to force a full sweep. */
    bool (*volatile run)(Row *) = sweep;
    struct timespec start, end;
    if (!timespec_get(&start, TIME_UTC)) return EXIT_FAILURE;
    for (int i = 0; i < rounds; ++i)
        if (!run(rows)) return EXIT_FAILURE;
    if (!timespec_get(&end, TIME_UTC)) return EXIT_FAILURE;
    double elapsed = difftime(end.tv_sec, start.tv_sec) + (end.tv_nsec - start.tv_nsec) * 1e-9;
    if (!(elapsed > 0)) return EXIT_FAILURE;
    printf("%d designs in %.6f s, %.0f designs/s\n",
           count * rounds, elapsed, count * rounds / elapsed);
    return EXIT_SUCCESS;
}

int main(int argc, char **argv)
{
    Row rows[count];
    if (argc == 2 && strcmp(argv[1], "--bench") == 0) return benchmark(rows);
    if (argc != 1 || !sweep(rows)) return EXIT_FAILURE;
    for (int i = 0; i < count; ++i) {
        const Row *r = &rows[i];
        printf("%d %d %d %d %d %d %d %.12f %.12f %ld\n",
               r->system, r->n, r->width, r->anchor, r->area_thousandths,
               r->feasible, r->frontier, r->capacity, r->gain, r->gain_bin);
    }
    return fflush(stdout) == 0 && !ferror(stdout) ? EXIT_SUCCESS : EXIT_FAILURE;
}
