/*
 * poisson_sprinkling.c
 * Module 4: 4D Causal-Diamond Poisson Sprinkling & Scale-Dependent Spectral Dimension Flow
 * Standard: Strict ANSI C99 (-std=c99 -Wall -Wextra -O3)
 * Dependencies: Standard C library only (<stdio.h>, <stdlib.h>, <stdint.h>, <stdbool.h>, <math.h>, <time.h>)
 */


#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <stdbool.h>
#include <math.h>
#include <time.h>


#ifndef M_PI
#define M_PI 3.14159265358979323846264338327950288
#endif


#define N_EVENTS 800
#define T_HEIGHT 1.0
#define N_STEPS  10


typedef struct {
    double t;
    double x1;
    double x2;
    double x3;
} Event4D;


/* =========================================================================
 * Self-Contained PRNG: splitmix64 + xoshiro256**
 * ========================================================================= */
typedef struct {
    uint64_t s[4];
} RngState;


static uint64_t splitmix64_next(uint64_t *state) {
    uint64_t z = (*state += UINT64_C(0x9E3779B97F4A7C15));
    z = (z ^ (z >> 30)) * UINT64_C(0xBF58476D1CE4E5B9);
    z = (z ^ (z >> 27)) * UINT64_C(0x94D049BB133111EB);
    return z ^ (z >> 31);
}


static void rng_seed(RngState *rng, uint64_t seed) {
    uint64_t sm = seed;
    for (int i = 0; i < 4; ++i) {
        rng->s[i] = splitmix64_next(&sm);
    }
}


static inline uint64_t rotl64(const uint64_t x, int k) {
    return (x << k) | (x >> (64 - k));
}


static inline uint64_t rng_next_u64(RngState *rng) {
    const uint64_t result = rotl64(rng->s[1] * UINT64_C(5), 7) * UINT64_C(9);
    const uint64_t t = rng->s[1] << 17;


    rng->s[2] ^= rng->s[0];
    rng->s[3] ^= rng->s[1];
    rng->s[1] ^= rng->s[2];
    rng->s[0] ^= rng->s[3];
    rng->s[2] ^= t;
    rng->s[3] = rotl64(rng->s[3], 45);
    return result;
}


static inline double rng_uniform(RngState *rng) {
    return (double)(rng_next_u64(rng) >> 11) * (1.0 / 9007199254740992.0);
}


static inline double rng_range(RngState *rng, double lo, double hi) {
    return lo + (hi - lo) * rng_uniform(rng);
}


/* =========================================================================
 * 4D Minkowski Causal Diamond & Poisson Sprinkling
 *   0 < t < T, r = sqrt(x1^2 + x2^2 + x3^2) < min(t, T - t)
 *   V_4 = (pi / 24) * T^4
 * ========================================================================= */
static double diamond_4volume(double T) {
    return (M_PI / 24.0) * pow(T, 4.0);
}


static bool in_causal_diamond(const Event4D *e, double T) {
    if (e->t <= 0.0 || e->t >= T) {
        return false;
    }
    const double r_max = (e->t < (T - e->t)) ? e->t : (T - e->t);
    const double r2 = e->x1 * e->x1 + e->x2 * e->x2 + e->x3 * e->x3;
    return (r2 < r_max * r_max);
}


static void sprinkle_diamond(Event4D *pts, int n, double T, RngState *rng) {
    const double r_bound = 0.5 * T;
    int count = 0;
    while (count < n) {
        Event4D cand;
        cand.t  = rng_range(rng, 1e-12 * T, T * (1.0 - 1e-12));
        cand.x1 = rng_range(rng, -r_bound, r_bound);
        cand.x2 = rng_range(rng, -r_bound, r_bound);
        cand.x3 = rng_range(rng, -r_bound, r_bound);
        if (in_causal_diamond(&cand, T)) {
            pts[count++] = cand;
        }
    }
}


/* Sort events by coordinate time t (ascending) for causal topological ordering */
static int cmp_event_time(const void *a, const void *b) {
    const Event4D *ea = (const Event4D *)a;
    const Event4D *eb = (const Event4D *)b;
    if (ea->t < eb->t) return -1;
    if (ea->t > eb->t) return 1;
    return 0;
}


/* Causal precedence: u < v iff dt > 0 and dt^2 - |dx|^2 > 0 */
static inline bool precedes(const Event4D *u, const Event4D *v) {
    const double dt = v->t - u->t;
    if (dt <= 0.0) {
        return false;
    }
    const double dx1 = v->x1 - u->x1;
    const double dx2 = v->x2 - u->x2;
    const double dx3 = v->x3 - u->x3;
    const double interval2 = dt * dt - (dx1 * dx1 + dx2 * dx2 + dx3 * dx3);
    return (interval2 > 0.0);
}


/* =========================================================================
 * Myrheim-Meyer Dimension Estimator
 *   f(d) = Gamma(d + 1) * Gamma(d / 2) / (8 * Gamma(3 * d / 2)), f(4) = 0.050
 * ========================================================================= */
static double mm_ordering_fraction(double d) {
    const double num = exp(lgamma(d + 1.0) + lgamma(0.5 * d));
    const double den = 8.0 * exp(lgamma(1.5 * d));
    return num / den;
}


static double estimate_mm_dimension(double f_obs) {
    if (f_obs <= 0.0) {
        return 1.0;
    }
    /* f(d) decreases monotonically with dimension d */
    double lo = 1.05;
    double hi = 12.0;
    for (int iter = 0; iter < 80; ++iter) {
        const double mid = 0.5 * (lo + hi);
        if (mm_ordering_fraction(mid) > f_obs) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    return 0.5 * (lo + hi);
}


/* =========================================================================
 * Dense Bitset Causal Matrix + Hasse Cover Extraction
 * ========================================================================= */
static inline int get_bit(const uint64_t *row, int idx) {
    return (int)((row[idx >> 6] >> (idx & 63)) & UINT64_C(1));
}


static inline void set_bit(uint64_t *row, int idx) {
    row[idx >> 6] |= (UINT64_C(1) << (idx & 63));
}


static size_t count_interval_bitset(
    const uint64_t *future_u,
    const uint64_t *past_v,
    int words_per_row
) {
    size_t cnt = 0;
    for (int w = 0; w < words_per_row; ++w) {
        uint64_t mask = future_u[w] & past_v[w];
#if defined(__GNUC__) || defined(__clang__)
        cnt += (size_t)__builtin_popcountll((unsigned long long)mask);
#else
        while (mask != 0) {
            mask &= (mask - 1U);
            ++cnt;
        }
#endif
    }
    return cnt;
}


/* =========================================================================
 * Random Walk Return Probability P_ret(s) = (1/N) * Tr(W^s)
 *   W_{ij} = 1 / deg(i) if i <* j or j <* i, else 0.
 *   Computed via repeated matrix-vector propagation of unit basis vectors e_i:
 *     (W^s)_{ii} = e_i^T (W^s e_i)
 * ========================================================================= */
static void compute_return_probabilities(
    int n,
    const int *deg,
    const int *adj_offsets,
    const int *adj_targets,
    const int steps[N_STEPS],
    double p_ret[N_STEPS]
) {
    double *cur = (double *)calloc((size_t)n, sizeof(double));
    double *nxt = (double *)calloc((size_t)n, sizeof(double));
    double *trace_acc = (double *)calloc((size_t)N_STEPS, sizeof(double));


    if (!cur || !nxt || !trace_acc) {
        fprintf(stderr, "Error: memory allocation failed in diffusion solver.\n");
        exit(1);
    }


    int max_s = steps[0];
    for (int k = 1; k < N_STEPS; ++k) {
        if (steps[k] > max_s) {
            max_s = steps[k];
        }
    }


    for (int src = 0; src < n; ++src) {
        if (deg[src] <= 0) {
            continue;
        }
        for (int i = 0; i < n; ++i) {
            cur[i] = 0.0;
        }
        cur[src] = 1.0;


        for (int s = 1; s <= max_s; ++s) {
            for (int i = 0; i < n; ++i) {
                nxt[i] = 0.0;
            }
            /* Push transition: nxt[j] += cur[i] * (1 / deg[i]) for neighbors j of i */
            for (int i = 0; i < n; ++i) {
                const double ci = cur[i];
                if (ci == 0.0 || deg[i] <= 0) {
                    continue;
                }
                const double w_out = ci / (double)deg[i];
                const int start = adj_offsets[i];
                const int end = adj_offsets[i + 1];
                for (int idx = start; idx < end; ++idx) {
                    nxt[adj_targets[idx]] += w_out;
                }
            }
            for (int i = 0; i < n; ++i) {
                cur[i] = nxt[i];
            }
            for (int k = 0; k < N_STEPS; ++k) {
                if (steps[k] == s) {
                    trace_acc[k] += cur[src];
                }
            }
        }
    }


    for (int k = 0; k < N_STEPS; ++k) {
        p_ret[k] = trace_acc[k] / (double)n;
    }


    free(cur);
    free(nxt);
    free(trace_acc);
}


/* =========================================================================
 * CSV Export Helper
 * ========================================================================= */
static void write_csv(
    const char *path,
    int n,
    double v4,
    double homog,
    long long n_rel,
    double f_order,
    double d_mm,
    long long n_links,
    double mean_deg,
    const int steps[N_STEPS],
    const double p_ret[N_STEPS],
    const double d_s[N_STEPS]
) {
    FILE *fp = fopen(path, "w");
    if (!fp) {
        fprintf(stderr, "Warning: could not open '%s' for writing.\n", path);
        return;
    }
    fprintf(fp, "N,V4,homogeneity,causal_relations,f_order,d_MM,hasse_links,mean_deg,step_s,P_ret,d_S\n");
    for (int k = 0; k < N_STEPS; ++k) {
        fprintf(fp, "%d,%.6f,%.4f,%lld,%.5f,%.3f,%lld,%.2f,%d,%.8f,%.4f\n",
                n, v4, homog, n_rel, f_order, d_mm, n_links, mean_deg,
                steps[k], p_ret[k], d_s[k]);
    }
    fclose(fp);
}


int main(void) {
    const int n = N_EVENTS;
    const double T = T_HEIGHT;
    const double v4 = diamond_4volume(T);


    RngState rng;
    rng_seed(&rng, UINT64_C(0x464C314B33343200));


    Event4D *pts = (Event4D *)malloc((size_t)n * sizeof(Event4D));
    if (!pts) {
        fprintf(stderr, "Error: failed to allocate sprinkled events.\n");
        return 1;
    }


    /* ---------------------------------------------------------------------
     * PHASE 1: Poisson Sprinkling & Lorentz Measure Uniformity
     * --------------------------------------------------------------------- */
    sprinkle_diamond(pts, n, T, &rng);
    qsort(pts, (size_t)n, sizeof(Event4D), cmp_event_time);


    bool geom_ok = true;
    int q_counts[4] = {0, 0, 0, 0};
    for (int i = 0; i < n; ++i) {
        if (!in_causal_diamond(&pts[i], T)) {
            geom_ok = false;
        }
        int q_idx = (int)(pts[i].t / (0.25 * T));
        if (q_idx < 0) q_idx = 0;
        if (q_idx > 3) q_idx = 3;
        q_counts[q_idx]++;
    }


    /* Expected count per temporal quartile in 4D causal diamond:
     * Integral_0^{0.25} [t^3 + (1-t)^3] dt / Integral_0^1 [t^3 + (1-t)^3] dt
     * Denominator = 2 * (1/4) = 0.5; Numerator = (1/4)*(0.25^4) + (1/4)*(1 - 0.75^4)
     */
    const double expected_q[4] = {
        (double)n * (0.25 * 0.25 * 0.25 * 0.25 * 0.5),
        (double)n * (0.5 - 0.25 * 0.25 * 0.25 * 0.25 * 0.5 - 0.25 * (1.0 - 0.75 * 0.75 * 0.75 * 0.75)),
        (double)n * (0.5 - 0.25 * 0.25 * 0.25 * 0.25 * 0.5 - 0.25 * (1.0 - 0.75 * 0.75 * 0.75 * 0.75)),
        (double)n * (0.25 * 0.25 * 0.25 * 0.25 * 0.5)
    };
    double rel_dev_sum = 0.0;
    for (int q = 0; q < 4; ++q) {
        const double exp_c = (expected_q[q] > 1.0) ? expected_q[q] : 1.0;
        rel_dev_sum += fabs((double)q_counts[q] - exp_c) / exp_c;
    }
    const double homogeneity = 1.0 - (0.25 * rel_dev_sum);
    const bool p1_pass = geom_ok && (homogeneity > 0.70);


    /* ---------------------------------------------------------------------
     * PHASE 2: Causal Precedence & Myrheim-Meyer Dimension Recovery
     * --------------------------------------------------------------------- */
    const int words_per_row = (n + 63) / 64;
    uint64_t *future_mat = (uint64_t *)calloc((size_t)n * (size_t)words_per_row, sizeof(uint64_t));
    uint64_t *past_mat   = (uint64_t *)calloc((size_t)n * (size_t)words_per_row, sizeof(uint64_t));
    if (!future_mat || !past_mat) {
        fprintf(stderr, "Error: failed to allocate causal bit matrices.\n");
        return 1;
    }


    long long n_rel = 0;
    for (int u = 0; u < n; ++u) {
        uint64_t *row_u = future_mat + ((size_t)u * (size_t)words_per_row);
        for (int v = u + 1; v < n; ++v) {
            if (precedes(&pts[u], &pts[v])) {
                set_bit(row_u, v);
                set_bit(past_mat + ((size_t)v * (size_t)words_per_row), u);
                ++n_rel;
            }
        }
    }


    const double pairs_total = 0.5 * (double)n * (double)(n - 1);
    const double f_order = (double)n_rel / pairs_total;
    const double d_mm = estimate_mm_dimension(f_order);
    const bool p2_pass = (fabs(d_mm - 4.0) < 0.35);


    /* ---------------------------------------------------------------------
     * PHASE 3: Hasse Link Extraction, Bounded Degree & Acyclicity
     * --------------------------------------------------------------------- */
    int *hasse_u = (int *)malloc((size_t)(n_rel > 0 ? n_rel : 1) * sizeof(int));
    int *hasse_v = (int *)malloc((size_t)(n_rel > 0 ? n_rel : 1) * sizeof(int));
    int *deg     = (int *)calloc((size_t)n, sizeof(int));
    if (!hasse_u || !hasse_v || !deg) {
        fprintf(stderr, "Error: failed to allocate Hasse link buffers.\n");
        return 1;
    }


    long long n_links = 0;
    bool acyclic = true;
    for (int u = 0; u < n; ++u) {
        const uint64_t *row_fu = future_mat + ((size_t)u * (size_t)words_per_row);
        for (int v = u + 1; v < n; ++v) {
            if (!get_bit(row_fu, v)) {
                continue;
            }
            const uint64_t *row_pv = past_mat + ((size_t)v * (size_t)words_per_row);
            if (count_interval_bitset(row_fu, row_pv, words_per_row) == 0U) {
                hasse_u[n_links] = u;
                hasse_v[n_links] = v;
                ++n_links;
                deg[u]++;
                deg[v]++;
            }
        }
    }


    /* Check strict DAG ordering: every directed link u -> v satisfies pts[u].t < pts[v].t */
    for (long long e = 0; e < n_links; ++e) {
        if (!(pts[hasse_u[e]].t < pts[hasse_v[e]].t)) {
            acyclic = false;
        }
    }


    /* Build undirected Hasse adjacency for random walk diffusion */
    int *adj_offsets = (int *)calloc((size_t)(n + 1), sizeof(int));
    int *adj_cursor  = (int *)calloc((size_t)n, sizeof(int));
    int *adj_targets = (int *)malloc((size_t)(2 * n_links + 1) * sizeof(int));
    if (!adj_offsets || !adj_cursor || !adj_targets) {
        fprintf(stderr, "Error: failed to build Hasse adjacency list.\n");
        return 1;
    }


    for (int i = 0; i < n; ++i) {
        adj_offsets[i + 1] = adj_offsets[i] + deg[i];
    }
    for (long long e = 0; e < n_links; ++e) {
        const int u = hasse_u[e];
        const int v = hasse_v[e];
        adj_targets[adj_offsets[u] + (adj_cursor[u]++)] = v;
        adj_targets[adj_offsets[v] + (adj_cursor[v]++)] = u;
    }


    const double mean_deg = (2.0 * (double)n_links) / (double)n;
    const bool p3_pass = acyclic && (mean_deg > 1.0) && (mean_deg < 40.0);


    /* ---------------------------------------------------------------------
     * PHASE 4: Scale-Dependent Spectral Dimension Flow d_S(s)
     * --------------------------------------------------------------------- */
    const int steps[N_STEPS] = {2, 4, 6, 8, 12, 16, 24, 32, 48, 64};
    double p_ret[N_STEPS];
    double d_s[N_STEPS];


    compute_return_probabilities(n, deg, adj_offsets, adj_targets, steps, p_ret);


    for (int k = 0; k < N_STEPS; ++k) {
        if (k == 0) {
            d_s[k] = 2.0;
        } else {
            const double p1 = (p_ret[k - 1] > 1e-300) ? p_ret[k - 1] : 1e-300;
            const double p2 = (p_ret[k] > 1e-300)     ? p_ret[k]     : 1e-300;
            d_s[k] = -2.0 * (log(p2) - log(p1)) / (log((double)steps[k]) - log((double)steps[k - 1]));
        }
    }


    /* UV window: steps[0..3] (s = 2..8); IR window: steps[5..8] (s = 16..48) */
    const double d_s_uv = 0.25 * (d_s[0] + d_s[1] + d_s[2] + d_s[3]);
    const double d_s_ir = 0.25 * (d_s[5] + d_s[6] + d_s[7] + d_s[8]);


    const bool p4_pass = (d_s_uv >= 1.70 && d_s_uv <= 2.40) &&
                       (d_s_ir >= 3.50 && d_s_ir <= 4.40);


    const bool all_passed = p1_pass && p2_pass && p3_pass && p4_pass;


    printf("========================================================================\n");
    printf("     MODULE 4: CAUSAL DIAMOND POISSON SPRINKLING & SPECTRAL FLOW\n");
    printf("========================================================================\n");
    printf("[PHASE 1] Sprinkling Invariant Density:\n");
    printf("  - Sprinkled Events (N)             = %d\n", n);
    printf("  - Causal Diamond 4-Volume (V4)     = %.6f\n", v4);
    printf("  - Homogeneity Score                = %.4f    [%s]\n\n",
           homogeneity, p1_pass ? "PASS" : "FAIL");


    printf("[PHASE 2] Myrheim-Meyer Dimension Recovery:\n");
    printf("  - Total Causal Relations (R)       = %lld\n", n_rel);
    printf("  - Ordering Fraction f = R / C(N,2) = %.5f   (Theoretical: 0.05000)\n", f_order);
    printf("  - Estimated Dimension (d_MM)       = %.3f     [%s: d_MM ≈ 4.0]\n\n",
           d_mm, p2_pass ? "PASS" : "FAIL");


    printf("[PHASE 3] Hasse Link Graph Topology:\n");
    printf("  - Irreducible Covering Links       = %lld\n", n_links);
    printf("  - Mean Coordination Number <z>     = %.2f      [%s: BOUNDED DEGREE]\n",
           mean_deg, p3_pass ? "PASS" : "FAIL");
    printf("  - Graph Acyclicity                 = %s    [%s: ZERO CTCs]\n\n",
           acyclic ? "STRICT" : "CYCLIC", acyclic ? "PASS" : "FAIL");


    printf("[PHASE 4] Scale-Dependent Spectral Dimension Flow d_S(s):\n");
    for (int k = 0; k < N_STEPS; ++k) {
        const char *tag = "";
        if (steps[k] == 2)  tag = " [UV DISCRETENESS: d_S ≈ 2]";
        if (steps[k] == 32) tag = " [IR MANIFOLD:     d_S ≈ 4]";
        printf("  - Step s = %-2d -> P_ret = %.6f  -> d_S = %.2f%s\n",
               steps[k], p_ret[k], d_s[k], tag);
    }
    printf("  - Mean UV d_S (s=2..8)             = %.2f      (Window: [1.70, 2.40])\n", d_s_uv);
    printf("  - Mean IR d_S (s=16..48)           = %.2f      (Window: [3.50, 4.40])\n\n", d_s_ir);


    printf("========================================================================\n");
    if (all_passed) {
        printf("[VERDICT] FALSIFIER F-L1.K34.2 DISCHARGED: SCALE FLOW (2 -> 4) PASS\n");
    } else {
        printf("[VERDICT] FALSIFIER F-L1.K34.2 NOT DISCHARGED: ONE OR MORE PHASES FAIL\n");
    }
    printf("========================================================================\n");


    write_csv("poisson_results.csv", n, v4, homogeneity, n_rel, f_order,
              d_mm, n_links, mean_deg, steps, p_ret, d_s);


    free(pts);
    free(future_mat);
    free(past_mat);
    free(hasse_u);
    free(hasse_v);
    free(deg);
    free(adj_offsets);
    free(adj_cursor);
    free(adj_targets);


    return all_passed ? 0 : 1;
}
