/*
 * rbim_nishimori.c
 * Module 2: 2D RBIM Nishimori Line Monte Carlo Simulator + Binder Cumulant Crossing
 * Standard: Strict ANSI C99 (-std=c99 -Wall -Wextra -O3)
 * Dependencies: Standard C library only (<stdio.h>, <stdlib.h>, <stdint.h>, <stdbool.h>, <math.h>, <time.h>)
 *
 * Topologies (periodic boundary conditions):
 *   Mode 0 (square)    : L x L sites, coordination z = 4 (2*L^2 bonds)
 *   Mode 1 (honeycomb) : 2 * L^2 sites, coordination z = 3 (3*L^2 bonds)
 *   Mode 2 (heavyhex)  : 5 * L^2 sites, degree-3 vertices + degree-2 edge bridges (6*L^2 bonds)
 *
 * CLI Usage:
 *   ./rbim_sim [--lattice square|honeycomb|heavyhex|all] [--quick]
 *              [--output rbim_results.csv] [--seed 42] [--beta-sinh]
 */


#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <stdbool.h>
#include <math.h>
#include <time.h>


#define MAX_DEG 4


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
    rng->s[0] = splitmix64_next(&sm);
    rng->s[1] = splitmix64_next(&sm);
    rng->s[2] = splitmix64_next(&sm);
    rng->s[3] = splitmix64_next(&sm);
}


static inline uint64_t rotl64(const uint64_t x, int k) {
    return (x << k) | (x >> (64 - k));
}


static inline uint64_t rng_next_u64(RngState *rng) {
    const uint64_t result = rotl64(rng->s[1] * 5U, 7) * 9U;
    const uint64_t t = rng->s[1] << 17;


    rng->s[2] ^= rng->s[0];
    rng->s[3] ^= rng->s[1];
    rng->s[1] ^= rng->s[2];
    rng->s[0] ^= rng->s[3];
    rng->s[2] ^= t;
    rng->s[3] = rotl64(rng->s[3], 45);
    return result;
}


/* Uniform double in [0, 1) using top 53 bits */
static inline double rng_uniform(RngState *rng) {
    return (double)(rng_next_u64(rng) >> 11) * (1.0 / 9007199254740992.0);
}


/* =========================================================================
 * Minimal String Helper (avoids <string.h> to stay within requested headers)
 * ========================================================================= */
static bool str_eq(const char *a, const char *b) {
    while (*a != '\0' && *b != '\0') {
        if (*a != *b) {
            return false;
        }
        ++a;
        ++b;
    }
    return (*a == '\0' && *b == '\0');
}


/* =========================================================================
 * Lattice Graph Structure
 * ========================================================================= */
typedef enum {
    LATTICE_SQUARE = 0,
    LATTICE_HONEYCOMB = 1,
    LATTICE_HEAVYHEX = 2
} LatticeMode;


typedef struct {
    int u;
    int v;
    int slot_u;
    int slot_v;
} Edge;


typedef struct {
    int n_sites;
    int n_edges;
    int *deg;
    int (*nbr)[MAX_DEG];
    int8_t (*J)[MAX_DEG];
    Edge *edges;
} Lattice;


static const char *lattice_name(LatticeMode mode) {
    switch (mode) {
        case LATTICE_SQUARE:    return "square";
        case LATTICE_HONEYCOMB: return "honeycomb";
        case LATTICE_HEAVYHEX:  return "heavyhex";
        default:                return "unknown";
    }
}


static void lattice_add_edge(Lattice *lat, int u, int v, int *edge_cursor) {
    int su = lat->deg[u]++;
    int sv = lat->deg[v]++;
    lat->nbr[u][su] = v;
    lat->nbr[v][sv] = u;
    lat->J[u][su] = 1;
    lat->J[v][sv] = 1;


    Edge *e = &lat->edges[(*edge_cursor)++];
    e->u = u;
    e->v = v;
    e->slot_u = su;
    e->slot_v = sv;
}


static bool lattice_build(Lattice *lat, LatticeMode mode, int L) {
    int n_sites = 0;
    int n_edges = 0;


    if (mode == LATTICE_SQUARE) {
        n_sites = L * L;
        n_edges = 2 * L * L;
    } else if (mode == LATTICE_HONEYCOMB) {
        n_sites = 2 * L * L;
        n_edges = 3 * L * L;
    } else if (mode == LATTICE_HEAVYHEX) {
        n_sites = 5 * L * L;
        n_edges = 6 * L * L;
    } else {
        return false;
    }


    lat->n_sites = n_sites;
    lat->n_edges = n_edges;
    lat->deg = (int *)calloc((size_t)n_sites, sizeof(int));
    lat->nbr = (int (*)[MAX_DEG])calloc((size_t)n_sites, sizeof(int[MAX_DEG]));
    lat->J = (int8_t (*)[MAX_DEG])calloc((size_t)n_sites, sizeof(int8_t[MAX_DEG]));
    lat->edges = (Edge *)calloc((size_t)n_edges, sizeof(Edge));


    if (!lat->deg || !lat->nbr || !lat->J || !lat->edges) {
        return false;
    }


    int ec = 0;
    if (mode == LATTICE_SQUARE) {
        for (int y = 0; y < L; ++y) {
            for (int x = 0; x < L; ++x) {
                int u = y * L + x;
                int right = y * L + ((x + 1) % L);
                int down = ((y + 1) % L) * L + x;
                lattice_add_edge(lat, u, right, &ec);
                lattice_add_edge(lat, u, down, &ec);
            }
        }
    } else if (mode == LATTICE_HONEYCOMB) {
        /* 2 sites per cell: A = (cell*2 + 0), B = (cell*2 + 1) */
        for (int y = 0; y < L; ++y) {
            for (int x = 0; x < L; ++x) {
                int cell = y * L + x;
                int a = cell * 2;
                int b_same = cell * 2 + 1;
                int b_left = (y * L + ((x + L - 1) % L)) * 2 + 1;
                int b_down = (((y + L - 1) % L) * L + x) * 2 + 1;
                lattice_add_edge(lat, a, b_same, &ec);
                lattice_add_edge(lat, a, b_left, &ec);
                lattice_add_edge(lat, a, b_down, &ec);
            }
        }
    } else if (mode == LATTICE_HEAVYHEX) {
        /*
         * 5 sites per cell:
         *   0: A (deg 3), 1: B (deg 3),
         *   2: E0 bridge (A <-> B same cell),
         *   3: E1 bridge (A <-> B left cell),
         *   4: E2 bridge (A <-> B down cell).
         */
        for (int y = 0; y < L; ++y) {
            for (int x = 0; x < L; ++x) {
                int cell = y * L + x;
                int a = cell * 5 + 0;
                int b_same = cell * 5 + 1;
                int e0 = cell * 5 + 2;
                int e1 = cell * 5 + 3;
                int e2 = cell * 5 + 4;
                int b_left = (y * L + ((x + L - 1) % L)) * 5 + 1;
                int b_down = (((y + L - 1) % L) * L + x) * 5 + 1;


                lattice_add_edge(lat, a, e0, &ec);
                lattice_add_edge(lat, e0, b_same, &ec);


                lattice_add_edge(lat, a, e1, &ec);
                lattice_add_edge(lat, e1, b_left, &ec);


                lattice_add_edge(lat, a, e2, &ec);
                lattice_add_edge(lat, e2, b_down, &ec);
            }
        }
    }


    return (ec == n_edges);
}


static void lattice_free(Lattice *lat) {
    free(lat->deg);
    free(lat->nbr);
    free(lat->J);
    free(lat->edges);
    lat->deg = NULL;
    lat->nbr = NULL;
    lat->J = NULL;
    lat->edges = NULL;
}


/* =========================================================================
 * Nishimori Inverse Temperature beta(p)
 *   Standard exact Nishimori line: exp(2*beta) = (1 - p) / p
 *   Optional --beta-sinh mode:     sinh(2*beta) = (1 - p) / p
 * ========================================================================= */
static double nishimori_beta(double p, bool use_sinh_form) {
    const double ratio = (1.0 - p) / p;
    if (use_sinh_form) {
        return 0.5 * log(ratio + sqrt(ratio * ratio + 1.0));
    }
    return 0.5 * log(ratio);
}


/* =========================================================================
 * Monte Carlo Engine (Quenched +/-J Disorder + Heat-Bath Sweeps)
 * ========================================================================= */
static void quench_disorder(Lattice *lat, double p, RngState *rng) {
    for (int e = 0; e < lat->n_edges; ++e) {
        const Edge *ed = &lat->edges[e];
        const int8_t jval = (rng_uniform(rng) < p) ? (int8_t)-1 : (int8_t)1;
        lat->J[ed->u][ed->slot_u] = jval;
        lat->J[ed->v][ed->slot_v] = jval;
    }
}


static void heatbath_sweep(const Lattice *lat, int8_t *spins, const double prob_plus[9], RngState *rng) {
    const int n = lat->n_sites;
    for (int i = 0; i < n; ++i) {
        int h = 0;
        const int d = lat->deg[i];
        for (int k = 0; k < d; ++k) {
            h += (int)lat->J[i][k] * (int)spins[lat->nbr[i][k]];
        }
        spins[i] = (rng_uniform(rng) < prob_plus[h + 4]) ? (int8_t)1 : (int8_t)-1;
    }
}


static void simulate_point(
    LatticeMode mode,
    int L,
    double p,
    int n_realizations,
    int n_therm,
    int n_meas,
    bool use_sinh_form,
    RngState *rng,
    FILE *out_csv
) {
    Lattice lat;
    if (!lattice_build(&lat, mode, L)) {
        fprintf(stderr, "Error: failed to allocate lattice %s L=%d\n", lattice_name(mode), L);
        exit(1);
    }


    int8_t *spins = (int8_t *)malloc((size_t)lat.n_sites * sizeof(int8_t));
    if (!spins) {
        fprintf(stderr, "Error: failed to allocate spin array\n");
        lattice_free(&lat);
        exit(1);
    }


    const double beta = nishimori_beta(p, use_sinh_form);
    double prob_plus[9];
    for (int h = -4; h <= 4; ++h) {
        prob_plus[h + 4] = 1.0 / (1.0 + exp(-2.0 * beta * (double)h));
    }


    double sum_m2 = 0.0;
    double sum_m4 = 0.0;
    const double inv_n = 1.0 / (double)lat.n_sites;
    const long total_samples = (long)n_realizations * (long)n_meas;


    for (int r = 0; r < n_realizations; ++r) {
        quench_disorder(&lat, p, rng);


        /* Ferromagnetic initialization (gauge-consistent with Nishimori equilibrium) */
        for (int i = 0; i < lat.n_sites; ++i) {
            spins[i] = 1;
        }


        for (int t = 0; t < n_therm; ++t) {
            heatbath_sweep(&lat, spins, prob_plus, rng);
        }


        for (int t = 0; t < n_meas; ++t) {
            heatbath_sweep(&lat, spins, prob_plus, rng);
            long mag = 0;
            for (int i = 0; i < lat.n_sites; ++i) {
                mag += (long)spins[i];
            }
            const double m = (double)mag * inv_n;
            const double m2 = m * m;
            sum_m2 += m2;
            sum_m4 += m2 * m2;
        }
    }


    const double avg_m2 = sum_m2 / (double)total_samples;
    const double avg_m4 = sum_m4 / (double)total_samples;
    const double u4 = (avg_m2 > 0.0) ? (0.5 * (3.0 - (avg_m4 / (avg_m2 * avg_m2)))) : 0.0;


    printf("%s,%.4f,%d,%ld,%.8f,%.8f,%.8f\n",
           lattice_name(mode), p, L, total_samples, avg_m2, avg_m4, u4);
    fflush(stdout);


    if (out_csv) {
        fprintf(out_csv, "%s,%.4f,%d,%ld,%.8f,%.8f,%.8f\n",
                lattice_name(mode), p, L, total_samples, avg_m2, avg_m4, u4);
        fflush(out_csv);
    }


    free(spins);
    lattice_free(&lat);
}


/* =========================================================================
 * Main Entry Point & CLI Dispatch
 * ========================================================================= */
int main(int argc, char **argv) {
    bool run_square = false;
    bool run_honeycomb = false;
    bool run_heavyhex = false;
    bool quick_mode = false;
    bool use_sinh_form = false;
    const char *output_path = NULL;
    uint64_t seed = UINT64_C(0x494E495348494D4F); /* Deterministic default seed */


    for (int i = 1; i < argc; ++i) {
        if (str_eq(argv[i], "--lattice") && (i + 1 < argc)) {
            const char *val = argv[++i];
            if (str_eq(val, "square")) {
                run_square = true;
            } else if (str_eq(val, "honeycomb")) {
                run_honeycomb = true;
            } else if (str_eq(val, "heavyhex")) {
                run_heavyhex = true;
            } else if (str_eq(val, "all")) {
                run_square = true;
                run_honeycomb = true;
                run_heavyhex = true;
            } else {
                fprintf(stderr, "Unknown lattice '%s'. Use square|honeycomb|heavyhex|all.\n", val);
                return 1;
            }
        } else if (str_eq(argv[i], "--quick")) {
            quick_mode = true;
        } else if (str_eq(argv[i], "--beta-sinh")) {
            use_sinh_form = true;
        } else if (str_eq(argv[i], "--output") && (i + 1 < argc)) {
            output_path = argv[++i];
        } else if (str_eq(argv[i], "--seed") && (i + 1 < argc)) {
            seed = (uint64_t)strtoull(argv[++i], NULL, 10);
        } else {
            fprintf(stderr,
                    "Usage: %s [--lattice square|honeycomb|heavyhex|all] [--quick] "
                    "[--output file.csv] [--seed N] [--beta-sinh]\n",
                    argv[0]);
            return 1;
        }
    }


    /* Default to square baseline if no --lattice flag is provided */
    if (!run_square && !run_honeycomb && !run_heavyhex) {
        run_square = true;
    }


    const int sizes[] = {8, 12, 16};
    const int n_sizes = (int)(sizeof(sizes) / sizeof(sizes[0]));


    const double p_grid_full[] = {0.03, 0.04, 0.05, 0.07, 0.08, 0.09, 0.10, 0.11, 0.12, 0.14};
    const double p_grid_quick[] = {0.04, 0.07, 0.09, 0.10, 0.11, 0.12, 0.14};
    const double *p_grid = quick_mode ? p_grid_quick : p_grid_full;
    const int n_p = quick_mode
        ? (int)(sizeof(p_grid_quick) / sizeof(p_grid_quick[0]))
        : (int)(sizeof(p_grid_full) / sizeof(p_grid_full[0]));


    const int n_real = quick_mode ? 40 : 200;
    const int n_therm = quick_mode ? 300 : 1000;
    const int n_meas = quick_mode ? 600 : 2000;


    FILE *out_csv = NULL;
    if (output_path) {
        out_csv = fopen(output_path, "w");
        if (!out_csv) {
            fprintf(stderr, "Error: cannot open output file '%s'\n", output_path);
            return 1;
        }
    }


    printf("lattice,p,L,samples,m2,m4,U4\n");
    if (out_csv) {
        fprintf(out_csv, "lattice,p,L,samples,m2,m4,U4\n");
    }


    RngState rng;
    rng_seed(&rng, seed);


    const LatticeMode modes[3] = {LATTICE_SQUARE, LATTICE_HONEYCOMB, LATTICE_HEAVYHEX};
    const bool enabled[3] = {run_square, run_honeycomb, run_heavyhex};


    for (int m = 0; m < 3; ++m) {
        if (!enabled[m]) {
            continue;
        }
        for (int ip = 0; ip < n_p; ++ip) {
            for (int il = 0; il < n_sizes; ++il) {
                simulate_point(modes[m], sizes[il], p_grid[ip],
                               n_real, n_therm, n_meas, use_sinh_form, &rng, out_csv);
            }
        }
    }


    if (out_csv) {
        fclose(out_csv);
    }
    return 0;
}
