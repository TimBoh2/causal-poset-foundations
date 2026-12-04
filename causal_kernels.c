/*
 * causal_kernels.c
 * Module 1: The Seven Certified C99 Bit-Level Poset Kernels (K_C99) + Unit Test Harness
 * Standard: Strict ANSI C99 (-std=c99 -Wall -Wextra -O3)
 * Dependencies: Standard C library only (<stdio.h>, <stdlib.h>, <stdint.h>, <stdbool.h>, <math.h>, <time.h>)
 *
 * Adjacency Matrix Layout:
 *   Row-major dense bitset representing a strict partial order (u < v).
 *   Each row u occupies `words_per_row = (n_nodes + 63) / 64` uint64_t words,
 *   encoding the strict future cone J+(u) = { w in V | u < w }.
 */


#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <stdbool.h>
#include <math.h>
#include <time.h>


/* =========================================================================
 * KERNEL 1: Fast 64-bit Hamming Weight
 * ========================================================================= */
static uint64_t popcount64_swar(uint64_t x) {
    x = x - ((x >> 1) & UINT64_C(0x5555555555555555));
    x = (x & UINT64_C(0x3333333333333333)) + ((x >> 2) & UINT64_C(0x3333333333333333));
    x = (x + (x >> 4)) & UINT64_C(0x0F0F0F0F0F0F0F0F);
    return (x * UINT64_C(0x0101010101010101)) >> 56;
}


uint64_t popcount64(uint64_t x) {
#if defined(__GNUC__) || defined(__clang__)
    return (uint64_t)__builtin_popcountll((unsigned long long)x);
#else
    return popcount64_swar(x);
#endif
}


/* =========================================================================
 * KERNEL 2: Dense Bit-Array Accessor & Mutator
 * ========================================================================= */
int bit(const uint64_t *array, size_t index) {
    return (int)((array[index >> 6] >> (index & 63U)) & UINT64_C(1));
}


void bit_set(uint64_t *array, size_t index, int val) {
    if (val) {
        array[index >> 6] |= (UINT64_C(1) << (index & 63U));
    } else {
        array[index >> 6] &= ~(UINT64_C(1) << (index & 63U));
    }
}


/* =========================================================================
 * KERNEL 3: Periodic Boundary Coordinate Wrapping
 * ========================================================================= */
int64_t wrap(int64_t x, int64_t period) {
    if (period <= 0) {
        return 0;
    }
    int64_t r = x % period;
    return (r < 0) ? (r + period) : r;
}


/* =========================================================================
 * KERNEL 4: Antichain / Bitmask Cardinality
 * ========================================================================= */
size_t count_nonzero(const uint64_t *vec, size_t words) {
    size_t total = 0;
    for (size_t i = 0; i < words; ++i) {
        total += (size_t)popcount64(vec[i]);
    }
    return total;
}


/* =========================================================================
 * KERNEL 5: Alexandrov Causal Diamond Cardinality |I(u, v)|
 *   |I(u, v)| = |{ w in V | u < w < v }|
 *   Computed via bitwise AND intersection of future cone J+(u) and past cone J-(v).
 * ========================================================================= */
size_t count_intervals(size_t u, size_t v, const uint64_t *causal_matrix, size_t n_nodes) {
    if (u >= n_nodes || v >= n_nodes || u == v) {
        return 0;
    }
    const size_t words_per_row = (n_nodes + 63U) / 64U;
    const uint64_t *future_u = causal_matrix + (u * words_per_row);


    /* Fast exit: in a transitive poset, u < w < v requires u < v. */
    if (!bit(future_u, v)) {
        return 0;
    }


    size_t total = 0;
    for (size_t w_idx = 0; w_idx < words_per_row; ++w_idx) {
        uint64_t fu_word = future_u[w_idx];
        if (fu_word == 0) {
            continue;
        }
        /* Assemble 64-bit slice of the past cone J-(v) for nodes [base, limit). */
        uint64_t past_v_word = 0;
        const size_t base = w_idx << 6;
        const size_t limit = (base + 64U < n_nodes) ? (base + 64U) : n_nodes;
        for (size_t w = base; w < limit; ++w) {
            if (w == u || w == v) {
                continue;
            }
            const uint64_t *row_w = causal_matrix + (w * words_per_row);
            if (bit(row_w, v)) {
                past_v_word |= (UINT64_C(1) << (w - base));
            }
        }
        total += (size_t)popcount64(fu_word & past_v_word);
    }
    return total;
}


/* =========================================================================
 * KERNEL 6: Hasse Irreducible Cover Relation Detector (u <* v)
 *   Returns 1 iff u < v and |I(u, v)| == 0; otherwise 0.
 * ========================================================================= */
size_t hasse_links(size_t u, size_t v, const uint64_t *causal_matrix, size_t n_nodes) {
    if (u >= n_nodes || v >= n_nodes || u == v) {
        return 0;
    }
    const size_t words_per_row = (n_nodes + 63U) / 64U;
    const uint64_t *future_u = causal_matrix + (u * words_per_row);
    if (!bit(future_u, v)) {
        return 0;
    }
    return (count_intervals(u, v, causal_matrix, n_nodes) == 0U) ? 1U : 0U;
}


/* =========================================================================
 * KERNEL 7: Discrete Proper-Time Interval Myrheim-Meyer Volume Estimator
 *   Returns closed discrete Alexandrov interval volume V(u, v) = |I(u, v)| + 2
 *   for causally related pairs u < v, and 0.0 otherwise.
 * ========================================================================= */
double interval_size(size_t u, size_t v, const uint64_t *causal_matrix, size_t n_nodes) {
    if (u >= n_nodes || v >= n_nodes || u == v) {
        return 0.0;
    }
    const size_t words_per_row = (n_nodes + 63U) / 64U;
    const uint64_t *future_u = causal_matrix + (u * words_per_row);
    if (!bit(future_u, v)) {
        return 0.0;
    }
    return (double)(count_intervals(u, v, causal_matrix, n_nodes) + 2U);
}


/* =========================================================================
 * UNIT TEST HARNESS
 * ========================================================================= */
static void zero_matrix(uint64_t *mat, size_t n_nodes) {
    const size_t words = n_nodes * ((n_nodes + 63U) / 64U);
    for (size_t i = 0; i < words; ++i) {
        mat[i] = 0;
    }
}


static void add_relation(uint64_t *mat, size_t n_nodes, size_t u, size_t v) {
    const size_t words_per_row = (n_nodes + 63U) / 64U;
    bit_set(mat + (u * words_per_row), v, 1);
}


static bool assert_check(bool cond, const char *label) {
    if (!cond) {
        fprintf(stderr, "[FAIL] %s\n", label);
        return false;
    }
    return true;
}


int main(void) {
    bool all_ok = true;


    /* --- Audit 1: popcount64 --- */
    {
        bool ok = true;
        ok &= assert_check(popcount64(UINT64_C(0)) == 0U, "popcount64(0)");
        ok &= assert_check(popcount64(UINT64_C(1)) == 1U, "popcount64(1)");
        ok &= assert_check(popcount64(UINT64_C(0xFFFFFFFFFFFFFFFF)) == 64U, "popcount64(all-ones)");
        ok &= assert_check(popcount64(UINT64_C(0xAAAAAAAAAAAAAAAA)) == 32U, "popcount64(alternating)");
        ok &= assert_check(popcount64(UINT64_C(0x123456789ABCDEF0)) == popcount64_swar(UINT64_C(0x123456789ABCDEF0)),
                           "popcount64 == swar fallback");
        printf("Kernel 1 [popcount64]      : %s\n", ok ? "PASS" : "FAIL");
        all_ok &= ok;
    }


    /* --- Audit 2: bit & bit_set --- */
    {
        bool ok = true;
        uint64_t buf[2] = {0, 0};
        bit_set(buf, 0, 1);
        bit_set(buf, 63, 1);
        bit_set(buf, 64, 1);
        bit_set(buf, 127, 1);
        ok &= assert_check(bit(buf, 0) == 1 && bit(buf, 1) == 0, "bit(0/1)");
        ok &= assert_check(bit(buf, 63) == 1 && bit(buf, 64) == 1, "bit(63/64 word boundary)");
        ok &= assert_check(bit(buf, 127) == 1, "bit(127)");
        bit_set(buf, 64, 0);
        ok &= assert_check(bit(buf, 64) == 0 && bit(buf, 127) == 1, "bit_set clear");
        printf("Kernel 2 [bit / bit_set]   : %s\n", ok ? "PASS" : "FAIL");
        all_ok &= ok;
    }


    /* --- Audit 3: wrap --- */
    {
        bool ok = true;
        ok &= assert_check(wrap(0, 8) == 0, "wrap(0, 8)");
        ok &= assert_check(wrap(8, 8) == 0, "wrap(8, 8)");
        ok &= assert_check(wrap(-1, 8) == 7, "wrap(-1, 8)");
        ok &= assert_check(wrap(-9, 8) == 7, "wrap(-9, 8)");
        ok &= assert_check(wrap(25, 12) == 1, "wrap(25, 12)");
        printf("Kernel 3 [wrap]            : %s\n", ok ? "PASS" : "FAIL");
        all_ok &= ok;
    }


    /* --- Audit 4: count_nonzero --- */
    {
        bool ok = true;
        uint64_t vec[3] = {UINT64_C(0x000000000000000F), UINT64_C(0), UINT64_C(0x8000000000000001)};
        ok &= assert_check(count_nonzero(vec, 3) == 6U, "count_nonzero multi-word");
        printf("Kernel 4 [count_nonzero]   : %s\n", ok ? "PASS" : "FAIL");
        all_ok &= ok;
    }


    /* --- Construct Deterministic Test Posets --- */
    /* (a) 4-Chain: 0 < 1 < 2 < 3 */
    uint64_t chain4[4];
    zero_matrix(chain4, 4);
    for (size_t u = 0; u < 4; ++u) {
        for (size_t v = u + 1; v < 4; ++v) {
            add_relation(chain4, 4, u, v);
        }
    }


    /* (b) 4-Antichain: no relations */
    uint64_t anti4[4];
    zero_matrix(anti4, 4);


    /* (c) 5-Node Alexandrov Diamond: 0 < {1, 2, 3} < 4 */
    uint64_t diamond5[5];
    zero_matrix(diamond5, 5);
    add_relation(diamond5, 5, 0, 1);
    add_relation(diamond5, 5, 0, 2);
    add_relation(diamond5, 5, 0, 3);
    add_relation(diamond5, 5, 0, 4);
    add_relation(diamond5, 5, 1, 4);
    add_relation(diamond5, 5, 2, 4);
    add_relation(diamond5, 5, 3, 4);


    /* (d) 6-Node Crown Poset S_3^0: {0,1,2} < {3,4,5} excluding (0,3),(1,4),(2,5) */
    uint64_t crown6[6];
    zero_matrix(crown6, 6);
    add_relation(crown6, 6, 0, 4);
    add_relation(crown6, 6, 0, 5);
    add_relation(crown6, 6, 1, 3);
    add_relation(crown6, 6, 1, 5);
    add_relation(crown6, 6, 2, 3);
    add_relation(crown6, 6, 2, 4);


    /* --- Audit 5: count_intervals --- */
    {
        bool ok = true;
        ok &= assert_check(count_intervals(0, 3, chain4, 4) == 2U, "chain4 |I(0,3)| == 2");
        ok &= assert_check(count_intervals(0, 2, chain4, 4) == 1U, "chain4 |I(0,2)| == 1");
        ok &= assert_check(count_intervals(0, 1, chain4, 4) == 0U, "chain4 |I(0,1)| == 0");
        ok &= assert_check(count_intervals(3, 0, chain4, 4) == 0U, "chain4 |I(3,0)| == 0");
        ok &= assert_check(count_intervals(0, 3, anti4, 4) == 0U, "anti4 |I(0,3)| == 0");
        ok &= assert_check(count_intervals(0, 4, diamond5, 5) == 3U, "diamond5 |I(0,4)| == 3");
        ok &= assert_check(count_intervals(1, 2, diamond5, 5) == 0U, "diamond5 |I(1,2)| == 0");
        ok &= assert_check(count_intervals(0, 4, crown6, 6) == 0U, "crown6 |I(0,4)| == 0");
        printf("Kernel 5 [count_intervals] : %s\n", ok ? "PASS" : "FAIL");
        all_ok &= ok;
    }


    /* --- Audit 6: hasse_links --- */
    {
        bool ok = true;
        size_t chain_links = 0;
        for (size_t u = 0; u < 4; ++u) {
            for (size_t v = 0; v < 4; ++v) {
                chain_links += hasse_links(u, v, chain4, 4);
            }
        }
        ok &= assert_check(chain_links == 3U, "chain4 total Hasse links == 3");
        ok &= assert_check(hasse_links(0, 1, chain4, 4) == 1U, "chain4 0 <* 1");
        ok &= assert_check(hasse_links(0, 2, chain4, 4) == 0U, "chain4 !(0 <* 2)");


        size_t anti_links = 0;
        for (size_t u = 0; u < 4; ++u) {
            for (size_t v = 0; v < 4; ++v) {
                anti_links += hasse_links(u, v, anti4, 4);
            }
        }
        ok &= assert_check(anti_links == 0U, "anti4 total Hasse links == 0");


        size_t diamond_links = 0;
        for (size_t u = 0; u < 5; ++u) {
            for (size_t v = 0; v < 5; ++v) {
                diamond_links += hasse_links(u, v, diamond5, 5);
            }
        }
        ok &= assert_check(diamond_links == 6U, "diamond5 total Hasse links == 6");
        ok &= assert_check(hasse_links(0, 4, diamond5, 5) == 0U, "diamond5 !(0 <* 4)");


        size_t crown_links = 0;
        for (size_t u = 0; u < 6; ++u) {
            for (size_t v = 0; v < 6; ++v) {
                crown_links += hasse_links(u, v, crown6, 6);
            }
        }
        ok &= assert_check(crown_links == 6U, "crown6 total Hasse links == 6");
        printf("Kernel 6 [hasse_links]     : %s\n", ok ? "PASS" : "FAIL");
        all_ok &= ok;
    }


    /* --- Audit 7: interval_size --- */
    {
        bool ok = true;
        ok &= assert_check(fabs(interval_size(0, 3, chain4, 4) - 4.0) < 1e-12, "chain4 V(0,3) == 4.0");
        ok &= assert_check(fabs(interval_size(0, 1, chain4, 4) - 2.0) < 1e-12, "chain4 V(0,1) == 2.0");
        ok &= assert_check(fabs(interval_size(0, 3, anti4, 4) - 0.0) < 1e-12, "anti4 V(0,3) == 0.0");
        ok &= assert_check(fabs(interval_size(0, 4, diamond5, 5) - 5.0) < 1e-12, "diamond5 V(0,4) == 5.0");
        ok &= assert_check(fabs(interval_size(0, 5, crown6, 6) - 2.0) < 1e-12, "crown6 V(0,5) == 2.0");
        printf("Kernel 7 [interval_size]   : %s\n", ok ? "PASS" : "FAIL");
        all_ok &= ok;
    }


    if (all_ok) {
        printf("[K_C99 AUDIT: ALL 7 KERNELS PASS]\n");
        return 0;
    }
    fprintf(stderr, "[K_C99 AUDIT: FAILURE DETECTED]\n");
    return 1;
}
