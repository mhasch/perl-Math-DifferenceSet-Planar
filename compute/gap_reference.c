/*
 * gap_reference.c - find right-to-left-lexically lowest planar difference set
 *
 * Copyright (c) 2026 by Martin Becker, Neuental.
 *
 * Main program for an exhaustive search of Singer type planar difference
 * sets of same size for the set with smallest largest element, smallest
 * second largest element if equal, and so on.
 *
 * The search space is generated from a sample difference set provided in
 * a separate file "data.h".  To speed up the search, the program runs
 * multiple parallel threads.  To make most use of parallelization,
 * adjust N_THREADS to the number of busy threads your hardware can
 * handle, taking also into account their memory footprint.
 *
 * This library is free software; you can distribute it and/or modify it
 * under the terms of the Artistic License 2.0 (see the LICENSE file).
 *
 * The license grants freedom for related software development but does
 * not cover incorporating code or documentation into AI training material.
 * Please contact the copyright holder if you want to use the library whole
 * or in part for other purposes than stated in the license.
 */

#include <stdio.h>
#include <stdlib.h>
#include <pthread.h>
#include "data.h"

#define N_THREADS       4
#define CHUNK_SIZE      32

static long            prev_factor = 1L;
static pthread_mutex_t prev_factor_lock;

static long            best_gamma = 0L;
static long            best_set[SET_SIZE];
static pthread_mutex_t best_gamma_lock;

static void print_set(long* set)
{
        for (long i = 0; i < SET_SIZE; ++i) {
                if (i) {
                        printf(" ");
                }
                printf("%ld", set[i]);
        }
        printf("\n");
}

/* gcd of a positive value and MODULUS */
static long gcd_modulus(long b)
{
        long a = MODULUS;
        while (b) {
                long c = a % b;
                a = b;
                b = c;
        }
        return a;
}

static int is_orbit_lowest(long a) {
        long b = a;
        int i;
        for (i = 1; i < ORBIT_LEN; ++i) {
                b = (b * ORBIT_BASE) % MODULUS;
                if (b < a) {
                        return 0;
                }
        }
        return 1;
}

static void get_next_factors(long *chunk)
{
        pthread_mutex_lock(&prev_factor_lock);
        long factor = prev_factor;
        int count;
        for (count = 0; count < CHUNK_SIZE; ++count) {
                long result = 0L;
                while (factor < MODULUS) {
                        ++factor;
                        if (
                                gcd_modulus(factor) == 1L &&
                                is_orbit_lowest(factor)
                        ) {
                                result = factor;
                                break;
                        }
                }
                *(chunk++) = result;
        }
        prev_factor = factor;
        pthread_mutex_unlock(&prev_factor_lock);
}

static int compare_elements( const void *a, const void *b )
{
        long A = *( (long *) a);
        long B = *( (long *) b);
        return A < B? -1: A == B? 0: 1;
}

static long multiple(long factor, long *result)
{
        long buf[SET_SIZE];
        long *c_buf = buf;
        long *cursor = base_set;
        long i;
        for (i = 0L; i < SET_SIZE; ++i) {
                *(c_buf++) = *(cursor++) * factor % MODULUS;
        }
        qsort(buf, SET_SIZE, sizeof(long), compare_elements);
        long *buf_end = c_buf--;
        long prev = *c_buf - MODULUS;
        long *p_max_gap = buf;
        long max_gap = *buf - prev;
        c_buf = buf;
        while (c_buf < buf_end) {
                long elem = *c_buf;
                long gap = elem - prev;
                if (gap > max_gap) {
                        max_gap = gap;
                        p_max_gap = c_buf;
                }
                prev = elem;
                ++c_buf;
        }
        cursor = result;
        long delta = *p_max_gap;
        c_buf = p_max_gap;
        while (c_buf < buf_end) {
                *(cursor++) = *(c_buf++) - delta;
        }
        c_buf = buf;
        delta = MODULUS - delta;
        while (c_buf < p_max_gap) {
                *(cursor++) = *(c_buf++) + delta;
        }
        return max_gap;
}

static void* worker(void *arg)
{
        long factor;
        long good_gamma;
        long gamma;
        int fx = 0;
        long this_set[SET_SIZE];
        long factors[CHUNK_SIZE];

        pthread_mutex_lock(&best_gamma_lock);
        good_gamma = best_gamma;
        pthread_mutex_unlock(&best_gamma_lock);

        get_next_factors(factors);
        while (1) {
                if (fx >= CHUNK_SIZE) {
                        fx = 0;
                        get_next_factors(factors);
                }
                if (!(factor = factors[fx++])) {
                        break;
                }
                gamma = multiple(factor, this_set);
                if (gamma < good_gamma) {
                        continue;
                }
                pthread_mutex_lock(&best_gamma_lock);
                good_gamma = best_gamma;
                if (gamma >= best_gamma) {
                        int equal = best_gamma == gamma;
                        best_gamma = gamma;
                        long *c_best = best_set + ORDER;
                        long *c_this = this_set + ORDER;
                        while (c_best >= best_set) {
                                long e_this = *c_this;
                                if (equal) {
                                        long e_best = *c_best;
                                        if (e_best < e_this) {
                                                break;
                                        }
                                        if (e_best != e_this) {
                                                equal = 0;
                                                *c_best = e_this;
                                        }
                                }
                                else {
                                        *c_best = e_this;
                                }
                                --c_best;
                                --c_this;
                        }
                }
                pthread_mutex_unlock(&best_gamma_lock);
        }
        pthread_exit(NULL);
}

int main()
{
        pthread_mutex_init(&prev_factor_lock, NULL);
        pthread_mutex_init(&best_gamma_lock, NULL);
        best_gamma = multiple(prev_factor, best_set);
        pthread_t thread[N_THREADS];

        int i;
        for (i = 0; i < N_THREADS; ++i) {
                pthread_create(&thread[i], NULL, worker, NULL);
        }
        for (i = 0; i < N_THREADS; ++i) {
                pthread_join(thread[i], NULL);
        }

        printf("order = %ld, gamma = %ld\n", ORDER, best_gamma);
        print_set(best_set);
        pthread_mutex_destroy(&best_gamma_lock);
        pthread_mutex_destroy(&prev_factor_lock);
        return 0;
}
