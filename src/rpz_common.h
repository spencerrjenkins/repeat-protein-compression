/**
 * @file rpz_common.h
 * @brief Shared definitions: fixed-width types, fatal-error handling, checked
 *        allocation and small integer helpers.
 *
 * Error policy: this is a research codec operating as a batch command-line
 * tool, so unrecoverable conditions (allocation failure, corrupt input, I/O
 * failure) terminate the process with a diagnostic and a non-zero exit status
 * through rpz_die().  All allocation goes through the checked wrappers below,
 * which also reject multiplicative overflow in the requested size.
 */
#ifndef RPZ_COMMON_H
#define RPZ_COMMON_H

#include <stddef.h>
#include <stdint.h>

/** Print a printf-style diagnostic to stderr and exit with status 1. */
#if defined(__GNUC__) || defined(__clang__)
__attribute__((noreturn, format(printf, 1, 2)))
#endif
void rpz_die(const char *fmt, ...);

/** malloc() that terminates on failure.  A zero size yields a valid pointer. */
void *rpz_malloc(size_t size);

/** calloc() that terminates on failure or on count * size overflow. */
void *rpz_calloc(size_t count, size_t size);

/** realloc() that terminates on failure. */
void *rpz_realloc(void *ptr, size_t size);

/** Allocate count elements of size bytes (uninitialised), checking overflow. */
void *rpz_malloc_array(size_t count, size_t size);

/** Allocate and return a NUL-terminated copy of the first n bytes of s. */
char *rpz_strndup(const char *s, size_t n);

/** Number of significant bits in v; rpz_bitlen(0) == 0. */
static inline unsigned rpz_bitlen(uint32_t v)
{
    unsigned n = 0;
    while (v != 0) {
        n++;
        v >>= 1;
    }
    return n;
}

/** Clamp an integer into the closed interval [lo, hi]. */
static inline int rpz_clampi(int v, int lo, int hi)
{
    return v < lo ? lo : (v > hi ? hi : v);
}

/** 64-bit multiplicative hash mix (Fibonacci hashing; Knuth, TAOCP vol. 3). */
static inline uint64_t rpz_hash_mix(uint64_t h, uint64_t v)
{
    h ^= v + UINT64_C(0x9E3779B97F4A7C15) + (h << 6) + (h >> 2);
    return h * UINT64_C(0xFF51AFD7ED558CCD);
}

#endif /* RPZ_COMMON_H */
