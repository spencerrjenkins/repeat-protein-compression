/**
 * @file rpz_common.c
 * @brief Implementation of the checked allocation and error helpers.
 */
#include "rpz_common.h"

#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

void rpz_die(const char *fmt, ...)
{
    va_list args;
    va_start(args, fmt);
    fputs("rpz: error: ", stderr);
    vfprintf(stderr, fmt, args);
    fputc('\n', stderr);
    va_end(args);
    exit(EXIT_FAILURE);
}

void *rpz_malloc(size_t size)
{
    void *p = malloc(size != 0 ? size : 1);
    if (p == NULL) {
        rpz_die("out of memory requesting %zu bytes", size);
    }
    return p;
}

void *rpz_calloc(size_t count, size_t size)
{
    void *p = calloc(count != 0 ? count : 1, size != 0 ? size : 1);
    if (p == NULL) {
        rpz_die("out of memory requesting %zu x %zu bytes", count, size);
    }
    return p;
}

void *rpz_realloc(void *ptr, size_t size)
{
    void *p = realloc(ptr, size != 0 ? size : 1);
    if (p == NULL) {
        rpz_die("out of memory requesting %zu bytes", size);
    }
    return p;
}

void *rpz_malloc_array(size_t count, size_t size)
{
    if (size != 0 && count > SIZE_MAX / size) {
        rpz_die("allocation size overflow: %zu x %zu", count, size);
    }
    return rpz_malloc(count * size);
}

char *rpz_strndup(const char *s, size_t n)
{
    char *copy = rpz_malloc(n + 1);
    memcpy(copy, s, n);
    copy[n] = '\0';
    return copy;
}
