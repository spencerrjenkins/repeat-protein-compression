/**
 * @file bytebuf.c
 * @brief Implementation of byte buffers, varints, file I/O and CRC-32.
 */
#include "bytebuf.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "rpz_common.h"

void bb_init(ByteBuf *b)
{
    b->data = NULL;
    b->len = 0;
    b->cap = 0;
}

void bb_free(ByteBuf *b)
{
    free(b->data);
    bb_init(b);
}

void bb_reserve(ByteBuf *b, size_t extra)
{
    if (extra > SIZE_MAX - b->len) {
        rpz_die("byte buffer size overflow");
    }
    size_t need = b->len + extra;
    if (need <= b->cap) {
        return;
    }
    size_t cap = b->cap != 0 ? b->cap : 256;
    while (cap < need) {
        cap = cap > SIZE_MAX / 2 ? need : cap * 2;
    }
    b->data = rpz_realloc(b->data, cap);
    b->cap = cap;
}

void bb_put(ByteBuf *b, uint8_t v)
{
    bb_reserve(b, 1);
    b->data[b->len++] = v;
}

void bb_append(ByteBuf *b, const void *src, size_t n)
{
    if (n == 0) {
        return;
    }
    bb_reserve(b, n);
    memcpy(b->data + b->len, src, n);
    b->len += n;
}

void bb_put_varint(ByteBuf *b, uint64_t v)
{
    while (v >= 0x80U) {
        bb_put(b, (uint8_t)(v | 0x80U));
        v >>= 7;
    }
    bb_put(b, (uint8_t)v);
}

void bb_put_svarint(ByteBuf *b, int64_t v)
{
    uint64_t u = (uint64_t)v;
    bb_put_varint(b, (u << 1) ^ (v < 0 ? UINT64_MAX : 0U));
}

void bb_put_blob(ByteBuf *b, const void *src, size_t n)
{
    bb_put_varint(b, (uint64_t)n);
    bb_append(b, src, n);
}

void br_init(ByteReader *r, const void *data, size_t len)
{
    r->data = data;
    r->len = len;
    r->pos = 0;
}

uint8_t br_get(ByteReader *r)
{
    if (r->pos >= r->len) {
        rpz_die("corrupt stream: read past end of buffer");
    }
    return r->data[r->pos++];
}

uint64_t br_get_varint(ByteReader *r)
{
    uint64_t v = 0;
    for (unsigned shift = 0; shift < 64; shift += 7) {
        uint8_t byte = br_get(r);
        v |= (uint64_t)(byte & 0x7FU) << shift;
        if ((byte & 0x80U) == 0) {
            return v;
        }
    }
    rpz_die("corrupt stream: overlong varint");
}

int64_t br_get_svarint(ByteReader *r)
{
    uint64_t u = br_get_varint(r);
    return (int64_t)(u >> 1) ^ -(int64_t)(u & 1U);
}

const uint8_t *br_get_bytes(ByteReader *r, size_t n)
{
    if (n > r->len - r->pos) {
        rpz_die("corrupt stream: truncated block of %zu bytes", n);
    }
    const uint8_t *p = r->data + r->pos;
    r->pos += n;
    return p;
}

const uint8_t *br_get_blob(ByteReader *r, size_t *n)
{
    uint64_t len = br_get_varint(r);
    if (len > SIZE_MAX) {
        rpz_die("corrupt stream: blob length too large");
    }
    *n = (size_t)len;
    return br_get_bytes(r, (size_t)len);
}

uint8_t *rpz_read_file(const char *path, size_t *len)
{
    FILE *f = fopen(path, "rb");
    if (f == NULL) {
        rpz_die("cannot open '%s' for reading", path);
    }
    ByteBuf b;
    bb_init(&b);
    enum { CHUNK = 1 << 20 };
    for (;;) {
        bb_reserve(&b, CHUNK);
        size_t got = fread(b.data + b.len, 1, CHUNK, f);
        b.len += got;
        if (got < CHUNK) {
            break;
        }
    }
    if (ferror(f)) {
        rpz_die("read error on '%s'", path);
    }
    fclose(f);
    *len = b.len;
    bb_reserve(&b, 1); /* guarantee a non-NULL pointer and a spare byte */
    b.data[b.len] = 0;
    return b.data;
}

void rpz_write_file(const char *path, const void *data, size_t len)
{
    FILE *f = fopen(path, "wb");
    if (f == NULL) {
        rpz_die("cannot open '%s' for writing", path);
    }
    if (len != 0 && fwrite(data, 1, len, f) != len) {
        rpz_die("write error on '%s'", path);
    }
    if (fclose(f) != 0) {
        rpz_die("close error on '%s'", path);
    }
}

uint32_t rpz_crc32(const void *data, size_t len)
{
    static uint32_t table[256];
    static int ready = 0;
    if (!ready) {
        for (uint32_t i = 0; i < 256; i++) {
            uint32_t c = i;
            for (int k = 0; k < 8; k++) {
                c = (c & 1U) != 0 ? UINT32_C(0xEDB88320) ^ (c >> 1) : c >> 1;
            }
            table[i] = c;
        }
        ready = 1;
    }
    const uint8_t *p = data;
    uint32_t crc = UINT32_MAX;
    for (size_t i = 0; i < len; i++) {
        crc = table[(crc ^ p[i]) & 0xFFU] ^ (crc >> 8);
    }
    return crc ^ UINT32_MAX;
}
