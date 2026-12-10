/**
 * @file bytebuf.h
 * @brief Growable byte buffer with LEB128 variable-length integer helpers, plus
 *        whole-file I/O and CRC-32 used for end-to-end integrity checks.
 */
#ifndef RPZ_BYTEBUF_H
#define RPZ_BYTEBUF_H

#include <stddef.h>
#include <stdint.h>

/** Growable output buffer. */
typedef struct {
    uint8_t *data; /**< Heap storage; NULL until first write. */
    size_t len;    /**< Bytes written. */
    size_t cap;    /**< Bytes allocated. */
} ByteBuf;

/** Bounds-checked read cursor over immutable bytes. */
typedef struct {
    const uint8_t *data; /**< Start of the readable region. */
    size_t len;          /**< Length of the readable region. */
    size_t pos;          /**< Next byte to read. */
} ByteReader;

void bb_init(ByteBuf *b);
void bb_free(ByteBuf *b);
void bb_reserve(ByteBuf *b, size_t extra);
void bb_put(ByteBuf *b, uint8_t v);
void bb_append(ByteBuf *b, const void *src, size_t n);
/** Append an unsigned LEB128 integer. */
void bb_put_varint(ByteBuf *b, uint64_t v);
/** Append a signed integer using zig-zag then LEB128 coding. */
void bb_put_svarint(ByteBuf *b, int64_t v);
/** Append a varint length prefix followed by the n bytes of src. */
void bb_put_blob(ByteBuf *b, const void *src, size_t n);

void br_init(ByteReader *r, const void *data, size_t len);
/** Read one byte; corrupt input (reading past the end) is fatal. */
uint8_t br_get(ByteReader *r);
/** Read an unsigned LEB128 integer; overlong or truncated input is fatal. */
uint64_t br_get_varint(ByteReader *r);
int64_t br_get_svarint(ByteReader *r);
/** Return a pointer to the next n bytes and advance; fatal if unavailable. */
const uint8_t *br_get_bytes(ByteReader *r, size_t n);
/** Read a length-prefixed blob as written by bb_put_blob. */
const uint8_t *br_get_blob(ByteReader *r, size_t *n);

/** Read a whole file into memory; failure is fatal. */
uint8_t *rpz_read_file(const char *path, size_t *len);
/** Write a whole file; failure is fatal. */
void rpz_write_file(const char *path, const void *data, size_t len);

/** CRC-32 (IEEE 802.3 polynomial, reflected) of a byte range. */
uint32_t rpz_crc32(const void *data, size_t len);

#endif /* RPZ_BYTEBUF_H */
