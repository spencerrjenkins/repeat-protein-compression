/**
 * @file bytecm.h
 * @brief General-purpose order-N context-mixing byte compressor.
 *
 * Used for the textual side streams (mmCIF metadata categories, FASTA headers
 * and token dictionaries).  The model is the established PAQ/lpaq arrangement
 * (Mahoney, 2005): hashed order-1 to order-6 and word contexts plus a long-range
 * match model, combined with a logistic mixer and refined by adaptive
 * probability maps.
 */
#ifndef RPZ_BYTECM_H
#define RPZ_BYTECM_H

#include <stddef.h>
#include <stdint.h>

#include "bytebuf.h"

/** Compress n bytes, appending a self-delimiting blob to out. */
void bytecm_compress(ByteBuf *out, const uint8_t *src, size_t n);

/** Decompress a blob; returns a malloc'd buffer of *n bytes (NUL-terminated). */
uint8_t *bytecm_decompress(ByteReader *in, size_t *n);

#endif /* RPZ_BYTECM_H */
