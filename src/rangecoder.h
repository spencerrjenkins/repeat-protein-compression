/**
 * @file rangecoder.h
 * @brief Carry-less binary arithmetic coder.
 *
 * Implements the 32-bit binary arithmetic coding procedure popularised by the
 * PAQ family (Mahoney, 2005), itself an instance of arithmetic coding as
 * described by Witten, Neal and Cleary (1987).  The interval [x1, x2] is split
 * in proportion to a 16-bit probability; leading bytes are shifted out as soon
 * as the two bounds agree, so no carry propagation is required.  The coding
 * inefficiency is bounded by the probability resolution and is negligible at
 * the probabilities used here.
 *
 * Encoder and decoder expose the same operation shape so that a model can be
 * written once against RcCoder and run in either direction: rc_code_bit()
 * takes the bit to encode (ignored while decoding) and returns the coded bit.
 */
#ifndef RPZ_RANGECODER_H
#define RPZ_RANGECODER_H

#include <stdint.h>

#include "bytebuf.h"

/** Number of fractional bits in the probabilities accepted by the coder. */
#define RC_PROB_BITS 16

/** Bidirectional binary arithmetic coder state. */
typedef struct {
    uint32_t x1;      /**< Low bound of the current interval (inclusive). */
    uint32_t x2;      /**< High bound of the current interval (inclusive). */
    uint32_t x;       /**< Decoder: current code value. */
    ByteBuf *out;     /**< Encoder: output buffer; NULL when decoding. */
    ByteReader in;    /**< Decoder: input cursor. */
} RcCoder;

/** Start encoding into out (appends). */
void rc_init_encoder(RcCoder *rc, ByteBuf *out);
/** Start decoding from the given bytes. */
void rc_init_decoder(RcCoder *rc, const uint8_t *data, size_t len);
/** Flush the encoder so that the decoder can recover every coded bit. */
void rc_finish(RcCoder *rc);

/** True when this coder decodes rather than encodes. */
static inline int rc_is_decoder(const RcCoder *rc)
{
    return rc->out == NULL;
}

/** Internal: pull one input byte, reading zeros past end of input. */
static inline uint32_t rc_next_byte(RcCoder *rc)
{
    return rc->in.pos < rc->in.len ? rc->in.data[rc->in.pos++] : 0U;
}

/**
 * Encode or decode one binary decision.
 *
 * @param rc   Coder state.
 * @param bit  Bit to encode; ignored while decoding.
 * @param p1   P(bit == 1) scaled to 16 bits; must lie in [1, 65535].
 * @return     The bit that was coded.
 */
static inline int rc_code_bit(RcCoder *rc, int bit, uint32_t p1)
{
    uint32_t range = rc->x2 - rc->x1;
    uint32_t xmid = rc->x1 + (uint32_t)(((uint64_t)range * p1) >> RC_PROB_BITS);
    if (rc->out == NULL) {
        bit = rc->x <= xmid;
    }
    if (bit) {
        rc->x2 = xmid;
    } else {
        rc->x1 = xmid + 1U;
    }
    while (((rc->x1 ^ rc->x2) & UINT32_C(0xFF000000)) == 0) {
        if (rc->out != NULL) {
            bb_put(rc->out, (uint8_t)(rc->x2 >> 24));
        } else {
            rc->x = (rc->x << 8) | rc_next_byte(rc);
        }
        rc->x1 <<= 8;
        rc->x2 = (rc->x2 << 8) | 0xFFU;
    }
    return bit;
}

#endif /* RPZ_RANGECODER_H */
