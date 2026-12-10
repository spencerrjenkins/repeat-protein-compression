/**
 * @file rangecoder.c
 * @brief Initialisation and termination of the binary arithmetic coder.
 */
#include "rangecoder.h"

void rc_init_encoder(RcCoder *rc, ByteBuf *out)
{
    rc->x1 = 0;
    rc->x2 = UINT32_MAX;
    rc->x = 0;
    rc->out = out;
    br_init(&rc->in, NULL, 0);
}

void rc_init_decoder(RcCoder *rc, const uint8_t *data, size_t len)
{
    rc->x1 = 0;
    rc->x2 = UINT32_MAX;
    rc->x = 0;
    rc->out = NULL;
    br_init(&rc->in, data, len);
    for (int i = 0; i < 4; i++) {
        rc->x = (rc->x << 8) | rc_next_byte(rc);
    }
}

void rc_finish(RcCoder *rc)
{
    /* Any value in [x1, x2] identifies the final interval.  Emitting all four
     * bytes of x1 is sufficient because the decoder pads with zero bytes. */
    for (int shift = 24; shift >= 0; shift -= 8) {
        bb_put(rc->out, (uint8_t)(rc->x1 >> shift));
    }
}
