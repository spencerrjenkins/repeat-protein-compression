/**
 * @file intcoder.c
 * @brief Implementation of the residual coder.
 */
#include "intcoder.h"

#include <stdlib.h>

#include "rpz_common.h"

enum {
    NODE_SIGN = 40,      /* node of the sign decision; unary nodes lie below */
    NODE_MANTISSA = 48,  /* first node of the modelled mantissa bits */
    MAX_CLASS = 32,      /* magnitudes occupy at most 32 bits */
    MODELLED_MANTISSA = 3
};

void ic_init(IntCoder *ic, int nctx, const uint32_t *sizes, int nsets, uint32_t limit)
{
    if (nctx <= 0 || nctx > IC_MAX_CONTEXTS) {
        rpz_die("invalid number of residual contexts: %d", nctx);
    }
    cm_init_tables();
    ic->nctx = nctx;
    ic->nsets = nsets;
    ic->limit = limit;
    for (int i = 0; i < nctx; i++) {
        size_t n = (size_t)sizes[i] * IC_NODES;
        ic->sizes[i] = sizes[i];
        ic->tables[i] = rpz_malloc_array(n, sizeof(CmCounter));
        for (size_t k = 0; k < n; k++) {
            ic->tables[i][k] = CM_COUNTER_INIT;
        }
    }
    for (size_t k = 0; k < 32 * 32; k++) {
        ic->low_bits[k] = CM_COUNTER_INIT;
    }
    cm_mixer_init(&ic->mixer, nctx + 1, nsets * IC_NODES, 4);
}

void ic_free(IntCoder *ic)
{
    for (int i = 0; i < ic->nctx; i++) {
        free(ic->tables[i]);
    }
    cm_mixer_free(&ic->mixer);
}

/** Code one modelled binary decision at the given node. */
static int code_node(IntCoder *ic, RcCoder *rc, int bit, unsigned node, const uint32_t *ctx,
                     uint32_t set)
{
    CmCounter *slots[IC_MAX_CONTEXTS];
    for (int i = 0; i < ic->nctx; i++) {
        size_t index = (size_t)ctx[i] * IC_NODES + node;
        slots[i] = &ic->tables[i][index];
        cm_mixer_add(&ic->mixer, cm_stretch(cm_counter_p12(*slots[i])));
    }
    cm_mixer_add(&ic->mixer, 256); /* bias input */
    int st = cm_mixer_mix(&ic->mixer, (int)(set * IC_NODES + node));
    uint32_t p16 = cm_clamp_p16((uint32_t)cm_squash(st) << 4);
    bit = rc_code_bit(rc, bit, p16);
    for (int i = 0; i < ic->nctx; i++) {
        cm_counter_update(slots[i], bit, ic->limit);
    }
    cm_mixer_update(&ic->mixer, bit);
    return bit;
}

int32_t ic_code(IntCoder *ic, RcCoder *rc, int32_t value, const uint32_t *ctx, uint32_t set)
{
    int decoding = rc_is_decoder(rc);
    uint32_t mag = 0;
    unsigned cls = 0;
    if (!decoding) {
        mag = value < 0 ? 0U - (uint32_t)value : (uint32_t)value;
        cls = rpz_bitlen(mag);
    }

    /* Unary code of the magnitude class.  Classes of 40 or more cannot occur. */
    unsigned coded = 0;
    while (coded < MAX_CLASS) {
        int more = code_node(ic, rc, !decoding && cls > coded, coded, ctx, set);
        if (!more) {
            break;
        }
        coded++;
    }
    cls = coded;
    if (cls == 0) {
        return 0;
    }

    int negative = code_node(ic, rc, !decoding && value < 0, NODE_SIGN, ctx, set);

    /* Mantissa below the implicit leading one, most significant bit first. */
    uint32_t result = 1;
    for (unsigned k = 1; k < cls; k++) {
        unsigned shift = cls - 1U - k;
        int bit = decoding ? 0 : (int)((mag >> shift) & 1U);
        if (k <= MODELLED_MANTISSA) {
            /* The node identifies the class and the mantissa prefix so far. */
            unsigned cls_bucket = cls > 9U ? 9U : cls;
            unsigned node = NODE_MANTISSA + (cls_bucket - 1U) * 8U +
                            ((result & ((1U << (k - 1U)) - 1U)) | (1U << (k - 1U)));
            bit = code_node(ic, rc, bit, node, ctx, set);
        } else {
            CmCounter *c = &ic->low_bits[(cls - 1U) * 32U + (shift > 31U ? 31U : shift)];
            bit = rc_code_bit(rc, bit, cm_clamp_p16(cm_counter_p16(*c)));
            cm_counter_update(c, bit, 1023U);
        }
        result = (result << 1) | (uint32_t)bit;
    }
    return negative ? (int32_t)(0U - result) : (int32_t)result;
}
