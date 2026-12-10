/**
 * @file intcoder.h
 * @brief Context-mixing coder for signed integer residuals.
 *
 * Every coordinate strategy in this project passes its prediction residuals
 * through this one coder, so that differences between strategies reflect the
 * quality of their predictions and not of their entropy coding.
 *
 * Binarisation follows the Elias-gamma idea (Elias, 1975): the bit length of
 * the magnitude is coded in unary, then the sign, then the magnitude bits below
 * the leading one.  The unary decisions, the sign and the three most significant
 * mantissa bits are modelled by logistic mixing over caller-supplied contexts;
 * lower mantissa bits are close to uniform and use a light adaptive model.
 */
#ifndef RPZ_INTCODER_H
#define RPZ_INTCODER_H

#include <stdint.h>

#include "cm.h"
#include "rangecoder.h"

/** Maximum number of simultaneous contexts. */
#define IC_MAX_CONTEXTS 8
/** Number of binary decision nodes in the modelled part of the binarisation. */
#define IC_NODES 128

/** Residual coder state. */
typedef struct {
    CmCounter *tables[IC_MAX_CONTEXTS]; /**< Counters per context, per node. */
    uint32_t sizes[IC_MAX_CONTEXTS];    /**< Context cardinalities. */
    int nctx;                           /**< Number of contexts in use. */
    int nsets;                          /**< Caller-selected mixer sets. */
    CmMixer mixer;                      /**< Logistic mixer. */
    CmCounter low_bits[32 * 32];        /**< Models for low mantissa bits. */
    uint32_t limit;                     /**< Counter adaptation limit. */
} IntCoder;

/**
 * Create a coder.
 * @param ic         Coder to initialise.
 * @param nctx       Number of contexts.
 * @param sizes      Cardinality of each context.
 * @param nsets      Number of caller-selected mixer weight groups.
 * @param limit      Counter adaptation limit (see cm_counter_update()).
 */
void ic_init(IntCoder *ic, int nctx, const uint32_t *sizes, int nsets, uint32_t limit);
void ic_free(IntCoder *ic);

/**
 * Encode or decode one signed value.
 * @param ic     Coder state.
 * @param rc     Arithmetic coder.
 * @param value  Value to encode; ignored while decoding.
 * @param ctx    One context value per configured context.
 * @param set    Mixer weight group in [0, nsets).
 * @return The coded value.
 */
int32_t ic_code(IntCoder *ic, RcCoder *rc, int32_t value, const uint32_t *ctx, uint32_t set);

#endif /* RPZ_INTCODER_H */
