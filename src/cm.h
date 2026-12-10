/**
 * @file cm.h
 * @brief Context-mixing primitives: logistic domain conversion, adaptive
 *        probability counters, an online logistic mixer and adaptive
 *        probability maps (secondary symbol estimation).
 *
 * The construction follows PAQ-style logistic mixing (Mahoney, 2005): each
 * model emits a probability, inputs are combined in the logistic ("stretch")
 * domain by a single-layer network trained online to minimise coding cost, and
 * the result is optionally refined by an adaptive probability map.  All
 * arithmetic is integer-only, so encoder and decoder remain bit-exact across
 * compilers and platforms.
 */
#ifndef RPZ_CM_H
#define RPZ_CM_H

#include <stddef.h>
#include <stdint.h>

/** Initialise the stretch and adaptation-rate tables.  Idempotent. */
void cm_init_tables(void);

/** Logistic function: squash(x) = 4096 / (1 + exp(-x / 256)), for |x| < 2048. */
int cm_squash(int x);

/** Lookup table behind cm_stretch(); filled by cm_init_tables(). */
extern int16_t cm_stretch_table[4096];

/** Inverse of cm_squash: ln(p / (1 - p)) * 256, with p given in 12 bits. */
static inline int cm_stretch(int p12)
{
    return cm_stretch_table[p12];
}

/**
 * Adaptive probability counter.  The upper 22 bits hold P(bit == 1); the lower
 * 10 bits hold an observation count.  The adaptation rate is 1 / (n + 1.5) up
 * to the configured limit, which yields fast initial learning that converges
 * to an exponential average over approximately `limit` observations.
 */
typedef uint32_t CmCounter;

/** Initial counter value: p = 0.5, n = 0. */
#define CM_COUNTER_INIT (UINT32_C(1) << 31)

/** Table of 65536 / (n + 1.5), used by cm_counter_update(). */
extern int32_t cm_rate_table[1024];

/** Probability of a one bit in 12-bit precision. */
static inline int cm_counter_p12(CmCounter c)
{
    return (int)(c >> 20);
}

/** Probability of a one bit in 16-bit precision. */
static inline uint32_t cm_counter_p16(CmCounter c)
{
    return c >> 16;
}

/** Train a counter on an observed bit. */
static inline void cm_counter_update(CmCounter *c, int bit, uint32_t limit)
{
    uint32_t v = *c;
    uint32_t n = v & 1023U;
    int32_t p = (int32_t)(v >> 10);
    int32_t target = bit ? (INT32_C(1) << 22) - 1 : 0;
    int64_t delta = ((int64_t)(target - p) * cm_rate_table[n]) >> 16;
    p += (int32_t)delta;
    if (n < limit) {
        n++;
    }
    *c = ((uint32_t)p << 10) | n;
}

/** Clamp a 16-bit probability into the range legal for the arithmetic coder. */
static inline uint32_t cm_clamp_p16(uint32_t p)
{
    return p < 32U ? 32U : (p > 65535U - 32U ? 65535U - 32U : p);
}

/** Maximum number of inputs accepted by one mixer. */
#define CM_MIXER_MAX_INPUTS 32

/**
 * Online logistic mixer with selectable weight sets.  Each weight set is a
 * separate perceptron; a small context selects which one is used and trained.
 */
typedef struct {
    int32_t *weights;     /**< nsets * ninputs weights in 16.16 fixed point. */
    int32_t inputs[CM_MIXER_MAX_INPUTS]; /**< Stretched inputs for this bit. */
    int ninputs;          /**< Inputs per set. */
    int nsets;            /**< Number of weight sets. */
    int n_added;          /**< Inputs added so far for this bit. */
    int selected;         /**< Weight set used for the current bit. */
    int pr;               /**< Last output probability, 12 bits. */
    int rate;             /**< Learning rate. */
} CmMixer;

/** Create a mixer; initial weights sum to about 1 so outputs start sensibly. */
void cm_mixer_init(CmMixer *m, int ninputs, int nsets, int rate);
void cm_mixer_free(CmMixer *m);

/** Provide the next input, given as a stretched probability. */
static inline void cm_mixer_add(CmMixer *m, int stretched)
{
    m->inputs[m->n_added++] = stretched;
}

/** Combine the inputs under weight set `set`; returns the stretched output. */
int cm_mixer_mix(CmMixer *m, int set);

/** Train the selected weight set on the coded bit and clear the inputs. */
void cm_mixer_update(CmMixer *m, int bit);

/**
 * Adaptive probability map: refines a probability given a small context by
 * interpolating between 33 bins spaced evenly in the logistic domain.
 */
typedef struct {
    uint16_t *table; /**< ncontexts * 33 probabilities (16-bit). */
    size_t index;    /**< Bin selected by the last refinement. */
    int ncontexts;   /**< Number of contexts. */
} CmApm;

void cm_apm_init(CmApm *a, int ncontexts);
void cm_apm_free(CmApm *a);
/** Refine a stretched probability; returns a 12-bit probability. */
int cm_apm_refine(CmApm *a, int stretched, int context);
void cm_apm_update(CmApm *a, int bit, int rate);

#endif /* RPZ_CM_H */
