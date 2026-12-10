/**
 * @file cm.c
 * @brief Implementation of the context-mixing primitives.
 */
#include "cm.h"

#include <stdlib.h>

#include "rpz_common.h"

int16_t cm_stretch_table[4096];
int32_t cm_rate_table[1024];

int cm_squash(int x)
{
    /* Sampled logistic curve (33 knots), interpolated linearly.  An integer
     * table keeps the result independent of the platform's floating point. */
    static const int knots[33] = {
        1,    2,    3,    6,    10,   16,   27,   45,   73,   120,  194,
        310,  488,  747,  1101, 1546, 2047, 2549, 2994, 3348, 3607, 3785,
        3901, 3975, 4024, 4050, 4068, 4079, 4085, 4089, 4092, 4093, 4094};
    if (x > 2047) {
        return 4095;
    }
    if (x < -2047) {
        return 0;
    }
    int w = x & 127;
    int i = (x >> 7) + 16;
    return (knots[i] * (128 - w) + knots[i + 1] * w + 64) >> 7;
}

void cm_init_tables(void)
{
    static int ready = 0;
    if (ready) {
        return;
    }
    /* Stretch is the numerical inverse of squash, built by inverting the
     * monotone table so that stretch(squash(x)) is approximately x. */
    int previous = 0;
    for (int x = -2047; x <= 2047; x++) {
        int v = cm_squash(x);
        for (int i = previous; i <= v; i++) {
            cm_stretch_table[i] = (int16_t)x;
        }
        previous = v + 1;
    }
    for (int i = previous; i < 4096; i++) {
        cm_stretch_table[i] = 2047;
    }
    for (int n = 0; n < 1024; n++) {
        /* 65536 / (n + 1.5) in exact integer arithmetic. */
        cm_rate_table[n] = (int32_t)(131072 / (2 * n + 3));
    }
    ready = 1;
}

void cm_mixer_init(CmMixer *m, int ninputs, int nsets, int rate)
{
    if (ninputs <= 0 || ninputs > CM_MIXER_MAX_INPUTS || nsets <= 0) {
        rpz_die("invalid mixer configuration (%d inputs, %d sets)", ninputs, nsets);
    }
    m->ninputs = ninputs;
    m->nsets = nsets;
    m->n_added = 0;
    m->selected = 0;
    m->pr = 2048;
    m->rate = rate;
    size_t n = (size_t)ninputs * (size_t)nsets;
    m->weights = rpz_malloc_array(n, sizeof(int32_t));
    int32_t initial = (int32_t)(65536 / ninputs);
    for (size_t i = 0; i < n; i++) {
        m->weights[i] = initial;
    }
}

void cm_mixer_free(CmMixer *m)
{
    free(m->weights);
    m->weights = NULL;
}

int cm_mixer_mix(CmMixer *m, int set)
{
    if (m->n_added != m->ninputs) {
        rpz_die("internal error: mixer received %d of %d inputs", m->n_added, m->ninputs);
    }
    m->selected = set;
    const int32_t *w = m->weights + (size_t)set * (size_t)m->ninputs;
    int64_t dot = 0;
    for (int i = 0; i < m->ninputs; i++) {
        dot += (int64_t)m->inputs[i] * w[i];
    }
    int out = (int)(dot >> 16);
    out = rpz_clampi(out, -2047, 2047);
    m->pr = cm_squash(out);
    return out;
}

void cm_mixer_update(CmMixer *m, int bit)
{
    int err = ((bit << 12) - m->pr) * m->rate;
    int32_t *w = m->weights + (size_t)m->selected * (size_t)m->ninputs;
    for (int i = 0; i < m->ninputs; i++) {
        w[i] += (m->inputs[i] * err + 0x2000) >> 14;
    }
    m->n_added = 0;
}

void cm_apm_init(CmApm *a, int ncontexts)
{
    a->ncontexts = ncontexts;
    a->index = 0;
    a->table = rpz_malloc_array((size_t)ncontexts * 33U, sizeof(uint16_t));
    for (int c = 0; c < ncontexts; c++) {
        for (int j = 0; j < 33; j++) {
            a->table[(size_t)c * 33U + (size_t)j] =
                (uint16_t)(cm_squash((j - 16) * 128) * 16);
        }
    }
}

void cm_apm_free(CmApm *a)
{
    free(a->table);
    a->table = NULL;
}

int cm_apm_refine(CmApm *a, int stretched, int context)
{
    int s = stretched + 2048;
    int lo = s >> 7;
    int w = s & 127;
    size_t base = (size_t)context * 33U + (size_t)lo;
    a->index = base + (size_t)(w >> 6); /* train the nearer bin */
    return (a->table[base] * (128 - w) + a->table[base + 1] * w) >> 11;
}

void cm_apm_update(CmApm *a, int bit, int rate)
{
    int target = bit ? 65535 : 0;
    int cur = a->table[a->index];
    a->table[a->index] = (uint16_t)(cur + ((target - cur) >> rate));
}
