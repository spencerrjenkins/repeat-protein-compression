/**
 * @file bytecm.c
 * @brief Implementation of the order-N context-mixing byte compressor.
 */
#include "bytecm.h"

#include <ctype.h>
#include <stdlib.h>

#include "cm.h"
#include "rangecoder.h"
#include "rpz_common.h"

enum {
    BCM_ORDERS = 7,         /* orders 1, 2, 3, 4, 6, word, line-column */
    BCM_INPUTS = BCM_ORDERS + 2, /* + order 0 + match model */
    BCM_MATCH_MIN = 6,      /* bytes hashed to locate a match */
    BCM_COUNTER_LIMIT = 255
};

/** Scale the table size with the input so small streams stay cheap to set up. */
static unsigned bcm_table_bits(size_t n)
{
    unsigned bits = 16;
    while (bits < 24 && ((size_t)1 << bits) < n * 16U) {
        bits++;
    }
    return bits;
}

/** Complete model state; one instance is used per stream. */
typedef struct {
    CmCounter *table;   /* hashed context counters */
    uint64_t table_mask;
    CmCounter order0[256];
    uint64_t ctx_hash[BCM_ORDERS];
    CmCounter *slots[BCM_ORDERS + 1];
    uint32_t *match_table;
    uint32_t match_mask;
    size_t match_ptr;
    uint32_t match_len;
    CmCounter match_ctr[64];
    CmCounter *match_slot;
    CmMixer mixer;
    CmApm apm_order1;
    CmApm apm_order2;
    uint64_t history;
    uint64_t word_hash;
    uint32_t column;
    int above;
} BcmModel;

static void bcm_init(BcmModel *m, size_t n)
{
    cm_init_tables();
    unsigned bits = bcm_table_bits(n);
    size_t size = (size_t)1 << bits;
    m->table = rpz_malloc_array(size, sizeof(CmCounter));
    for (size_t i = 0; i < size; i++) {
        m->table[i] = CM_COUNTER_INIT;
    }
    m->table_mask = size - 1U;
    for (int i = 0; i < 256; i++) {
        m->order0[i] = CM_COUNTER_INIT;
    }
    for (int i = 0; i < BCM_ORDERS; i++) {
        m->ctx_hash[i] = (uint64_t)(i + 1) * UINT64_C(0x9E3779B97F4A7C15);
    }
    size_t match_size = (size_t)1 << (bits > 22 ? 22 : bits);
    m->match_table = rpz_calloc(match_size, sizeof(uint32_t));
    m->match_mask = (uint32_t)(match_size - 1U);
    m->match_ptr = 0;
    m->match_len = 0;
    for (int i = 0; i < 64; i++) {
        m->match_ctr[i] = CM_COUNTER_INIT;
    }
    m->match_slot = NULL;
    /* Weight sets are selected by the match length bucket. */
    cm_mixer_init(&m->mixer, BCM_INPUTS, 16 * 256, 6);
    cm_apm_init(&m->apm_order1, 65536);
    cm_apm_init(&m->apm_order2, 65536);
    m->history = 0;
    m->word_hash = 0;
    m->column = 0;
    m->above = 0;
}

static void bcm_free(BcmModel *m)
{
    free(m->table);
    free(m->match_table);
    cm_mixer_free(&m->mixer);
    cm_apm_free(&m->apm_order1);
    cm_apm_free(&m->apm_order2);
}

/** Update hashed byte-level contexts after a complete byte has been coded. */
static void bcm_update_contexts(BcmModel *m, const uint8_t *buf, size_t pos)
{
    uint8_t c = buf[pos - 1];
    m->history = (m->history << 8) | c;
    if (isalnum(c) || c == '_' || c == '.') {
        m->word_hash = rpz_hash_mix(m->word_hash, c);
    } else {
        m->word_hash = 0;
    }
    m->column = c == '\n' ? 0 : m->column + 1U;

    static const uint64_t masks[5] = {UINT64_C(0xFF), UINT64_C(0xFFFF),
                                      UINT64_C(0xFFFFFF), UINT64_C(0xFFFFFFFF),
                                      UINT64_C(0xFFFFFFFFFFFF)};
    for (int i = 0; i < 5; i++) {
        m->ctx_hash[i] = rpz_hash_mix((uint64_t)(i + 1), m->history & masks[i]);
    }
    m->ctx_hash[5] = rpz_hash_mix(UINT64_C(101), m->word_hash ^ (m->history & 0xFFU) << 32);
    uint64_t column = m->column < 255U ? m->column : 255U;
    m->ctx_hash[6] = rpz_hash_mix(UINT64_C(211), (column << 8) | (m->history & 0xFFU));

    /* Long-range match model: follow a pointer to the most recent occurrence
     * of the last BCM_MATCH_MIN bytes. */
    if (m->match_len > 0 && buf[m->match_ptr] == c) {
        m->match_ptr++;
        if (m->match_len < 65535U) {
            m->match_len++;
        }
    } else {
        m->match_len = 0;
    }
    if (pos >= BCM_MATCH_MIN) {
        uint32_t h = (uint32_t)(rpz_hash_mix(UINT64_C(7), m->history & masks[4]) >> 32) &
                     m->match_mask;
        if (m->match_len == 0) {
            size_t cand = m->match_table[h];
            if (cand > 0) {
                uint32_t len = 0;
                while (len < 32U && cand > len && buf[cand - 1U - len] == buf[pos - 1U - len]) {
                    len++;
                }
                if (len >= BCM_MATCH_MIN) {
                    m->match_len = len;
                    m->match_ptr = cand;
                }
            }
        }
        m->match_table[h] = (uint32_t)pos;
    }
}

/** Code one byte through the model, in either direction. */
static int bcm_code_byte(BcmModel *m, RcCoder *rc, const uint8_t *buf, size_t pos, int byte)
{
    int c0 = 1;
    int c1 = (int)(m->history & 0xFFU);
    int c2 = (int)((m->history >> 8) & 0xFFU);
    int expected = m->match_len > 0 ? buf[m->match_ptr] | 256 : 0;
    (void)pos;
    for (int bitpos = 7; bitpos >= 0; bitpos--) {
        for (int i = 0; i < BCM_ORDERS; i++) {
            uint64_t h = rpz_hash_mix(m->ctx_hash[i], (uint64_t)c0);
            m->slots[i] = &m->table[(h >> 24) & m->table_mask];
            cm_mixer_add(&m->mixer, cm_stretch(cm_counter_p12(*m->slots[i])));
        }
        CmCounter *o0 = &m->order0[c0];
        cm_mixer_add(&m->mixer, cm_stretch(cm_counter_p12(*o0)));

        /* The match model predicts the next bit of the byte it points at while
         * the bits coded so far agree with that byte. */
        int match_bucket = 0;
        int predicted = -1;
        if (expected != 0 && ((expected | 256) >> (bitpos + 1)) == c0) {
            predicted = (expected >> bitpos) & 1;
            unsigned lenbits = rpz_bitlen(m->match_len);
            match_bucket = 1 + (int)(lenbits > 14U ? 14U : lenbits);
            m->match_slot = &m->match_ctr[match_bucket * 2 + predicted];
            cm_mixer_add(&m->mixer, cm_stretch(cm_counter_p12(*m->match_slot)));
        } else {
            m->match_slot = NULL;
            cm_mixer_add(&m->mixer, 0);
        }

        int st = cm_mixer_mix(&m->mixer, match_bucket * 256 + c0);
        int p_mix = cm_squash(st);
        int p_a1 = cm_apm_refine(&m->apm_order1, st, c0 | (c1 << 8));
        int hctx = (int)(rpz_hash_mix((uint64_t)c1 | ((uint64_t)c2 << 8), (uint64_t)c0) >> 48);
        int p_a2 = cm_apm_refine(&m->apm_order2, st, hctx);
        int p12 = (2 * p_mix + p_a1 + p_a2 + 2) >> 2;
        uint32_t p16 = cm_clamp_p16((uint32_t)p12 << 4);

        int bit = rc_code_bit(rc, (byte >> bitpos) & 1, p16);

        for (int i = 0; i < BCM_ORDERS; i++) {
            cm_counter_update(m->slots[i], bit, BCM_COUNTER_LIMIT);
        }
        cm_counter_update(o0, bit, BCM_COUNTER_LIMIT);
        if (m->match_slot != NULL) {
            cm_counter_update(m->match_slot, bit, 1023U);
        }
        cm_mixer_update(&m->mixer, bit);
        cm_apm_update(&m->apm_order1, bit, 7);
        cm_apm_update(&m->apm_order2, bit, 7);
        c0 = (c0 << 1) | bit;
    }
    return c0 & 0xFF;
}

void bytecm_compress(ByteBuf *out, const uint8_t *src, size_t n)
{
    ByteBuf coded;
    bb_init(&coded);
    if (n > 0) {
        if (n >= UINT32_MAX) {
            rpz_die("byte stream too large for the match model");
        }
        BcmModel *m = rpz_malloc(sizeof(BcmModel));
        bcm_init(m, n);
        RcCoder rc;
        rc_init_encoder(&rc, &coded);
        for (size_t i = 0; i < n; i++) {
            bcm_code_byte(m, &rc, src, i, src[i]);
            bcm_update_contexts(m, src, i + 1U);
        }
        rc_finish(&rc);
        bcm_free(m);
        free(m);
    }
    bb_put_varint(out, (uint64_t)n);
    bb_put_blob(out, coded.data, coded.len);
    bb_free(&coded);
}

uint8_t *bytecm_decompress(ByteReader *in, size_t *n)
{
    uint64_t raw_len = br_get_varint(in);
    size_t coded_len;
    const uint8_t *coded = br_get_blob(in, &coded_len);
    /* A context-mixing stream cannot expand input by more than a small factor
     * of its size per bit, but it can legitimately shrink highly redundant data
     * enormously, so only an absolute plausibility bound is applied here. */
    if (raw_len >= UINT32_MAX) {
        rpz_die("corrupt stream: implausible byte stream length");
    }
    size_t len = (size_t)raw_len;
    uint8_t *dst = rpz_malloc(len + 1U);
    if (len > 0) {
        BcmModel *m = rpz_malloc(sizeof(BcmModel));
        bcm_init(m, len);
        RcCoder rc;
        rc_init_decoder(&rc, coded, coded_len);
        for (size_t i = 0; i < len; i++) {
            dst[i] = (uint8_t)bcm_code_byte(m, &rc, dst, i, 0);
            bcm_update_contexts(m, dst, i + 1U);
        }
        bcm_free(m);
        free(m);
    }
    dst[len] = 0;
    *n = len;
    return dst;
}
