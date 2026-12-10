/**
 * @file seqmodel.h
 * @brief Strategy 1, sequence layer: repeat-tolerant context mixing of residues.
 *
 * The model combines three published ideas with two additions aimed at diverged
 * repeats:
 *
 *  - Finite-context models of several orders, as in CP (Nevill-Manning and
 *    Witten, 1999), XM (Cao et al., 2007) and AC (Hosseini et al., 2019).
 *  - A substitution-tolerant context model (Pratas et al., 2017), whose context
 *    is built from its own predictions and so survives point substitutions.
 *    The implementation predicts the most recently seen successor rather than
 *    the most frequent one, which needs one byte per context.
 *  - Copy experts (Cao et al., 2007): pointers to earlier positions that predict
 *    the residue found there, kept alive through mismatches.
 *
 * Additions under test, each of which can be disabled for ablation:
 *
 *  - Substitution-aware copy prediction.  XM spreads a copy expert's miss
 *    probability evenly over the other symbols.  Here counters indexed by the
 *    predicted residue learn the substitution distribution online, so a
 *    mismatch to a similar amino acid costs less.
 *  - Reduced-alphabet seeding.  Candidate alignments are also found by k-mers
 *    over a ten-letter alphabet (Murphy et al., 2000), to reach repeats too
 *    diverged to share an exact k-mer.
 *
 * Symbols are coded through a Huffman-shaped binary decomposition and combined
 * by logistic mixing.
 */
#ifndef RPZ_SEQMODEL_H
#define RPZ_SEQMODEL_H

#include <stddef.h>
#include <stdint.h>

#include "bytebuf.h"

/** Largest supported alphabet, including the end-of-sequence symbol. */
#define SEQ_MAX_SYMBOLS 32

/** Feature switches, used for ablation experiments. */
typedef struct {
    int use_high_order;  /**< Hashed orders 4 and 5. */
    int use_local;       /**< Fast-adapting low-order models (composition bias). */
    int use_tolerant;    /**< Substitution-tolerant context model. */
    int use_copy;        /**< Copy experts. */
    int use_subst;       /**< Substitution-aware copy prediction. */
    int use_reduced;     /**< Reduced-alphabet seeding. */
} SeqConfig;

/** The configuration with every feature enabled. */
SeqConfig seq_config_default(void);

/** Pack a configuration into one byte, for the container header. */
uint8_t seq_config_pack(const SeqConfig *cfg);
SeqConfig seq_config_unpack(uint8_t packed);

/**
 * Compress residues.
 * @param out      Receives a self-delimiting blob.
 * @param letters  Residue bytes, n of them; '\n' separates sequences.
 * @param n        Number of bytes.
 * @param cfg      Feature switches.
 * @return 1 on success, or 0 if the alphabet exceeds SEQ_MAX_SYMBOLS.
 */
int seq_compress(ByteBuf *out, const uint8_t *letters, size_t n, const SeqConfig *cfg);

/** Decompress a blob into a malloc'd buffer of *n bytes. */
uint8_t *seq_decompress(ByteReader *in, size_t *n, const SeqConfig *cfg);

#endif /* RPZ_SEQMODEL_H */
