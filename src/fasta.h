/**
 * @file fasta.h
 * @brief Byte-exact FASTA container over the residue model.
 *
 * A FASTA file separates into three streams with very different statistics:
 * headers, residues and line layout (the separation used by NAF; Kryukov et al.,
 * 2019).  Headers go to the byte-oriented model and residues to the residue
 * model.  Regular line wrapping needs only one width.
 */
#ifndef RPZ_FASTA_H
#define RPZ_FASTA_H

#include <stddef.h>
#include <stdint.h>

#include "bytebuf.h"
#include "seqmodel.h"

/** Sizes of the compressed streams, for reporting. */
typedef struct {
    size_t header_bytes;
    size_t layout_bytes;
    size_t residue_bytes;
    size_t n_residues;
    size_t n_sequences;
} FastaStats;

/**
 * Compress a FASTA file.
 * @return 1 on success; 0 if the input is not in the supported form, in which
 *         case the caller should fall back to whole-file byte coding.
 */
int fasta_compress(ByteBuf *out, const uint8_t *src, size_t n, const SeqConfig *cfg,
                   FastaStats *stats);

/** Decompress into a malloc'd buffer of *n bytes. */
uint8_t *fasta_decompress(ByteReader *in, size_t *n, const SeqConfig *cfg);

#endif /* RPZ_FASTA_H */
