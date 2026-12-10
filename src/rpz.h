/**
 * @file rpz.h
 * @brief The compressed container: format selection, stream layout and integrity.
 *
 * Stream layout of a structure archive, in order: table header, text outside the
 * atom loop, column dictionaries, cell exceptions, metadata columns, B factors,
 * template segments, coordinates.  Each stream is length-prefixed, and its size is
 * reported, so the cost of each information layer can be measured separately.
 */
#ifndef RPZ_RPZ_H
#define RPZ_RPZ_H

#include <stddef.h>
#include <stdint.h>

#include "bytebuf.h"
#include "coord.h"
#include "seqmodel.h"
#include "templates.h"

/** Compression options. */
typedef struct {
    enum { FORMAT_AUTO, FORMAT_RAW, FORMAT_FASTA, FORMAT_CIF } format;
    CoderKind coder;        /**< Coordinate method. */
    int32_t error_bound;    /**< Per-axis bound in grid units; 0 is lossless. */
    SeqConfig seq;          /**< Residue model features. */
    int use_struct_seeds;   /**< Search: seed on the torsion alphabet. */
    int use_seq_seeds;      /**< Search: seed on residue names. */
} RpzOptions;

/** Options with every feature enabled, using Strategy 3 for coordinates. */
RpzOptions rpz_options_default(void);

/** Sizes and counts for reporting. */
typedef struct {
    int format_used;
    int coder_used;         /**< Coordinate method after the file-level rate test. */
    size_t input_bytes;
    size_t output_bytes;
    size_t n_atoms;
    size_t n_residues;
    size_t n_polymer_chains; /**< Chains with at least 10 alpha carbons. */
    size_t text_bytes;
    size_t dict_bytes;
    size_t exception_bytes;
    size_t meta_bytes;
    size_t bfactor_bytes;
    size_t segment_bytes;
    size_t coord_bytes;
    size_t seq_residues;
    size_t seq_sequences;
    size_t seq_header_bytes;
    size_t seq_residue_bytes;
    CoordStats coord;
} RpzStats;

/** Compress a buffer, choosing or honouring a format; appends to out. */
void rpz_compress(const uint8_t *src, size_t n, const RpzOptions *opt, ByteBuf *out,
                  RpzStats *stats);

/** Decompress into a malloc'd buffer; verifies the stored CRC-32. */
uint8_t *rpz_decompress(const uint8_t *src, size_t n, size_t *out_len);

/** Write the stats as one JSON object. */
void rpz_stats_write_json(const RpzStats *s, const RpzOptions *opt, const char *path);

#endif /* RPZ_RPZ_H */
