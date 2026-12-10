/**
 * @file fasta.c
 * @brief Implementation of the FASTA container.
 *
 * Layout is modelled as one global line width W: every line of a sequence but
 * the last holds exactly W residues, and the last holds 1 to W.  Sequences with
 * no residues are allowed.  Anything else (blank lines, carriage returns, data
 * before the first header) is declined and handled by the byte coder.
 */
#include "fasta.h"

#include <stdlib.h>
#include <string.h>

#include "bytecm.h"
#include "rpz_common.h"

/** Check that the file obeys the layout model for width w. */
static int layout_ok(const uint8_t *src, size_t n, size_t w)
{
    size_t i = 0;
    while (i < n) {
        const uint8_t *nl = memchr(src + i, '\n', n - i);
        size_t end = nl != NULL ? (size_t)(nl - src) : n;
        if (src[i] != '>') {
            return 0;
        }
        i = end + 1U;
        size_t prev_line = w; /* so that the first line is always legal */
        while (i < n && src[i] != '>') {
            nl = memchr(src + i, '\n', n - i);
            end = nl != NULL ? (size_t)(nl - src) : n;
            size_t line = end - i;
            if (line == 0 || line > w || prev_line != w) {
                return 0;
            }
            prev_line = line;
            i = end + 1U;
        }
    }
    return 1;
}

int fasta_compress(ByteBuf *out, const uint8_t *src, size_t n, const SeqConfig *cfg,
                   FastaStats *stats)
{
    memset(stats, 0, sizeof(*stats));
    if (n == 0 || src[0] != '>' || memchr(src, '\r', n) != NULL) {
        return 0;
    }
    int final_newline = src[n - 1] == '\n';

    /* Separate the streams and find the longest line, which must be W. */
    ByteBuf headers;
    ByteBuf residues;
    bb_init(&headers);
    bb_init(&residues);
    size_t width = 0;
    size_t i = 0;
    while (i < n) {
        const uint8_t *nl = memchr(src + i, '\n', n - i);
        size_t end = nl != NULL ? (size_t)(nl - src) : n;
        if (src[i] == '>') {
            if (stats->n_sequences > 0) {
                bb_put(&residues, '\n');
            }
            bb_append(&headers, src + i + 1U, end - i - 1U);
            bb_put(&headers, '\n');
            stats->n_sequences++;
        } else {
            size_t line = end - i;
            if (line > width) {
                width = line;
            }
            bb_append(&residues, src + i, line);
            stats->n_residues += line;
        }
        i = end + 1U;
    }

    int ok = layout_ok(src, n, width);
    if (ok) {
        size_t mark = out->len;
        bb_put_varint(out, (uint64_t)width);
        bb_put(out, (uint8_t)final_newline);
        stats->layout_bytes = out->len - mark;

        mark = out->len;
        bytecm_compress(out, headers.data, headers.len);
        stats->header_bytes = out->len - mark;

        mark = out->len;
        ok = seq_compress(out, residues.data, residues.len, cfg);
        stats->residue_bytes = out->len - mark;
    }
    bb_free(&headers);
    bb_free(&residues);
    return ok;
}

uint8_t *fasta_decompress(ByteReader *in, size_t *n, const SeqConfig *cfg)
{
    uint64_t width64 = br_get_varint(in);
    int final_newline = br_get(in);
    if (width64 > SIZE_MAX / 2U) {
        rpz_die("corrupt FASTA stream: implausible line width");
    }
    size_t width = (size_t)width64;
    size_t headers_len;
    uint8_t *headers = bytecm_decompress(in, &headers_len);
    size_t residues_len;
    uint8_t *residues = seq_decompress(in, &residues_len, cfg);

    ByteBuf out;
    bb_init(&out);
    size_t h = 0;
    size_t r = 0;
    while (h < headers_len) {
        const uint8_t *nl = memchr(headers + h, '\n', headers_len - h);
        if (nl == NULL) {
            rpz_die("corrupt FASTA stream: unterminated header");
        }
        size_t hend = (size_t)(nl - headers);
        bb_put(&out, '>');
        bb_append(&out, headers + h, hend - h + 1U);
        h = hend + 1U;

        const uint8_t *sep = r < residues_len ? memchr(residues + r, '\n', residues_len - r) : NULL;
        size_t rend = sep != NULL ? (size_t)(sep - residues) : residues_len;
        if (width == 0 && rend != r) {
            rpz_die("corrupt FASTA stream: residues with zero line width");
        }
        while (r < rend) {
            size_t take = rend - r < width ? rend - r : width;
            bb_append(&out, residues + r, take);
            bb_put(&out, '\n');
            r += take;
        }
        r = rend + 1U;
    }
    if (!final_newline && out.len > 0) {
        out.len--;
    }
    free(headers);
    free(residues);
    bb_reserve(&out, 1);
    *n = out.len;
    return out.data;
}
