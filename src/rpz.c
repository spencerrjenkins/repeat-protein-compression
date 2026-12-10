/**
 * @file rpz.c
 * @brief Implementation of the container.
 */
#include "rpz.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "bytecm.h"
#include "cif.h"
#include "fasta.h"
#include "meta.h"
#include "rangecoder.h"
#include "rpz_common.h"
#include "structview.h"

static const uint8_t MAGIC[4] = {'R', 'P', 'Z', '1'};

RpzOptions rpz_options_default(void)
{
    RpzOptions o;
    o.format = FORMAT_AUTO;
    o.coder = CODER_S3;
    o.error_bound = 0;
    o.seq = seq_config_default();
    o.use_struct_seeds = 1;
    o.use_seq_seeds = 1;
    return o;
}

/** The fixed-point columns required for coordinate coding, or -1 in *x if unusable. */
static void find_coords(const AtomTable *t, int *x, int *y, int *z)
{
    *x = cif_find_role(t, ROLE_X);
    *y = cif_find_role(t, ROLE_Y);
    *z = cif_find_role(t, ROLE_Z);
    if (*x < 0 || *y < 0 || *z < 0 || t->cols[*x].kind != COL_FIXED ||
        t->cols[*y].kind != COL_FIXED || t->cols[*z].kind != COL_FIXED ||
        t->cols[*x].decimals != t->cols[*y].decimals ||
        t->cols[*x].decimals != t->cols[*z].decimals) {
        *x = -1;
    }
}

static double grid_per_angstrom(int decimals)
{
    double g = 1.0;
    for (int i = 0; i < decimals; i++) {
        g *= 10.0;
    }
    return g;
}

/** Write the layout and types of the table; everything except cell contents. */
static void write_table_header(ByteBuf *b, const AtomTable *t)
{
    bb_put_varint(b, (uint64_t)t->nrows);
    bb_put(b, (uint8_t)t->ncols);
    bb_put(b, (uint8_t)t->layout);
    for (int i = 0; i < t->ncols; i++) {
        const Column *c = &t->cols[i];
        bb_put(b, (uint8_t)c->kind);
        bb_put(b, (uint8_t)c->role);
        bb_put_varint(b, (uint64_t)c->width);
        if (c->kind == COL_AP) {
            bb_put_svarint(b, c->ap_start);
            bb_put_svarint(b, c->ap_step);
        } else if (c->kind == COL_FIXED) {
            bb_put(b, (uint8_t)c->decimals);
        } else {
            bb_put_varint(b, c->ndict);
        }
    }
}

static void read_table_header(ByteReader *r, AtomTable *t)
{
    memset(t, 0, sizeof(*t));
    uint64_t nrows = br_get_varint(r);
    if (nrows >= INT32_MAX) {
        rpz_die("corrupt archive: implausible row count");
    }
    t->nrows = (size_t)nrows;
    t->ncols = br_get(r);
    unsigned layout = br_get(r);
    if (layout > LAYOUT_SINGLE_NOTRAIL) {
        rpz_die("corrupt archive: unknown row layout");
    }
    t->layout = (RowLayout)layout;
    t->cols = rpz_calloc((size_t)t->ncols, sizeof(Column));
    for (int i = 0; i < t->ncols; i++) {
        Column *c = &t->cols[i];
        unsigned kind = br_get(r);
        unsigned role = br_get(r);
        if (kind > COL_FIXED || role > ROLE_ELEMENT) {
            rpz_die("corrupt archive: unknown column type");
        }
        c->kind = (ColumnKind)kind;
        c->role = (ColumnRole)role;
        uint64_t width = br_get_varint(r);
        if (width > 4096U) {
            rpz_die("corrupt archive: implausible column width");
        }
        c->width = (int)width;
        if (c->kind == COL_AP) {
            c->ap_start = br_get_svarint(r);
            c->ap_step = br_get_svarint(r);
        } else if (c->kind == COL_FIXED) {
            c->decimals = br_get(r);
            if (c->decimals > 8) {
                rpz_die("corrupt archive: implausible decimal count");
            }
            c->values = rpz_malloc_array(t->nrows + 1U, sizeof(int32_t));
        } else {
            uint64_t ndict = br_get_varint(r);
            if (ndict > t->nrows) {
                rpz_die("corrupt archive: dictionary larger than the table");
            }
            c->ndict = (uint32_t)ndict;
            c->values = rpz_malloc_array(t->nrows + 1U, sizeof(int32_t));
            c->dict = rpz_calloc((size_t)ndict + 1U, sizeof(char *));
        }
    }
}

/** Compress a table's dictionaries as one text stream. */
static void write_dicts(ByteBuf *out, const AtomTable *t)
{
    ByteBuf text;
    bb_init(&text);
    for (int i = 0; i < t->ncols; i++) {
        const Column *c = &t->cols[i];
        if (c->kind != COL_DICT) {
            continue;
        }
        for (uint32_t k = 0; k < c->ndict; k++) {
            bb_append(&text, c->dict[k], strlen(c->dict[k]));
            bb_put(&text, '\n');
        }
    }
    bytecm_compress(out, text.data, text.len);
    bb_free(&text);
}

static void read_dicts(ByteReader *r, AtomTable *t)
{
    size_t len;
    uint8_t *text = bytecm_decompress(r, &len);
    size_t pos = 0;
    for (int i = 0; i < t->ncols; i++) {
        Column *c = &t->cols[i];
        if (c->kind != COL_DICT) {
            continue;
        }
        for (uint32_t k = 0; k < c->ndict; k++) {
            const uint8_t *nl = pos < len ? memchr(text + pos, '\n', len - pos) : NULL;
            if (nl == NULL) {
                rpz_die("corrupt archive: truncated dictionary");
            }
            size_t end = (size_t)(nl - text);
            if (end - pos > 4096U) {
                rpz_die("corrupt archive: overlong dictionary token");
            }
            c->dict[k] = rpz_strndup((const char *)text + pos, end - pos);
            pos = end + 1U;
        }
    }
    free(text);
}

static void write_exceptions(ByteBuf *out, const AtomTable *t)
{
    ByteBuf b;
    bb_init(&b);
    for (int i = 0; i < t->ncols; i++) {
        const Column *c = &t->cols[i];
        if (c->kind != COL_FIXED) {
            continue;
        }
        bb_put_varint(&b, (uint64_t)c->nexc);
        uint32_t prev = 0;
        for (size_t k = 0; k < c->nexc; k++) {
            const CellException *e = &c->exc[k];
            bb_put_varint(&b, (uint64_t)e->row - prev);
            bb_put_blob(&b, c->exc_pool.data + e->off, e->len);
            prev = e->row;
        }
    }
    bytecm_compress(out, b.data, b.len);
    bb_free(&b);
}

static void read_exceptions(ByteReader *r, AtomTable *t)
{
    size_t len;
    uint8_t *data = bytecm_decompress(r, &len);
    ByteReader br;
    br_init(&br, data, len);
    for (int i = 0; i < t->ncols; i++) {
        Column *c = &t->cols[i];
        if (c->kind != COL_FIXED) {
            continue;
        }
        uint64_t n = br_get_varint(&br);
        if (n > t->nrows) {
            rpz_die("corrupt archive: too many cell exceptions");
        }
        c->nexc = (size_t)n;
        c->exc = rpz_malloc_array((size_t)n + 1U, sizeof(CellException));
        uint64_t row = 0;
        for (size_t k = 0; k < c->nexc; k++) {
            row += br_get_varint(&br);
            size_t tok_len;
            const uint8_t *tok = br_get_blob(&br, &tok_len);
            if (row >= t->nrows || tok_len > 4096U) {
                rpz_die("corrupt archive: invalid cell exception");
            }
            c->exc[k].row = (uint32_t)row;
            c->exc[k].off = (uint32_t)c->exc_pool.len;
            c->exc[k].len = (uint32_t)tok_len;
            bb_append(&c->exc_pool, tok, tok_len);
        }
    }
    free(data);
}

/** Count chains holding at least ten alpha carbons, separating polymers from ligands. */
static size_t count_polymer_chains(const StructView *v)
{
    enum { MIN_ALPHA_CARBONS = 10 };
    size_t chains = 0;
    size_t in_chain = 0;
    for (size_t r = 0; r < v->nres; r++) {
        if (r > 0 && v->res[r].chain != v->res[r - 1U].chain) {
            chains += in_chain >= MIN_ALPHA_CARBONS;
            in_chain = 0;
        }
        in_chain += v->res[r].bb[ATOM_CA] >= 0;
    }
    return chains + (in_chain >= MIN_ALPHA_CARBONS);
}

/** Try to compress as a structure; returns 0 when the input does not qualify. */
static int compress_cif(const uint8_t *src, size_t n, const RpzOptions *opt, ByteBuf *out,
                        RpzStats *st, uint32_t *crc)
{
    AtomTable t;
    if (!cif_parse(src, n, &t)) {
        return 0;
    }
    int xc;
    int yc;
    int zc;
    find_coords(&t, &xc, &yc, &zc);
    StructView view;
    if (xc < 0 || t.ncols > 255 || !sv_build(&view, &t)) {
        cif_free(&t);
        return 0;
    }
    st->n_atoms = t.nrows;
    st->n_residues = view.nres;
    st->n_polymer_chains = count_polymer_chains(&view);

    size_t coder_position = out->len;
    bb_put(out, (uint8_t)opt->coder);
    bb_put_varint(out, (uint64_t)opt->error_bound);
    write_table_header(out, &t);

    size_t mark = out->len;
    ByteBuf text;
    bb_init(&text);
    bb_append(&text, t.prefix, t.prefix_len);
    bb_append(&text, t.suffix, t.suffix_len);
    bb_put_varint(out, (uint64_t)t.prefix_len);
    bytecm_compress(out, text.data, text.len);
    bb_free(&text);
    st->text_bytes = out->len - mark;

    mark = out->len;
    write_dicts(out, &t);
    st->dict_bytes = out->len - mark;

    mark = out->len;
    write_exceptions(out, &t);
    st->exception_bytes = out->len - mark;

    /* Metadata columns. */
    int32_t *match_row = rpz_malloc_array(t.nrows + 1U, sizeof(int32_t));
    ByteBuf blob;
    bb_init(&blob);
    RcCoder rc;
    rc_init_encoder(&rc, &blob);
    meta_code_columns(&rc, &t, match_row);
    rc_finish(&rc);
    bb_put_blob(out, blob.data, blob.len);
    st->meta_bytes = blob.len;

    /* B factors. */
    blob.len = 0;
    rc_init_encoder(&rc, &blob);
    meta_code_bfactors(&rc, &t, match_row);
    rc_finish(&rc);
    bb_put_blob(out, blob.data, blob.len);
    st->bfactor_bytes = blob.len;
    free(match_row);

    int32_t *x = t.cols[xc].values;
    int32_t *y = t.cols[yc].values;
    int32_t *z = t.cols[zc].values;
    CoderKind coder = opt->coder;
    int searches = coder == CODER_S2 || coder == CODER_S3;

    /*
     * Dry run of the no-repeat control.  It supplies the per-atom costs that the
     * template search must beat, and a complete encoding to fall back on, so that a
     * template method can never cost more than the control beyond its one coder byte.
     */
    ByteBuf control;
    bb_init(&control);
    float *atom_cost = NULL;
    int32_t *control_xyz = NULL;
    if (searches) {
        atom_cost = rpz_malloc_array(t.nrows + 1U, sizeof(float));
        control_xyz = rpz_malloc_array(t.nrows + 1U, 3U * sizeof(int32_t));
        memcpy(control_xyz, x, t.nrows * sizeof(int32_t));
        memcpy(control_xyz + t.nrows, y, t.nrows * sizeof(int32_t));
        memcpy(control_xyz + 2U * t.nrows, z, t.nrows * sizeof(int32_t));
        RcCoder dry;
        rc_init_encoder(&dry, &control);
        coord_code(&dry, &view, CODER_DICT, NULL, 0, opt->error_bound, control_xyz,
                   control_xyz + t.nrows, control_xyz + 2U * t.nrows, NULL, atom_cost);
        rc_finish(&dry);
    }

    /* Template search, on the original coordinates. */
    SearchParams params = search_params_default(grid_per_angstrom(t.cols[xc].decimals));
    params.delta = opt->error_bound;
    params.use_structural_seeds = opt->use_struct_seeds;
    params.use_sequence_seeds = opt->use_seq_seeds;
    Segment *segs = NULL;
    size_t nseg = 0;
    if (coder == CODER_S2) {
        segs = search_rigid(&view, x, y, z, atom_cost, &params, &nseg);
    } else if (coder == CODER_S3) {
        segs = search_local(&view, x, y, z, atom_cost, &params, &nseg);
    }
    ByteBuf seg_coded;
    bb_init(&seg_coded);
    {
        ByteBuf seg_raw;
        bb_init(&seg_raw);
        coord_write_segments(&seg_raw, segs, nseg, coder);
        bytecm_compress(&seg_coded, seg_raw.data, seg_raw.len);
        bb_free(&seg_raw);
    }

    /* Coordinates. */
    CoordStats coord_stats;
    memset(&coord_stats, 0, sizeof(coord_stats));
    blob.len = 0;
    if (!searches || nseg > 0) {
        rc_init_encoder(&rc, &blob);
        coord_code(&rc, &view, coder, segs, nseg, opt->error_bound, x, y, z, &coord_stats, NULL);
        rc_finish(&rc);
    }

    /* File-level rate test: keep the control if the templates did not pay. */
    if (searches && (nseg == 0 || seg_coded.len + blob.len >= control.len + 8U)) {
        coder = CODER_DICT;
        nseg = 0;
        blob.len = 0;
        bb_append(&blob, control.data, control.len);
        seg_coded.len = 0;
        memcpy(x, control_xyz, t.nrows * sizeof(int32_t));
        memcpy(y, control_xyz + t.nrows, t.nrows * sizeof(int32_t));
        memcpy(z, control_xyz + 2U * t.nrows, t.nrows * sizeof(int32_t));
        memset(&coord_stats, 0, sizeof(coord_stats));
        bytecm_compress(&seg_coded, (const uint8_t *)"\0", 1);
    }
    st->coder_used = (int)coder;
    st->coord = coord_stats;
    out->data[coder_position] = (uint8_t)coder;

    st->segment_bytes = seg_coded.len;
    bb_append(out, seg_coded.data, seg_coded.len);
    bb_free(&seg_coded);
    bb_put_blob(out, blob.data, blob.len);
    st->coord_bytes = blob.len;
    bb_free(&blob);
    bb_free(&control);
    free(segs);
    free(atom_cost);
    free(control_xyz);

    /* A lossy archive is checked against what its decoder must produce. */
    if (opt->error_bound > 0) {
        ByteBuf rendered;
        bb_init(&rendered);
        cif_render(&t, &rendered);
        *crc = rpz_crc32(rendered.data, rendered.len);
        bb_free(&rendered);
    }
    sv_free(&view);
    cif_free(&t);
    return 1;
}

static uint8_t *decompress_cif(ByteReader *r, size_t *out_len)
{
    unsigned coder = br_get(r);
    uint64_t bound = br_get_varint(r);
    if (coder > CODER_S3 || bound > INT32_MAX / 4) {
        rpz_die("corrupt archive: invalid coordinate parameters");
    }
    AtomTable t;
    read_table_header(r, &t);
    int xc;
    int yc;
    int zc;
    find_coords(&t, &xc, &yc, &zc);
    if (xc < 0) {
        rpz_die("corrupt archive: coordinate columns missing");
    }

    uint64_t prefix_len = br_get_varint(r);
    size_t text_len;
    uint8_t *text = bytecm_decompress(r, &text_len);
    if (prefix_len > text_len) {
        rpz_die("corrupt archive: prefix longer than the text stream");
    }
    t.prefix = text;
    t.prefix_len = (size_t)prefix_len;
    t.suffix = text + prefix_len;
    t.suffix_len = text_len - (size_t)prefix_len;

    read_dicts(r, &t);
    read_exceptions(r, &t);

    int32_t *match_row = rpz_malloc_array(t.nrows + 1U, sizeof(int32_t));
    size_t len;
    const uint8_t *blob = br_get_blob(r, &len);
    RcCoder rc;
    rc_init_decoder(&rc, blob, len);
    meta_code_columns(&rc, &t, match_row);

    blob = br_get_blob(r, &len);
    rc_init_decoder(&rc, blob, len);
    meta_code_bfactors(&rc, &t, match_row);
    free(match_row);

    StructView view;
    if (!sv_build(&view, &t)) {
        rpz_die("corrupt archive: atom name column missing");
    }

    size_t seg_len;
    uint8_t *seg_raw = bytecm_decompress(r, &seg_len);
    size_t nseg = 0;
    Segment *segs = coord_read_segments(seg_raw, seg_len, view.nres, (CoderKind)coder, &nseg);
    free(seg_raw);

    blob = br_get_blob(r, &len);
    rc_init_decoder(&rc, blob, len);
    coord_code(&rc, &view, (CoderKind)coder, segs, nseg, (int32_t)bound, t.cols[xc].values,
               t.cols[yc].values, t.cols[zc].values, NULL, NULL);
    free(segs);
    sv_free(&view);

    ByteBuf rendered;
    bb_init(&rendered);
    cif_render(&t, &rendered);
    cif_free(&t);
    free(text);
    bb_reserve(&rendered, 1);
    *out_len = rendered.len;
    return rendered.data;
}

void rpz_compress(const uint8_t *src, size_t n, const RpzOptions *opt, ByteBuf *out, RpzStats *st)
{
    memset(st, 0, sizeof(*st));
    st->input_bytes = n;
    uint32_t crc = rpz_crc32(src, n);
    ByteBuf body;
    bb_init(&body);

    int format = FORMAT_RAW;
    int done = 0;
    int want_fasta = opt->format == FORMAT_FASTA || (opt->format == FORMAT_AUTO && n > 0 && src[0] == '>');
    int want_cif = opt->format == FORMAT_CIF || (opt->format == FORMAT_AUTO && !want_fasta);
    if (want_fasta) {
        FastaStats fs;
        bb_put(&body, seq_config_pack(&opt->seq));
        if (fasta_compress(&body, src, n, &opt->seq, &fs)) {
            format = FORMAT_FASTA;
            st->seq_residues = fs.n_residues;
            st->seq_sequences = fs.n_sequences;
            st->seq_header_bytes = fs.header_bytes;
            st->seq_residue_bytes = fs.residue_bytes;
            done = 1;
        }
    } else if (want_cif) {
        done = compress_cif(src, n, opt, &body, st, &crc);
        if (done) {
            format = FORMAT_CIF;
        }
    }
    if (!done) {
        body.len = 0;
        bytecm_compress(&body, src, n);
        format = FORMAT_RAW;
    }

    size_t start = out->len;
    bb_append(out, MAGIC, sizeof(MAGIC));
    bb_put(out, (uint8_t)format);
    for (int s = 0; s < 4; s++) {
        bb_put(out, (uint8_t)(crc >> (8 * s)));
    }
    bb_append(out, body.data, body.len);
    bb_free(&body);
    st->format_used = format;
    st->output_bytes = out->len - start;
}

uint8_t *rpz_decompress(const uint8_t *src, size_t n, size_t *out_len)
{
    ByteReader r;
    br_init(&r, src, n);
    const uint8_t *magic = br_get_bytes(&r, sizeof(MAGIC));
    if (memcmp(magic, MAGIC, sizeof(MAGIC)) != 0) {
        rpz_die("not an RPZ archive");
    }
    int format = br_get(&r);
    uint32_t crc = 0;
    for (int s = 0; s < 4; s++) {
        crc |= (uint32_t)br_get(&r) << (8 * s);
    }
    uint8_t *out = NULL;
    if (format == FORMAT_RAW) {
        out = bytecm_decompress(&r, out_len);
    } else if (format == FORMAT_FASTA) {
        SeqConfig cfg = seq_config_unpack(br_get(&r));
        out = fasta_decompress(&r, out_len, &cfg);
    } else if (format == FORMAT_CIF) {
        out = decompress_cif(&r, out_len);
    } else {
        rpz_die("corrupt archive: unknown format %d", format);
    }
    if (rpz_crc32(out, *out_len) != crc) {
        rpz_die("integrity check failed: CRC-32 mismatch after decompression");
    }
    return out;
}

void rpz_stats_write_json(const RpzStats *s, const RpzOptions *opt, const char *path)
{
    static const char *const format_names[] = {"auto", "raw", "fasta", "cif"};
    static const char *const coder_names[] = {"delta", "dict", "s1", "s2", "s3"};
    FILE *f = fopen(path, "w");
    if (f == NULL) {
        rpz_die("cannot open '%s' for writing", path);
    }
    fprintf(f, "{\"format\":\"%s\",\"coder\":\"%s\",\"coder_used\":\"%s\",\"error_bound\":%d,\"seq_config\":%u,",
            format_names[s->format_used], coder_names[opt->coder], coder_names[s->coder_used], opt->error_bound,
            (unsigned)seq_config_pack(&opt->seq));
    fprintf(f, "\"input_bytes\":%zu,\"output_bytes\":%zu,\"n_atoms\":%zu,\"n_residues\":%zu,\"n_polymer_chains\":%zu,",
            s->input_bytes, s->output_bytes, s->n_atoms, s->n_residues, s->n_polymer_chains);
    fprintf(f, "\"text_bytes\":%zu,\"dict_bytes\":%zu,\"exception_bytes\":%zu,", s->text_bytes,
            s->dict_bytes, s->exception_bytes);
    fprintf(f, "\"meta_bytes\":%zu,\"bfactor_bytes\":%zu,\"segment_bytes\":%zu,\"coord_bytes\":%zu,",
            s->meta_bytes, s->bfactor_bytes, s->segment_bytes, s->coord_bytes);
    fprintf(f, "\"seq_residues\":%zu,\"seq_sequences\":%zu,\"seq_header_bytes\":%zu,", s->seq_residues,
            s->seq_sequences, s->seq_header_bytes);
    fprintf(f, "\"seq_residue_bytes\":%zu,", s->seq_residue_bytes);
    fprintf(f, "\"nsegments\":%zu,\"templated_residues\":%zu,\"atoms_by_source\":[", s->coord.nsegments,
            s->coord.templated_residues);
    for (int i = 0; i < 6; i++) {
        fprintf(f, "%s%zu", i > 0 ? "," : "", s->coord.atoms_by_source[i]);
    }
    fprintf(f, "]}\n");
    if (fclose(f) != 0) {
        rpz_die("close error on '%s'", path);
    }
}
