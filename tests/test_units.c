/**
 * @file test_units.c
 * @brief Unit tests for the compressor's components.
 *
 * Each test states a property that must hold, on deterministic pseudo-random
 * inputs.  Run under AddressSanitizer and UndefinedBehaviorSanitizer by `make test`.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "bytebuf.h"
#include "bytecm.h"
#include "cif.h"
#include "cm.h"
#include "fasta.h"
#include "geom.h"
#include "intcoder.h"
#include "rangecoder.h"
#include "rpz.h"
#include "seqmodel.h"

static int g_failures = 0;

#define CHECK(cond)                                                     \
    do {                                                                \
        if (!(cond)) {                                                  \
            fprintf(stderr, "FAIL %s:%d: %s\n", __FILE__, __LINE__, #cond); \
            g_failures++;                                               \
        }                                                               \
    } while (0)

/** Small deterministic generator, so that failures are reproducible. */
static uint32_t g_state = 12345U;
static uint32_t next_random(void)
{
    g_state ^= g_state << 13;
    g_state ^= g_state >> 17;
    g_state ^= g_state << 5;
    return g_state;
}

static void test_varints(void)
{
    static const int64_t values[] = {0, 1, -1, 127, 128, -128, 300, INT32_MAX, INT32_MIN,
                                     INT64_MAX, INT64_MIN};
    ByteBuf b;
    bb_init(&b);
    size_t n = sizeof(values) / sizeof(values[0]);
    for (size_t i = 0; i < n; i++) {
        bb_put_svarint(&b, values[i]);
    }
    ByteReader r;
    br_init(&r, b.data, b.len);
    for (size_t i = 0; i < n; i++) {
        CHECK(br_get_svarint(&r) == values[i]);
    }
    CHECK(r.pos == b.len);
    bb_free(&b);
}

static void test_crc32_known_value(void)
{
    /* Standard check value for CRC-32/ISO-HDLC. */
    CHECK(rpz_crc32("123456789", 9) == UINT32_C(0xCBF43926));
}

static void test_squash_monotone(void)
{
    cm_init_tables();
    int previous = -1;
    for (int x = -2047; x <= 2047; x++) {
        int v = cm_squash(x);
        CHECK(v >= previous);
        CHECK(v >= 0 && v <= 4095);
        previous = v;
    }
    /* Stretch must approximately invert squash through the useful range. */
    for (int x = -1500; x <= 1500; x += 50) {
        int back = cm_stretch(cm_squash(x));
        CHECK(abs(back - x) <= 64);
    }
}

static void test_arithmetic_coder(void)
{
    enum { N = 100000 };
    uint8_t *bits = malloc(N);
    uint32_t *probs = malloc(N * sizeof(uint32_t));
    for (size_t i = 0; i < N; i++) {
        probs[i] = 1U + next_random() % 65535U;
        bits[i] = (uint8_t)((next_random() & 0xFFFFU) < probs[i]);
    }
    ByteBuf out;
    bb_init(&out);
    RcCoder enc;
    rc_init_encoder(&enc, &out);
    for (size_t i = 0; i < N; i++) {
        rc_code_bit(&enc, bits[i], probs[i]);
    }
    rc_finish(&enc);
    RcCoder dec;
    rc_init_decoder(&dec, out.data, out.len);
    int mismatches = 0;
    for (size_t i = 0; i < N; i++) {
        mismatches += rc_code_bit(&dec, 0, probs[i]) != bits[i];
    }
    CHECK(mismatches == 0);
    bb_free(&out);
    free(bits);
    free(probs);
}

static void test_arithmetic_coder_efficiency(void)
{
    /* A correctly modelled skewed source must code close to its entropy. */
    enum { N = 200000 };
    const uint32_t p1 = 6554; /* about 0.1 */
    double entropy = 0.0;
    ByteBuf out;
    bb_init(&out);
    RcCoder enc;
    rc_init_encoder(&enc, &out);
    for (size_t i = 0; i < N; i++) {
        int bit = (next_random() & 0xFFFFU) < p1;
        double p = (double)p1 / 65536.0;
        entropy -= log2(bit ? p : 1.0 - p);
        rc_code_bit(&enc, bit, p1);
    }
    rc_finish(&enc);
    CHECK((double)out.len * 8.0 < entropy * 1.001 + 64.0);
    bb_free(&out);
}

static void test_intcoder_roundtrip(void)
{
    enum { N = 50000 };
    int32_t *values = malloc(N * sizeof(int32_t));
    for (size_t i = 0; i < N; i++) {
        unsigned shift = next_random() % 31U;
        int32_t v = (int32_t)(next_random() >> (shift + 1U));
        values[i] = (next_random() & 1U) != 0 ? v : -v;
    }
    values[0] = 0;
    values[1] = INT32_MAX;
    values[2] = -INT32_MAX;
    static const uint32_t sizes[2] = {4U, 16U};
    ByteBuf out;
    bb_init(&out);
    RcCoder rc;
    IntCoder ic;
    rc_init_encoder(&rc, &out);
    ic_init(&ic, 2, sizes, 1, 255U);
    for (size_t i = 0; i < N; i++) {
        uint32_t ctx[2] = {(uint32_t)(i % 4U), (uint32_t)(i % 16U)};
        ic_code(&ic, &rc, values[i], ctx, 0);
    }
    rc_finish(&rc);
    ic_free(&ic);
    rc_init_decoder(&rc, out.data, out.len);
    ic_init(&ic, 2, sizes, 1, 255U);
    int mismatches = 0;
    for (size_t i = 0; i < N; i++) {
        uint32_t ctx[2] = {(uint32_t)(i % 4U), (uint32_t)(i % 16U)};
        mismatches += ic_code(&ic, &rc, 0, ctx, 0) != values[i];
    }
    ic_free(&ic);
    CHECK(mismatches == 0);
    bb_free(&out);
    free(values);
}

static void test_bytecm_roundtrip(void)
{
    static const char *const inputs[] = {"", "a", "aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa",
                                         "data_1ABC\n#\nloop_\n_entity.id\n1\n2\n#\n"};
    for (size_t i = 0; i < sizeof(inputs) / sizeof(inputs[0]); i++) {
        size_t n = strlen(inputs[i]);
        ByteBuf out;
        bb_init(&out);
        bytecm_compress(&out, (const uint8_t *)inputs[i], n);
        ByteReader r;
        br_init(&r, out.data, out.len);
        size_t m;
        uint8_t *back = bytecm_decompress(&r, &m);
        CHECK(m == n && memcmp(back, inputs[i], n) == 0);
        free(back);
        bb_free(&out);
    }
}

/** Build a sequence of diverged tandem repeats. */
static void make_repeats(ByteBuf *b, unsigned copies, unsigned unit, unsigned percent_mutated)
{
    static const char alphabet[] = "ACDEFGHIKLMNPQRSTVWY";
    char *consensus = malloc(unit);
    for (unsigned i = 0; i < unit; i++) {
        consensus[i] = alphabet[next_random() % 20U];
    }
    for (unsigned c = 0; c < copies; c++) {
        for (unsigned i = 0; i < unit; i++) {
            char letter = consensus[i];
            if (next_random() % 100U < percent_mutated) {
                letter = alphabet[next_random() % 20U];
            }
            bb_put(b, (uint8_t)letter);
        }
    }
    free(consensus);
}

static size_t seq_compressed_size(const ByteBuf *in, const SeqConfig *cfg)
{
    ByteBuf out;
    bb_init(&out);
    CHECK(seq_compress(&out, in->data, in->len, cfg) == 1);
    ByteReader r;
    br_init(&r, out.data, out.len);
    size_t m;
    uint8_t *back = seq_decompress(&r, &m, cfg);
    CHECK(m == in->len && memcmp(back, in->data, m) == 0);
    free(back);
    size_t size = out.len;
    bb_free(&out);
    return size;
}

static void test_seqmodel_feature_combinations(void)
{
    /* Every feature mask must round trip: ablation results depend on it. */
    ByteBuf in;
    bb_init(&in);
    make_repeats(&in, 12, 40, 25);
    for (unsigned mask = 0; mask < 64U; mask++) {
        SeqConfig cfg = seq_config_unpack((uint8_t)mask);
        (void)seq_compressed_size(&in, &cfg);
    }
    bb_free(&in);
}

static void test_copy_experts_help_on_repeats(void)
{
    /* A hypothesis the design rests on, at a divergence where it must clearly hold. */
    ByteBuf in;
    bb_init(&in);
    make_repeats(&in, 100, 40, 20);
    SeqConfig with = seq_config_default();
    SeqConfig without = seq_config_default();
    without.use_copy = 0;
    without.use_tolerant = 0;
    without.use_high_order = 0;
    CHECK(seq_compressed_size(&in, &with) < seq_compressed_size(&in, &without));
    bb_free(&in);
}

static void test_seqmodel_edge_alphabets(void)
{
    SeqConfig cfg = seq_config_default();
    ByteBuf in;
    bb_init(&in);
    (void)seq_compressed_size(&in, &cfg); /* empty */
    bb_append(&in, "AAAAAAAA", 8);
    (void)seq_compressed_size(&in, &cfg); /* one symbol */
    bb_append(&in, "BA", 2);
    (void)seq_compressed_size(&in, &cfg); /* two symbols */
    bb_free(&in);
}

static void test_fasta_layouts(void)
{
    static const char *const accepted[] = {">a\nACGT\n", ">a\nACGT", ">a\nAC\nGT\n>b\nA\n",
                                           ">a\n>b\nAC\n"};
    static const char *const declined[] = {"ACGT\n", ">a\nA\nACG\n", ">a\nAC\n\nGT\n"};
    SeqConfig cfg = seq_config_default();
    for (size_t i = 0; i < sizeof(accepted) / sizeof(accepted[0]); i++) {
        size_t n = strlen(accepted[i]);
        ByteBuf out;
        bb_init(&out);
        FastaStats stats;
        CHECK(fasta_compress(&out, (const uint8_t *)accepted[i], n, &cfg, &stats) == 1);
        ByteReader r;
        br_init(&r, out.data, out.len);
        size_t m;
        uint8_t *back = fasta_decompress(&r, &m, &cfg);
        CHECK(m == n && memcmp(back, accepted[i], n) == 0);
        free(back);
        bb_free(&out);
    }
    for (size_t i = 0; i < sizeof(declined) / sizeof(declined[0]); i++) {
        ByteBuf out;
        bb_init(&out);
        FastaStats stats;
        CHECK(fasta_compress(&out, (const uint8_t *)declined[i], strlen(declined[i]), &cfg,
                             &stats) == 0);
        bb_free(&out);
    }
}

static void test_fixed_point_parsing(void)
{
    int32_t v = 0;
    char buf[32];
    CHECK(cif_parse_fixed("12.345", 6, 3, &v) == 1 && v == 12345);
    CHECK(cif_parse_fixed("-0.001", 6, 3, &v) == 1 && v == -1);
    CHECK(cif_parse_fixed("0.000", 5, 3, &v) == 1 && v == 0);
    /* Forms that cannot be regenerated from the value must be refused. */
    CHECK(cif_parse_fixed("-0.000", 6, 3, &v) == 0);
    CHECK(cif_parse_fixed("01.000", 6, 3, &v) == 0);
    CHECK(cif_parse_fixed("1.00", 4, 3, &v) == 0);
    CHECK(cif_parse_fixed("1.0000", 6, 3, &v) == 0);
    CHECK(cif_parse_fixed("?", 1, 3, &v) == 0);
    CHECK(cif_parse_fixed("", 0, 3, &v) == 0);
    static const int32_t round_trip[] = {0, 1, -1, 999, 1000, -1000, 123456, INT32_MAX, -INT32_MAX};
    for (size_t i = 0; i < sizeof(round_trip) / sizeof(round_trip[0]); i++) {
        for (int d = 0; d <= 3; d++) {
            size_t n = cif_format_fixed(round_trip[i], d, buf);
            int32_t back = 0;
            CHECK(cif_parse_fixed(buf, n, d, &back) == 1 && back == round_trip[i]);
        }
    }
}

static void test_superposition_recovers_rotation(void)
{
    enum { N = 40 };
    double tmpl[N * 3];
    double target[N * 3];
    double truth[4] = {0.8, 0.2, -0.4, 0.4};
    double norm = 0.0;
    for (int k = 0; k < 4; k++) {
        norm += truth[k] * truth[k];
    }
    for (int k = 0; k < 4; k++) {
        truth[k] /= sqrt(norm);
    }
    double m[9];
    geom_quat_to_matrix(truth, m);
    /* The matrix must be orthonormal with determinant +1. */
    double det = m[0] * (m[4] * m[8] - m[5] * m[7]) - m[1] * (m[3] * m[8] - m[5] * m[6]) +
                 m[2] * (m[3] * m[7] - m[4] * m[6]);
    CHECK(fabs(det - 1.0) < 1e-12);
    for (int i = 0; i < N; i++) {
        double p[3];
        for (int k = 0; k < 3; k++) {
            p[k] = (double)(next_random() % 20000U) / 100.0 - 100.0;
            tmpl[3 * i + k] = p[k];
        }
        for (int k = 0; k < 3; k++) {
            target[3 * i + k] = m[3 * k] * p[0] + m[3 * k + 1] * p[1] + m[3 * k + 2] * p[2] + 7.0 * k;
        }
    }
    double q[4];
    double ct[3];
    double cm[3];
    double rmsd = geom_superpose(target, tmpl, N, q, ct, cm);
    CHECK(rmsd < 1e-5);
    double agreement = fabs(q[0] * truth[0] + q[1] * truth[1] + q[2] * truth[2] + q[3] * truth[3]);
    CHECK(fabs(agreement - 1.0) < 1e-9);
}

static void test_local_frame_is_rigid_invariant(void)
{
    /* The core assumption of Strategy 3: rigidly moved geometry predicts exactly. */
    double a[3] = {1.0, 2.0, 3.0};
    double b[3] = {2.5, 2.0, 3.0};
    double c[3] = {2.0, 3.5, 3.0};
    double p[3] = {0.5, 1.0, 4.0};
    double q[4] = {0.5, 0.5, -0.5, 0.5};
    double m[9];
    geom_quat_to_matrix(q, m);
    double ma[3];
    double mb[3];
    double mc[3];
    double mp[3];
    for (int k = 0; k < 3; k++) {
        ma[k] = m[3 * k] * a[0] + m[3 * k + 1] * a[1] + m[3 * k + 2] * a[2] + 10.0;
        mb[k] = m[3 * k] * b[0] + m[3 * k + 1] * b[1] + m[3 * k + 2] * b[2] + 10.0;
        mc[k] = m[3 * k] * c[0] + m[3 * k + 1] * c[1] + m[3 * k + 2] * c[2] + 10.0;
        mp[k] = m[3 * k] * p[0] + m[3 * k + 1] * p[1] + m[3 * k + 2] * p[2] + 10.0;
    }
    LocalFrame f0;
    LocalFrame f1;
    CHECK(geom_frame(a, b, c, &f0) == 1);
    CHECK(geom_frame(ma, mb, mc, &f1) == 1);
    double local[3];
    double back[3];
    geom_to_local(&f0, p, local);
    geom_from_local(&f1, local, back);
    for (int k = 0; k < 3; k++) {
        CHECK(fabs(back[k] - mp[k]) < 1e-9);
    }
    double collinear[3] = {4.0, 2.0, 3.0};
    CHECK(geom_frame(a, b, collinear, &f0) == 0);
}

/** A two-chain synthetic structure with a rigidly moved second chain. */
static void make_cif(ByteBuf *b, int with_oddities)
{
    static const char *const names[4] = {"N", "CA", "C", "O"};
    const char *header =
        "data_TEST\n#\nloop_\n_atom_site.group_PDB\n_atom_site.id\n_atom_site.type_symbol\n"
        "_atom_site.label_atom_id\n_atom_site.label_comp_id\n_atom_site.label_asym_id\n"
        "_atom_site.label_seq_id\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n"
        "_atom_site.occupancy\n_atom_site.B_iso_or_equiv\n_atom_site.pdbx_PDB_model_num\n";
    bb_append(b, header, strlen(header));
    int id = 1;
    char line[256];
    for (int chain = 0; chain < 2; chain++) {
        for (int res = 0; res < 20; res++) {
            for (int a = 0; a < 4; a++) {
                double x = 3.8 * res + 1.1 * a + 0.1 * (next_random() % 5U);
                double y = 5.0 * (res % 7) - 0.7 * a;
                double z = 1.3 * a;
                double px = chain == 0 ? x : -y + 40.0;
                double py = chain == 0 ? y : x - 12.5;
                const char *bf = with_oddities && id == 17 ? "?" : "20.50";
                int n = snprintf(line, sizeof(line),
                                 "ATOM %d %c %s ALA %c %d %.3f %.3f %.3f 1.00 %s 1\n", id,
                                 names[a][0], names[a], chain == 0 ? 'A' : 'B', res + 1, px, py, z,
                                 bf);
                bb_append(b, line, (size_t)n);
                id++;
            }
        }
    }
    const char *footer = "#\nloop_\n_other.value\n1\n#\n";
    bb_append(b, footer, strlen(footer));
}

static void test_container_roundtrip_all_coders(void)
{
    for (int oddities = 0; oddities <= 1; oddities++) {
        ByteBuf in;
        bb_init(&in);
        make_cif(&in, oddities);
        for (int coder = CODER_DELTA; coder <= CODER_S3; coder++) {
            RpzOptions opt = rpz_options_default();
            opt.coder = (CoderKind)coder;
            ByteBuf out;
            bb_init(&out);
            RpzStats stats;
            rpz_compress(in.data, in.len, &opt, &out, &stats);
            CHECK(stats.format_used == FORMAT_CIF);
            size_t m;
            uint8_t *back = rpz_decompress(out.data, out.len, &m);
            CHECK(m == in.len && memcmp(back, in.data, m) == 0);
            free(back);
            bb_free(&out);
        }
        bb_free(&in);
    }
}

static void test_error_bound_is_respected(void)
{
    ByteBuf in;
    bb_init(&in);
    make_cif(&in, 0);
    static const int32_t bounds[3] = {1, 10, 100};
    for (int coder = CODER_DELTA; coder <= CODER_S3; coder++) {
        for (int i = 0; i < 3; i++) {
            RpzOptions opt = rpz_options_default();
            opt.coder = (CoderKind)coder;
            opt.error_bound = bounds[i];
            ByteBuf out;
            bb_init(&out);
            RpzStats stats;
            rpz_compress(in.data, in.len, &opt, &out, &stats);
            size_t m;
            uint8_t *back = rpz_decompress(out.data, out.len, &m);
            AtomTable a;
            AtomTable b;
            CHECK(cif_parse(in.data, in.len, &a) == 1);
            CHECK(cif_parse(back, m, &b) == 1);
            CHECK(a.nrows == b.nrows);
            static const ColumnRole roles[3] = {ROLE_X, ROLE_Y, ROLE_Z};
            for (int k = 0; k < 3; k++) {
                const int32_t *va = a.cols[cif_find_role(&a, roles[k])].values;
                const int32_t *vb = b.cols[cif_find_role(&b, roles[k])].values;
                for (size_t r = 0; r < a.nrows; r++) {
                    CHECK(abs(va[r] - vb[r]) <= bounds[i]);
                }
            }
            cif_free(&a);
            cif_free(&b);
            free(back);
            bb_free(&out);
        }
    }
    bb_free(&in);
}

/* Lossy rounding can shorten a column's widest token while its padding stays. */
static void test_comparison_accepts_overpadded_rows(void)
{
    static const char text[] =
        "data_x\nloop_\n_atom_site.id\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n"
        "1 1.000  2.000 3.000 \n2 -1.000 2.500 3.500 \n#\n";
    static const char overpadded[] =
        "data_x\nloop_\n_atom_site.id\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n"
        "1 1.000   2.000 3.000 \n2 -1.000  2.500 3.500 \n#\n";
    AtomTable t;
    CHECK(cif_parse((const uint8_t *)text, sizeof(text) - 1U, &t) == 1);
    cif_free(&t);
    CHECK(cif_parse((const uint8_t *)overpadded, sizeof(overpadded) - 1U, &t) == 0);
    CHECK(cif_parse_values((const uint8_t *)overpadded, sizeof(overpadded) - 1U, &t) == 1);
    CHECK(t.nrows == 2);
    cif_free(&t);
}

static void test_cif_nonconforming_falls_back(void)
{
    static const char *const inputs[] = {
        "no atom loop here\n",
        "data_X\nloop_\n_atom_site.id\n_atom_site.Cartn_x\n1\n2 3.000\n", /* jagged */
        "data_X\nloop_\n_atom_site.id\n1\n#\n",                           /* no coordinates */
    };
    for (size_t i = 0; i < sizeof(inputs) / sizeof(inputs[0]); i++) {
        RpzOptions opt = rpz_options_default();
        size_t n = strlen(inputs[i]);
        ByteBuf out;
        bb_init(&out);
        RpzStats stats;
        rpz_compress((const uint8_t *)inputs[i], n, &opt, &out, &stats);
        CHECK(stats.format_used == FORMAT_RAW);
        size_t m;
        uint8_t *back = rpz_decompress(out.data, out.len, &m);
        CHECK(m == n && memcmp(back, inputs[i], n) == 0);
        free(back);
        bb_free(&out);
    }
}

int main(void)
{
    test_varints();
    test_crc32_known_value();
    test_squash_monotone();
    test_arithmetic_coder();
    test_arithmetic_coder_efficiency();
    test_intcoder_roundtrip();
    test_bytecm_roundtrip();
    test_seqmodel_feature_combinations();
    test_copy_experts_help_on_repeats();
    test_seqmodel_edge_alphabets();
    test_fasta_layouts();
    test_fixed_point_parsing();
    test_superposition_recovers_rotation();
    test_local_frame_is_rigid_invariant();
    test_container_roundtrip_all_coders();
    test_error_bound_is_respected();
    test_comparison_accepts_overpadded_rows();
    test_cif_nonconforming_falls_back();
    if (g_failures != 0) {
        fprintf(stderr, "%d check(s) failed\n", g_failures);
        return 1;
    }
    puts("all unit tests passed");
    return 0;
}
