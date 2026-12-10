/**
 * @file main.c
 * @brief Command-line interface of the rpz compressor.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "bytebuf.h"
#include "cif.h"
#include "rpz.h"
#include "rpz_common.h"

static void usage(void)
{
    fputs(
        "usage:\n"
        "  rpz c [options] INPUT OUTPUT    compress\n"
        "  rpz d INPUT OUTPUT              decompress (verifies CRC-32)\n"
        "  rpz compare A.cif B.cif         coordinate differences between two structures\n"
        "\n"
        "options for compression:\n"
        "  -f auto|raw|fasta|cif           input format (default auto)\n"
        "  -s delta|dict|s1|s2|s3          coordinate method (default s3)\n"
        "  -e N                            per-axis error bound, in coordinate grid units\n"
        "                                  (default 0, lossless; N=100 is 0.1 A at 3 decimals)\n"
        "  --seq-config N                  residue model feature mask, for ablation:\n"
        "                                  1 high order, 2 local, 4 tolerant, 8 copy,\n"
        "                                  16 substitution-aware, 32 reduced seeds (default 63)\n"
        "  --no-struct-seeds               disable torsion-alphabet template seeding\n"
        "  --no-seq-seeds                  disable residue-name template seeding\n"
        "  --stats PATH                    write stream sizes as JSON\n",
        stderr);
    exit(2);
}

static int compress_command(int argc, char **argv)
{
    RpzOptions opt = rpz_options_default();
    const char *stats_path = NULL;
    const char *paths[2] = {NULL, NULL};
    int npaths = 0;
    for (int i = 2; i < argc; i++) {
        const char *a = argv[i];
        if (strcmp(a, "-f") == 0 && i + 1 < argc) {
            const char *v = argv[++i];
            if (strcmp(v, "auto") == 0) {
                opt.format = FORMAT_AUTO;
            } else if (strcmp(v, "raw") == 0) {
                opt.format = FORMAT_RAW;
            } else if (strcmp(v, "fasta") == 0) {
                opt.format = FORMAT_FASTA;
            } else if (strcmp(v, "cif") == 0) {
                opt.format = FORMAT_CIF;
            } else {
                usage();
            }
        } else if (strcmp(a, "-s") == 0 && i + 1 < argc) {
            const char *v = argv[++i];
            if (strcmp(v, "delta") == 0) {
                opt.coder = CODER_DELTA;
            } else if (strcmp(v, "dict") == 0) {
                opt.coder = CODER_DICT;
            } else if (strcmp(v, "s1") == 0) {
                opt.coder = CODER_S1;
            } else if (strcmp(v, "s2") == 0) {
                opt.coder = CODER_S2;
            } else if (strcmp(v, "s3") == 0) {
                opt.coder = CODER_S3;
            } else {
                usage();
            }
        } else if (strcmp(a, "-e") == 0 && i + 1 < argc) {
            long e = strtol(argv[++i], NULL, 10);
            if (e < 0 || e > 1000000) {
                usage();
            }
            opt.error_bound = (int32_t)e;
        } else if (strcmp(a, "--seq-config") == 0 && i + 1 < argc) {
            long c = strtol(argv[++i], NULL, 10);
            if (c < 0 || c > 63) {
                usage();
            }
            opt.seq = seq_config_unpack((uint8_t)c);
        } else if (strcmp(a, "--no-struct-seeds") == 0) {
            opt.use_struct_seeds = 0;
        } else if (strcmp(a, "--no-seq-seeds") == 0) {
            opt.use_seq_seeds = 0;
        } else if (strcmp(a, "--stats") == 0 && i + 1 < argc) {
            stats_path = argv[++i];
        } else if (a[0] != '-' && npaths < 2) {
            paths[npaths++] = a;
        } else {
            usage();
        }
    }
    if (npaths != 2) {
        usage();
    }
    size_t n;
    uint8_t *src = rpz_read_file(paths[0], &n);
    ByteBuf out;
    bb_init(&out);
    RpzStats stats;
    rpz_compress(src, n, &opt, &out, &stats);
    rpz_write_file(paths[1], out.data, out.len);
    if (stats_path != NULL) {
        rpz_stats_write_json(&stats, &opt, stats_path);
    }
    bb_free(&out);
    free(src);
    return 0;
}

static int decompress_command(int argc, char **argv)
{
    if (argc != 4) {
        usage();
    }
    size_t n;
    uint8_t *src = rpz_read_file(argv[2], &n);
    size_t m;
    uint8_t *dst = rpz_decompress(src, n, &m);
    rpz_write_file(argv[3], dst, m);
    free(dst);
    free(src);
    return 0;
}

/** Report RMSD and maximum per-axis difference between same-shaped structures. */
static int compare_command(int argc, char **argv)
{
    if (argc != 4) {
        usage();
    }
    size_t na;
    size_t nb;
    uint8_t *a = rpz_read_file(argv[2], &na);
    uint8_t *b = rpz_read_file(argv[3], &nb);
    AtomTable ta;
    AtomTable tb;
    if (!cif_parse_values(a, na, &ta)) {
        rpz_die("cannot parse '%s'", argv[2]);
    }
    if (!cif_parse_values(b, nb, &tb)) {
        rpz_die("cannot parse '%s'", argv[3]);
    }
    if (ta.nrows != tb.nrows) {
        rpz_die("structures differ in atom count");
    }
    static const ColumnRole roles[3] = {ROLE_X, ROLE_Y, ROLE_Z};
    double scale = 1.0;
    double sum = 0.0;
    int64_t max_axis = 0;
    for (int k = 0; k < 3; k++) {
        int ca = cif_find_role(&ta, roles[k]);
        int cb = cif_find_role(&tb, roles[k]);
        if (ca < 0 || cb < 0 || ta.cols[ca].kind != COL_FIXED || tb.cols[cb].kind != COL_FIXED ||
            ta.cols[ca].decimals != tb.cols[cb].decimals) {
            rpz_die("coordinate columns are not comparable");
        }
        scale = pow(10.0, ta.cols[ca].decimals);
        for (size_t i = 0; i < ta.nrows; i++) {
            int64_t d = (int64_t)ta.cols[ca].values[i] - tb.cols[cb].values[i];
            int64_t ad = d < 0 ? -d : d;
            if (ad > max_axis) {
                max_axis = ad;
            }
            sum += (double)(d * d);
        }
    }
    printf("{\"atoms\":%zu,\"rmsd_angstrom\":%.6f,\"max_axis_angstrom\":%.6f}\n", ta.nrows,
           sqrt(sum / (double)ta.nrows) / scale, (double)max_axis / scale);
    cif_free(&ta);
    cif_free(&tb);
    free(a);
    free(b);
    return 0;
}

int main(int argc, char **argv)
{
    if (argc < 2) {
        usage();
    }
    if (strcmp(argv[1], "c") == 0) {
        return compress_command(argc, argv);
    }
    if (strcmp(argv[1], "d") == 0) {
        return decompress_command(argc, argv);
    }
    if (strcmp(argv[1], "compare") == 0) {
        return compare_command(argc, argv);
    }
    usage();
    return 2;
}
