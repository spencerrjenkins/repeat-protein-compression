# Build for the rpz compressor and its tests.
#
# -ffp-contract=off is required for correctness, not just style: fused
# multiply-add changes floating-point results between targets, and encoder and
# decoder must compute bit-identical predictions.

CC      ?= cc
CSTD    := -std=c17
WARN    := -Wall -Wextra -Wpedantic -Wshadow -Wconversion -Wstrict-prototypes
FPFLAGS := -ffp-contract=off -fno-fast-math
CFLAGS  ?= -O2
LDLIBS  := -lm

SRC := src/bytebuf.c src/bytecm.c src/cif.c src/cm.c src/coord.c src/fasta.c \
       src/geom.c src/intcoder.c src/localpred.c src/meta.c src/rangecoder.c src/rpz.c \
       src/rpz_common.c src/seqmodel.c src/structview.c src/templates.c

.PHONY: all sanitize test clean

all: build/rpz

build/rpz: $(SRC) src/main.c $(wildcard src/*.h)
	@mkdir -p build
	$(CC) $(CSTD) $(CFLAGS) $(FPFLAGS) $(WARN) -Isrc $(SRC) src/main.c $(LDLIBS) -o $@

# AddressSanitizer and UndefinedBehaviorSanitizer build, for tests.
build/rpz-san: $(SRC) src/main.c $(wildcard src/*.h)
	@mkdir -p build
	$(CC) $(CSTD) -O1 -g -fsanitize=address,undefined -fno-sanitize-recover=undefined \
	    $(FPFLAGS) $(WARN) -Isrc $(SRC) src/main.c $(LDLIBS) -o $@

build/test_units: tests/test_units.c $(SRC) $(wildcard src/*.h)
	@mkdir -p build
	$(CC) $(CSTD) -O1 -g -fsanitize=address,undefined -fno-sanitize-recover=undefined \
	    $(FPFLAGS) $(WARN) -Isrc $(SRC) tests/test_units.c $(LDLIBS) -o $@

sanitize: build/rpz-san

test: build/test_units build/rpz-san
	build/test_units
	sh tests/roundtrip.sh build/rpz-san

clean:
	rm -rf build
