CC ?= cc
CFLAGS ?= -O2 -Wall -Wextra
BUILD ?= build
N ?= 50000
SRC = lib/fpdec.c
DEPS = $(SRC) lib/fpdec.h lib/fpdec_pow10_table.h
SHARED = -fPIC -shared
SAN = -fsanitize=address,undefined

.PHONY: all table test test-php test-san check-table clean

all: $(BUILD)/libfpdec.so

$(BUILD):
	mkdir -p $@

$(BUILD)/libfpdec.so: $(DEPS) | $(BUILD)
	$(CC) $(CFLAGS) $(SHARED) $(SRC) -o $@

$(BUILD)/libfpdec_no128.so: $(DEPS) | $(BUILD)
	$(CC) $(CFLAGS) $(SHARED) -U__SIZEOF_INT128__ $(SRC) -o $@

$(BUILD)/libfpdec_san.so: $(DEPS) | $(BUILD)
	$(CC) -O1 -g $(SHARED) $(SAN) $(SRC) -o $@

$(BUILD)/gen_table: lib/gen_table.c | $(BUILD)
	$(CC) $(CFLAGS) lib/gen_table.c -o $@

# Write to a temporary file first, so a failure leaves the old table intact.
table: $(BUILD)/gen_table
	$(BUILD)/gen_table > $(BUILD)/table.tmp
	mv $(BUILD)/table.tmp lib/fpdec_pow10_table.h

test: $(BUILD)/libfpdec.so $(BUILD)/libfpdec_no128.so check-table
	python3 -B tests/test_fpdec.py $(abspath $(BUILD))/libfpdec.so $(N)
	python3 -B tests/test_fpdec.py $(abspath $(BUILD))/libfpdec_no128.so $(N)

# Compares with the conversions of the installed PHP. Needs FFI and GMP.
test-php: $(BUILD)/libfpdec.so $(BUILD)/libfpdec_no128.so
	php tests/test_fpdec.php $(abspath $(BUILD))/libfpdec.so $(N)
	php tests/test_fpdec.php $(abspath $(BUILD))/libfpdec_no128.so $(N)

# GCC only: the sanitizer runtimes must be preloaded into python3.
test-san: $(BUILD)/libfpdec_san.so
	LD_PRELOAD="$$($(CC) -print-file-name=libasan.so) $$($(CC) -print-file-name=libubsan.so)" \
	ASAN_OPTIONS=detect_leaks=0 UBSAN_OPTIONS=halt_on_error=1 \
	python3 -B tests/test_fpdec.py $(abspath $(BUILD))/libfpdec_san.so 5000

check-table: $(BUILD)/gen_table
	$(BUILD)/gen_table | cmp - lib/fpdec_pow10_table.h

clean:
	rm -f $(BUILD)/fpdec.o $(BUILD)/libfpdec.so $(BUILD)/libfpdec_no128.so $(BUILD)/libfpdec_san.so $(BUILD)/gen_table
