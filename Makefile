VERSION := 0.1.0
PREFIX ?= /usr/local
DESTDIR ?=
CC ?= cc
CXX ?= c++
JOBS ?= 4

UNAME_S := $(shell uname -s)
UNAME_M := $(shell uname -m)

ifeq ($(UNAME_M),x86_64)
  ISA_FLAGS := -march=x86-64-v3 -mavx2 -mbmi2 -mno-avx512f
  GUARD_CFLAGS := -O2 -march=x86-64 -Wall -Wextra
else ifeq ($(UNAME_M),amd64)
  ISA_FLAGS := -march=x86-64-v3 -mavx2 -mbmi2 -mno-avx512f
  GUARD_CFLAGS := -O2 -march=x86-64 -Wall -Wextra
else ifeq ($(UNAME_M),arm64)
  ifeq ($(UNAME_S),Darwin)
    ISA_FLAGS := -mcpu=apple-m1
  else
    ISA_FLAGS := -march=armv8-a+simd
  endif
  GUARD_CFLAGS := -O2 -Wall -Wextra
else ifeq ($(UNAME_M),aarch64)
  ISA_FLAGS := -march=armv8-a+simd
  GUARD_CFLAGS := -O2 -Wall -Wextra
else
  $(error Unsupported architecture '$(UNAME_M)'. Waypoint v$(VERSION) supports x86_64 (AVX2+BMI2) and arm64/aarch64 (NEON))
endif

WFA_DIR := third_party/WFA2-lib
LIB_WFA := $(WFA_DIR)/lib/libwfa.a
BUILD_DIR := build
BIN_DIR := bin

CXXFLAGS := -O3 $(ISA_FLAGS) -std=c++20 -Icore -Isrc -I$(WFA_DIR)
CFLAGS := -O3 $(ISA_FLAGS) -I$(WFA_DIR)

WAYPOINT_BIN ?= $(BIN_DIR)/waypoint
BIWFA_BIN ?= $(BIN_DIR)/waypoint-biwfa
FUZZ_PAIRS ?= 100000

FROZEN_SUITES := test_groups test_direction check_short check_exit test_shifted_exit \
                 test_byte test_register test_cache test validate test_plateau test_cycle

.PHONY: all install uninstall test test-cpu-guard test-frozen test-cli test-fuzz dist clean

all: $(BIN_DIR)/waypoint $(BIN_DIR)/waypoint-biwfa

$(BUILD_DIR) $(BIN_DIR):
	@mkdir -p $@

$(LIB_WFA):
	$(MAKE) -C $(WFA_DIR) setup
	$(MAKE) -C $(WFA_DIR) -j$(JOBS) BUILD_EXAMPLES=0 BUILD_TOOLS=0 BUILD_WFA_PARALLEL=0 \
	  CC="$(CC)" CPP="$(CXX)" CC_FLAGS="-Wall -O3 -fPIE $(ISA_FLAGS)" build

$(BUILD_DIR)/fallback.o: core/fallback.c $(LIB_WFA) | $(BUILD_DIR)
	$(CC) $(CFLAGS) -c $< -o $@

$(BUILD_DIR)/cpu_guard.o: src/cpu_guard.c src/cpu_guard.h | $(BUILD_DIR)
	$(CC) $(GUARD_CFLAGS) -c $< -o $@

$(BIN_DIR)/waypoint: src/main.cpp src/fasta.hpp src/bench.hpp src/cpu_guard.h \
                     core/dispatcher.hpp core/long.hpp core/cuts.hpp core/wide.hpp \
                     core/tiny.hpp core/cycle.hpp core/plateau.hpp core/nano.hpp \
                     core/sieve.hpp core/prefix_bridge.hpp core/common.hpp \
                     $(BUILD_DIR)/fallback.o $(BUILD_DIR)/cpu_guard.o $(LIB_WFA) | $(BIN_DIR)
	$(CXX) $(CXXFLAGS) src/main.cpp $(BUILD_DIR)/fallback.o $(BUILD_DIR)/cpu_guard.o $(LIB_WFA) -lm -o $@

$(BIN_DIR)/waypoint-biwfa: src/biwfa_main.cpp src/fasta.hpp $(BUILD_DIR)/fallback.o $(BUILD_DIR)/cpu_guard.o $(LIB_WFA) | $(BIN_DIR)
	$(CXX) $(CXXFLAGS) src/biwfa_main.cpp $(BUILD_DIR)/fallback.o $(BUILD_DIR)/cpu_guard.o $(LIB_WFA) -lm -o $@

install: all
	install -d "$(DESTDIR)$(PREFIX)/bin"
	install -m 0755 $(BIN_DIR)/waypoint "$(DESTDIR)$(PREFIX)/bin/waypoint"
	install -m 0755 $(BIN_DIR)/waypoint-biwfa "$(DESTDIR)$(PREFIX)/bin/waypoint-biwfa"

uninstall:
	rm -f "$(DESTDIR)$(PREFIX)/bin/waypoint" "$(DESTDIR)$(PREFIX)/bin/waypoint-biwfa"

test: test-cpu-guard test-cli test-fuzz test-frozen
	@echo "ALL_TESTS_PASSED"

test-cpu-guard: $(BUILD_DIR)/cpu_guard.o | $(BUILD_DIR)
	$(CC) $(GUARD_CFLAGS) -Isrc tests/test_cpu_guard.c $(BUILD_DIR)/cpu_guard.o -o $(BUILD_DIR)/test_cpu_guard
	./$(BUILD_DIR)/test_cpu_guard

test-cli: $(WAYPOINT_BIN) $(BIWFA_BIN)
	sh tests/test_cli.sh "$(WAYPOINT_BIN)" "$(BIWFA_BIN)"

test-fuzz: $(WAYPOINT_BIN) $(BIWFA_BIN) | $(BUILD_DIR)
	$(CXX) -O2 -std=c++20 -pthread -Isrc tests/fuzz_installed.cpp -o $(BUILD_DIR)/fuzz_installed
	./$(BUILD_DIR)/fuzz_installed "$(WAYPOINT_BIN)" "$(BIWFA_BIN)" $(FUZZ_PAIRS)

test-frozen: $(BUILD_DIR)/fallback.o $(LIB_WFA) | $(BUILD_DIR)
	@mkdir -p $(BUILD_DIR)/frozen
	@ln -sfn ../../tests/frozen/data $(BUILD_DIR)/frozen/data
	@set -e; \
	for f in $(FROZEN_SUITES); do \
	  echo "=== Building and running frozen suite: $$f ==="; \
	  $(CXX) -O3 $(ISA_FLAGS) -std=c++20 -Icore -Itests/frozen "tests/frozen/$$f.cpp" $(BUILD_DIR)/fallback.o $(LIB_WFA) -lm -o "$(BUILD_DIR)/frozen/$$f"; \
	  ( cd $(BUILD_DIR)/frozen && \
	    case "$$f" in \
	      check_short) ./check_short data/pairs/ont-1k-*.txt data/pairs/sim-00*.txt ;; \
	      check_exit) ./check_exit data/pairs/ont-1k-[1234]4.txt data/pairs/sim-001000-*.txt ;; \
	      *) "./$$f" ;; \
	    esac \
	  ); \
	done
	@echo "FROZEN_12_SUITES_PASSED"

dist: clean
	@mkdir -p dist_stage/waypoint-$(VERSION)
	@cp -R Makefile README.md LICENSE THIRD_PARTY.md CITATION.cff .gitignore .github core src tests examples templates third_party dist_stage/waypoint-$(VERSION)/
	@rm -rf dist_stage/waypoint-$(VERSION)/third_party/WFA2-lib/bin \
	        dist_stage/waypoint-$(VERSION)/third_party/WFA2-lib/build \
	        dist_stage/waypoint-$(VERSION)/third_party/WFA2-lib/lib
	@tar -czf ../waypoint-$(VERSION).tar.gz -C dist_stage waypoint-$(VERSION)
	@rm -rf dist_stage
	@ls -lh ../waypoint-$(VERSION).tar.gz

clean:
	rm -rf $(BUILD_DIR) $(BIN_DIR) dist_stage waypoint-bench.csv
	rm -rf $(WFA_DIR)/bin $(WFA_DIR)/build $(WFA_DIR)/lib
