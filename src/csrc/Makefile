# xtea-scan build. Links htslib via pkg-config — NO hardcoded paths (works for local, conda, container).
#
# Local build: point pkg-config at the htslib 1.22 install, e.g.
#   PKG_CONFIG_PATH=/home/cos689/software/lib/pkgconfig make
# In conda/container the packaged htslib's .pc is already on PKG_CONFIG_PATH.

CXX     ?= g++
CXXFLAGS ?= -O2 -Wall -Wextra -std=c++17 -pthread
PKG     ?= pkg-config
comma   := ,

# Optional htslib prefix built with libdeflate (configure --with-libdeflate): BGZF blocks are then
# inflated by libdeflate instead of zlib, which decodes the same bytes faster. Override with
# `make HTS_PREFIX=/path/to/prefix`, or `make HTS_PREFIX=` to use the htslib pkg-config finds on
# PKG_CONFIG_PATH. That htslib is also used when $(HTS_PREFIX)/lib/pkgconfig/htslib.pc does not exist.
HTS_PREFIX ?= /n/data1/hms/dbmi/park/corinne/auto-optimize/2026-12-11-xtea2/autooptimize/deps/htslib-1.22-libdeflate
HTS_PC_DIR := $(if $(HTS_PREFIX),$(wildcard $(HTS_PREFIX)/lib/pkgconfig/htslib.pc),)
ifneq ($(HTS_PC_DIR),)
PKG := PKG_CONFIG_PATH=$(HTS_PREFIX)/lib/pkgconfig $(PKG)
endif

HTS_CFLAGS := $(shell $(PKG) --cflags htslib)
HTS_LIBS   := $(shell $(PKG) --libs htslib)
HTS_LIBDIR := $(shell $(PKG) --variable=libdir htslib)
# Embed an rpath so the binary finds libhts at runtime without LD_LIBRARY_PATH.
RPATH      := $(if $(HTS_LIBDIR),-Wl$(comma)-rpath$(comma)$(HTS_LIBDIR),)

BIN := xtea_scan
SRC := xtea_scan.cpp
# The headers carry most of the code (realign.hpp, cns_emit.hpp) and are #included, not compiled
# separately -- so without listing them here `make` sees xtea_scan newer than xtea_scan.cpp and
# does nothing after a header-only edit, silently leaving the old binary in place.
HDR := realign.hpp cns_emit.hpp td_gather.hpp

.PHONY: all clean check-hts
all: check-hts $(BIN)

check-hts:
	@$(PKG) --exists htslib || { echo "ERROR: htslib not found by pkg-config. Set PKG_CONFIG_PATH."; exit 1; }
	@echo "htslib $$($(PKG) --modversion htslib) via $(HTS_LIBDIR)"

$(BIN): $(SRC) $(HDR)
	$(CXX) $(CXXFLAGS) $(HTS_CFLAGS) -o $@ $< $(HTS_LIBS) $(RPATH)

clean:
	rm -f $(BIN)
