# xtea-scan build. Links htslib via pkg-config — NO hardcoded paths (works for local, conda, container).
#
# Local build: point pkg-config at the htslib 1.22 install, e.g.
#   PKG_CONFIG_PATH=/home/cos689/software/lib/pkgconfig make
# In conda/container the packaged htslib's .pc is already on PKG_CONFIG_PATH.

CXX     ?= g++
CXXFLAGS ?= -O2 -Wall -Wextra -std=c++17 -pthread
PKG     ?= pkg-config
comma   := ,

# Optional htslib prefix. Empty by default: the build uses the htslib that pkg-config finds on
# PKG_CONFIG_PATH. To decode BAM/CRAM faster, build htslib with libdeflate (BGZF blocks are then
# inflated by libdeflate instead of zlib; the decoded bytes are the same) and point HTS_PREFIX at
# its install prefix:
#   ./configure --prefix=/opt/htslib-deflate --with-libdeflate \
#       CPPFLAGS=-I/opt/libdeflate/include LDFLAGS="-L/opt/libdeflate/lib -Wl,-rpath,/opt/libdeflate/lib"
#   make && make install
#   make -C src/csrc HTS_PREFIX=/opt/htslib-deflate
# The pkg-config htslib is also used when $(HTS_PREFIX)/lib/pkgconfig/htslib.pc does not exist,
# so the default below is a no-op on any machine that lacks that install (the zlib build is the
# fallback); pass HTS_PREFIX= on the command line to force the pkg-config htslib.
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

.PHONY: all clean check-hts FORCE
all: check-hts $(BIN)

# Rebuild when the htslib flags change (another HTS_PREFIX or PKG_CONFIG_PATH), not only when a
# source file does: the stamp is rewritten only when its content differs.
HTS_STAMP := .hts_flags
HTS_ID    := $(HTS_CFLAGS) $(HTS_LIBS) $(RPATH)
$(HTS_STAMP): FORCE
	@echo '$(HTS_ID)' | cmp -s - $@ || echo '$(HTS_ID)' > $@

check-hts:
	@$(PKG) --exists htslib || { echo "ERROR: htslib not found by pkg-config. Set PKG_CONFIG_PATH."; exit 1; }
	@echo "htslib $$($(PKG) --modversion htslib) via $(HTS_LIBDIR)"

$(BIN): $(SRC) $(HDR) $(HTS_STAMP)
	$(CXX) $(CXXFLAGS) $(HTS_CFLAGS) -o $@ $< $(HTS_LIBS) $(RPATH)

clean:
	rm -f $(BIN) $(HTS_STAMP)
