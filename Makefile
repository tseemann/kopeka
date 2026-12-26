CXX      ?= clang++
PREFIX   ?= /usr/local
CXXFLAGS := -O3 -std=c++17 -Wall -Wextra -Wno-unused-parameter -pthread -Ithird_party/minimap2 $(EXTRA_CXXFLAGS)
LDFLAGS  := -pthread -lz -lm $(EXTRA_LDFLAGS)

# Auto-detect SIMD-accelerated zlib-ng for fast FASTQ.gz decompression (fallback: stock zlib)
USE_ZLIB_NG ?= auto
ifneq ($(USE_ZLIB_NG),0)
  ZNG_PREFIX := $(firstword $(foreach d,/opt/homebrew/opt/zlib-ng /usr/local/opt/zlib-ng $(CONDA_PREFIX) /usr/local /usr,$(if $(wildcard $(d)/include/zlib-ng.h),$(d))))
  ifneq ($(ZNG_PREFIX),)
    CXXFLAGS += -DKOPEKA_USE_ZLIB_NG -I$(ZNG_PREFIX)/include
    ifneq ($(ZNG_PREFIX),/usr)
      LDFLAGS := -L$(ZNG_PREFIX)/lib -Wl,-rpath,$(ZNG_PREFIX)/lib -lz-ng $(LDFLAGS)
    else
      LDFLAGS := -lz-ng $(LDFLAGS)
    endif
  endif
endif

UNAME_M := $(shell uname -m)
ifeq ($(UNAME_M),arm64)
  MM2_FLAGS := arm_neon=1 aarch64=1
else ifeq ($(UNAME_M),aarch64)
  MM2_FLAGS := arm_neon=1 aarch64=1
else
  MM2_FLAGS :=
endif

MM2_DIR := third_party/minimap2
MM2_LIB := $(MM2_DIR)/libminimap2.a

SRCS := src/main.cpp src/fastq.cpp src/overlap.cpp src/graph.cpp src/polish.cpp src/plasmid.cpp src/poa.cpp src/rotate.cpp
OBJS := $(SRCS:.cpp=.o)

TARGET := kopeka

.PHONY: all clean install test

all: $(TARGET)

$(MM2_LIB):
	$(MAKE) -C $(MM2_DIR) $(MM2_FLAGS) libminimap2.a

src/%.o: src/%.cpp src/types.hpp src/fastq.hpp src/overlap.hpp src/graph.hpp src/polish.hpp src/plasmid.hpp src/poa.hpp src/rotate.hpp src/ori_db_data.hpp
	$(CXX) $(CXXFLAGS) -c $< -o $@

$(TARGET): $(MM2_LIB) $(OBJS)
	$(CXX) $(CXXFLAGS) $(OBJS) $(MM2_LIB) -o $(TARGET) $(LDFLAGS)

install: $(TARGET)
	install -d $(DESTDIR)$(PREFIX)/bin
	install -m 0755 $(TARGET) $(DESTDIR)$(PREFIX)/bin/$(TARGET)

test: $(TARGET)
	bash tests/run_tests.sh ./$(TARGET)

clean:
	rm -f $(OBJS) $(TARGET)
