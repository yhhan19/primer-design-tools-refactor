CXX      := g++
.DEFAULT_GOAL := all
PRIMER3  ?= ./primer3

CXXFLAGS := -O3 -std=c++17 -I$(PRIMER3)/src -pthread \
            -DPRIMER3_PATH=\"$(PRIMER3)\"

# Detect macOS to handle Apple Clang strictness warnings
UNAME_S := $(shell uname -s)
ifeq ($(UNAME_S),Darwin)
    CXXFLAGS += -Wno-c++11-narrowing
endif

DEPFLAGS  = -MMD -MP

P3_OBJS := \
    $(PRIMER3)/src/libprimer3.o    \
    $(PRIMER3)/src/thal_primer.o   \
    $(PRIMER3)/src/dpal_primer.o   \
    $(PRIMER3)/src/oligotm.o       \
    $(PRIMER3)/src/p3_seq_lib.o    \
    $(PRIMER3)/src/read_boulder.o  \
    $(PRIMER3)/src/print_boulder.o \
    $(PRIMER3)/src/format_output.o \
    $(PRIMER3)/src/masker.o        \
    $(PRIMER3)/src/amplicontm.o

LDLIBS := -lm

BIN_DIR   := bin
BUILD_DIR := build
SRC_DIR   := src

TARGET := $(BIN_DIR)/dpro

# Persistent energies must not survive a change to the scoring implementation
# or the actual linked libthal object. shasum is the macOS fallback.
DIMER_ENGINE_INPUTS := src/thal.cpp src/thal.hpp $(PRIMER3)/src/thal_primer.o
DIMER_ENGINE_ID := $(shell cat $(DIMER_ENGINE_INPUTS) | (sha256sum 2>/dev/null || shasum -a 256) | cut -d ' ' -f1)
$(BUILD_DIR)/thal.o: CXXFLAGS += -DDPRO_DIMER_ENGINE_ID=\"$(DIMER_ENGINE_ID)\"
$(BUILD_DIR)/thal.o: $(DIMER_ENGINE_INPUTS) Makefile

SRCS := $(wildcard $(SRC_DIR)/*.cpp)
OBJS := $(SRCS:$(SRC_DIR)/%.cpp=$(BUILD_DIR)/%.o)
DEPS := $(OBJS:.o=.d)

all: $(TARGET)

$(TARGET): $(OBJS) | $(BIN_DIR)
	$(CXX) $(CXXFLAGS) $^ $(P3_OBJS) -o $@ $(LDLIBS)

$(BUILD_DIR)/%.o: $(SRC_DIR)/%.cpp | $(BUILD_DIR)
	$(CXX) $(CXXFLAGS) $(DEPFLAGS) -c $< -o $@

-include $(DEPS)

$(BIN_DIR):
	mkdir -p $(BIN_DIR)

$(BUILD_DIR):
	mkdir -p $(BUILD_DIR)

clean:
	rm -rf $(BIN_DIR) $(BUILD_DIR)


# Standalone diagnostics. Built on demand with `make tools`, run separately, and
# never part of `all` or of the dpro pipeline. Links every object except main.o.
TOOLS_DIR := tools
TOOL_OBJS := $(filter-out $(BUILD_DIR)/main.o,$(OBJS))
TOOL_BINS := $(BIN_DIR)/dump-candidate-stats $(BIN_DIR)/eval-binding

tools: $(TOOL_BINS)

$(BIN_DIR)/dump-candidate-stats: $(TOOLS_DIR)/dump_candidate_stats.cpp $(TOOL_OBJS) | $(BIN_DIR)
	$(CXX) $(CXXFLAGS) -I$(SRC_DIR) $< $(TOOL_OBJS) $(P3_OBJS) -o $@ $(LDLIBS)

$(BIN_DIR)/eval-binding: $(TOOLS_DIR)/eval_binding.cpp $(TOOL_OBJS) | $(BIN_DIR)
	$(CXX) $(CXXFLAGS) -I$(SRC_DIR) $< $(TOOL_OBJS) $(P3_OBJS) -o $@ $(LDLIBS)

.PHONY: all clean tools
