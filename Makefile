# Root wrapper Makefile for CMake transition

BUILD_DIR ?= build
NPROCS ?= $(or $(CMAKE_BUILD_PARALLEL_LEVEL),$(shell nproc 2>/dev/null || nprocs 2>/dev/null || sysctl -n hw.ncpu 2>/dev/null || echo 4))
HAS_NINJA := $(shell command -v ninja >/dev/null 2>&1 && echo 1 || echo 0)

ifndef CMAKE_GENERATOR
  ifeq ($(HAS_NINJA),1)
    CMAKE_GEN_ARGS := -G Ninja
  else
    CMAKE_GEN_ARGS :=
  endif
else
  CMAKE_GEN_ARGS := -G "$(CMAKE_GENERATOR)"
endif

define ENSURE_CONFIGURED
	@if [ ! -f "$(BUILD_DIR)/build.ninja" ] && [ ! -f "$(BUILD_DIR)/Makefile" ]; then \
		cmake -B "$(BUILD_DIR)" -S . $(CMAKE_GEN_ARGS) $(CMAKE_ARGS); \
	fi
endef

.PHONY: all build configure clean enzo inits enzohop ring anyl P-GroupFinder

all: build

configure:
	@cmake -B "$(BUILD_DIR)" -S . $(CMAKE_GEN_ARGS) $(CMAKE_ARGS)

build:
	$(ENSURE_CONFIGURED)
	@cmake --build "$(BUILD_DIR)" --parallel $(NPROCS)

clean:
	@rm -rf "$(BUILD_DIR)"

enzo:
	$(ENSURE_CONFIGURED)
	@cmake --build "$(BUILD_DIR)" --target enzo --parallel $(NPROCS)

inits:
	$(ENSURE_CONFIGURED)
	@cmake --build "$(BUILD_DIR)" --target inits --parallel $(NPROCS)

enzohop:
	$(ENSURE_CONFIGURED)
	@cmake --build "$(BUILD_DIR)" --target enzohop --parallel $(NPROCS)

ring:
	$(ENSURE_CONFIGURED)
	@cmake --build "$(BUILD_DIR)" --target ring --parallel $(NPROCS)

anyl:
	$(ENSURE_CONFIGURED)
	@cmake --build "$(BUILD_DIR)" --target anyl --parallel $(NPROCS)

P-GroupFinder:
	$(ENSURE_CONFIGURED)
	@cmake --build "$(BUILD_DIR)" --target P-GroupFinder --parallel $(NPROCS)
