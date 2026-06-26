# mini-state-feedback Makefile
# State Feedback Control — Pole Placement, LQR, Deadbeat, Integral Action, Gain Scheduling
#
# Usage:
#   make          — build library and tests
#   make test     — build and run all tests
#   make examples — build all examples
#   make clean    — remove build artifacts
#   make all      — build library, tests, examples

CC       = gcc
CFLAGS   = -std=c99 -Wall -Wextra -O2 -g -I./include
LDFLAGS  = -lm
AR       = ar
ARFLAGS  = rcs

LIBNAME  = libstatefeedback.a
SRCDIR   = src
INCDIR   = include
TSTDIR   = tests
EXMDIR   = examples
BUILDDIR = build

# Source files
SRCS = $(wildcard $(SRCDIR)/*.c)
OBJS = $(SRCS:$(SRCDIR)/%.c=$(BUILDDIR)/%.o)

# Test files
TESTS_SRC = $(wildcard $(TSTDIR)/*.c)
TESTS_BIN = $(TESTS_SRC:$(TSTDIR)/%.c=$(BUILDDIR)/test_%)

# Example files
EXAMPLES_SRC = $(wildcard $(EXMDIR)/*.c)
EXAMPLES_BIN = $(EXAMPLES_SRC:$(EXMDIR)/%.c=$(BUILDDIR)/example_%)

# Default target
.PHONY: all
all: $(BUILDDIR)/$(LIBNAME) tests examples

# Create build directory
$(BUILDDIR):
	@mkdir -p $(BUILDDIR)

# Static library
$(BUILDDIR)/$(LIBNAME): $(BUILDDIR) $(OBJS)
	$(AR) $(ARFLAGS) $@ $(OBJS)
	@echo "  AR    $@"

# Compile C sources
$(BUILDDIR)/%.o: $(SRCDIR)/%.c | $(BUILDDIR)
	$(CC) $(CFLAGS) -c $< -o $@
	@echo "  CC    $<"

# Build and run tests
.PHONY: test tests
test: tests
tests: $(BUILDDIR)/$(LIBNAME) $(TESTS_BIN)
	@echo "=== Running Tests ==="
	@failed=0; \
	for t in $(TESTS_BIN); do \
		echo "--- $$t ---"; \
		$$t || failed=1; \
	done; \
	if [ $$failed -eq 0 ]; then \
		echo "=== ALL TESTS PASSED ==="; \
	else \
		echo "=== SOME TESTS FAILED ==="; \
		exit 1; \
	fi

# Link test binaries
$(BUILDDIR)/test_%: $(TSTDIR)/%.c $(BUILDDIR)/$(LIBNAME) | $(BUILDDIR)
	$(CC) $(CFLAGS) $< -L$(BUILDDIR) -lstatefeedback $(LDFLAGS) -o $@

# Build examples
.PHONY: examples
examples: $(BUILDDIR)/$(LIBNAME) $(EXAMPLES_BIN)

$(BUILDDIR)/example_%: $(EXMDIR)/%.c $(BUILDDIR)/$(LIBNAME) | $(BUILDDIR)
	$(CC) $(CFLAGS) $< -L$(BUILDDIR) -lstatefeedback $(LDFLAGS) -o $@

# Clean
.PHONY: clean
clean:
	rm -rf $(BUILDDIR)
	@echo "Cleaned build artifacts."

# Show line counts
.PHONY: lines
lines:
	@echo "include/ lines:"
	@find include/ -name "*.h" -exec cat {} + | wc -l
	@echo "src/ lines:"
	@find src/ -name "*.c" -exec cat {} + | wc -l
	@echo "include/ + src/ total:"
	@find include/ src/ -name "*.h" -o -name "*.c" | xargs cat | wc -l

.PHONY: help
help:
	@echo "Targets: all, test, examples, clean, lines, help"
