# Makefile for mini-minimal-realization
# Minimal State-Space Realization Theory
#
# Builds library, tests, and examples.
# make test  — build and run all tests

CC       = gcc
CFLAGS   = -std=c99 -Wall -Wextra -O2 -g -Iinclude
LDFLAGS  = -lm

SRC_DIR  = src
INC_DIR  = include
TST_DIR  = tests
EXA_DIR  = examples

SRCS     = $(wildcard $(SRC_DIR)/*.c)
OBJS     = $(SRCS:.c=.o)
LIB      = libminreal.a

TESTS    = $(wildcard $(TST_DIR)/*.c)
TESTBINS = $(TESTS:.c=.exe)

EXAMPLES = $(wildcard $(EXA_DIR)/*.c)
EXABINS  = $(EXAMPLES:.c=.exe)

.PHONY: all clean test examples

all: $(LIB)

# Static library
$(LIB): $(OBJS)
	ar rcs $@ $^

# Compile source files
$(SRC_DIR)/%.o: $(SRC_DIR)/%.c $(INC_DIR)/*.h
	$(CC) $(CFLAGS) -c $< -o $@

# Tests
test: $(TESTBINS)
	@echo "=== Running Tests ==="
	@passed=0; failed=0; \
	for t in $(TESTBINS); do \
		echo "--- $$t ---"; \
		if ./$$t; then passed=$$((passed+1)); \
		else failed=$$((failed+1)); fi; \
	done; \
	echo "=== $$((passed+failed)) tests: $$passed passed, $$failed failed ==="; \
	[ $$failed -eq 0 ] || exit 1

$(TST_DIR)/%.exe: $(TST_DIR)/%.c $(LIB)
	$(CC) $(CFLAGS) $< -L. -lminreal $(LDFLAGS) -o $@

# Examples
examples: $(EXABINS)
	@echo "=== Running Examples ==="
	@for e in $(EXABINS); do \
		echo "--- $$e ---"; \
		./$$e; \
	done

$(EXA_DIR)/%.exe: $(EXA_DIR)/%.c $(LIB)
	$(CC) $(CFLAGS) $< -L. -lminreal $(LDFLAGS) -o $@

# Clean
clean:
	rm -f $(SRC_DIR)/*.o $(LIB) $(TESTBINS) $(EXABINS)
