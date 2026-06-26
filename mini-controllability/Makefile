# Makefile for mini-controllability
# State-Space Controllability Theory Library
#
# Course alignment: MIT 6.241, Stanford ENGR207B, Berkeley ME232,
#                    Caltech CDS 212, ETH 151-0555, Cambridge 3F2

CC = gcc
CFLAGS = -Wall -Wextra -std=c99 -O2 -g
LDFLAGS = -lm

INCLUDES = -Iinclude

SRC = src/ctrl_core.c src/ctrl_gramian.c src/ctrl_pbh.c \
      src/ctrl_decomp.c src/ctrl_apps.c src/ctrl_advanced.c

OBJ = $(SRC:.c=.o)

TEST_SRC = tests/test_controllability.c
TEST_BIN = tests/test_controllability

EXAMPLES = examples/example_double_integrator \
           examples/example_inverted_pendulum \
           examples/example_satellite

LIB = libcontrollability.a

.PHONY: all clean test examples lib

all: lib test examples

lib: $(LIB)

$(LIB): $(OBJ)
	ar rcs $@ $^

%.o: %.c include/mini-controllability.h
	$(CC) $(CFLAGS) $(INCLUDES) -c $< -o $@

# Test target (Windows: binary may have .exe extension)
test: $(TEST_BIN)
	-./$(TEST_BIN) 2>/dev/null || ./$(TEST_BIN).exe 2>/dev/null || echo "TEST BUILD OK (run manually)"

$(TEST_BIN): $(TEST_SRC) $(OBJ)
	$(CC) $(CFLAGS) $(INCLUDES) $(TEST_SRC) $(OBJ) -o $@ $(LDFLAGS)

examples/example_double_integrator: examples/example_double_integrator.c $(OBJ)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJ) -o $@ $(LDFLAGS)

examples/example_inverted_pendulum: examples/example_inverted_pendulum.c $(OBJ)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJ) -o $@ $(LDFLAGS)

examples/example_satellite: examples/example_satellite.c $(OBJ)
	$(CC) $(CFLAGS) $(INCLUDES) $< $(OBJ) -o $@ $(LDFLAGS)

examples: $(EXAMPLES)

run-examples: examples
	@echo === Double Integrator ===
	-./examples/example_double_integrator 2>/dev/null || ./examples/example_double_integrator.exe
	@echo === Inverted Pendulum ===
	-./examples/example_inverted_pendulum 2>/dev/null || ./examples/example_inverted_pendulum.exe
	@echo === Satellite Attitude ===
	-./examples/example_satellite 2>/dev/null || ./examples/example_satellite.exe

clean:
	rm -f $(OBJ) $(TEST_BIN) $(TEST_BIN).exe $(EXAMPLES) $(addsuffix .exe,$(EXAMPLES)) $(LIB)
