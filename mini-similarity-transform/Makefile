# Makefile for mini-similarity-transform
# Similarity Transformations in State-Space Theory
# L1-L9: Complete engineering implementation

CC = gcc
CFLAGS = -Wall -Wextra -std=c11 -O2 -Iinclude
LDFLAGS = -lm

SRC = src/similarity_transform.c       src/canonical_forms.c       src/modal_decomposition.c       src/balancing_transform.c       src/invariance_verification.c

OBJ = $(SRC:.c=.o)

TEST_SRC = tests/test_similarity.c
EX1_SRC = examples/example_diagonalization.c
EX2_SRC = examples/example_canonical.c
EX3_SRC = examples/example_balancing.c

.PHONY: all clean test examples

all: $(OBJ)
	@echo "mini-similarity-transform: all objects built successfully"

%.o: %.c
	$(CC) $(CFLAGS) -c $< -o $@

test: $(OBJ) $(TEST_SRC)
	$(CC) $(CFLAGS) $(TEST_SRC) $(OBJ) -o tests/test_runner $(LDFLAGS)
	./tests/test_runner || ./tests/test_runner.exe

examples: $(OBJ)
	$(CC) $(CFLAGS) $(EX1_SRC) $(OBJ) -o examples/ex_diagonalization $(LDFLAGS)
	$(CC) $(CFLAGS) $(EX2_SRC) $(OBJ) -o examples/ex_canonical $(LDFLAGS)
	$(CC) $(CFLAGS) $(EX3_SRC) $(OBJ) -o examples/ex_balancing $(LDFLAGS)
	@echo "Examples built: ex_diagonalization, ex_canonical, ex_balancing"

clean:
	rm -f src/*.o tests/test_runner tests/test_runner.exe examples/ex_diagonalization examples/ex_diagonalization.exe examples/ex_canonical examples/ex_canonical.exe examples/ex_balancing examples/ex_balancing.exe
