CC = gcc
CFLAGS = -Wall -Wextra -std=c11 -O2 -Iinclude
LDFLAGS = -lm

SRC = src/ss_matrix.c src/ss_model.c src/ss_analysis.c
OBJ = $(SRC:.c=.o)
TEST_SRC = tests/test_runner.c

.PHONY: all clean test examples

all: $(OBJ)
	@echo "mini-state-space-models: all objects built"

%.o: %.c
	$(CC) $(CFLAGS) -c $< -o $@

test: $(OBJ) $(TEST_SRC)
	$(CC) $(CFLAGS) $(TEST_SRC) $(OBJ) -o tests/test_runner $(LDFLAGS)
	./tests/test_runner

examples: $(OBJ)
	$(CC) $(CFLAGS) examples/ex_dc_motor.c $(OBJ) -o examples/ex_dc_motor $(LDFLAGS)
	$(CC) $(CFLAGS) examples/ex_inverted_pendulum.c $(OBJ) -o examples/ex_inverted_pendulum $(LDFLAGS)
	$(CC) $(CFLAGS) examples/ex_mass_spring.c $(OBJ) -o examples/ex_mass_spring $(LDFLAGS)

clean:
	rm -f src/*.o tests/test_runner examples/ex_dc_motor examples/ex_inverted_pendulum examples/ex_mass_spring
