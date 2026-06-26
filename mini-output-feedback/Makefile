CC = gcc
CFLAGS = -Wall -Wextra -std=c99 -Iinclude -O2 -g
LDFLAGS = -lm

SRC = src/output_feedback.c \
      src/static_output_feedback.c \
      src/observer_controller.c \
      src/lqg_controller.c \
      src/output_feedback_analysis.c \
      src/robust_output_feedback.c \
      src/separation_principle.c

OBJ = $(SRC:.c=.o)
LIB = liboutputfeedback.a

TEST_SRC = tests/test_all.c
TEST_BIN = tests/test_all

EX1_SRC = examples/ex1_inverted_pendulum.c
EX1_BIN = examples/ex1_inverted_pendulum
EX2_SRC = examples/ex2_dc_motor_lqg.c
EX2_BIN = examples/ex2_dc_motor_lqg
EX3_SRC = examples/ex3_separation_principle.c
EX3_BIN = examples/ex3_separation_principle
EX4_SRC = examples/ex4_robust_aerospace.c
EX4_BIN = examples/ex4_robust_aerospace

.PHONY: all clean test examples

all: $(LIB) test examples

$(LIB): $(OBJ)
	ar rcs $@ $^

src/%.o: src/%.c include/*.h
	$(CC) $(CFLAGS) -c $< -o $@

$(TEST_BIN): $(TEST_SRC) $(LIB)
	$(CC) $(CFLAGS) $< -L. -loutputfeedback $(LDFLAGS) -o $@

$(EX1_BIN): $(EX1_SRC) $(LIB)
	$(CC) $(CFLAGS) $< -L. -loutputfeedback $(LDFLAGS) -o $@

$(EX2_BIN): $(EX2_SRC) $(LIB)
	$(CC) $(CFLAGS) $< -L. -loutputfeedback $(LDFLAGS) -o $@

$(EX3_BIN): $(EX3_SRC) $(LIB)
	$(CC) $(CFLAGS) $< -L. -loutputfeedback $(LDFLAGS) -o $@

$(EX4_BIN): $(EX4_SRC) $(LIB)
	$(CC) $(CFLAGS) $< -L. -loutputfeedback $(LDFLAGS) -o $@

test: $(TEST_BIN)
	./tests/test_all

examples: $(EX1_BIN) $(EX2_BIN) $(EX3_BIN) $(EX4_BIN)
	@echo "Examples built."
	@echo "Run: ./examples/ex1_inverted_pendulum"
	@echo "Run: ./examples/ex2_dc_motor_lqg"
	@echo "Run: ./examples/ex3_separation_principle"
	@echo "Run: ./examples/ex4_robust_aerospace"

run-examples: examples
	./examples/ex1_inverted_pendulum
	./examples/ex2_dc_motor_lqg
	./examples/ex3_separation_principle
	./examples/ex4_robust_aerospace

clean:
	rm -f src/*.o $(LIB) $(TEST_BIN) $(EX1_BIN) $(EX2_BIN) $(EX3_BIN) $(EX4_BIN)
