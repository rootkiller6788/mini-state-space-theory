# Makefile for mini-observability
# Observability Theory for State-Space Control Systems
# L1-L9: Complete engineering implementation

CC = gcc
CFLAGS = -Wall -Wextra -std=c11 -O2 -Iinclude
LDFLAGS = -lm

SRC = src/observability_core.c \
      src/observability_matrix.c \
      src/observability_gramian.c \
      src/observability_pbh.c \
      src/observability_decomposition.c \
      src/observability_nonlinear.c

DEMO_SRC = src/observability_demo.c

OBJ = $(SRC:.c=.o)
DEMO_OBJ = $(DEMO_SRC:.c=.o)

TEST_SRC = tests/test_observability.c
EX_SRC = examples/example_satellite_attitude.c \
         examples/example_vehicle_state.c \
         examples/example_power_system.c

.PHONY: all clean test examples demo

all: $(OBJ)
	@echo "mini-observability: all objects built ($(words $(OBJ)) source files)"

%.o: %.c
	$(CC) $(CFLAGS) -c $< -o $@

demo: $(OBJ) $(DEMO_OBJ)
	$(CC) $(CFLAGS) $(DEMO_SRC) $(OBJ) -o demo_runner $(LDFLAGS)
	./demo_runner

test: $(OBJ) $(TEST_SRC)
	$(CC) $(CFLAGS) $(TEST_SRC) $(OBJ) -o tests/test_runner $(LDFLAGS)
	./tests/test_runner

examples: $(OBJ)
	$(CC) $(CFLAGS) examples/example_satellite_attitude.c $(OBJ) -o examples/example_satellite_attitude $(LDFLAGS)
	$(CC) $(CFLAGS) examples/example_vehicle_state.c $(OBJ) -o examples/example_vehicle_state $(LDFLAGS)
	$(CC) $(CFLAGS) examples/example_power_system.c $(OBJ) -o examples/example_power_system $(LDFLAGS)
	@echo "mini-observability: all 3 examples built"

run-examples: examples
	@echo "=== Running Satellite Attitude Example ==="
	./examples/example_satellite_attitude
	@echo ""
	@echo "=== Running Vehicle State Example ==="
	./examples/example_vehicle_state
	@echo ""
	@echo "=== Running Power System Example ==="
	./examples/example_power_system

clean:
	rm -f src/*.o tests/test_runner demo_runner
	rm -f examples/example_satellite_attitude examples/example_vehicle_state examples/example_power_system
