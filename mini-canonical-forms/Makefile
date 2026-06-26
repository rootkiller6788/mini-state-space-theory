CC = gcc
CFLAGS = -Wall -Wextra -std=c11 -O2 -g -Iinclude
LDFLAGS = -lm

SRCS = src/matrix_ops.c src/canonical_forms.c src/realization.c src/canonical_utils.c
OBJS = $(SRCS:.c=.o)
LIB = libcanonical.a

.PHONY: all clean test

all: $(LIB)

$(LIB): $(OBJS)
	ar rcs $(LIB) $(OBJS)

%.o: %.c
	$(CC) $(CFLAGS) -c $< -o $@

test: $(LIB)
	$(CC) $(CFLAGS) tests/test_suite.c -L. -lcanonical $(LDFLAGS) -o test_runner
	./test_runner

clean:
	rm -f $(OBJS) $(LIB) test_runner
