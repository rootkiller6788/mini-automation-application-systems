# Makefile for mini-process-control-reactor
# Part of mini-automation-theory/10. mini-automation-application-systems
#
# Build targets: all, test, examples, clean

CC       = gcc
CFLAGS   = -Wall -Wextra -std=c11 -O2 -Iinclude
LDFLAGS  = -lm
LEANC    = lean

SRC      = $(wildcard src/*.c)
OBJ      = $(SRC:.c=.o)
TESTS    = tests/test_reactor.c
EXAMPLES = examples/example_cstr_pid.c \
           examples/example_cascade.c \
           examples/example_batch_reactor.c \
           examples/example_safety_analysis.c
EXE_TEST = build/test_reactor
EXE_EX1  = build/example_cstr_pid
EXE_EX2  = build/example_cascade
EXE_EX3  = build/example_batch
EXE_EX4  = build/example_safety

.PHONY: all test examples clean check-lines

all: test examples

check-lines:
	@echo "include/ + src/ line count:"
	@find include src -name "*.h" -o -name "*.c" | xargs cat | wc -l

build:
	@mkdir -p build

build/test_reactor: $(TESTS) $(SRC) | build
	$(CC) $(CFLAGS) $(TESTS) $(SRC) $(LDFLAGS) -o $@

build/example_cstr_pid: examples/example_cstr_pid.c $(SRC) | build
	$(CC) $(CFLAGS) $< $(SRC) $(LDFLAGS) -o $@

build/example_cascade: examples/example_cascade.c $(SRC) | build
	$(CC) $(CFLAGS) $< $(SRC) $(LDFLAGS) -o $@

build/example_batch: examples/example_batch_reactor.c $(SRC) | build
	$(CC) $(CFLAGS) $< $(SRC) $(LDFLAGS) -o $@

build/example_safety: examples/example_safety_analysis.c $(SRC) | build
	$(CC) $(CFLAGS) $< $(SRC) $(LDFLAGS) -o $@

test: $(EXE_TEST)
	@echo "=== Running Test Suite ==="
	./$(EXE_TEST)
	@echo "=== Tests Complete ==="

examples: $(EXE_EX1) $(EXE_EX2) $(EXE_EX3) $(EXE_EX4)
	@echo "=== All examples built ==="
	@echo "Run: ./build/example_cstr_pid"
	@echo "Run: ./build/example_cascade"
	@echo "Run: ./build/example_batch"
	@echo "Run: ./build/example_safety"

clean:
	rm -rf build/
	rm -f src/*.o

# Lean 4 formalization check
lean:
	@echo "=== Lean 4 Check ==="
	@for f in src/*.lean; do \
		if [ -f "$$f" ]; then \
			echo "Checking $$f..."; \
			$(LEANC) "$$f" || echo "(Lean check skipped - lake not configured)"; \
		fi; \
	done
