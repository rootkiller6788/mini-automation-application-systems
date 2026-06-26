CC = gcc
CFLAGS = -Wall -Wextra -std=c99 -Iinclude -O2 -g
LDFLAGS = -lm

SRC = src/automotive_control.c src/vehicle_dynamics.c src/powertrain_control.c       src/brake_steer_control.c src/suspension_control.c src/cruise_control.c       src/auto_utils.c
OBJ = $(SRC:.c=.o)
LIB = libautomotive.a

TEST_SRC = tests/test_automotive.c
TEST_BIN = tests/test_automotive

EX1_SRC = examples/ex1_cruise_control.c
EX1_BIN = examples/ex1_cruise_control
EX2_SRC = examples/ex2_abs_braking.c
EX2_BIN = examples/ex2_abs_braking
EX3_SRC = examples/ex3_esc_stability.c
EX3_BIN = examples/ex3_esc_stability
EX4_SRC = examples/ex4_suspension_comfort.c
EX4_BIN = examples/ex4_suspension_comfort

.PHONY: all clean test examples

all: $(LIB) test examples

$(LIB): $(OBJ)
	ar rcs $@ $^

src/%.o: src/%.c include/*.h
	$(CC) $(CFLAGS) -c $< -o $@

$(TEST_BIN): $(TEST_SRC) $(LIB)
	$(CC) $(CFLAGS) $< -L. -lautomotive $(LDFLAGS) -o $@

$(EX1_BIN): $(EX1_SRC) $(LIB)
	$(CC) $(CFLAGS) $< -L. -lautomotive $(LDFLAGS) -o $@

$(EX2_BIN): $(EX2_SRC) $(LIB)
	$(CC) $(CFLAGS) $< -L. -lautomotive $(LDFLAGS) -o $@

$(EX3_BIN): $(EX3_SRC) $(LIB)
	$(CC) $(CFLAGS) $< -L. -lautomotive $(LDFLAGS) -o $@

$(EX4_BIN): $(EX4_SRC) $(LIB)
	$(CC) $(CFLAGS) $< -L. -lautomotive $(LDFLAGS) -o $@

test: $(TEST_BIN)
	./tests/test_automotive

examples: $(EX1_BIN) $(EX2_BIN) $(EX3_BIN) $(EX4_BIN)
	@echo Examples built successfully.
	@echo Run: ./examples/ex1_cruise_control
	@echo Run: ./examples/ex2_abs_braking
	@echo Run: ./examples/ex3_esc_stability
	@echo Run: ./examples/ex4_suspension_comfort

run-examples: examples
	./examples/ex1_cruise_control
	./examples/ex2_abs_braking
	./examples/ex3_esc_stability
	./examples/ex4_suspension_comfort

clean:
	rm -f src/*.o $(LIB) $(TEST_BIN) $(EX1_BIN) $(EX2_BIN) $(EX3_BIN) $(EX4_BIN)
