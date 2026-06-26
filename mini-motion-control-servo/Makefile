# Makefile — mini-motion-control-servo
# Knowledge-driven servo motion control module

CC       = gcc
CFLAGS   = -Wall -Wextra -O2 -std=c11 -Iinclude
LDFLAGS  = -lm
AR       = ar rcs

SRC_DIR  = src
INC_DIR  = include
TST_DIR  = tests
EXA_DIR  = examples

# Source files
SRCS = $(SRC_DIR)/servo_model.c \
       $(SRC_DIR)/servo_control.c \
       $(SRC_DIR)/servo_trajectory.c \
       $(SRC_DIR)/servo_observer.c \
       $(SRC_DIR)/servo_advanced.c

OBJS = $(SRCS:.c=.o)

# Library
LIB = libservo.a

# Test
TEST_SRC = $(TST_DIR)/test_servo.c
TEST_BIN = test_servo

# Examples
EXAMPLES = example_dc_motor example_trajectory example_cascade

.PHONY: all lib test examples clean

all: lib test

lib: $(LIB)

$(LIB): $(OBJS)
	$(AR) $@ $^

$(SRC_DIR)/%.o: $(SRC_DIR)/%.c $(INC_DIR)/servo_types.h
	$(CC) $(CFLAGS) -c $< -o $@

# Test target
test: $(TEST_BIN)
	./$(TEST_BIN)

$(TEST_BIN): $(TEST_SRC) $(LIB)
	$(CC) $(CFLAGS) $< -L. -lservo $(LDFLAGS) -o $@

# Example targets
examples: $(EXAMPLES)

example_dc_motor: $(EXA_DIR)/example_dc_motor.c $(LIB)
	$(CC) $(CFLAGS) $< -L. -lservo $(LDFLAGS) -o $@

example_trajectory: $(EXA_DIR)/example_trajectory.c $(LIB)
	$(CC) $(CFLAGS) $< -L. -lservo $(LDFLAGS) -o $@

example_cascade: $(EXA_DIR)/example_cascade.c $(LIB)
	$(CC) $(CFLAGS) $< -L. -lservo $(LDFLAGS) -o $@

clean:
	rm -f $(SRC_DIR)/*.o $(LIB) $(TEST_BIN) $(EXAMPLES)
