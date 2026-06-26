# Makefile for mini-autonomous-vehicle
# Autonomous Vehicle Control Systems
# L1-L9: Complete engineering implementation

CC = gcc
CFLAGS = -Wall -std=c11 -O2 -Iinclude -Wno-unused-parameter -Wno-misleading-indentation
LDFLAGS = -lm

SRC = src/vehicle_model.c       src/path_planning.c       src/path_tracking.c       src/state_estimation.c       src/trajectory_optimization.c       src/collision_avoidance.c

OBJ = $(SRC:.c=.o)

TEST_SRC = tests/test_av.c
EX_SRC = examples/ex_lane_keeping.c          examples/ex_parking.c          examples/ex_emergency_brake.c

.PHONY: all clean test examples

all: $(OBJ)
	@echo "mini-autonomous-vehicle: all objects built"

%.o: %.c
	$(CC) $(CFLAGS) -c $< -o $@

test: $(OBJ) $(TEST_SRC)
	$(CC) $(CFLAGS) $(TEST_SRC) $(OBJ) -o tests/test_runner $(LDFLAGS)
	./tests/test_runner

examples: $(OBJ)
	$(CC) $(CFLAGS) examples/ex_lane_keeping.c $(OBJ) -o examples/ex_lane_keeping $(LDFLAGS)
	$(CC) $(CFLAGS) examples/ex_parking.c $(OBJ) -o examples/ex_parking $(LDFLAGS)
	$(CC) $(CFLAGS) examples/ex_emergency_brake.c $(OBJ) -o examples/ex_emergency_brake $(LDFLAGS)

clean:
	rm -f src/*.o tests/test_runner examples/ex_lane_keeping examples/ex_parking examples/ex_emergency_brake
