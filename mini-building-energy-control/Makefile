# Makefile for mini-building-energy-control
# Building Energy Management and Control Systems
# L1-L9: Complete engineering implementation

CC = gcc
CFLAGS = -Wall -Wextra -std=c11 -O2 -Iinclude
LDFLAGS = -lm

SRC = src/building_model.c       src/hvac_control.c \
      src/energy_optimization.c  src/building_mpc.c \
      src/smartgrid_integration.c src/renewable_integration.c

OBJ = $(SRC:.c=.o)

TEST_SRC = tests/test_building.c
EX_SRC = examples/ex_zone_simulation.c \
         examples/ex_pid_hvac_control.c \
         examples/ex_energy_optimization.c

.PHONY: all clean test examples

all: $(OBJ)
	@echo "mini-building-energy-control: all objects built"

%.o: %.c
	$(CC) $(CFLAGS) -c $< -o $@

test: $(OBJ) $(TEST_SRC)
	$(CC) $(CFLAGS) $(TEST_SRC) $(OBJ) -o tests/test_runner $(LDFLAGS)
	./tests/test_runner

examples: $(OBJ)
	$(CC) $(CFLAGS) examples/ex_zone_simulation.c $(OBJ) -o examples/ex_zone_simulation $(LDFLAGS)
	$(CC) $(CFLAGS) examples/ex_pid_hvac_control.c $(OBJ) -o examples/ex_pid_hvac_control $(LDFLAGS)
	$(CC) $(CFLAGS) examples/ex_energy_optimization.c $(OBJ) -o examples/ex_energy_optimization $(LDFLAGS)

clean:
	rm -f src/*.o tests/test_runner examples/ex_zone_simulation examples/ex_pid_hvac_control examples/ex_energy_optimization
