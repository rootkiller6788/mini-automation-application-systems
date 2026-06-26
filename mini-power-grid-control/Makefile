# Makefile for mini-power-grid-control
# Power Grid Control -- Automation Application Systems
# L1-L9: Complete engineering implementation
# 10th layer: Application of all control theory to power systems

CC = gcc
CFLAGS = -Wall -Wextra -std=c11 -O2 -Iinclude
LDFLAGS = -lm

SRC = src/power_system_model.c \
      src/agc_controller.c \
      src/state_estimation.c \
      src/economic_dispatch.c \
      src/stability_analysis.c \
      src/smart_grid.c

OBJ = $(SRC:.c=.o)

TEST_SRC = tests/test_power_system_model.c \
           tests/test_agc_controller.c \
           tests/test_state_estimation.c \
           tests/test_economic_dispatch.c \
           tests/test_stability_analysis.c \
           tests/test_smart_grid.c

EX_SRC = examples/ex_ieee9bus_powerflow.c \
         examples/ex_agc_twoarea.c \
         examples/ex_economic_dispatch.c \
         examples/ex_state_estimation.c \
         examples/ex_transient_stability.c

.PHONY: all clean test examples

all: $(OBJ)
	@echo "mini-power-grid-control: all objects built ($(words $(OBJ)) objects)"

%.o: %.c
	$(CC) $(CFLAGS) -c $< -o $@

test: $(OBJ) $(TEST_SRC)
	$(CC) $(CFLAGS) tests/test_power_system_model.c $(OBJ) -o tests/test_power_system_model $(LDFLAGS)
	./tests/test_power_system_model
	$(CC) $(CFLAGS) tests/test_agc_controller.c $(OBJ) -o tests/test_agc_controller $(LDFLAGS)
	./tests/test_agc_controller
	$(CC) $(CFLAGS) tests/test_state_estimation.c $(OBJ) -o tests/test_state_estimation $(LDFLAGS)
	./tests/test_state_estimation
	$(CC) $(CFLAGS) tests/test_economic_dispatch.c $(OBJ) -o tests/test_economic_dispatch $(LDFLAGS)
	./tests/test_economic_dispatch
	$(CC) $(CFLAGS) tests/test_stability_analysis.c $(OBJ) -o tests/test_stability_analysis $(LDFLAGS)
	./tests/test_stability_analysis
	$(CC) $(CFLAGS) tests/test_smart_grid.c $(OBJ) -o tests/test_smart_grid $(LDFLAGS)
	./tests/test_smart_grid
	@echo "All 6 test suites PASSED"

examples: $(OBJ)
	$(CC) $(CFLAGS) examples/ex_ieee9bus_powerflow.c $(OBJ) -o examples/ex_ieee9bus_powerflow $(LDFLAGS)
	$(CC) $(CFLAGS) examples/ex_agc_twoarea.c $(OBJ) -o examples/ex_agc_twoarea $(LDFLAGS)
	$(CC) $(CFLAGS) examples/ex_economic_dispatch.c $(OBJ) -o examples/ex_economic_dispatch $(LDFLAGS)
	$(CC) $(CFLAGS) examples/ex_state_estimation.c $(OBJ) -o examples/ex_state_estimation $(LDFLAGS)
	$(CC) $(CFLAGS) examples/ex_transient_stability.c $(OBJ) -o examples/ex_transient_stability $(LDFLAGS)
	@echo "All 5 examples built"

clean:
	rm -f src/*.o tests/test_power_system_model tests/test_agc_controller tests/test_state_estimation tests/test_economic_dispatch tests/test_stability_analysis tests/test_smart_grid examples/ex_ieee9bus_powerflow examples/ex_agc_twoarea examples/ex_economic_dispatch examples/ex_state_estimation examples/ex_transient_stability
