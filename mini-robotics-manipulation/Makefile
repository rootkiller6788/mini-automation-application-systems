# Makefile for mini-robotics-manipulation
# Robotics Manipulation: kinematics, dynamics, control, trajectory planning

CC       = gcc
CFLAGS   = -Wall -Wextra -std=c11 -pedantic -O2 -g
CPPFLAGS = -I./include
LDFLAGS  = -lm

SRCDIR   = src
INCDIR   = include
TSTDIR   = tests
EXADIR   = examples
BUILDDIR = build

SRC = $(wildcard $(SRCDIR)/*.c)
OBJ = $(patsubst $(SRCDIR)/%.c, $(BUILDDIR)/%.o, $(SRC))
DEP = $(OBJ:.o=.d)

TST_SRC = $(wildcard $(TSTDIR)/*.c)
TST_BIN = $(patsubst $(TSTDIR)/%.c, $(BUILDDIR)/test_%, $(TST_SRC))

EXA_SRC = $(wildcard $(EXADIR)/*.c)
EXA_BIN = $(patsubst $(EXADIR)/%.c, $(BUILDDIR)/example_%, $(EXA_SRC))

LIB = $(BUILDDIR)/librobotics_manipulation.a

.PHONY: all clean test examples lib

all: lib test examples

$(BUILDDIR):
	@mkdir -p $(BUILDDIR)

$(BUILDDIR)/%.o: $(SRCDIR)/%.c | $(BUILDDIR)
	$(CC) $(CPPFLAGS) $(CFLAGS) -MMD -c $< -o $@

$(LIB): $(OBJ)
	ar rcs $@ $^

lib: $(LIB)

$(BUILDDIR)/test_%: $(TSTDIR)/%.c $(LIB)
	$(CC) $(CPPFLAGS) $(CFLAGS) $< -L$(BUILDDIR) -lrobotics_manipulation $(LDFLAGS) -o $@

test: $(TST_BIN)
	@echo "=== Running all tests ==="
	@for test in $(TST_BIN); do echo "--- $$test ---"; ./$$test || exit 1; done
	@echo "=== All tests passed ==="

$(BUILDDIR)/example_%: $(EXADIR)/%.c $(LIB)
	$(CC) $(CPPFLAGS) $(CFLAGS) $< -L$(BUILDDIR) -lrobotics_manipulation $(LDFLAGS) -o $@

examples: $(EXA_BIN)

clean:
	rm -rf $(BUILDDIR)

-include $(DEP)
