CC = gcc
CFLAGS = -Wall -Wextra -std=c11 -O2 -g -Iinclude -D_GNU_SOURCE
LDFLAGS = -lm

SRCS = src/gnc_types.c src/gnc_frames.c src/gnc_attitude.c src/gnc_orbital.c \
       src/gnc_guidance.c src/gnc_navigation.c src/gnc_control.c
OBJS = $(SRCS:.c=.o)
LIB = libgnc.a

EXAMPLES = examples/ex_launch_vehicle examples/ex_satellite_attitude \
           examples/ex_orbital_rendezvous examples/ex_reentry_guidance

.PHONY: all clean test examples

all: $(LIB)

$(LIB): $(OBJS)
	ar rcs $(LIB) $(OBJS)

%.o: %.c
	$(CC) $(CFLAGS) -c $< -o $@

test: $(LIB)
	$(CC) $(CFLAGS) tests/test_suite.c -L. -lgnc $(LDFLAGS) -o test_runner
	./test_runner

examples: $(LIB) $(EXAMPLES)

examples/ex_launch_vehicle: examples/ex_launch_vehicle.c $(LIB)
	$(CC) $(CFLAGS) $< -L. -lgnc $(LDFLAGS) -o $@

examples/ex_satellite_attitude: examples/ex_satellite_attitude.c $(LIB)
	$(CC) $(CFLAGS) $< -L. -lgnc $(LDFLAGS) -o $@

examples/ex_orbital_rendezvous: examples/ex_orbital_rendezvous.c $(LIB)
	$(CC) $(CFLAGS) $< -L. -lgnc $(LDFLAGS) -o $@

examples/ex_reentry_guidance: examples/ex_reentry_guidance.c $(LIB)
	$(CC) $(CFLAGS) $< -L. -lgnc $(LDFLAGS) -o $@

clean:
	rm -f $(OBJS) $(LIB) test_runner $(EXAMPLES)
