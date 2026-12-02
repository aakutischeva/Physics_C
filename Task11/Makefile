CC = gcc
CFLAGS = -std=c11 -O2 -Wall -Wextra -Wpedantic
LDLIBS = -lm

.PHONY: all test clean

all: program.exe tests.exe

program.exe: main.c ode_system.c ode_system.h
	$(CC) $(CFLAGS) main.c ode_system.c $(LDLIBS) -o $@

tests.exe: tests.c ode_system.c ode_system.h
	$(CC) $(CFLAGS) tests.c ode_system.c $(LDLIBS) -o $@

test: all
	./tests.exe
	bash test_cli.sh

clean:
	rm -f program.exe tests.exe output.dat
