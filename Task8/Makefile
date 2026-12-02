CC = gcc
CFLAGS = -std=c11 -O2 -Wall -Wextra -Wpedantic
LDLIBS = -lm

.PHONY: all check clean
all: program.exe tests.exe

program.exe: main.c roots.c roots.h
	$(CC) $(CFLAGS) main.c roots.c $(LDLIBS) -o $@

tests.exe: tests.c roots.c roots.h
	$(CC) $(CFLAGS) tests.c roots.c $(LDLIBS) -o $@

check: all
	./tests.exe
	bash test_cli.sh

clean:
	rm -f program.exe tests.exe
