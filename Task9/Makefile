CC = gcc
CFLAGS = -std=c11 -O2 -Wall -Wextra -Wpedantic
LDLIBS = -lm
COMMON = newton.c linal.c system5.c

.PHONY: all test clean
all: program.exe tests.exe
program.exe: main.c $(COMMON) newton.h linal.h system5.h
	$(CC) $(CFLAGS) main.c $(COMMON) $(LDLIBS) -o $@
tests.exe: tests.c $(COMMON) newton.h linal.h system5.h
	$(CC) $(CFLAGS) tests.c $(COMMON) $(LDLIBS) -o $@
test: all
	./tests.exe
	bash test_cli.sh
clean:
	rm -f program.exe tests.exe
