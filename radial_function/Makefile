CC ?= cc
CFLAGS ?= -std=c99 -O2 -Wall -Wextra
LDLIBS = -lm

.PHONY: all test test-sanitize clean
all: build/radial

build:
	mkdir -p build

build/radial: main.c Axion_Radial.c Axion_Radial.h | build
	$(CC) $(CFLAGS) -I. main.c Axion_Radial.c $(LDLIBS) -o $@

build/test-radial: tests/test_radial.c Axion_Radial.c Axion_Radial.h | build
	$(CC) $(CFLAGS) -I. tests/test_radial.c Axion_Radial.c $(LDLIBS) -o $@

build/test-radial-sanitize: tests/test_radial.c Axion_Radial.c Axion_Radial.h | build
	$(CC) $(CFLAGS) -g -fsanitize=undefined,bounds -fno-sanitize-recover=all -I. tests/test_radial.c Axion_Radial.c $(LDLIBS) -o $@

test: build/test-radial
	./build/test-radial

test-sanitize: build/test-radial-sanitize
	./build/test-radial-sanitize

clean:
	rm -rf build
