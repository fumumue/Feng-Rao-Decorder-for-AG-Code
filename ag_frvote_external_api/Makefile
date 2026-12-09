# Unified Codes build file
# Usage:
#   make                         build with OpenMP
#   make OPENMP=                 build without OpenMP
#   make clean                   remove generated executable
#   make test-csprng             test the header-only ChaCha20 module

CC       ?= cc
CFLAGS   ?= -O2 -std=gnu11 -Wall -Wextra
OPENMP   ?= -fopenmp
LDFLAGS  ?=
LDLIBS   ?= -lm
TARGET   := unified_codes
SOURCE   := unified_codes.c

.PHONY: all clean help test-csprng

all: $(TARGET)

$(TARGET): $(SOURCE)
	$(CC) $(CFLAGS) $(OPENMP) $(LDFLAGS) -o $@ $< $(LDLIBS)

test-csprng:
	$(CC) -O2 -std=c11 -Wall -Wextra -Werror -I. test_chacha20_rng.c test_chacha20_peer.c -o test_chacha20_rng
	./test_chacha20_rng
	rm -f test_chacha20_rng

clean:
	rm -f $(TARGET) test_chacha20_rng

help:
	@echo 'make             : build unified_codes (OpenMP enabled by default)'
	@echo 'make OPENMP=     : build without OpenMP'
	@echo 'make test-csprng : test standalone header-only ChaCha20 module'
	@echo 'make clean       : remove generated executables'
