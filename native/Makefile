CC      ?= cc
CFLAGS  ?= -O3 -std=c11 -D_POSIX_C_SOURCE=200809L -Wall -Wextra -Wno-unused-parameter -Wno-unused-function
LDFLAGS ?= -lm

UNAME_M := $(shell uname -m)
ifeq ($(UNAME_M),x86_64)
  CFLAGS += -mavx2 -mfma
endif

.PHONY: all clean test

all: veltrix veltrix-mcp

veltrix: veltrix.c
	$(CC) $(CFLAGS) $< $(LDFLAGS) -o $@

veltrix-mcp: veltrix_mcp.c veltrix.c
	$(CC) $(CFLAGS) -I. $< $(LDFLAGS) -o $@

test: all
	./veltrix --help || true
	@echo "Built native/veltrix and native/veltrix-mcp cleanly."

clean:
	rm -f veltrix veltrix-mcp
