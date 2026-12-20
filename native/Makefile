CC      ?= cc
CFLAGS  ?= -O3 -fno-unwind-tables -fno-asynchronous-unwind-tables -std=c11 -D_POSIX_C_SOURCE=200809L -D_DARWIN_C_SOURCE -D_DEFAULT_SOURCE -Wall -Wextra -Wno-unused-parameter -Wno-unused-function -pthread
LDFLAGS ?= -lm -pthread

UNAME_S := $(shell uname -s)
UNAME_M := $(shell uname -m)
ifeq ($(UNAME_M),x86_64)
  CFLAGS += -mavx2 -mfma
endif
ifeq ($(UNAME_S),Darwin)
  STRIP_CMD := strip -x
else
  STRIP_CMD := strip -s
endif

.PHONY: all clean test

all: veltrix veltrix-mcp

veltrix: veltrix.c veltrix_pt.h
	$(CC) $(CFLAGS) veltrix.c $(LDFLAGS) -o $@
	@$(STRIP_CMD) $@ 2>/dev/null || true

veltrix-mcp: veltrix_mcp.c veltrix.c veltrix_pt.h
	$(CC) $(CFLAGS) -I. veltrix_mcp.c $(LDFLAGS) -o $@
	@$(STRIP_CMD) $@ 2>/dev/null || true

test: all
	./veltrix --help
	@echo "Built native/veltrix and native/veltrix-mcp cleanly."

clean:
	rm -f veltrix veltrix-mcp
