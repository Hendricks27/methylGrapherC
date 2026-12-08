# methylGrapherC -- methylGrapher for short reads as one compiled C program.
#
#   make              build ./methylGrapherC
#   make check        build, then compare with Python: the arithmetic of methylGrapherC, how it
#                     reads the node replacement table and config.ini, and when it hands the text
#                     of a report file on to the operating system (needs python3, about a minute);
#                     "make test" is the same
#   make install      copy methylGrapherC to $(PREFIX)/bin (PREFIX: /usr/local unless given)
#   make uninstall    remove it from there
#   make clean        remove what make built
#
# Needs GNU make, a C compiler and zlib (with its header, zlib.h). CC chooses the compiler
# (default: the first of cc, gcc and clang that is installed), CFLAGS the optimisation (default
# -O2), for example
#
#   make CC=clang CFLAGS=-O3
#
# make does not notice that CC or CFLAGS have changed: "make clean" comes first when a build is
# there already.
#
# The check needs a Python 3; PYTHON chooses the interpreter (default python3). It compares with
# that interpreter, and Pythons differ in a few of these things, so a check with the Python that
# runs methylGrapher is the one that says most. The tests that compare whole runs with
# methylGrapher itself are apart, see tests/README.md.
#
# The results equal those of the Python program only with -ffp-contract=off and without
# fast-math: genotype likelihoods are IEEE double arithmetic, one operation at a time, as in
# Python. This file always adds the first and refuses the second.

PROGRAM := methylGrapherC
BUILD   := build
UNIT    := tests/unit

PREFIX  ?= /usr/local
BINDIR  ?= $(PREFIX)/bin
PYTHON  ?= python3

ifeq ($(origin CC),default)
CC := $(firstword $(foreach c,cc gcc clang,$(if $(shell command -v $(c) 2> /dev/null),$(c))) cc)
endif
CFLAGS  ?= -O2
WARN    := -Wall -Wextra -Wshadow
# last on the command line, so that CFLAGS cannot undo it
REQUIRED := -std=gnu11 -pthread -ffp-contract=off
DEFINES := -DMG_PROGRAM_NAME='"$(PROGRAM)"'
LDLIBS  := -lz -lm

ifneq ($(filter -ffast-math -Ofast -funsafe-math-optimizations,$(CFLAGS)),)
$(error CFLAGS must not turn on fast-math, the results would no longer equal those of Python)
endif

# Every file of src/ is part of the program; the objects are linked in the order of their names.
SOURCES := $(sort $(wildcard src/*.c))
OBJECTS := $(patsubst src/%.c,$(BUILD)/%.o,$(SOURCES))
TOOLS   := $(BUILD)/pynum_tool $(BUILD)/json_tool $(BUILD)/config_tool

.PHONY: all check test install uninstall clean
.DELETE_ON_ERROR:

all: $(PROGRAM)

$(PROGRAM): $(OBJECTS)
	$(CC) $(CFLAGS) $(REQUIRED) $(LDFLAGS) -o $@ $(OBJECTS) $(LDLIBS)

$(BUILD)/%.o: src/%.c | $(BUILD)
	$(CC) $(CFLAGS) $(WARN) $(REQUIRED) $(DEFINES) -MMD -MP -c $< -o $@

$(BUILD):
	mkdir -p $@

# which headers (and src/help_text.inc) each object was compiled with
-include $(OBJECTS:.o=.d)

# Three small programs that hand single source files to the tests of tests/unit.
$(BUILD)/pynum_tool: $(UNIT)/pynum_tool.c $(BUILD)/pynum.o $(BUILD)/util.o
	$(CC) $(CFLAGS) $(WARN) $(REQUIRED) -Isrc -o $@ $^ -lm

$(BUILD)/json_tool: $(UNIT)/json_tool.c $(BUILD)/replacement.o $(BUILD)/kernel.o $(BUILD)/pynum.o $(BUILD)/util.o
	$(CC) $(CFLAGS) $(WARN) $(REQUIRED) -Isrc -o $@ $^ -lm

$(BUILD)/config_tool: $(UNIT)/config_tool.c $(BUILD)/config.o $(BUILD)/pynum.o $(BUILD)/pytext.o $(BUILD)/pyio.o $(BUILD)/util.o
	$(CC) $(CFLAGS) $(WARN) $(REQUIRED) -Isrc -o $@ $^ -lz -lm

check: $(PROGRAM) $(TOOLS)
	@command -v $(PYTHON) > /dev/null 2>&1 || \
	    { echo "make check needs Python 3 ($(PYTHON) is not there); PYTHON chooses the interpreter" >&2; exit 1; }
	PYTHONDONTWRITEBYTECODE=1 $(PYTHON) $(UNIT)/check_pynum.py $(BUILD)/pynum_tool
	PYTHONDONTWRITEBYTECODE=1 $(PYTHON) $(UNIT)/check_files.py $(BUILD)/json_tool $(BUILD)/config_tool
	CC="$(CC)" $(UNIT)/report_buffers.sh $(PYTHON)
	@echo "check passed"

test: check

# The program alone is installed. It runs without a config.ini; one that is to be used goes beside
# the installed program or into the directory in which the program is run (see README.md).
install: $(PROGRAM)
	install -d $(DESTDIR)$(BINDIR)
	install -m 755 $(PROGRAM) $(DESTDIR)$(BINDIR)/$(PROGRAM)

uninstall:
	rm -f $(DESTDIR)$(BINDIR)/$(PROGRAM)

clean:
	rm -rf $(BUILD) $(PROGRAM)
