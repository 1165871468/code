CC = gcc
CFLAGS ?= -O3
LDLIBS = -lm

OBJECTS = SEM2D.o Readmesh.o Meshcount.o Matrix.o File.o Solve.o Rfile.o FdmConfig.o Medium.o Exchange.o Capture.o

.PHONY: all clean
all: SFM2D

SFM2D: $(OBJECTS) libfdm.a
	$(CC) $(LDFLAGS) -o $@ $^ $(LDLIBS)

libfdm.a: Fdm.o
	$(AR) rcs $@ $^

Fdm.o Solve.o: Fdm.h
Exchange.o Solve.o: Exchange.h
$(filter-out FdmConfig.o,$(OBJECTS)): SEM.h
$(OBJECTS): FdmConfig.h Medium.h

clean:
	$(RM) $(OBJECTS) Fdm.o libfdm.a SFM2D

Capture.o Solve.o: Capture.h Fdm.h Medium.h
