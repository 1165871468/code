fc = mpicc
CFLAGS ?= -O3

.PHONY: all clean FORCE
all: Update

Update: UpdateMpi.c Src_sfm4/SFM2D
	$(fc) $(CFLAGS) $(LDFLAGS) -o $@ $< $(LDLIBS)

Src_sfm4/SFM2D: FORCE
	$(MAKE) -C Src_sfm4

clean:
	$(RM) Update *.o libfdm.a
	$(MAKE) -C Src_sfm4 clean

FORCE:
