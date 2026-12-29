CC = gcc
# CFLAGS = -O3 -Wall
CFLAGS = -O3
LDLIBS = -lm

TARGETS = Inversion_tt_3d Inversion_cs_3d Inversion_ct_3d Inversion_joint_3d

all: $(TARGETS)

MODES = Inversion_tt_3d.o Inversion_cs_3d.o Inversion_t_3d.o Inversion_joint_3d.o
$(MODES): Inversion_3d.h
Inversion_joint_3d.o: Inversion_tt.h

# Each executable checks its own method. Joint reuses all three row parsers.
Inversion_%_3d: Inversion_3d.c $(MODES) Inversion_3d.h Inversion_tt.h
	$(CC) $(CFLAGS) -DSELECTED_MODE=$*_mode $(LDFLAGS) -o $@ Inversion_3d.c $(MODES) $(LDLIBS)

# 明确强制使用自定义规则，并将 LDLIBS 置于末尾
%: %.o
	$(CC) $(CFLAGS) -o $@ $^ $(LDLIBS)

%.o: %.c
	$(CC) -c $(CFLAGS) $< -o $@

clean:
	rm -f *.o $(TARGETS)
