FC	= gfortran
LD	= $(FC)
RM	= /bin/rm -f
OLEVEL	= -O3
FOPTS	= -ffixed-line-length-140 -Wall -cpp
FFLAGS	= $(FOPTS) $(OLEVEL)

OBJS = \
./module.f90 \
./read_input.f90 \
./read_fields.f90 \
./compute_area.f90 \
./main.f90

EXEC    =  ./area

$(EXEC):	$(OBJS)
	$(LD) $(FFLAGS) $(OBJS) -o $@

clean:
	$(RM) $(EXEC) *.mod
