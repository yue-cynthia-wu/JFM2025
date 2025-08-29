# compiler
FC = mpifort

# compiler flags
CFLAGS = -I/opt/openmpi-4.1.6/include -Wl,-flat_namespace -I/opt/openmpi-4.1.6/lib

# lib flags
LFLAGS = -I/opt/openmpi-4.1.6/include -Wl,-flat_namespace -I/opt/openmpi-4.1.6/lib -L/opt/openmpi-4.1.6/lib

# source files
SRCS= header utils fzero findGM findV findIntSum findIntRed
OBJS = $(SRCS:=.o)

# executable
EXE = exe1
OUT = output1

# compile project
all : $(EXE)
	@mkdir $(OUT)
	@echo "   --> Model compiled!"

$(EXE)	: $(OBJS)
	@$(FC) $(CFLAGS) -o $(EXE) $(OBJS) $(LFLAGS) -cpp main.f90

.SUFFIXES : .o .f90

.f90.o :
	@$(FC) $(CFLAGS) $(LFLAGS) -c $<

clean :
	@$(RM) *.o *.so *.mod $(EXE)
	@$(RM) -rf *.dSYM $(OUT)