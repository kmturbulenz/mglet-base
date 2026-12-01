# FC = gfortran
# FFLAGS = -std=f2018 -Wall -Wextra -Werror -O0 -g -fcheck=all

FC = amdflang
FFLAGS = -fopenmp -fopenmp-version=52 --offload-arch=gfx942

TARGET = reproducer.exe
OBJECTS = allocatable_data_mod.o reproducer.o

.PHONY: all check clean

all: $(TARGET)

$(TARGET): $(OBJECTS) Makefile
	$(FC) $(FFLAGS) -o $@ $(OBJECTS)

allocatable_data_mod.o: allocatable_data_mod.f90 Makefile
	$(FC) $(FFLAGS) -c allocatable_data_mod.f90

reproducer.o: reproducer.f90 allocatable_data_mod.o Makefile
	$(FC) $(FFLAGS) -c reproducer.f90

check: $(TARGET)
	./$(TARGET)

clean:
	rm -f $(TARGET) $(OBJECTS) *.mod
