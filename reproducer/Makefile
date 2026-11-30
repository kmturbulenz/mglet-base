FC = gfortran
FFLAGS = -std=f2018 -Wall -Wextra -Werror -O0 -g -fcheck=all

TARGET = reproducer.exe

.PHONY: all check clean

all: $(TARGET)

$(TARGET): reproducer.f90 Makefile
	$(FC) $(FFLAGS) -o $@ reproducer.f90

check: $(TARGET)
	./$(TARGET)

clean:
	rm -f $(TARGET)
