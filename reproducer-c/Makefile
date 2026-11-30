CC = cc
CFLAGS = -std=c11 -Wall -Wextra -Wpedantic -Werror -O0 -g
LDLIBS = -lm

TARGET = reproducer.exe

.PHONY: all check clean

all: $(TARGET)

$(TARGET): reproducer.c Makefile
	$(CC) $(CPPFLAGS) $(CFLAGS) $(LDFLAGS) -o $@ reproducer.c $(LDLIBS)

check: $(TARGET)
	./$(TARGET)

clean:
	rm -f $(TARGET)
