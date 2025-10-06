CFLAGS= -O3 -W -Wall
#CFLAGS= -g -W -Wall

all: a.out
a.out: main.o array_io.o solve.o
	gcc $(CFLAGS) $^ -o $@ -lm
%.o: %.c array_io.h
	gcc -c $(CFLAGS) $< -lm
clean:
	rm -f *.o *.out
