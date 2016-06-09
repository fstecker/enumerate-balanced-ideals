
all: thickenings

thickenings: thickenings.o coxeter.o
	gcc -g -o thickenings thickenings.o coxeter.o -lgsl -lcblas

thickenings.o: thickenings.c coxeter.h
	gcc -g -c thickenings.c -std=gnu99

coxeter.o: coxeter.c coxeter.h
	gcc -g -c coxeter.c -std=gnu99

clean:
	rm -f thickenings thickenings.o coxeter.o
