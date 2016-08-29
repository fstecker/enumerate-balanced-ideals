HEADERS=coxeter.h thickenings.h queue.h
OPTIONS=-O3 -g -std=gnu99

all: generate process test

generate: generate.o coxeter.o thickenings.o
	gcc $(OPTIONS) -o generate generate.o thickenings.o coxeter.o -lgsl -lcblas

process: process.o coxeter.o thickenings.o
	gcc $(OPTIONS) -o process process.o thickenings.o coxeter.o -lgsl -lcblas

test: test.o coxeter.o thickenings.o
	gcc $(OPTIONS) -o test test.o thickenings.o coxeter.o -lgsl -lcblas

generate.o: generate.c $(HEADERS)
	gcc $(OPTIONS) -c generate.c

process.o: process.c $(HEADERS)
	gcc $(OPTIONS) -c process.c

thickenings.o: thickenings.c $(HEADERS)
	gcc $(OPTIONS) -c thickenings.c

coxeter.o: coxeter.c $(HEADERS)
	gcc $(OPTIONS) -c coxeter.c

test.o: test.c $(HEADERS)
	gcc $(OPTIONS) -c test.c

clean:
	rm -f generate process test thickenings.o coxeter.o generate.o process.o test.o
