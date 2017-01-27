HEADERS=weyl.h thickenings.h queue.h bitvec.h

#SPECIAL_OPTIONS=-O0 -g -D_DEBUG
#SPECIAL_OPTIONS=-O3 -pg -funroll-loops -fno-inline
SPECIAL_OPTIONS=-O3 -flto -funroll-loops -Winline

OPTIONS=-m64 -march=native -std=gnu99 -D_GNU_SOURCE $(SPECIAL_OPTIONS)

all: enumerate

enumerate: generate.o weyl.o thickenings.o
	gcc $(OPTIONS) -o generate generate.o thickenings.o weyl.o

generate.o: generate.c $(HEADERS)
	gcc $(OPTIONS) -c generate.c

thickenings.o: thickenings.c $(HEADERS)
	gcc $(OPTIONS) -c thickenings.c

weyl.o: weyl.c $(HEADERS)
	gcc $(OPTIONS) -c weyl.c

clean:
	rm -f generate thickenings.o weyl.o generate.o
