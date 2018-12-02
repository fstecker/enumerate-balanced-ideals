HEADERS=weyl.h thickenings.h queue.h bitvec.h

#SPECIAL_OPTIONS=-O0 -g -D_DEBUG
#SPECIAL_OPTIONS=-O3 -pg -funroll-loops -fno-inline
SPECIAL_OPTIONS=-O3 -flto -funroll-loops -Winline

OPTIONS=-m64 -march=native -mtune=native -std=gnu99 -D_GNU_SOURCE $(SPECIAL_OPTIONS)
NAME=enumerate-balanced-ideals

all: enumerate graph D2n

$(NAME).tar.bz2: $(NAME) $(HEADERS) enumerate.c weyl.c thickenings.c
	tar cjhf $(NAME).tar.bz2 $(NAME)/enumerate.c $(NAME)/weyl.c $(NAME)/thickenings.c $(NAME)/weyl.h $(NAME)/thickenings.h $(NAME)/queue.h $(NAME)/bitvec.h $(NAME)/Makefile $(NAME)/graph.c

$(NAME):
	ln -s . $(NAME)

enumerate: enumerate.o weyl.o thickenings.o
	gcc $(OPTIONS) -o enumerate enumerate.o thickenings.o weyl.o

graph: graph.o weyl.o
	gcc $(OPTIONS) -o graph graph.o weyl.o

D2n: D2n.o weyl.o thickenings.o
	gcc $(OPTIONS) -o D2n D2n.o weyl.o thickenings.o

enumerate.o: enumerate.c $(HEADERS)
	gcc $(OPTIONS) -c enumerate.c

thickenings.o: thickenings.c $(HEADERS)
	gcc $(OPTIONS) -c thickenings.c

D2n.o: D2n.c $(HEADERS)
	gcc $(OPTIONS) -c D2n.c

weyl.o: weyl.c $(HEADERS)
	gcc $(OPTIONS) -c weyl.c

graph.o: graph.c $(HEADERS)
	gcc $(OPTIONS) -c graph.c

clean:
	rm -f enumerate graph D2n thickenings.o weyl.o enumerate.o graph.o D2n.o $(NAME) $(NAME).tar.bz2
