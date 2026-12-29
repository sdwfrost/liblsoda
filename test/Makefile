include ../Make.inc

CFLAGS-add += -I../src -DNDEBUG
LDFLAGS-add += -L../src -llsoda -lm

all: test

test.o: test.c
	$(CC) $(CPPFLAGS) $(CFLAGS-add) $(CFLAGS) $(fPIC) -c $< -o $@

test: test.o
	$(CC) $(LDFLAGS)  -o $@ $^ $(LDFLAGS-add)

.PHONY: check-switch
check-switch: switch_regression.c
	$(CC) $(CPPFLAGS) -I../src $(CFLAGS) -o switch_regression $< $(LDFLAGS) $(LDFLAGS-add)
	./switch_regression
	$(RM) switch_regression

clean:
	rm -f test.o test
