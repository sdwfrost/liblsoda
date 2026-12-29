include ../Make.inc

CFLAGS-add += -I../src -DNDEBUG
LDFLAGS-add += -L../src -llsoda -lm

all: test

test.o: test.c
	$(CC) $(CPPFLAGS) $(CFLAGS-add) $(CFLAGS) $(fPIC) -c $< -o $@

.PHONY: check-startup
check-startup: startup_regression.c
	$(CC) $(CPPFLAGS) -I../src $(CFLAGS) -o startup_regression $< $(LDFLAGS) $(LDFLAGS-add)
	./startup_regression
	$(RM) startup_regression

test: test.o
	$(CC) $(LDFLAGS)  -o $@ $^ $(LDFLAGS-add)

clean:
	rm -f test.o test
