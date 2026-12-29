CFLAGS +=-O3 -g -Wall -fPIC -ffast-math -fopenmp
LIBS= -lm -lgomp

.PHONY: clean test all

all: btest

btest:
	mkdir btest

btest/%.o: fake_spectra/%.cpp fake_spectra/%.h
	$(CXX) $(CFLAGS) -c $< -o $@

btest/absorption.o: fake_spectra/absorption.cpp fake_spectra/absorption.h fake_spectra/singleabs.h fake_spectra/fasterfc.h fake_spectra/fastvoigt.h
btest/part_int.o: fake_spectra/part_int.cpp fake_spectra/part_int.h fake_spectra/absorption.h fake_spectra/index_table.h

clean:
	rm btest/*

btest/btest: fake_spectra/test.cpp btest/absorption.o btest/index_table.o btest/Faddeeva.o
	$(CXX) $(CFLAGS) $^ -lboost_unit_test_framework -o $@

test: btest btest/btest
	@./btest/btest

