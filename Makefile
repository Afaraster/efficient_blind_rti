FC = gfortran
FFLAGS = -O3 -ffree-line-length-none
LDLIBS = -lopenblas
MODULES = precision types operator weight_shapes kernel linalg solver
SOURCES = $(addprefix src/mod_,$(addsuffix .f90,$(MODULES)))

.PHONY: all
all: build/geometry build/solve build/benchmark

build/modules: $(SOURCES) Makefile
	mkdir -p build
	cd build && $(FC) $(FFLAGS) -c $(addprefix ../,$(SOURCES))
	touch $@

build/%: src/%.f90 build/modules
	$(FC) $(FFLAGS) -Ibuild $< $(addprefix build/mod_,$(addsuffix .o,$(MODULES))) $(LDLIBS) -o $@
