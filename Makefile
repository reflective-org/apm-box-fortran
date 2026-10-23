FC = gfortran
FFLAGS = -O2 -fPIC -cpp -DAPM -ffixed-line-length-none -ffree-line-length-none
ifeq ($(shell uname -s),Darwin)
LIBRARY = build/libapm_box.dylib
SHARED = -dynamiclib
else
LIBRARY = build/libapm_box.so
SHARED = -shared
endif
SOURCES = les/config/apm_constants.F90 \
          les/config/apm_init_mod.F90 \
          les/physics/apm/upstream/apm_grow_mod.F \
          les/physics/apm/upstream/apm_coag_mod.F90 \
          les/physics/apm/upstream/apm_TIMN_mod.F \
          les/physics/apm/apm_box.F90

.PHONY: all debug clean
all: $(LIBRARY)
$(LIBRARY): $(SOURCES)
	mkdir -p build
	$(FC) $(FFLAGS) $(SHARED) -Jbuild -Ibuild $(SOURCES) -o $@
debug:
	$(MAKE) clean
	$(MAKE) FFLAGS='-O0 -g -fPIC -cpp -DAPM -ffixed-line-length-none -ffree-line-length-none -fcheck=all -fbacktrace -ffpe-trap=invalid,zero,overflow'
clean:
	rm -rf build
