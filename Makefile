# Configuration options.
cc         = mpicc
gdb        = not-set
assert     = not-set
assert2    = not-set
debug      = not-set
gprof      = not-set
openmp     = not-set
native     = not-set
shared     = not-set
prefix     = $(HOME)/local
gklib_path = $(HOME)/local
metis_path = $(HOME)/local


# Basically proxies everything to the builddir cmake.

PKGNAME = parmetis-4.0.3

cputype = $(shell uname -m | sed "s/\\ /_/g")
systype = $(shell uname -s)

BUILDDIR = build/$(systype)-$(cputype)

# Process configuration options.
CONFIG_FLAGS = -DCMAKE_VERBOSE_MAKEFILE=1
ifneq ($(gklib_path), not-set)
    CONFIG_FLAGS += -DGKLIB_PATH="$(abspath $(gklib_path))"
endif
ifneq ($(metis_path), not-set)
    CONFIG_FLAGS += -DMETIS_PATH="$(abspath $(metis_path))"
endif
ifneq ($(prefix), not-set)
    CONFIG_FLAGS += -DCMAKE_INSTALL_PREFIX="$(abspath $(prefix))"
endif
ifneq ($(gdb), not-set)
    CONFIG_FLAGS += -DGDB=$(gdb)
endif
ifneq ($(assert), not-set)
    CONFIG_FLAGS += -DASSERT=$(assert)
endif
ifneq ($(assert2), not-set)
    CONFIG_FLAGS += -DASSERT2=$(assert2)
endif
ifneq ($(debug), not-set)
    CONFIG_FLAGS += -DDEBUG=$(debug)
endif
ifneq ($(gprof), not-set)
    CONFIG_FLAGS += -DGPROF=$(gprof)
endif
ifneq ($(openmp), not-set)
    CONFIG_FLAGS += -DOPENMP=$(openmp)
endif
ifneq ($(native), not-set)
    CONFIG_FLAGS += -DNATIVE=$(native)
endif
ifneq ($(shared), not-set)
    CONFIG_FLAGS += -DSHARED=$(shared)
endif
ifneq ($(cc), not-set)
    CONFIG_FLAGS += -DCMAKE_C_COMPILER=$(cc)
endif

define run-config
mkdir -p $(BUILDDIR)
cd $(BUILDDIR) && cmake "$(CURDIR)" $(CONFIG_FLAGS)
endef

# "make help" prints the options that "make config" accepts. "make config help"
# prints the same text and configures nothing: when help is one of the goals,
# every other goal on the command line gets an empty recipe.
ifneq ($(filter help,$(MAKECMDGOALS)),)

OTHERGOALS = $(filter-out help,$(MAKECMDGOALS))
ifneq ($(OTHERGOALS),)
$(OTHERGOALS):
	@:
endif

help:
	@echo "Usage: make config [option=value ...]"
	@echo ""
	@echo "Configures the ParMETIS build under build/<system>-<cpu> and deletes any"
	@echo "earlier configuration. Run 'make' and 'make install' after it."
	@echo ""
	@echo "Build options:"
	@echo "  cc=[compiler]      The MPI C compiler to use [default: mpicc]"
	@echo "  prefix=[PATH]      The installation prefix [default: ~/local]"
	@echo "  gklib_path=[PATH]  The prefix where GKlib is installed [default: ~/local]"
	@echo "  metis_path=[PATH]  The prefix where METIS is installed [default: ~/local]"
	@echo "  shared=1           Build a shared library instead of a static one"
	@echo "                     [default: static library]"
	@echo "  openmp=1           Build with OpenMP support [default: off]"
	@echo "  native=1           Compile with -march=native (GCC only). The binaries"
	@echo "                     may fail with an illegal-instruction error on a CPU"
	@echo "                     other than the one that built them [default: off]"
	@echo ""
	@echo "The widths of idx_t and real_t are those of the installed METIS; set them"
	@echo "with the i64 and r64 options of METIS."
	@echo ""
	@echo "Debugging options [default: all off]:"
	@echo "  gdb=1              Compile with -g and without -O3"
	@echo "  debug=1            Compile with -Og in place of -O3, and with -DDEBUG"
	@echo "  assert=1           Enable the assertions"
	@echo "  assert2=1          Enable the additional, very expensive assertions"
	@echo "  gprof=1            Compile with -pg in place of -O3, for gprof"
	@echo ""
	@echo "Example:"
	@echo "  make config cc=mpicc prefix=~/local shared=1"
	@echo ""
	@echo "Other commands: make, make install, make uninstall, make clean,"
	@echo "make distclean."

else

all clean install:
	@if [ ! -f $(BUILDDIR)/Makefile ]; then \
		more BUILD.txt; \
	else \
	  	make -C $(BUILDDIR) $@ $(MAKEFLAGS); \
	fi

uninstall:
	xargs rm < $(BUILDDIR)/install_manifest.txt

config: distclean
	$(run-config)

distclean:
	rm -rf $(BUILDDIR)

remake:
	find . -name CMakeLists.txt -exec touch {} ';'

dist:
	util/mkdist.sh $(PKGNAME)

endif

.PHONY: config distclean dist all clean install uninstall remake help
