#
#  Makefile by Scott Prahl, Mar 2024
#

export VERSION = 4-0-0
export VERSION_DATE = 29 Jul 2026

#Base directory for installation
DESTDIR=/usr/local

#typical install hierarchy
BIN_INSTALL=$(DESTDIR)/bin
LIB_INSTALL=$(DESTDIR)/lib
INC_INSTALL=$(DESTDIR)/include

#Library extension
LIB_EXT = .dylib      # macOS shared lib
#LIB_EXT = .so        # linux shared lib
#LIB_EXT = .a         # static lib

# default executable name
IAD_EXECUTABLE = ./iad
AD_EXECUTABLE = ./ad

CFLAGS = -dynamic -fno-common -Wall -ansi  #First two flags needed on macOS to build .dylib

export IAD_OBJ = src/iad_util.o  src/iad_calc.o src/iad_find.o src/iad_pub.o  src/iad_io.o

export AD_OBJ  = src/ad_bound.o src/ad_doubl.o src/ad_frsnl.o src/ad_globl.o \
                 src/ad_matrx.o  src/ad_phase.o src/ad_prime.o src/ad_radau.o src/ad_start.o \
                 src/ad_cone.o   src/ad_layers.o

export UTIL_OBJ  = src/util_amoeb.o  src/util_brent.o src/util_gaulg.o src/util_mnbrk.o \
                src/util_rtsaf.o  src/util_alloc.o  src/util_zbrent.o

MAIN = Makefile INSTALL.md README.rst License CITATION.cff iadplus iadsum

DOCS =  CHANGELOG.rst         docs/ToDo.md               docs/manual.tex      \
        docs/ad_src.pdf       docs/iad_src.pdf           docs/manual.pdf      \
        docs/ch3RTcorr.pdf    docs/ch3spheremeas.pdf     docs/ch3spheresR.pdf \
        docs/ch3spheresT.pdf  docs/ch3Doublespheres.pdf  docs/colltrans.pdf   \
        docs/lightloss.pdf    docs/niek_graph.pdf        docs/glass_slide.pdf \
        docs/cmdexe.png       docs/valid.png             docs/dual8.png       \
        docs/dual90.png       docs/iad.bib               docs/option-G.jpg    \
        docs/search_cases.md

TEST =  tests/Makefile      tests/valid.bat

TESTCLI = tests/cli/compare_numeric.py       tests/cli/lib.sh                        \
        tests/cli/run_cli_tests.sh           tests/cli/test_ad_basic.sh              \
        tests/cli/test_iad_basic.sh          tests/cli/test_iad_files.sh             \
        tests/cli/test_iad_forward.sh        tests/cli/test_iad_no_sphere.sh         \
        tests/cli/test_iad_one_sphere.sh     tests/cli/test_iad_one_sphere_no_mc.sh  \
        tests/cli/test_iad_options.sh        tests/cli/test_iad_two_sphere.sh        \
        tests/cli/test_iad_two_sphere_no_mc.sh  tests/cli/test_iad_slides.sh         \
        tests/cli/test_iad_unscattered.sh                                            \
        tests/cli/test_mc_slides.sh             tests/cli/test_ez_rt_callers.sh      \
        tests/cli/test_iad_order.sh             tests/cli/test_iad_convergence.sh   \
        tests/cli/test_iad_ray_trace.sh         tests/ray_trace/ray_trace.c          \
        tests/cli/test_iad_oblique.sh                                                \
        tests/cli/test_iad_terse.sh                                                  \
        tests/cli/test_iad_oblique_slides.sh    tests/cli/test_iad_search_cases.sh   \
        tests/cli/test_iad_damaged_files.sh                                          \
        tests/cli/check_search_cases.py

TESTEXP = tests/cli/expected/ad_basic.txt              tests/cli/expected/iad_basic.txt \
        tests/cli/expected/iad_basic_veryshort.txt     tests/cli/expected/iad_one_sphere_no_mc.txt \
        tests/cli/expected/iad_two_sphere_no_mc.txt    tests/cli/expected/iad_convergence.txt \
        tests/cli/expected/iad_unscattered.txt         tests/cli/expected/search_cases.txt

RXT0 =  tests/rxt/0_sphere/basic_A.rxt   tests/rxt/0_sphere/basic_B.rxt   \
        tests/rxt/0_sphere/basic_C.rxt   tests/rxt/0_sphere/basic_D.rxt   \
        tests/rxt/0_sphere/basic_E.rxt   tests/rxt/0_sphere/fairway_A.rxt \
        tests/rxt/0_sphere/kenlee_A.rxt  tests/rxt/0_sphere/kenlee_B.rxt  \
        tests/rxt/0_sphere/kenlee_C.rxt  tests/rxt/0_sphere/mayna.rxt     \
        tests/rxt/0_sphere/newton.rxt    tests/rxt/0_sphere/sample_A.rxt  \
        tests/rxt/0_sphere/sample_B.rxt  tests/rxt/0_sphere/sevick_A.rxt  \
        tests/rxt/0_sphere/sevick_B.rxt  tests/rxt/0_sphere/uterus.rxt

RXT1 =  tests/rxt/1_sphere/510nm_phantom.rxt   tests/rxt/1_sphere/AMC.rxt            \
        tests/rxt/1_sphere/basic_F.rxt         tests/rxt/1_sphere/biopix_851nm_B.rxt \
        tests/rxt/1_sphere/combo_0.rxt         tests/rxt/1_sphere/combo_1.rxt        \
        tests/rxt/1_sphere/combo_2.rxt         tests/rxt/1_sphere/fairway_B.rxt      \
        tests/rxt/1_sphere/fairway_C.rxt       tests/rxt/1_sphere/fairway_D.rxt      \
        tests/rxt/1_sphere/fairway_E.rxt       tests/rxt/1_sphere/homa.rxt           \
        tests/rxt/1_sphere/homa2.rxt           tests/rxt/1_sphere/honoh.rxt          \
        tests/rxt/1_sphere/il_A.rxt            tests/rxt/1_sphere/il_B.rxt           \
        tests/rxt/1_sphere/il_C.rxt            tests/rxt/1_sphere/ink_A.rxt          \
        tests/rxt/1_sphere/ink_B.rxt           tests/rxt/1_sphere/ink_C.rxt          \
        tests/rxt/1_sphere/mutest.rxt          tests/rxt/1_sphere/royston1.rxt       \
        tests/rxt/1_sphere/royston2.rxt        tests/rxt/1_sphere/royston3_A.rxt     \
        tests/rxt/1_sphere/royston3_B.rxt      tests/rxt/1_sphere/royston3_C.rxt     \
        tests/rxt/1_sphere/royston3_D.rxt      tests/rxt/1_sphere/royston3_E.rxt     \
        tests/rxt/1_sphere/royston9_A.rxt      tests/rxt/1_sphere/royston9_B.rxt     \
        tests/rxt/1_sphere/royston9_C.rxt      tests/rxt/1_sphere/royston9_D.rxt     \
        tests/rxt/1_sphere/sample_C.rxt        tests/rxt/1_sphere/sample_D.rxt       \
        tests/rxt/1_sphere/sample_F.rxt        tests/rxt/1_sphere/sample_G.rxt       \
        tests/rxt/1_sphere/terse_A.rxt         tests/rxt/1_sphere/terse_B.rxt        \
        tests/rxt/1_sphere/tio2_vis.rxt        tests/rxt/1_sphere/ville1.rxt         \
        tests/rxt/1_sphere/vio_A.rxt           tests/rxt/1_sphere/vio_B.rxt          \
        tests/rxt/1_sphere/x_bad_data.rxt

RXT2 =  tests/rxt/2_sphere/double.rxt    tests/rxt/2_sphere/example2.rxt \
        tests/rxt/2_sphere/sample_E.rxt

RXTC =  tests/rxt/convergence/bad_geometry.rxt    tests/rxt/convergence/dual_beam.rxt           \
        tests/rxt/convergence/low_absorption.rxt  tests/rxt/convergence/lost_light_1_sphere.rxt \
        tests/rxt/convergence/medium_sample.rxt   tests/rxt/convergence/thick_sample.rxt        \
        tests/rxt/convergence/thin_sample.rxt     tests/rxt/convergence/two_sphere.rxt

export WSRC =  src/ad.w     src/ad_frsnl.w       src/ad_prime.w        src/iad_io.w          \
        src/ad_globl.w      src/ad_radau.w       src/iad_main.w                              \
        src/ad_bound.w      src/ad_layers.w      src/ad_start.w                              \
        src/ad_chapter.w    src/ad_layers_test.w src/iad.w             src/iad_pub.w         \
        src/ad_cone.w       src/ad_main.w        src/iad_calc.w        src/iad_type.w        \
        src/ad_cone_test.w  src/ad_matrx.w       src/iad_util.w        src/ad_oblique_test.w \
        src/ad_doubl.w      src/ad_phase.w       src/iad_find.w        src/iad_agrid.w       \
        src/mc_lost.w

export UTILSRC = src/util_alloc.c   src/util_alloc.h     src/util_amoeb.c      src/util_amoeb.h \
        src/util_brent.c    src/util_brent.h     src/util_gaulg.c      src/util_gaulg.h \
        src/util_mnbrk.c    src/util_mnbrk.h     src/util_rtsaf.c      src/util_rtsaf.h \
        src/util_zbrent.c   src/util_zbrent.h \
        src/mc_lost_main.c  src/version.h        src/mc_test.c         src/lib_test.c

export CSRC  = src/ad_frsnl.c      src/ad_globl.c       src/ad_matrx.c        src/ad_start.c        \
        src/iad_main.c      src/ad_doubl.c       src/iad_util.c        src/ad_radau.c        \
        src/ad_prime.c      src/iad_find.c       src/ad_phase.c        src/ad_bound.c        \
        src/ad_layers.c                          src/iad_io.c          src/ad_chapter.c      \
        src/iad_calc.c      src/iad_pub.c        src/ad_cone.c         src/ad_oblique_test.c \
        src/ad_cone_test.c  src/ad_layers_test.c src/iad_agrid.c       src/mc_lost.c

export HSRC  = src/ad_bound.h      src/ad_globl.h       src/ad_phase.h        src/ad_start.h   src/iad_io.h   \
        src/ad_doubl.h                           src/ad_prime.h        src/iad_calc.h   src/iad_util.h \
        src/ad_frsnl.h      src/ad_matrx.h       src/ad_radau.h        src/iad_find.h   src/iad_pub.h  \
        src/ad_cone_ez.h    src/ad_layers.h      src/ad_cone.h         src/iad_type.h   src/iad_agrid.h \
        src/mc_lost.h

OSRC  = src/system.bux src/ad.bux src/iad.bux src/cobweb.pl src/Makefile src/toDOS.pl

all :  ad iad

lib :
	cd src ; make libiad.h
	cp src/libiad.h .
	cd src ; make libiad$(LIB_EXT)
	cp src/libiad$(LIB_EXT) .

# The wheel has libiad and mc_lost for iadpython.  One works with every version of Python, but only
# on this type of computer.
.PHONY: clib
clib: mc_lost lib
	rm -rf python/csrc python/build python/dist
	mkdir -p python/csrc
	cp src/ad_*.[ch] src/iad_*.[ch] src/util_*.[ch] src/mc_lost.[ch] src/mc_lost_main.c src/version.[ch] python/csrc
	rm -f python/csrc/ad_main.c python/csrc/iad_main.c python/csrc/ad_chapter.c python/csrc/ad_*_test.c
	cp License python
	cd python ; MACOSX_DEPLOYMENT_TARGET=11.0 uv build --out-dir dist
	uv run --no-project --isolated --with python/dist/*.whl python -I python/check_clib.py

.PHONY: pathlib-check
pathlib-check:
	uvx ruff check --no-cache

install: ad iad mc_lost
	mkdir -p $(BIN_INSTALL)
	rm -f $(BIN_INSTALL)/ad
	cp ad  $(BIN_INSTALL)
	rm -f $(BIN_INSTALL)/iad
	cp -f iad $(BIN_INSTALL)
	rm -f $(BIN_INSTALL)/mc_lost
	cp -f mc_lost $(BIN_INSTALL)

install-lib: lib libiad$(LIB_EXT) libiad.h
	mkdir -p $(LIB_INSTALL)
	mkdir -p $(INC_INSTALL)
	cp libiad.h $(INC_INSTALL)
	cp libiad$(LIB_EXT) $(LIB_INSTALL)

dists: dist windist

dist:
	make docs
	make clean
	make
	make tidy
	mkdir -p    iad-$(VERSION)
	mkdir -p    iad-$(VERSION)/docs
	mkdir -p    iad-$(VERSION)/tests/cli/expected
	mkdir -p    iad-$(VERSION)/tests/rxt/0_sphere
	mkdir -p    iad-$(VERSION)/tests/rxt/1_sphere
	mkdir -p    iad-$(VERSION)/tests/rxt/2_sphere
	mkdir -p    iad-$(VERSION)/tests/rxt/convergence
	mkdir -p    iad-$(VERSION)/src
	ln $(MAIN)  iad-$(VERSION)
	ln $(DOCS)  iad-$(VERSION)/docs
	ln $(TEST)    iad-$(VERSION)/tests
	ln $(TESTCLI) iad-$(VERSION)/tests/cli
	ln $(TESTEXP) iad-$(VERSION)/tests/cli/expected
	ln $(RXT0)    iad-$(VERSION)/tests/rxt/0_sphere
	ln $(RXT1)    iad-$(VERSION)/tests/rxt/1_sphere
	ln $(RXT2)    iad-$(VERSION)/tests/rxt/2_sphere
	ln $(RXTC)    iad-$(VERSION)/tests/rxt/convergence
	ln $(WSRC)  iad-$(VERSION)/src
	ln $(HSRC)  iad-$(VERSION)/src
	ln $(CSRC)  iad-$(VERSION)/src
	ln $(UTILSRC) iad-$(VERSION)/src
	ln $(OSRC)  iad-$(VERSION)/src
	mkdir -p archives
	zip -r archives/iad-$(VERSION) iad-$(VERSION)
	rm -rf iad-$(VERSION)
	cp archives/iad-$(VERSION).zip archives/iad-latest.zip

windist: ad.exe iad.exe libiad.dll
	make docs
	make tidy
	mkdir -p      iad-win-$(VERSION)
	mkdir -p      iad-win-$(VERSION)/docs
	mkdir -p      iad-win-$(VERSION)/tests/cli/expected
	mkdir -p      iad-win-$(VERSION)/tests/rxt/0_sphere
	mkdir -p      iad-win-$(VERSION)/tests/rxt/1_sphere
	mkdir -p      iad-win-$(VERSION)/tests/rxt/2_sphere
	mkdir -p      iad-win-$(VERSION)/tests/rxt/convergence
	mkdir -p      iad-win-$(VERSION)/src
	ln ad.exe     iad-win-$(VERSION)
	ln iad.exe    iad-win-$(VERSION)
	ln libiad.dll iad-win-$(VERSION)
	ln $(MAIN)    iad-win-$(VERSION)
	ln $(DOCS)    iad-win-$(VERSION)/docs
	ln $(TEST)    iad-win-$(VERSION)/tests
	ln $(TESTCLI) iad-win-$(VERSION)/tests/cli
	ln $(TESTEXP) iad-win-$(VERSION)/tests/cli/expected
	ln $(RXT0)    iad-win-$(VERSION)/tests/rxt/0_sphere
	ln $(RXT1)    iad-win-$(VERSION)/tests/rxt/1_sphere
	ln $(RXT2)    iad-win-$(VERSION)/tests/rxt/2_sphere
	ln $(RXTC)    iad-win-$(VERSION)/tests/rxt/convergence
	ln $(WSRC)    iad-win-$(VERSION)/src
	ln $(HSRC)    iad-win-$(VERSION)/src
	ln $(CSRC)    iad-win-$(VERSION)/src
	ln $(UTILSRC)   iad-win-$(VERSION)/src
	ln $(OSRC)    iad-win-$(VERSION)/src
	src/toDOS.pl  iad-win-$(VERSION)/src/*.c
	src/toDOS.pl  iad-win-$(VERSION)/src/*.h
	src/toDOS.pl  iad-win-$(VERSION)/tests/rxt/*/*.rxt
	src/toDOS.pl  iad-win-$(VERSION)/tests/valid.bat
	rm iad-win-$(VERSION)/src/*.bak
	rm iad-win-$(VERSION)/tests/*.bak
	rm iad-win-$(VERSION)/tests/rxt/*/*.bak
	mkdir -p archives
	zip -r archives/iad-win-$(VERSION) iad-win-$(VERSION)
	rm -rf iad-win-$(VERSION)
	cp archives/iad-win-$(VERSION).zip archives/iad-win-latest.zip

ad: $(WSRC) $(UTILSRC) Makefile
	cd src ; make ad
	cp src/ad ad

iad: $(WSRC) $(UTILSRC) Makefile
	cd src ; make iad
	cp src/iad iad

ad.exe: $(WSRC) $(UTILSRC)
	cd src ; make clean
	cd src ; make CC="x86_64-w64-mingw32-gcc" ad
	mv src/ad.exe ad.exe
	cd src ; make clean

iad.exe: $(WSRC) $(UTILSRC)
	cd src ; make clean
	cd src ; make CC="x86_64-w64-mingw32-gcc" iad
	mv src/iad.exe iad.exe
	cd src ; make clean

libiad.dll: $(WSRC) $(UTILSRC)
	cd src ; make clean
	cd src ; make CC="x86_64-w64-mingw32-gcc" libiad.dll
	mv src/libiad.dll .
	cd src ; make clean

docs:
	perl -pi -e 's/\\def\\adversion.*/\\def\\adversion{$(VERSION)}/' src/ad.w
	cd src ; make ad_doc
	perl -pi -e 's/\\def\\iadversion.*/\\def\\iadversion{$(VERSION)}/' src/iad.w
	cd src ; make iad_doc
	cd docs ; pdflatex manual
	cd docs ; bibtex manual
	cd docs ; pdflatex manual
	cd docs ; pdflatex manual

clean:
	rm -f ad iad *.pdf libiad.a libiad.so libiad.dylib libiad.h src/lib_iad.h src/lib_ad.h
	rm -f src/*.o tests/*.abg
	rm -f src/*.aux src/*.dvi src/*.idx src/*.ref src/*.sref src/*.tex src/*.toc src/*.log src/*.scn
	rm -f iad.exe ad.exe src/iad.exe src/ad.exe
	rm -f libiad.dll src/libiad.dll
	rm -f src/oblique_test src/mc_test src/cone_test src/layer_test src/mc_lost src/lib_test
	rm -rf tests/.jupyter tests/.ipynb_checkpoints .jupyter .ipynb_checkpoints
	rm -rf .pytest_cache .DS_Store __pycache__

clean-generated-dry-run:
	tools/clean_generated.py

clean-generated:
	tools/clean_generated.py --execute

clean-generated-all-dry-run:
	tools/clean_generated.py --include-tracked-generated

clean-generated-all:
	tools/clean_generated.py --execute --include-tracked-generated

clean-generated-archives-dry-run:
	tools/clean_generated.py --include-archives

clean-generated-archives:
	tools/clean_generated.py --execute --include-archives

scratch-build: clean-generated-all
	$(MAKE) tidy
	$(MAKE) docs
	$(MAKE) all

realclean:
	make clean
	cd src ; make realclean
	rm -f ad iad libiad.h libiad$(LIB_EXT)
	rm -f docs/manual.pdf docs/manual.bbl docs/manual.blg docs/manual.out docs/manual.toc
	rm -f docs/manual.aux docs/manual.log
	cd tests ; make clean
	rm -f $(CSRC) $(HSRC)

tidy:
	$(MAKE) -C src tidy-src

mc_lost:
	cd src; make mc_lost
	cp src/mc_lost .

mc_test:
	cd src ; make mc_test
	src/mc_test

mc_lost_test: mc_lost
	cd src ; make mc_lost
	src/mc_lost
	src/mc_lost -P 0
	src/mc_lost -i 0 -n 1.0
	src/mc_lost -i 0 -n 2
	src/mc_lost -n 1.4
	src/mc_lost -n 1.4 -N 1.5
	src/mc_lost -n 1.4 -N 1.5 -g 0.9

layer_test:
	cd src ; make layer_test
	src/layer_test

cone_test:
	cd src ; make cone_test
	src/cone_test

oblique_test:
	cd src ; make oblique_test
	src/oblique_test

executables:
	cd src; make ad
	cd src; make iad
	cd src; make mc_test
	cd src; make layer_test
	cd src; make oblique_test
	cd src; make cone_test
	cd src; make lib_test
	cd src; make mc_lost

veryshorttest: iad
	IAD_EXECUTABLE=$(IAD_EXECUTABLE) tests/cli/run_cli_tests.sh veryshort

test shorttest: iad ad lib_test
	IAD_EXECUTABLE=$(IAD_EXECUTABLE) AD_EXECUTABLE=$(AD_EXECUTABLE) tests/cli/run_cli_tests.sh basic

# The library entry points are C, not a command line, so this test is a
# program rather than a shell script.  It exits nonzero when a check fails.
lib_test:
	cd src ; make lib_test
	src/lib_test

longtest: iad mc_lost
	IAD_EXECUTABLE=$(IAD_EXECUTABLE) tests/cli/run_cli_tests.sh batch tests/rxt nomc
	IAD_EXECUTABLE=$(IAD_EXECUTABLE) tests/cli/run_cli_tests.sh long

test0: iad
	IAD_EXECUTABLE=$(IAD_EXECUTABLE) tests/cli/run_cli_tests.sh batch tests/rxt/0_sphere

test1: iad
	IAD_EXECUTABLE=$(IAD_EXECUTABLE) tests/cli/run_cli_tests.sh batch tests/rxt/1_sphere

test2: iad
	IAD_EXECUTABLE=$(IAD_EXECUTABLE) tests/cli/run_cli_tests.sh batch tests/rxt/2_sphere

test1_nomc: iad
	IAD_EXECUTABLE=$(IAD_EXECUTABLE) tests/cli/run_cli_tests.sh batch tests/rxt/1_sphere nomc

test2_nomc: iad
	IAD_EXECUTABLE=$(IAD_EXECUTABLE) tests/cli/run_cli_tests.sh batch tests/rxt/2_sphere nomc

layertest: $(WSRC) $(UTILSRC)
	cd src ; make layer_test
	src/layer_test

wintest: ad.exe iad.exe
	make IAD_EXECUTABLE='wine ./iad.exe' test
	IAD_EXECUTABLE='wine ../iad.exe' tests/cli/run_cli_tests.sh batch

help::
	@echo;\
	echo "Targets available for this Makefile:";\
	echo "  ad            compile forward Adding-Doubling program";\
	echo "  iad           compile inverse Adding-Doubling program";\
	echo "  dist          create a unix distribution";\
	echo "  dists         make unix and windows distributions";\
	echo "  docs          generate source docs, manual, tutorial";\
	echo "  executables   build all the binaries";\
	echo "  install       install ad and iad programs";\
	echo "  install-lib   install interface and library programs";\
	echo "  lib           create library binary and interface files";\
	echo "  clib          build and check the compiled package for iadpython (needs uv)";\
	echo "  pathlib-check check that the Python files use pathlib (needs uv)";\
	echo "  windist       create a windows distribution";\
	echo "CLEANING";\
	echo "  clean-generated-dry-run  list generated files that would be removed";\
	echo "  clean-generated          remove ignored build/doc/test outputs";\
	echo "  clean-generated-all      remove generated outputs and tracked generated deliverables";\
	echo "  clean-generated-archives remove archives of the current version and latest";\
	echo "  scratch-build            remove generated deliverables, then rebuild tidy/docs/all";\
	echo "TESTING";\
	echo "  longtest      run iad program on a bunch of test files";\
	echo "  shorttest     same as test below";\
	echo "  test0         run tests/rxt/0_sphere files";\
	echo "  test1         run tests/rxt/1_sphere files";\
	echo "  test2         run tests/rxt/2_sphere files";\
	echo "  test1_nomc    run tests/rxt/1_sphere files with -M 0";\
	echo "  test2_nomc    run tests/rxt/2_sphere files with -M 0";\
	echo "  veryshorttest github action test target";\
	echo "  wintest       windows command-line and file tests using wine";\
	echo "MAINTENANCE";\
	echo "  clean         remove most generated objects";\
	echo "  help          this message";\
	echo "  realclean     remove all generated objects";\
	echo "  tidy          generate and format .c and .h files";\


.SECONDARY: $(HSRC) $(CSRC)

# The executables are phony so that the sub-make in src always gets a chance
# to decide.  This Makefile only knows about the .w sources, so a change to a
# generated .c or .h left the target looking up to date, the recipe was never
# run, and the object was never recompiled -- make reported success having
# done nothing.  Listing the generated files as prerequisites would have
# covered that one case; descending every time covers a deleted object file
# and anything else the lists might miss.  The sub-make is a no-op when there
# is nothing to do.

.PHONY: ad iad mc_lost ad.exe iad.exe libiad.dll

.PHONY: clean realclean clean-generated-dry-run clean-generated \
        clean-generated-all-dry-run clean-generated-all scratch-build \
        clean-generated-archives-dry-run clean-generated-archives \
        dists docs test lib install tidy dist windist \
        test veryshorttest shorttest longtest test0 test1 test2 test1_nomc test2_nomc \
        layertest wintest lib_test
