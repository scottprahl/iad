all : ad iad

# normally exported by ../Makefile; read directly when make is run inside src/
VERSION      ?= $(shell sed -n 's/^export VERSION *= *//p' ../Makefile)
VERSION_DATE ?= $(shell sed -n 's/^export VERSION_DATE *= *//p' ../Makefile)

INDENT = indent
INDENT_OPT = -br -brs -nbs -ci4 -cli0 -bli0 -l120 -ncdb -nce -nlp -npcs -npsl -i4 -nut

ASSERT =
ASSERT = -DNDEBUG

SHARED_LIB_OPT = -lm -shared
DYNAMIC_LIB_OPT = -dynamiclib -install_name /usr/local/lib/libiad.dylib \
                  -compatibility_version 2.0 -current_version 2.0.0 \

CFLAGS = -fno-common -Wall $(ASSERT) -pedantic -g -fPIC -fsigned-char

IAD_OBJ = iad_util.o  iad_calc.o iad_find.o iad_pub.o  iad_io.o   mc_lost.o iad_agrid.o

AD_OBJ  = ad_bound.o ad_doubl.o ad_frsnl.o ad_globl.o ad_matrx.o \
          ad_phase.o  ad_prime.o ad_radau.o ad_start.o ad_cone.o  ad_layers.o

UTIL_OBJ  = util_amoeb.o  util_brent.o util_gaulg.o  util_mnbrk.o     util_rtsaf.o \
          util_alloc.o   util_zbrent.o

ad: $(AD_OBJ) $(UTIL_OBJ) ad_main.o version.o
	$(CC) -o $@ $^ -lm

iad: $(AD_OBJ) $(IAD_OBJ) $(UTIL_OBJ) iad_main.o version.o
	$(CC) -o $@ $^ -lm

libiad.a : $(AD_OBJ) $(IAD_OBJ) $(UTIL_OBJ) libiad.h version.o
	$(AR) cr libiad.a $(AD_OBJ) $(IAD_OBJ) $(UTIL_OBJ) version.o
	ranlib libiad.a

libiad.so: $(AD_OBJ) $(IAD_OBJ) $(UTIL_OBJ) libiad.h version.o
	$(CC) $(SHARED_LIB_OPT) -o libiad.so $(AD_OBJ) $(IAD_OBJ) $(UTIL_OBJ) version.o

libiad.dylib: $(AD_OBJ) $(IAD_OBJ) $(UTIL_OBJ) libiad.h version.o
	$(CC) $(DYNAMIC_LIB_OPT) -o libiad.dylib $(AD_OBJ) $(IAD_OBJ) $(UTIL_OBJ) version.o

libiad.dll: $(AD_OBJ) $(IAD_OBJ) $(UTIL_OBJ) libiad.h version.o
	$(CC) -shared -o libiad.dll $(AD_OBJ) $(IAD_OBJ) $(UTIL_OBJ) version.o

# lib_ad.h and lib_iad.h fall out of ctangle alongside ad_prime.c and
# iad_pub.c, but the %.c %.h pattern rule only knows about matching stems, so
# make cannot work out how to rebuild them on its own.  They need rules of
# their own.  Without them the libiad.h recipe below, which used to delete
# both after use, could not be run twice: `make clean' leaves the committed
# .c files alone, so ctangle never re-runs and the second `make lib' dies with
# "cat: lib_ad.h: No such file or directory".  They are left in place now and
# removed by `make realclean' with the other generated sources.
#
# ctangle is run in a scratch directory rather than here.  Asked for one of
# these headers it writes the whole set -- ad_prime.c and ad_prime.h too --
# in raw form, without the cobweb and indent passes that tidy-src applies, so
# running it in place left four committed files rewritten as untidied output
# every time anyone typed `make lib'.  Both .w files are self-contained, so a
# copy in an empty directory tangles just as well and only the wanted header
# is brought back.

LIBHDR_DIR = .libhdr

lib_ad.h : ad_prime.w
	@rm -rf $(LIBHDR_DIR)
	@mkdir $(LIBHDR_DIR)
	@cp ad_prime.w $(LIBHDR_DIR)/
	@cd $(LIBHDR_DIR) && ctangle -bhp ad_prime.w
	@cp $(LIBHDR_DIR)/lib_ad.h .
	@rm -rf $(LIBHDR_DIR)

lib_iad.h : iad_pub.w
	@rm -rf $(LIBHDR_DIR)
	@mkdir $(LIBHDR_DIR)
	@cp iad_pub.w $(LIBHDR_DIR)/
	@cd $(LIBHDR_DIR) && ctangle -bhp iad_pub.w
	@cp $(LIBHDR_DIR)/lib_iad.h .
	@rm -rf $(LIBHDR_DIR)

libiad.h : ad iad lib_ad.h lib_iad.h ad_cone_ez.h ad_layers.h
	cat lib_ad.h lib_iad.h ad_cone_ez.h ad_layers.h > libiad.tmp
	./cobweb.pl < libiad.tmp > libiad.tmp2
	$(INDENT) $(INDENT_OPT) < libiad.tmp2 > libiad.h
	rm -f libiad.tmp libiad.tmp2

ad_doc: ad.w
	cweave -bph ad || (echo "cweave exited with code $$? - continue anyway"; exit 0)
	pdftex ad
	qpdf ad.pdf --pages ad.pdf r2-r1 ad.pdf 1-r3 -- ad2.pdf
	mv ad2.pdf ../docs/ad_src.pdf
	rm ad.pdf

#	cd src ; ctwill -bhp ad.w
#	cd src ; ctwill -bhp ad.w
#	tex -output-directory src ad.tex
#	cd src ; refsort < ad.ref > ad.sref
#	pdftex -output-directory src src/ad.tex
#	texexec --pdfselect --paper=letter --selection=1:132 --result src/ad_body.pdf src/ad.pdf
#	cd src ; cweave -bhp ad
#	pdftex -output-directory src src/ad.tex
#	texexec --pdfselect --paper=letter --selection=113:123 --result src/ad_index.pdf src/ad.pdf
#	texexec --pdfselect --paper=letter --selection=124:125 --result src/ad_toc.pdf	 src/ad.pdf
#	gs -q -dNOPAUSE -dBATCH -sDEVICE=pdfwrite -sOutputFile=docs/ad_src.pdf src/ad_toc.pdf src/ad_body.pdf src/ad_index.pdf &> /dev/null
#	rm -f src/ad_body.pdf src/ad_toc.pdf src/ad_index.pdf src/ad.pdf

iad_doc: iad.w
	cweave -bph iad || (echo "cweave exited with code $$? - continue anyway"; exit 0)
	pdftex iad
	qpdf iad.pdf --pages iad.pdf r2-r1 iad.pdf 1-r3 -- iad2.pdf
	mv iad2.pdf ../docs/iad_src.pdf
	rm iad.pdf
#	cd src ; ctwill -bhp iad.w
#	cd src ; ctwill -bhp iad.w
#	cd src ; tex iad.tex
#	cd src ; refsort < iad.ref > iad.sref
#	pdftex -output-directory src src/iad.tex
#	texexec --pdfselect --paper=letter --selection=1:113 --result src/iad_body.pdf src/iad.pdf
#	cd src ; cweave -bhp iad
#	pdftex	-output-directory src src/iad.tex
#	texexec --pdfselect --paper=letter --selection=96:100 --result src/iad_index.pdf src/iad.pdf
#	texexec --pdfselect --paper=letter --selection=106	  --result src/iad_toc.pdf	 src/iad.pdf
#	gs -q -dNOPAUSE -dBATCH -sDEVICE=pdfwrite -sOutputFile=docs/iad_src.pdf src/iad_toc.pdf src/iad_body.pdf src/iad_index.pdf &> /dev/null
#	rm -f src/iad_body.pdf src/iad_toc.pdf src/iad_index.pdf src/iad.pdf

adchapter: $(AD_OBJ) $(UTIL_OBJ) ad_chapter.o version.o
	$(CC) -o $@ $^ -lm

# The recipe used to re-tangle ad_layers.w and ad_layers_test.w and rebuild
# their objects by hand.  Every one of those steps is already covered -- the
# %.c %.h: %.w pattern rule regenerates the sources when a .w is newer, the
# built-in %.o: %.c rule compiles them, and ad_layers.o is part of AD_OBJ --
# so the only thing the extra lines added was an unconditional ctangle.  That
# ran on every invocation, whether or not the .w had changed, and replaced the
# tidied ad_layers.c, ad_layers.h and ad_layers_test.c with raw ctangle
# output.  `make executables' left three modified files behind for no reason.
layer_test: $(AD_OBJ) $(UTIL_OBJ) version.o ad_layers_test.o
	$(CC) -o $@ $^ -lm

cone_test: $(AD_OBJ) $(UTIL_OBJ) ad_cone_test.o version.o
	$(CC) -o $@ $^ -lm

oblique_test: $(AD_OBJ) $(UTIL_OBJ) ad_oblique_test.o version.o
	$(CC) -o $@ $^ -lm

mc_test: $(AD_OBJ) $(IAD_OBJ) $(UTIL_OBJ) version.o mc_lost.o mc_test.o
	$(CC) -o $@ $^ -lm

# lib_test exercises the library entry points against these objects rather
# than an installed libiad, so it always reports on the tree it was built
# from.  It deliberately does not depend on lib_iad.h: that header is a
# by-product of ctangle, and asking for it would re-tangle iad_pub.w and
# leave raw output in the tidied iad_pub.c and iad_pub.h.
lib_test: $(AD_OBJ) $(IAD_OBJ) $(UTIL_OBJ) version.o lib_test.o
	$(CC) -o $@ $^ -lm

mc_lost: $(AD_OBJ) $(IAD_OBJ) $(UTIL_OBJ) version.o mc_lost.o mc_lost_main.o
	$(CC) -o $@ $^ -lm

# ctangle rule to make .c and .h files
%.c %.h: %.w
	ctangle -bhp $<

# non-trivial dependencies
ad_globl.o : ad_globl.c ad_globl.h ad_frsnl.h
ad_bound.o : ad_bound.c ad_bound.h ad_globl.h ad_matrx.h ad_frsnl.h util_alloc.h
ad_doubl.o : ad_doubl.c ad_doubl.h ad_globl.h ad_matrx.h util_alloc.h
ad_start.o : ad_start.c ad_start.h ad_globl.h ad_frsnl.h ad_radau.h ad_phase.h \
             ad_matrx.h util_alloc.h util_gaulg.h
ad_cone.o  : ad_cone.c ad_cone.h ad_globl.h ad_bound.h ad_matrx.h ad_doubl.h \
             ad_start.h util_alloc.h
ad_prime.o : ad_prime.c ad_prime.h ad_globl.h ad_bound.h ad_start.h ad_doubl.h \
             ad_matrx.h ad_cone.h
ad_main.o  : ad_main.c ad_globl.h ad_prime.h ad_cone.h version.h
ad_layers.o: ad_layers.c ad_layers.h util_alloc.h ad_globl.h ad_bound.h ad_doubl.h \
             ad_prime.h ad_matrx.h

iad_calc.o : iad_calc.c iad_calc.h ad_globl.h ad_frsnl.h ad_prime.h iad_type.h \
             iad_util.h util_alloc.h util_zbrent.h mc_lost.h
iad_pub.o  : iad_pub.c iad_pub.h ad_globl.h ad_frsnl.h iad_type.h iad_util.h iad_calc.h \
             iad_find.h iad_io.h util_alloc.h mc_lost.h
iad_util.o : iad_util.c iad_util.h ad_globl.h ad_frsnl.h ad_bound.h iad_type.h \
             iad_calc.h iad_pub.h util_alloc.h
iad_find.o : iad_find.c iad_find.h ad_globl.h iad_type.h iad_util.h iad_calc.h \
             util_mnbrk.h util_brent.h util_amoeb.h util_alloc.h iad_agrid.h
iad_agrid.o : iad_agrid.c iad_agrid.h ad_globl.h iad_type.h iad_util.h iad_calc.h
iad_main.o : iad_main.c ad_globl.h ad_frsnl.h ad_prime.h iad_type.h iad_pub.h iad_io.h \
             iad_calc.h iad_util.h mc_lost.h
iad_io.o   : iad_io.c iad_io.h ad_globl.h iad_type.h iad_pub.h version.h

util_amoeb.o :  iad_type.h
mc_lost.o  :  iad_type.h iad_util.h

mc_lost_main.o : iad_type.h ad_globl.h ad_prime.h iad_type.h mc_lost.h ad_cone.h
mc_test.o : iad_type.h ad_globl.h ad_prime.h iad_type.h mc_lost.h ad_cone.h
lib_test.o : iad_type.h ad_globl.h iad_pub.h mc_lost.h

# version.c is generated from VERSION and VERSION_DATE in ../Makefile
version.c : ../Makefile
	@echo "generating $@ for version $(VERSION)"
	@printf '/* generated by src/Makefile from ../Makefile -- do not edit */\n' > $@
	@printf 'char *Version = "%s (%s)";\n' '$(VERSION)' '$(VERSION_DATE)' >> $@
	@printf 'char *VersionShort = "%s";\n' '$(VERSION)' >> $@

version.o : version.c version.h

clean:
	rm -f $(AD_OBJ) $(IAD_OBJ) $(UTIL_OBJ) iad_main.o
	rm -f version.o version.c ad_main.o ad_cone_test.o ad_oblique_test.o
	rm -f mc_lost_main.o ad_layers_test.o lib_test.o
	rm -f cone_test layer_test mc_test oblique_test mc_lost lib_test
	rm -f ad iad adchapter
	rm -rf $(LIBHDR_DIR)

realclean:
	make clean
	rm -f ad*.h ad*.c iad*.h iad*.c mc_lost.c mc_lost.h libiad.h
	rm -f libiad.* lib_ad* lib_iad*
	rm -f ad.idx ad.log ad.scn ad.tex ad.toc ad.pdf
	rm -f iad.idx iad.log iad.scn iad.tex iad.toc iad.pdf

tidy-src:
	@for w in $(WSRC); do \
		echo "ctangle $$w"; \
		ctangle "../$$w" || exit 1; \
	done

	rm -f iad_main.h ad_main.h iad_type.c iad.c iad_main_mus.c ad_boil.c ad.c

#	apply ./cobweb.pl ad*.c ad*.h iad*.c iad*.h lib_ad.h lib_iad.h
	@for w in $(CSRC) $(HSRC); do \
		echo "cobweb $$w"; \
		./cobweb.pl "../$$w" || exit 1; \
	done
	rm -f *.bak *.BAK

	@for w in $(CSRC) $(HSRC); do \
	    echo "adding version banner to $$w"; \
	    tmp=$$(mktemp); \
	    printf '/* Autogenerated v%s from https://github.com/scottprahl/iad */\n\n' "$(VERSION)" > "$$tmp"; \
	    cat "../$$w" >> "$$tmp"; \
	    mv "$$tmp" "../$$w"; \
	done

# 	@for file in ad*.c ad*.h iad*.c iad*.h lib_*.h; do \
# 		{ echo '/* Autogenerated v$(VERSION) from https://github.com/scottprahl/iad */\n'; cat "$$file"; } > temp && mv temp "$$file"; \
# 	done

	@for w in $(CSRC) $(HSRC) $(UTILSRC); do \
		echo "gindent $$w"; \
		gindent $(INDENT_OPT) "../$$w" || exit 1; \
	done

	rm *~
	rm -rf temp
	echo "==> tidy complete"

.PHONEY : clean realclean lib tidy

.PRECIOUS: %.c %.h
