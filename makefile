#Makefile for GCC
#
#Tom St Denis

ifeq ($V,1)
silent=
else
silent=@
endif

#default files to install
ifndef LIBNAME
   LIBNAME=libtommath.a
endif

coverage: LIBNAME:=-Wl,--whole-archive $(LIBNAME)  -Wl,--no-whole-archive

include makefile_include.mk

%.o: %.c $(HEADERS)
ifneq ($V,1)
	@echo "   * ${CC} $@"
endif
	${silent} ${CC} -c ${LTM_CFLAGS} $< -o $@

LCOV_ARGS=--directory .

#START_INS
OBJECTS=
#END_INS

$(LIBNAME):  $(OBJECTS)
	$(AR) $(ARFLAGS) $@ $(OBJECTS)

#make a profiled library (takes a while!!!)
#
# This will build the library with profile generation
# then run the test demo and rebuild the library.
#
# So far I've seen improvements in the MP math
profiled:
	make CFLAGS="$(CFLAGS) -fprofile-arcs" timing
	./timing
	rm -f *.a *.o timing
	make CFLAGS="$(CFLAGS) -fbranch-probabilities"

#make a single object profiled library
amalgamated_timing: pre_gen
	$(CC) $(LTM_CFLAGS) -fprofile-arcs -c pre_gen/tommath_amalgam.c -o tommath_amalgam.o
	$(CC) $(LTM_CFLAGS) -DMP_VERSION=\"before\" demo/timing.c tommath_amalgam.o -lgcov -o timing

profiled_single: amalgamated_timing
	./timing
	rm -f *.o timing
	$(CC) $(LTM_CFLAGS) -fbranch-probabilities -c pre_gen/tommath_amalgam.c -o tommath_amalgam.o
	$(AR) $(ARFLAGS) $(LIBNAME) tommath_amalgam.o

install: $(LIBNAME) .install_common
	install -m 644 $(LIBNAME) $(DESTDIR)$(LIBPATH)
	install -m 644 $(HEADERS_PUB) $(DESTDIR)$(INCPATH)

uninstall:
	rm $(DESTDIR)$(LIBPATH)/$(LIBNAME)
	rm $(HEADERS_PUB:%=$(DESTDIR)$(INCPATH)/%)

DEMOS=test mtest_opponent

define DEMO_template
$(1): demo/$(1).o demo/shared.o $$(LIBNAME)
	$$(CC) $$(LTM_CFLAGS) $$(LTM_LFLAGS) $$^ -o $$@
endef

$(foreach demo, $(strip $(DEMOS)), $(eval $(call DEMO_template,$(demo))))

.PHONY: mtest
mtest:
	cd mtest ; $(CC) $(LTM_CFLAGS) -O0 mtest.c $(LTM_LFLAGS) -o mtest

timing: demo/timing.c $(LIBNAME)
	$(CC) $(LTM_CFLAGS) $^ $(LTM_LFLAGS) -o timing

tune: $(LIBNAME)
	$(MAKE) -C etc tune CFLAGS="$(LTM_CFLAGS) -I../"
	$(MAKE)

tune-valgrind: $(LIBNAME)
	$(MAKE) -C etc tune-valgrind CFLAGS="$(LTM_CFLAGS) -I../"
	$(MAKE)

etc-all: $(LIBNAME)
	$(MAKE) -C etc all CFLAGS="$(LTM_CFLAGS) -I../"
	$(MAKE)

# You have to create a file .coveralls.yml with the content "repo_token: <the token>"
# in the base folder to be able to submit to coveralls
coveralls: lcov
	coveralls-lcov

.PHONY: pre_gen cmp
pre_gen:
	mkdir -p pre_gen
	cat *mp_*.c > pre_gen/tommath_amalgam.c

cmp: profiled_single
	$(CC) $(LTM_CFLAGS) -DMP_VERSION=\"after\" demo/timing.c $(LIBNAME) -lgcov -o timing
	./timing
	$(MAKE) -C logs/ cmp

zipup:
	$(MAKE) clean
	$(MAKE) .zipup

TODAY=$(shell date -I)
.zipup: astyle new_file docs
	@# Update the index, so diff-index won't fail in case the pdf has been created.
	@#   As the pdf creation modifies the tex files, git sometimes detects the
	@#   modified files, but misses that it's put back to its original version.
	@git update-index --refresh
	@git diff-index --quiet HEAD -- || ( echo "FAILURE: uncommitted changes or not a git" && exit 1 )
	rm -rf libtommath-$(VERSION) ltm-$(VERSION).*
	@# files/dirs excluded from "git archive" are defined in .gitattributes
	git archive --format=tar --prefix=libtommath-$(VERSION)/ HEAD | tar x
	@echo 'fixme check'
	-@(find libtommath-$(VERSION)/ -type f | xargs grep 'FIXM[E]') && echo '############## BEWARE: the "fixme" marker was found !!! ##############' || true
	mkdir -p libtommath-$(VERSION)/doc
	cp doc/bn.pdf libtommath-$(VERSION)/doc/
	sed -e "s,^Version.*,Version $(VERSION)," -e "s,2003-28-02,$(TODAY)," doc/tommath.3 > libtommath-$(VERSION)/doc/tommath.3
	$(MAKE) -C libtommath-$(VERSION)/ pre_gen
	tar -c libtommath-$(VERSION)/ | xz -6e -c - > ltm-$(VERSION).tar.xz
	zip -9rq ltm-$(VERSION).zip libtommath-$(VERSION)
	cp doc/bn.pdf bn-$(VERSION).pdf
	rm -rf libtommath-$(VERSION)
	gpg -b -a ltm-$(VERSION).tar.xz
	gpg -b -a ltm-$(VERSION).zip

new_file:
	perl helper.pl --update-files

perlcritic:
	perlcritic *.pl doc/*.pl

c89:
	@echo "Applying substitutions for c89 compatibility..."
	@if grep mp_bool tommath.h > /dev/null; then echo "Already applied"; exit 1; fi
	@sed -i \
	-e '/#include <stdbool.h>/d' \
	-e 's/#include <stdint.h>/#include "tommath_c89.h"/g' \
	-e 's/#include <inttypes.h>/\/*#include <inttypes.h>*\//g' \
	-e 's/bool/mp_bool/g' \
	-e 's/true/MP_YES/g' \
	-e 's/false/MP_NO/g' \
	-e 's/UINT16_MAX/0xFFFFu/g' \
	-e 's/UINT32_MAX/0xFFFFFFFFu/g' \
	-e 's/UINT64_MAX/(mp_u64)-1/g' \
	-e 's/INT32_MAX/0x7FFFFFFF/g' \
	-e 's/INT32_MIN/(-2147483647-1)/g' \
	-e 's/INT64_MAX/(mp_i64)(((mp_u64)1<<63)-1)/g' \
	-e 's/INT64_MIN/(mp_i64)((mp_u64)1<<63)/g' \
	-e 's/uintptr_t/mp_uintptr/g' \
	-e 's/SIZE_MAX/((size_t)-1)/g' \
	-e 's/\(PRI[ioux]64\)/MP_\1/g' \
	-e 's/uint\([0-9][0-9]*\)_t/mp_u\1/g' \
	-e 's/int\([0-9][0-9]*\)_t/mp_i\1/g' \
	-e 's/__func__/MP_FUNCTION_NAME/g' \
	-e 's/set(C89 False/set(C89 True/g' \
	*.c tommath.h tommath_private.h demo/*.c demo/*.h etc/*.c CMakeLists.txt

c99:
	@echo "Applying substitutions for c99 compatibility..."
	@if ! grep mp_bool tommath.h > /dev/null; then echo "Already applied"; exit 1; fi
	@sed -i \
	-e 's/#include "tommath_c89.h"/#include <stdint.h>\n#include <stdbool.h>/g' \
	-e 's/\/\*#include <inttypes.h>\*\//#include <inttypes.h>/g' \
	-e 's/mp_bool/bool/g' \
	-e 's/MP_YES/true/g' \
	-e 's/MP_NO/false/g' \
	-e 's/false_/MP_NO_/g' \
	-e 's/0xFFFFu/UINT16_MAX/g' \
	-e 's/0xFFFFFFFFu/UINT32_MAX/g' \
	-e 's/(mp_u64)-1/UINT64_MAX/g' \
	-e 's/(-2147483647-1)/INT32_MIN/g' \
	-e 's/0x7FFFFFFF/INT32_MAX/g' \
	-e 's/(mp_i64)((mp_u64)1<<63)/INT64_MIN/g' \
	-e 's/(mp_i64)(((mp_u64)1<<63)-1)/INT64_MAX/g' \
	-e 's/mp_uintptr/uintptr_t/g' \
	-e 's/((size_t)-1)/SIZE_MAX/g' \
	-e 's/MP_\(PRI[ioux]64\)/\1/g' \
	-e 's/mp_u\([0-9][0-9]*\)/uint\1_t/g' \
	-e 's/mp_i\([0-9][0-9]*\)/int\1_t/g' \
	-e 's/MP_FUNCTION_NAME/__func__/g' \
	-e 's/set(C89 True/set(C89 False/g' \
	*.c tommath.h tommath_private.h demo/*.c demo/*.h etc/*.c CMakeLists.txt

astyle:
	@echo "   * run astyle on all sources"
	@astyle --options=astylerc --formatted $(OBJECTS:.o=.c) tommath*.h demo/*.c etc/*.c mtest/mtest.c
