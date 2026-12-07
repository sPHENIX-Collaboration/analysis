AUTOMAKE_OPTIONS = foreign

AM_CPPFLAGS = \
  -I$(includedir) \
  -isystem$(OFFLINE_MAIN)/include \
  -isystem$(ROOTSYS)/include

AM_LDFLAGS = \
  -L$(libdir) \
  -L$(OFFLINE_MAIN)/lib \
  -L$(OFFLINE_MAIN)/lib64

pkginclude_HEADERS = \
  BCODuplicateRemover.h

lib_LTLIBRARIES = \
  libBCODuplicateRemover.la

libBCODuplicateRemover_la_SOURCES = \
  BCODuplicateRemover.cc

libBCODuplicateRemover_la_LIBADD = \
  -lphool \
  -lSubsysReco \
  -lfun4all \
  -lffarawobjects \
  -ltrack_io \
  -ltrackbase_historic_io

BUILT_SOURCES = testexternals.cc

noinst_PROGRAMS = \
  testexternals

testexternals_SOURCES = testexternals.cc
testexternals_LDADD   = libBCODuplicateRemover.la

testexternals.cc:
	echo "//*** this is a generated file. Do not commit, do not edit" > $@
	echo "int main()" >> $@
	echo "{" >> $@
	echo "  return 0;" >> $@
	echo "}" >> $@

clean-local:
	rm -f $(BUILT_SOURCES)
