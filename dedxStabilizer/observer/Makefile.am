AUTOMAKE_OPTIONS = foreign

lib_LTLIBRARIES = \
    libdedxobs.la

AM_CPPFLAGS = \
  -I$(includedir) \
  -I$(OFFLINE_MAIN)/include \
  -isystem$(OFFLINE_MAIN)/include \
  -isystem`root-config --incdir`

pkginclude_HEADERS = \
  DedxObserver.h

libdedxobs_la_SOURCES = \
  DedxObserver.cc

libdedxobs_la_LDFLAGS = \
  -L$(libdir) \
  -L$(OFFLINE_MAIN)/lib \
  -lfun4all \
  -lffaobjects \
  -ltrackbase_historic_io \
  -ltrackbase_historic \
  -ltrack_io \
  -ltrack \
  -lg4detectors_io \
  -ltpc

BUILT_SOURCES = testexternals.cc
noinst_PROGRAMS = testexternals
testexternals_SOURCES = testexternals.cc
testexternals_LDADD = libdedxobs.la
testexternals.cc:
	echo "//*** this is a generated file. Do not commit, do not edit" > $@
	echo "int main()" >> $@
	echo "{" >> $@
	echo "  return 0;" >> $@
	echo "}" >> $@
clean-local:
	rm -f $(BUILT_SOURCES)
