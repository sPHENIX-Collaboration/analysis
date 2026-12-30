AUTOMAKE_OPTIONS = foreign

lib_LTLIBRARIES = \
    libcentralityskimmer.la

AM_LDFLAGS = \
  -L$(libdir) \
  -L$(OFFLINE_MAIN)/lib

AM_CPPFLAGS = \
  -I$(includedir) \
  -I$(OFFLINE_MAIN)/include \
  -isystem`root-config --incdir`

pkginclude_HEADERS = \
  CentralitySkimmer.h

libcentralityskimmer_la_SOURCES = \
  CentralitySkimmer.cc

libcentralityskimmer_la_LDFLAGS = \
  -L$(libdir) \
  -L$(OFFLINE_MAIN)/lib \
  -lcalo_io \
  -lcalotrigger_io \
  -lcentrality_io \
  -lepd_io \
  -lffaobjects \
  -lffarawobjects \
  -lfun4all \
  -lmbd_io \
  -lzdcinfo_io

################################################
# linking tests

BUILT_SOURCES = testexternals.cc

noinst_PROGRAMS = \
  testexternals

testexternals_SOURCES = testexternals.cc
testexternals_LDADD = libcentralityskimmer.la

testexternals.cc:
	echo "//*** this is a generated file. Do not commit, do not edit" > $@
	echo "int main()" >> $@
	echo "{" >> $@
	echo "  return 0;" >> $@
	echo "}" >> $@

clean-local:
	rm -f $(BUILT_SOURCES)
