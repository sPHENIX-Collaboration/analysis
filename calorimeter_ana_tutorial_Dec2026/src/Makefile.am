AUTOMAKE_OPTIONS = foreign

AM_CPPFLAGS = \
  -I$(includedir) \
  -isystem$(OFFLINE_MAIN)/include \
  -isystem$(ROOTSYS)/include

AM_LDFLAGS = \
  -L$(libdir) \
  -L$(OFFLINE_MAIN)/lib \
  -L$(OFFLINE_MAIN)/lib64

lib_LTLIBRARIES = \
  libcalotreemaker.la

pkginclude_HEADERS = \
  CaloTreeMaker.h

libcalotreemaker_la_SOURCES = \
  CaloTreeMaker.cc

# one library per package whose objects are read
libcalotreemaker_la_LIBADD = \
  -lcalo_io \
  -lcalotrigger \
  -lcalotrigger_io \
  -lffaobjects \
  -lffarawobjects \
  -lfun4all \
  -lglobalvertex_io \
  -ljetbase_io \
  -lmbd_io \
  -lphool \
  -lSubsysReco \
  -lzdcinfo_io \
  -lCLHEP

# checks at build time that every symbol of the library is resolved
BUILT_SOURCES = testexternals.cc

noinst_PROGRAMS = \
  testexternals

testexternals_SOURCES = testexternals.cc
testexternals_LDADD = libcalotreemaker.la

testexternals.cc:
	echo "//*** this is a generated file. Do not commit, do not edit" > $@
	echo "int main()" >> $@
	echo "{" >> $@
	echo "  return 0;" >> $@
	echo "}" >> $@

clean-local:
	rm -f $(BUILT_SOURCES)
