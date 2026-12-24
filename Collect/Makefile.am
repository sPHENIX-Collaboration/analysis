AUTOMAKE_OPTIONS = foreign

lib_LTLIBRARIES = \
    libcollect.la

AM_LDFLAGS = \
  -L$(libdir) \
  -L$(OFFLINE_MAIN)/lib

AM_CPPFLAGS = \
  -I$(includedir) \
  -I$(OFFLINE_MAIN)/include \
  -isystem`root-config --incdir`

pkginclude_HEADERS = \
  Collect.h \
  CrossingTrackLimit.h \
  TpcOnlySeedDedup.h \
  TrackVertexAssocFix.h

libcollect_la_SOURCES = \
  Collect.cc \
  CrossingTrackLimit.cc \
  TpcOnlySeedDedup.cc \
  TrackVertexAssocFix.cc

libcollect_la_LDFLAGS = \
  -L$(libdir) \
  -L$(OFFLINE_MAIN)/lib \
  -lcalo_io \
  -lffaobjects \
  -lfun4all \
  -lglobalvertex_io \
  -ltrackbase_historic_io \
  -ltrack_io \
  -lg4detectors_io \
  -lphg4hit \
  -lg4dst \
  -lg4eval \
  -ldedxstab_io


################################################
# linking tests

BUILT_SOURCES = testexternals.cc

noinst_PROGRAMS = \
  testexternals

testexternals_SOURCES = testexternals.cc
testexternals_LDADD = libcollect.la

testexternals.cc:
	echo "//*** this is a generated file. Do not commit, do not edit" > $@
	echo "int main()" >> $@
	echo "{" >> $@
	echo "  return 0;" >> $@
	echo "}" >> $@

clean-local:
	rm -f $(BUILT_SOURCES)
