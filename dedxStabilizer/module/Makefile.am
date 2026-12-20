AUTOMAKE_OPTIONS = foreign

lib_LTLIBRARIES = \
    libdedxstab_io.la \
    libdedxstab.la

AM_CPPFLAGS = \
  -I$(includedir) \
  -I$(OFFLINE_MAIN)/include \
  -isystem$(OFFLINE_MAIN)/include \
  -isystem`root-config --incdir`

pkginclude_HEADERS = \
  DedxClusterCorr.h \
  DedxStabilizer.h \
  TrackDedxMap.h

ROOTDICTS = \
  TrackDedxMap_Dict.cc

pcmdir = $(libdir)
nobase_dist_pcm_DATA = $(ROOTDICTS:.cc=_rdict.pcm)

libdedxstab_io_la_SOURCES = \
  $(ROOTDICTS) \
  TrackDedxMap.cc

libdedxstab_io_la_LDFLAGS = \
  -L$(libdir) \
  -L$(OFFLINE_MAIN)/lib \
  -lphool

libdedxstab_la_SOURCES = \
  DedxStabilizer.cc

libdedxstab_la_LDFLAGS = \
  -L$(libdir) \
  -L$(OFFLINE_MAIN)/lib \
  -lfun4all \
  -ltrackbase_historic_io \
  -ltrackbase_historic \
  -ltrack_io \
  -ltpc \
  -lg4detectors_io

libdedxstab_la_LIBADD = \
  libdedxstab_io.la

%_Dict.cc: %.h %LinkDef.h
	rootcint -f $@ @CINTDEFS@ $(DEFAULT_INCLUDES) $(AM_CPPFLAGS) $^

%_Dict_rdict.pcm: %_Dict.cc ;

BUILT_SOURCES = testexternals.cc
noinst_PROGRAMS = testexternals
testexternals_SOURCES = testexternals.cc
testexternals_LDADD = libdedxstab.la
testexternals.cc:
	echo "//*** this is a generated file. Do not commit, do not edit" > $@
	echo "int main()" >> $@
	echo "{" >> $@
	echo "  return 0;" >> $@
	echo "}" >> $@
clean-local:
	rm -f *Dict* $(BUILT_SOURCES) *.pcm
