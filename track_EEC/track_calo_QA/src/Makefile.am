AUTOMAKE_OPTIONS = foreign

AM_CPPFLAGS = \
  -isystem$(includedir) \
  -isystem$(OFFLINE_MAIN)/include \
  -isystem$(ROOTSYS)/include \
  -isystem$(OPT_SPHENIX)/include

AM_LDFLAGS = \
  -L$(libdir) \
  -L$(OFFLINE_MAIN)/lib \
  -L$(OFFLINE_MAIN)/lib64

pkginclude_HEADERS = \
  trackCaloQA.h \
  trackJetEEC.h \
  trackCaloEventDisplay.h

lib_LTLIBRARIES = \
  libTrackCaloQA.la

libTrackCaloQA_la_SOURCES = \
  trackCaloQA.cc \
  trackJetEEC.cc \
  trackCaloEventDisplay.cc

libTrackCaloQA_la_LIBADD = \
  -L$(libdir) \
  -L$(OFFLINE_MAIN)/lib \
  -lphool \
  -lSubsysReco \
  -lfun4all \
  -ljetbase_io \
  -lglobalvertex_io \
  -ltrack_io \
  -ltrackbase_historic_io \
  -ltrackbase_historic \
  -lmbd_io \
  -lffarawobjects \
  -lpdbcalBase \
  -lcalo_io \
  -lffaobjects \
  -ltrack \
  -ltpc \
  -lphg4hit \
  -lfastjet \
  -lg4detectors_io \
  -lmetadata \
  -lphhepmc_io \
  -lHepMC


BUILT_SOURCES = testexternals.cc

noinst_PROGRAMS = \
  testexternals

testexternals_SOURCES = testexternals.cc
testexternals_LDADD   = libTrackCaloQA.la

testexternals.cc:
	echo "//*** this is a generated file. Do not commit, do not edit" > $@
	echo "int main()" >> $@
	echo "{" >> $@
	echo "  return 0;" >> $@
	echo "}" >> $@

clean-local:
	rm -f $(BUILT_SOURCES)
