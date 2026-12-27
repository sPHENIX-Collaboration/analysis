AUTOMAKE_OPTIONS = foreign

AM_CPPFLAGS = \
  -I$(includedir) \
  -isystem$(OFFLINE_MAIN)/include \
  -isystem$(ROOTSYS)/include

AM_LDFLAGS = \
  -L$(libdir) \
  -L$(OFFLINE_MAIN)/lib \
  -L$(OFFLINE_MAIN)/lib64 \
  -L$(ROOTSYS)/lib

pkginclude_HEADERS = \
  NSiSeedTable.h \
  SiSeedCount.h

lib_LTLIBRARIES = \
  libNSiSeedTable.la

libNSiSeedTable_la_SOURCES = \
  NSiSeedTable.cc

libNSiSeedTable_la_LIBADD = \
  -lphool \
  -lSubsysReco \
  -lffaobjects \
  -ltrackbase_historic_io \
  -lglobalvertex_io \
  -lphg4hit \
  -lEG
