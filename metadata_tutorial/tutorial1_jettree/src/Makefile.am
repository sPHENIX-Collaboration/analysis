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
  JetMetaTest.h

lib_LTLIBRARIES = \
  libjetmetatest.la

libjetmetatest_la_SOURCES = \
  JetMetaTest.cc

# the module itself needs no -lmetadata: MetaDataTreeWriter is added in the macro.
# (Only if you call MetaDataTree::Make() yourself in End() do you add -lmetadata here.)
libjetmetatest_la_LIBADD = \
  -lfun4all \
  -ljetbase \
  -lphool \
  -lSubsysReco

BUILT_SOURCES = testexternals.cc

noinst_PROGRAMS = \
  testexternals

testexternals_SOURCES = testexternals.cc
testexternals_LDADD = libjetmetatest.la

testexternals.cc:
	echo "//*** this is a generated file. Do not commit, do not edit" > $@
	echo "int main()" >> $@
	echo "{" >> $@
	echo "  return 0;" >> $@
	echo "}" >> $@

clean-local:
	rm -f $(BUILT_SOURCES)
