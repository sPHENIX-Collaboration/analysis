// HeavyFlavorCharm trk.C: loads the libraries that a macro reading the vertex map and the event header of a track DST needs, then compiles the macro
// or loads its compiled library and runs one call.
//   root -l -b -q 'trk.C("dvtxcnt.C+", "")'                              compile
//   root -l -b -q 'trk.C("dvtxcnt_C.so", "dvtxcnt(\"<list>\")")'         load and run
void trk(const char* what, const char* call) {
  TString inc = gSystem->Getenv("OFFLINE_MAIN"); inc += "/include"; gSystem->SetIncludePath(Form("-I%s -I$ROOTSYS/include", inc.Data()));
  for (const char* l : {"libtrackbase_historic_io.so", "libglobalvertex_io.so", "libffaobjects.so"}) gSystem->Load(l);
  TString w = what; if (w.EndsWith("+")) gROOT->ProcessLine(Form(".L %s", what)); else gSystem->Load(what);
  if (call[0]) gROOT->ProcessLine(call); }
