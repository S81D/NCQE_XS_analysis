// load_and_flatten.C: load WCSim's ROOT library, then run flatten_wcsim.C. ROOT parses a macro's whole body before
// running it, so flatten_wcsim.C (which uses WCSim's classes) can only be parsed after the library is loaded; this
// wrapper mentions no WCSim class and hands the call over with ProcessLine once the classes exist.
//   root -l -b -q 'load_and_flatten.C("/path/libWCSimRoot.so", "/dir/of/flatten_wcsim.C", "in.root", "out.root", 3)'
void load_and_flatten(const char *lib, const char *macro_dir, const char *in, const char *out, int run) {
  if (gSystem->Load(lib) < 0) {
    printf("load_and_flatten: cannot load %s\n", lib);
    gSystem->Exit(2);
  }
  gROOT->ProcessLine(Form(".x %s/flatten_wcsim.C(\"%s\", \"%s\", %d)", macro_dir, in, out, run));
}
