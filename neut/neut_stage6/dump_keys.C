// dump_keys.C: the splice keys of one converted file (neut_ghep neutinfo): "subset_entry genie_entry" per written
// event. The GHEP subset entry = WCSim entry = ntuple mcEntryNumber (Stages 3-4), so these few kB are all the splice
// needs from the GHEP files (which stay on dCache).
//   root -l -b -q 'dump_keys.C("gntp.10.ghep.root", "R3_10.txt")'
void dump_keys(const char *in, const char *out) {
  TFile f(in);
  TTree *t = (TTree *)f.Get("neutinfo");
  if (!t) { printf("dump_keys: no neutinfo in %s\n", in); gSystem->Exit(3); }
  Int_t subset = -1, genie = -1;
  t->SetBranchAddress("subset_entry", &subset);
  t->SetBranchAddress("genie_entry", &genie);
  FILE *o = fopen(out, "w");
  fprintf(o, "subset_entry genie_entry\n");
  Long64_t n = 0;
  for (Long64_t i = 0; i < t->GetEntries(); ++i) {
    t->GetEntry(i);
    if (subset >= 0) { fprintf(o, "%d %d\n", subset, genie); ++n; }
  }
  fclose(o);
  printf("dump_keys: %lld written events -> %s\n", n, out);
}
