// check_si_info.C: bookkeeping check of one SI x ndraw file written by neut_ghep_si (subset-identity, --ndraw N).
// Passes when:
//   - neutrun says mode subset-identity, ndraw N, written = selected x N;
//   - gtree has as many entries as neutinfo has rows, and every row is written (subset_entry = row index);
//   - rows come in blocks of N copies of one GENIE entry: draw = 0..N-1, weight = 1/N, generator 0 (GENIE);
//   - GENIE entries increase strictly from block to block (each carrier event once).
// The record contents are checked separately by neut_ghep --mode compare (each output entry against its carrier).
//   root -l -b -q 'check_si_info.C("gntp.10.ghep.root", 40)'
// Prints "check_si_info: OK ..." or "check_si_info: FAIL ..." and exits with status 0 or 2.
void check_si_info(const char *path, int ndraw) {
  TFile f(path);
  TTree *info = (TTree *)f.Get("neutinfo");
  TTree *run = (TTree *)f.Get("neutrun");
  TTree *gtree = (TTree *)f.Get("gtree");
  if (!info || !run || !gtree) { printf("check_si_info: FAIL %s: missing neutinfo, neutrun or gtree\n", path); gSystem->Exit(2); }
  std::string *mode = nullptr;
  Long64_t run_ndraw = -1, selected = -1, written = -1;
  run->SetBranchAddress("mode", &mode);
  run->SetBranchAddress("ndraw", &run_ndraw);
  run->SetBranchAddress("selected", &selected);
  run->SetBranchAddress("written", &written);
  run->GetEntry(0);
  long problems = 0;
  auto fail = [&](const std::string &what) { if (problems < 10) printf("check_si_info: %s\n", what.c_str()); ++problems; };
  if (*mode != "subset-identity") fail("neutrun mode is " + *mode);
  if (run_ndraw != ndraw) fail("neutrun ndraw " + std::to_string(run_ndraw) + " != " + std::to_string(ndraw));
  if (written != selected * ndraw) fail("written " + std::to_string(written) + " != selected x ndraw");
  if (gtree->GetEntries() != info->GetEntries() || info->GetEntries() != written) fail("gtree / neutinfo / written differ");
  Int_t genie_entry = -1, draw = -1, subset_entry = -1, generator = -1;
  Double_t weight = -1;
  info->SetBranchAddress("genie_entry", &genie_entry);
  info->SetBranchAddress("draw", &draw);
  info->SetBranchAddress("subset_entry", &subset_entry);
  info->SetBranchAddress("generator", &generator);
  info->SetBranchAddress("weight", &weight);
  Int_t block_entry = -1, last_block_entry = -1;
  for (Long64_t i = 0; i < info->GetEntries(); ++i) {
    info->GetEntry(i);
    const std::string at = "row " + std::to_string(i) + ": ";
    if (subset_entry != i) fail(at + "subset_entry " + std::to_string(subset_entry));
    if (draw != i % ndraw) fail(at + "draw " + std::to_string(draw));
    if (std::abs(weight - 1.0 / ndraw) > 1e-15) fail(at + "weight " + std::to_string(weight));
    if (generator != 0) fail(at + "generator " + std::to_string(generator));
    if (draw == 0) {
      if (genie_entry <= last_block_entry) fail(at + "GENIE entries not increasing");
      block_entry = last_block_entry = genie_entry;
    } else if (genie_entry != block_entry) {
      fail(at + "GENIE entry changes inside a block");
    }
  }
  printf("check_si_info: %s %s: %lld rows = %lld GENIE events x %d copies\n", problems ? "FAIL" : "OK", path,
         info->GetEntries(), selected, ndraw);
  gSystem->Exit(problems ? 2 : 0);
}
