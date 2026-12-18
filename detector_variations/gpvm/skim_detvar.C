// skim_detvar.C: branch skim of PhaseIITreeMaker ntuples for the NCQE detector-variation extraction
// (NCQE_Paper_Box/Working_Directory_Agent/detvar_empirical/XS_EXTRACTION_PLAN.md, PLAN.md decision D7).
//
// Keeps EVERY entry of phaseIITriggerTree and phaseIITankClusterTree, but only the branches that the v3 selection
// (NCQE_XS_analysis_v3/lib/selection.py: mc_select_file, truth_masks, cv_weight) reads. The weight universes and the
// MRD cluster tree are dropped: about 0.8 of the 11.5 MB of a full ntuple is kept.
//
//   root -l -b -q 'skim_detvar.C("inputs.txt", "skim_dir")'
//
// inputs.txt lists one ntuple path per line. Each skim is first written as <skim_dir>/<name>.tmp and renamed to
// <skim_dir>/<name> only once both trees were copied completely, so an interrupted run can simply be restarted:
// finished files are skipped, never overwritten. One line per file goes to stdout:
//   OK <input> <skim> <trigger entries> <cluster entries>  |  SKIP <skim> exists  |  FAIL <input> <reason>

#include <fstream>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

#include "TFile.h"
#include "TSystem.h"
#include "TTree.h"

namespace {

// Keep in sync with lib/selection.py (mc_select_file reads these; nothing else is needed for the extraction).
const std::vector<std::string> kTriggerBranches = {
    "trueNuIntxVtx_X", "trueNuIntxVtx_Y", "trueNuIntxVtx_Z", "trueNC", "trueQEL", "trueTargetZ", "trueFSLPdg",
    "weight_TunedCentralValue_UBGenie", "MRDhitT", "FMVhitT"};
const std::vector<std::string> kClusterBranches = {
    "eventNumber", "clusterNumber", "clusterPE", "clusterChargeBalance", "clusterHits", "bunchTimes",
    "TankMRDCoinc", "NoVeto", "recoLeastSqVtxX", "recoLeastSqVtxY", "recoLeastSqVtxZ",
    "hitX", "hitY", "hitZ", "hitPE", "hitT"};

// Copies tree `name` of `in` into `out`, with only `branches`. Returns the number of entries copied, or -1 with the
// reason in `why`.
Long64_t CopyTree(TFile& in, TFile& out, const char* name, const std::vector<std::string>& branches,
                  std::string& why) {
  // Get() returns a TObject*; dynamic_cast gives nullptr if the object is missing or is not a TTree.
  TTree* tree = dynamic_cast<TTree*>(in.Get(name));
  if (!tree) {
    why = std::string("no tree ") + name;
    return -1;
  }
  tree->SetBranchStatus("*", 0);                  // switch every branch off ...
  for (const auto& branch : branches) {           // ... then only the needed ones back on
    if (!tree->GetBranch(branch.c_str())) {       // a missing branch must stop the skim, not be silently dropped
      why = "no branch " + branch + " in " + name;
      return -1;
    }
    tree->SetBranchStatus(branch.c_str(), 1);
  }
  out.cd();                                       // the copy is created in the current directory, i.e. `out`
  // CloneTree copies only the active branches. With "fast" it copies their compressed baskets byte for byte instead
  // of decompressing and refilling them, so every value is exactly the input's (and it is quicker).
  TTree* copy = tree->CloneTree(-1, "fast");
  if (!copy || copy->GetEntries() != tree->GetEntries()) {
    why = std::string("incomplete copy of ") + name;
    return -1;
  }
  copy->Write();
  return copy->GetEntries();
}

}  // namespace

void skim_detvar(const char* list_path, const char* out_dir) {
  std::ifstream list(list_path);
  if (!list) {
    std::cout << "FAIL cannot read " << list_path << std::endl;
    gSystem->Exit(2);
  }
  gSystem->mkdir(out_dir, kTRUE);                 // kTRUE: also create missing parent folders
  int n_ok = 0, n_skip = 0, n_fail = 0;
  std::string in_path;
  while (std::getline(list, in_path)) {
    if (in_path.empty()) continue;
    const std::string final_path = std::string(out_dir) + "/" + gSystem->BaseName(in_path.c_str());
    // AccessPathName returns kFALSE when the file EXISTS (ROOT's inverted convention).
    if (!gSystem->AccessPathName(final_path.c_str())) {
      std::cout << "SKIP " << final_path << " exists" << std::endl;
      ++n_skip;
      continue;
    }
    const std::string tmp_path = final_path + ".tmp";
    std::string why;
    Long64_t n_trig = -1, n_clus = -1;
    {   // scope: both files are closed at the closing brace, before the rename below
      std::unique_ptr<TFile> in(TFile::Open(in_path.c_str(), "READ"));
      if (!in || in->IsZombie()) {
        why = "cannot open input";
      } else {
        TFile out(tmp_path.c_str(), "RECREATE");
        n_trig = CopyTree(*in, out, "phaseIITriggerTree", kTriggerBranches, why);
        if (n_trig >= 0) n_clus = CopyTree(*in, out, "phaseIITankClusterTree", kClusterBranches, why);
        out.Close();
      }
    }
    if (n_trig < 0 || n_clus < 0) {
      std::cout << "FAIL " << in_path << " " << why << std::endl;
      gSystem->Unlink(tmp_path.c_str());
      ++n_fail;
      continue;
    }
    if (gSystem->Rename(tmp_path.c_str(), final_path.c_str()) != 0) {
      std::cout << "FAIL " << in_path << " rename to " << final_path << std::endl;
      ++n_fail;
      continue;
    }
    std::cout << "OK " << in_path << " " << final_path << " " << n_trig << " " << n_clus << std::endl;
    ++n_ok;
  }
  std::cout << "DONE ok " << n_ok << " skipped " << n_skip << " failed " << n_fail << std::endl;
  if (n_fail) gSystem->Exit(1);
}
