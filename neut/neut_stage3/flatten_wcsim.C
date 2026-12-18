// flatten_wcsim.C: one WCSim output file (wcsimT, tank) -> plain TTree "wcflat" that uproot reads (Stage 3 part B,
// ../STAGE3_PLAN.md). Needs WCSim's dictionary loaded first (load_and_flatten.C), so it is not run on its own.
// One row per WCSim event:
//   run, entry (wcsimT entry), evtnum, genie_entry / dirt_entry (event header), vecrec (trigger 0), ntrig
//   tracks of trigger 0: tr_pdg, tr_flag (-1 neutrino, -2 target, else 0), tr_parent (parent PDG, 0 = primary), tr_id,
//     tr_E, tr_M, tr_P (MeV; E = sqrt(P^2 + M^2) with Geant4's mass), tr_dx/dy/dz, tr_sx/sy/sz (cm), tr_t (ns)
//   per trigger: trig_ndigi, trig_sumq, trig_time (header date = trigger time), trig_tmin, trig_tmean (digit times)
//   captures of trigger 0: cap_nucleus, cap_ngamma, cap_Egamma, cap_t
#include <cstdio>
#include <vector>
#ifdef STAGE3_COMPILE_TEST   // syntax check outside ROOT's interpreter
#include "TClonesArray.h"
#include "TFile.h"
#include "TSystem.h"
#include "TTree.h"
#include "WCSimRootEvent.hh"
#endif

void flatten_wcsim(const char *in, const char *out, int run) {
  TFile fin(in);
  TTree *t = (TTree *)fin.Get("wcsimT");
  if (!t) { printf("flatten: no wcsimT in %s\n", in); gSystem->Exit(3); }
  WCSimRootEvent *ev = new WCSimRootEvent();
  t->SetBranchAddress("wcsimrootevent", &ev);

  TFile fout(out, "RECREATE");
  TTree *o = new TTree("wcflat", "flattened WCSim tank events (Stage 3)");
  Int_t b_run = run, entry = 0, evtnum = 0, genie_entry = 0, dirt_entry = 0, vecrec = 0, ntrig = 0, ncap = 0;
  std::vector<int> pdg, flag, parent, id, tndigi, cnuc, cng;
  std::vector<float> E, M, P, dx, dy, dz, sx, sy, sz, tt, tsumq, ttime, tmin, tmean, cE, cT;
  o->Branch("run", &b_run, "run/I");
  o->Branch("entry", &entry, "entry/I");
  o->Branch("evtnum", &evtnum, "evtnum/I");
  o->Branch("genie_entry", &genie_entry, "genie_entry/I");
  o->Branch("dirt_entry", &dirt_entry, "dirt_entry/I");
  o->Branch("vecrec", &vecrec, "vecrec/I");
  o->Branch("ntrig", &ntrig, "ntrig/I");
  o->Branch("ncap", &ncap, "ncap/I");
  o->Branch("tr_pdg", &pdg);
  o->Branch("tr_flag", &flag);
  o->Branch("tr_parent", &parent);
  o->Branch("tr_id", &id);
  o->Branch("tr_E", &E);
  o->Branch("tr_M", &M);
  o->Branch("tr_P", &P);
  o->Branch("tr_dx", &dx);
  o->Branch("tr_dy", &dy);
  o->Branch("tr_dz", &dz);
  o->Branch("tr_sx", &sx);
  o->Branch("tr_sy", &sy);
  o->Branch("tr_sz", &sz);
  o->Branch("tr_t", &tt);
  o->Branch("trig_ndigi", &tndigi);
  o->Branch("trig_sumq", &tsumq);
  o->Branch("trig_time", &ttime);
  o->Branch("trig_tmin", &tmin);
  o->Branch("trig_tmean", &tmean);
  o->Branch("cap_nucleus", &cnuc);
  o->Branch("cap_ngamma", &cng);
  o->Branch("cap_Egamma", &cE);
  o->Branch("cap_t", &cT);

  const Long64_t n = t->GetEntries();
  for (Long64_t i = 0; i < n; ++i) {
    t->GetEntry(i);
    pdg.clear(); flag.clear(); parent.clear(); id.clear(); tndigi.clear(); cnuc.clear(); cng.clear();
    E.clear(); M.clear(); P.clear(); dx.clear(); dy.clear(); dz.clear(); sx.clear(); sy.clear(); sz.clear(); tt.clear();
    tsumq.clear(); ttime.clear(); tmin.clear(); tmean.clear(); cE.clear(); cT.clear();
    entry = (Int_t)i;
    ntrig = ev->GetNumberOfEvents();
    WCSimRootTrigger *tr0 = ev->GetTrigger(0);
    WCSimRootEventHeader *hdr = tr0->GetHeader();
    evtnum = hdr->GetEvtNum();
    genie_entry = hdr->GetGenieEntryNum();
    dirt_entry = hdr->GetDirtEntryNum();
    vecrec = tr0->GetVecRecNumber();
    TClonesArray *tracks = tr0->GetTracks();
    for (int k = 0; k < tr0->GetNtrack(); ++k) {
      WCSimRootTrack *trk = (WCSimRootTrack *)tracks->At(k);
      pdg.push_back(trk->GetIpnu()); flag.push_back(trk->GetFlag()); parent.push_back(trk->GetParenttype());
      id.push_back(trk->GetId()); E.push_back(trk->GetE()); M.push_back(trk->GetM()); P.push_back(trk->GetP());
      dx.push_back(trk->GetDir(0)); dy.push_back(trk->GetDir(1)); dz.push_back(trk->GetDir(2));
      sx.push_back(trk->GetStart(0)); sy.push_back(trk->GetStart(1)); sz.push_back(trk->GetStart(2));
      tt.push_back(trk->GetTime());
    }
    for (int j = 0; j < ntrig; ++j) {
      WCSimRootTrigger *trg = ev->GetTrigger(j);
      const int nd = trg->GetNcherenkovdigihits();
      float t_min = 1e30, t_sum = 0;
      TClonesArray *digits = trg->GetCherenkovDigiHits();
      for (int d = 0; digits && d < nd; ++d) {
        WCSimRootCherenkovDigiHit *h = (WCSimRootCherenkovDigiHit *)digits->At(d);
        if (h->GetT() < t_min) t_min = h->GetT();
        t_sum += h->GetT();
      }
      tndigi.push_back(nd); tsumq.push_back(trg->GetSumQ()); ttime.push_back(trg->GetHeader()->GetDate());
      tmin.push_back(nd > 0 ? t_min : -1); tmean.push_back(nd > 0 ? t_sum / nd : -1);
    }
    ncap = tr0->GetNcaptures();
    TClonesArray *caps = tr0->GetCaptures();
    for (int k = 0; caps && k < ncap; ++k) {
      WCSimRootCapture *c = (WCSimRootCapture *)caps->At(k);
      cnuc.push_back(c->GetCaptureNucleus()); cng.push_back(c->GetNGamma());
      cE.push_back(c->GetTotalGammaE()); cT.push_back(c->GetCaptureT());
    }
    o->Fill();
  }
  fout.Write();
  printf("flatten %s: %lld events -> %s\n", in, n, out);
}
