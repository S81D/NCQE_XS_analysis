"""Per-run config script (mcprod toolchain.config_hook) for Stage 4 of NEUT-Toolanalysis (../STAGE4_PLAN.md).

Runs inside configfiles/NCQE_XS_reco/ of the production ToolAnalysis build (NC_CC_Nov_6_2025, configs = tag
ncqe-mc-production-2026-10) with the run number as argument, and turns the production NCQE toolchain into its CV-only
variant for NEUT events, which GENIE cannot reweight:
  LoadWCSimConfig         exactly as production's config_GENIE.py (md5 de2552ec) writes it
  PhaseIITreeMakerConfig  as production, except Reweight_fill 0 (no weight branches)
  ToolsConfig             production's, with LoadReweightGenieEvent -> LoadGenieEvent (same 96 truth Store keys; only
                          xsec_weights is dropped) and ReweightFlux removed; every other tool and config unchanged
Stops (exit 2) unless ToolsConfig is byte-identical to production's, so it never edits a different toolchain.
Python 2/3 compatible: the toolanalysis image's python3 version is not known here.
"""
import hashlib
import sys

PRODUCTION_TOOLSCONFIG_MD5 = "b63676552db71118ea4355a38ef7d0a4"   # gpvm build = tag a0ac6bf2 (checked 2026-12-02)
LOADER_OLD = "myLoadReweightGenieEvent LoadReweightGenieEvent configfiles/NCQE_XS_reco/LoadReweightGenieEventConfig"
LOADER_NEW = "myLoadGenieEvent LoadGenieEvent configfiles/NCQE_XS_reco/LoadGenieEventConfig"
FLUX = "myReweightFlux ReweightFlux configfiles/NCQE_XS_reco/ReweightFluxConfig"

run = sys.argv[1]


def LoadWCSim(run):
    lines = ["verbose 1", "InputFile wcsim_" + run + ".root", "",
             "WCSimVersion 3", "HistoricTriggeroffset 0", "UseDigitSmearedTime 0",
             "LappdNumStrips 56", "LappdStripLength 100", "LappdStripSeparation 10",
             "PMTMask ./configfiles/LoadWCSim/DeadPMTIDs_p2v7.txt",
             "ChankeyToPMTIDMap ./configfiles/LoadWCSim/Chankey_WCSimID_v7.txt",
             "ChankeyToMRDIDMap ./configfiles/LoadWCSim/MRD_Chankey_WCSimID.dat",
             "ChankeyToFMVIDMap ./configfiles/LoadWCSim/FMV_Chankey_WCSimID.dat"]
    with open("LoadWCSimConfig", "w") as f:
        f.write("\n".join(lines) + "\n")


def PhaseIITreeMaker():
    lines = ["verbose 0", "OutputFile tree.root", "TankClusterProcessing 1", "MRDClusterProcessing 1",
             "TriggerProcessing 1", "TankHitInfo_fill 1", "MRDHitInfo_fill 1", "MRDReco_fill 1", "SiPMPulseInfo_fill 0",
             "fillCleanEventsOnly 0", "MCTruth_fill 1", "Reco_fill 1", "TankReco_fill 0", "RecoDebug_fill 0",
             "muonTruthRecoDiff_fill 0", "IsData 0", "ApplyDeadMask 1", "IntGen 1",
             "Reweight_fill 0",                       # production: 1. NEUT events carry no GENIE weights
             "PMTWaveformSim 1", "HasBNBtimingMC 1", "VertexLeastSquares 1"]
    with open("PhaseIITreeMakerConfig", "w") as f:
        f.write("\n".join(lines))                    # production writes no newline after the last line


def ToolsConfig():
    with open("ToolsConfig", "rb") as f:
        raw = f.read()
    md5 = hashlib.md5(raw).hexdigest()
    if md5 != PRODUCTION_TOOLSCONFIG_MD5:
        sys.stderr.write("config_GENIE_NC_CV.py: ToolsConfig md5 %s is not production's %s; not editing it\n"
                         % (md5, PRODUCTION_TOOLSCONFIG_MD5))
        sys.exit(2)
    lines = raw.decode().split("\n")
    n_loader = sum(1 for l in lines if l.strip() == LOADER_OLD)
    n_flux = sum(1 for l in lines if l.strip() == FLUX)
    if n_loader != 1 or n_flux != 1:
        sys.stderr.write("config_GENIE_NC_CV.py: expected one loader and one ReweightFlux line, found %d and %d\n"
                         % (n_loader, n_flux))
        sys.exit(2)
    out = [LOADER_NEW if l.strip() == LOADER_OLD else l for l in lines if l.strip() != FLUX]
    with open("ToolsConfig", "w") as f:
        f.write("\n".join(out))
    print("config_GENIE_NC_CV.py: ToolsConfig %s -> CV variant (LoadGenieEvent, no ReweightFlux)" % md5)


def main(run):
    ToolsConfig()
    LoadWCSim(run)
    PhaseIITreeMaker()


main(run)
