// ================================================================
//  dimuonHistos.C
//  Standalone ROOT macro to produce histograms of dimuon counts
//  as a function of rapidity and pT, plus a single invariant mass
//  distribution saved as a PNG image.
//
//  Rapidity bins: 2.5–3, 3–3.5, 3.5–4
//  pT bins:       0–2, 2–5, 5–8, 8–20
//
//  Usage:
//  root -l -b -q 'dimuonHistos.C("filelist.txt","OniaTree")'
// ================================================================

#include "TFile.h"
#include "TChain.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TMath.h"
#include "TLorentzVector.h"
#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <set>
#include <sstream>
#include "initOniaTree.C"

// ---------------------------------------------------------------
// Utility: read list of ROOT files
// ---------------------------------------------------------------
void readList(const std::string &filename, std::vector<std::string> &dataMap) {
  std::ifstream inputFile(filename);
  if (!inputFile.is_open()) {
    std::cerr << "[ERROR] Cannot open file list: " << filename << std::endl;
    return;
  }
  std::string line;
  while (std::getline(inputFile, line)) {
    if (!line.empty()) dataMap.push_back(line);
  }
  inputFile.close();
}

// ---------------------------------------------------------------
// Duplicate handling for O2rtdilmtreerec
// ---------------------------------------------------------------
// fMcDecision bits follow cfgBarrelMCRecSignals of the train, e.g.
//   "mumuFromJpsi,mumuFromNonPromptJpsi,mumuFromNonPromptPsi2S"
//   -> bit 0 (1) = J/psi (prompt or non-prompt), bit 1 (2) = non-prompt J/psi,
//      bit 2 (4) = non-prompt psi(2S)
//   -> non-prompt J/psi = 3, prompt J/psi = 1, non-prompt psi(2S) = 4
// Selection on fMcDecision: see parseMcValues / mcValues argument below.
//
// The mini tree writes one row PER MATCHED SIGNAL, so a non-prompt J/psi
// (matching signals 0 and 1) appears twice in consecutive rows.
// isDuplicateRow() skips a row identical to the previous one.
struct PrevRow {
  bool valid = false;
  uint32_t mcDecision = 0;
  float mass = 0, pt = 0, eta = 0, phi = 0, pt1 = 0, pt2 = 0;
};

bool isDuplicateRow(PrevRow &prev)
{
  bool dup = prev.valid && prev.mcDecision == fMcDecision &&
             prev.mass == fMass && prev.pt == fPt && prev.eta == fEta &&
             prev.phi == fPhi && prev.pt1 == fPt1 && prev.pt2 == fPt2;
  prev.valid = true;
  prev.mcDecision = fMcDecision;
  prev.mass = fMass; prev.pt = fPt; prev.eta = fEta; prev.phi = fPhi;
  prev.pt1 = fPt1; prev.pt2 = fPt2;
  return dup;
}

// ---------------------------------------------------------------
// fMcDecision selection: comma-separated list of ACCEPTED values,
// e.g. "3" or "1,3". Empty string = no selection (accept everything).
// ---------------------------------------------------------------
std::set<unsigned int> parseMcValues(const std::string &str)
{
  std::set<unsigned int> vals;
  std::stringstream ss(str);
  std::string item;
  while (std::getline(ss, item, ',')) {
    item.erase(0, item.find_first_not_of(" \t"));
    item.erase(item.find_last_not_of(" \t") + 1);
    if (!item.empty()) vals.insert(static_cast<unsigned int>(std::stoul(item)));
  }
  return vals;
}

bool passMcDecision(const std::set<unsigned int> &accepted)
{
  return accepted.empty() || accepted.count(fMcDecision) > 0;
}

// ---------------------------------------------------------------
void tree2RapidityHist(const std::string &inputName, const std::string &TreeName,
                       double ptCut, TH1D *hRapidity, bool excludeAmbig = false,
                       const std::set<unsigned int> &mcAccepted = {})
{
  std::vector<std::string> InputFileNames;
  readList(inputName, InputFileNames);

  TChain *theTree = new TChain(TreeName.c_str(), "");
  getTChain(theTree, InputFileNames, TreeName);
  initOniaTree(theTree, TreeName);
  iniBranch(theTree, TreeName);

  extern float fEta1, fEta2, fEta, fPt1, fPt2, fPt, fMass;
  extern int fIsAmbig1, fIsAmbig2, fSign;

  Long64_t nentries = theTree->GetEntries();
  std::cout << "[INFO] Processing " << nentries << " entries for rapidity histogram" << std::endl;

  PrevRow prev;
  Long64_t nDuplicates = 0;
  for (Long64_t jentry = 0; jentry < nentries; jentry++) {
    theTree->GetEntry(jentry);
    if (isDuplicateRow(prev)) { nDuplicates++; continue; }

    if (fEta1 < -2.5 && fEta1 > -3.6 && fEta2 < -2.5 && fEta2 > -3.6) {
      if (fPt1 > ptCut && fPt2 > ptCut && passMcDecision(mcAccepted)) {
        if (fSign == 0) {
          double rap = -ROOT::Math::log(
              (ROOT::Math::sqrt(fMass * fMass + fPt * fPt * ROOT::Math::cosh(fEta) * ROOT::Math::cosh(fEta))
               + fPt * ROOT::Math::sinh(fEta)) /
              (ROOT::Math::sqrt(fMass * fMass + fPt * fPt)));
          if (rap > 2.5 && rap < 3.6){
            hRapidity->Fill(rap);
	  }
        }
      }
    }
  }
  std::cout << "[INFO] Skipped " << nDuplicates << " duplicate rows (one row per matched MC signal)" << std::endl;
  delete theTree;
}


// Function: Fill single histogram vs. pT
// ---------------------------------------------------------------
void tree2PtHist(const std::string &inputName, const std::string &TreeName,
                 double ptCut, TH1D *hPt, bool excludeAmbig = false,
                 const std::set<unsigned int> &mcAccepted = {})
{
  std::vector<std::string> InputFileNames;
  readList(inputName, InputFileNames);

  TChain *theTree = new TChain(TreeName.c_str(), "");
  getTChain(theTree, InputFileNames, TreeName);
  initOniaTree(theTree, TreeName);
  iniBranch(theTree, TreeName);

  extern float fEta1, fEta2, fPt1, fPt2, fPt;
//  extern int fIsAmbig1, fIsAmbig2, fSign;

  Long64_t nentries = theTree->GetEntries();
  std::cout << "[INFO] Processing " << nentries << " entries for pT histogram" << std::endl;

  PrevRow prev;
  Long64_t nDuplicates = 0;
  for (Long64_t jentry = 0; jentry < nentries; jentry++) {
    theTree->GetEntry(jentry);
    if (isDuplicateRow(prev)) { nDuplicates++; continue; }

    if (fEta1 < -2.5 && fEta1 > -3.6 && fEta2 < -2.5 && fEta2 > -3.6) {
      if (fPt1 > ptCut && fPt2 > ptCut && passMcDecision(mcAccepted)) {
        if (fSign == 0) {
          double rap = -ROOT::Math::log(
              (ROOT::Math::sqrt(fMass * fMass + fPt * fPt * ROOT::Math::cosh(fEta) * ROOT::Math::cosh(fEta))
               + fPt * ROOT::Math::sinh(fEta)) /
              (ROOT::Math::sqrt(fMass * fMass + fPt * fPt)));
          if (rap > 2.5 && rap < 3.6){
            hPt->Fill(fPt);
	}
	}
      }
    }
  }
  std::cout << "[INFO] Skipped " << nDuplicates << " duplicate rows (one row per matched MC signal)" << std::endl;
  delete theTree;
}

// ---------------------------------------------------------------
// Main wrapper — runs everything
// ---------------------------------------------------------------
void dimuonHistosNew(const char *inputFileList = "filelist.txt",
//                  const char *TreeName = "O2rtdimuonall",
                  const char *TreeName = "O2rtdilmtreerec",
                  double ptCut = 0.0,
                  const char *outTag = "",   // e.g. "_pO_nonprompt" -> PtHistogram_pO_nonprompt.root
                  const char *mcValues = "") // accepted fMcDecision values, e.g. "3"; "" = all
{
  std::set<unsigned int> mcAccepted = parseMcValues(mcValues);
  std::cout << "[INFO] Accepted fMcDecision values: " << (mcAccepted.empty() ? "all" : mcValues) << std::endl;

  std::cout << "===================================================" << std::endl;
  std::cout << " Running dimuon histogram production " << std::endl;
  std::cout << "===================================================" << std::endl;

  bool excludeAmbig = false;
//  bool excludeAmbig = true;

  const int nBinsY = 8;
  const int nBinspT = 5;
  double rapEdges[nBinsY+1] = {2.5, 2.625, 2.75, 2.875, 3.0, 3.125, 3.25, 3.425, 3.6};
  double ptEdges[nBinspT+1]  = {0, 1, 2, 4, 6, 12};
//  double ptEdges[5]  = {0, 2, 5, 8, 20};

  TH1D *hRapidity = new TH1D("hRapidity", "Dimuon counts vs. rapidity;Rapidity y;Counts", nBinsY, rapEdges);
  TH1D *hPt       = new TH1D("hPt", "Dimuon counts vs. p_{T};p_{T} (GeV/c);Counts", nBinspT, ptEdges);
  hPt->Sumw2();
hRapidity->Sumw2();

  // Fill histograms
  tree2RapidityHist(inputFileList, TreeName, ptCut, hRapidity, excludeAmbig, mcAccepted);
  tree2PtHist(inputFileList, TreeName, ptCut, hPt, excludeAmbig, mcAccepted);

  std::string rapFileName = std::string("RapidityHistogram") + outTag + ".root";
  std::string ptFileName  = std::string("PtHistogram") + outTag + ".root";

  // Save the two histograms into separate ROOT files
  TFile *fRap = new TFile(rapFileName.c_str(), "RECREATE");
  hRapidity->Write();
  fRap->Close();

  TFile *fPt = new TFile(ptFileName.c_str(), "RECREATE");
  hPt->Write();
  fPt->Close();

  std::cout << "[INFO] " << rapFileName << " and " << ptFileName << " created." << std::endl;

  delete hRapidity;
  delete hPt;

  std::cout << "===================================================" << std::endl;
  std::cout << " All outputs created successfully!" << std::endl;
  std::cout << "===================================================" << std::endl;
}

