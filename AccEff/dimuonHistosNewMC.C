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
// Duplicate handling for O2rtdilmtreegen
// ---------------------------------------------------------------
// fMcDecision bits follow cfgBarrelMCGenSignals of the train, e.g.
//   "nonPromptJpsi"            -> 1 = non-prompt J/psi
//   "promptJpsi,nonPromptJpsi" -> 1 = prompt, 2 = non-prompt J/psi
// Selection on fMcDecision: see parseMcValues / mcValues argument below.
//
// The mini tree writes one row PER MATCHED SIGNAL; with overlapping signals
// the same J/psi appears in consecutive rows. isDuplicateRow() skips them.
struct PrevRow {
  bool valid = false;
  uint32_t mcDecision = 0;
  float pt = 0, eta = 0, phi = 0;
};

bool isDuplicateRow(PrevRow &prev)
{
  bool dup = prev.valid && prev.mcDecision == fMcDecision &&
             prev.pt == fPtMC1 && prev.eta == fEtaMC1 && prev.phi == fPhiMC1;
  prev.valid = true;
  prev.mcDecision = fMcDecision;
  prev.pt = fPtMC1; prev.eta = fEtaMC1; prev.phi = fPhiMC1;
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
// Function: Fill single histogram vs. rapidity
// ---------------------------------------------------------------
void tree2RapidityHist(const std::string &inputName, const std::string &TreeName,
                       double ptCut, TH1D *hRapidity,
                       const std::set<unsigned int> &mcAccepted = {})
{
  std::vector<std::string> InputFileNames;
  readList(inputName, InputFileNames);

  TChain *theTree = new TChain(TreeName.c_str(), "");
  getTChain(theTree, InputFileNames, TreeName);
  initOniaTree(theTree, TreeName);
  iniBranch(theTree, TreeName);

  extern float fPtMC1, fPhiMC1, fEtaMC1;

  Long64_t nentries = theTree->GetEntries();
  std::cout << "[INFO] Processing " << nentries << " entries for rapidity histogram" << std::endl;

  PrevRow prev;
  Long64_t nDuplicates = 0;
  for (Long64_t jentry = 0; jentry < nentries; jentry++) {
    theTree->GetEntry(jentry);
    if (isDuplicateRow(prev)) { nDuplicates++; continue; }
    ROOT::Math::PtEtaPhiMVector v1(fPtMC1, fEtaMC1, fPhiMC1, 3.096916);
    auto rap = -v1.Rapidity();

      if (passMcDecision(mcAccepted) && rap > 2.5 && rap < 3.6) {
            hRapidity->Fill(rap);
      }
  }
  std::cout << "[INFO] Skipped " << nDuplicates << " duplicate rows (one row per matched MC signal)" << std::endl;
  delete theTree;
}

// ---------------------------------------------------------------
// Function: Fill single histogram vs. pT
// ---------------------------------------------------------------
void tree2PtHist(const std::string &inputName, const std::string &TreeName,
                 double ptCut, TH1D *hPt,
                 const std::set<unsigned int> &mcAccepted = {})
{
  std::vector<std::string> InputFileNames;
  readList(inputName, InputFileNames);

  TChain *theTree = new TChain(TreeName.c_str(), "");
  getTChain(theTree, InputFileNames, TreeName);
  initOniaTree(theTree, TreeName);
  iniBranch(theTree, TreeName);

  extern float fPtMC1, fPhiMC1, fEtaMC1;

  Long64_t nentries = theTree->GetEntries();
  std::cout << "[INFO] Processing " << nentries << " entries for pT histogram" << std::endl;

  PrevRow prev;
  Long64_t nDuplicates = 0;
  for (Long64_t jentry = 0; jentry < nentries; jentry++) {
    theTree->GetEntry(jentry);
    if (isDuplicateRow(prev)) { nDuplicates++; continue; }
    ROOT::Math::PtEtaPhiMVector v1(fPtMC1, fEtaMC1, fPhiMC1, 3.096916);
    auto rap = -v1.Rapidity();

      if (passMcDecision(mcAccepted) && rap > 2.5 && rap < 3.6) {
            hPt->Fill(fPtMC1);
      }
  }
  std::cout << "[INFO] Skipped " << nDuplicates << " duplicate rows (one row per matched MC signal)" << std::endl;
  delete theTree;
}

// ---------------------------------------------------------------
// Function: Plot invariant mass distribution and save PNG
// ---------------------------------------------------------------
void plotInvariantMass(const std::string &inputName, const std::string &TreeName,
                       double ptCut, const std::string &outTag = "")
{
  std::vector<std::string> InputFileNames;
  readList(inputName, InputFileNames);

  TChain *theTree = new TChain(TreeName.c_str(), "");
  getTChain(theTree, InputFileNames, TreeName);
  initOniaTree(theTree, TreeName);
  iniBranch(theTree, TreeName);

  extern float fPtMC1, fPhiMC1, fEtaMC1;

  TH1D *hMass = new TH1D("hMass", "Invariant mass distribution;M_{#mu#mu} (GeV/c^{2});Counts", 60, 2.5, 4.0);

  Long64_t nentries = theTree->GetEntries();
  std::cout << "[INFO] Processing " << nentries << " entries for mass distribution" << std::endl;

  for (Long64_t jentry = 0; jentry < nentries; jentry++) {
    theTree->GetEntry(jentry);
    ROOT::Math::PtEtaPhiMVector v1(fPtMC1, fEtaMC1, fPhiMC1, 3.096916);
    auto mass = v1.M();
      if (fMcDecision) {
            hMass->Fill(fMass);
      }
  }

  // Draw and save to PNG
  TCanvas *c1 = new TCanvas("c1", "Invariant Mass", 800, 600);
  hMass->SetLineColor(kBlue + 1);
  hMass->SetLineWidth(2);
  hMass->Draw();
  c1->SaveAs(("InvariantMassMC" + outTag + ".png").c_str());
  std::cout << "[INFO] Invariant mass distribution saved as InvariantMassMC" << outTag << ".png" << std::endl;

  delete c1;
  delete hMass;
  delete theTree;
}

// ---------------------------------------------------------------
// Main wrapper — runs everything
// ---------------------------------------------------------------
void dimuonHistosNewMC(const char *inputFileList = "filelist.txt",
                  const char *TreeName = "O2rtdilmtreegen",
                  double ptCut = 0.0,
                  const char *outTag = "",   // e.g. "_pO_nonprompt" -> PtHistogramMC_pO_nonprompt.root
                  const char *mcValues = "") // accepted fMcDecision values, e.g. "1"; "" = all
{
  std::set<unsigned int> mcAccepted = parseMcValues(mcValues);
  std::cout << "[INFO] Accepted fMcDecision values: " << (mcAccepted.empty() ? "all" : mcValues) << std::endl;

  std::cout << "===================================================" << std::endl;
  std::cout << " Running dimuon histogram production " << std::endl;
  std::cout << "===================================================" << std::endl;

  // Define rapidity and pT binning
  const int nBinsY = 8;
  const int nBinspT = 5;
  double rapEdges[nBinsY+1] = {2.5, 2.625, 2.75, 2.875, 3.0, 3.125, 3.25, 3.425, 3.6};
  double ptEdges[nBinspT+1]  = {0, 1, 2, 4, 6, 12};

  TH1D *hRapidity = new TH1D("hRapidity", "Dimuon counts vs. rapidity;Rapidity y;Counts", nBinsY, rapEdges);
  TH1D *hPt       = new TH1D("hPt", "Dimuon counts vs. p_{T};p_{T} (GeV/c);Counts", nBinspT, ptEdges);
  hPt->Sumw2();
hRapidity->Sumw2();

  // Fill histograms
  tree2RapidityHist(inputFileList, TreeName, ptCut, hRapidity, mcAccepted);
  tree2PtHist(inputFileList, TreeName, ptCut, hPt, mcAccepted);
  plotInvariantMass(inputFileList, TreeName, ptCut, outTag);

  // Save the two histograms into separate ROOT files
  std::string rapFileName = std::string("RapidityHistogramMC") + outTag + ".root";
  std::string ptFileName  = std::string("PtHistogramMC") + outTag + ".root";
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

