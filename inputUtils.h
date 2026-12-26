#include <TROOT.h>
#include <TChain.h>
#include <TFile.h>
#include <TKey.h>
#include <TTree.h>
#include <TSystem.h>
#include <TClass.h>
#include "TStyle.h"

#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include "TMath.h"
#include <TH2.h>
#include <TH1.h>
#include <TCanvas.h>
#include <TLatex.h>
#include <TLine.h>
#include <array>
#include <sstream>
#include <iomanip>

#include "RooCategory.h"
#include "RooNumIntConfig.h"
#include "RooPlotable.h"
#include "RooRealVar.h"
#include "RooDataSet.h"
#include "RooWorkspace.h"
#include "RooCBShape.h"

// ---------------------------------------------------------------------------------------------
// tau_z units. The derived tables store fTauz in ns. The whole analysis (dataset, fits, plots,
// input files) uses mm: tau_z [mm] = c * tau_z [ns], with c = 299.792458 mm/ns.
// The conversion is done once, when the dataset is filled (createDataset).
// ---------------------------------------------------------------------------------------------
const double kTauzNsToMm = 299.792458;              // speed of light in mm/ns
const double kTauzDatasetMax = 0.07 * kTauzNsToMm;  // dataset booked in +-20.99 mm (was +-0.07 ns)
const double kTauzQAMax = 0.02 * kTauzNsToMm;       // QA histograms +-5.996 mm (was +-0.02 ns)
// Mass: the dataset is booked wider than the fit range, so the fit range can be varied per case
// (column 'mass' in the mass input file, e.g. 2.3-3.9; used for the mass-range systematic).
const double kMassDatasetMin = 2.2;
const double kMassDatasetMax = 4.2;
const double kMassFitMinDefault = 2.4;  // nominal fit range if the input file has no 'mass' column
const double kMassFitMaxDefault = 4.0;
#include "RooAddPdf.h"
#include "RooChebychev.h"
#include "RooGaussian.h"
#include "RooExtendPdf.h"
#include "RooAddPdf.h"
#include "RooPlot.h"
#include "RooFitResult.h"
#include "RooStats/SPlot.h"

#include "RooExtCBShape.h"
#include "TSystem.h"
extern TSystem *gSystem;

using namespace std;
using namespace  RooFit;

TChain* getInputTree(string inputTreeFile, string treeName);
void findAndAddTrees(TDirectory* dir, const std::string& treeName, TChain* chain, const std::string& fileName);
std::array<RooDataSet*, 4> createDataset(bool ispO = true, bool isMC=false, const char *methodName = "sPlot");
double getMax(RooHist* hist);
void fixPullStyle(RooPlot* pullFrame); //move from here maybe
bool parseFile(string FileName, vector< map<string, string> >& data);
bool parseString(string input, string delimiter, vector<double>& output);
bool readFile(string FileName, vector< vector<string> >& content, const int nCol=-1, int nRow=-1);
bool setParameters(map<string, string> row, struct KinCuts& cut, map<string, string>& parIni);
bool addParameters(string InputFile,  vector< struct KinCuts >& cutVector, vector< map<string, string> >&  parIniVector);


struct MatchingPtBin {
  double ptMin;
  double ptMax;
  double maxChi2Match1;
  double maxChi2Match2;
};

struct AssociationHistograms {
  TH1D* mass[3] = {nullptr, nullptr, nullptr};
  TH1D* tauz[3] = {nullptr, nullptr, nullptr};
};

struct PtBinHistograms {
  AssociationHistograms matching;
  AssociationHistograms vertex;
};

static const char* associationLabels[3] = {
  "true - true",
  "true - fake / fake - true",
  "fake - fake"
};

static const int associationColors[3] = {
  kRed,
  kGreen + 1,
  kBlue
};

// Configure pT bins and matching chi2 cuts here.
// Structure: {ptMin, ptMax, muon1 max matching chi2, muon2 max matching chi2}
std::vector<MatchingPtBin> getMatchingPtBins() {
  return {
    {0.0,  1.0, 25.0, 25.0},
    {1.0,  2.0, 25.0, 25.0},
    {2.0,  4.0, 35.0, 35.0},
    {4.0,  6.0, 40.0, 40.0},
    {6.0, 12.0, 50.0, 50.0}
  };
}

int getAssociationCategory(bool firstTrue, bool secondTrue) {
  if (firstTrue && secondTrue) return 0;
  if (firstTrue != secondTrue) return 1;
  return 2;
}

int getVertexCategory(int first, int second) {
  if ((first != 0 && first != 1) || (second != 0 && second != 1)) return -1;

  return getAssociationCategory(first == 1, second == 1);
}

void fillAssociationHistograms(AssociationHistograms& hist, int category, double mass, double tauz) {
  if (category < 0 || category > 2) return;

  hist.mass[category]->Fill(mass);
  hist.tauz[category]->Fill(tauz);
}

void drawAssociationPlot(
  TH1D* const hist[3],
  const TString& title,
  const TString& xTitle,
  const TString& outputFile,
  const TString& cutDescription
) {
  TString canvasName = Form("c_%s", outputFile.Data());
  canvasName.ReplaceAll("/", "_");
  canvasName.ReplaceAll(".", "_");

  TCanvas* canvas = new TCanvas(canvasName, title, 850, 650);
  canvas->cd();

  gPad->SetLogy();
  gPad->SetTopMargin(0.16);
  gPad->SetRightMargin(0.05);
  gPad->SetLeftMargin(0.12);
  gPad->SetBottomMargin(0.12);

  // Determine the y-axis range from the actual histogram contents.
  double maxEntries = 0.0;

  for (int i = 0; i < 3; ++i) {
    if (hist[i]) maxEntries = std::max(maxEntries, hist[i]->GetMaximum());
  }

  // Avoid an invalid logarithmic range for empty histograms.
  double yMin = 0.5;
  double yMax = (maxEntries > 0.0) ? maxEntries * 5.0 : 5.0;

  // Ensure a sensible minimum range for very low-statistics histograms.
  yMax = std::max(yMax, 2.0);

  TLegend* legend = new TLegend(0.59, 0.68, 0.89, 0.84);
  legend->SetBorderSize(0);
  legend->SetFillStyle(0);
  legend->SetTextSize(0.033);

  for (int i = 0; i < 3; ++i) {
    hist[i]->SetTitle("");
    hist[i]->SetStats(0);
    hist[i]->SetLineColor(associationColors[i]);
    hist[i]->SetLineWidth(2);
    hist[i]->GetXaxis()->SetTitle(xTitle);
    hist[i]->GetYaxis()->SetTitle("entries");
    hist[i]->GetXaxis()->SetTitleSize(0.045);
    hist[i]->GetYaxis()->SetTitleSize(0.045);
    hist[i]->GetXaxis()->SetLabelSize(0.04);
    hist[i]->GetYaxis()->SetLabelSize(0.04);
    hist[i]->SetMinimum(yMin);
    hist[i]->SetMaximum(yMax);

    if (i == 0) hist[i]->Draw("hist");
    else hist[i]->Draw("same hist");

    legend->AddEntry(hist[i], associationLabels[i], "l");
  }

  legend->Draw();

  // Display the pT bin and matching cuts on the plot.
  TLatex annotation;
  annotation.SetNDC();
  annotation.SetTextFont(42);
  annotation.SetTextSize(0.032);
  annotation.DrawLatex(0.13, 0.94, cutDescription);

  canvas->SaveAs(outputFile);

  delete legend;
  delete canvas;
}

void createPtBinHistograms(
  const std::vector<MatchingPtBin>& bins,
  std::vector<PtBinHistograms>& histograms
) {
  histograms.resize(bins.size());

  for (size_t i = 0; i < bins.size(); ++i) {
    const auto& bin = bins[i];

    TString label = Form("pt_%g_%g", bin.ptMin, bin.ptMax);
    label.ReplaceAll(".", "p");

    for (int category = 0; category < 3; ++category) {
      histograms[i].matching.mass[category] = new TH1D(
        Form("hMatchingMass_%s_%d", label.Data(), category), "", 100, 2.4, 4.0
      );

      histograms[i].matching.tauz[category] = new TH1D(
        Form("hMatchingTauz_%s_%d", label.Data(), category), "", 100, -kTauzQAMax, kTauzQAMax
      );

      histograms[i].vertex.mass[category] = new TH1D(
        Form("hVertexMass_%s_%d", label.Data(), category), "", 100, 2.4, 4.0
      );

      histograms[i].vertex.tauz[category] = new TH1D(
        Form("hVertexTauz_%s_%d", label.Data(), category), "", 100, -kTauzQAMax, kTauzQAMax
      );
    }
  }
}

void savePtBinHistograms(
  const std::vector<MatchingPtBin>& bins,
  const std::vector<PtBinHistograms>& histograms,
  bool ispO
) {
  TString system = ispO ? "pO" : "OO";
  TString outputDir = Form("output/MC_matching_%s", system.Data());
  gSystem->mkdir(outputDir, true);

  for (size_t i = 0; i < bins.size(); ++i) {
    const auto& bin = bins[i];
    const auto& h = histograms[i];

    TString label = Form("pt_%g_%g", bin.ptMin, bin.ptMax);
    label.ReplaceAll(".", "p");

    TString suffix = Form("%s_%s", system.Data(), label.Data());

    // The same matching cuts are applied to both matching and vertex QA.
    TString cutDescription = Form(
      "%.1f < p_{T} < %.1f GeV/c,  #chi^{2}_{match,1} < %.1f,  #chi^{2}_{match,2} < %.1f",
      bin.ptMin, bin.ptMax, bin.maxChi2Match1, bin.maxChi2Match2
    );

    drawAssociationPlot(
      h.matching.mass,
      Form("MFT-MCH matching, %s", suffix.Data()),
      "mass [GeV/c^{2}]",
      Form("%s/mass_matching_%s.pdf", outputDir.Data(), suffix.Data()),
      cutDescription
    );

    drawAssociationPlot(
      h.matching.tauz,
      Form("MFT-MCH matching, %s", suffix.Data()),
      "#tau_{z} [mm]",
      Form("%s/tauz_matching_%s.pdf", outputDir.Data(), suffix.Data()),
      cutDescription
    );

    drawAssociationPlot(
      h.vertex.mass,
      Form("Vertex association, %s", suffix.Data()),
      "mass [GeV/c^{2}]",
      Form("%s/mass_vertexAssoc_%s.pdf", outputDir.Data(), suffix.Data()),
      cutDescription
    );

    drawAssociationPlot(
      h.vertex.tauz,
      Form("Vertex association, %s", suffix.Data()),
      "#tau_{z} [mm]",
      Form("%s/tauz_vertexAssoc_%s.pdf", outputDir.Data(), suffix.Data()),
      cutDescription
    );

    cout << "[MC] pT " << bin.ptMin << "-" << bin.ptMax
         << " GeV/c: matching chi2 cuts = "
         << bin.maxChi2Match1 << ", " << bin.maxChi2Match2 << endl;
  }
}


std::array<RooDataSet*, 4> createDataset(bool ispO, bool isMC, const char *methodName) {
  bool doSplot = strcmp(methodName, "sPlot") == 0;
  bool doSideBands = strcmp(methodName, "sideBands") == 0;

  TChain* fChain = getInputTree(
    Form("inputFiles/input_%s_%s.txt", isMC ? "MC" : "data", ispO ? "pO" : "OO"),
    "O2rtdimuonall"
  );

  if (!fChain || fChain->GetEntries() == 0) {
    std::cerr << "[ERROR] Input chain is empty." << std::endl;
    return {nullptr, nullptr, nullptr, nullptr};
  }

  // Enable only the branches required by this analysis.
  fChain->SetBranchStatus("*", 0);

  const char* commonBranches[] = {
    "fMass", "fPt", "fEta", "fEta1", "fEta2", "fPhi", "fSign",
    "fChi2pca", "fTauz", "fTauzErr", "fIsAmbig1", "fIsAmbig2",
    "fChi2MatchMCHMFT1", "fChi2MatchMCHMFT2"
  };

  for (const char* branch : commonBranches) fChain->SetBranchStatus(branch, 1);

  if (isMC) {
    fChain->SetBranchStatus("fMcDecision", 1);
    fChain->SetBranchStatus("fMcMask1", 1);
    fChain->SetBranchStatus("fMcMask2", 1);
    fChain->SetBranchStatus("fIsCorrectAssoc1", 1);
    fChain->SetBranchStatus("fIsCorrectAssoc2", 1);
  }

  Float_t fMass = 0, fPt = 0, fEta = 0, fEta1 = 0, fEta2 = 0, fPhi = 0;
  Int_t fSign = 0, fIsAmbig1 = 0, fIsAmbig2 = 0;
  Float_t fChi2pca = 0, fTauz = 0, fTauzErr = 0;
  Float_t fChi2MatchMCHMFT1 = 0, fChi2MatchMCHMFT2 = 0;

  uint32_t fMcDecision = 0;
  UShort_t fMcMask1 = 0, fMcMask2 = 0;
  Bool_t fIsCorrectAssoc1 = false, fIsCorrectAssoc2 = false;

  fChain->SetBranchAddress("fMass", &fMass);
  fChain->SetBranchAddress("fPt", &fPt);
  fChain->SetBranchAddress("fEta", &fEta);
  fChain->SetBranchAddress("fEta1", &fEta1);
  fChain->SetBranchAddress("fEta2", &fEta2);
  fChain->SetBranchAddress("fPhi", &fPhi);
  fChain->SetBranchAddress("fSign", &fSign);
  fChain->SetBranchAddress("fChi2pca", &fChi2pca);
  fChain->SetBranchAddress("fTauz", &fTauz);
  fChain->SetBranchAddress("fTauzErr", &fTauzErr);
  fChain->SetBranchAddress("fIsAmbig1", &fIsAmbig1);
  fChain->SetBranchAddress("fIsAmbig2", &fIsAmbig2);
  fChain->SetBranchAddress("fChi2MatchMCHMFT1", &fChi2MatchMCHMFT1);
  fChain->SetBranchAddress("fChi2MatchMCHMFT2", &fChi2MatchMCHMFT2);

  if (isMC) {
    fChain->SetBranchAddress("fMcDecision", &fMcDecision);
    fChain->SetBranchAddress("fMcMask1", &fMcMask1);
    fChain->SetBranchAddress("fMcMask2", &fMcMask2);
    fChain->SetBranchAddress("fIsCorrectAssoc1", &fIsCorrectAssoc1);
    fChain->SetBranchAddress("fIsCorrectAssoc2", &fIsCorrectAssoc2);
  }

  RooRealVar* mass = new RooRealVar("mass", "Mass_{#mu^{+}#mu^{-}}", kMassDatasetMin, kMassDatasetMax, "GeV/c^{2}");
  RooRealVar* pt = new RooRealVar("pt", "p_{T, #mu^{+}#mu^{-}}", 0, 20, "GeV/c");
  RooRealVar* y = new RooRealVar("y", "y_{#mu^{+}#mu^{-}}", -5, -2);
  RooRealVar* sign = new RooRealVar("sign", "dimuon sign", -3, 3);
  RooRealVar* tauz = new RooRealVar("tauz", "#tau_{z,#mu^{+}#mu^{-}}", -kTauzDatasetMax, kTauzDatasetMax, "mm");
  RooRealVar* chi2_1 = new RooRealVar("chi2_1", "#chi^{2}_{1, #mu^{+}#mu^{-}}", 0, 1000);
  RooRealVar* chi2_2 = new RooRealVar("chi2_2", "#chi^{2}_{2, #mu^{+}#mu^{-}}", 0, 1000);

  RooArgSet* varSet = new RooArgSet(*mass, *pt, *y, *sign, *tauz, *chi2_1, *chi2_2);
  RooDataSet* data = new RooDataSet("data", "data for dimuon pairs", *varSet);

  RooRealVar* massPeak = new RooRealVar("massPeak", "Mass_{#mu^{+}#mu^{-}} peak", 2.0, 4.5, "GeV/c^{2}");
  RooRealVar* massSB = new RooRealVar("massSB", "Mass_{#mu^{+}#mu^{-}} sidebands", 2.0, 4.5, "GeV/c^{2}");

  RooArgSet* sidebandVarSet = new RooArgSet(*massSB, *pt, *y, *sign, *tauz, *chi2_1, *chi2_2);
  RooDataSet* dataPeak = new RooDataSet("dataPeak", "peak region", *sidebandVarSet);
  RooDataSet* dataSidebandLow = new RooDataSet("dataSidebandLow", "low mass sideband", *sidebandVarSet);
  RooDataSet* dataSidebandHigh = new RooDataSet("dataSidebandHigh", "high mass sideband", *sidebandVarSet);

  // Initialise the MC matching and vertex-association studies.
  std::vector<MatchingPtBin> ptBins;
  std::vector<PtBinHistograms> ptHistograms;

  // Additional histograms requiring BOTH true matching AND true vertex association.
  std::vector<TH1D*> jointTrueMass;
  std::vector<TH1D*> jointTrueTauz;

  if (isMC) {
    ptBins = getMatchingPtBins();

    if (ptBins.empty()) {
      std::cerr << "[ERROR] No pT bins configured." << std::endl;
      return {data, dataPeak, dataSidebandLow, dataSidebandHigh};
    }

    for (size_t i = 0; i < ptBins.size(); ++i) {
      if (ptBins[i].ptMin >= ptBins[i].ptMax) {
        std::cerr << "[ERROR] Invalid pT bin " << i << std::endl;
        return {data, dataPeak, dataSidebandLow, dataSidebandHigh};
      }

      if (i > 0 && ptBins[i].ptMin < ptBins[i - 1].ptMax) {
        std::cerr << "[ERROR] Overlapping pT bins: " << i - 1 << " and " << i << std::endl;
        return {data, dataPeak, dataSidebandLow, dataSidebandHigh};
      }
    }

    createPtBinHistograms(ptBins, ptHistograms);

    jointTrueMass.resize(ptBins.size(), nullptr);
    jointTrueTauz.resize(ptBins.size(), nullptr);

    for (size_t i = 0; i < ptBins.size(); ++i) {
      const auto& bin = ptBins[i];

      TString label = Form("pt_%g_%g", bin.ptMin, bin.ptMax);
      label.ReplaceAll(".", "p");

      jointTrueMass[i] = new TH1D(
        Form("hJointTrueMass_%s", label.Data()),
        "",
        100, 2.4, 4.0
      );

      jointTrueTauz[i] = new TH1D(
        Form("hJointTrueTauz_%s", label.Data()),
        "",
        100, -kTauzQAMax, kTauzQAMax
      );
    }
  }

  Long64_t nEntries = fChain->GetEntries();

  Long64_t nInvalidVertexAssociation = 0;
  Long64_t nOutsidePtBins = 0;
  Long64_t nPassedPtAndMatchCuts = 0;
  Long64_t nJointTrueMatchingAndAssociation = 0;

  for (Long64_t nEv = 0; nEv < nEntries; ++nEv) {
    if (nEv % 100000 == 0) {
      cout << "Processing event " << nEv << "/" << nEntries << endl;
    }

    fChain->GetEntry(nEv);
    fTauz *= kTauzNsToMm; // ns -> mm. Everything below (cuts, QA histograms, dataset) uses mm.

    double mt = TMath::Sqrt(
      fMass * fMass + fPt * fPt * TMath::CosH(fEta) * TMath::CosH(fEta)
    );

    double rap = TMath::Log(
      (mt + fPt * TMath::SinH(fEta)) /
      TMath::Sqrt(fMass * fMass + fPt * fPt)
    );

    // Common event selection.
    if (fMass < 2.0 || fMass > 4.5) continue;
    if (fTauz < -kTauzDatasetMax || fTauz > kTauzDatasetMax) continue;
    if (fEta1 < -3.6 || fEta1 > -2.5) continue;
    if (fEta2 < -3.6 || fEta2 > -2.5) continue;
    if (fIsAmbig1 || fIsAmbig2) continue;

    // MC matching and vertex-association studies.
    // These pT-dependent matching cuts affect ONLY the QA histograms.
    if (isMC) {
      // Preserve the original MC dataset selection.
      // McDecision overview:
      // np pO --> 0 = bkg | 1 = J/psi | 2 = psi(2S)
      // prompt pO --> 0 gives bkg + psi(2S)
      // np OO --> 0 = bkg | 3 = J/psi | 4 = psi(2S)
      // prompt OO --> 0 gives bkg + psi(2S)
      if (fMcDecision == 0 || fMcDecision == 2 || fMcDecision == 4) continue; // works for np pO

      int ptBinIndex = -1;

      for (size_t i = 0; i < ptBins.size(); ++i) {
        bool isLastBin = (i == ptBins.size() - 1);

        bool inPtBin = fPt >= ptBins[i].ptMin &&
                      (fPt < ptBins[i].ptMax ||
                       (isLastBin && fPt <= ptBins[i].ptMax));

        if (inPtBin) {
          ptBinIndex = static_cast<int>(i);
          break;
        }
      }

      if (ptBinIndex < 0) {
        ++nOutsidePtBins;
      } else {
        const auto& bin = ptBins[ptBinIndex];

        bool passesMatchingCuts =
          fChi2MatchMCHMFT1 <= bin.maxChi2Match1 &&
          fChi2MatchMCHMFT2 <= bin.maxChi2Match2;

        if (passesMatchingCuts) {
          ++nPassedPtAndMatchCuts;

          // MFT-MCH matching:
          // fMcMask == 0 means true; nonzero means fake.
          bool firstMatchTrue = (fMcMask1 == 0);
          bool secondMatchTrue = (fMcMask2 == 0);

          int matchingCategory = getAssociationCategory(
            firstMatchTrue,
            secondMatchTrue
          );

          fillAssociationHistograms(
            ptHistograms[ptBinIndex].matching,
            matchingCategory,
            fMass,
            fTauz
          );

          // Vertex association:
          // fIsCorrectAssoc == 1 means correct; 0 means incorrect.
          bool firstAssociationTrue = (fIsCorrectAssoc1 == 1);
          bool secondAssociationTrue = (fIsCorrectAssoc2 == 1);

          int vertexCategory = getVertexCategory(
            fIsCorrectAssoc1,
            fIsCorrectAssoc2
          );

          if (vertexCategory >= 0) {
            fillAssociationHistograms(
              ptHistograms[ptBinIndex].vertex,
              vertexCategory,
              fMass,
              fTauz
            );

            // Additional selection:
            // BOTH muons have true MFT-MCH matching AND correct vertex association.
            bool bothMatchesTrue = firstMatchTrue && secondMatchTrue;
            bool bothAssociationsTrue = firstAssociationTrue && secondAssociationTrue;

            if (bothMatchesTrue && bothAssociationsTrue) {
              jointTrueMass[ptBinIndex]->Fill(fMass);
              jointTrueTauz[ptBinIndex]->Fill(fTauz);
              ++nJointTrueMatchingAndAssociation;
            }
          } else {
            ++nInvalidVertexAssociation;
          }
        }
      }
    }

    // Preserve the original matching chi2 selection for the RooFit dataset.
    // This applies to both data and MC.
    if (fChi2MatchMCHMFT1 > 500 || fChi2MatchMCHMFT2 > 500) continue;

    pt->setVal(fPt);
    y->setVal(rap);
    sign->setVal(fSign);
    tauz->setVal(fTauz);
    chi2_1->setVal(fChi2MatchMCHMFT1);
    chi2_2->setVal(fChi2MatchMCHMFT2);

    if (fMass >= kMassDatasetMin && fMass <= kMassDatasetMax) {  // each fit cuts to its own mass range
      mass->setVal(fMass);
      data->add(*varSet);
    }

    if (fMass >= 2.9 && fMass <= 3.2) {
      massPeak->setVal(fMass);
      dataPeak->add(*sidebandVarSet);
    } else if (fMass >= 2.4 && fMass < 2.8) {
      massSB->setVal(fMass);
      dataSidebandLow->add(*sidebandVarSet);
    } else if (fMass > 3.4 && fMass <= 4.0) {
      massSB->setVal(fMass);
      dataSidebandHigh->add(*sidebandVarSet);
    }
  }

  if (doSideBands) {
    cout << endl;
    cout << "Sideband datasets created:" << endl;
    cout << "  Peak : " << dataPeak->numEntries() << " events (2.9 < m < 3.2 GeV/c^2)" << endl;
    cout << "  Low  : " << dataSidebandLow->numEntries() << " events (2.4 < m < 2.8 GeV/c^2)" << endl;
    cout << "  High : " << dataSidebandHigh->numEntries() << " events (3.4 < m < 4.0 GeV/c^2)" << endl;
  }

  cout << "Main dataset:" << endl;
  cout << "  Full mass region: " << data->numEntries() << " events (" << kMassDatasetMin << " < m < " << kMassDatasetMax << " GeV/c^2)" << endl;

  if (isMC) {
    cout << endl;
    cout << "[MC matching / vertex-association QA]" << endl;
    cout << "  Events outside configured pT bins: " << nOutsidePtBins << endl;
    cout << "  Events passing pT and matching chi2 cuts: " << nPassedPtAndMatchCuts << endl;
    cout << "  Events with invalid vertex-association values: " << nInvalidVertexAssociation << endl;
    cout << "  Events with BOTH true matching and true vertex association: "
         << nJointTrueMatchingAndAssociation << endl;

    // Save the original three-category matching and vertex-association plots.
    savePtBinHistograms(ptBins, ptHistograms, ispO);

    // Save the additional joint true-matching + true-association plots.
    TString system = ispO ? "pO" : "OO";
    TString outputDir = Form("output/MC_matching_%s", system.Data());
    gSystem->mkdir(outputDir, true);

    for (size_t i = 0; i < ptBins.size(); ++i) {
      const auto& bin = ptBins[i];

      TString label = Form("pt_%g_%g", bin.ptMin, bin.ptMax);
      label.ReplaceAll(".", "p");

      TString suffix = Form("%s_%s", system.Data(), label.Data());

      TString cutDescription = Form(
        "%.1f < p_{T} < %.1f GeV/c,  #chi^{2}_{match,1} < %.1f,  #chi^{2}_{match,2} < %.1f",
        bin.ptMin, bin.ptMax, bin.maxChi2Match1, bin.maxChi2Match2
      );

      // Draw a single histogram with an automatically determined y-axis range.
      auto drawJointTruePlot = [&](TH1D* hist, const TString& title,
                                   const TString& xTitle, const TString& outputFile) {
        TString canvasName = Form("c_joint_%s", outputFile.Data());
        canvasName.ReplaceAll("/", "_");
        canvasName.ReplaceAll(".", "_");

        TCanvas* canvas = new TCanvas(canvasName, title, 850, 650);
        canvas->cd();

        gPad->SetLogy();
        gPad->SetTopMargin(0.16);
        gPad->SetRightMargin(0.05);
        gPad->SetLeftMargin(0.12);
        gPad->SetBottomMargin(0.12);

        double maxEntries = hist->GetMaximum();
        double yMin = 0.5;
        double yMax = (maxEntries > 0.0) ? maxEntries * 5.0 : 5.0;
        yMax = std::max(yMax, 2.0);

        hist->SetTitle("");
        hist->SetStats(0);
        hist->SetLineColor(kBlack);
        hist->SetLineWidth(2);
        hist->GetXaxis()->SetTitle(xTitle);
        hist->GetYaxis()->SetTitle("entries");
        hist->GetXaxis()->SetTitleSize(0.045);
        hist->GetYaxis()->SetTitleSize(0.045);
        hist->GetXaxis()->SetLabelSize(0.04);
        hist->GetYaxis()->SetLabelSize(0.04);
        hist->SetMinimum(yMin);
        hist->SetMaximum(yMax);
        hist->Draw("hist");

        TLatex annotation;
        annotation.SetNDC();
        annotation.SetTextFont(42);
        annotation.SetTextSize(0.032);
        annotation.DrawLatex(0.13, 0.94, cutDescription);

        TLatex selectionLabel;
        selectionLabel.SetNDC();
        selectionLabel.SetTextFont(42);
        selectionLabel.SetTextSize(0.035);
        selectionLabel.DrawLatex(
          0.55, 0.84,
          "Both muons: true matching + true association"
        );

        canvas->SaveAs(outputFile);
        delete canvas;
      };

      drawJointTruePlot(
        jointTrueMass[i],
        Form("True matching and association, %s", suffix.Data()),
        "mass [GeV/c^{2}]",
        Form("%s/mass_trueMatching_trueAssociation_%s.pdf",
             outputDir.Data(), suffix.Data())
      );

      drawJointTruePlot(
        jointTrueTauz[i],
        Form("True matching and association, %s", suffix.Data()),
        "#tau_{z} [mm]",
        Form("%s/tauz_trueMatching_trueAssociation_%s.pdf",
             outputDir.Data(), suffix.Data())
      );
    }
  }

  return {data, dataPeak, dataSidebandLow, dataSidebandHigh};
}

TChain* getInputTree(string inputTreeFile, string treeName){
  std::ifstream infile(inputTreeFile);
  std::string line;
  std::vector<std::string> rootFiles;
  
  while (std::getline(infile, line)) {
    if (!line.empty()) rootFiles.push_back(line);
  }
  
  if (rootFiles.empty()) {
    std::cerr << "No input ROOT files found in "<< inputTreeFile << std::endl;
  }
  
  TChain* mergedChain = new TChain(treeName.c_str());

  for (const auto& file : rootFiles) {
    TFile* f = TFile::Open(file.c_str());
    if (!f || f->IsZombie()) {
      std::cerr << "Failed to open: " << file << std::endl;
      continue;
    }
    findAndAddTrees(f, treeName.c_str(), mergedChain, file);
    f->Close();
  }
  std::cout << "Total entries in merged chain: " << mergedChain->GetEntries() << std::endl;
  return mergedChain;
}

void findAndAddTrees(TDirectory* dir, const std::string& treeName, TChain* chain, const std::string& fileName) {
    TIter nextKey(dir->GetListOfKeys());
    TKey* key;

    while ((key = (TKey*)nextKey())) {
        TObject* obj = key->ReadObj();

        if (obj->InheritsFrom(TDirectory::Class())) {
            findAndAddTrees((TDirectory*)obj, treeName, chain, fileName); // Recurse into subdirectories
        }
        else if (obj->InheritsFrom(TTree::Class())) {
            TTree* tree = (TTree*)obj;
            std::string fullPath = std::string(dir->GetPath()) + "/" + tree->GetName();

            if (treeName.empty() || tree->GetName() == treeName) {
                std::string fullTreePath = fileName + "/" + fullPath.substr(fullPath.find(':') + 2);
                chain->Add(fullTreePath.c_str());
                std::cout << "Added tree: " << fullTreePath << std::endl;
            }
        }
    }
}



typedef struct StartEnd {
  int Start, End;
} StartEnd;

typedef struct MinMax {
  double Min, Max;
} MinMax;

typedef struct KinCuts {
  StartEnd cent;
  MinMax pt;
  MinMax rap;
  MinMax chi2;
  MinMax mass;  // mass fit range (GeV/c^2)
} KinCuts;

bool isEqualKinCuts(struct KinCuts cutA, struct KinCuts cutB, bool ispO) {
  bool cond = true;
  if (!ispO) {
    cond = cond && (cutA.cent.Start    == cutB.cent.Start);
    cond = cond && (cutA.cent.End      == cutB.cent.End);
  }
  cond = cond && (cutA.pt.Min    == cutB.pt.Min);
  cond = cond && (cutA.pt.Max      == cutB.pt.Max);

  cond = cond && (cutA.rap.Min    == cutB.rap.Min);
  cond = cond && (cutA.rap.Max      == cutB.rap.Max);
  
  cond = cond && (cutA.chi2.Min    == cutB.chi2.Min);
  cond = cond && (cutA.chi2.Max      == cutB.chi2.Max);

  return cond;
    
}

std::vector<std::string> splitString(const std::string& str, char delimiter) {
    std::vector<std::string> result;
    std::stringstream ss(str);
    std::string token;
    while (std::getline(ss, token, delimiter)) {
        result.push_back(token);
    }
    return result;
}

std::string removeSurroundingBrackets(const std::string& str) {
    if (str.size() >= 2 && str.front() == '[' && str.back() == ']') {
        return str.substr(1, str.size() - 2);
    }
    return str;
}

bool addParameters(string InputFile,  vector< struct KinCuts >& cutVector, vector< map<string, string> >&  parIniVector)
{
  vector< map<string, string> >  data;
  if(!parseFile(InputFile, data)) { return false; }
  
    for(vector< map<string, string> >::iterator row=data.begin(); row!=data.end(); ++row) {
      struct KinCuts cut; map<string, string> parIni;
      if(!setParameters(*row, cut, parIni)) { return false; }
      cutVector.push_back(cut);  parIniVector.push_back(parIni);
    }
  return true;
};

bool setParameters(map<string, string> row, struct KinCuts& cut, map<string, string>& parIni)
{
  cut.pt.Min = 0.;
  cut.pt.Max = 150.;

  cut.rap.Min = -10.;
  cut.rap.Max = 10.;

  cut.chi2.Min = 0.;
  cut.chi2.Max = 150.;

  cut.cent.Start = 0;
  cut.cent.End = 100;

  cut.mass.Min = kMassFitMinDefault;
  cut.mass.Max = kMassFitMaxDefault;
  
  // set parameters from file
  for(map<string, string>::iterator col=row.begin(); col!=row.end(); ++col) {

    string label = col->first;
    if (label=="pt") {
      if (col->second=="" || col->second.find("-")==std::string::npos) {
        cout << "[ERROR] Input column 'pt' has invalid value: " << col->second << endl; return false;
      }  
      std::vector<double> v; 
      if(!parseString(col->second, "-", v)) { return false; }
      if (v.size()!=2) {
        cout << "[ERROR] Input column 'pt' has incorrect number of values, it should have 2 values but has: " << v.size() << endl; return false;
      }  
      cut.pt.Min = v.at(0); 
      cut.pt.Max = v.at(1);
    } 
    else if (label=="y") {
      if (col->second=="" || col->second.find("-")==std::string::npos) {
        cout << "[ERROR] Input column 'y' has invalid value: " << col->second << endl; return false;
      }  
      std::vector<double> v; 
      if(!parseString(col->second, "-", v)) { return false; }
      if (v.size()!=2) {
        cout << "[ERROR] Input column 'y' has incorrect number of values, it should have 2 values but has: " << v.size() << endl; return false;
      }  
      cut.rap.Min = v.at(0); 
      cut.rap.Max = v.at(1);
    } 
    else if (label=="chi2"){
      if (col->second=="" || col->second.find("-")==std::string::npos) {
        cout << "[ERROR] Input column 'chi2' has invalid value: " << col->second << endl; return false;
      }
      std::vector<double> v; 
      if(!parseString(col->second, "-", v)) { return false; }
      if (v.size()!=2) {
        cout << "[ERROR] Input column 'chi2' has incorrect number of values, it should have 2 values but has: " << v.size() << endl; return false;
      }  
      cut.chi2.Min = v.at(0); 
      cut.chi2.Max = v.at(1);
    }
    else if (label=="mass"){
      // optional mass fit range, e.g. 2.3-3.9 (empty = nominal)
      if (col->second=="") continue;
      std::vector<double> v;
      if(!parseString(col->second, "-", v) || v.size()!=2 || v.at(0) >= v.at(1)) {
        cout << "[ERROR] Input column 'mass' has invalid value (use e.g. 2.3-3.9): " << col->second << endl; return false;
      }
      if (v.at(0) < kMassDatasetMin - 1e-9 || v.at(1) > kMassDatasetMax + 1e-9) {
        cout << "[ERROR] mass range " << col->second << " is outside the dataset range [" << kMassDatasetMin << ", " << kMassDatasetMax << "]" << endl; return false;
      }
      cut.mass.Min = v.at(0);
      cut.mass.Max = v.at(1);
    }
    else if (label=="cent"){
      if (col->second=="" || col->second.find("-")==std::string::npos) {
        cout << "[ERROR] Input column 'cent' has invalid value: " << col->second << endl; return false;
      }
      std::vector<double> v;
      if(!parseString(col->second, "-", v)) { return false; }
      if (v.size()!=2) {
        cout << "[ERROR] Input column 'cent' has incorrect number of values, it should have 2 values but has: " << v.size() << endl; return false;
      }
      cut.cent.Start = (int) (v.at(0));
      cut.cent.End = (int) (v.at(1));
    }
    else if (label == "doIterativeFit") {
      string val = col->second;
      // convert to 0/1 (if not already)
      if (val == "true") val = "1";
      else if (val == "false") val = "0";
      parIni[col->first] = val;
    }
    else if (label.find("model") != std::string::npos || label == "fitStat") {
      if (col->second=="") {
        cout << "[ERROR] Input column "<<label<<" has empty value" << endl; return false;
      }
      parIni[col->first] = col->second;
    }
    else {
      if (col->second != "") {
  cout << "[DEBUG] " << label << " = '" << col->second << "'" << endl;
	string value = col->second;
	// check that initial parameters format is correct: [ num, num, num ]
	if ((value.find("[")==std::string::npos)||(value.find("]")==std::string::npos)) {
	  // Special cases like parameter constrains could be set here but for now, let's keep it simple
	  cout << "[ERROR] Either ']' or '[' are missing in the initial parameter values for " <<label<<"!"<< endl; return false;
	} else {
	  value.erase(value.find("["), string("[").length());
	  value.erase(value.find("]"), string("]").length());
	}
	std::vector<double> v; 
	if(!parseString(value, ",", v)) { return false; }
        if (v.size()>3 || v.size()<1) {
          cout << "[ERROR] Initial parameter " << col->first << " has incorrect number of values, it has: " << v.size() << endl; return false;
        }
	// everything seems alright, then proceed to save the values
	if (v.size()==1){
	  // if only one value is given i.e. [ num ], consider it a constant value
	  parIni[col->first] = Form("[%.6f]", v.at(0));
	}
	else
	  {
	    parIni[col->first] = col->second;
	  }
      } else {
        parIni[col->first] = "";
      }
    }
  }
  return true;
};

bool parseString(string input, string delimiter, vector<double>& output)
{
  // remove spaces from input string 
  input.erase(std::remove(input.begin(), input.end(), ' '), input.end());
  // proceed to parse input string
  char *end;
  while(input!="") {
    double d = strtod(input.c_str(), &end);
    if (end != input) {
      output.push_back(d);
    } else {
      cout << "[ERROR] The conversion from string to double failed!"; return false;
    }
    input = end; 
    if(input.find(delimiter.c_str())!= std::string::npos){ input.erase(input.find(delimiter.c_str()), delimiter.length()); }
  }
  return true;
};

bool parseFile(string FileName, vector< map<string, string> >& data) {
  vector< vector<string> > content, tmp; 
  if(!readFile(FileName, tmp, -1, 1)){ return false; }
  vector<string> header = tmp.at(0);
  if (header.size()==0) { cout << "[ERROR] The header is null!" << endl; return false; }
  if(!readFile(FileName, content, header.size())){ return false; }
  for(vector<string>::iterator rHeader=header.begin(); rHeader!=header.end(); ++rHeader) {
    if (*rHeader=="") { cout << "[ERROR] A column has no label!" << endl; return false; }
  }

  for(vector< vector<string> >::iterator row=content.begin()+1; row!=content.end(); ++row) {
    map<string, string> col;
    for (unsigned int i=0; i<header.size(); i++) {
      if (i<row->size()) {
	col[header.at(i)] = row->at(i);
      } else {
	col[header.at(i)] = "";
      }
    }
    data.push_back(col);
  }

  return true;
};

bool readFile(string FileName, vector< vector<string> >& content, const int nCol, int nRow) {
  if (nCol==0 || nRow==0) { 
    cout << "[WARNING] Ignoring content of File: " << FileName << endl; return true; 
  }
  if (nRow!=1) { cout << "[INFO] Reading file: " << FileName << endl; }
  ifstream myfile(FileName.c_str());
  if (myfile.is_open()){ 
    string line;
    while ( getline(myfile, line) ){
      if (nRow==0) break; else {nRow=nRow-1;}
      stringstream row(line);
      vector<string> cols; int i=0;
      while (true){
	string col; getline(row, col, ';');
	if ( (nCol>=0) ? (i>=nCol) : (col=="") ){ break; }
	cols.push_back(col);
	i++;
      }
      content.push_back(cols);
    }
  } else {
    cout << "[ERROR] File: " << FileName << " was not found!" << endl; return false;
  }
  return true;
};

/*
string cuts(float minPt, float maxPt, float minRap, float maxRap, float maxChi2, bool isOS) {
  return Form("pt > %f && pt < %f && y > %f && y< %f && chi2_1< %f && chi2_2< %f && %s", minPt, maxPt, minRap, maxRap, minChi2, maxChi2, isOS?"sign == 0":"sign != 0");
}

string label(float minPt, float maxPt, float minRap, float maxRap, float maxChi2, bool isOS) {
  return Form("_pt_%d_%d_y_%d_%d_chi2_%d_%s", (int) minPt, (int) maxPt, (int) (minRap*-10), (int) (maxRap*-10), (int) maxChi2, isOS?"OS":"SS");
}
*/

