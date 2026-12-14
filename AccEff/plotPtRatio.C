// ================================================================
//  plotPtRatio.C
//  Reads PtHistogram.root (data) and PtHistogramMC.root (MC),
//  divides the two histograms (data/MC) with proper error handling,
//  prints the bin-by-bin values, and plots the ratio.
//
//  Usage:
//  root -l -b -q 'plotPtRatio.C()'
// ================================================================

#include "TH1.h"
#include "TFile.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TLine.h"
#include <iostream>
#include <iomanip>

void plotPtRatio( string dataFileName = "PtHistogram.root",
                 string mcFileName   = "PtHistogramMC.root")
{

//  bool excludeAmbig = true;
  bool excludeAmbig = false;
  if (excludeAmbig){
	  dataFileName = "PtHistogram_noAmbig.root";
  }

  // -----------------------------
  // Style setup
  // -----------------------------
  gStyle->SetOptStat(0);
  gStyle->SetTitleFontSize(0.04);
  gStyle->SetLabelSize(0.04, "XY");

  // -----------------------------
  // Load files and histograms
  // -----------------------------
  TFile *fData = TFile::Open(dataFileName.c_str(), "READ");
  TFile *fMC   = TFile::Open(mcFileName.c_str(), "READ");

  if (!fData || fData->IsZombie()) {
    std::cerr << "[ERROR] Could not open " << dataFileName << std::endl;
    return;
  }
  if (!fMC || fMC->IsZombie()) {
    std::cerr << "[ERROR] Could not open " << mcFileName << std::endl;
    return;
  }

  TH1D *hData = (TH1D*)fData->Get("hPt");
//  hData->Scale(1.0973);
  TH1D *hMC   = (TH1D*)fMC->Get("hPt");

  if (!hData || !hMC) {
    std::cerr << "[ERROR] Could not find histogram 'hPt' in one of the files." << std::endl;
    return;
  }

  // -----------------------------
  // Clone and divide histograms
  // -----------------------------
  TH1D *hRatio = (TH1D*)hData->Clone("hPt_ratio");
  hRatio->SetTitle("rec / gen; p_{T} (GeV/c); rec / gen");

  hRatio->Divide(hMC);  // Proper error propagation by default

  // -----------------------------
  // Print bin-by-bin info
  // -----------------------------
  std::cout << std::fixed << std::setprecision(3);
  std::cout << "\n[INFO] Bin-by-bin ratio values:\n";
  std::cout << "-------------------------------------------------------------\n";
  std::cout << " Bin |   pT range (GeV/c)  |  rec  ± Err  |  gen  ± Err  |  Ratio ± Err\n";
  std::cout << "-------------------------------------------------------------\n";

  for (int i = 1; i <= hData->GetNbinsX(); i++) {
    double xLow  = hData->GetXaxis()->GetBinLowEdge(i);
    double xHigh = hData->GetXaxis()->GetBinUpEdge(i);
    double dVal  = hData->GetBinContent(i);
    double dErr  = hData->GetBinError(i);
    double mVal  = hMC->GetBinContent(i);
    double mErr  = hMC->GetBinError(i);
    double rVal  = hRatio->GetBinContent(i);
    double rErr  = hRatio->GetBinError(i);

    std::cout 
              << std::setw(6) << xLow << "\t" << std::setw(6) << xHigh << ""
              << std::setw(6) << rVal << " \t " << std::setw(6) << rErr << "\n";
  }
  std::cout << "-------------------------------------------------------------\n\n";

  // -----------------------------
  // Draw ratio histogram
  // -----------------------------
  TCanvas *c1 = new TCanvas("c1", "rec/gen Ratio", 800, 600);
  c1->SetGrid();
  c1->cd();

  hRatio->SetMarkerStyle(20);
  hRatio->SetMarkerSize(1.2);
  hRatio->SetLineColor(kBlack);
  hRatio->SetMarkerColor(kBlue + 1);
  hRatio->SetLineWidth(2);
  hRatio->SetMinimum(0.0);
  hRatio->SetMaximum(2.0);

  hRatio->Draw("E1");

  // Draw horizontal line at ratio = 1
  double xMin = hRatio->GetXaxis()->GetXmin();
  double xMax = hRatio->GetXaxis()->GetXmax();
  TLine *line = new TLine(xMin, 1.0, xMax, 1.0);
  line->SetLineColor(kRed);
  line->SetLineStyle(2);
  line->Draw("same");

  // Add legend
  TLegend *leg = new TLegend(0.65, 0.75, 0.88, 0.88);
  leg->AddEntry(hRatio, "rec / gen", "lep");
  leg->AddEntry(line, "Ratio = 1", "l");
  leg->Draw();

  // Save result
  c1->SaveAs("PtRatio.png");
  std::cout << "[INFO] Ratio plot saved as PtRatio.png" << std::endl;

  // -----------------------------
  // Cleanup

  // -----------------------------
  c1->Draw();
//  fData->Close();
//  fMC->Close();
//  delete fData;
//  delete fMC;
//  delete c1;
}

