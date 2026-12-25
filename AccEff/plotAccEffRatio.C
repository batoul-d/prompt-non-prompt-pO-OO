// ================================================================
//  plotAccEffRatio.C
//
//  Reads the numerator/denominator histograms produced by
//    dimuonHistosNew.C   (rec, numerator)   -> PtHistogram<tag>.root,   RapidityHistogram<tag>.root
//    dimuonHistosNewMC.C (gen, denominator) -> PtHistogramMC<tag>.root, RapidityHistogramMC<tag>.root
//  with tag = "_<species>_<prompt|nonprompt>", for species = pO, OO.
//
//  For every available sample it computes A x eff = rec / gen, and if both
//  prompt and non-prompt are available for a species, the ratio
//      r = (A x eff)_np / (A x eff)_p
//  which is what enters the fb correction:
//      fb_corr = fb / [ fb + (1 - fb) * r ]
//
//  Missing samples (empty inputFiles_*.txt -> no histogram files) are skipped.
//
//  Output (per species):
//    AccEff_pT_<sp>.png, AccEff_y_<sp>.png           (prompt and non-prompt overlaid)
//    DistGen_<pT|y>_<sp>.png, DistRec_<pT|y>_<sp>.png (normalised distributions,
//                                                        prompt and non-prompt overlaid)
//    AccEffRatio_pT_<sp>.png, AccEffRatio_y_<sp>.png (np/p, only if both exist)
//    (every plot also as .pdf, used by drawAllPlotsHtml.py)
//    AccEffResults_<sp>.root                         (all histograms)
//        hAccEffRatio_Pt_<sp>, hAccEffRatio_Rapidity_<sp>, hAccEffRatio_Integrated_<sp>
//        = (A x eff)_np / (A x eff)_p, read by InputToResults.C (plotResult) to correct fb
//
//  Usage:
//    root -l -b -q plotAccEffRatio.C
// ================================================================

#include "TH1D.h"
#include "TFile.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TLine.h"
#include "TSystem.h"
#include <iostream>
#include <iomanip>
#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

// ---------------------------------------------------------------
// Read one histogram from a file (detached from the file). nullptr if missing.
// ---------------------------------------------------------------
TH1D *readHist(const std::string &fileName, const std::string &histName)
{
  if (gSystem->AccessPathName(fileName.c_str())) return nullptr; // file does not exist
  TFile *f = TFile::Open(fileName.c_str(), "READ");
  if (!f || f->IsZombie()) return nullptr;
  TH1D *h = dynamic_cast<TH1D *>(f->Get(histName.c_str()));
  if (h) {
    h = (TH1D *)h->Clone();
    h->SetDirectory(nullptr);
  }
  f->Close();
  delete f;
  return h;
}

// ---------------------------------------------------------------
// A x eff = rec / gen for one sample and one variable ("Pt" or "Rapidity").
// nullptr if the sample is not available.
// ---------------------------------------------------------------
TH1D *getAccEff(const std::string &var, const std::string &tag)
{
  const std::string histName = (var == "Pt") ? "hPt" : "hRapidity";
  TH1D *hRec = readHist(var + "Histogram" + tag + ".root", histName);
  TH1D *hGen = readHist(var + "HistogramMC" + tag + ".root", histName);
  if (!hRec || !hGen) {
    delete hRec;
    delete hGen;
    return nullptr;
  }
  if (hGen->Integral() <= 0) {
    std::cout << "[WARNING] Empty denominator for " << var << tag << ", skipping." << std::endl;
    delete hRec;
    delete hGen;
    return nullptr;
  }
  TH1D *hAE = (TH1D *)hRec->Clone(Form("hAccEff_%s%s", var.c_str(), tag.c_str()));
  hAE->SetDirectory(nullptr);
  // Binomial errors (rec is, up to duplicates/association effects, a subset of gen)
  hAE->Divide(hRec, hGen, 1., 1., "B");
  delete hRec;
  delete hGen;
  return hAE;
}

// ---------------------------------------------------------------
void printTable(const std::string &title, TH1D *h)
{
  std::cout << std::fixed << std::setprecision(4);
  std::cout << "\n[INFO] " << title << "\n";
  std::cout << "-------------------------------------------------------------\n";
  std::cout << "   low      high      value     error\n";
  for (int i = 1; i <= h->GetNbinsX(); i++) {
    std::cout << std::setw(7) << h->GetXaxis()->GetBinLowEdge(i) << "  "
              << std::setw(7) << h->GetXaxis()->GetBinUpEdge(i) << "  "
              << std::setw(9) << h->GetBinContent(i) << "  "
              << std::setw(8) << h->GetBinError(i) << "\n";
  }
  std::cout << "-------------------------------------------------------------\n";
}

void styleHist(TH1D *h, int color, int marker)
{
  h->SetMarkerStyle(marker);
  h->SetMarkerSize(1.2);
  h->SetMarkerColor(color);
  h->SetLineColor(color);
  h->SetLineWidth(2);
}

// ---------------------------------------------------------------
// Integrated A x eff (all pT and y bins of the histograms) for one sample.
// Uses the pT histograms; binomial error. false if not available.
// ---------------------------------------------------------------
bool getIntegratedAccEff(const std::string &tag, double &val, double &err)
{
  TH1D *hRec = readHist("PtHistogram" + tag + ".root", "hPt");
  TH1D *hGen = readHist("PtHistogramMC" + tag + ".root", "hPt");
  bool ok = hRec && hGen && hGen->Integral() > 0;
  if (ok) {
    const double nRec = hRec->Integral();
    const double nGen = hGen->Integral();
    val = nRec / nGen;
    err = std::sqrt(std::max(0., val * (1. - val) / nGen));
  }
  delete hRec;
  delete hGen;
  return ok;
}

// ---------------------------------------------------------------
// Kinematic distributions: prompt (blue) and non-prompt (red) overlaid,
// for the generated (denominator) or reconstructed (numerator) J/psi.
// Normalised to unit area and divided by the bin width (shape comparison,
// the samples have different sizes). png + pdf.
//   level = "Gen" -> <var>HistogramMC<tag>.root
//   level = "Rec" -> <var>Histogram<tag>.root
// ---------------------------------------------------------------
void drawDistributions(const std::string &sp, const std::string &var, const std::string &level)
{
  const std::string histName = (var == "Pt") ? "hPt" : "hRapidity";
  const std::string varShort = (var == "Pt") ? "pT" : "y";
  const std::string xTitle = (var == "Pt") ? "p_{T} (GeV/c)" : "y";
  const std::string suffix = (level == "Gen") ? "HistogramMC" : "Histogram";

  TH1D *hP = readHist(var + suffix + "_" + sp + "_prompt.root", histName);
  TH1D *hNP = readHist(var + suffix + "_" + sp + "_nonprompt.root", histName);
  if (!hP && !hNP) return;

  const char *levelTitle = (level == "Gen") ? "generated" : "reconstructed";
  double yMax = 0;
  for (TH1D *h : {hP, hNP}) {
    if (!h) continue;
    if (h->Integral() > 0) h->Scale(1. / h->Integral(), "width");
    h->SetTitle(Form("%s J/#psi (%s);%s;1/N dN/d%s", levelTitle, sp.c_str(), xTitle.c_str(),
                     var == "Pt" ? "p_{T} (GeV/c)^{-1}" : "y"));
    yMax = std::max(yMax, h->GetMaximum() + h->GetBinError(h->GetMaximumBin()));
  }

  TCanvas *c = new TCanvas(Form("cDist%s_%s_%s", level.c_str(), varShort.c_str(), sp.c_str()), "", 800, 600);
  c->SetGrid();
  TLegend *leg = new TLegend(0.60, 0.75, 0.88, 0.88);
  leg->SetHeader(Form("%s, %s", sp.c_str(), levelTitle));

  bool first = true;
  if (hP) {
    styleHist(hP, kBlue + 1, 20);
    hP->SetMinimum(0.);
    hP->SetMaximum(1.3 * yMax);
    hP->Draw("E1");
    first = false;
    leg->AddEntry(hP, "prompt J/#psi", "lep");
  }
  if (hNP) {
    styleHist(hNP, kRed + 1, 21);
    hNP->SetMinimum(0.);
    hNP->SetMaximum(1.3 * yMax);
    hNP->Draw(first ? "E1" : "E1 same");
    leg->AddEntry(hNP, "non-prompt J/#psi", "lep");
  }
  leg->Draw();
  c->SaveAs(Form("Dist%s_%s_%s.png", level.c_str(), varShort.c_str(), sp.c_str()));
  c->SaveAs(Form("Dist%s_%s_%s.pdf", level.c_str(), varShort.c_str(), sp.c_str()));
}

// ---------------------------------------------------------------
// Remove outputs of a previous run for this species, so that a sample
// that is now skipped does not leave stale plots behind (e.g. in the report).
// ---------------------------------------------------------------
void removeOldOutputs(const std::string &sp)
{
  for (const std::string v : {"pT", "y"})
    for (const std::string ext : {"png", "pdf"}) {
      gSystem->Unlink(Form("AccEffRatio_%s_%s.%s", v.c_str(), sp.c_str(), ext.c_str()));
      gSystem->Unlink(Form("AccEff_%s_%s.%s", v.c_str(), sp.c_str(), ext.c_str()));
      for (const std::string t : {"prompt", "nonprompt"}) // single-sample plots (no longer produced)
        gSystem->Unlink(Form("AccEff_%s_%s_%s.%s", v.c_str(), sp.c_str(), t.c_str(), ext.c_str()));
      for (const std::string l : {"Gen", "Rec"})
        gSystem->Unlink(Form("Dist%s_%s_%s.%s", l.c_str(), v.c_str(), sp.c_str(), ext.c_str()));
    }
  gSystem->Unlink(Form("AccEffResults_%s.root", sp.c_str()));
}

// ---------------------------------------------------------------
// One species: A x eff overlay + np/p ratio, for pT and y.
// ---------------------------------------------------------------
void processSpecies(const std::string &sp)
{
  const std::vector<std::string> vars = {"Pt", "Rapidity"};
  const std::string tagP = "_" + sp + "_prompt";
  const std::string tagNP = "_" + sp + "_nonprompt";

  removeOldOutputs(sp);

  TFile *fOut = nullptr;

  for (const auto &var : vars) {
    const std::string xTitle = (var == "Pt") ? "p_{T} (GeV/c)" : "y";
    const std::string varShort = (var == "Pt") ? "pT" : "y";

    TH1D *hP = getAccEff(var, tagP);
    TH1D *hNP = getAccEff(var, tagNP);

    if (!hP && !hNP) {
      std::cout << "[INFO] " << sp << ": no prompt or non-prompt sample for " << var << ", skipping." << std::endl;
      continue;
    }
    if (!fOut) fOut = new TFile(Form("AccEffResults_%s.root", sp.c_str()), "RECREATE");

    // ---- A x eff overlay ----
    TCanvas *c1 = new TCanvas(Form("cAccEff_%s_%s", varShort.c_str(), sp.c_str()), "", 800, 600);
    c1->SetGrid();
    TLegend *leg = new TLegend(0.60, 0.75, 0.88, 0.88);
    leg->SetHeader(sp.c_str());

    double yMax = 0;
    for (TH1D *h : {hP, hNP})
      if (h) yMax = std::max(yMax, h->GetMaximum() + h->GetBinError(h->GetMaximumBin()));

    bool first = true;
    if (hP) {
      styleHist(hP, kBlue + 1, 20);
      hP->SetTitle(Form("A #times #varepsilon (%s);%s;A #times #varepsilon", sp.c_str(), xTitle.c_str()));
      hP->SetMinimum(0.);
      hP->SetMaximum(1.3 * yMax);
      hP->Draw("E1");
      first = false;
      leg->AddEntry(hP, "prompt J/#psi", "lep");
      printTable(sp + " prompt A x eff vs " + var, hP);
      fOut->cd();
      hP->Write();
    }
    if (hNP) {
      styleHist(hNP, kRed + 1, 21);
      hNP->SetTitle(Form("A #times #varepsilon (%s);%s;A #times #varepsilon", sp.c_str(), xTitle.c_str()));
      hNP->SetMinimum(0.);
      hNP->SetMaximum(1.3 * yMax);
      hNP->Draw(first ? "E1" : "E1 same");
      leg->AddEntry(hNP, "non-prompt J/#psi", "lep");
      printTable(sp + " non-prompt A x eff vs " + var, hNP);
      fOut->cd();
      hNP->Write();
    }
    leg->Draw();
    c1->SaveAs(Form("AccEff_%s_%s.png", varShort.c_str(), sp.c_str()));
    c1->SaveAs(Form("AccEff_%s_%s.pdf", varShort.c_str(), sp.c_str()));

    // ---- kinematic distributions, prompt vs non-prompt ----
    drawDistributions(sp, var, "Gen");
    drawDistributions(sp, var, "Rec");

    // ---- np / p ratio ----
    if (hP && hNP) {
      TH1D *hR = (TH1D *)hNP->Clone(Form("hAccEffRatio_%s_%s", var.c_str(), sp.c_str()));
      hR->SetDirectory(nullptr);
      hR->Divide(hNP, hP); // independent samples -> uncorrelated errors
      hR->SetTitle(Form("(A #times #varepsilon)_{non-prompt} / (A #times #varepsilon)_{prompt} (%s);%s;(A#times#varepsilon)_{np} / (A#times#varepsilon)_{p}",
                        sp.c_str(), xTitle.c_str()));
      styleHist(hR, kBlack, 20);
      hR->SetMinimum(0.5);
      hR->SetMaximum(1.5);

      TCanvas *c2 = new TCanvas(Form("cAccEffRatio_%s_%s", varShort.c_str(), sp.c_str()), "", 800, 600);
      c2->SetGrid();
      hR->Draw("E1");
      TLine *line = new TLine(hR->GetXaxis()->GetXmin(), 1.0, hR->GetXaxis()->GetXmax(), 1.0);
      line->SetLineColor(kRed);
      line->SetLineStyle(2);
      line->Draw("same");
      c2->SaveAs(Form("AccEffRatio_%s_%s.png", varShort.c_str(), sp.c_str()));
      c2->SaveAs(Form("AccEffRatio_%s_%s.pdf", varShort.c_str(), sp.c_str()));

      printTable(sp + " ratio (A x eff)_np / (A x eff)_p vs " + var, hR);
      fOut->cd();
      hR->Write();
    } else {
      std::cout << "[INFO] " << sp << ": only " << (hP ? "prompt" : "non-prompt")
                << " available for " << var << ", no np/p ratio." << std::endl;
    }
  }

  // ---- integrated np/p ratio (used for fb vs centrality / chi2) ----
  double aeP = 0, aePErr = 0, aeNP = 0, aeNPErr = 0;
  if (getIntegratedAccEff(tagP, aeP, aePErr) && getIntegratedAccEff(tagNP, aeNP, aeNPErr) && aeP > 0) {
    const double r = aeNP / aeP;
    const double rErr = r * std::sqrt(std::pow(aePErr / aeP, 2) + std::pow(aeNP > 0 ? aeNPErr / aeNP : 0., 2));
    TH1D *hInt = new TH1D(Form("hAccEffRatio_Integrated_%s", sp.c_str()),
                          "(A#times#varepsilon)_{np} / (A#times#varepsilon)_{p}, integrated;;ratio", 1, 0., 1.);
    hInt->SetDirectory(nullptr);
    hInt->SetBinContent(1, r);
    hInt->SetBinError(1, rErr);
    std::cout << std::fixed << std::setprecision(4)
              << "\n[INFO] " << sp << " integrated A x eff: prompt " << aeP << " +- " << aePErr
              << ", non-prompt " << aeNP << " +- " << aeNPErr
              << ", ratio np/p " << r << " +- " << rErr << std::endl;
    if (!fOut) fOut = new TFile(Form("AccEffResults_%s.root", sp.c_str()), "RECREATE");
    fOut->cd();
    hInt->Write();
  }

  if (fOut) {
    fOut->Close();
    std::cout << "[INFO] Wrote AccEffResults_" << sp << ".root" << std::endl;
  }
}

// ---------------------------------------------------------------
void plotAccEffRatio()
{
  gStyle->SetOptStat(0);
  gStyle->SetTitleFontSize(0.04);
  gStyle->SetLabelSize(0.04, "XY");

  for (const std::string sp : {"pO", "OO"})
    processSpecies(sp);
}
