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

#include "RooBinning.h"
#include "RooPlot.h"

// ============================================================
// Variable-width tau_z binning for PLOTS only (fits are not affected)
// ============================================================
// Fine bins in the peak region, wider bins in the tails (low statistics).
// Each zone: {upper edge in |tauz| [mm], bin width in that zone [mm]}.
// Zones are applied symmetrically around tauz = 0.
// RooFit draws variable-width data normalised to the average bin width,
// so data and fit curves stay consistent (also for pulls).
const std::vector<std::pair<double, double>> kTauzPlotZones = {
  {0.5, 0.0625}, // |tauz| < 0.5 mm : 0.0625 mm (peak, 8 bins per side)
  {1.0, 0.10},   // 0.5 - 1 mm      : 0.1 mm
  {2.0, 0.20},   // 1 - 2 mm        : 0.2 mm
  {4.0, 0.50},   // 2 - 4 mm        : 0.5 mm
  {1.e3, 1.00}   // > 4 mm          : 1 mm (tails)
};
const bool kTauzVariablePlotBinning = true; // false -> uniform binning as before
const int kTauzPlotMinBins = 20;            // below this (very zoomed frames): uniform binning

RooBinning tauzPlotBinning(double xMin, double xMax, int nUniform = 100)
{
  RooBinning uniform(nUniform, xMin, xMax, "tauzPlotBinningUniform");
  if (!kTauzVariablePlotBinning) return uniform;

  RooBinning binning(xMin, xMax, "tauzPlotBinning");
  const double lim = std::max(std::fabs(xMin), std::fabs(xMax));

  // boundaries at +-edge, skipping slivers close to the frame edges
  auto addEdge = [&](double e, double width) {
    if (e - xMin > 0.5 * width && xMax - e > 0.5 * width) binning.addBoundary(e);
  };

  double x = 0.;
  addEdge(0., kTauzPlotZones.front().second);
  for (const auto &zone : kTauzPlotZones) {
    while (x < zone.first - 1e-9 && x < lim) {
      x = std::min(x + zone.second, zone.first);
      addEdge(x, zone.second);
      addEdge(-x, zone.second);
    }
    if (x >= lim) break;
  }

  if (binning.numBins() < kTauzPlotMinBins) return uniform;
  return binning;
}

// Same, taking the range and nominal number of bins from a tau_z frame
RooBinning tauzPlotBinning(RooPlot *frame)
{
  return tauzPlotBinning(frame->GetXaxis()->GetXmin(), frame->GetXaxis()->GetXmax(), frame->GetNbinsX());
}

string varFancyLabel(string varLabel="") {
  std::map<std::string, std::string> fancyLabels;

  fancyLabels["b_jpsi_tauzMass"] = "f_{b}^{J/#psi}";
  fancyLabels["b_psi2s_tauzMass"] = "f_{b}^{#psi(2S)}";
  fancyLabels["b_bkg_tauzMass"] = "f_{b}^{Bkg}";
  fancyLabels["fJpsi_tauzMass"] = "N^{J/#psi}";
  fancyLabels["fPsi2s_tauzMass"] = "N^{#psi(2S)}";
  fancyLabels["fBkg_tauzMass"] = "N^{Bkg}";
  
  fancyLabels["fJpsi_mass"] = "N^{J/#psi}";
  fancyLabels["fPsi2s_mass"] = "N^{#psi(2S)}";
  fancyLabels["fBkg_mass"] = "N^{Bkg}";

  fancyLabels["mean_mass"] = "m^{J/#psi}";
  fancyLabels["mean_psi2s"] = "m^{#psi(2S)}";
  fancyLabels["sigma_mass"] = "#sigma^{J/#psi}";
  fancyLabels["alpha0_mass"] = "#alpha_{0}^{J/#psi}";
  fancyLabels["n0_mass"] = "n_{0}^{J/#psi}";
  fancyLabels["alpha1_mass"] = "#alpha_{1}^{J/#psi}";
  fancyLabels["n1_mass"] = "n_{1}^{J/#psi}";
  fancyLabels["c0_mass"] = "c^{Bkg}_{0}";
  fancyLabels["c1_mass"] = "c^{Bkg}_{1}";
  fancyLabels["c2_mass"] = "c^{Bkg}_{2}";
  fancyLabels["c3_mass"] = "c^{Bkg}_{3}";
  fancyLabels["c4_mass"] = "c^{Bkg}_{4}";
  fancyLabels["A_mass"] = "A^{Bkg}_{VWG}";
  fancyLabels["B_mass"] = "B^{Bkg}_{VWG}";
  fancyLabels["C_mass"] = "C^{Bkg}_{VWG}";
  fancyLabels["expA_mass"] = "a^{Bkg}_{exp}";
  fancyLabels["expB_mass"] = "b^{Bkg}_{exp}";
  fancyLabels["fExp_mass"] = "f^{Bkg}_{exp}";
  fancyLabels["powN_mass"] = "n^{Bkg}_{pow}";
  
  fancyLabels["xMaxRes"] = "x_{max}^{#tau_{z} res}";
  fancyLabels["mean_tauzRes"] = "#tau_{z0}";
  fancyLabels["sigma_tauzRes"] = "#sigma^{#tau_{z}}";
  fancyLabels["alpha_tauzRes"] = "#alpha^{#tau_{z}}";
  fancyLabels["n_tauzRes"] = "n^{#tau_{z}}";
  fancyLabels["mean0_tauzRes"] = "#tau_{z0;0}";
  fancyLabels["mean1_tauzRes"] = "#tau_{z0;1}";
  fancyLabels["mean2_tauzRes"] = "#tau_{z0;2}";
  fancyLabels["mean3_tauzRes"] = "#tau_{z0;3}";
  fancyLabels["free_mean0_tauzRes"] = "#tau_{z0;0}";
  fancyLabels["free_mean1_tauzRes"] = "#tau_{z0;1}";
  fancyLabels["free_mean2_tauzRes"] = "#tau_{z0;2}";
  fancyLabels["free_mean3_tauzRes"] = "#tau_{z0;3}";
  fancyLabels["sigma0_tauzRes"] = "#sigma_{0}^{#tau_{z}}";
  fancyLabels["sigma1_tauzRes"] = "#sigma_{1}^{#tau_{z}}";
  fancyLabels["sigma2_tauzRes"] = "#sigma_{2}^{#tau_{z}}";
  fancyLabels["sigma3_tauzRes"] = "#sigma_{3}^{#tau_{z}}";
  fancyLabels["free_sigma0_tauzRes"] = "#sigma_{0}^{#tau_{z}}";
  fancyLabels["free_sigma1_tauzRes"] = "#sigma_{1}^{#tau_{z}}";
  fancyLabels["free_sigma2_tauzRes"] = "#sigma_{2}^{#tau_{z}}";
  fancyLabels["free_sigma3_tauzRes"] = "#sigma_{3}^{#tau_{z}}";
  fancyLabels["fGaus0_tauzRes"] = "f^{gaus}_{0}";
  fancyLabels["fGaus1_tauzRes"] = "f^{gaus}_{1}";
  fancyLabels["fGaus2_tauzRes"] = "f^{gaus}_{2}";
  fancyLabels["fGaus3_tauzRes"] = "f^{gaus}_{3}";
  fancyLabels["free_fGaus0_tauzRes"] = "f^{gaus}_{0}";
  fancyLabels["free_fGaus1_tauzRes"] = "f^{gaus}_{1}";
  fancyLabels["free_fGaus2_tauzRes"] = "f^{gaus}_{2}";
  fancyLabels["free_fGaus3_tauzRes"] = "f^{gaus}_{3}";
  fancyLabels["fb_tauzSig"] = "f_{b}^{Sig}";
  fancyLabels["fDfssNpr_tauzBkg"] = "f_{dfss}";
  fancyLabels["fDNpr_tauzBkg"] = "f_{d}";
  fancyLabels["fb_tauzBkg"] = "f_{b}^{Bkg}";
  fancyLabels["lambdaDssNpr_tauzSig"] = "#lambda^{SSD}_{sig}";
  fancyLabels["lambdaDssNpr_tauzBkg"] = "#lambda^{SSD}";
  fancyLabels["lambdaDfNpr_tauzBkg"] = "#lambda^{FD}";
  fancyLabels["lambdaDdsNpr_tauzBkg"] = "#lambda^{DSD}";
  
  if (fancyLabels.find(varLabel) != fancyLabels.end())
    return fancyLabels[varLabel]; 
  else return varLabel;
}

double getMax(RooHist* hist){
  if (hist) {
    int n = hist->GetN();
    double* x = hist->GetX();
    double* y = hist->GetY();
    
    double ymax = y[0];
    double xmax = x[0];
    for (int i = 1; i < n; ++i) {
      if (y[i] > ymax) {
	ymax = y[i];
	xmax = x[i];
      }
    }
    
    return xmax;
  }
  else return -999;
}

void fixFrameStyle(RooPlot* distFrame, bool setLog){
  distFrame->SetTitle(" ");
  distFrame->GetXaxis()->SetTitleSize(0.035);
  distFrame->GetYaxis()->SetTitleSize(0.035);
  distFrame->GetXaxis()->SetLabelSize(0.025);
  distFrame->GetYaxis()->SetLabelSize(0.025);
  distFrame->GetYaxis()->SetNdivisions(505);
  distFrame->GetYaxis()->SetTitleOffset(1.2);
  distFrame->GetXaxis()->SetTitleOffset(0.9);
  if (setLog)
    distFrame->GetYaxis()->SetRangeUser(0.1, 10*distFrame->GetMaximum());
  else 
    distFrame->GetYaxis()->SetRangeUser(0, 1.8*distFrame->GetMaximum());
}
void fixPullStyle(RooPlot* pullFrame){
  pullFrame->SetTitle(" ");
  pullFrame->GetYaxis()->SetTitle("(Data-Fit)/#sigma");
  pullFrame->SetMinimum(-5);
  pullFrame->SetMaximum(5);
  pullFrame->GetXaxis()->SetTitleSize(0.12);
  pullFrame->GetYaxis()->SetTitleSize(0.1);
  pullFrame->GetXaxis()->SetLabelSize(0.10);
  pullFrame->GetYaxis()->SetLabelSize(0.08);
  pullFrame->GetYaxis()->SetNdivisions(505);
  pullFrame->GetYaxis()->SetTitleOffset(0.4);
  pullFrame->GetXaxis()->SetTitleOffset(1.);
  
  /*
   // make the histograms look better
  padPull->cd();
  pullFrame->SetTitle("");
  pullFrame->GetYaxis()->SetTitle("Pull");
  pullFrame->GetYaxis()->SetRangeUser(-5,5);
  pullFrame->GetYaxis()->SetLabelSize(0.07);
  pullFrame->GetYaxis()->SetTitleSize(0.1);
  pullFrame->GetYaxis()->SetTitleOffset(0.2);
  pullFrame->GetYaxis()->SetTitleFont(42);
  pullFrame->GetYaxis()->CenterTitle(kTRUE);
      
  pullFrame->GetXaxis()->SetLabelSize(0.1);
  pullFrame->GetXaxis()->CenterTitle(kTRUE);

  pullFrame->GetXaxis()->SetTitleSize(0.15);
  pullFrame->GetXaxis()->SetTitleFont(42);
  pullFrame->GetXaxis()->SetTitleOffset(0.7);
 */
}

TLatex *AliceText (bool ispO) {
    TLatex *textAlice = new TLatex();
    textAlice->SetNDC();
    textAlice->SetTextAlign(12);
    textAlice->SetTextFont(43);
    textAlice->SetTextSize(25); // Size in pixel height
    textAlice->DrawLatex(0.55, 0.92, Form("ALICE %s @#sqrt{s} = %s TeV", ispO?"pO":"OO", ispO?"9.62":"5.36"));
    return textAlice;
}

TLatex *varLatex (RooWorkspace *ws, map<string, string> parIni, double chi2ndf, bool fitMass, bool fitTauz, bool fitTauzRes, bool fitTauzBkg, float xText, float yText) {
  TLatex *textVar = new TLatex();
  textVar->SetNDC();
  textVar->SetTextAlign(12);
  textVar->SetTextFont(43);
  textVar->SetTextSize(17); // Size in pixel height
  // Can be commented to avoid drawing the chi2 in the plots
  textVar->DrawLatex(xText, yText, Form("#chi^{2}/ndf = %.2f", chi2ndf));
  yText = yText-0.04;
  
  for (auto it = parIni.cbegin(); it != parIni.cend(); ++it) {
    cout << "[INFO] checking variable "<<it->first.c_str() << " = " << endl;
    // Do not display auxiliary free_ parameters
    // TODO: sometimes it might be useful to display them... comment this line below
    if (it->first.rfind("free_", 0) == 0) continue;
    if (it->first.find("fit")!=std::string::npos || it->first.find("model")!=std::string::npos) continue;
    // With variable means (Gauss3VarMeans/Gauss4VarMeans) the common mean_tauzRes is not used by the model
    if (it->first == "mean_tauzRes" && varMeansTauzRes(parIni)) continue;
    // Parameter not part of the model of this bin (e.g. a reduced number of Gaussians)
    if (!ws->var(it->first.c_str())) continue;
    // if (ws->var(it->first.c_str())->isConstant()) continue;
    if (fitMass && fitTauz) {
      if (!(it->first.find("_tauzMass")!=std::string::npos || it->first.find("_tauzSig")!=std::string::npos)) // include the lambda for the tauz nonprompt
	continue;
    }
    else if (fitMass && !fitTauz) {
      if (!(it->first.find("_mass")!=std::string::npos)) continue;
    }
    else if (!fitMass && fitTauz) {
      if (fitTauzRes) {
        // if (!(it->first.find("_tauzRes") != std::string::npos || it->first.find("_tauzSig")!=std::string::npos) || it->first == "xMaxRes") continue;
        if (!(it->first.find("_tauzRes") != std::string::npos || it->first.find("_tauzSig")!=std::string::npos || it->first == "b_jpsi_tauzMass")) continue;
      }
      else if(fitTauzBkg) {
	if (!(it->first.find("_tauzBkg")!=std::string::npos)) continue; 
      }
      
      else if (!(it->first.find("_tauzSig")!=std::string::npos)) continue; 
    }
    // if (it->first.find("si2s")!=std::string::npos) continue;
    // N(psi(2S)) in the 2D fit is fixed to the 1D mass fit: show it anyway, marked as fixed
    if (it->first == "fPsi2s_tauzMass" && ws->var(it->first.c_str())->isConstant()) {
      textVar->DrawLatex(xText, yText, Form("%s = %.1f (fixed, 1D mass fit)", varFancyLabel(it->first.c_str()).c_str(), ws->var(it->first.c_str())->getValV()));
      yText = yText-0.04;
      continue;
    }
    // Fixed resolution widths (e.g. the widest Gaussian, a constant in the config): show them, marked as fixed
    if (it->first.rfind("sigma", 0) == 0 && it->first.find("_tauzRes") != std::string::npos && ws->var(it->first.c_str())->isConstant() && ws->var(it->first.c_str())->getError() == 0) {
      textVar->DrawLatex(xText, yText, Form("%s = %g mm (fixed)", varFancyLabel(it->first.c_str()).c_str(), ws->var(it->first.c_str())->getValV()));
      yText = yText-0.04;
      continue;
    }
    if (ws->var(it->first.c_str())->getError()==0 && it->first != "xMaxRes" && it->first != "mean_tauzRes") continue;
    cout << "[INFO] writing variable " << it->first.c_str() << " = ";
    cout << ws->var(it->first.c_str())->getValV();
    cout << " err = "<<ws->var(it->first.c_str())->getError() << endl;
    
    // tau_z lengths (resolution means/widths, decay lengths, xMaxRes) are in mm
    std::string baseName = it->first.rfind("free_", 0) == 0 ? it->first.substr(5) : it->first;
    bool isTauzLength = baseName == "xMaxRes" || baseName.rfind("lambda", 0) == 0 ||
                        ((baseName.rfind("mean", 0) == 0 || baseName.rfind("sigma", 0) == 0) && baseName.find("_tauzRes") != std::string::npos);
    const char* unit = isTauzLength ? " mm" : "";
    if (it->first == "xMaxRes") {textVar->DrawLatex(xText, yText, Form("%s = %g%s", varFancyLabel(it->first.c_str()).c_str(), ws->var(it->first.c_str())->getValV(), unit)); }
    else { textVar->DrawLatex(xText, yText, Form("%s = %g #pm %g%s", varFancyLabel(it->first.c_str()).c_str(), ws->var(it->first.c_str())->getValV(), ws->var(it->first.c_str())->getError(), unit)); }
    yText = yText-0.04;
  }
  return textVar;
}

TLatex *cutLatex (bool ispO, struct KinCuts cutVector, float xText, float yText) {
  TLatex *textCut = new TLatex();
  textCut->SetNDC();
  textCut->SetTextAlign(12);
  textCut->SetTextFont(43);
  textCut->SetTextSize(20); // Size in pixel height
  textCut->DrawLatex(xText, yText, Form("%g < p_{T} < %g GeV", cutVector.pt.Min,cutVector.pt.Max)); yText = yText-0.04;
  textCut->DrawLatex(xText, yText, Form("%g < y < %g", -1*cutVector.rap.Max,-1*cutVector.rap.Min)); yText = yText-0.04;
  textCut->DrawLatex(xText, yText, Form("%g < #chi^{2}_{matching} < %g", cutVector.chi2.Min,cutVector.chi2.Max)); yText = yText-0.04;
  if (!ispO)
    textCut->DrawLatex(xText, yText, Form("%d < cent < %d %%", cutVector.cent.Start ,cutVector.cent.End)); //yText = yText-0.04;
  
    return textCut;
}

TLatex* cutTextResult(bool ispO, string axisName, float xText, float yText, float incMinCent, float incMaxCent, float incMinPt, float incMaxPt, float incMaxRap, float incMinRap, float incMinChi2, float incMaxChi2, bool diffChi2) {
  TLatex* textCut = new TLatex();
  textCut->SetNDC();
  textCut->SetTextAlign(12);
  textCut->SetTextFont(43);
  textCut->SetTextSize(25); // Size in pixel height

  if (!(axisName.find("centrality")!=std::string::npos) && !ispO) {
    textCut->DrawLatex(xText, yText, Form("%d < cent < %d %%", (int) incMinCent, (int) incMaxCent));
    yText = yText-0.04;
  }
  if (!(axisName.find("pt")!=std::string::npos)){
    if (incMinPt==0)
      textCut->DrawLatex(xText, yText, Form("p_{T} < %g GeV", incMaxPt));
    else
      textCut->DrawLatex(xText, yText, Form("%g < p_{T} < %g GeV", incMinPt, incMaxPt));
    yText = yText-0.04;
  }
  if (!(axisName.find("rap")!=std::string::npos)) {
    textCut->DrawLatex(xText, yText, Form("%g < y < %g", -1*incMaxRap, -1*incMinRap));
    yText = yText-0.04;
  }
  if (!(axisName.find("chi2")!=std::string::npos) && !diffChi2) {
    textCut->DrawLatex(xText, yText, Form("%g < #chi^{2}_{matching} < %g", incMinChi2, incMaxChi2));
    yText = yText-0.04;
  }
  return textCut;
}
TLegend* makePlotLegend(RooPlot* frame, map<string, vector<string>> legendEntries, double xmin, double ymin, double xmax, double ymax) {
  TLegend *legend_lines = new TLegend(xmin, ymin, xmax, ymax); // Define the legend position and size
  legend_lines->SetBorderSize(0);
  legend_lines->SetFillStyle(0);
  legend_lines->SetTextAlign(12);
  legend_lines->SetTextFont(43);
  legend_lines->SetTextSize(17);
  
  for (const auto& [key, vec] : legendEntries) {
    legend_lines->AddEntry(frame->RooPlot::findObject(key.c_str()), vec[0].c_str(), vec[1].c_str()); }
  return legend_lines;
}
