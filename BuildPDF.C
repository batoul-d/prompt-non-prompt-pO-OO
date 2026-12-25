// Author: Batoul Diab, Paul Veen
#include <vector>
#include <stdio.h>
#include <iostream>
#include <algorithm>
#include "TF1.h"

#include "RooCategory.h"
#include "RooNumIntConfig.h"
#include "RooPlotable.h"
#include "RooRealVar.h"
#include "RooKeysPdf.h"
#include "RooHistPdf.h"
#include "RooDataHist.h"
#include "TH1D.h"
#include "RooAbsReal.h"
#include "RooGaussian.h"
#include "RooUniform.h"
#include "RooPlot.h"
#include "RooDataHist.h"
#include "RooHist.h"
#include "RooDataSet.h"
#include "RooArgList.h"
#include "RooAddPdf.h"
#include "RooPoisson.h"
#include "RooExponential.h"
#include "RooFormulaVar.h"
#include "RooBifurGauss.h"
#include "RooExtendPdf.h"
#include "RooFitResult.h"
#include "RooWorkspace.h"
#include "RooPolynomial.h"
#include "RooFormulaVar.h"
#include "RooAddModel.h"
#include "RooMinimizer.h"
#include <memory>
#include <cmath>

#include "inputUtils.h"

//using namespace RooFit;
//using namespace std;

void buildPDF_mass(RooWorkspace* ws, map<string, string> parIni, bool isMC);
void buildPDF_tauzRes(RooWorkspace* ws, map<string, string> parIni);
void buildPDF_tauzSig(RooWorkspace* ws, map<string, string> parIni);
void buildPDF_tauzSigOneGaussian(RooWorkspace* ws, map<string, string> parIni);

void buildPDF_tauzBkg(RooWorkspace* ws, map<string, string> parIni);
void buildPDF_tauzTrue(RooWorkspace* ws, map<string, string> parIni);
void buildPDF_2D(RooWorkspace* ws, bool isMC);
void setDefaultParameters(map<string, string>& parIni, double nEntriesDS);

// ---------------------------------------------------------------------------------------------
// Multi-Gaussian tauz resolution models:
//   Gauss2, Gauss3, Gauss4                 -> all Gaussians share mean_tauzRes (fixed to xMaxRes)
//   Gauss2VarMeans, Gauss3VarMeans, Gauss4VarMeans -> Gaussian i has its own mean<i>_tauzRes
// The model can differ per pT bin (model_tauzRes per row of the config), e.g. Gauss2VarMeans (core + tail)
// at high pT where the middle Gaussians carry no events.
// ---------------------------------------------------------------------------------------------
int nGaussTauzRes(map<string, string>& parIni) {
  const string& m = parIni["model_tauzRes"];
  if (m == "Gauss2" || m == "Gauss2VarMeans") return 2;
  if (m == "Gauss3" || m == "Gauss3VarMeans") return 3;
  if (m == "Gauss4" || m == "Gauss4VarMeans") return 4;
  return 0; // CB, extCB
}
bool keysTauzBkg(map<string, string>& parIni) { return parIni["modelNpr_tauzBkg"].rfind("Keys", 0) == 0; }
void buildKeysTauzBkg(RooWorkspace* ws, map<string, string>& parIni);
bool varMeansTauzRes(map<string, string>& parIni) {
  const string& m = parIni["model_tauzRes"];
  return m.size() > 8 && m.compare(m.size() - 8, 8, "VarMeans") == 0;
}
// Resolution fit, 1st step (tauz < xMaxRes only): with variable means every mean<i>_tauzRes is PINNED.
// On one side of the peak a Gaussian mean is degenerate with its width/fraction: free means ran to
// their limits and the widths/fractions compensated (f1 > f0, means at 0). Same strategy as
// SUBARooFitter::EstimateModelResolution: means held in the half-range fit, they float only in the
// full-range non-prompt (2nd step) fit, see fixParPDF.
//   all means are pinned at their config start value (pp-like: increasingly negative with width).
//   The core mean is NOT taken from xMaxRes: xMaxRes is searched in [-0.0015, 0] mm only and is ~0,
//   while the 2nd step finds the core at -0.01..-0.03 mm. A core pinned 0.02 mm too far right biases
//   the widths of the left-side fit, which then stay fixed in the 2nd step (pulls -4/+4 at the peak).
//   Set the per-bin config start of mean0/mean1 to the 2nd-step result of a previous run.
void initVarMeansTauzRes(RooWorkspace* ws, map<string, string>& parIni, double xMaxRes) {
  if (!varMeansTauzRes(parIni)) return;
  cout << "[INFO] xMaxRes = " << xMaxRes << " mm is not used for the VarMeans means" << endl;
  for (int i = 0; i < nGaussTauzRes(parIni); i++) {
    RooRealVar* m = ws->var(Form("mean%d_tauzRes", i));
    if (!m) { cout << "[ERROR] mean" << i << "_tauzRes not found in workspace" << endl; continue; }
    m->setConstant(kTRUE);
    cout << "[INFO] " << m->GetName() << " pinned at " << m->getVal() << " for the 1st step, range = [" << m->getMin() << ", " << m->getMax() << "]" << endl;
  }
}

void BuildPDF(RooWorkspace* ws, map<string, string>& parIni, bool isMC, bool fitMass, bool fitTauz) {
  setDefaultParameters(parIni, ws->data("data")->numEntries());

  cout<<"[INFO] number of entries in the dataset = "<<ws->data("data")->numEntries()<<endl;
  
  for(auto it = parIni.cbegin(); it != parIni.cend(); ++it) {
    if(it->first.find("fit")!=std::string::npos || it->first.find("model")!=std::string::npos) continue;
    // Empty cell: the parameter is not used by the model of this bin (e.g. fewer Gaussians)
    if (removeSurroundingBrackets(it->second).find_first_not_of(" \t") == std::string::npos) continue;
    
    RooRealVar* var (0x0);
    // read the initial parameter string and get the initial values
    
    char delimiter = ',';
    std::string processedInput = removeSurroundingBrackets(it->second);
    std::vector<std::string> substrings = splitString(processedInput, delimiter);
    if (substrings.size() == 3) {
      // cout <<"[INFO] Let's treat variable "<<it->first<<" with values "<<substrings[0]<<", "<<substrings[1]<<", "<<substrings[2]<<endl;
      var = new RooRealVar(it->first.c_str(),it->first.c_str(), std::stof(substrings[0]), std::stof(substrings[1]), std::stof(substrings[2]));
    }
    else if (substrings.size() == 1)
      var = new RooRealVar(it->first.c_str(),it->first.c_str(), std::stof(substrings[0]));
    else { cout <<"[ERROR] This initial parameter does not have the correct number of values."<<endl; continue;}

    ws->import(*var);
  }

  if (fitMass) buildPDF_mass(ws, parIni, isMC);
  if (fitTauz) {
    buildPDF_tauzRes(ws, parIni);
    buildPDF_tauzSig(ws, parIni);
    buildPDF_tauzSigOneGaussian(ws, parIni);
    if (!isMC) buildPDF_tauzBkg(ws, parIni);
    //else buildPDF_tauzTrue(ws, parIni);
  }
  if (fitMass && fitTauz) {
    buildPDF_2D(ws, isMC);
  }
}

void buildPDF_mass(RooWorkspace* ws, map<string, string> parIni, bool isMC){
    ws->factory("expr::mean_psi2s('mean_mass + 0.589188', mean_mass)"); // 0.589188 is the m_psi2 - m_jpsi according to PDG
   
  if (parIni["modelBkg_mass"] == "Uniform") {
    ws->factory("Uniform::bkgUni_mass(mass)");
    ws->factory("RooExtendPdf::bkgPDF_mass(bkgUni_mass, fBkg_mass)");
  }
  else if (parIni["modelBkg_mass"] == "ChevPol1") {
    ws->factory("RooChebychev::bkgChev_mass(mass, {c0_mass, c1_mass})");
    ws->factory("RooExtendPdf::bkgPDF_mass(bkgChev_mass, fBkg_mass)");
  }
  else if (parIni["modelBkg_mass"] == "ChevPol2") {
    ws->factory("RooChebychev::bkgChev_mass(mass, {c0_mass, c1_mass, c2_mass})");
    ws->factory("RooExtendPdf::bkgPDF_mass(bkgChev_mass, fBkg_mass)");
  }
  else if (parIni["modelBkg_mass"] == "ChevPol3") {
    ws->factory("RooChebychev::bkgChev_mass(mass, {c0_mass, c1_mass, c2_mass, c3_mass})");
    ws->factory("RooExtendPdf::bkgPDF_mass(bkgChev_mass, fBkg_mass)");
  }
  else if (parIni["modelBkg_mass"] == "ChevPol4") {
    ws->factory("RooChebychev::bkgChev_mass(mass, {c0_mass, c1_mass, c2_mass, c3_mass, c4_mass})");
    ws->factory("RooExtendPdf::bkgPDF_mass(bkgChev_mass, fBkg_mass)");
  }
  else if (parIni["modelBkg_mass"] == "ChevVarPol3") { // 'var' means we can use it for iterative fitting (parameters constant)
    ws->Print();
    ws->factory("RooChebychev::bkgChev_mass(mass, {c0_mass, c1_mass, c2_mass, c3_mass})");
    ws->factory("RooExtendPdf::bkgPDF_mass(bkgChev_mass, fBkg_mass)");
    // Set coefficients constant, except first (to be released order-by-order later depending on the fit chi2)
    for (int i = 1; i <= 3; ++i) {
      RooRealVar* coeff = ws->var(Form("c%d_mass", i));
      if (coeff) coeff->setConstant(kTRUE);
    }
    ws->Print();
  }
  else if (parIni["modelBkg_mass"] == "ChevVarPol6") { // 'var' means we can use it for iterative fitting (parameters constant)
    ws->Print();
    ws->factory("RooChebychev::bkgChev_mass(mass, {c0_mass, c1_mass, c2_mass, c3_mass, c4_mass, c5_mass, c6_mass})");
    ws->factory("RooExtendPdf::bkgPDF_mass(bkgChev_mass, fBkg_mass)");
    // Set coefficients constant, except first (to be released order-by-order later depending on the fit chi2)
    for (int i = 1; i <= 6; ++i) {
      RooRealVar* coeff = ws->var(Form("c%d_mass", i));
      if (coeff) coeff->setConstant(kTRUE);
    }
    ws->Print();
  }
  else if (parIni["modelBkg_mass"] == "VWG") {
    ws->factory("VWGPdf::bkgVWG_mass(mass, A_mass, B_mass, C_mass)");
    ws->factory("RooExtendPdf::bkgPDF_mass(bkgVWG_mass, fBkg_mass)");
  }
  else if (parIni["modelBkg_mass"] == "Exp") { // exp(expA * m)
    ws->factory("Exponential::bkgExp_mass(mass, expA_mass)");
    ws->factory("RooExtendPdf::bkgPDF_mass(bkgExp_mass, fBkg_mass)");
  }
  else if (parIni["modelBkg_mass"] == "DoubleExp") { // fExp * exp(expA * m) + (1 - fExp) * exp(expB * m)
    ws->factory("Exponential::bkgExpA_mass(mass, expA_mass)");
    ws->factory("Exponential::bkgExpB_mass(mass, expB_mass)");
    ws->factory("SUM::bkgDExp_mass(fExp_mass*bkgExpA_mass, bkgExpB_mass)");
    ws->factory("RooExtendPdf::bkgPDF_mass(bkgDExp_mass, fBkg_mass)");
  }
  else if (parIni["modelBkg_mass"] == "ExpPowLaw") { // m^(-powN) * exp(expA * m)
    ws->factory("EXPR::bkgExpPow_mass('pow(mass, -powN_mass) * exp(expA_mass * mass)', mass, powN_mass, expA_mass)");
    ws->factory("RooExtendPdf::bkgPDF_mass(bkgExpPow_mass, fBkg_mass)");
  }
  else if (parIni["modelBkg_mass"] != "Uniform" && parIni["modelBkg_mass"].rfind("Chev", 0) != 0 && parIni["modelBkg_mass"] != "VWG") {
    cout << "[ERROR] Unknown modelBkg_mass = " << parIni["modelBkg_mass"] << endl;
  }

  if (parIni["modelSig_mass"] == "Gauss") {
    ws->factory("RooGaussian::jpsiGaus_mass(mass, mean_mass, sigma_mass)");
    ws->factory("RooExtendPdf::jpsiPDF_mass(jpsiGaus_mass, fJpsi_mass)");
    ws->factory("RooGaussian::psi2sGaus_mass(mass, mean_psi2s, sigma_mass)");
    ws->factory("RooExtendPdf::psi2sPDF_mass(psi2sGaus_mass, fPsi2s_mass)");
  }
  else if (parIni["modelSig_mass"] == "extCB") {
    ws->factory("RooExtCBShape::jpsiExtCB_mass(mass, mean_mass, sigma_mass, alpha0_mass, n0_mass, alpha1_mass, n1_mass)");
    ws->factory("RooExtendPdf::jpsiPDF_mass(jpsiExtCB_mass, fJpsi_mass)");
    ws->factory("RooExtCBShape::psi2sExtCB_mass(mass, mean_psi2s, sigma_mass, alpha0_mass, n0_mass, alpha1_mass, n1_mass)");
    ws->factory("RooExtendPdf::psi2sPDF_mass(psi2sExtCB_mass, fPsi2s_mass)");
  }
  
  // Combine the components into a composite model
  RooAddPdf* totPDF_mass = new RooAddPdf ("totPDF_mass", "model for mass fit", RooArgList(*ws->pdf("jpsiPDF_mass"), *ws->pdf("psi2sPDF_mass"), *ws->pdf("bkgPDF_mass")));
  // if (isMC) totPDF_mass = new RooAddPdf ("totPDF_mass", "model for mass fit", RooArgList(*ws->pdf("jpsiPDF_mass")));
  if (isMC) totPDF_mass = new RooAddPdf ("totPDF_mass", "model for mass fit", RooArgList(*ws->pdf("jpsiPDF_mass"), *ws->pdf("psi2sPDF_mass")));
  ws->import(*totPDF_mass);

}

void buildPDF_tauzRes(RooWorkspace* ws, map<string, string> parIni){
  // RooRealVar xMaxRes("xMaxRes", "xMaxRes", 0, -0.02, 0.02);
  // ws->import(xMaxRes);
  if (parIni["model_tauzRes"] == "extCB") {
    ws->factory("RooExtCBShape::tauzResPDF(tauz, mean_tauzRes, sigma_tauzRes, alpha_tauzRes, n_tauzRes, alpha_tauzRes, n_tauzRes)");
  }
  else if (parIni["model_tauzRes"] == "CB") {
    ws->factory("RooCBShape::tauzResPDF(tauz, mean_tauzRes, sigma_tauzRes, alpha_tauzRes, n_tauzRes)");
  }
  else if (parIni["model_tauzRes"] == "Gauss2") {
    ws->factory("Gaussian::gauss0_tauzRes(tauz, mean_tauzRes, sigma0_tauzRes)");
    ws->factory("Gaussian::gauss1_tauzRes(tauz, mean_tauzRes, sigma1_tauzRes)");
    ws->factory("SUM::tauzResPDF(fGaus0_tauzRes*gauss0_tauzRes, gauss1_tauzRes)");

    ws->factory("RooGaussModel::gauss0(tauz, mean_tauzRes, sigma0_tauzRes)");
    ws->factory("RooGaussModel::gauss1(tauz, mean_tauzRes, sigma1_tauzRes)");

    ws->factory("RooAddModel::tauzResModel({gauss0, gauss1},{fGaus0_tauzRes})");
  }
  else if (parIni["model_tauzRes"] == "Gauss3") {
    ws->factory("Gaussian::gauss0_tauzRes(tauz, mean_tauzRes, sigma0_tauzRes)");
    ws->factory("Gaussian::gauss1_tauzRes(tauz, mean_tauzRes, sigma1_tauzRes)");
    ws->factory("Gaussian::gauss2_tauzRes(tauz, mean_tauzRes, sigma2_tauzRes)");
    ws->factory("expr::fGaus1m01_tauzRes('1 - (fGaus0_tauzRes + fGaus1_tauzRes)', {fGaus0_tauzRes, fGaus1_tauzRes})");
    ws->factory("SUM::tauzResPDF(fGaus0_tauzRes*gauss0_tauzRes, fGaus1_tauzRes*gauss1_tauzRes, gauss2_tauzRes)");
    
    ws->factory("RooGaussModel::gauss0(tauz, mean_tauzRes, sigma0_tauzRes)");
    ws->factory("RooGaussModel::gauss1(tauz, mean_tauzRes, sigma1_tauzRes)");
    ws->factory("RooGaussModel::gauss2(tauz, mean_tauzRes, sigma2_tauzRes)");

    ws->factory("RooAddModel::tauzResModel({gauss0, gauss1, gauss2},{fGaus0_tauzRes, fGaus1_tauzRes})");
  }
  else if (parIni["model_tauzRes"] == "Gauss2VarMeans") {
    ws->factory("Gaussian::gauss0_tauzRes(tauz, mean0_tauzRes, sigma0_tauzRes)");
    ws->factory("Gaussian::gauss1_tauzRes(tauz, mean1_tauzRes, sigma1_tauzRes)");
    ws->factory("SUM::tauzResPDF(fGaus0_tauzRes*gauss0_tauzRes, gauss1_tauzRes)");

    ws->factory("RooGaussModel::gauss0(tauz, mean0_tauzRes, sigma0_tauzRes)");
    ws->factory("RooGaussModel::gauss1(tauz, mean1_tauzRes, sigma1_tauzRes)");

    ws->factory("RooAddModel::tauzResModel({gauss0, gauss1},{fGaus0_tauzRes})");
  }
  else if (parIni["model_tauzRes"] == "Gauss3VarMeans") {
    ws->factory("Gaussian::gauss0_tauzRes(tauz, mean0_tauzRes, sigma0_tauzRes)");
    ws->factory("Gaussian::gauss1_tauzRes(tauz, mean1_tauzRes, sigma1_tauzRes)");
    ws->factory("Gaussian::gauss2_tauzRes(tauz, mean2_tauzRes, sigma2_tauzRes)");
    ws->factory("expr::fGaus1m01_tauzRes('1 - (fGaus0_tauzRes + fGaus1_tauzRes)', {fGaus0_tauzRes, fGaus1_tauzRes})");
    ws->factory("SUM::tauzResPDF(fGaus0_tauzRes*gauss0_tauzRes, fGaus1_tauzRes*gauss1_tauzRes, gauss2_tauzRes)");
    
    ws->factory("RooGaussModel::gauss0(tauz, mean0_tauzRes, sigma0_tauzRes)");
    ws->factory("RooGaussModel::gauss1(tauz, mean1_tauzRes, sigma1_tauzRes)");
    ws->factory("RooGaussModel::gauss2(tauz, mean2_tauzRes, sigma2_tauzRes)");

    ws->factory("RooAddModel::tauzResModel({gauss0, gauss1, gauss2},{fGaus0_tauzRes, fGaus1_tauzRes})");
  }
  else if (parIni["model_tauzRes"] == "Gauss4") {
  ws->factory("Gaussian::gauss0_tauzRes(tauz, mean_tauzRes, sigma0_tauzRes)");
  ws->factory("Gaussian::gauss1_tauzRes(tauz, mean_tauzRes, sigma1_tauzRes)");
  ws->factory("Gaussian::gauss2_tauzRes(tauz, mean_tauzRes, sigma2_tauzRes)");
  ws->factory("Gaussian::gauss3_tauzRes(tauz, mean_tauzRes, sigma3_tauzRes)");
  ws->factory("expr::fGaus1m012_tauzRes('1 - (fGaus0_tauzRes + fGaus1_tauzRes + fGaus2_tauzRes)', {fGaus0_tauzRes, fGaus1_tauzRes, fGaus2_tauzRes})");
  ws->factory("SUM::tauzResPDF(fGaus0_tauzRes*gauss0_tauzRes, fGaus1_tauzRes*gauss1_tauzRes, fGaus2_tauzRes*gauss2_tauzRes, fGaus1m012_tauzRes*gauss3_tauzRes)");

  ws->factory("RooGaussModel::gauss0(tauz, mean_tauzRes, sigma0_tauzRes)");
  ws->factory("RooGaussModel::gauss1(tauz, mean_tauzRes, sigma1_tauzRes)");
  ws->factory("RooGaussModel::gauss2(tauz, mean_tauzRes, sigma2_tauzRes)");
  ws->factory("RooGaussModel::gauss3(tauz, mean_tauzRes, sigma3_tauzRes)");

  ws->factory("RooAddModel::tauzResModel({gauss0, gauss1, gauss2, gauss3}, {fGaus0_tauzRes, fGaus1_tauzRes, fGaus2_tauzRes})");
  }
  else if (parIni["model_tauzRes"] == "Gauss4VarMeans") {
    ws->factory("Gaussian::gauss0_tauzRes(tauz, mean0_tauzRes, sigma0_tauzRes)");
    ws->factory("Gaussian::gauss1_tauzRes(tauz, mean1_tauzRes, sigma1_tauzRes)");
    ws->factory("Gaussian::gauss2_tauzRes(tauz, mean2_tauzRes, sigma2_tauzRes)");
    ws->factory("Gaussian::gauss3_tauzRes(tauz, mean3_tauzRes, sigma3_tauzRes)");
    ws->factory("expr::fGaus1m012_tauzRes('1 - (fGaus0_tauzRes + fGaus1_tauzRes + fGaus2_tauzRes)', {fGaus0_tauzRes, fGaus1_tauzRes, fGaus2_tauzRes})");
    ws->factory("SUM::tauzResPDF(fGaus0_tauzRes*gauss0_tauzRes, fGaus1_tauzRes*gauss1_tauzRes, fGaus2_tauzRes*gauss2_tauzRes, fGaus1m012_tauzRes*gauss3_tauzRes)");

    ws->factory("RooGaussModel::gauss0(tauz, mean0_tauzRes, sigma0_tauzRes)");
    ws->factory("RooGaussModel::gauss1(tauz, mean1_tauzRes, sigma1_tauzRes)");
    ws->factory("RooGaussModel::gauss2(tauz, mean2_tauzRes, sigma2_tauzRes)");
    ws->factory("RooGaussModel::gauss3(tauz, mean3_tauzRes, sigma3_tauzRes)");

    ws->factory("RooAddModel::tauzResModel({gauss0, gauss1, gauss2, gauss3}, {fGaus0_tauzRes, fGaus1_tauzRes, fGaus2_tauzRes})");
  }
  else {
    cout << "[ERROR] Unknown model_tauzRes = " << parIni["model_tauzRes"] << endl;
  }
}
void buildPDF_tauzBkg(RooWorkspace* ws, map<string, string> parIni) {
  // Keys: non-parametric RooKeysPdf template of the sPlot background-weighted tauz distribution
  // (as in RedoSplotSignalFit.C). Nothing to fit: the template is the background tauz shape in the 2D fit.
  if (keysTauzBkg(parIni)) { buildKeysTauzBkg(ws, parIni); return; }
  if (parIni["modelNpr_tauzBkg"] == "TripleDecay") {
    ws->factory("Decay::ssdNpr_tauzBkg(tauz, lambdaDssNpr_tauzBkg, tauzResModel, RooDecay::SingleSided)");
    ws->factory("Decay::dfNpr_tauzBkg(tauz, lambdaDfNpr_tauzBkg, tauzResModel, RooDecay::Flipped)");
    ws->factory("Decay::dsdNpr_tauzBkg(tauz, lambdaDdsNpr_tauzBkg, tauzResModel, RooDecay::DoubleSided)");
    ws->factory("SUM::tauzNprBkgPDF1(fDfssNpr_tauzBkg*ssdNpr_tauzBkg, dfNpr_tauzBkg)");
    ws->factory("SUM::tauzNprBkgPDF(fDNpr_tauzBkg*tauzNprBkgPDF1, dsdNpr_tauzBkg)");
  }
  ws->factory("SUM::tauzPrBkgPDF(tauzResPDF)");
  //RooAbsPdf* tauzResPDF = ws->pdf("tauzResPDF");
  //ws->import(*tauzResPDF, Rename("tauzPrBkgPDF"));
  ws->factory("SUM::tauzBkgPDF(fb_tauzBkg*tauzNprBkgPDF, tauzPrBkgPDF)");
  
}

// RooKeysPdf template for the tauz background.
// modelNpr_tauzBkg = "Keys[,<mirror>[,<rho>[,<s>]]]", e.g. "Keys", "Keys,MirrorBoth,1.5,0.3"
//   mirror: NoMirror, MirrorLeft, MirrorRight, MirrorBoth (default), MirrorAsymLeft, MirrorAsymRight, MirrorAsymBoth
//   rho   : bandwidth scale (default 1.5; < 1 narrower kernels, > 1 smoother)
//   s     : the KDE is built in u = asinh(tauz/s) (default s = 0.3 mm; s = 0: directly in tauz). The bkg
//           tauz distribution has a ~0.1 mm peak and ~1 mm tails; in tauz one bandwidth cannot describe
//           both (rho = 1 smears the peak: pulls +-3.5 at 0-0.2 mm; small rho makes holes in the tails).
//           u stretches the peak and compresses the tails; the density is transformed back with du/dtauz.
//           s = 0.3 mm, rho = 1.5 maximise the 2-fold cross-validated sWeighted likelihood in all pT bins.
// Source: sPlotDsBkg (sPlot method) or tauzSBData (sidebands), restricted to the tauz range.
// RooKeysPdf cannot take negative weights (the adaptive bandwidth becomes NaN everywhere), and dropping
// the negative background sWeights leaves the J/psi under the background (~15% of the template).
// So two KDEs are built, one from the w > 0 events and one from the w < 0 events (with |w|), and the
// template is W+ K+(tauz) - W- K-(tauz), tabulated in 0.01 mm bins (clamped at a tiny positive value)
// and used as a RooHistPdf (2nd order interpolation).
void buildKeysTauzBkg(RooWorkspace* ws, map<string, string>& parIni) {
  RooRealVar* tauz = ws->var("tauz");
  RooAbsData* src = ws->data("sPlotDsBkg");
  if (!src) src = ws->data("tauzSBData");
  if (!src) { cout << "[ERROR] buildKeysTauzBkg: no background dataset (sPlotDsBkg / tauzSBData) in the workspace" << endl; return; }

  std::vector<std::string> opt = splitString(parIni["modelNpr_tauzBkg"], ',');
  const std::string mirrorStr = opt.size() > 1 ? opt[1] : "MirrorBoth";
  const double rho = opt.size() > 2 ? std::stod(opt[2]) : 1.5;
  const double sTr = opt.size() > 3 ? std::stod(opt[3]) : 0.3;
  auto toU = [sTr](double t) { return sTr > 0 ? std::asinh(t / sTr) : t; };
  auto jac = [sTr](double t) { return sTr > 0 ? 1. / std::sqrt(t * t + sTr * sTr) : 1.; };
  RooRealVar u("tauzKeysU", "asinh(tauz/s)", toU(tauz->getMin()), toU(tauz->getMax()));
  RooKeysPdf::Mirror mirror = RooKeysPdf::MirrorBoth;
  if (mirrorStr == "NoMirror") mirror = RooKeysPdf::NoMirror;
  else if (mirrorStr == "MirrorLeft") mirror = RooKeysPdf::MirrorLeft;
  else if (mirrorStr == "MirrorRight") mirror = RooKeysPdf::MirrorRight;
  else if (mirrorStr == "MirrorAsymLeft") mirror = RooKeysPdf::MirrorAsymLeft;
  else if (mirrorStr == "MirrorAsymRight") mirror = RooKeysPdf::MirrorAsymRight;
  else if (mirrorStr == "MirrorAsymBoth") mirror = RooKeysPdf::MirrorAsymBoth;
  else if (mirrorStr != "MirrorBoth") cout << "[WARNING] buildKeysTauzBkg: unknown mirror option " << mirrorStr << ", using MirrorBoth" << endl;

  RooDataSet dPos("keysDataPosTauzBkg", "w > 0", RooArgSet(u), RooFit::WeightVar());
  RooDataSet dNeg("keysDataNegTauzBkg", "|w|, w < 0", RooArgSet(u), RooFit::WeightVar());
  for (int i = 0; i < src->numEntries(); i++) {
    const RooArgSet* row = src->get(i);
    const double w = src->weight();
    const double t = static_cast<RooRealVar*>(row->find("tauz"))->getVal();
    if (t < tauz->getMin() || t > tauz->getMax() || w == 0) continue;
    u.setVal(toU(t));
    if (w > 0) dPos.add(RooArgSet(u), w);
    else dNeg.add(RooArgSet(u), -w);
  }
  const double wPos = dPos.sumEntries(), wNeg = dNeg.sumEntries();
  RooKeysPdf kPos("keysPosTauzBkg", "KDE of the w > 0 events", u, dPos, mirror, rho);
  std::unique_ptr<RooKeysPdf> kNeg;
  if (dNeg.numEntries() > 1) kNeg = std::make_unique<RooKeysPdf>("keysNegTauzBkg", "KDE of the w < 0 events", u, dNeg, mirror, rho);

  const int nBinsTpl = std::lround((tauz->getMax() - tauz->getMin()) / 0.01);
  TH1D hTpl("hKeysTauzBkg", "", nBinsTpl, tauz->getMin(), tauz->getMax());
  const RooArgSet nset(u);
  double vMax = 0.; int nNeg = 0;
  for (int i = 1; i <= nBinsTpl; i++) {
    const double t = hTpl.GetBinCenter(i);
    u.setVal(toU(t));
    double v = wPos * kPos.getVal(&nset);
    if (kNeg) v -= wNeg * kNeg->getVal(&nset);
    v *= jac(t);
    if (!(v > 0)) nNeg++;
    hTpl.SetBinContent(i, v);
    vMax = std::max(vMax, v);
  }
  for (int i = 1; i <= nBinsTpl; i++) if (!(hTpl.GetBinContent(i) > 1e-6 * vMax)) hTpl.SetBinContent(i, 1e-6 * vMax);

  RooDataHist dhTpl("dhKeysTauzBkg", "tauz bkg template", RooArgList(*tauz), &hTpl);
  RooHistPdf tpl("tauzBkgPDF", "RooKeysPdf tauz background template", RooArgSet(*tauz), dhTpl, 2);
  cout << "[INFO] buildKeysTauzBkg: template from " << src->GetName() << ": " << dPos.numEntries() << " events w > 0 (sum " << wPos << "), "
       << dNeg.numEntries() << " events w < 0 (sum " << -wNeg << "), mirror = " << mirrorStr << ", rho = " << rho << ", s = " << sTr
       << ", " << nNeg << "/" << nBinsTpl << " bins clamped (W+K+ - W-K- <= 0)" << endl;
  ws->import(tpl, RooFit::RecycleConflictNodes(), RooFit::Silence());
}
// legacy
// downside in new version: would have to be defined seperately for each possible resolution function...
/*
void buildPDF_tauzSig(RooWorkspace* ws, map<string, string> parIni){
  if (parIni["modelNpr_tauzSig"]=="SingleSidedDecay"){
    ws->factory("Decay::tauzNprSigPDF(tauz, lambdaDssNpr_tauzSig, tauzResModel, RooDecay::SingleSided)");
  }
  ws->factory("SUM::tauzPrSigPDF(tauzResPDF)");
  ws->factory("SUM::tauzSigPDF(fb_tauzSig*tauzNprSigPDF, tauzPrSigPDF)");
}
*/
void buildPDF_tauzSig(RooWorkspace* ws, map<string, string> parIni) {
  if (parIni["modelNpr_tauzSig"] == "SingleSidedDecay") {
    // resolution Gaussians: one decay per Gaussian, same fractions as the prompt resolution
    const int nGauss = nGaussTauzRes(parIni); // 2, 3 or 4 (also VarMeans)
    for (int i = 0; i < nGauss; i++) ws->factory(Form("Decay::tauzNprGaus%d(tauz, lambdaDssNpr_tauzSig, gauss%d, RooDecay::SingleSided)", i, i));

    // non-prompt
    if (nGauss == 4) { ws->factory("SUM::tauzNprSigPDF(fGaus0_tauzRes*tauzNprGaus0, fGaus1_tauzRes*tauzNprGaus1, fGaus2_tauzRes*tauzNprGaus2, fGaus1m012_tauzRes*tauzNprGaus3)"); }
    else if (nGauss == 3) { ws->factory("SUM::tauzNprSigPDF(fGaus0_tauzRes*tauzNprGaus0, fGaus1_tauzRes*tauzNprGaus1, tauzNprGaus2)"); }
    else { ws->factory("SUM::tauzNprSigPDF(fGaus0_tauzRes*tauzNprGaus0, tauzNprGaus1)"); }

    // resolution Gaussians: different approach
    // also comment out the 3 Gaussians above
    // This approach is typically not chosen because you cannot draw the individual Gaussians
    // Results are identical anyways
    // ws->factory("Decay::tauzNprSigPDF(tauz, lambdaDssNpr_tauzSig, tauzResModel, RooDecay::SingleSided)");

    // prompt
    ws->factory("SUM::tauzPrSigPDF(tauzResPDF)");
    // sum
    ws->factory("SUM::tauzSigPDF(b_jpsi_tauzMass*tauzNprSigPDF, tauzPrSigPDF)"); // changed fb
  }
}

void buildPDF_tauzSigOneGaussian(RooWorkspace* ws, map<string, string> parIni) {
  if (parIni["modelNpr_tauzSig"] == "SingleSidedDecay") {
    ws->factory("SUM::tauzNprSigPDFoneGaussian(tauzNprGaus0)");
    // sum: np (gauss0 only) + prompt
    ws->factory("SUM::tauzSigPDFoneGaussian(b_jpsi_tauzMass*tauzNprSigPDFoneGaussian, tauzPrSigPDF)"); // changed fb
  }
}

void buildPDF_2D(RooWorkspace* ws, bool isMC) {  
  ws->factory("PROD::tauzMassPrJpsiPDF(tauzPrSigPDF, jpsiPDF_mass)");
  ws->factory("PROD::tauzMassNprJpsiPDF(tauzNprSigPDF, jpsiPDF_mass)");
  ws->factory("SUM::tauzMassTotJpsiPDF(b_jpsi_tauzMass*tauzMassNprJpsiPDF, tauzMassPrJpsiPDF)");

  ws->factory("PROD::tauzMassPrPsi2sPDF(tauzPrSigPDF, psi2sPDF_mass)");
  ws->factory("PROD::tauzMassNprPsi2sPDF(tauzNprSigPDF, psi2sPDF_mass)");
  ws->factory("SUM::tauzMassTotPsi2sPDF(b_psi2s_tauzMass*tauzMassNprPsi2sPDF, tauzMassPrPsi2sPDF)");

  // The mass components are RooExtendPdfs carrying the 1D yields (fJpsi_mass, fPsi2s_mass, fBkg_mass).
  // In the 2D model the yields are fJpsi/fPsi2s/fBkg_tauzMass, so the 1D yields have no effect on the
  // likelihood. Left floating, they are flat directions: HESSE finds a zero 2nd derivative, returns a
  // non-positive-definite matrix and every 2D error comes out as 0. Freeze them.
  for (const char* yieldName : {"fJpsi_mass", "fPsi2s_mass", "fBkg_mass"}) {
    if (RooRealVar* y = ws->var(yieldName)) y->setConstant(kTRUE);
  }

  if (!isMC) {
    if (!ws->pdf("tauzPrBkgPDF")) {
      // RooKeysPdf template (modelNpr_tauzBkg = Keys): the background tauz shape is the template itself
      ws->factory("PROD::tauzMassTotBkgPDF(tauzBkgPDF, bkgPDF_mass)");
    }
    else {
      ws->factory("PROD::tauzMassPrBkgPDF(tauzPrBkgPDF, bkgPDF_mass)");
      ws->factory("PROD::tauzMassNprBkgPDF(tauzNprBkgPDF, bkgPDF_mass)");
      ws->factory("SUM::tauzMassTotBkgPDF(fb_tauzBkg*tauzMassNprBkgPDF, tauzMassPrBkgPDF)"); // b_bkg_tauzMass
    }
    
    ws->factory("SUM::totPDF_2D(fJpsi_tauzMass*tauzMassTotJpsiPDF, fPsi2s_tauzMass*tauzMassTotPsi2sPDF, fBkg_tauzMass*tauzMassTotBkgPDF)");
  }
  else {
    ws->factory("SUM::totPDF_2D(fJpsi_tauzMass*tauzMassTotJpsiPDF, fPsi2s_tauzMass*tauzMassTotPsi2sPDF)");
  }
}

void setDefaultParameters(map<string, string>& parIni, double nEntriesDS) {
  // TODO: nly define the parameters if they will be used in one of the fit models
  std::map<std::string, std::string> modelMap;
  modelMap["modelBkg_mass"] = "ChevPol2";
  modelMap["modelSig_mass"] = "extCB";
  modelMap["model_tauzRes"] = "Gauss3";
  modelMap["modelNpr_tauzBkg"] = "TripleDecay";
  modelMap["modelNpr_tauzSig"] = "SingleSidedDecay";
  
  std::map<std::string, std::vector<double>> varMap;
  varMap["b_jpsi_tauzMass"] = {0.2, 0.01, 0.5};
  varMap["b_psi2s_tauzMass"] = {0.2, 0.01, 1};
  varMap["b_bkg_tauzMass"] = {0.2, 0.01, 1};
  varMap["fJpsi_tauzMass"] = {0.01*nEntriesDS, 0, 2.0*nEntriesDS};
  varMap["fPsi2s_tauzMass"] = {0.0001*nEntriesDS, 0, 2.0*nEntriesDS};
  varMap["fBkg_tauzMass"] = {0.1*nEntriesDS, 0, 2.0*nEntriesDS};
  
  varMap["fJpsi_mass"] = {0.01*nEntriesDS, 0, 2.0*nEntriesDS}; // upper bound can be increased if MC fits are not converging
  // psi(2S): at most 3% of all dimuons in the mass window (physical yield < 1%). The old 20% let the
  // psi(2S) Gaussian fill a dip of a badly converged background (pO 0-20 GeV ChevPol2: N = 1110 = 6%).
  varMap["fPsi2s_mass"] = {0.002*nEntriesDS, 0, 0.03*nEntriesDS};
  varMap["fBkg_mass"] = {0.1*nEntriesDS, 0, 2.0*nEntriesDS};
  
  varMap["mean_mass"] = {3.096, 2.95, 3.2};
  varMap["sigma_mass"] = {0.02, 0, 0.1};
  varMap["alpha0_mass"] = {1., 0, 5};
  varMap["n0_mass"] = {3., 0, 5};
  varMap["alpha1_mass"] = {1., 0, 5};
  varMap["n1_mass"] = {3., 0, 5};

  if (parIni["modelBkg_mass"] == "ChevPol1" || parIni["modelBkg_mass"] == "ChevPol2" || parIni["modelBkg_mass"] == "ChevPol3" || parIni["modelBkg_mass"] == "ChevPol4" || parIni["modelBkg_mass"] == "ChevPol5" || parIni["modelBkg_mass"] == "ChevPol6") {
    varMap["c0_mass"] = {0, -2, 2};
    varMap["c1_mass"] = {0, -2, 2};
    varMap["c2_mass"] = {0, -2, 2};
    varMap["c3_mass"] = {0, -2, 2};
    varMap["c4_mass"] = {0, -2, 2};
  }
  
  if (parIni["modelBkg_mass"] == "VWG") {
    varMap["A_mass"] = {2.0, 0.0, 10.3};
    varMap["B_mass"] = {0.2, 0.0001, 10.0};
    varMap["C_mass"] = {0.5, -1.0, 10.0};
  }

  // Exponential-type backgrounds (mass in GeV/c^2, fit range 2.4-4 GeV/c^2).
  // DoubleExp: expA is the steep low-mass component, expB the slow tail. Separate ranges stop them swapping.
  if (parIni["modelBkg_mass"] == "Exp" || parIni["modelBkg_mass"] == "ExpPowLaw") {
    varMap["expA_mass"] = {-1.0, -10.0, 5.0};
  }
  if (parIni["modelBkg_mass"] == "DoubleExp") {
    varMap["expA_mass"] = {-3.0, -15.0, -0.5};
    varMap["expB_mass"] = {-0.5, -3.0, 3.0};
    varMap["fExp_mass"] = {0.5, 0.0, 1.0};
  }
  if (parIni["modelBkg_mass"] == "ExpPowLaw") {
    varMap["powN_mass"] = {2.0, -10.0, 20.0};
  }

  // All tau_z lengths below (means, widths, decay lengths) are in mm (= c * old ns values, c = 299.792458 mm/ns)
  // TODO: uncomment these blocks after 2nd step fits are validated!!!
  varMap["xMaxRes"] = {0, -0.05996, 0.05996};
  varMap["mean_tauzRes"] = {0, -0.05996, 0.05996};
  // varMap["mean_tauzRes"] = {0, -0.05996, 2.3983}; // upper bound only relevant for MC (2.4 mm is good choice)
  if (parIni["model_tauzRes"] == "extCB" || parIni["model_tauzRes"] == "CB") {
    varMap["sigma_tauzRes"] = {0.13491, 0.05996, 0.29979};
    varMap["alpha_tauzRes"] = {1, 0., 3};
    varMap["n_tauzRes"] = {1.5, 0., 10};
  }
  const int nGauss = nGaussTauzRes(parIni);
  if (nGauss >= 2) {
    varMap["sigma0_tauzRes"] = {0.13491, 0.05996, 0.29979};
    varMap["sigma1_tauzRes"] = {0.13491, 0.05996, 0.29979};
    varMap["fGaus0_tauzRes"] = {0.7, 0.4, 1};
  }
  if (nGauss >= 3) {
    varMap["sigma2_tauzRes"] = {0.13491, 0.05996, 0.29979};
    varMap["fGaus1_tauzRes"] = {0.2, 0, 0.4};
  }
  if (nGauss >= 4) {
    varMap["sigma3_tauzRes"] = {0.13491, 0.05996, 0.89938};
    varMap["fGaus2_tauzRes"] = {0.05, 0, 1};
  }
  // Variable means (Gauss3VarMeans / Gauss4VarMeans), only used when the config has no value.
  // Based on the pp l_z resolution fits: the core mean is ~0 and the wider Gaussians have increasingly
  // negative means (pp: -0.003, -0.06, -0.10, -0.9 mm). Upper bound 0 for the non-core means, so a wide
  // Gaussian cannot shift to positive tau_z and absorb the non-prompt component.
  // All means are pinned at these start values in the 1st step (initVarMeansTauzRes).
  if (varMeansTauzRes(parIni)) {
    const double meanIni[4][3] = {{-0.005, -0.03, 0.01}, {-0.05, -0.15, 0}, {-0.1, -0.5, 0}, {-0.7, -1.5, 0}};
    for (int i = 0; i < nGauss; i++) {
      // the last (widest) Gaussian always gets the tail values
      const int k = (i == nGauss - 1) ? 3 : i;
      varMap[Form("mean%d_tauzRes", i)] = {meanIni[k][0], meanIni[k][1], meanIni[k][2]};
    }
  }

  // varMap["fb_tauzSig"] = {0.1, 0.1, 0.6};
  varMap["lambdaDssNpr_tauzSig"] = {0.41971, 0.029979, 1.4990};
  
  // tauz background (TripleDecay). Same for every pT bin for now.
  // Old limits: fractions stuck at 0.2/0.9 and lambdas stuck at 0.08 ns = 24 mm (OO, Dec 2026).
  //  - The fractions are physical in [0, 1]; the old [0.2, 0.9(5)] walls were hit.
  //  - The old lambda starts (9-16.5 mm) are longer than the +-6 mm fit window: the exponential
  //    is flat there, the gradient vanishes and MIGRAD drifts to the 24 mm wall. The data tails fall with
  //    ~1.5-3 mm and the core with ~0.3 mm, so start there.
  //  - Upper limit 9 mm (1.5x the window half-width): beyond that the component is flat anyway.
  //  - The double-sided decay describes the narrow core, the single-sided/flipped ones the longer tails.
  //    Giving them different ranges stops them from swapping roles between bins.
  //  - Lower limits are raised further by protectDecayLambdas() if the resolution is wide.
  varMap["fDfssNpr_tauzBkg"] = {0.5, 0., 1.};
  varMap["fDNpr_tauzBkg"] = {0.5, 0., 1.};
  varMap["fb_tauzBkg"] = {0.5, 0., 1.};
  varMap["lambdaDssNpr_tauzBkg"] = {1.4990, 0.29979, 8.9938};
  varMap["lambdaDfNpr_tauzBkg"] = {1.4990, 0.29979, 8.9938};
  varMap["lambdaDdsNpr_tauzBkg"] = {0.35975, 0.089938, 1.4990};

  for (auto it = varMap.begin(); it != varMap.end(); ++it) {
    cout << "[INFO] adding the input file parameters for " << it->first << endl;
    if (parIni.count(it->first)==0 || parIni[it->first]=="") {
      cout << "[INFO] this parameter does not exist in the input files so adding it now" << endl;
      parIni[it->first] = Form("[%f,%f,%f]", it->second[0], it->second[1], it->second[2]);
      cout << "[Info] added "<<it->first<<" = "<< parIni[it->first] << endl;
    }
  }

  for (auto it = modelMap.begin(); it != modelMap.end(); ++it) {
    if (parIni.count(it->first)==0 || parIni[it->first]=="") {
      cout<<"[INFO] this fit model does not exist in the input files so adding it now"<<endl;
      parIni[it->first] = it->second;
    }
  }
}

void fixParPDF(RooWorkspace* ws, RooFitResult* fitResult, map<string, string> &parIni, bool ispO, string rangeLabel, const char *caseName, bool fromMassPDF, bool fromTauzResPDF, bool fromNpTauzResPDF, bool fromTauzBkgPDF, bool biasLambdaPar) {
  std::vector<std::string> fixedPars;
  std::vector<std::string> biasedPars; // used as input for 2nd step of resolution fit
  std::vector<std::string> startPars;  // 1D values used only as floating start values
  double bias = 0.;
  if (fromMassPDF) {
    // psi(2S) yield of the 1D mass fit: the 2D fit cannot constrain the psi(2S) (yield ~1-2% of the J/psi),
    // so its 2D yield is fixed to this value (see the 2D section in SignalExtraction.C)
    fixedPars.push_back("fPsi2s_mass");
    if (parIni["modelSig_mass"]=="Gauss") {
      fixedPars.push_back("mean_mass");
      fixedPars.push_back("sigma_mass");
    }
    else if (parIni["modelSig_mass"]=="extCB") {
      fixedPars.push_back("mean_mass");
      fixedPars.push_back("sigma_mass");
      fixedPars.push_back("alpha0_mass");
      fixedPars.push_back("n0_mass");
      fixedPars.push_back("alpha1_mass");
      fixedPars.push_back("n1_mass");
    }
    if (parIni["modelBkg_mass"]=="ChevPol1") {
      fixedPars.push_back("c0_mass");
      fixedPars.push_back("c1_mass");
    }
    else if (parIni["modelBkg_mass"]=="ChevPol2") {
      fixedPars.push_back("c0_mass");
      fixedPars.push_back("c1_mass");
      fixedPars.push_back("c2_mass");
    }
    else if (parIni["modelBkg_mass"]=="ChevPol3") {
      fixedPars.push_back("c0_mass");
      fixedPars.push_back("c1_mass");
      fixedPars.push_back("c2_mass");
      fixedPars.push_back("c3_mass");
    }
    else if (parIni["modelBkg_mass"]=="ChevPol4") {
      fixedPars.push_back("c0_mass");
      fixedPars.push_back("c1_mass");
      fixedPars.push_back("c2_mass");
      fixedPars.push_back("c3_mass");
      fixedPars.push_back("c4_mass");
    }
    else if (parIni["modelBkg_mass"]=="VWG") {
      fixedPars.push_back("A_mass");
      fixedPars.push_back("B_mass");
      fixedPars.push_back("C_mass");
    }
    else if (parIni["modelBkg_mass"]=="Exp") {
      fixedPars.push_back("expA_mass");
    }
    else if (parIni["modelBkg_mass"]=="DoubleExp") {
      fixedPars.push_back("expA_mass");
      fixedPars.push_back("expB_mass");
      fixedPars.push_back("fExp_mass");
    }
    else if (parIni["modelBkg_mass"]=="ExpPowLaw") {
      fixedPars.push_back("expA_mass");
      fixedPars.push_back("powN_mass");
    }
  }
  else if (fromTauzResPDF) {
    if (parIni["model_tauzRes"] == "extCB" || parIni["model_tauzRes"] == "CB") {
      fixedPars.push_back("sigma_tauzRes");
      fixedPars.push_back("alpha_tauzRes");
      fixedPars.push_back("n_tauzRes");
    }

    // Gauss2, Gauss3, Gauss4, Gauss3VarMeans, Gauss4VarMeans
    else if (nGaussTauzRes(parIni) > 0) {
      const int nGauss = nGaussTauzRes(parIni);
      // Means are always fixed after the 1st step (also in the 2nd step, as for the common mean).
      // biasedPars.push_back("mean_tauzRes"); // why does this not work when mean_tauzRes is constant ?
      // Variable means, 2nd (non-prompt) step: the core and middle means float in their config range,
      // starting from the 1st-step (pinned) values; both sides of the peak constrain them here. The
      // widest (tail) Gaussian carries ~2% of the events over +-6 mm: its mean is not constrained
      // (it flips between its limits) and stays pinned. In the 2D fit all means are fixed.
      if (varMeansTauzRes(parIni)) {
        for (int i = 0; i < nGauss; i++) {
          // modelTailMean_tauzRes = Float (config column): the tail mean floats in the 2nd step as well
          const bool floatMean = (i < nGauss - 1) || parIni["modelTailMean_tauzRes"] == "Float";
          if (fromNpTauzResPDF && floatMean) startPars.push_back(Form("mean%d_tauzRes", i));
          else fixedPars.push_back(Form("mean%d_tauzRes", i));
        }
      }
      else { fixedPars.push_back("mean_tauzRes"); }
      // Widths and fractions: fixed for the 2D fit, biased for the 2nd (non-prompt) step
      std::vector<std::string> shapePars;
      for (int i = 0; i < nGauss; i++) shapePars.push_back(Form("sigma%d_tauzRes", i));
      for (int i = 0; i < nGauss - 1; i++) shapePars.push_back(Form("fGaus%d_tauzRes", i));
      for (const auto& p : shapePars) {
        if (!fromNpTauzResPDF) fixedPars.push_back(p);
        else biasedPars.push_back(p);
      }
    }

  for (const auto& par : fixedPars) {
    RooRealVar* freePar = dynamic_cast<RooRealVar*>(ws->var(par.c_str()));
    if (!freePar) { std::cerr << "Warning: parameter " << par << " not found in workspace!\n"; continue; }

    RooRealVar clonePar(*freePar, Form("free_%s", par.c_str()));
    ws->import(clonePar);
    string parFree = "free_" + par;

    if (parIni.count(parFree) == 0 || parIni[parFree] == "") { parIni[parFree] = Form("[%f,%f,%f]", freePar->getVal(), freePar->getVal() - freePar->getError(), freePar->getVal() + freePar->getError()); }
  }
}

  else if (fromTauzBkgPDF) {
    // Keys template: no background parameters
    if (keysTauzBkg(parIni)) return;
    if (parIni["modelNpr_tauzBkg"] == "TripleDecay") {
      fixedPars.push_back("fDfssNpr_tauzBkg");
      fixedPars.push_back("fDNpr_tauzBkg");
      fixedPars.push_back("lambdaDssNpr_tauzBkg");
      fixedPars.push_back("lambdaDdsNpr_tauzBkg");
      fixedPars.push_back("lambdaDfNpr_tauzBkg");
    }
    fixedPars.push_back("fb_tauzBkg");
  }

  // Bias lambda only. fb (b_jpsi_tauzMass) must stay floating in its config range;
  // freezing it gives a zero error in every bin and the fb histogram draws as an outline.
  if (biasLambdaPar) {
    bias = 0.3;
    biasedPars.push_back("lambdaDssNpr_tauzSig");
    startPars.push_back("b_jpsi_tauzMass");
  }

  // TODO: add mc labels in file names
  if (!fitResult) {
    cout << "[INFO] fixing parameters from previous fits" << endl;

    string resFileName;

    if (fromMassPDF) { resFileName = Form("output/output_fitMass_%s_%s.root", ispO ? "pO" : "OO", caseName); }
    else if (fromTauzResPDF || fromTauzBkgPDF) { resFileName = Form("output/output_fitTauz_%s_%s.root", ispO ? "pO" : "OO", caseName); }
    else { cout << "[ERROR] No parameter source selected in fixParPDF()" << endl; return; }

    cout << "[INFO] Reading parameters from: " << resFileName << endl;
    TFile* resFile = TFile::Open(resFileName.c_str(), "READ");
    if (!resFile || resFile->IsZombie()) { cout << "[ERROR] Could not open file: " << resFileName << endl; return; }

    TTree* resTree = (TTree*)resFile->Get(Form("tree_%s", rangeLabel.c_str()));
    if (!resTree) { cout << "[ERROR] Could not find tree_" << rangeLabel << " in " << resFileName << endl; resFile->Close(); return; }

    std::map<std::string, double> fixValues;

    // Read fixed parameters
    for (const auto& par : fixedPars) {
        fixValues[par] = 0.0;
        if (resTree->GetBranch(par.c_str())) { resTree->SetBranchAddress(par.c_str(), &fixValues[par]); }
        else { cout << "[ERROR] Parameter " << par << " not found in " << resFileName << endl; }
    }

    // Read biased parameters
    for (const auto& par : biasedPars) {
        fixValues[par] = 0.0;
        if (resTree->GetBranch(par.c_str())) { resTree->SetBranchAddress(par.c_str(), &fixValues[par]); }
        else { cout << "[ERROR] Parameter " << par << " not found in " << resFileName << endl; }
    }

    // Read start values (floating; config range is kept)
    for (const auto& par : startPars) {
        fixValues[par] = 0.0;
        if (resTree->GetBranch(par.c_str())) { resTree->SetBranchAddress(par.c_str(), &fixValues[par]); }
        else { cout << "[ERROR] Parameter " << par << " not found in " << resFileName << endl; }
    }

    resTree->GetEntry(0);

    // FIXED PARAMETERS: always constant, regardless of bias
    for (const auto& par : fixedPars) {
        RooRealVar* var = ws->var(par.c_str());
        if (!var) { cout << "[ERROR] Variable " << par << " not found in workspace" << endl; continue; }

        double val = fixValues[par];
        cout << "[INFO] Fixing " << par << " = " << val << endl;

        var->setVal(val);
        var->setConstant(kTRUE);
    }

    // START VALUES: 1D result is the initial value only. Do not shrink the range or freeze the parameter.
    for (const auto& par : startPars) {
        RooRealVar* var = ws->var(par.c_str());
        if (!var) { cout << "[ERROR] Variable " << par << " not found in workspace" << endl; continue; }
        if (!resTree->GetBranch(par.c_str())) continue;

        double val = std::min(std::max(fixValues[par], var->getMin()), var->getMax());
        var->setVal(val);
        var->setConstant(kFALSE); // e.g. the VarMeans means were pinned in the 1st step
        cout << "[INFO] Starting " << par << " = " << var->getVal()
             << ", range = [" << var->getMin() << ", " << var->getMax()
             << "], constant = " << var->isConstant() << endl;
    }

    // BIASED PARAMETERS: allowed to vary within the bias range.
    // Set the range before setVal, otherwise a value outside the config range is clipped first.
    for (const auto& par : biasedPars) {
        RooRealVar* var = ws->var(par.c_str());
        if (!var) { cout << "[ERROR] Variable " << par << " not found in workspace" << endl; continue; }

        double val = fixValues[par];
        double delta = bias * std::abs(val);

        cout << "[INFO] Biasing " << par << " = " << val << endl;

        if (bias == 0. || delta == 0.) {
          var->setVal(val);
          var->setConstant(kTRUE);
        }
        else {
          var->setRange(val - delta, val + delta);
          var->setVal(val);
          var->setConstant(kFALSE);
        }
        cout << "       value = " << var->getVal() << ", range = [" << var->getMin() << ", " << var->getMax() << "], constant = " << var->isConstant() << endl;
    }
    resFile->Close();
  }

  else if (fitResult) {
    fitResult->Print();
    for (const auto& par : fixedPars) {
      cout << "[INFO] let's fix " << par << endl;
      RooRealVar* fitVar = (RooRealVar*) (fitResult->floatParsFinal().find(par.c_str()));
      if (!fitVar) { 
        fitVar = (RooRealVar*) (fitResult->constPars().find(par.c_str()));
        cout << "[WARNING] " << par << " not found in fitResult" << endl;
      }
      ws->var(par.c_str())->setVal(fitVar->getVal());
      ws->var(par.c_str())->setConstant(kTRUE);
    }
    if (fromNpTauzResPDF) {
      fitResult->Print();
      for (const auto& par : biasedPars) {
        cout << "[INFO] let's bias " << par << endl;
        RooRealVar* fitVar = (RooRealVar*) fitResult->floatParsFinal().find(par.c_str());
        if (!fitVar) { 
          fitVar = (RooRealVar*) (fitResult->constPars().find(par.c_str()));
          cout << "[WARNING] " << par << " not found in fitResult" << endl;
        }
        ws->var(par.c_str())->setVal(fitVar->getVal());
        ws->var(par.c_str())->setMin(fitVar->getVal() - bias * std::abs(fitVar->getVal()));
        ws->var(par.c_str())->setMax(fitVar->getVal() + bias * std::abs(fitVar->getVal()));
        if (bias == 0) { ws->var(par.c_str())->setConstant(kTRUE); }
        cout << "       value = " << fitVar->getVal()
            << ", range = [" << fitVar->getVal() - bias * std::abs(fitVar->getVal())
            << ", " << fitVar->getVal() + bias * std::abs(fitVar->getVal()) << "]"
            << endl;
      }
    }
    // TODO: this can be included above?
    // This also biases the fb
    // Basically everything for the 2D fit, to guarantee they have good initial values...
    /*
    if (biasLambdaPar) {
      double biasLambda = 0.3;
      fitResult->Print();
      std::vector<std::string> vPars = {"lambdaDssNpr_tauzSig", "b_jpsi_tauzMass"};
      for (auto& par : vPars) {
        RooRealVar* var = (RooRealVar*) fitResult->floatParsFinal().find(par.c_str());
        cout << "[INFO] let's bias " << par << endl;
        ws->var(par.c_str())->setVal(var->getVal());
        ws->var(par.c_str())->setMin(var->getVal() - biasLambda * std::abs(var->getVal()));
        ws->var(par.c_str())->setMax(var->getVal() + biasLambda * std::abs(var->getVal()));
        if (bias == 0) { ws->var(par.c_str())->setConstant(kTRUE); }
        cout << " value = " << var->getVal() << ", range = [" << var->getVal() - biasLambda * std::abs(var->getVal()) << ", " << var->getVal() + biasLambda * std::abs(var->getVal()) << "]" << endl; }
        // After 2nd step of resolution fit, the lambda parameter will be initialised for the 2D fits later
        // TODO: check if the 2D fits correctly take the parameters from the 2nd step...
    }
    */
  }
}

// ---------------------------------------------------------------------------------------------
// Numerical protection for the exp (x) Gaussian convolutions (RooDecay + RooGaussModel).
//
// The analytic convolution of exp(-|t|/tau) with a Gaussian of width sigma contains the factor
//   exp( sigma^2/(2 tau^2) + |t|/tau ) * erfc(...)
// When tau << sigma (e.g. sigma2_tauzRes ~ 2.7 mm and a decay length that MIGRAD pushes to ~0.03 mm)
// the exponential overflows to inf, the erfc underflows to 0 and the product is NaN. This is the
// "RooGaussModel::analyticalIntegral(...) got nan during case 3" error in the tauz background fit,
// and every such step forces MIGRAD to back out, leaving broken covariance matrices.
//
// A decay length much shorter than the widest resolution Gaussian is indistinguishable from the
// resolution itself, so the lower bound below costs no physics. For each lambda in `pdf` it is
//   tau_min = sigma^2 / ( -L + sqrt(L^2 + 2 E sigma^2) ),   which solves  sigma^2/(2 tau^2) + L/tau = E
// with L the largest |tauz| in the current tauz range and E = kMaxConvExponent (exp(E) fits in a double).
// Call it right before a fit, after the resolution parameters have been fixed/biased.
// ---------------------------------------------------------------------------------------------
void protectDecayLambdas(RooWorkspace* ws, RooAbsPdf* pdf) {
  const double kMaxConvExponent = 400.; // exp(709) overflows; keep a safe margin
  RooRealVar* tauz = ws->var("tauz");
  if (!pdf || !tauz) return;
  const double L = std::max(std::abs(tauz->getMin()), std::abs(tauz->getMax()));

  std::unique_ptr<RooArgSet> vars{pdf->getVariables()};
  double sigmaMax = 0.;
  std::vector<RooRealVar*> lambdas;
  for (RooAbsArg* arg : *vars) {
    RooRealVar* v = dynamic_cast<RooRealVar*>(arg);
    if (!v) continue;
    std::string name = v->GetName();
    if (name.rfind("sigma", 0) == 0 && name.find("_tauzRes") != std::string::npos && name.rfind("free_", 0) != 0) {
      // floating sigma: the fit can reach the upper edge of its range
      sigmaMax = std::max(sigmaMax, v->isConstant() ? v->getVal() : v->getMax());
    }
    if (name.rfind("lambda", 0) == 0) lambdas.push_back(v);
  }
  if (sigmaMax <= 0. || lambdas.empty()) return;

  const double tauMin = sigmaMax * sigmaMax / (-L + std::sqrt(L * L + 2. * kMaxConvExponent * sigmaMax * sigmaMax));
  cout << "[INFO] protectDecayLambdas(" << pdf->GetName() << "): sigma_max = " << sigmaMax
       << ", |tauz|_max = " << L << " -> lambda_min = " << tauMin << endl;

  for (RooRealVar* lam : lambdas) {
    if (lam->isConstant()) {
      if (lam->getVal() < tauMin) {
        cout << "[WARNING] constant " << lam->GetName() << " = " << lam->getVal() << " is below the numerically safe "
             << tauMin << " -> raised to it" << endl;
        lam->setVal(tauMin);
      }
      continue;
    }
    if (lam->getMin() < tauMin) {
      if (lam->getMax() <= tauMin) lam->setMax(2. * tauMin);
      lam->setMin(tauMin);
      if (lam->getVal() < tauMin) lam->setVal(std::min(2. * tauMin, 0.5 * (tauMin + lam->getMax())));
      cout << "[INFO]   " << lam->GetName() << " range -> [" << lam->getMin() << ", " << lam->getMax()
           << "], start = " << lam->getVal() << endl;
    }
  }
}

// ---------------------------------------------------------------------------------------------
// Fit wrapper (same strategy as FitPdf in SUBARooFitterPDFs.h):
//   1) Minuit2/MIGRAD, Strategy 1, NLL offsetting, recovery from undefined regions, HESSE
//   2) if that does not converge (status != 0 or covariance not accurate): SIMPLEX warm-up from the
//      current point, then MIGRAD at Strategy 2. The deeper usable minimum is kept.
// SumW2Error is only used for weighted (sPlot) data; for the unweighted 2D fit it would just be an
// extra (and fragile) matrix inversion.
// ---------------------------------------------------------------------------------------------
bool fitFailed(const RooFitResult* r) {
  if (!r) return true;
  if (r->status() != 0) return true;
  // covQual: -1 = externally provided (SumW2 correction), 0 = not calculated, 1 = approximate, 2 = forced pos-def, 3 = accurate
  return r->covQual() == 0 || r->covQual() == 1;
}

RooFitResult* runFitPass(RooAbsPdf* pdf, RooAbsData* data, bool extended, const char* rangeName, int strategy) {
  const bool weighted = data->isWeighted();
  RooCmdArg rangeArg = rangeName ? RooFit::Range(rangeName) : RooCmdArg::none();
  return pdf->fitTo(*data, RooFit::Extended(extended), RooFit::SumW2Error(weighted), rangeArg,
                    RooFit::Minimizer("Minuit2", "Migrad"), RooFit::Strategy(strategy), RooFit::Offset(true),
                    RooFit::RecoverFromUndefinedRegions(1.), RooFit::Hesse(true), RooFit::Save(),
                    RooFit::PrintEvalErrors(3));
}

// Reduce `data` to the current range of every observable of `pdf`. Changing a RooRealVar's range does
// not remove entries already stored outside it (tauz is booked in +-20.99 mm, the fits use +-5.996 mm).
// Those entries still enter the likelihood while the pdf is normalised on the narrower range, which
// pulls the decay lengths to their upper walls and makes the model overshoot the edges of the window.
RooAbsData* reduceToFitRange(RooAbsPdf* pdf, RooAbsData* data) {
  std::unique_ptr<RooArgSet> obs{pdf->getObservables(*data)};
  std::string cut;
  for (RooAbsArg* arg : *obs) {
    RooRealVar* x = dynamic_cast<RooRealVar*>(arg);
    if (!x) continue;
    if (!cut.empty()) cut += " && ";
    cut += Form("%s >= %.10g && %s <= %.10g", x->GetName(), x->getMin(), x->GetName(), x->getMax());
  }
  if (cut.empty()) return nullptr;
  RooAbsData* reduced = data->reduce(RooFit::Cut(cut.c_str()));
  cout << "[INFO] reduceToFitRange(" << data->GetName() << "): " << cut << " -> " << reduced->numEntries() << " / "
       << data->numEntries() << " entries, sum of weights " << reduced->sumEntries() << " / " << data->sumEntries() << endl;
  return reduced;
}

RooFitResult* robustFitTo(RooAbsPdf* pdf, RooAbsData* dataIn, bool extended, const char* rangeName = nullptr) {
  std::unique_ptr<RooAbsData> reduced{rangeName ? nullptr : reduceToFitRange(pdf, dataIn)};
  RooAbsData* data = reduced ? reduced.get() : dataIn;
  RooFitResult* result = runFitPass(pdf, data, extended, rangeName, 1);
  if (!fitFailed(result)) return result;

  cout << "[WARNING] Fit of " << pdf->GetName() << " not converged (status = " << (result ? result->status() : -999)
       << ", covQual = " << (result ? result->covQual() : -999)
       << ") -> retrying with a SIMPLEX warm-up and MIGRAD Strategy 2" << endl;

  {
    RooCmdArg rangeArg = rangeName ? RooFit::Range(rangeName) : RooCmdArg::none();
    std::unique_ptr<RooAbsReal> nll{pdf->createNLL(*data, RooFit::Extended(extended), rangeArg, RooFit::Offset(true))};
    RooMinimizer m(*nll);
    m.setPrintLevel(-1);
    m.setStrategy(0);
    m.setRecoverFromNaNStrength(1.);
    m.minimize("Minuit2", "Simplex");
  }
  RooFitResult* retry = runFitPass(pdf, data, extended, rangeName, 2);

  const bool nominalUsable = !fitFailed(result);
  const bool retryUsable = !fitFailed(retry);
  const bool retryDeeper = retry && result && retry->minNll() < result->minNll();
  if (retry && (!result || (retryUsable && (!nominalUsable || retryDeeper)) || (!nominalUsable && retryDeeper))) {
    cout << "[INFO] Retry accepted: status = " << retry->status() << ", covQual = " << retry->covQual() << endl;
    delete result;
    return retry;
  }
  // keep the nominal result and put its parameters back into the pdf
  cout << "[INFO] Retry not better, keeping the nominal fit" << endl;
  if (result) {
    std::unique_ptr<RooArgSet> pars{pdf->getParameters(*data)};
    for (RooAbsArg* arg : result->floatParsFinal()) {
      RooRealVar* fitVar = static_cast<RooRealVar*>(arg);
      if (RooRealVar* v = dynamic_cast<RooRealVar*>(pars->find(fitVar->GetName()))) {
        v->setVal(fitVar->getVal());
        v->setError(fitVar->getError());
      }
    }
  }
  delete retry;
  return result;
}
