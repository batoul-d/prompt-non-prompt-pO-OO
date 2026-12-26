// Author: Batoul Diab, Paul Veen
#include <vector>
#include <iostream>
#include <algorithm>
#include <cmath>
#include <stdio.h>
#include <TSystem.h>
#include <TFile.h>
#include <TH1.h>
#include <TH3.h>
#include <TCanvas.h>
#include <TString.h>
#include <TMath.h>
#include <TLatex.h>
#include <TDirectory.h>
#include <TROOT.h>
#include <TKey.h>
#include <TLatex.h>
#include <fstream>
#include <iomanip>
#include "Libs/VWGPdf.h"
#include "Libs/VWGPdfK.h"
#include "Libs/VWGPdfRatio.h"

#include "SignalExtraction.C"

void signalExtraction(bool ispO=true, bool isMC =false, const char *caseName = "nominal", const char *methodName = "sPlot", bool remakeDS =false, bool fitMass=true, bool fitTauz=false, bool fitNpTauz=false, bool fitTauzBkg=false);
void plotResult(bool ispO=true, const char *caseName = "nominal", string axisName = "pt", int incMinCent=0, int incMaxCent=100, float incMinPt=0., float incMaxPt=50., float incMinRap=-3.5, float incMaxRap=-2.5, float incMinChi2=0, float incMaxChi2=50, bool diffChi2=false, bool isMC=false);

// tauz background: true = RooKeysPdf template (Keys), false = parametric fit (TripleDecay).
// Overrides modelNpr_tauzBkg of the config. Template options (mirror, rho, asinh scale) can still be given
// in the config as "Keys,<mirror>,<rho>,<s>"; with the bool true and a parametric model in the config, "Keys"
// (default options) is used.
bool gTauzBkgTemplate = true;

void InputToResults(bool ispO=true, bool isMC=false, const char *caseName = "nominal", const char *methodName = "sPlot", bool remakeDS = false, bool fitMass1D=true, bool fitTauz1D=false, bool fitNpTauz1D=false, bool fit2D=false, bool plotResults = false, bool tauzBkgTemplate = true) {
  gTauzBkgTemplate = tauzBkgTemplate;
  cout << "[INFO] tauz background: " << (gTauzBkgTemplate ? "RooKeysPdf template" : "parametric fit (TripleDecay)") << endl;
  gROOT->ProcessLine(".L RooExtCBShape.cxx+");
  gROOT->ProcessLine(".L Libs/VWGPdf.cxx+");
  // Enable the lines below to make roofit shut up its verbosity (or enable for debugging)
  // RooMsgService::instance().setSilentMode(true);
  // RooMsgService::instance().setGlobalKillBelow(RooFit::ERROR);

  // TODO: Make coherent and consistent the values for the sidebands everywhere...
  bool doSplot = false; bool doSideBands = false;
  if (strcmp(methodName, "sPlot") == 0 || strcmp(methodName, "sPlot_binned") == 0) doSplot = true;
  if (strcmp(methodName, "sideBands") == 0 || strcmp(methodName, "sideBand") == 0) doSideBands = true;
  if (doSplot && doSideBands) { cout << "[ERROR] cannot perform SPLOT and SIDEBANDS methods simultaneously" << endl; return; }

  std::cout << "[DEBUG] : MC = " << isMC << std::endl;

  if (fitMass1D) {
    // TODO: instead of adding bools to function, add a string methodName
    // TODO: in inputUtils I create a data set for the mass with cuts in the peak range. This should be changed for the sidebands
    // strategy and it should also change the expected value for the J/psi and the background.
    // Maybe it can be based on the sizes of those seperate datasets?
    std::cout << "***************************** START OF 1D MASS FIT *****************************" << std::endl;
    signalExtraction(ispO, isMC, caseName, methodName, remakeDS, true, false, false, false); remakeDS=false;
  }
  if (fitTauz1D) {
      // Don't do the 2-step resolution fit
      if (!fitNpTauz1D) {
        std::cout << "***************************** START OF 1D TAUZ FIT *****************************" << std::endl;
        signalExtraction(ispO, isMC, caseName, methodName, remakeDS, false, true, false, true); remakeDS=false;
      } 
      // Do the 2-step resolution fit
      else {
        std::cout << "***************************** START OF 1D TAUZ FIT *****************************" << std::endl;
        signalExtraction(ispO, isMC, caseName, methodName, remakeDS, false, true, false, false); remakeDS=false;
        std::cout << "***************************** START OF 1D TAUZ NON-PROMPT FIT *****************************" << std::endl;
        signalExtraction(ispO, isMC, caseName, methodName, remakeDS, false, true, true, true); remakeDS=false; 
      }
  }
  if (fit2D) {
    std::cout << "***************************** START OF 2D MASS-TAUZ FIT *****************************" << std::endl;
    signalExtraction(ispO, isMC, caseName, methodName, remakeDS, true, true, false, false);
  }

  if (plotResults) {
    int minCent = 0;
    int maxCent = 100;
    float minPt = 0.;
    float maxPt = 20.;
    float minRap = 2.5; // -3.5;
    float maxRap = 3.6; // -2.6;
    float minChi2 = 0;
    float maxChi2 = 50;
    string axisName = "pt";
    bool diffChi2 = false;
    if (strstr(caseName, "diffChi2") != NULL) diffChi2 = true; 
    plotResult(ispO, caseName, axisName.c_str(), minCent, maxCent, minPt, maxPt, minRap, maxRap, minChi2, maxChi2, diffChi2, isMC);
  }
  
}

void signalExtraction(bool ispO, bool isMC, const char *caseName, const char *methodName, bool remakeDS, bool fitMass, bool fitTauz, bool fitNpTauz, bool fitTauzBkg) {
  // What method to use for the mass signal - background seperation?
  bool doSplot = false; bool doSideBands = false;
  if (strcmp(methodName, "sPlot") == 0 || strcmp(methodName, "sPlot_binned") == 0) doSplot = true;
  if (strcmp(methodName, "sideBands") == 0) doSideBands = true;

  // Do the fits or at least some of them
  vector< struct KinCuts >       cutVector;
  vector< map<string, string> >  parIniVector;
  vector< map<string, double> >  allResults;
  
  if (!addParameters(Form("inputFiles/initialPars_%s_%s%s_%s.txt", fitMass?(fitTauz?"tauz":"mass"):"tauz", ispO?"pO":"OO", isMC?"_MC":"", caseName), cutVector, parIniVector)) { return; }
  // The mass fit range (column 'mass') lives in the mass input file. The tauz and 2D steps read the
  // tauz file, so take the range of the matching bin from the mass file of the same case.
  if (fitTauz) {
    vector< struct KinCuts > cutVectorMass; vector< map<string, string> > parIniVectorMass;
    string massFile = Form("inputFiles/initialPars_mass_%s%s_%s.txt", ispO?"pO":"OO", isMC?"_MC":"", caseName);
    if (std::filesystem::exists(massFile) && addParameters(massFile, cutVectorMass, parIniVectorMass)) {
      for (auto& cut : cutVector)
        for (const auto& cutM : cutVectorMass)
          if (isEqualKinCuts(cut, cutM, ispO)) { cut.mass = cutM.mass; break; }
    }
  }
  for (const auto& cut : cutVector) {
    if (cut.mass.Min != kMassFitMinDefault || cut.mass.Max != kMassFitMaxDefault)
      cout << "[INFO] pT " << cut.pt.Min << "-" << cut.pt.Max << ": mass fit range " << cut.mass.Min << "-" << cut.mass.Max << " GeV/c^2 (nominal " << kMassFitMinDefault << "-" << kMassFitMaxDefault << ")" << endl;
  } //if 1D fit on mass or tauz it reads the corresponding file, if it's 2D it reads the mass but the other variables get added from the default values and then they are fixed
  // tauz background model from the gTauzBkgTemplate switch
  for (auto& parIni : parIniVector) {
    const bool cfgIsKeys = parIni["modelNpr_tauzBkg"].rfind("Keys", 0) == 0;
    if (gTauzBkgTemplate && !cfgIsKeys) parIni["modelNpr_tauzBkg"] = "Keys";
    if (!gTauzBkgTemplate && (cfgIsKeys || parIni["modelNpr_tauzBkg"] == "")) parIni["modelNpr_tauzBkg"] = "TripleDecay";
  }
  
  string outputName = Form("output/output_fit%s%s_%s%s_%s.root", fitMass?"Mass":"", fitTauz?"Tauz":"", ispO?"pO":"OO", isMC?"_MC":"", caseName);
  if (gSystem->AccessPathName("output")) gSystem->mkdir("output", true);
  std::ifstream fileCheck(outputName.c_str());
  bool fileExists = fileCheck.good();
  fileCheck.close();
  TFile* fSave;
  
  if (fileExists) 
    fSave = TFile::Open(outputName.c_str(),"UPDATE");
  else
    fSave = TFile::Open(outputName.c_str(),"RECREATE");
  if (!fSave || fSave->IsZombie()) {
    cout<<"[ERROR] Problem with the output file "<<outputName<<endl;
    return;
  }
  
  string dsFileName = Form("output/dataset_%s%s.root", ispO?"pO":"OO", isMC?"_MC":"");
  fileExists = std::filesystem::exists(dsFileName);
  bool fileIsGood = false;
  
  TFile *dsInputFile = NULL;
  RooDataSet* data = NULL;
  RooDataSet* peak = NULL;
  RooDataSet* lowerSideBand = NULL;
  RooDataSet* upperSideBand = NULL;
  
  if (fileExists) {
    cout << "the DS file exists" <<endl;
    dsInputFile = TFile::Open(dsFileName.c_str(), "READ");
    if (dsInputFile && !dsInputFile->IsZombie() && dsInputFile->IsOpen()) {
      fileIsGood = true;
      cout << "the DS file is good" << endl;
      data = (RooDataSet*) dsInputFile->Get("data");
      // tau_z is stored in mm since Dec 2026 (it used to be ns, booked in +-0.07). An older cached
      // dataset would silently mix units with the mm input files, so rebuild it instead.
      RooRealVar* tauzDS = data ? dynamic_cast<RooRealVar*>(data->get()->find("tauz")) : nullptr;
      if (!data || !tauzDS || tauzDS->getMax() < 1.) {
        cout << "[WARNING] " << dsFileName << " has tau_z in ns (or no tau_z) -> remaking the dataset in mm" << endl;
        fileIsGood = false;
      }
      // Older datasets were booked in 2.4-4.0 only: rebuild in the wider range for varied mass fit ranges
      RooRealVar* massDS = data ? dynamic_cast<RooRealVar*>(data->get()->find("mass")) : nullptr;
      if (fileIsGood && (!massDS || massDS->getMin() > kMassDatasetMin + 1e-6 || massDS->getMax() < kMassDatasetMax - 1e-6)) {
        cout << "[WARNING] " << dsFileName << " has a mass range narrower than " << kMassDatasetMin << "-" << kMassDatasetMax << " -> remaking the dataset" << endl;
        fileIsGood = false;
      }
      if (doSideBands) {
        peak = (RooDataSet*) dsInputFile->Get("peak");
        lowerSideBand = (RooDataSet*) dsInputFile->Get("lowerSideBand");
        upperSideBand = (RooDataSet*) dsInputFile->Get("upperSideBand");
      }
    }
  }
  
  if (remakeDS || !fileExists || !fileIsGood) {
    gSystem->mkdir("output");
    dsInputFile = TFile::Open(dsFileName.c_str(), "RECREATE");
    std::array<RooDataSet*, 4> data_and_sidebands = createDataset(ispO, isMC, methodName);
    data = data_and_sidebands[0];
    if (doSideBands) {
      peak = data_and_sidebands[1];
      lowerSideBand = data_and_sidebands[2];
      upperSideBand = data_and_sidebands[3];
    }
    dsInputFile->cd();
    cout << "saving the dataset" << endl;
    data->Write("data");
    // TODO: is this actually working?
    if (doSideBands) {
      peak->Write("peak");
      lowerSideBand->Write("lowerSideBand");
      upperSideBand->Write("upperSideBand");
    }
  }

    // Store the relevant fit results for the summary TSV
    struct FitSummaryRow {
      double ptMin;
      double ptMax;
      double fitChi2;
      double fb;
      double fb_err;
      double N_jpsi;
      double N_jpsi_err;
      double alpha0_mass;
      double n0_mass;
      double alpha1_mass;
      double n1_mass;
      double c0_mass;
      double c0_mass_err;
      double c1_mass;
      double c1_mass_err;
      double c2_mass;
      double c2_mass_err;
      double c3_mass;
      double c3_mass_err;
      double mean_mass;
      double mean_mass_err;
      double sigma_mass;
      double sigma_mass_err;
      double mean_tauzRes;
      double mean_tauzRes_err;
      double meanN_tauzRes[4];     // mean0..3_tauzRes (Gauss3VarMeans / Gauss4VarMeans), NaN otherwise
      double meanN_tauzRes_err[4];
      double sigma0_tauzRes;
      double sigma0_tauzRes_err;
      double sigma1_tauzRes;
      double sigma1_tauzRes_err;
      double sigma2_tauzRes;
      double sigma2_tauzRes_err;
      double sigma3_tauzRes;
      double sigma3_tauzRes_err;
      double fGaus0_tauzRes;
      double fGaus0_tauzRes_err;
      double fGaus1_tauzRes;
      double fGaus1_tauzRes_err;
      double fGaus2_tauzRes;
      double fGaus2_tauzRes_err;
      // double fb_tauzSig;
      // double fb_tauzSig_err;
      double lambdaDssNpr_tauzSig;
      double lambdaDssNpr_tauzSig_err;
    };
    vector<FitSummaryRow> fitSummary;

  for (uint j = 0; j < cutVector.size(); j++) {
    int idCall = j;
    if (parIniVector[j]["fitStat"] != "todo") {
      cout<<"[INFO] This fit does not have the 'todo' status, so it will be skipped!"<<endl;
      continue;
    }
    
    std::string rangeLabel = Form("pt_%d_%d_rap_%d_%d_cent_%d_%d_chi2_%d_%d",
				  (int) (10*cutVector[j].pt.Min),
				  (int) (10*cutVector[j].pt.Max),
				  (int) (10*cutVector[j].rap.Min),
				  (int) (10*cutVector[j].rap.Max),			    
				  (int) cutVector[j].cent.Start,
				  (int) cutVector[j].cent.End,
				  (int) cutVector[j].chi2.Min,
				  (int) cutVector[j].chi2.Max);


    string dsCuts = Form("pt > %f && pt < %f && y > %f && y < %f && chi2_1 > %f && chi2_1 < %f && chi2_2 > %f && chi2_2 < %f && sign == 0 && mass >= %f && mass <= %f",
			 cutVector[j].pt.Min,
			 cutVector[j].pt.Max,
			 -1*cutVector[j].rap.Max,
			 -1*cutVector[j].rap.Min,
			 cutVector[j].chi2.Min,
			 cutVector[j].chi2.Max,
			 cutVector[j].chi2.Min,
			 cutVector[j].chi2.Max,
			 cutVector[j].mass.Min,
			 cutVector[j].mass.Max);
    cout << "cutting on " << dsCuts << endl;
    
    RooWorkspace* ws = new RooWorkspace(Form("ws_fit%s%s_%s", fitMass?"Mass":"", fitTauz?"Tauz":"", rangeLabel.c_str()));
    map<string, double> resultsFit;

    cout << "[INFO] number of entries in the dataset before reduction = " << data->numEntries() << endl;
    if (doSideBands) {
      cout << "[INFO] number of entries in the peak dataset before reduction = " << peak->numEntries() << endl;
      cout << "[INFO] number of entries in the lower sideband dataset before reduction = " << lowerSideBand->numEntries() << endl;
      cout << "[INFO] number of entries in the upper sideband dataset before reduction = " << upperSideBand->numEntries() << endl;
    }
    RooDataSet* cutDataset = (RooDataSet*) data->reduce(Form("%s", dsCuts.c_str()));
    RooDataSet* cutDatasetPeak= NULL;
    RooDataSet* cutDatasetLowerSideBand = NULL;
    RooDataSet* cutDatasetUpperSideBand = NULL;
    if (doSideBands) {
      cutDatasetPeak = (RooDataSet*) peak->reduce(Form("%s", dsCuts.c_str()));
      cutDatasetLowerSideBand = (RooDataSet*) lowerSideBand->reduce(Form("%s", dsCuts.c_str()));
      cutDatasetUpperSideBand = (RooDataSet*) upperSideBand->reduce(Form("%s", dsCuts.c_str()));
    }
    cout << "[INFO] number of entries in the dataset after reduction = " << cutDataset->numEntries() << endl;
    if (doSideBands) {
      cout << "[INFO] number of entries in the peak dataset after reduction = " << cutDatasetPeak->numEntries() << endl;
      cout << "[INFO] number of entries in the lower sideband dataset after reduction = " << cutDatasetLowerSideBand->numEntries() << endl;
      cout << "[INFO] number of entries in the upper sideband dataset after reduction = " << cutDatasetUpperSideBand->numEntries() << endl;
    }
    ws->import(*cutDataset);
    // the dataset is booked in kMassDatasetMin-kMassDatasetMax: normalise the mass PDFs in the fit range
    ws->var("mass")->setRange(cutVector[j].mass.Min, cutVector[j].mass.Max);
    if (doSideBands) {
      ws->import(*cutDatasetPeak, RooFit::Rename("dataPeak"));
      ws->import(*cutDatasetLowerSideBand, RooFit::Rename("dataSBLow"));
      ws->import(*cutDatasetUpperSideBand, RooFit::Rename("dataSBHigh"));
    }

    // Import the datasets from the mass fit. Also for the 2D fit with sPlot: the RooKeysPdf tauz background
    // template (modelNpr_tauzBkg = Keys) is built from sPlotDsBkg.
    if (fitTauz && !isMC && (!fitMass || doSplot)) {
      if (doSplot) {
        string sPlotFileName = Form("output/output_fitMass_%s_%s.root", ispO?"pO":"OO", caseName);
        TFile* sPlotFile = TFile::Open(sPlotFileName.c_str());
        RooDataSet* sPlotDs = (RooDataSet*) sPlotFile->Get(Form("sPlotDS_%s", rangeLabel.c_str()));
        // The sPlot dataset comes from an earlier mass fit. If that was run before the ns -> mm change,
        // its tau_z is still in ns and every tau_z fit would be meaningless: stop here.
        RooRealVar* tauzSP = sPlotDs ? dynamic_cast<RooRealVar*>(sPlotDs->get()->find("tauz")) : nullptr;
        if (!tauzSP || tauzSP->getMax() < 1.) {
          cout << "[ERROR] " << sPlotFileName << " has tau_z in ns (old mass fit). Rerun the mass fit (FIT_MASS_1D=true) first." << endl;
          return;
        }
        sPlotDs = (RooDataSet*) sPlotDs->reduce(Form("%s", dsCuts.c_str()));
        // Keep the negative sWeights (sPlot only subtracts the other species if all weights are used).
        // With w > 0 only, the signal sample sums to 1.3-1.7x N_J/psi (the excess is background, largest
        // at low pT); this widens the "prompt" resolution and biases fb. Set to false for the old behaviour.
        const bool keepNegativeSWeights = true;
        const char* sigCut = keepNegativeSWeights ? "fJpsi_mass_sw > -50 && fJpsi_mass_sw < 50" : "fJpsi_mass_sw > 0 && fJpsi_mass_sw < 50";
        const char* bkgCut = keepNegativeSWeights ? "fBkg_mass_sw > -50 && fBkg_mass_sw < 50" : "fBkg_mass_sw > 0 && fBkg_mass_sw < 50";
        RooDataSet* sPlotDsS = (RooDataSet*) sPlotDs->reduce(sigCut);
        RooDataSet* sPlotDsB = (RooDataSet*) sPlotDs->reduce(bkgCut);
        cout << "[INFO] found and reduced the sPlot "<< endl;
        
        const RooArgSet* varSet = sPlotDs->get();
        RooDataSet* sPlotDsSig = new RooDataSet("sPlotDsSig", "Signal-weighted dataset", sPlotDsS, *varSet, 0, "fJpsi_mass_sw");
        RooDataSet* sPlotDsBkg = new RooDataSet("sPlotDsBkg", "Background-weighted dataset", sPlotDsB, *varSet, 0, "fBkg_mass_sw");
        cout << "[DEBUG] sPlotDsSig entries = " << sPlotDsSig->numEntries() << endl;
        cout << "[DEBUG] sPlotDsSig sumEntries = " << sPlotDsSig->sumEntries() << endl;
        cout << "[DEBUG] sPlotDsBkg entries = " << sPlotDsBkg->numEntries() << endl;
        cout << "[DEBUG] sPlotDsBkg sumEntries = " << sPlotDsBkg->sumEntries() << endl;
        ws->import(*sPlotDsSig);
        ws->import(*sPlotDsBkg);
      }
      else if (doSideBands) {
        string sideBandFileName = Form("output/output_fitMass_%s_%s.root", ispO ? "pO" : "OO", caseName);
        TFile* sideBandFile = TFile::Open(sideBandFileName.c_str(), "READ");
        if (!sideBandFile || sideBandFile->IsZombie()) { cout << "[ERROR] Could not open sideband file: " << sideBandFileName << endl; }

        // The histograms were already created after applying dsCuts
        // in the mass fit, so no further reduction is necessary here.
        TH1D* hTauzPeak = dynamic_cast<TH1D*>(sideBandFile->Get(Form("hTauzPeak_%s", rangeLabel.c_str())));
        TH1D* hTauzBkg = dynamic_cast<TH1D*>(sideBandFile->Get(Form("hTauzBkg_%s", rangeLabel.c_str())));
        TH1D* hTauzSB = dynamic_cast<TH1D*>(sideBandFile->Get(Form("hTauzSB_%s", rangeLabel.c_str())));
        TH1D* hTauzSignal = dynamic_cast<TH1D*>(sideBandFile->Get(Form("hTauzSignal_%s", rangeLabel.c_str())));
        if (!hTauzPeak || !hTauzBkg || hTauzSB || !hTauzSignal) {
          cout << "[ERROR] Could not find sideband histograms for " << rangeLabel << endl;
          cout << "  hTauzPeak   = " << hTauzPeak << endl;
          cout << "  hTauzBkg    = " << hTauzBkg << endl;
          cout << "  hTauzSB    = " << hTauzSB << endl;
          cout << "  hTauzSignal = " << hTauzSignal << endl;
        }
        cout << "[INFO] Found sideband histograms for " << rangeLabel << endl;
        cout << "[INFO] hTauzPeak   entries = " << hTauzPeak->GetEntries() << endl;
        cout << "[INFO] hTauzBkg    entries = " << hTauzBkg->GetEntries() << endl;
        cout << "[INFO] hTauzSB    entries = " << hTauzSB->GetEntries() << endl;
        cout << "[INFO] hTauzSignal entries = " << hTauzSignal->GetEntries() << endl;

        // Make local copies so the histograms remain valid after closing
        // the input ROOT file.
        TH1D* hTauzPeakLocal = dynamic_cast<TH1D*>(hTauzPeak->Clone("hTauzPeak_local"));
        TH1D* hTauzBkgLocal = dynamic_cast<TH1D*>(hTauzBkg->Clone("hTauzBkg_local"));
        TH1D* hTauzSBLocal = dynamic_cast<TH1D*>(hTauzSB->Clone("hTauzSB_local"));
        TH1D* hTauzSignalLocal = dynamic_cast<TH1D*>(hTauzSignal->Clone("hTauzSignal_local"));
        hTauzPeakLocal->SetDirectory(nullptr);
        hTauzBkgLocal->SetDirectory(nullptr);
        hTauzSBLocal->SetDirectory(nullptr);
        hTauzSignalLocal->SetDirectory(nullptr);
        sideBandFile->Close();

        // Convert the histograms to RooDataHist objects for the tauz fits.
        RooDataHist tauzPeakData("tauzPeakData", "Peak #tau_{z} distribution", RooArgList(*ws->var("tauz")), hTauzPeakLocal);
        RooDataHist tauzBkgData("tauzBkgData", "Scaled Sideband background #tau_{z} distribution", RooArgList(*ws->var("tauz")), hTauzBkgLocal);
        RooDataHist tauzSBData("tauzSBData", "Unscaled Sideband background #tau_{z} distribution", RooArgList(*ws->var("tauz")), hTauzSBLocal);
        RooDataHist tauzSignalData("tauzSignalData", "Background-subtracted signal #tau_{z} distribution", RooArgList(*ws->var("tauz")), hTauzSignalLocal);
        ws->import(tauzPeakData);
        ws->import(tauzBkgData);
        ws->import(tauzSBData);
        ws->import(tauzSignalData);
        cout << "[INFO] Imported sideband RooDataHist objects into workspace" << endl; }
    }
    
    resultsFit.clear();
    resultsFit = SignalExtraction1Fit(parIniVector[j], ws, caseName, methodName, rangeLabel, ispO, isMC, fitMass, fitTauz, fitNpTauz, fitTauzBkg, cutVector[j], idCall);
    resultsFit["centMin"] = cutVector[j].cent.Start;
    resultsFit["centMax"] = cutVector[j].cent.End;
    resultsFit["ptMin"] = cutVector[j].pt.Min;
    resultsFit["ptMax"] = cutVector[j].pt.Max;
    resultsFit["rapMin"] = cutVector[j].rap.Min;
    resultsFit["rapMax"] = cutVector[j].rap.Max;
    resultsFit["chi2Min"] = cutVector[j].chi2.Min;
    resultsFit["chi2Max"] = cutVector[j].chi2.Max;
    
    allResults.push_back(resultsFit);

    // Store selected fit results for the summary TSV for systematics
    // TODO: make this into the plotUtils?
    auto getResult = [&](const string& name) -> double {
      auto it = resultsFit.find(name);
      if (it != resultsFit.end())
        return it->second;

      // Use NaN if the parameter does not exist in this fit
      return TMath::QuietNaN();
    };

    FitSummaryRow summaryRow;
    summaryRow.ptMin = cutVector[j].pt.Min;
    summaryRow.ptMax = cutVector[j].pt.Max;

    summaryRow.fitChi2 = getResult("chi2ndf");
    summaryRow.fb = getResult("b_jpsi_tauzMass");
    summaryRow.fb_err = getResult("b_jpsi_tauzMass_err");
    summaryRow.N_jpsi = getResult("fJpsi_mass");
    summaryRow.N_jpsi_err = getResult("fJpsi_mass_err");
    summaryRow.alpha0_mass = getResult("alpha0_mass");
    summaryRow.n0_mass = getResult("n0_mass");
    summaryRow.alpha1_mass = getResult("alpha1_mass");
    summaryRow.n1_mass = getResult("n1_mass");
    summaryRow.c0_mass = getResult("c0_mass");
    summaryRow.c0_mass_err = getResult("c0_mass_err");
    summaryRow.c1_mass = getResult("c1_mass");
    summaryRow.c1_mass_err = getResult("c1_mass_err");
    summaryRow.c2_mass = getResult("c2_mass");
    summaryRow.c2_mass_err = getResult("c2_mass_err");
    summaryRow.c3_mass = getResult("c3_mass");
    summaryRow.c3_mass_err = getResult("c3_mass_err");
    summaryRow.mean_mass = getResult("mean_mass");
    summaryRow.mean_mass_err = getResult("mean_mass_err");
    summaryRow.sigma_mass = getResult("sigma_mass");
    summaryRow.sigma_mass_err = getResult("sigma_mass_err");
    summaryRow.mean_tauzRes = getResult("mean_tauzRes");
    summaryRow.mean_tauzRes_err = getResult("mean_tauzRes_err");
    for (int iG = 0; iG < 4; iG++) {
      summaryRow.meanN_tauzRes[iG] = getResult(Form("mean%d_tauzRes", iG));
      summaryRow.meanN_tauzRes_err[iG] = getResult(Form("mean%d_tauzRes_err", iG));
    }
    summaryRow.sigma0_tauzRes = getResult("sigma0_tauzRes");
    summaryRow.sigma0_tauzRes_err = getResult("sigma0_tauzRes_err");
    summaryRow.sigma1_tauzRes = getResult("sigma1_tauzRes");
    summaryRow.sigma1_tauzRes_err = getResult("sigma1_tauzRes_err");
    summaryRow.sigma2_tauzRes = getResult("sigma2_tauzRes");
    summaryRow.sigma2_tauzRes_err = getResult("sigma2_tauzRes_err");
    summaryRow.sigma3_tauzRes = getResult("sigma3_tauzRes");
    summaryRow.sigma3_tauzRes_err = getResult("sigma3_tauzRes_err");
    summaryRow.fGaus0_tauzRes = getResult("fGaus0_tauzRes");
    summaryRow.fGaus0_tauzRes_err = getResult("fGaus0_tauzRes_err");
    summaryRow.fGaus1_tauzRes = getResult("fGaus1_tauzRes");
    summaryRow.fGaus1_tauzRes_err = getResult("fGaus1_tauzRes_err");
    summaryRow.fGaus2_tauzRes = getResult("fGaus2_tauzRes");
    summaryRow.fGaus2_tauzRes_err = getResult("fGaus2_tauzRes_err");
    // summaryRow.fb_tauzSig = getResult("fb_tauzSig");
    // summaryRow.fb_tauzSig_err = getResult("fb_tauzSig_err");
    summaryRow.lambdaDssNpr_tauzSig = getResult("lambdaDssNpr_tauzSig");
    summaryRow.lambdaDssNpr_tauzSig_err = getResult("lambdaDssNpr_tauzSig_err");

    fitSummary.push_back(summaryRow);

    // Transform the results into trees
    fSave->cd();
    TTree* resTree = new TTree(Form("tree_%s_new", rangeLabel.c_str()), "Tree of results");
    
    std::map<std::string, double*> branches;
    
    // Create branches for each map entry
    for (const auto& entry : resultsFit) {
      branches[entry.first] = new double;
      resTree->Branch(entry.first.c_str(), branches[entry.first]);
    }

    // Fill the resTree with data from the map
    for (const auto& entry : resultsFit) {
      *(branches[entry.first]) = entry.second;
      cout << "filling tree with " << entry.first << " = " << entry.second << endl;
    }
    resTree->Fill(); // Just fill one entry in the tree (make a different tree for each fit to allow updating)

    // Check if the ws exists, if yes delete it and save it again
    TObject* obj = fSave->Get(Form("tree_%s", rangeLabel.c_str()));
    if (obj) { fSave->Delete(Form("tree_%s;*",rangeLabel.c_str())); }
    // Delete old objects if they still exist
    if (doSplot && fitMass && !fitTauz && !isMC && fSave->Get(Form("sPlotDS_%s", rangeLabel.c_str()))) {
      fSave->Delete(Form("sPlotDS_%s;*", rangeLabel.c_str()));
    }
    if (doSideBands && fitMass && !fitTauz && !isMC) {
      fSave->Delete(Form("hTauzPeak_%s;*", rangeLabel.c_str()));
      fSave->Delete(Form("hTauzBkg_%s;*", rangeLabel.c_str()));
      fSave->Delete(Form("hTauzSB_%s;*", rangeLabel.c_str()));
      fSave->Delete(Form("hTauzSignal_%s;*", rangeLabel.c_str()));
    }

    // If they don't exist yet, create them after the mass fit
    fSave->cd();
    if (doSplot && fitMass && !fitTauz && !isMC) {
      ws->data("data_sPlot")->Write(Form("sPlotDS_%s", rangeLabel.c_str()));
    }
    if (doSideBands && fitMass && !fitTauz && !isMC) {
      ws->obj("hTauzPeak")->Write(Form("hTauzPeak_%s", rangeLabel.c_str()));
      ws->obj("hTauzBkg")->Write(Form("hTauzBkg_%s", rangeLabel.c_str()));
      ws->obj("hTauzSB")->Write(Form("hTauzSB_%s", rangeLabel.c_str()));
      ws->obj("hTauzSignal")->Write(Form("hTauzSignal_%s", rangeLabel.c_str()));
      cout << "saving::success" << endl;
    }
    resTree->Write(Form("tree_%s", rangeLabel.c_str()));
  }
  fSave->Close();

  // ============================================================
  // Write summary TSV only after ALL fits have been completed
  // ============================================================

  string tsvName = Form("output/fitSummary_%s%s_%s.tsv", ispO ? "pO" : "OO", isMC ? "_MC" : "", caseName);

  ofstream tsvFile(tsvName);

  if (!tsvFile.is_open()) { cout << "[ERROR] Could not create summary TSV: " << tsvName << endl; return; }

  // Header
  tsvFile
    << "pT_bin (GeV/c)\t"
    << "fit chi2 (last performed)\t"
    << "fb\t"
    << "N_Jpsi\t"
    << "alpha0_mass\t"
    << "n0_mass\t"
    << "alpha1_mass\t"
    << "n1_mass\t"
    << "c0_mass\t"
    << "c1_mass\t"
    << "c2_mass\t"
    << "c3_mass\t"
    << "Jpsi_mass (GeV/c2)\t"
    << "Jpsi_sigma (GeV/c2)\t"
    << "mean_tauzRes (mm)\t"
    << "mean0_tauzRes (mm)\t"
    << "mean1_tauzRes (mm)\t"
    << "mean2_tauzRes (mm)\t"
    << "mean3_tauzRes (mm)\t"
    << "sigma0_tauzRes (mm)\t"
    << "sigma1_tauzRes (mm)\t"
    << "sigma2_tauzRes (mm)\t"
    << "sigma3_tauzRes (mm)\t"
    << "fGaus0_tauzRes\t"
    << "fGaus1_tauzRes\t"
    << "fGaus2_tauzRes\t"
    // << "fb_tauzSig\t"
    << "lambdaDssNpr_tauzSig\n"
    << "\n";

  // Case name on second row
  tsvFile << caseName << "\t\t\t\t\t\t\t\t\t\t\t\t\t\t\t\t\n";

  // Data rows
  tsvFile << std::setprecision(5);

  for (const auto& row : fitSummary) {

    tsvFile
      << "\"[" << row.ptMin << "," << row.ptMax << "]\"\t"
      << row.fitChi2 << "\t"
      << row.fb << " (" << row.fb_err << ")" << "\t"
      << row.N_jpsi << " (" << row.N_jpsi_err << ")" << "\t"
      << row.alpha0_mass << "\t"
      << row.n0_mass << "\t"
      << row.alpha1_mass << "\t"
      << row.n1_mass << "\t"
      << row.c0_mass << " (" << row.c0_mass_err << ")" << "\t"
      << row.c1_mass << " (" << row.c1_mass_err << ")" << "\t"
      << row.c2_mass << " (" << row.c2_mass_err << ")" << "\t"
      << row.c3_mass << " (" << row.c3_mass_err << ")" << "\t"
      << row.mean_mass << " (" << row.mean_mass_err << ")" << "\t"
      << row.sigma_mass << " (" << row.sigma_mass_err << ")" << "\t"
      << row.mean_tauzRes << " (" << row.mean_tauzRes_err << ")" << "\t"
      << row.meanN_tauzRes[0] << " (" << row.meanN_tauzRes_err[0] << ")" << "\t"
      << row.meanN_tauzRes[1] << " (" << row.meanN_tauzRes_err[1] << ")" << "\t"
      << row.meanN_tauzRes[2] << " (" << row.meanN_tauzRes_err[2] << ")" << "\t"
      << row.meanN_tauzRes[3] << " (" << row.meanN_tauzRes_err[3] << ")" << "\t"
      << row.sigma0_tauzRes << " (" << row.sigma0_tauzRes_err << ")" << "\t"
      << row.sigma1_tauzRes << " (" << row.sigma1_tauzRes_err << ")" << "\t"
      << row.sigma2_tauzRes << " (" << row.sigma2_tauzRes_err << ")" << "\t"
      << row.sigma3_tauzRes << " (" << row.sigma3_tauzRes_err << ")" << "\t"
      << row.fGaus0_tauzRes << " (" << row.fGaus0_tauzRes_err << ")" << "\t"
      << row.fGaus1_tauzRes << " (" << row.fGaus1_tauzRes_err << ")" << "\t"
      << row.fGaus2_tauzRes << " (" << row.fGaus2_tauzRes_err << ")" << "\t"
      // << row.fb_tauzSig << " (" << row.fb_tauzSig_err << ")" << "\t"
      << row.lambdaDssNpr_tauzSig << " (" << row.lambdaDssNpr_tauzSig_err << ")"
      << "\n";
  }
  tsvFile.close();

  cout << "[INFO] Fit summary TSV written to: "
       << tsvName << endl;
}


// ============================================================
// Acceptance x efficiency correction of fb
// ============================================================
// The ratio r = (A x eff)_np / (A x eff)_p is produced by
//   AccEff/run_acceptanceXefficiency.sh  ->  AccEff/AccEffResults_<pO|OO>.root
//   histograms: hAccEffRatio_Pt_<sp>, hAccEffRatio_Rapidity_<sp>, hAccEffRatio_Integrated_<sp>
// and applied (data only) as
//   fb_corr = fb / [ fb + (1 - fb) * r ]
// Set kApplyAccEffCorrection = false to switch it off.
const bool kApplyAccEffCorrection = true;
const char *kAccEffDir = "AccEff";

// Load the np/p ratio for the plotted axis: pT -> vs pT, rapidity -> vs y,
// anything else (centrality, chi2) -> integrated value. nullptr if not available.
TH1D *loadAccEffRatio(bool ispO, const string &axisName)
{
  const string sp = ispO ? "pO" : "OO";
  const string fileName = Form("%s/AccEffResults_%s.root", kAccEffDir, sp.c_str());
  if (gSystem->AccessPathName(fileName.c_str())) {
    cout << "[WARNING] A x eff file " << fileName << " not found: fb is NOT corrected" << endl;
    return nullptr;
  }
  string var = "Integrated";
  if (axisName.find("pt") != string::npos) var = "Pt";
  else if (axisName.find("rap") != string::npos) var = "Rapidity";

  TFile *f = TFile::Open(fileName.c_str(), "READ");
  if (!f || f->IsZombie()) {
    cout << "[WARNING] Cannot open " << fileName << ": fb is NOT corrected" << endl;
    return nullptr;
  }
  TH1D *h = dynamic_cast<TH1D *>(f->Get(Form("hAccEffRatio_%s_%s", var.c_str(), sp.c_str())));
  if (h) {
    h = (TH1D *)h->Clone(Form("hAccEffRatio_%s_%s_forFb", var.c_str(), sp.c_str()));
    h->SetDirectory(nullptr);
    cout << "[INFO] Correcting fb with " << h->GetName() << " from " << fileName << endl;
  } else {
    cout << "[WARNING] hAccEffRatio_" << var << "_" << sp << " not in " << fileName
         << " (prompt and non-prompt A x eff both needed): fb is NOT corrected" << endl;
  }
  f->Close();
  delete f;
  return h;
}

// Ratio r (and error) for the analysis bin [xMin, xMax]. For the integrated
// histogram the single bin is used. The A x eff bin containing the centre of
// the analysis bin is taken; a warning is printed if the edges differ.
bool getAccEffRatio(TH1D *h, double xMin, double xMax, double &r, double &rErr)
{
  if (!h) return false;
  int b = 1;
  if (!TString(h->GetName()).Contains("_Integrated_")) { // differential: look up the bin
    double lo = fabs(xMin), hi = fabs(xMax); // rapidity may be stored with either sign
    if (lo > hi) std::swap(lo, hi);
    b = h->FindFixBin(0.5 * (lo + hi));
    if (b < 1 || b > h->GetNbinsX()) {
      cout << "[WARNING] Analysis bin [" << lo << ", " << hi << "] outside the A x eff range: fb not corrected in this bin" << endl;
      return false;
    }
    const double eLo = h->GetXaxis()->GetBinLowEdge(b), eHi = h->GetXaxis()->GetBinUpEdge(b);
    if (fabs(eLo - lo) > 1e-4 || fabs(eHi - hi) > 1e-4)
      cout << "[WARNING] Analysis bin [" << lo << ", " << hi << "] differs from A x eff bin ["
           << eLo << ", " << eHi << "]: using the A x eff bin. Use the same binning in AccEff/ !" << endl;
  }
  r = h->GetBinContent(b);
  rErr = h->GetBinError(b);
  return r > 0 && std::isfinite(r);
}

void plotResult(bool ispO, const char *caseName, string axisName, int incMinCent, int incMaxCent, float incMinPt, float incMaxPt, float incMinRap, float incMaxRap, float incMinChi2, float incMaxChi2, bool diffChi2, bool isMC){
  //cout <<"[INFO] The plotting function is yet to be done"<<endl;
  gStyle->SetOptStat(0);
  
  map<string, double> resultsFit;
  double *binEdges = new double[100];
  int nbins;
  double *resVal_fb = new double[100];
  double *resVal_pr = new double[100];
  double *resVal_npr = new double[100];
  double *resErr_fb = new double[100];
  double *resErr_pr = new double[100];
  double *resErr_npr = new double[100];
  double *resVal_fbCorr = new double[100];
  double *resErr_fbCorr = new double[100];
  bool anyFbCorr = false;

  // A x eff correction of fb (data only)
  TH1D *hAccEffRatio = (!isMC && kApplyAccEffCorrection) ? loadAccEffRatio(ispO, axisName) : nullptr;
  
  //string fileName = Form("output/output_%s.root",caseName);
  string fileName;
  if (!isMC) { fileName = Form("output/output_fitMassTauz_%s%s_%s.root", ispO?"pO":"OO", isMC?"_MC":"", caseName); }
  else { fileName = Form("output/output_fitMass_%s%s_%s.root", ispO?"pO":"OO", isMC?"_MC":"", caseName); }
  TFile* fHist = TFile::Open(fileName.c_str(),"READ");
  if (!fHist || fHist->IsZombie()) {
    cout<<"[ERROR] Problem with the result file that contains all the histograms"<<fileName<<endl;
    return;
  }
    
  cout<<"[INFO] Opening the result input file"<<endl;
  TIter next(fHist->GetListOfKeys());
  TKey *key; int iBin = 0; double lastEdge = 0.;
  while ((key = (TKey*)next())) {
    // Get the class name of the object
    TClass *cl = gROOT->GetClass(key->GetClassName());
    if (!cl) continue;
    if (cl->InheritsFrom("TTree")) {
      TTree *resTree = (TTree*) key->ReadObj();//fHist->Get(key->GetName());
      
      cout<<"[INFO] Reading the input tree "<<resTree->GetName()<<endl;

      double centMin = 0.; resTree->SetBranchAddress("centMin", &centMin);
      double centMax = 0.; resTree->SetBranchAddress("centMax", &centMax);
      double ptMin = 0.; resTree->SetBranchAddress("ptMin", &ptMin);
      double ptMax = 0.; resTree->SetBranchAddress("ptMax", &ptMax);
      double rapMin = 0.; resTree->SetBranchAddress("rapMin", &rapMin);
      double rapMax = 0.; resTree->SetBranchAddress("rapMax", &rapMax);
      double chi2Min = 0.; resTree->SetBranchAddress("chi2Min", &chi2Min);
      double chi2Max = 0.; resTree->SetBranchAddress("chi2Max", &chi2Max);
      
      double fb_jpsi = 0.; resTree->SetBranchAddress("b_jpsi_tauzMass", &fb_jpsi);
      double fb_jpsi_err = 0.; resTree->SetBranchAddress("b_jpsi_tauzMass_err", &fb_jpsi_err);
      double N_jpsi = 0.;
      double N_jpsi_err = 0.;

      if (!isMC) { 
        resTree->SetBranchAddress("fJpsi_tauzMass", &N_jpsi); 
        resTree->SetBranchAddress("fJpsi_tauzMass_err", &N_jpsi_err);
      } // tauz fit is not used to determine nJ/psi in MC
      else { 
        resTree->SetBranchAddress("fJpsi_mass", &N_jpsi); 
        resTree->SetBranchAddress("fJpsi_mass_err", &N_jpsi_err);
      }
      /*
      double fb_psi2s = 0.; resTree->SetBranchAddress("b_psi2s_tauzMass", &fb_psi2s);
      double fb_psi2s_err = 0.; resTree->SetBranchAddress("b_psi2s_tauzMass_err", &fb_psi2s_err);
      double N_psi2s = 0.; resTree->SetBranchAddress("fPsi2s_tauzMass", &N_Psi2s);
      double N_psi2s_err = 0.; resTree->SetBranchAddress("fPsi2s_tauzMass_err", &N_Psi2s_err);
      */
      
      resTree->GetEntry(0);

      cout<<"[INFO] This tree has the following bin selection, getting the results for pt ["<<ptMin<<"-"<<ptMax<<"], rap ["<<rapMin<<"-"<<rapMax<<"], cent ["<<centMin<<"-"<<centMax<<"], chi2 ["<<chi2Min<<"-"<<chi2Max<<"]"<<endl;
      if (axisName.find("centrality")!=std::string::npos) { //if plotting as function of centrality, the centrality of the result needs to be in the range but the pt need to be the exact edges
	
        if (centMin < incMinCent || centMax > incMaxCent)
          continue;
	if (fabs(centMin - incMinCent)<0.00001 && fabs(centMax - incMaxCent)<0.00001)
	  continue;
        if (fabs(ptMin - incMinPt)>0.00001 || fabs(ptMax - incMaxPt)>0.00001)
          continue;
        if (fabs(rapMin - incMinRap)>0.00001 || fabs(rapMax - incMaxRap)>0.00001)
          continue;
	if (!diffChi2 && (fabs(chi2Min - incMinChi2)>0.00001 || fabs(chi2Max - incMaxChi2)>0.00001))
	  continue;
      
	//cout<<"[INFO] This tree passed the bin selection, getting the results for pt ["<<ptMin<<"-"<<ptMax<<"], rap ["<<rapMin<<"-"<<rapMax<<"], cent ["<<centMin<<"-"<<centMax<<"]"<<endl;
	binEdges[iBin] = centMin;
	lastEdge = centMax;
      }//end of if centrality
      else if (axisName.find("pt")!=std::string::npos) {
        if (ptMin < incMinPt || ptMax > incMaxPt)
          continue;
	if (fabs(ptMin - incMinPt) < 0.00001 && fabs(ptMax - incMaxPt) <0.00001)
	  continue;
        if (fabs(centMin - incMinCent)>0.00001 || fabs(centMax - incMaxCent)>0.00001)
          continue;
        if (fabs(rapMin - incMinRap)>0.00001 || fabs(rapMax - incMaxRap)>0.00001)
          continue;
	// if (!diffChi2 && (fabs(chi2Min - incMinChi2)>0.00001 || fabs(chi2Max - incMaxChi2)>0.00001)) // NOTE: removing chi2 condition to allow different chi2 cuts for different pt bins
	  // continue;

	cout<<"[INFO] This tree passed the bin selection, getting the results for pt ["<<ptMin<<"-"<<ptMax<<"], rap ["<<rapMin<<"-"<<rapMax<<"], cent ["<<centMin<<"-"<<centMax<<"]"<<endl;
		
	binEdges[iBin] = ptMin;
	lastEdge = ptMax;
      }//end of if pt
      else if (axisName.find("rap")!=std::string::npos) {
	if (rapMin < incMinRap || rapMax > incMaxRap)
          continue;
	if (fabs(rapMin - incMinRap)<0.00001 && fabs(rapMax - incMaxRap)<0.00001)
	  continue;
        if (fabs(centMin - incMinCent)>0.00001 || fabs(centMax - incMaxCent)>0.00001)
          continue;
        if (fabs(ptMin - incMinPt)>0.00001 || fabs(ptMax - incMaxPt)>0.00001)
          continue;
	if (!diffChi2 && (fabs(chi2Min - incMinChi2)>0.00001 || fabs(chi2Max - incMaxChi2)>0.00001))
	  continue;

	//cout<<"[INFO] This tree passed the bin selection, getting the results for pt ["<<ptMin<<"-"<<ptMax<<"], rap ["<<rapMin<<"-"<<rapMax<<"], cent ["<<centMin<<"-"<<centMax<<"]"<<endl;
	
	binEdges[iBin] = rapMin;
	lastEdge = rapMax;
      }//end of rap
      else if (axisName.find("chi2")!=std::string::npos) {
	if (chi2Min < incMinChi2 || chi2Max > incMaxChi2)
          continue;
	if (fabs(chi2Min - incMinChi2)<0.00001 && fabs(chi2Max - incMaxChi2)<0.00001)
	  continue;
        if (fabs(centMin - incMinCent)>0.00001 || fabs(centMax - incMaxCent)>0.00001)
          continue;
        if (fabs(rapMin - incMinRap)>0.00001 || fabs(rapMax - incMaxRap)>0.00001)
          continue;
	if (fabs(ptMin - incMinPt)>0.00001 || fabs(ptMax - incMaxPt)>0.00001)
	  continue;
	//cout<<"[INFO] This tree passed the bin selection, getting the results for pt ["<<ptMin<<"-"<<ptMax<<"], rap ["<<rapMin<<"-"<<rapMax<<"], cent ["<<centMin<<"-"<<centMax<<"]"<<endl;
	
	binEdges[iBin] = chi2Min;
	lastEdge = chi2Max;
      }//end of chi2
	
      // "prompt" N_jpsi can also mean "non-prompt" in case of inserted MC (then it's just equal to the MC signal...)
      if (!isMC) { 
        resVal_pr[iBin] = N_jpsi*(1-fb_jpsi);
        resVal_npr[iBin] = N_jpsi*fb_jpsi;
        // fb = 0 or N = 0 makes the relative-error ratio NaN/inf and breaks the histogram
        if (fb_jpsi > 0 && N_jpsi > 0) {
          resErr_pr[iBin] = resVal_pr[iBin]*sqrt(pow((fb_jpsi_err/fb_jpsi),2)+pow((N_jpsi_err/N_jpsi),2)); //correlation needs to be taken into account
          resErr_npr[iBin] = resVal_npr[iBin]*sqrt(pow((fb_jpsi_err/fb_jpsi),2)+pow((N_jpsi_err/N_jpsi),2)); //correlation needs to be taken into account
        }
        else {
          resErr_pr[iBin] = 0.;
          resErr_npr[iBin] = 0.;
        }
      }
      else { 
        resVal_pr[iBin] = N_jpsi;
        resErr_pr[iBin] = N_jpsi_err;
        resVal_npr[iBin] = N_jpsi;
        resErr_npr[iBin] = N_jpsi_err;
      }
      resVal_fb[iBin] = fb_jpsi;
      resErr_fb[iBin] = fb_jpsi_err;

      // A x eff corrected fb: fb_corr = fb / [fb + (1 - fb) r],  r = (A x eff)_np / (A x eff)_p
      resVal_fbCorr[iBin] = fb_jpsi;
      resErr_fbCorr[iBin] = fb_jpsi_err;
      if (hAccEffRatio) {
        double xMin = 0., xMax = 0.;
        if (axisName.find("pt") != std::string::npos) { xMin = ptMin; xMax = ptMax; }
        else if (axisName.find("rap") != std::string::npos) { xMin = rapMin; xMax = rapMax; }
        double r = 0., rErr = 0.;
        if (getAccEffRatio(hAccEffRatio, xMin, xMax, r, rErr)) {
          const double D = fb_jpsi + (1. - fb_jpsi) * r;
          if (D > 0) {
            const double dFb = r / (D * D);                         // d fb_corr / d fb
            const double dR = -fb_jpsi * (1. - fb_jpsi) / (D * D);  // d fb_corr / d r
            resVal_fbCorr[iBin] = fb_jpsi / D;
            resErr_fbCorr[iBin] = sqrt(pow(dFb * fb_jpsi_err, 2) + pow(dR * rErr, 2));
            anyFbCorr = true;
            cout << "[INFO] fb correction: bin " << iBin << " r = " << r << " +- " << rErr
                 << " | fb = " << fb_jpsi << " +- " << fb_jpsi_err
                 << " -> fb_corr = " << resVal_fbCorr[iBin] << " +- " << resErr_fbCorr[iBin] << endl;
          }
        }
      }

      iBin++;
    }//end of if TTree
  }//end of while loop on file components

  //cout<<"iBin"
  binEdges[iBin] = lastEdge;
      
  nbins = iBin;
  TH1D* results_fb = new TH1D(Form("results_fb_%s", axisName.c_str()), "", nbins, binEdges);

  results_fb->SetLineColor(kBlue+2);
  results_fb->SetLineWidth(2);
  results_fb->SetMarkerStyle(kFullCircle);
  results_fb->SetMarkerColor(kBlue+1);
  
  results_fb->GetYaxis()->SetLabelSize(0.03);
  results_fb->GetYaxis()->SetTitleSize(0.04);
  results_fb->GetYaxis()->SetTitleOffset(1.3);
  results_fb->GetYaxis()->SetTitleFont(42);
  results_fb->GetYaxis()->CenterTitle(kTRUE);
  
  results_fb->GetXaxis()->SetLabelSize(0.04);
  results_fb->GetXaxis()->CenterTitle(kTRUE);
  results_fb->GetXaxis()->SetTitleSize(0.04);
  results_fb->GetXaxis()->SetTitleFont(42);
  results_fb->GetXaxis()->SetTitleOffset(1.);
  if (axisName.find("centrality")!=std::string::npos) {
    results_fb->GetXaxis()->SetTitle("Centrality"); 
  }
  else if (axisName.find("pt")!=std::string::npos) {
    results_fb->GetXaxis()->SetTitle("p_{T}"); 
  }
  else if (axisName.find("rap")!=std::string::npos) {
    results_fb->GetXaxis()->SetTitle("y"); 
  }
  else if (axisName.find("chi2")!=std::string::npos) {
    results_fb->GetXaxis()->SetTitle("#chi^{2}_{matching}"); 
  }
  TH1D* results_fbCorr = (TH1D*) results_fb->Clone(Form("results_fbCorr_%s", axisName.c_str()));
  results_fbCorr->SetLineColor(kRed+1);
  results_fbCorr->SetMarkerColor(kRed+1);
  results_fbCorr->SetMarkerStyle(kFullSquare);
  TH1D* results_pr = (TH1D*) results_fb->Clone(Form("results_pr_%s", axisName.c_str()));
  TH1D* results_npr = (TH1D*) results_fb->Clone(Form("results_npr_%s", axisName.c_str()));

  results_fb->GetYaxis()->SetTitle("b fraction");
  results_fb->GetYaxis()->SetRangeUser(0,0.5);//*std::max_element(resVal_fb, resVal_fb+nbins)*1.2);
  if (isMC && axisName.find("pt") != std::string::npos) {
    results_pr->GetYaxis()->SetTitle("dN_{prompt J/#psi}/dp_{T}");
    results_npr->GetYaxis()->SetTitle("dN_{non-prompt J/#psi}/dp_{T}");
  }
  else {
    results_pr->GetYaxis()->SetTitle("N_{prompt J/#psi}");
    results_npr->GetYaxis()->SetTitle("N_{non-prompt J/#psi}");
  }
  // calculate y-axis range
  double maxPr = 0.;
  double maxNpr = 0.;
  for (int j = 0; j < nbins; j++) {
    double pr = resVal_pr[j];
    double npr = resVal_npr[j];
    if (isMC && axisName.find("pt") != std::string::npos) {
      double binWidth = binEdges[j+1] - binEdges[j];
      pr /= binWidth;
      npr /= binWidth;
    }
    maxPr = std::max(maxPr, pr);
    maxNpr = std::max(maxNpr, npr);
  }

results_pr->GetYaxis()->SetRangeUser(0, maxPr * 1.2);
results_npr->GetYaxis()->SetRangeUser(0, maxNpr * 1.2);
  //results_fb->Draw();
  
  auto safe = [](double e){ return std::isfinite(e) ? e : 0.; };
  for (int j = 0; j < nbins; j++) {
    int jBin = results_fb->FindFixBin((binEdges[j] + binEdges[j+1]) / 2.);
    results_fb->SetBinContent(jBin, resVal_fb[j]);
    results_fb->SetBinError(jBin, safe(resErr_fb[j]));
    results_fbCorr->SetBinContent(jBin, resVal_fbCorr[j]);
    results_fbCorr->SetBinError(jBin, safe(resErr_fbCorr[j]));
    if (isMC && axisName.find("pt") != std::string::npos) {
        double binWidth = binEdges[j+1] - binEdges[j];
        // MC pT: dN/dpT
        results_pr->SetBinContent(jBin, resVal_pr[j] / binWidth);
        results_pr->SetBinError(jBin, safe(resErr_pr[j] / binWidth));
        results_npr->SetBinContent(jBin, resVal_npr[j] / binWidth);
        results_npr->SetBinError(jBin, safe(resErr_npr[j] / binWidth));
    }
    else {
        // Data, or MC for variables other than pT: counts
        results_pr->SetBinContent(jBin, resVal_pr[j]);
        results_pr->SetBinError(jBin, safe(resErr_pr[j]));
        results_npr->SetBinContent(jBin, resVal_npr[j]);
        results_npr->SetBinError(jBin, safe(resErr_npr[j]));
    }
  }

  string rangeName = Form("_pt_%d_%d_rap_%d_%d_cent_%d_%d_chi2_%d_%d",
			  (int) (10*incMinPt),
			  (int) (10*incMaxPt),
			  (int) (10*incMinRap),
			  (int) (10*incMaxRap),
			  (int) incMinCent,
			  (int) incMaxCent,
			  (int) incMinChi2,
			  (int) incMaxChi2);

  TCanvas *cfb = new TCanvas("cfb", "", 800, 800);
  cfb->cd();
  results_fb->Draw("PE1");
  TLegend *legFb = nullptr;
  if (anyFbCorr) {
    results_fbCorr->Draw("PE1 same");
    legFb = new TLegend(0.15, 0.75, 0.50, 0.88);
    legFb->SetBorderSize(0);
    legFb->SetFillStyle(0);
    legFb->AddEntry(results_fb, "raw", "lep");
    legFb->AddEntry(results_fbCorr, "A#times#varepsilon corrected", "lep");
    legFb->Draw();
  }
  
  float xText=0.5; float yText=0.5;
  
  TLatex* textAlice_fb = AliceText(ispO);
  // cut text top right (above the high-pT points), not at (xText, yText) where it overlaps the last bin
  TLatex* textCut_fb = cutTextResult(ispO, axisName, 0.55, 0.85, incMinCent, incMaxCent, incMinPt, incMaxPt, incMaxRap, incMinRap, incMinChi2, incMaxChi2, diffChi2);
  textAlice_fb->Draw();
  textCut_fb->Draw();
  string outDirName = Form("output/outputFits_%s%s_%s", ispO?"pO":"OO", isMC?"_MC":"", caseName);
  cfb->SaveAs(Form("%s/0results_%s%s_FB_vs%s_%s%s.pdf", outDirName.c_str(), ispO?"pO":"OO", isMC?"_MC":"", axisName.c_str(), caseName, rangeName.c_str()));
  
  TCanvas *cpr = new TCanvas("cpr", "", 800, 800);
  cpr->cd();
  results_pr->Draw("E1");
  TLatex* textAlice_pr = AliceText(ispO);
  TLatex* textCut_pr = cutTextResult(ispO, axisName,xText, yText, incMinCent, incMaxCent, incMinPt, incMaxPt, incMaxRap, incMinRap, incMinChi2, incMaxChi2, diffChi2);
  textAlice_pr->Draw();
  textCut_pr->Draw("same");
  cpr->SaveAs(Form("%s/0results_%s%s_PR_vs%s_%s%s.pdf", outDirName.c_str(), ispO?"pO":"OO", isMC?"_MC":"", axisName.c_str(), caseName, rangeName.c_str()));

  TCanvas *cnpr = new TCanvas("cnpr", "", 800, 800);
  cnpr->cd();
  results_npr->Draw("E1");
  TLatex* textAlice_npr = AliceText(ispO);
  TLatex* textCut_npr = cutTextResult(ispO, axisName,xText, yText, incMinCent, incMaxCent, incMinPt, incMaxPt, incMaxRap, incMinRap, incMinChi2, incMaxChi2, diffChi2);
  textAlice_npr->Draw("same");
  textCut_npr->Draw("same");
  cnpr->SaveAs(Form("%s/0results_%s%s_NPR_vs%s_%s%s.pdf", outDirName.c_str(), ispO?"pO":"OO", isMC?"_MC":"", axisName.c_str(), caseName, rangeName.c_str()));
  
  fHist->Close();
}
