
#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include <map>
#include <cmath>
#include <algorithm>
#include <cstdlib>

#include <TROOT.h>
#include <TCanvas.h>
#include <TGraphErrors.h>
#include <TMultiGraph.h>
#include <TLegend.h>
#include <TAxis.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TString.h>
#include <TColor.h>

using namespace std;

// ============================================================
// CONFIGURATION
// ============================================================

bool use_pO = true;
bool use_OO = true;

bool plotData = true;
bool plotMC   = false;

bool skipIntegratedBin = true;

const char* outputDir = "plots";

// ============================================================
// OBSERVABLE DEFINITION
// ============================================================

struct Observable {
    string name;
    string label;
    string group;
    int color;
    double Ymin;
    double Ymax;
    bool logY;
};

// Ymin >= Ymax means: automatic y range from the plotted points (with headroom for the legend).
// logY: log scale with an automatic range. For the means (all negative) -mean is drawn on a log scale.
// All Gaussian components (0-3) are listed; components that are not in the fit model have NaN in the
// summary TSV, are skipped by ParseValue and therefore do not appear. So the number of Gaussians can
// differ per pT bin (model_tauzRes per row of the config).
vector<Observable> GetObservables(bool /*isOO*/)
{
    const int gausColor[4] = {kRed+1, kBlue+1, kGreen+2, kMagenta+1};
    vector<Observable> obs = {
        {"fit chi2 (last performed)", "Fit #chi^{2}/ndf", "chi2", kBlack, 0, 0, false},
        {"fit chi2 (last performed)", "Fit #chi^{2}/ndf zoomed", "chi2zoom", kBlack, 0, 3, false},

        // common mean (Gauss2/3/4); dropped from the plot when the per-Gaussian means are available
        {"mean_tauzRes (mm)", "#tau_{z0}", "mean", kBlack, 0, 0, false},
    };
    // per-Gaussian means (Gauss2/3/4VarMeans)
    for (int i = 0; i < 4; i++)
        obs.push_back({"mean" + to_string(i) + "_tauzRes (mm)", "#tau_{z0;" + to_string(i) + "}", "mean", gausColor[i], 0, 0, true});
    for (int i = 0; i < 4; i++)
        obs.push_back({"sigma" + to_string(i) + "_tauzRes (mm)", "#sigma_{" + to_string(i) + "}", "sigma", gausColor[i], 0, 0, true});
    for (int i = 0; i < 3; i++)
        obs.push_back({"fGaus" + to_string(i) + "_tauzRes", "f_{" + to_string(i) + "}", "fraction", gausColor[i], 0, 0, true});

    return obs;
}

// ============================================================
// DATA STRUCTURE
// ============================================================

struct DataPoint {
    double x;
    double ex;
    double y;
    double ey;
};

struct Table {
    vector<double> ptMin;
    vector<double> ptMax;
    map<string, vector<DataPoint>> values;
};

// ============================================================
// PARSE VALUE AND UNCERTAINTY
// Example: 0.002 (7.9892e-08)
// ============================================================

bool ParseValue(string input, double& value, double& error)
{
    size_t pos = input.find('(');

    string valStr = input.substr(0, pos);
    string errStr = "0";

    if (pos != string::npos) {
        size_t end = input.find(')', pos);
        if (end != string::npos)
            errStr = input.substr(pos + 1, end - pos - 1);
    }

    try {
        size_t n1, n2;

        value = stod(valStr, &n1);
        error = stod(errStr, &n2);

        if (!isfinite(value) || !isfinite(error))
            return false;

        return true;
    }
    catch (...) {
        return false;
    }
}

// The number of Gaussians can differ per pT bin (e.g. Gauss2VarMeans in the last bin and Gauss4VarMeans
// elsewhere). The widest Gaussian of a reduced model plays the role of the widest Gaussian of the full
// model, so its mean and width are drawn as the outermost component (and not among the inner ones).
void RemapReducedModels(Table& table)
{
    auto key = [](const char* par, int i) { return string(par) + to_string(i) + "_tauzRes (mm)"; };
    map<double, int> nGaus; // pT bin centre -> number of Gaussians
    for (int i = 0; i < 4; i++)
        for (const auto& pt : table.values[key("sigma", i)]) nGaus[pt.x] = max(nGaus[pt.x], i + 1);
    int nMax = 0;
    for (const auto& kv : nGaus) nMax = max(nMax, kv.second);
    for (const auto& kv : nGaus) {
        const int n = kv.second;
        if (n == 0 || n == nMax) continue;
        for (const char* par : {"sigma", "mean"}) {
            auto& from = table.values[key(par, n - 1)];
            auto& to = table.values[key(par, nMax - 1)];
            for (auto it = from.begin(); it != from.end(); ) {
                if (it->x == kv.first) { to.push_back(*it); it = from.erase(it); }
                else ++it;
            }
            sort(to.begin(), to.end(), [](const auto& a, const auto& b) { return a.x < b.x; });
        }
        cout << "[INFO] pT bin at " << kv.first << ": " << n << " Gaussians, widest drawn as component " << nMax - 1 << endl;
    }
}

// ============================================================
// READ TSV
// ============================================================

Table ReadTable(const char* filename, const vector<Observable>& observables)
{
    Table table;

    ifstream file(filename);

    if (!file.is_open()) {
        cerr << "[ERROR] Cannot open " << filename << endl;
        return table;
    }

    string line;

    if (!getline(file, line))
        return table;

    vector<string> headers;
    stringstream headerStream(line);
    string field;

    while (getline(headerStream, field, '\t'))
        headers.push_back(field);

    map<string, int> columns;

    for (int i = 0; i < (int)headers.size(); ++i) {
        string h = headers[i];

        if (!h.empty() && h.back() == '\r')
            h.pop_back();

        columns[h] = i;
    }

    if (!columns.count("pT_bin (GeV/c)")) {
        cerr << "[ERROR] Missing pT_bin column in "
             << filename << endl;
        return table;
    }

    for (const auto& obs : observables) {
        if (!columns.count(obs.name)) {
            cerr << "[WARNING] Missing column "
                 << obs.name << " in " << filename << endl;
        }
    }

    while (getline(file, line)) {

        if (line.empty())
            continue;

        vector<string> fields;
        stringstream ss(line);

        while (getline(ss, field, '\t'))
            fields.push_back(field);

        if (fields.size() < headers.size())
            continue;

        double low, high;

        string bin = fields[columns["pT_bin (GeV/c)"]];

        size_t comma = bin.find(',');
        size_t left  = bin.find('[');
        size_t right = bin.find(']');

        if (comma == string::npos ||
            left == string::npos ||
            right == string::npos)
            continue;

        try {
            low = stod(bin.substr(left + 1, comma - left - 1));
            high = stod(bin.substr(comma + 1, right - comma - 1));
        }
        catch (...) {
            continue;
        }

        if (skipIntegratedBin && low == 0 && high == 20)
            continue;

        double x = 0.5 * (low + high);
        double ex = 0.5 * (high - low);

        table.ptMin.push_back(low);
        table.ptMax.push_back(high);

        for (const auto& obs : observables) {

            if (!columns.count(obs.name))
                continue;

            double value, error;

            if (!ParseValue(fields[columns[obs.name]], value, error))
                continue;

            table.values[obs.name].push_back(
                {x, ex, value, error}
            );
        }
    }

    RemapReducedModels(table);
    return table;
}

// ============================================================
// DRAW ONE OBSERVABLE GROUP
// ============================================================

void DrawGroup(
    const string& group,
    const vector<Observable>& observables,
    const Table& data,
    const Table& mc,
    bool hasData,
    bool hasMC,
    const string& system)
{
    TCanvas* canvas = new TCanvas(
        Form("c_%s_%s", system.c_str(), group.c_str()),
        Form("%s - %s", system.c_str(), group.c_str()),
        900, 650
    );

    TMultiGraph* mg = new TMultiGraph();

    TLegend* legend = new TLegend(0.68, 0.68, 0.89, 0.89);
    legend->SetBorderSize(0);
    legend->SetFillStyle(0);

    // With variable means the common mean_tauzRes is not used by the model (written as 0): skip it
    auto hasPoints = [&](const string& name) {
        return (hasData && data.values.count(name) && !data.values.at(name).empty()) ||
               (hasMC && mc.values.count(name) && !mc.values.at(name).empty());
    };
    bool hasVarMeans = false;
    for (int i = 0; i < 4; i++) hasVarMeans |= hasPoints("mean" + to_string(i) + "_tauzRes (mm)");

    // Means: if all plotted means are negative, draw -mean on a log scale (core ~0.01 mm, tail ~1 mm)
    bool groupLog = false;
    for (const auto& obs : observables) if (obs.group == group) groupLog |= obs.logY;
    double ySign = 1.;
    if (group == "mean") {
        bool allNeg = true;
        for (const auto& obs : observables) {
            if (obs.group != group || (hasVarMeans && obs.name == "mean_tauzRes (mm)")) continue;
            for (const Table* t : {&data, &mc})
                if (t->values.count(obs.name)) for (const auto& p : t->values.at(obs.name)) allNeg &= (p.y < 0);
        }
        if (allNeg && groupLog) ySign = -1.;
        else groupLog = false;
    }

    // small horizontal offset per component so overlapping points stay visible
    int iSeries = 0;
    double yLo = 1e30, yHi = -1e30;

    for (const auto& obs : observables) {

        if (obs.group != group)
            continue;
        if (hasVarMeans && obs.name == "mean_tauzRes (mm)")
            continue;
        if (!hasPoints(obs.name))
            continue;
        const double xShift = 0.12 * iSeries++;

        // DATA: solid line
        if (hasData && data.values.count(obs.name)) {

            const auto& points = data.values.at(obs.name);

            if (!points.empty()) {

                TGraphErrors* gr = new TGraphErrors(points.size());

                for (int i = 0; i < (int)points.size(); ++i) {
                    const double y = ySign * points[i].y;
                    gr->SetPoint(i, points[i].x + xShift, y);
                    gr->SetPointError(i, points[i].ex, points[i].ey);
                    // range from the central values (+ errors if they stay positive on a log scale)
                    const double lo = (groupLog && y - points[i].ey <= 0) ? y : y - points[i].ey;
                    yLo = std::min(yLo, lo);
                    yHi = std::max(yHi, y + points[i].ey);
                }

                gr->SetLineColor(obs.color);
                gr->SetMarkerColor(obs.color);
                gr->SetMarkerStyle(20);
                gr->SetMarkerSize(0.9);
                gr->SetLineWidth(2);
                gr->SetLineStyle(1);

                mg->Add(gr, "P");

                legend->AddEntry(
                    gr,
                    Form("%s - Data", obs.label.c_str()),
                    "p"
                );
            }
        }

        // MC: dashed line
        if (hasMC && mc.values.count(obs.name)) {

            const auto& points = mc.values.at(obs.name);

            if (!points.empty()) {

                TGraphErrors* gr = new TGraphErrors(points.size());

                for (int i = 0; i < (int)points.size(); ++i) {
                    const double y = ySign * points[i].y;
                    gr->SetPoint(i, points[i].x + xShift, y);
                    gr->SetPointError(i, points[i].ex, points[i].ey);
                    // range from the central values (+ errors if they stay positive on a log scale)
                    const double lo = (groupLog && y - points[i].ey <= 0) ? y : y - points[i].ey;
                    yLo = std::min(yLo, lo);
                    yHi = std::max(yHi, y + points[i].ey);
                }

                gr->SetLineColor(obs.color);
                gr->SetMarkerColor(obs.color);
                gr->SetMarkerStyle(24);
                gr->SetMarkerSize(0.9);
                gr->SetLineWidth(2);
                gr->SetLineStyle(2);

                mg->Add(gr, "P");

                legend->AddEntry(
                    gr,
                    Form("%s - MC", obs.label.c_str()),
                    "p"
                );
            }
        }
    }

    if (!mg->GetListOfGraphs()) {
        cout << "[INFO] Nothing to plot for " << system << " " << group << endl;
        return;
    }

    mg->SetTitle("");
    mg->Draw("A");

    mg->SetTitle(Form("%s", system.c_str()));
    mg->GetXaxis()->SetTitle("p_{T} (GeV/c)");
    string yTitle = "Fit parameter";
    if (group == "mean") yTitle = ySign < 0 ? "#minus #tau_{z} resolution mean (mm)" : "#tau_{z} resolution mean (mm)";
    else if (group == "sigma") yTitle = "#tau_{z} resolution width (mm)";
    else if (group == "fraction") yTitle = "Gaussian fraction";
    else if (group == "chi2" || group == "chi2zoom") yTitle = "#chi^{2}/ndf";
    mg->GetYaxis()->SetTitle(yTitle.c_str());

    mg->GetXaxis()->SetLimits(0, 12);

    mg->GetXaxis()->SetTitleSize(0.045);
    mg->GetYaxis()->SetTitleSize(0.045);

    mg->GetXaxis()->SetLabelSize(0.04);
    mg->GetYaxis()->SetLabelSize(0.04);

    legend->Draw();

    canvas->SetTicks(1, 1);
    canvas->SetLeftMargin(0.13);
    canvas->SetBottomMargin(0.12);

    // y range: fixed if given, otherwise from the points with ~40% (linear) or ~1 decade (log) headroom
    // at the top for the legend
    for (const auto& obs : observables) {
        if (obs.group != group) continue;
        if (obs.Ymin < obs.Ymax) mg->GetYaxis()->SetRangeUser(obs.Ymin, obs.Ymax);
        else if (yLo < yHi || (groupLog && yHi > 0)) {
            if (groupLog && yHi > 0) {
                yLo = std::max(yLo, 1e-3 * yHi);   // e.g. a fraction ~1e-8 at its limit: do not stretch the axis
                const double decades = std::log10(yHi / yLo);
                double top = yHi * std::pow(10., 0.6 * decades + 0.4);
                if (group == "fraction") top = std::min(top, 3.);   // fractions <= 1 (room for the legend)
                mg->GetYaxis()->SetRangeUser(yLo / std::pow(10., 0.15 * decades + 0.15), top);
                canvas->SetLogy();
            }
            else {
                const double span = yHi - yLo;
                double lo = yLo - 0.15 * span, hi = yHi + 0.6 * span;
                if (yLo >= 0 && lo < 0) lo = 0;   // chi2, fractions: no negative axis
                mg->GetYaxis()->SetRangeUser(lo, hi);
            }
        }
        break;
    }

    canvas->SaveAs(
        Form("%s/%s_%s.pdf",
             outputDir, system.c_str(), group.c_str())
    );

    canvas->SaveAs(
        Form("%s/%s_%s.png",
             outputDir, system.c_str(), group.c_str())
    );
}

// ============================================================
// MAIN
// ============================================================

void compareDataAndMCfitParams(
    const char* caseName_pO_data,
    const char* caseName_pO_MC,
    const char* caseName_OO_data,
    const char* caseName_OO_MC,
    const char* outDir = "plots",   // e.g. a separate directory for the summary plots of a systematic case
    bool dopO = true,
    bool doOO = true)
{
    gStyle->SetOptStat(0);
    outputDir = outDir;
    use_pO = dopO;
    use_OO = doOO;

    // ========================================================
    // CONSTRUCT INPUT FILENAMES FROM ARGUMENTS
    // ========================================================

    TString file_pO_data = Form(
        "output/fitSummary_pO_%s.tsv",
        caseName_pO_data
    );

    TString file_pO_MC = Form(
        "output/fitSummary_pO_MC_%s.tsv",
        caseName_pO_MC
    );

    TString file_OO_data = Form(
        "output/fitSummary_OO_%s.tsv",
        caseName_OO_data
    );

    TString file_OO_MC = Form(
        "output/fitSummary_OO_MC_%s.tsv",
        caseName_OO_MC
    );

    cout << "\n[INFO] Input files:" << endl;
    cout << "pO data: " << file_pO_data << endl;
    cout << "pO MC:   " << file_pO_MC << endl;
    cout << "OO data: " << file_OO_data << endl;
    cout << "OO MC:   " << file_OO_MC << endl;

    // ========================================================
    // VALIDATION
    // ========================================================

    if (!use_pO && !use_OO) {
        cout << "[ERROR] Select at least one collision system." << endl;
        return;
    }

    if (!plotData && !plotMC) {
        cout << "[ERROR] Select data and/or MC." << endl;
        return;
    }

    gSystem->mkdir(outputDir, true);

    vector<string> groups = {
        "chi2", "chi2zoom", "mean", "sigma", "fraction"
    };

    // ========================================================
    // pO
    // ========================================================

    if (use_pO) {

        auto observables = GetObservables(false);

        Table data, mc;

        if (plotData)
            data = ReadTable(file_pO_data.Data(), observables);

        if (plotMC)
            mc = ReadTable(file_pO_MC.Data(), observables);

        for (const auto& group : groups) {
            DrawGroup(
                group, observables, data, mc,
                plotData, plotMC, "pO"
            );
        }
    }

    // ========================================================
    // OO
    // ========================================================

    if (use_OO) {

        auto observables = GetObservables(true);

        Table data, mc;

        if (plotData)
            data = ReadTable(file_OO_data.Data(), observables);

        if (plotMC)
            mc = ReadTable(file_OO_MC.Data(), observables);

        for (const auto& group : groups) {
            DrawGroup(
                group, observables, data, mc,
                plotData, plotMC, "OO"
            );
        }
    }

    cout << "\n[INFO] Plots saved in " << outputDir << endl;
}
