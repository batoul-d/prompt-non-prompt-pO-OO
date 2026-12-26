#!/bin/bash

# ============================================================
# CONFIGURATION
# ============================================================

# TODO: add sweight plots in a different part of the html file

# Run analysis
RUN_ANALYSIS=true
MC=false
DO_QC=true
SAVE_LOG=true
SPLOT_QA=false
ACC_EFF=false        # run AccEff/run_acceptanceXefficiency.sh and add an A x eff section to the report

# Collision systems
PO=true
OO=true

# Case names
# PO_CASE="fineBins_copy_VWG"
PO_CASE="fineBins_copy_3GaussVarMeans"
PO_CASE_MC="fineBins_copy"
OO_CASE="fineBins_VWG_4Gaussians"
OO_CASE_MC="fineBins_VWG_4Gaussians"

# Mass background variations (MC cases can stay at the nominal ones: MC fits have no background)
# PO_CASE="fineBins_copy_VWG"
# PO_CASE="fineBins_copy_Exp"
# PO_CASE="fineBins_copy_DoubleExp"
# PO_CASE="fineBins_copy_ExpPowLaw"
# OO_CASE="fineBins_Exp_4Gaussians"
# OO_CASE="fineBins_DoubleExp_4Gaussians"
# OO_CASE="fineBins_ExpPowLaw_4Gaussians"

# PO_CASE="fineBins_copy_3GaussVarMeans"
# OO_CASE="fineBins_VWG_4GaussVarMeans"

# ------------------------------------------------------------
# Systematics
# ------------------------------------------------------------
# DO_SYSTEMATICS: run every case below through the same chain as the nominal case, then compare
# the fb of each case with the nominal one (systematics.C -> output/systematics_<pO|OO>/, and the
# report). Each entry is "<source>:<case>": <case> is the name of the input files
# (inputFiles/initialPars_{mass,tauz}_<pO|OO>_<case>.txt). Cases with the same <source> are one
# systematic: its uncertainty is the largest |fb_case - fb_nominal| / fb_nominal of its cases, and
# the sources are added in quadrature.
DO_SYSTEMATICS=false
RUN_SYSTEMATICS_FITS=true   # false: only remake the systematics tables/plots from existing fit outputs
PLOT_ALL_CASES=false        # also put the fit and summary plots of every systematic case in the report (large)

PO_SYST_CASES=(
    "massRange:${PO_CASE}_massRange_23_39"   # mass fit range 2.3-3.9 GeV/c^2 (nominal 2.4-4.0)
    "massRange:${PO_CASE}_massRange_25_41"   # mass fit range 2.5-4.1 GeV/c^2
)
OO_SYST_CASES=(
    "massRange:${OO_CASE}_massRange_23_39"
    "massRange:${OO_CASE}_massRange_25_41"
)

# Signal extraction method
METHOD="sPlot"
TAUZ_BKG_TEMPLATE=true   # tauz background: true = RooKeysPdf template, false = parametric fit (TripleDecay)

# Fit options
REMAKE_DS=true
FIT_MASS_1D=true
FIT_TAUZ_1D=true
FIT_TAUZ_NP_1D=true
FIT_2D=true
PLOT_RESULTS=true

# ============================================================
# CALCULATE ACCEPTANCE x EFFICIENCY (when requested)
# ============================================================
# Inputs: AccEff/inputFiles_<pO|OO>_<prompt|nonprompt>.txt (empty list = skip sample)
# fMcDecision selections: see mcRec()/mcGen() in AccEff/run_acceptanceXefficiency.sh

if [ "$ACC_EFF" = true ]; then
    echo "Running acceptance x efficiency"
    bash AccEff/run_acceptanceXefficiency.sh
fi

# ============================================================
# RUN ANALYSIS
# ============================================================

if [ "$RUN_ANALYSIS" = true ]; then

    mkdir -p plots

    LOG_FILE_PO="plots/log_pO.txt"
    LOG_FILE_OO="plots/log_OO.txt"

    if [ "$SAVE_LOG" = true ]; then
        > "$LOG_FILE_PO"
        > "$LOG_FILE_OO"
    fi

    if [ "$PO" = true ]; then
        echo "Running pO analysis: $PO_CASE"

        if [ "$SAVE_LOG" = true ]; then
            echo "Running pO analysis: $PO_CASE" >> "$LOG_FILE_PO"
            root -l -q "InputToResults.C(true, $MC, \"$PO_CASE\", \"$METHOD\", $REMAKE_DS, $FIT_MASS_1D, $FIT_TAUZ_1D, $FIT_TAUZ_NP_1D, $FIT_2D, $PLOT_RESULTS, $TAUZ_BKG_TEMPLATE)" >> "$LOG_FILE_PO" 2>&1
        else
            root -l -q "InputToResults.C(true, $MC, \"$PO_CASE\", \"$METHOD\", $REMAKE_DS, $FIT_MASS_1D, $FIT_TAUZ_1D, $FIT_TAUZ_NP_1D, $FIT_2D, $PLOT_RESULTS, $TAUZ_BKG_TEMPLATE)"
        fi
    fi

    if [ "$OO" = true ]; then
        echo "Running OO analysis: $OO_CASE"

        if [ "$SAVE_LOG" = true ]; then
            echo "Running OO analysis: $OO_CASE" >> "$LOG_FILE_OO"
            root -l -q "InputToResults.C(false, $MC, \"$OO_CASE\", \"$METHOD\", $REMAKE_DS, $FIT_MASS_1D, $FIT_TAUZ_1D, $FIT_TAUZ_NP_1D, $FIT_2D, $PLOT_RESULTS, $TAUZ_BKG_TEMPLATE)" >> "$LOG_FILE_OO" 2>&1
        else
            root -l -q "InputToResults.C(false, $MC, \"$OO_CASE\", \"$METHOD\", $REMAKE_DS, $FIT_MASS_1D, $FIT_TAUZ_1D, $FIT_TAUZ_NP_1D, $FIT_2D, $PLOT_RESULTS, $TAUZ_BKG_TEMPLATE)"
        fi
    fi

fi

# ============================================================
# SYSTEMATICS: run the variations (sequentially, the dataset is reused)
# ============================================================

run_syst_cases() {   # $1 = true for pO, false for OO; $2 = system name; rest = "<source>:<case>" entries
    local ISPO=$1; local SYS=$2; shift 2
    for ENTRY in "$@"; do
        local CASE="${ENTRY#*:}"
        local LOG="plots/log_${SYS}_${CASE}.txt"
        echo "Running $SYS systematic case: $CASE (log: $LOG)"
        root -l -b -q "InputToResults.C($ISPO, $MC, \"$CASE\", \"$METHOD\", false, $FIT_MASS_1D, $FIT_TAUZ_1D, $FIT_TAUZ_NP_1D, $FIT_2D, $PLOT_RESULTS, $TAUZ_BKG_TEMPLATE)" > "$LOG" 2>&1
    done
}

if [ "$DO_SYSTEMATICS" = true ] && [ "$RUN_SYSTEMATICS_FITS" = true ]; then
    mkdir -p plots
    [ "$PO" = true ] && run_syst_cases true pO "${PO_SYST_CASES[@]}"
    [ "$OO" = true ] && run_syst_cases false OO "${OO_SYST_CASES[@]}"
fi

# comma-separated lists for the macros ("" when the systematics are off)
PO_SYST_LIST=""; OO_SYST_LIST=""
if [ "$DO_SYSTEMATICS" = true ]; then
    [ "$PO" = true ] && PO_SYST_LIST=$(IFS=,; echo "${PO_SYST_CASES[*]}")
    [ "$OO" = true ] && OO_SYST_LIST=$(IFS=,; echo "${OO_SYST_CASES[*]}")
fi

# ============================================================
# COMPARISON PLOTS
# ============================================================

if [ "$DO_QC" = true ]; then

    root -l -b -q "compareDataAndMCfitParams.C(\"$PO_CASE\", \"$PO_CASE_MC\", \"$OO_CASE\", \"$OO_CASE_MC\")"

    # final fb vs pT (top of the report); with DO_SYSTEMATICS also the fb per case and the syst. table
    root -l -b -q "systematics.C(\"pO\", \"$PO_CASE\", \"$PO_SYST_LIST\")"
    root -l -b -q "systematics.C(\"OO\", \"$OO_CASE\", \"$OO_SYST_LIST\")"

    # summary plots of every systematic case (only shown with PLOT_ALL_CASES)
    if [ "$DO_SYSTEMATICS" = true ] && [ "$PLOT_ALL_CASES" = true ]; then
        [ "$PO" = true ] && for ENTRY in "${PO_SYST_CASES[@]}"; do CASE="${ENTRY#*:}"
            root -l -b -q "compareDataAndMCfitParams.C(\"$CASE\", \"$PO_CASE_MC\", \"\", \"\", \"output/summaryPlots_pO_$CASE\", true, false)"
        done
        [ "$OO" = true ] && for ENTRY in "${OO_SYST_CASES[@]}"; do CASE="${ENTRY#*:}"
            root -l -b -q "compareDataAndMCfitParams.C(\"\", \"\", \"$CASE\", \"$OO_CASE_MC\", \"output/summaryPlots_OO_$CASE\", false, true)"
        done
    fi

    python3 drawAllPlotsHtml.py "$PO_CASE" "$OO_CASE" "$SPLOT_QA" "$MC" "$ACC_EFF" "$DO_SYSTEMATICS" "$PLOT_ALL_CASES" "$PO_SYST_LIST" "$OO_SYST_LIST"
    open plots/comparison_report.html

fi