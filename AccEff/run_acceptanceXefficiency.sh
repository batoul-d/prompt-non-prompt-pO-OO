#!/bin/bash
# Acceptance x efficiency for prompt and non-prompt J/psi, pO and OO.
#
# Input lists (one AO2D per line, paths relative to this folder):
#   inputFiles_<species>_<prompt|nonprompt>.txt
# An empty (or missing) list means: skip that sample.
#
# Per sample:  dimuonHistosNewMC.C -> denominator (O2rtdilmtreegen)
#              dimuonHistosNew.C   -> numerator   (O2rtdilmtreerec)
# Finally:     plotAccEffRatio.C   -> A x eff per sample and (A x eff)_np / (A x eff)_p

cd "$(dirname "$0")"

# ------------------------------------------------------------------
# Accepted fMcDecision values per sample (comma-separated, "" = all).
# They depend on the MC-signal lists of the train that made the AO2D:
#
#  non-prompt train:
#    REC (cfgBarrelMCRecSignals = "mumuFromJpsi,mumuFromNonPromptJpsi,mumuFromNonPromptPsi2S")
#        3 = non-prompt J/psi | 4 = non-prompt psi(2S) -> mumu
#    GEN (cfgBarrelMCGenSignals = "nonPromptJpsi")  [", nonPromptPsi2S" was dropped: space]
#        1 = non-prompt J/psi
#  prompt train:
#    REC (cfgBarrelMCRecSignals = "mumuFromJpsi,mumuFromPromptJpsi,mumuFromPromptPsi2S")
#        3 = prompt J/psi | 4 = prompt psi(2S) -> mumu
#    GEN (cfgBarrelMCGenSignals = "promptJpsi,promptPsi2S")
#        1 = prompt J/psi | 2 = prompt psi(2S)
#
# Change these if your train used different signal lists.
# ------------------------------------------------------------------
mcRec() {   # $1 = species, $2 = type
  case "$1_$2" in
    pO_prompt)    echo "3" ;;
    pO_nonprompt) echo "1" ;; ## bug should be fixed in newest train !
    OO_prompt)    echo "3" ;;
    OO_nonprompt) echo "3" ;;
  esac
}
mcGen() {   # $1 = species, $2 = type
  case "$1_$2" in
    pO_prompt)    echo "1" ;;
    pO_nonprompt) echo "1" ;;
    OO_prompt)    echo "1" ;;
    OO_nonprompt) echo "1" ;;
  esac
}

for sp in pO OO; do
  for type in prompt nonprompt; do
    list="inputFiles_${sp}_${type}.txt"
    tag="_${sp}_${type}"

    # skip if the list is missing or has no non-empty line
    if [ ! -f "$list" ] || ! grep -q '[^[:space:]]' "$list"; then
      echo "[INFO] $list is empty or missing, skipping ${sp} ${type}"
      rm -f "PtHistogram${tag}.root" "RapidityHistogram${tag}.root" \
            "PtHistogramMC${tag}.root" "RapidityHistogramMC${tag}.root"
      continue
    fi

    gen=$(mcGen "$sp" "$type")
    rec=$(mcRec "$sp" "$type")
    echo "[INFO] Running ${sp} ${type} with $list (gen fMcDecision: '${gen}', rec fMcDecision: '${rec}')"
    root -l -b -q "dimuonHistosNewMC.C(\"$list\",\"O2rtdilmtreegen\",0.0,\"$tag\",\"$gen\")"   # denominator
    root -l -b -q "dimuonHistosNew.C(\"$list\",\"O2rtdilmtreerec\",0.0,\"$tag\",\"$rec\")"     # numerator
  done
done

root -l -b -q plotAccEffRatio.C
