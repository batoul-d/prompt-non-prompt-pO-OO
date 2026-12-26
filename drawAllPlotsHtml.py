
from pathlib import Path
import base64
import html
import pandas as pd
import sys
import csv
import re

# ============================================================
# CONFIGURATION
# ============================================================

if len(sys.argv) < 3:
    print("Usage: python drawAllPlotsHtml.py PO_CASE_NAME OO_CASE_NAME [DRAW_DIAGNOSTICS] [MC] [ACC_EFF]"
          " [DO_SYSTEMATICS] [PLOT_ALL_CASES] [PO_SYST_CASES] [OO_SYST_CASES]")
    print("  *_SYST_CASES: comma-separated '<source>:<case>' entries (as in run_code.sh)")
    sys.exit(1)

PO_CASE_NAME = sys.argv[1]
OO_CASE_NAME = sys.argv[2]

# Optional third argument: true/false
DRAW_DIAGNOSTICS = (
    len(sys.argv) > 3
    and sys.argv[3].lower() in ("true", "1", "yes", "y")
)

# Optional fourth argument: true/false
DRAW_MC = (
    len(sys.argv) > 4
    and sys.argv[4].lower() in ("true", "1", "yes", "y")
)

# Optional fifth argument: true/false
DRAW_ACC_EFF = (
    len(sys.argv) > 5
    and sys.argv[5].lower() in ("true", "1", "yes", "y")
)

def bool_arg(i):
    return len(sys.argv) > i and sys.argv[i].lower() in ("true", "1", "yes", "y")


def syst_cases_arg(i):
    """'<source>:<case>,...' -> [(source, case), ...]"""
    if len(sys.argv) <= i:
        return []
    out = []
    for item in sys.argv[i].split(","):
        item = item.strip()
        if not item:
            continue
        source, _, case = item.rpartition(":")
        out.append((source or "other", case))
    return out


# Optional 6th-9th arguments: systematics (see run_code.sh)
DO_SYSTEMATICS = bool_arg(6)
PLOT_ALL_CASES = bool_arg(7)
PO_SYST_CASES = syst_cases_arg(8) if DO_SYSTEMATICS else []
OO_SYST_CASES = syst_cases_arg(9) if DO_SYSTEMATICS else []

# Output of systematics.C (the final fb plot is made also without systematics)
PO_SYST_DIR = Path("output/systematics_pO")
OO_SYST_DIR = Path("output/systematics_OO")

PO_PLOTS = Path(f"output/outputFits_pO_{PO_CASE_NAME}")
OO_PLOTS = Path(f"output/outputFits_OO_{OO_CASE_NAME}")

# Existing MC fit plot directories
PO_MC_PLOTS = Path(f"output/outputFits_pO_MC_{PO_CASE_NAME}")
OO_MC_PLOTS = Path(f"output/outputFits_OO_MC_{OO_CASE_NAME}")

# MC matching and vertex-association QA directories
PO_MATCHING_PLOTS = Path("output/MC_matching_pO")
OO_MATCHING_PLOTS = Path("output/MC_matching_OO")

SUMMARY_PLOTS = Path("plots")

PO_TABLE = Path(f"output/fitSummary_pO_{PO_CASE_NAME}.tsv")
OO_TABLE = Path(f"output/fitSummary_OO_{OO_CASE_NAME}.tsv")

# MC numerical fitSummary tables
PO_MC_TABLE = Path(f"output/fitSummary_pO_MC_{PO_CASE_NAME}.tsv")
OO_MC_TABLE = Path(f"output/fitSummary_OO_MC_{OO_CASE_NAME}.tsv")

# Initial parameter files
PO_MASS_PARS = Path(f"inputFiles/initialPars_mass_pO_{PO_CASE_NAME}.txt")
PO_TAUZ_PARS = Path(f"inputFiles/initialPars_tauz_pO_{PO_CASE_NAME}.txt")

OO_MASS_PARS = Path(f"inputFiles/initialPars_mass_OO_{OO_CASE_NAME}.txt")
OO_TAUZ_PARS = Path(f"inputFiles/initialPars_tauz_OO_{OO_CASE_NAME}.txt")

# Acceptance x efficiency plots (produced by AccEff/plotAccEffRatio.C)
ACC_EFF_PLOTS = Path("AccEff")

OUTPUT = Path("plots/comparison_report.html")

PLOT_WIDTH = 420

# Prefixes for NLL and sWeight plots
DIAGNOSTIC_PREFIXES = ("c0NLL", "cNLL", "cWeights")

print("PO directory:", PO_PLOTS.resolve())
print("PO exists:", PO_PLOTS.exists())
print("PO is directory:", PO_PLOTS.is_dir())

print("OO directory:", OO_PLOTS.resolve())
print("OO exists:", OO_PLOTS.exists())
print("OO is directory:", OO_PLOTS.is_dir())

print("Draw NLL and sWeight plots:", DRAW_DIAGNOSTICS)
print("Draw MC plots and MC tables:", DRAW_MC)
print("Draw acceptance x efficiency plots:", DRAW_ACC_EFF)

if PO_PLOTS.exists():
    print("PO contents:", list(PO_PLOTS.iterdir())[:10])

if OO_PLOTS.exists():
    print("OO contents:", list(OO_PLOTS.iterdir())[:10])


# ============================================================
# HELPERS
# ============================================================

def load_plots(directory, diagnostics=False):
    """
    Load and sort PDF files.

    diagnostics=False:
        Normal fit plots, including 0results.pdf files.

    diagnostics=True:
        Only NLL and sWeight plots.

    Both exclude the integrated [0,20] bin, except 0results.pdf files.
    """

    if not directory.is_dir():
        print(f"[WARNING] Plot directory does not exist: {directory}")
        return []

    plots = []

    for p in directory.rglob("*"):
        if not p.is_file() or p.suffix.lower() != ".pdf":
            continue

        is_diagnostic = p.stem.startswith(DIAGNOSTIC_PREFIXES)
        is_results = p.stem.startswith("0results")

        # Keep the existing exclusion for integrated [0,20] plots,
        # but do not exclude 0results.pdf files.
        if "0_200" in p.name and not is_results:
            continue

        if diagnostics:
            if is_diagnostic:
                plots.append(p)
        else:
            if not is_diagnostic:
                plots.append(p)

    return sorted(plots)


def image_to_html(path):
    """Embed PDF files directly into the HTML."""

    filename = html.escape(path.stem)
    encoded = base64.b64encode(path.read_bytes()).decode("ascii")

    content = f"""
        <iframe
            src="data:application/pdf;base64,{encoded}"
            width="100%"
            height="500px">
        </iframe>
    """

    return f"""
    <div class="plot">
        {content}
        <div class="caption">{filename}</div>
    </div>
    """


def plots_to_html(directory, diagnostics=False):
    plots = load_plots(directory, diagnostics)

    if not plots:
        return "<p>No PDF files found.</p>"

    return "\n".join(image_to_html(p) for p in plots)


def table_to_html(path):
    """
    Read a tab-separated fitSummary table.

    Returns a warning in the HTML if the table is missing or unreadable.
    """

    if not path.is_file():
        print(f"[WARNING] Table does not exist: {path}")
        return f"<p>Table not found: {html.escape(str(path))}</p>"

    try:
        df = pd.read_csv(path, sep="\t")
    except Exception as exc:
        print(f"[WARNING] Could not read table {path}: {exc}")
        return f"<p>Could not read table: {html.escape(str(path))}</p>"

    return df.to_html(
        index=False,
        border=0,
        classes="data-table"
    )


def settings_table_to_html(path):
    """
    Read semicolon-separated initial parameter files.

    Handles:
    - Trailing semicolons.
    - Empty fields.
    - Rows with more columns than the header.
    - Missing files.
    """

    if not path.is_file():
        print(f"[WARNING] Initial parameter file does not exist: {path}")
        return f"<p>File not found: {html.escape(str(path))}</p>"

    with path.open("r", encoding="utf-8-sig", newline="") as f:
        rows = list(csv.reader(f, delimiter=";"))

    # Remove completely empty rows.
    rows = [row for row in rows if any(value.strip() for value in row)]

    if not rows:
        return "<p>Initial parameter file is empty.</p>"

    # Remove trailing empty fields caused by final semicolons.
    rows = [
        row[:-1] if row and row[-1].strip() == "" else row
        for row in rows
    ]

    header = [value.strip() for value in rows[0]]
    data = rows[1:]

    # Handle rows containing more fields than the header.
    max_columns = max([len(header)] + [len(row) for row in data])

    if len(header) < max_columns:
        original_header_length = len(header)

        for i in range(original_header_length, max_columns):
            header.append(
                f"Additional parameter {i - original_header_length + 1}"
            )

    # Pad shorter rows.
    data = [
        row + [""] * (max_columns - len(row))
        for row in data
    ]

    df = pd.DataFrame(data, columns=header)

    return df.to_html(
        index=False,
        border=0,
        classes="data-table settings-table",
        na_rep=""
    )


def summary_plots_to_html(directory, prefix):
    if not directory.is_dir():
        return "<p>Summary plot directory not found.</p>"

    plots = sorted(
        p for p in directory.rglob("*")
        if p.is_file()
        and p.suffix.lower() == ".pdf"
        and p.stem.startswith(prefix + "_")
        and "0_200" not in p.name
    )

    if not plots:
        return "<p>No summary plots found.</p>"

    return "\n".join(image_to_html(p) for p in plots)


def matching_pt_bin_key(path):
    """
    Extract numerical pT-bin boundaries from filenames such as:
        mass_matching_pO_pt_0_1.pdf
        tauz_vertexAssoc_pO_pt_6_12.pdf

    Returns a numerical sorting key.
    """

    match = re.search(
        r"_pt_(-?\d+(?:_\d+)?)_(-?\d+(?:_\d+)?)$",
        path.stem
    )

    if not match:
        return (float("inf"), float("inf"), path.name)

    pt_min = float(match.group(1).replace("_", "."))
    pt_max = float(match.group(2).replace("_", "."))

    return (pt_min, pt_max, path.name)


def matching_qa_to_html(directory, system):
    """
    Load matching, vertex-association, and joint true-matching/
    true-association QA plots.

    For each pT bin, display:
        1. Mass matching
        2. Tauz matching
        3. Mass vertex association
        4. Tauz vertex association
        5. Mass: true matching AND true association
        6. Tauz: true matching AND true association

    The pT bins are sorted numerically.
    """

    if not directory.is_dir():
        print(f"[WARNING] MC matching directory does not exist: {directory}")
        return "<p>MC matching and vertex-association directory not found.</p>", 0

    prefixes = (
        f"mass_matching_{system}_",
        f"tauz_matching_{system}_",
        f"mass_vertexAssoc_{system}_",
        f"tauz_vertexAssoc_{system}_",
        f"mass_trueMatching_trueAssociation_{system}_",
        f"tauz_trueMatching_trueAssociation_{system}_"
    )

    plots = [
        p for p in directory.glob("*.pdf")
        if p.is_file()
        and p.stem.startswith(prefixes)
    ]

    print("\n[DEBUG] Total selected plots:", len(plots))
    print("[DEBUG] Selected true-matching plots:")

    for p in plots:
        if "trueMatching" in p.name:
            print("  ", p.name)

    if not plots:
        print(f"[WARNING] No matching QA PDFs found in {directory}")
        return "<p>No matching or vertex-association QA plots found.</p>", 0

    plots = sorted(plots, key=matching_pt_bin_key)

    # Group plots by pT bin.
    grouped = {}

    for p in plots:
        match = re.search(r"_pt_(.+)$", p.stem)

        if not match:
            continue

        pt_label = match.group(1)
        grouped.setdefault(pt_label, []).append(p)

    # Define a consistent order within each pT bin.
    plot_order = {
        "mass_matching": 0,
        "tauz_matching": 1,
        "mass_vertexAssoc": 2,
        "tauz_vertexAssoc": 3,
        "mass_trueMatching_trueAssociation": 4,
        "tauz_trueMatching_trueAssociation": 5
    }

    sections = []

    for pt_label in sorted(
        grouped.keys(),
        key=lambda label: (
            float(label.split("_")[0]),
            float(label.split("_")[-1])
        )
    ):
        bin_plots = grouped[pt_label]

        print(f"\n[DEBUG] pT bin: {pt_label}")

        for p in bin_plots:
            print("  ", p.name)

        bin_plots.sort(
            key=lambda p: next(
                (
                    order
                    for prefix, order in plot_order.items()
                    if p.stem.startswith(f"{prefix}_{system}_")
                ),
                99
            )
        )

        pt_min, pt_max = pt_label.split("_", 1)
        pt_title = f"{pt_min}–{pt_max} GeV/c"

        sections.append(f"""
        <h4>pT = {html.escape(pt_title)}</h4>
        <div class="plot-row">
            {"".join(image_to_html(p) for p in bin_plots)}
        </div>
        """)

    return "\n".join(sections), len(plots)


def acc_eff_to_html(directory, system):
    """
    Acceptance x efficiency plots for one collision system, in this order:
        1. (A x eff)_np / (A x eff)_p   vs pT, y
        2. A x eff prompt + non-prompt overlaid (rec/gen)   vs pT, y
        3. Normalised generated and reconstructed distributions,
           prompt and non-prompt overlaid   (pT, then y)
    Missing plots (e.g. a skipped sample) are left out.
    """

    if not directory.is_dir():
        print(f"[WARNING] AccEff directory does not exist: {directory}")
        return "<p>AccEff directory not found.</p>", 0

    names = [
        f"AccEffRatio_pT_{system}",
        f"AccEffRatio_y_{system}",
        f"AccEff_pT_{system}",
        f"AccEff_y_{system}",
        f"DistGen_pT_{system}",
        f"DistRec_pT_{system}",
        f"DistGen_y_{system}",
        f"DistRec_y_{system}",
    ]

    plots = [directory / f"{name}.pdf" for name in names]
    plots = [p for p in plots if p.is_file()]

    if not plots:
        return "<p>No acceptance x efficiency plots found.</p>", 0

    return "\n".join(image_to_html(p) for p in plots), len(plots)


# ============================================================
# BUILD REPORT
# ============================================================

# Normal fit plots
po_plots_html = plots_to_html(PO_PLOTS, diagnostics=False)
oo_plots_html = plots_to_html(OO_PLOTS, diagnostics=False)

# NLL and sWeight plots
if DRAW_DIAGNOSTICS:
    po_diagnostics_html = plots_to_html(PO_PLOTS, diagnostics=True)
    oo_diagnostics_html = plots_to_html(OO_PLOTS, diagnostics=True)

# Summary plots
po_summary_html = summary_plots_to_html(SUMMARY_PLOTS, "pO")


# ============================================================
# FINAL fb AND SYSTEMATICS
# ============================================================

def final_fb_to_html():
    plots = [d / f"finalFb_{sysname}.pdf" for d, sysname in ((PO_SYST_DIR, "pO"), (OO_SYST_DIR, "OO"))]
    plots = [p for p in plots if p.is_file()]
    if not plots:
        return "<p>No final fb plots found (run systematics.C).</p>"
    return "\n".join(image_to_html(p) for p in plots)


def systematics_section_html():
    if not DO_SYSTEMATICS:
        return ""
    parts = ["<h2>Systematic uncertainties on fb</h2>",
             "<p>Every case is a full rerun with one variation. Per pT bin: deviation = "
             "(fb<sub>case</sub> &minus; fb<sub>nominal</sub>) / fb<sub>nominal</sub>. "
             "Per source: the largest |deviation| of its cases. Total: sources in quadrature.</p>"]
    for sysname, syst_dir, cases in (("pO", PO_SYST_DIR, PO_SYST_CASES), ("OO", OO_SYST_DIR, OO_SYST_CASES)):
        if not cases:
            continue
        case_list = ", ".join(f"{html.escape(src)}: {html.escape(c)}" for src, c in cases)
        plots = sorted(syst_dir.glob(f"fbVsCase_{sysname}_pt_*.pdf"),
                       key=lambda p: [float(x) for x in re.findall(r"pt_([\d.]+)_([\d.]+)", p.name)[0]])
        plots_html = "\n".join(image_to_html(p) for p in plots) or "<p>No fb-vs-case plots found.</p>"
        parts.append(f"""
<h3>{sysname} &mdash; fb per case</h3>
<p>Cases: {case_list}</p>
<div class="plot-row">
    {plots_html}
</div>
<h3>{sysname} &mdash; systematics table</h3>
<div class="table-container">
    {table_to_html(syst_dir / f"systematics_{sysname}.tsv")}
</div>""")
    return "\n".join(parts)


def all_cases_html(kind):
    """Fit plots (kind='fits') or summary plots (kind='summary') of every systematic case."""
    if not (DO_SYSTEMATICS and PLOT_ALL_CASES):
        return ""
    parts = []
    for sysname, cases in (("pO", PO_SYST_CASES), ("OO", OO_SYST_CASES)):
        for source, case in cases:
            if kind == "fits":
                body = plots_to_html(Path(f"output/outputFits_{sysname}_{case}"), diagnostics=False)
            else:
                body = summary_plots_to_html(Path(f"output/summaryPlots_{sysname}_{case}"), sysname)
            parts.append(f"""
<h3>{sysname} &mdash; {html.escape(case)} <span style="font-weight:normal">({html.escape(source)})</span></h3>
<div class="plot-row">
    {body}
</div>""")
    return "\n".join(parts)


final_fb_html = final_fb_to_html()
systematics_html = systematics_section_html()
all_cases_fits_html = all_cases_html("fits")
all_cases_summary_html = all_cases_html("summary")
oo_summary_html = summary_plots_to_html(SUMMARY_PLOTS, "OO")

# Nominal numerical tables
po_table_html = table_to_html(PO_TABLE)
oo_table_html = table_to_html(OO_TABLE)

# Initial parameter tables
po_mass_pars_html = settings_table_to_html(PO_MASS_PARS)
po_tauz_pars_html = settings_table_to_html(PO_TAUZ_PARS)

oo_mass_pars_html = settings_table_to_html(OO_MASS_PARS)
oo_tauz_pars_html = settings_table_to_html(OO_TAUZ_PARS)


# ============================================================
# OPTIONAL DIAGNOSTICS SECTION
# ============================================================

diagnostics_section = ""

if DRAW_DIAGNOSTICS:
    diagnostics_section = f"""
    <h2>NLL and sWeight plots</h2>

    <h3>pO NLL and sWeights — {html.escape(PO_CASE_NAME)}</h3>
    <div class="plot-row">
        {po_diagnostics_html}
    </div>

    <h3>OO NLL and sWeights — {html.escape(OO_CASE_NAME)}</h3>
    <div class="plot-row">
        {oo_diagnostics_html}
    </div>
    """


# ============================================================
# OPTIONAL ACCEPTANCE x EFFICIENCY SECTION
# ============================================================

acc_eff_section = ""

if DRAW_ACC_EFF:
    po_acc_eff_html, n_po_acc_eff = acc_eff_to_html(ACC_EFF_PLOTS, "pO")
    oo_acc_eff_html, n_oo_acc_eff = acc_eff_to_html(ACC_EFF_PLOTS, "OO")

    acc_eff_section = f"""
    <h2>Acceptance &times; efficiency</h2>

    <p>
        First: ratio (A&times;&epsilon;)<sub>non-prompt</sub> / (A&times;&epsilon;)<sub>prompt</sub>
        (enters the fb correction: fb<sub>corr</sub> = fb / [fb + (1 &minus; fb) r]).
        Then: A&times;&epsilon; = reconstructed / generated MC for prompt and non-prompt J/&psi;,
        followed by the generated and reconstructed p<sub>T</sub> and y distributions
        (normalised to unit area; prompt in blue, non-prompt in red).
    </p>

    <h3>pO</h3>
    <div class="plot-row">
        {po_acc_eff_html}
    </div>

    <h3>OO</h3>
    <div class="plot-row">
        {oo_acc_eff_html}
    </div>
    """


# ============================================================
# INITIAL PARAMETER SECTION
# ============================================================

initial_parameters_section = f"""
<h2>Initial fit parameters</h2>

<h3>pO — {html.escape(PO_CASE_NAME)}</h3>

<div class="settings-pair">

    <div class="settings-container">
        <h4>Mass</h4>
        {po_mass_pars_html}
    </div>

    <div class="settings-container">
        <h4>Tauz</h4>
        {po_tauz_pars_html}
    </div>

</div>

<h3>OO — {html.escape(OO_CASE_NAME)}</h3>

<div class="settings-pair">

    <div class="settings-container">
        <h4>Mass</h4>
        {oo_mass_pars_html}
    </div>

    <div class="settings-container">
        <h4>Tauz</h4>
        {oo_tauz_pars_html}
    </div>

</div>
"""


# ============================================================
# OPTIONAL MC SECTION — ALWAYS AT THE BOTTOM
# ============================================================

mc_section = ""

if DRAW_MC:

    # Existing MC fit plots
    po_mc_plots_html = plots_to_html(PO_MC_PLOTS, diagnostics=False)
    oo_mc_plots_html = plots_to_html(OO_MC_PLOTS, diagnostics=False)

    # MC numerical fitSummary tables for BOTH collision systems
    po_mc_table_html = table_to_html(PO_MC_TABLE)
    oo_mc_table_html = table_to_html(OO_MC_TABLE)

    # MC matching and vertex-association QA plots
    po_matching_html, n_po_matching = matching_qa_to_html(
        PO_MATCHING_PLOTS, "pO"
    )

    oo_matching_html, n_oo_matching = matching_qa_to_html(
        OO_MATCHING_PLOTS, "OO"
    )

    mc_section = f"""
    <h2>MC studies</h2>

    <h3>MC fit plots</h3>

    <h4>pO MC fits — {html.escape(PO_CASE_NAME)}</h4>
    <div class="plot-row">
        {po_mc_plots_html}
    </div>

    <h4>OO MC fits — {html.escape(OO_CASE_NAME)}</h4>
    <div class="plot-row">
        {oo_mc_plots_html}
    </div>

    <h3>MC numerical results</h3>

    <div class="tables">

        <div class="table-container">
            <h4>pO MC fitSummary — {html.escape(PO_CASE_NAME)}</h4>
            {po_mc_table_html}
        </div>

        <div class="table-container">
            <h4>OO MC fitSummary — {html.escape(OO_CASE_NAME)}</h4>
            {oo_mc_table_html}
        </div>

    </div>

    <h3>MC matching and vertex association</h3>

    <p>
        Matching and vertex-association distributions are shown separately
        for each pT bin. Each bin contains mass and tauz distributions.
    </p>

    <h4>pO matching and vertex association</h4>
    {po_matching_html}

    <h4>OO matching and vertex association</h4>
    {oo_matching_html}
    """


# ============================================================
# HTML REPORT
# ============================================================

report = f"""
<!DOCTYPE html>
<html>
<head>
<meta charset="utf-8">
<title>pO and OO comparison</title>

<style>

body {{
    font-family: Arial, sans-serif;
    margin: 30px;
    background: #ffffff;
}}

h1 {{
    margin-bottom: 35px;
}}

h2 {{
    margin-top: 35px;
    border-bottom: 2px solid #444;
    padding-bottom: 8px;
}}

h3 {{
    margin-top: 25px;
}}

h4 {{
    margin-top: 15px;
    margin-bottom: 10px;
}}

.plot-row {{
    display: flex;
    flex-wrap: nowrap;
    gap: 15px;
    overflow-x: auto;
    padding: 15px 0;
}}

.plot {{
    flex: 0 0 {PLOT_WIDTH}px;
    text-align: center;
}}

.plot iframe {{
    border: none;
    width: 100%;
    height: 500px;
}}

.caption {{
    font-size: 12px;
    margin-top: 5px;
    color: #555;
}}

.tables {{
    display: grid;
    grid-template-columns: 1fr 1fr;
    gap: 30px;
    margin-top: 20px;
}}

.table-container {{
    overflow-x: auto;
    min-width: 0;
}}

.data-table {{
    border-collapse: collapse;
    font-size: 12px;
    white-space: nowrap;
}}

.data-table th,
.data-table td {{
    border: 1px solid #ccc;
    padding: 6px 9px;
    text-align: center;
}}

.data-table th {{
    background: #eeeeee;
}}

.settings-pair {{
    display: grid;
    grid-template-columns: 1fr 1fr;
    gap: 25px;
    margin-top: 15px;
    margin-bottom: 30px;
    align-items: start;
}}

.settings-container {{
    min-width: 0;
    overflow-x: auto;
}}

.settings-table {{
    width: 100%;
}}

.settings-table th {{
    background: #e5e5e5;
}}

.settings-table td {{
    background: #fafafa;
}}

@media print {{

    .plot-row {{
        overflow: visible;
        flex-wrap: nowrap;
    }}

    .plot {{
        flex: 0 0 23%;
    }}

    .settings-pair {{
        grid-template-columns: 1fr 1fr;
    }}

    .tables {{
        grid-template-columns: 1fr 1fr;
    }}

    .settings-container {{
        overflow: visible;
    }}

    .settings-table {{
        font-size: 9px;
    }}

}}

</style>
</head>

<body>

<h1>pO and OO comparison</h1>


<!-- ========================================================
     FINAL fb (nominal, stat. + syst. when DO_SYSTEMATICS)
     ======================================================== -->

<h2>Final fb</h2>
<div class="plot-row">
    {final_fb_html}
</div>

{systematics_html}


<!-- ========================================================
     NORMAL FIT PLOTS
     ======================================================== -->

<h2>Fit plots</h2>

<h3>pO fits — {html.escape(PO_CASE_NAME)}</h3>
<div class="plot-row">
    {po_plots_html}
</div>

<h3>OO fits — {html.escape(OO_CASE_NAME)}</h3>
<div class="plot-row">
    {oo_plots_html}
</div>

{all_cases_fits_html}


<!-- ========================================================
     DIAGNOSTICS
     ======================================================== -->

{diagnostics_section}


<!-- ========================================================
     SUMMARY PLOTS
     ======================================================== -->

<h2>Summary plots</h2>

<h3>pO summary</h3>
<div class="plot-row">
    {po_summary_html}
</div>

<h3>OO summary</h3>
<div class="plot-row">
    {oo_summary_html}
</div>

{all_cases_summary_html}


<!-- ========================================================
     NOMINAL NUMERICAL RESULTS
     ======================================================== -->

<h2>Numerical results</h2>

<div class="tables">

    <div class="table-container">
        <h3>pO table</h3>
        {po_table_html}
    </div>

    <div class="table-container">
        <h3>OO table</h3>
        {oo_table_html}
    </div>

</div>


<!-- ========================================================
     INITIAL PARAMETERS
     ======================================================== -->

{initial_parameters_section}


<!-- ========================================================
     ACCEPTANCE x EFFICIENCY
     ======================================================== -->

{acc_eff_section}


<!-- ========================================================
     MC SECTION — KEEP AT THE VERY BOTTOM
     ======================================================== -->

{mc_section}


</body>
</html>
"""


# ============================================================
# SAVE REPORT
# ============================================================

OUTPUT.parent.mkdir(parents=True, exist_ok=True)
OUTPUT.write_text(report, encoding="utf-8")

print(f"\nReport created: {OUTPUT.resolve()}")

print(f"pO normal fits: {len(load_plots(PO_PLOTS, diagnostics=False))}")
print(f"OO normal fits: {len(load_plots(OO_PLOTS, diagnostics=False))}")

if DRAW_DIAGNOSTICS:
    print(f"pO NLL and sWeights: {len(load_plots(PO_PLOTS, diagnostics=True))}")
    print(f"OO NLL and sWeights: {len(load_plots(OO_PLOTS, diagnostics=True))}")

if DRAW_MC:
    print(f"pO MC fits: {len(load_plots(PO_MC_PLOTS, diagnostics=False))}")
    print(f"OO MC fits: {len(load_plots(OO_MC_PLOTS, diagnostics=False))}")

    print(f"pO MC fitSummary exists: {PO_MC_TABLE.exists()} ({PO_MC_TABLE})")
    print(f"OO MC fitSummary exists: {OO_MC_TABLE.exists()} ({OO_MC_TABLE})")

    print(f"pO matching/vertex-association plots: {n_po_matching}")
    print(f"OO matching/vertex-association plots: {n_oo_matching}")

if DRAW_ACC_EFF:
    print(f"pO acceptance x efficiency plots: {n_po_acc_eff}")
    print(f"OO acceptance x efficiency plots: {n_oo_acc_eff}")

print(f"pO summary: {len(list(SUMMARY_PLOTS.glob('pO_*.pdf')))}")
print(f"OO summary: {len(list(SUMMARY_PLOTS.glob('OO_*.pdf')))}")

print("\nInitial parameter files:")
print("pO mass:", PO_MASS_PARS.exists(), PO_MASS_PARS)
print("pO tauz:", PO_TAUZ_PARS.exists(), PO_TAUZ_PARS)
print("OO mass:", OO_MASS_PARS.exists(), OO_MASS_PARS)
print("OO tauz:", OO_TAUZ_PARS.exists(), OO_TAUZ_PARS)
