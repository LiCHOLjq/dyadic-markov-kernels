"""Regenerate the manuscript's empirical figures from a completed checked run.

Usage: python scripts/plot.py --results ../certificate-check --output ../figures
Requires Matplotlib. No optimizer, network access, or pre-existing image is used.
The input is the output directory of reproduce.py, in check or replay mode.
All observations are retained. Sensitivity offsets separate coincident points
horizontally only; black segments are medians, not uncertainty intervals.
"""

import argparse
import csv
from fractions import Fraction
from hashlib import sha256
import json
import math
from pathlib import Path
import platform
from statistics import median

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D


SOURCES = (
    ("ca-GrQc.txt.gz", "GR-QC", "#326693", "o"),
    ("facebook_combined.txt.gz", "Facebook", "#AB5A1F", "s"),
    ("p2p-Gnutella06.txt.gz", "Gnutella06", "#00816B", "^"),
    ("wiki-Vote.txt.gz", "Wikipedia voting", "#71559B", "D"),
)
INK = "#253340"
BLUE = "#176394"
ORANGE = "#B34E19"
TEAL = "#267C70"
GRAY = "#68727C"
STYLE = {
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "mathtext.fontset": "dejavusans",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "text.color": INK,
    "axes.labelcolor": INK,
    "axes.titlecolor": INK,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "xtick.color": INK,
    "ytick.color": INK,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "savefig.facecolor": "white",
    "savefig.transparent": False,
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def indexed(records, source_key="source", patch_key="patch", extra=()):
    out = {}
    for row in records:
        key = (row[source_key], *(row[k] for k in extra), row[patch_key])
        require(key not in out, "Duplicate case index in checked records")
        out[key] = row
    return out


def load_checked(folder):
    """Bind audits to their results by hash, and join cases by explicit indices."""
    hashes = {}

    def read(name):
        raw = (folder / name).read_bytes()
        hashes[name] = sha256(raw).hexdigest()
        return json.loads(raw)

    summary = read("summary.json")
    mode = summary["mode"]
    require(mode in ("check", "replay"), "Unrecognized reproduce.py mode")
    result_name = "results.json" if mode == "check" else "replayed.json"
    primary = read("primary/results.json")
    pa = read("primary/audit.json")
    sensitivity = read("sensitivity/" + result_name)
    sa = read("sensitivity/audit.json")
    fidelity = read("fidelity/" + result_name)
    fa = read("fidelity/audit.json")
    require(pa["reference_sha256"] == hashes["primary/results.json"],
            "Primary audit does not match its result file")
    require(sa["status"] == "all_checks_passed", "Sensitivity audit did not pass")
    require(sa["results_sha256"] == hashes["sensitivity/" + result_name],
            "Sensitivity audit does not match its result file")
    require(sensitivity["primary_sha256"] == hashes["primary/results.json"],
            "Sensitivity run does not match the primary result file")
    require(fa["status"] == "passed", "Fidelity audit did not pass")
    for field, filename in (
        ("input_results_sha256", "primary/results.json"),
        ("input_audit_sha256", "primary/audit.json"),
        ("fidelity_results_sha256", "fidelity/" + result_name),
    ):
        require(fa[field] == hashes[filename], "Fidelity audit input hash differs: " + field)

    expected_sources = {source for source, *_ in SOURCES}
    require(set(primary["datasets"]) == set(pa["datasets"]) ==
            set(fidelity["datasets"]) == expected_sources, "Unexpected source collection")
    primary_index = indexed(sa["primary"])
    fidelity_index = indexed(fa["records"], "dataset", "patch_one_based")
    precision_rows, fidelity_rows = [], []
    for source, label, *_ in SOURCES:
        cases = primary["datasets"][source]["cases"]
        audits = pa["datasets"][source]
        paired = fidelity["datasets"][source]
        require(len(cases) == len(audits) == len(paired) == 16,
                "Expected 16 primary and paired cases per source")
        for i, (case, audit, pair) in enumerate(zip(cases, audits, paired), 1):
            require(case.get("patch", i) == i, "Primary case order is not one-based")
            checked = primary_index[(source, i)]
            row, bridge, feasible, reversible = [checked[k] for k in (
                "row_lower_bits", "bridge_lower_bits", "feasible_bits", "reversible_bits")]
            require(row <= bridge <= feasible <= reversible, "Inconsistent precision bounds")
            require((row, feasible, reversible) == (case["row_lower_bits"],
                    case["stationary_bits"], case["reversible_bits"]),
                    "Primary bounds disagree across checked records")
            h, d0 = Fraction(audit["holding"]), Fraction(audit["weighted_tv"])
            require((h, d0) == (Fraction(checked["holding_exact"]),
                    Fraction(checked["tv_exact"])), "Primary rational diagnostics disagree")
            precision_rows.append(dict(source=source, source_label=label, patch=i,
                reversible_bits=reversible, feasible_bits=feasible, row_lower_bits=row,
                bridge_lower_bits=bridge, saved_bits=reversible - feasible,
                holding_exact=str(h), tv_exact=str(d0)))
            f = fidelity_index[(source, i)]
            d1 = Fraction(f["attained_D"])
            require((Fraction(f["holding"]), Fraction(f["original_D"]), f["width"]) ==
                    (h, d0, feasible), "Fidelity pairing differs from primary case")
            require((Fraction(pair["holding"]), Fraction(pair["original_D"]),
                     Fraction(pair["attained_D"]), pair["width"], pair["solver_status"]) ==
                    (h, d0, d1, feasible, f["solver_status"]),
                    "Fidelity result differs from checked record")
            require(0 <= h <= d1 <= d0 <= 1, "Invalid one-step diagnostic ordering")
            fidelity_rows.append(dict(source=source, source_label=label, patch=i,
                width=feasible, holding=str(h), original_D=str(d0), attained_D=str(d1),
                solver_status=f["solver_status"]))
    require(len(primary_index) == len(fidelity_index) == 64, "Unexpected primary case count")

    si = indexed(sa["cases"], extra=("size", "salt"))
    raw_si = indexed(sensitivity["cases"], extra=("size", "salt"))
    expected_keys = {(source, size, order, patch) for source in expected_sources
                     for size in (10, 18) for order in ("A", "B") for patch in range(1, 5)}
    require(set(si) == set(raw_si) == expected_keys, "Sensitivity case indices differ")
    sensitivity_rows = []
    for source, label, *_ in SOURCES:
        for size in (10, 18):
            for order in ("A", "B"):
                for patch in range(1, 5):
                    key = (source, size, order, patch)
                    c, raw = si[key], raw_si[key]
                    for field in ("reversible_bits", "feasible_bits", "row_lower_bits",
                                  "bridge_lower_bits", "saved_bits"):
                        require(c[field] == raw[field], "Sensitivity result/audit disagreement")
                    require(c["row_lower_bits"] <= c["bridge_lower_bits"] <=
                            c["feasible_bits"] <= c["reversible_bits"],
                            "Inconsistent sensitivity bounds")
                    sensitivity_rows.append(dict(source=source, source_label=label, size=size,
                        order=order, patch=patch, reversible_bits=c["reversible_bits"],
                        feasible_bits=c["feasible_bits"], saved_bits=c["saved_bits"]))

    counts = {
        "primary_cases": len(precision_rows),
        "primary_strict_savings": sum(c["saved_bits"] > 0 for c in precision_rows),
        "primary_row_optima": sum(c["feasible_bits"] == c["row_lower_bits"] for c in precision_rows),
        "primary_bridge_optima": sum(c["feasible_bits"] == c["bridge_lower_bits"] for c in precision_rows),
        "sensitivity_cases": len(sensitivity_rows),
        "sensitivity_strict_savings": sum(c["saved_bits"] > 0 for c in sensitivity_rows),
        "fidelity_cases": len(fidelity_rows),
        "fidelity_strict_improvements": sum(Fraction(c["attained_D"]) < Fraction(c["original_D"])
                                            for c in fidelity_rows),
    }
    for section, field, computed in (
        ("primary", "cases", "primary_cases"),
        ("primary", "strict_savings", "primary_strict_savings"),
        ("primary", "row_optima", "primary_row_optima"),
        ("primary", "bridge_optima", "primary_bridge_optima"),
        ("sensitivity", "cases", "sensitivity_cases"),
        ("sensitivity", "strict_savings", "sensitivity_strict_savings"),
        ("fidelity", "cases", "fidelity_cases"),
        ("fidelity", "strict_improvements", "fidelity_strict_improvements"),
    ):
        require(summary[section][field] == counts[computed], "Run summary differs from plotted records")
    return precision_rows, sensitivity_rows, fidelity_rows, counts, hashes, mode


def clean(ax):
    ax.spines[["left", "bottom"]].set_color("#A3ABB2")
    ax.tick_params(length=3, color="#A3ABB2")
    ax.set_axisbelow(True)


def precision_figure(records):
    fig, axes = plt.subplots(2, 2, figsize=(6.6, 4.4), sharex=True, sharey=True)
    fig.subplots_adjust(left=.095, right=.985, top=.80, bottom=.12, hspace=.42, wspace=.16)
    lo = min(c["row_lower_bits"] for c in records)
    hi = max(c["reversible_bits"] for c in records)
    for ax, (source, label, *_), letter in zip(axes.flat, SOURCES, "abcd"):
        rows = [c for c in records if c["source"] == source]
        x = [c["patch"] for c in rows]
        ax.vlines(x, [c["feasible_bits"] for c in rows], [c["reversible_bits"] for c in rows],
                  color="#ADB5BD", lw=1.25, zorder=2)
        ax.scatter(x, [c["reversible_bits"] for c in rows], marker="s", s=32,
                   facecolor="white", edgecolor=ORANGE, lw=1.2, zorder=4)
        ax.scatter(x, [c["feasible_bits"] for c in rows], marker="o", s=16,
                   color=BLUE, zorder=5)
        ax.scatter(x, [c["row_lower_bits"] for c in rows], marker="_", s=64,
                   color=GRAY, lw=1.3, zorder=3)
        stronger = [c for c in rows if c["bridge_lower_bits"] > c["row_lower_bits"]]
        ax.scatter([c["patch"] for c in stronger], [c["bridge_lower_bits"] for c in stronger],
                   marker="D", s=83, facecolors="none", edgecolors=TEAL, lw=1.3, zorder=6)
        ax.set_title(f"({letter}) {label}", loc="left", pad=7)
        ax.set(xlim=(.4, 16.6), ylim=(lo - .4, hi + .5),
               xticks=[1, 4, 8, 12, 16], yticks=range(lo, hi + 1))
        ax.grid(axis="y", color="#DCE1E5", lw=.6)
        clean(ax)
    for ax in axes[-1]:
        ax.set_xlabel("Patch index")
    for ax in axes[:, 0]:
        ax.set_ylabel("Fractional bits")
    handles = [
        Line2D([], [], color=ORANGE, marker="s", mfc="white", ls="none", label="Reversible minimum"),
        Line2D([], [], color=BLUE, marker="o", ms=4, ls="none", label="Feasible stationary width"),
        Line2D([], [], color=GRAY, marker="_", ms=10, ls="none", label="Row lower bound"),
        Line2D([], [], color=TEAL, marker="D", mfc="none", ms=7, ls="none",
               label="Stronger bridge lower bound"),
    ]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(.51, .985),
               ncol=2, frameon=False, fontsize=9, columnspacing=1.3, handletextpad=.4)
    return fig


def fidelity_figure(records):
    fig, (left, right) = plt.subplots(1, 2, figsize=(6.6, 3.55))
    fig.subplots_adjust(wspace=.40, left=.095, right=.98, bottom=.18, top=.78)
    max_d = max(float(Fraction(c[k])) for c in records for k in ("original_D", "attained_D"))
    dtop = max(.72, math.ceil(max_d * 10) / 10 + .02)
    htop = max(.31, math.ceil(max(float(Fraction(c["holding"])) for c in records) * 10) / 10 + .01)
    dticks = [round(.2 * i, 1) for i in range(math.floor(dtop / .2) + 1)]
    hticks = [round(.1 * i, 1) for i in range(math.floor(htop / .1) + 1)]
    for ax in (left, right):
        ax.set_ylim(-.02, dtop)
        ax.set_yticks(dticks)
        ax.grid(color="#DCE1E5", lw=.65)
        clean(ax)
    left.set(xlim=(-.012, htop), xticks=hticks,
             xlabel="Holding probability $H$", ylabel="Original distortion $D_0$")
    right.set(xlim=(-.02, dtop), xticks=dticks,
              xlabel="Original distortion $D_0$", ylabel="Attained distortion $D_1$")
    left.plot([0, htop], [0, htop], color="#52606D", ls="--", lw=.85)
    right.plot([0, dtop], [0, dtop], color="#52606D", ls="--", lw=.85)
    left.set_title("(a) Primary kernels", loc="left", fontsize=10)
    right.set_title("(b) Fixed width and holding", loc="left", fontsize=10)
    handles = []
    for source, label, color, marker in SOURCES:
        rows = [c for c in records if c["source"] == source]
        h, d0, d1 = [[float(Fraction(c[k])) for c in rows]
                     for k in ("holding", "original_D", "attained_D")]
        for ax, x, y in ((left, h, d0), (right, d0, d1)):
            ax.scatter(x, y, s=20, marker=marker, facecolor="white", edgecolor=color, lw=.95)
        handles.append(Line2D([], [], marker=marker, ms=5, color=color,
                              mfc="white", ls="none", label=label))
    fig.legend(handles=handles, loc="upper center", ncol=4, fontsize=8.8,
               frameon=False, handletextpad=.3, columnspacing=1.0)
    return fig


def sensitivity_figure(primary, sensitivity):
    fig, axes = plt.subplots(2, 2, figsize=(6.6, 5.2), sharey=True)
    fig.subplots_adjust(left=.09, right=.98, top=.82, bottom=.15, hspace=.65, wspace=.16)
    ymax = max(c["saved_bits"] for c in primary + sensitivity)
    for ax, (source, label, *_), letter in zip(axes.flat, SOURCES, "abcd"):
        groups = [[c["saved_bits"] for c in primary if c["source"] == source]]
        for size, order in ((10, "A"), (10, "B"), (18, "A"), (18, "B")):
            groups.append([c["saved_bits"] for c in sensitivity
                           if (c["source"], c["size"], c["order"]) == (source, size, order)])
        for x, values in enumerate(groups):
            color, marker = (GRAY, "o") if x == 0 else ((BLUE, "o") if x < 3 else (TEAL, "s"))
            for y in sorted(set(values)):
                count = values.count(y)
                offsets = [(-.23 + .46 * i / (count - 1)) if count > 1 else 0 for i in range(count)]
                ax.scatter([x + offset for offset in offsets], [y] * count,
                           s=11 if x == 0 else 24, marker=marker, facecolor="white",
                           edgecolor=color, lw=.9, zorder=3)
            med = median(values)
            ax.plot([x - .29, x + .29], [med, med], color="#202B34", lw=1.4, zorder=4)
        ax.axvline(.5, color="#C7CED4", ls=":", lw=.9)
        ax.set(xlim=(-.48, 4.48), ylim=(-.28, ymax + .4), xticks=range(5),
               xticklabels=["14\nOriginal", "10\nA", "10\nB", "18\nA", "18\nB"],
               yticks=range(ymax + 1))
        ax.set_title(f"({letter}) {label}", loc="left", pad=8)
        ax.grid(axis="y", color="#DFE4E8", lw=.6)
        clean(ax)
    for ax in axes[:, 0]:
        ax.set_ylabel(r"Certified saving $\Delta b$ (bits)")
    handles = [
        Line2D([], [], marker="o", mfc="white", color=GRAY, ls="none", ms=4,
               label="Original: 16 patches/source"),
        Line2D([], [], marker="o", mfc="white", color=BLUE, ls="none", ms=4,
               label="Size 10: 4 patches/cell"),
        Line2D([], [], marker="s", mfc="white", color=TEAL, ls="none", ms=4,
               label="Size 18: 4 patches/cell"),
        Line2D([], [], color="#202B34", lw=1.4, label="Median"),
    ]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(.5, .985),
               ncol=2, frameon=False, fontsize=9, columnspacing=1.5)
    fig.text(.53, .025, "Patch size (vertices) and deterministic order", ha="center", fontsize=9.5)
    return fig


def export_figure(fig, output, name, description):
    fig.savefig(output / (name + ".pdf"), metadata={"Title": description,
                "Creator": "Matplotlib", "CreationDate": None, "ModDate": None})
    fig.savefig(output / (name + ".png"), dpi=300)
    size = [float(x) for x in fig.get_size_inches()]
    plt.close(fig)
    return {"filename": name + ".pdf", "size_inches": size, "description": description,
            "pdf_sha256": sha256((output / (name + ".pdf")).read_bytes()).hexdigest()}


def write_csv(path, records):
    with path.open("w", encoding="utf-8", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=list(records[0]))
        writer.writeheader()
        writer.writerows(records)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", required=True, type=Path,
                        help="Completed reproduce.py output directory (with audits and summary.json)")
    parser.add_argument("--output", required=True, type=Path, help="Directory for derived figures and provenance")
    args = parser.parse_args()
    p, s, f, counts, hashes, mode = load_checked(args.results)
    args.output.mkdir(parents=True, exist_ok=True)
    with plt.rc_context(STYLE):
        figures = [
            export_figure(precision_figure(p), args.output, "precision_all_patches",
                          "Primary precision, including stronger bridge lower bounds"),
            export_figure(fidelity_figure(f), args.output, "paired_fidelity",
                          "Matched-width and matched-holding one-step fidelity"),
            export_figure(sensitivity_figure(p, s), args.output, "sensitivity",
                          "Bit savings across patch size and deterministic order"),
        ]
    for name, rows in (("precision_data", p), ("fidelity_data", f), ("sensitivity_data", s)):
        write_csv(args.output / (name + ".csv"), rows)
    stronger = [dict(source=c["source_label"], patch=c["patch"],
                    row_lower_bits=c["row_lower_bits"], bridge_lower_bits=c["bridge_lower_bits"],
                    feasible_bits=c["feasible_bits"])
                for c in p if c["bridge_lower_bits"] > c["row_lower_bits"]]
    manifest = {"mode": mode, "source_sha256": hashes,
                "software": {"python": platform.python_version(), "matplotlib": matplotlib.__version__},
                "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
                "counts": counts, "stronger_bridge_markers": stronger, "figures": figures,
                "transformations": ["Every checked case is plotted; patch indices are one-based.",
                    "Exact fractions are converted to floats only for plotting.",
                    "Sensitivity duplicate values receive deterministic horizontal offsets only.",
                    "Sensitivity black segments are sample medians, not confidence intervals.",
                    "Fidelity diagonals indicate equality; coincident observations are not jittered."],
                "privacy": "Provenance paths are relative and exported tables contain no source vertex IDs."}
    (args.output / "figure_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"mode": mode, "counts": counts, "stronger_bridge_markers": stronger,
                      "figures": [c["filename"] for c in figures]}, indent=2))


if __name__ == "__main__":
    main()
