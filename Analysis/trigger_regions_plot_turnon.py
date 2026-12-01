import re
import numpy as np
import uproot
import matplotlib.pyplot as plt
from scipy.stats import beta
from pathlib import Path

INDIR = Path("trigger_signal_study_stat/hists")
OUTDIR = Path("trigger_signal_study_stat/after_trigger")
OUTDIR.mkdir(parents=True, exist_ok=True)

# AUX_TRIGGER = "HLT_IsoMu24"
AUX_TRIGGER = "None"
# Histograms with the "trigger" axis are written at the cuts after the categories exist
DEN_CUT = "atleast_two_loose_jets_after_trigger"
# DEN_CUT = "two_tight_jets"
DEBUG = False

MAKE_SINGLE = False    # one plot per (trigger, variable), in OUTDIR/<trigger>/
MAKE_OVERLAY = True   # all triggers on one plot per variable, in OUTDIR/overlay/

# Overlay options
OVERLAY_VARS = ["min_MET_MHT"]        # None = every entry of PLOTS, or a list of histogram
                           # variable names, e.g. ["min_MET_MHT", "PFMET_pt"]
OVERLAY_TRIGGERS =  [ "PFMETnoMu", "PFMET"]    # None = all of TRIG_ORDER, or a list of short names,
                           # e.g. ["PFMET", "PFMETnoMu"]
OVERLAY_COMBINE_GROUPS = False  # False: one overlay file per group (colour = trigger)
                                # True : one file with all groups (colour = trigger,
                                #        marker shape = group)
DODGE = 0.12               # shift each trigger sideways by this fraction of a bin
                           # width so overlapping points stay readable (0 = off)

# must match the processor
TRIG_ORDER = [
    ("PFMET",          "HLT_PFMET120_PFMHT120_IDTight"),
    ("PFMETnoMu",      "HLT_PFMETNoMu120_PFMHTNoMu120_IDTight"),
    ("PromptDiTau",    "HLT_DoublePNetTauhPFJet30_Medium_L2NN_eta2p3"),
    ("DisplacedDiTau", "HLT_DoubleMediumChargedIsoDisplacedPFTauHPS32_Trk1_eta2p1"),
]

# Denominator slice of the "trigger" axis for each trigger.
# The numerator is always the slice with the trigger's own name.
# NOTE: trg_PFMET in the processor is (fired & has_pf), so it is a subset of
# INC_PFjet. trg_PFMETnoMu is NOT ANDed with has_pf, so it is only a subset
# of INC. If you want INC_PFjet for PFMETnoMu too, also AND it with has_pf in
# Trigger_categories, otherwise the efficiency can exceed 1.
DENOMINATOR = {
    "PFMET":          "INC_PFjet",
    "PFMETnoMu":      "INC_PFjet",
    "PromptDiTau":    "INC",
    "DisplacedDiTau": "INC",
}

groups = {
    # "Signal (stau 500, 10mm)": ["SMS-TStauStau_MStau-500_ctau-10mm_mLSP-1"],
    "Signal (all stau samples)": [
        f"SMS-TStauStau_MStau-{mass}_ctau-{ctau}mm_mLSP-1"
        for mass in (400,500,600)
        for ctau in (1,10,100)
    ],
    # "W+jets": ["WtoLNu-4Jets_Bin-3J", "WtoLNu-4Jets_Bin-4J"],
    # "Muon data": ["Muon"],
}

# (xmax, variable, xlabel, output name)
PLOTS = [
    (1000, "tau_leading_pt",    "Momentum of leading tau [GeV]",    "tau_leading_pt"),
    (200,  "tau_subleading_pt", "Momentum of subleading tau [GeV]", "tau_subleading_pt"),
    (50,   "tau_lead_dxy",      "dxy of leading tau [cm]",          "tau_lead_dxy"),
    (50,   "tau_sublead_dxy",   "dxy of subleading tau [cm]",       "tau_sublead_dxy"),
    (1.0,  "1st_jet_score",     "Score of leading jet",             "jet_leading_score"),
    (1.0,  "2nd_jet_score",     "Score of subleading jet",          "jet_subleading_score"),
    (200,  "1st_jet_pt",        "pt of leading jet [GeV]",          "jet_leading_pt"),
    (200,  "2nd_jet_pt",        "pt of subleading jet [GeV]",       "jet_subleading_pt"),
    (2000, "PFMET_pt",          "PF MET [GeV]",                     "PFMET_pt"),
    (2000, "HT_valid",          r"$H_T$ [GeV]",                     "HT"),
    (2000, "HT_miss_valid",     r"$H_T^{miss}$ [GeV]",              "HT_miss"),
    (2000, "min_MET_MHT",       "min(MET, MHT) [GeV]",              "min_MET_MHT"),
]

# Colour per trigger is fixed by its position in TRIG_ORDER, so a trigger keeps
# its colour even when OVERLAY_TRIGGERS selects a subset.
TRIG_COLOR = {name: f"C{i}" for i, (name, _) in enumerate(TRIG_ORDER)}
GROUP_MARKERS = ["o", "s", "^", "D", "v", "P"]


def find_file(var):
    files = sorted(INDIR.glob(f"Cut_*_{DEN_CUT}_{var}.root"))
    if len(files) != 1:
        raise FileNotFoundError(f"{DEN_CUT}/{var}: found {files}")
    return files[0]


def hist_key(ds, trigger_slice):
    # CHANGE HERE if the ROOT layout differs. Run
    #   python -c "import uproot; print(list(uproot.open('<file>').keys())[:30])"
    # to see the real key names.
    return f"{ds}/{trigger_slice}/hist"


def get(path, datasets, trigger_slice):
    """Sum histograms over datasets for one slice of the trigger axis."""
    vals = var = edges = None
    with uproot.open(path) as f:
        for ds in datasets:
            try:
                h = f[hist_key(ds, trigger_slice)]
            except KeyError:
                if DEBUG:
                    print(f"missing {hist_key(ds, trigger_slice)}; keys: {list(f.keys())[:20]}")
                continue
            v = h.values(flow=False)
            w = h.variances(flow=False)
            w = v.copy() if w is None else w
            e = h.axis().edges()
            if vals is None:
                vals, var, edges = v.copy(), w.copy(), e.copy()
            else:
                vals += v
                var += w
    if vals is None:
        raise KeyError(f"No histograms found in {path} for {datasets} / slice "
                       f"'{trigger_slice}'. Check hist_key().")
    return vals, var, edges


def efficiency(k, n, n_var):
    eff = np.divide(k, n, out=np.zeros_like(k, dtype=float), where=n > 0)
    eff = np.clip(eff, 0, 1)
    n_eff = np.divide(n**2, n_var, out=np.zeros_like(n, dtype=float), where=n_var > 0)
    k_eff = np.clip(eff * n_eff, 0, n_eff)
    lo, hi = np.zeros_like(eff), np.ones_like(eff)
    valid = n_eff >= 1
    kv, nv = k_eff[valid], n_eff[valid]
    lo[valid] = beta.ppf(0.16, kv, nv - kv + 1)
    hi[valid] = beta.ppf(0.84, kv + 1, nv - kv)
    lo[valid & (k_eff < 1e-9)] = 0
    hi[valid & (k_eff > n_eff - 1e-9)] = 1
    return eff, lo, hi, valid


def compute(var, trig):
    path = find_file(var)
    den_slice = DENOMINATOR[trig]
    num_slice = trig

    results = {}
    for label, datasets in groups.items():
        n, n_var, edges = get(path, datasets, den_slice)
        k, _, edges_k = get(path, datasets, num_slice)
        if not np.allclose(edges, edges_k):
            raise ValueError("Binning differs")
        eff, lo, hi, valid = efficiency(k, n, n_var)
        if DEBUG:
            print(f"\n=== {trig} / {den_slice} | {var} | {label} ===")
            for a, b, nn, kk in zip(edges[:-1], edges[1:], n, k):
                print(f"{a:8.2f}-{b:8.2f}  n={nn:10.3g}  k={kk:10.3g}")
        results[label] = dict(x=0.5 * (edges[1:] + edges[:-1]),
                              xerr=0.5 * np.diff(edges),
                              eff=eff, lo=lo, hi=hi, valid=valid)
    return results


def slug(text):
    return re.sub(r"[^A-Za-z0-9]+", "_", text).strip("_")


# --------------------------------------------------------------------------
# Single-trigger plot 
# --------------------------------------------------------------------------
def make_plot(xmax, results, xlabel, outname, trig_label, trig_path, trig_outdir):
    fig, ax = plt.subplots(figsize=(8, 6))
    empty_labeled = False
    for i, (label, r) in enumerate(results.items()):
        v, e = r["valid"], ~r["valid"]
        ax.errorbar(r["x"][v], r["eff"][v], xerr=r["xerr"][v],
                    yerr=[np.clip(r["eff"][v] - r["lo"][v], 0, None),
                          np.clip(r["hi"][v] - r["eff"][v], 0, None)],
                    fmt="o", color=f"C{i}", capsize=3, label=label)
        if e.any():
            ax.errorbar(r["x"][e], np.zeros(e.sum()), xerr=r["xerr"][e],
                        fmt="x", color="black", markersize=8, markeredgewidth=2,
                        linestyle="none",
                        label=None if empty_labeled else "Empty bin (no events)")
            empty_labeled = True

    ax.axhline(1, ls="--", color="gray")
    ax.axhline(0.90, ls="--", color="blue", label="90% efficiency")
    ax.axhline(0.95, ls="--", color="green", label="95% efficiency")
    # ax.axvline(127, ls= "--", color= "black", label = "plateaus")
    ax.set_xlabel(xlabel)
    ax.set_ylabel("Trigger efficiency")
    ax.set_title(f"Trigger Turn-on: {trig_label}", loc="left")
    ax.text(1.0, 1.01,
            f"Trigger: {trig_path}\nDenominator: {DENOMINATOR[trig_label]}\n"
            f"Aux. trigger: {AUX_TRIGGER}\nSelection in use: {DEN_CUT}",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=9, linespacing=1.3)
    ax.set_xlim(0, xmax)
    ax.set_ylim(0, 1.1)
    ax.grid(alpha=0.3)
    ax.legend(loc="lower right")
    fig.tight_layout()
    fig.savefig(trig_outdir / f"{outname}.png", dpi=300)
    plt.close(fig)


# --------------------------------------------------------------------------
# Overlay plot: several triggers on the same axes
# --------------------------------------------------------------------------
def draw_overlay_series(ax, r, color, marker, label, shift):
    """Draw one efficiency series. Empty bins are skipped to keep it readable."""
    v = r["valid"]
    x = r["x"][v] + shift * 2 * r["xerr"][v]
    ax.errorbar(x, r["eff"][v], xerr=r["xerr"][v],
                yerr=[np.clip(r["eff"][v] - r["lo"][v], 0, None),
                      np.clip(r["hi"][v] - r["eff"][v], 0, None)],
                fmt=marker, color=color, capsize=2, markersize=5,
                linestyle="none", label=label)


def finish_overlay_axes(ax, xmax, xlabel, title, header):
    ax.axhline(1, ls="--", color="gray")
    ax.axhline(0.90, ls="--", color="blue", lw=0.8)
    ax.axhline(0.95, ls="--", color="green", lw=0.8)
    ax.set_xlabel(xlabel)
    ax.set_ylabel("Trigger efficiency")
    ax.set_title(title, loc="left")
    ax.text(1.0, 1.01, header, transform=ax.transAxes, ha="right", va="bottom",
            fontsize=9, linespacing=1.3)
    ax.set_xlim(0, xmax)
    ax.set_ylim(0, 1.1)
    ax.grid(alpha=0.3)
    ax.legend(loc="lower right", fontsize=9)


def make_overlay_plot(xmax, per_trig, xlabel, outname, overlay_dir):
    """per_trig: {trigger short name: {group label: result dict}}"""
    trigs = [t for t, _ in TRIG_ORDER
             if OVERLAY_TRIGGERS is None or t in OVERLAY_TRIGGERS]
    if not trigs:
        raise ValueError("OVERLAY_TRIGGERS matches none of TRIG_ORDER")
    group_labels = list(groups)
    dens = {DENOMINATOR[t] for t in trigs}
    den_text = dens.pop() if len(dens) == 1 else "per trigger (see legend)"

    def trig_label(t):
        # show the denominator in the legend only if it differs between triggers
        return t if len(dens) == 0 else f"{t} (den: {DENOMINATOR[t]})"

    def header(extra):
        lines = [f"Denominator: {den_text}", f"Aux. trigger: {AUX_TRIGGER}",
                 f"Selection in use: {DEN_CUT}"]
        if extra:
            lines.insert(0, extra)
        return "\n".join(lines)

    n = len(trigs)
    offsets = (np.arange(n) - (n - 1) / 2) * DODGE  # centred dodge

    if OVERLAY_COMBINE_GROUPS:
        fig, ax = plt.subplots(figsize=(9, 6.5))
        for gi, g in enumerate(group_labels):
            marker = GROUP_MARKERS[gi % len(GROUP_MARKERS)]
            for ti, t in enumerate(trigs):
                draw_overlay_series(ax, per_trig[t][g], TRIG_COLOR[t], marker,
                                    f"{trig_label(t)} - {g}", offsets[ti])
        finish_overlay_axes(ax, xmax, xlabel, "Trigger Turn-on: overlay",
                            header(None))
        fig.tight_layout()
        fig.savefig(overlay_dir / f"{outname}__all_groups.png", dpi=300)
        plt.close(fig)
    else:
        for g in group_labels:
            fig, ax = plt.subplots(figsize=(8, 6))
            for ti, t in enumerate(trigs):
                draw_overlay_series(ax, per_trig[t][g], TRIG_COLOR[t], "o",
                                    trig_label(t), offsets[ti])
            finish_overlay_axes(ax, xmax, xlabel, f"Trigger Turn-on: {g}",
                                header(None))
            fig.tight_layout()
            fig.savefig(overlay_dir / f"{outname}__{slug(g)}.png", dpi=300)
            plt.close(fig)


# --------------------------------------------------------------------------
def main():
    overlay_dir = OUTDIR / "overlay"
    if MAKE_OVERLAY:
        overlay_dir.mkdir(parents=True, exist_ok=True)

    for xmax, var, xlabel, outname in PLOTS:
        # compute every trigger once and reuse for single + overlay plots
        per_trig = {t: compute(var, t) for t, _ in TRIG_ORDER}

        if MAKE_SINGLE:
            for trig_label, trig_path in TRIG_ORDER:
                trig_outdir = OUTDIR / trig_label  # separate folder per trigger
                trig_outdir.mkdir(parents=True, exist_ok=True)
                make_plot(xmax, per_trig[trig_label], xlabel, outname,
                          trig_label, trig_path, trig_outdir)

        if MAKE_OVERLAY and (OVERLAY_VARS is None or var in OVERLAY_VARS):
            make_overlay_plot(xmax, per_trig, xlabel, outname, overlay_dir)


if __name__ == "__main__":
    main()