"""Find where each trigger reaches its efficiency plateau (no eyeballing).

Three estimators are reported for every (variable, group, trigger):

  1. FIT      erf turn-on  eff(x) = p * 0.5 * (1 + erf((x - x0) / (sqrt(2) * s)))
              -> plateau p, 50% point x0, width s, and the point where the
                 curve reaches PLATEAU_FRAC * p (with a toy-based uncertainty).
  2. TAIL     model-independent. Starting from the highest-x bin, keep adding
              lower bins while they stay statistically compatible with the
              error-weighted mean of the bins already included.
              -> plateau value and the lower edge where the plateau starts.
  3. THRESH   first x from which the efficiency stays >= an absolute
              threshold (ABS_THRESHOLDS) in every higher bin, interpolated.

Only meaningful for variables with a turn-on shape (pT, MET, HT, MHT).
"""
import csv
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
from scipy.special import erf, erfinv

import trigger_regions_plot_turnon as pt

# ------------------------------- configuration ------------------------------
# VARS = ["min_MET_MHT", "PFMET_pt", "HT_valid", "HT_miss_valid",
#         "1st_jet_pt", "2nd_jet_pt", "tau_leading_pt", "tau_subleading_pt"]
VARS = ["min_MET_MHT"]
PLATEAU_FRAC = 1.0        # "fully efficient" = this fraction of the fitted plateau
ABS_THRESHOLDS = (0.80, 0.85)
NSIG = 2.0                 # compatibility window for the TAIL method
ERR_FLOOR = 0.01           # minimum per-bin error, stops eff~1 bins dominating
N_TOYS = 500               # toys for the uncertainty on the fitted plateau point
MIN_POINTS = 4             # minimum valid bins to attempt a fit
PLOT_FITS = True
OUT = pt.OUTDIR / "plateau"
# ----------------------------------------------------------------------------


def erf_turnon(x, p, x0, s):
    return p * 0.5 * (1.0 + erf((x - x0) / (np.sqrt(2.0) * s)))


def frac_point(p, x0, s, frac):
    """x where eff = frac * p."""
    return x0 + np.sqrt(2.0) * s * erfinv(2.0 * frac - 1.0)


def bin_errors(r):
    return np.maximum(0.5 * (r["hi"] - r["lo"]), ERR_FLOOR)


def fit_turnon(r):
    v = r["valid"]
    if v.sum() < MIN_POINTS:
        return None
    x, y, err = r["x"][v], r["eff"][v], bin_errors(r)[v]
    span = x.max() - x.min()
    p0 = [max(y.max(), 0.05),
          x[np.argmin(np.abs(y - y.max() / 2))],
          max(span / 10, 1e-6)]
    bounds = ([0.0, x.min() - span, 1e-6], [1.0, x.max(), 2 * x.max()])
    try:
        popt, pcov = curve_fit(erf_turnon, x, y, p0=p0, sigma=err,
                               absolute_sigma=True, bounds=bounds, maxfev=20000)
    except (RuntimeError, ValueError):
        return None
    p, x0, s = popt
    xf = frac_point(p, x0, s, PLATEAU_FRAC)
    xf_err = np.nan
    if np.all(np.isfinite(pcov)):
        toys = np.random.default_rng(1).multivariate_normal(popt, pcov, N_TOYS)
        toys = toys[(toys[:, 2] > 0) & (toys[:, 0] > 0)]
        if len(toys) > 10:
            xf_err = np.std(frac_point(toys[:, 0], toys[:, 1], toys[:, 2], PLATEAU_FRAC))
    chi2 = np.sum(((y - erf_turnon(x, *popt)) / err) ** 2)
    ndf = len(x) - 3
    return dict(p=p, x0=x0, s=s, xf=xf, xf_err=xf_err, chi2ndf=chi2 / ndf if ndf > 0 else np.nan)


def tail_plateau(r):
    """Walk down from the highest-x bin while bins agree with the running mean."""
    idx = np.where(r["valid"])[0]
    if len(idx) < 2:
        return None
    eff, err = r["eff"], bin_errors(r)
    incl = [idx[-1]]
    for i in idx[-2::-1]:
        w = 1.0 / err[incl] ** 2
        mean = np.sum(w * eff[incl]) / np.sum(w)
        mean_err = 1.0 / np.sqrt(np.sum(w))
        if abs(eff[i] - mean) <= NSIG * np.hypot(err[i], mean_err):
            incl.append(i)
        else:
            break
    w = 1.0 / err[incl] ** 2
    return dict(value=np.sum(w * eff[incl]) / np.sum(w),
                err=1.0 / np.sqrt(np.sum(w)),
                start=r["x"][incl[-1]] - r["xerr"][incl[-1]],
                nbins=len(incl))


def threshold_crossing(r, thr):
    """First x from which eff >= thr in this and all higher valid bins."""
    idx = np.where(r["valid"])[0]
    if len(idx) == 0:
        return np.nan
    x, eff = r["x"], r["eff"]
    ok = eff[idx] >= thr
    if not ok[-1]:
        return np.nan
    bad = np.where(~ok)[0]
    j = 0 if bad.size == 0 else bad[-1] + 1
    if j == 0:
        return x[idx[0]]
    i0, i1 = idx[j - 1], idx[j]
    return x[i0] + (thr - eff[i0]) * (x[i1] - x[i0]) / (eff[i1] - eff[i0])


def plot_fit(r, fit, tail, xmax, xlabel, trig, group, outname):
    fig, ax = plt.subplots(figsize=(8, 6))
    v = r["valid"]
    ax.errorbar(r["x"][v], r["eff"][v], xerr=r["xerr"][v],
                yerr=[np.clip(r["eff"][v] - r["lo"][v], 0, None),
                      np.clip(r["hi"][v] - r["eff"][v], 0, None)],
                fmt="o", color="C0", capsize=3, label=group)
    if fit:
        xs = np.linspace(0, xmax, 500)
        ax.plot(xs, erf_turnon(xs, fit["p"], fit["x0"], fit["s"]), color="C3",
                label=f"erf fit (plateau {fit['p']:.3f})")
        ax.axvline(fit["xf"], color="C3", ls=":",
                   label=f"{PLATEAU_FRAC:.0%} of plateau: {fit['xf']:.0f}")
    if tail:
        ax.axvline(tail["start"], color="C2", ls="--",
                   label=f"tail plateau starts: {tail['start']:.0f}")
        ax.axhline(tail["value"], color="C2", ls="--", lw=0.8)
    ax.set_xlabel(xlabel)
    ax.set_ylabel("Trigger efficiency")
    ax.set_title(f"Plateau: {trig}", loc="left")
    ax.set_xlim(0, xmax)
    ax.set_ylim(0, 1.1)
    ax.grid(alpha=0.3)
    ax.legend(loc="lower right", fontsize=9)
    fig.tight_layout()
    d = OUT / "fits" / trig
    d.mkdir(parents=True, exist_ok=True)
    fig.savefig(d / f"{outname}__{pt.slug(group)}.png", dpi=200)
    plt.close(fig)


def fmt(x, nd=1):
    return "   -  " if x is None or not np.isfinite(x) else f"{x:.{nd}f}"


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    for xmax, var, xlabel, outname in pt.PLOTS:
        if var not in VARS:
            continue
        for trig, _ in pt.TRIG_ORDER:
            for group, r in pt.compute(var, trig).items():
                fit, tail = fit_turnon(r), tail_plateau(r)
                row = dict(variable=var, trigger=trig, group=group,
                           den=pt.DENOMINATOR[trig],
                           fit_plateau=fit["p"] if fit else np.nan,
                           fit_x50=fit["x0"] if fit else np.nan,
                           fit_width=fit["s"] if fit else np.nan,
                           fit_x_frac=fit["xf"] if fit else np.nan,
                           fit_x_frac_err=fit["xf_err"] if fit else np.nan,
                           fit_chi2ndf=fit["chi2ndf"] if fit else np.nan,
                           tail_plateau=tail["value"] if tail else np.nan,
                           tail_plateau_err=tail["err"] if tail else np.nan,
                           tail_start=tail["start"] if tail else np.nan)
                for thr in ABS_THRESHOLDS:
                    row[f"x_eff_ge_{thr:.2f}"] = threshold_crossing(r, thr)
                rows.append(row)
                if PLOT_FITS:
                    plot_fit(r, fit, tail, xmax, xlabel, trig, group, outname)

    if not rows:
        print("Nothing to do: check VARS against PLOTS.")
        return

    with open(OUT / "plateau_summary.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    thr_cols = [f"x_eff_ge_{t:.2f}" for t in ABS_THRESHOLDS]
    head = (f"{'variable':<18}{'trigger':<16}{'group':<12}{'plateau':>8}"
            f"{'x50':>8}{'x@' + format(PLATEAU_FRAC, '.0%'):>9}{'+-':>7}"
            f"{'chi2/ndf':>9}{'tail_p':>8}{'tail_x':>8}"
            + "".join(f"{'x>=' + c[-4:]:>9}" for c in thr_cols))
    print(head)
    print("-" * len(head))
    for r in rows:
        print(f"{r['variable']:<18}{r['trigger']:<16}{r['group'][:11]:<12}"
              f"{fmt(r['fit_plateau'], 3):>8}{fmt(r['fit_x50']):>8}"
              f"{fmt(r['fit_x_frac']):>9}{fmt(r['fit_x_frac_err']):>7}"
              f"{fmt(r['fit_chi2ndf'], 2):>9}{fmt(r['tail_plateau'], 3):>8}"
              f"{fmt(r['tail_start']):>8}"
              + "".join(f"{fmt(r[c]):>9}" for c in thr_cols))
    print(f"\nSaved {OUT / 'plateau_summary.csv'}")


if __name__ == "__main__":
    main()