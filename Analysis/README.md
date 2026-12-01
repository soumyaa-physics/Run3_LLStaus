# Analysis (STau 2018 UL setup) - Manual

## Steps for RUN-3 analysis

Using the `stau2024_signal.json` config file, run the processor `stau_processor_signal.py`:

```sh
python3 -m pepper.runproc --debug stau_processor_signal.py configs/proc_2024/stau2024_signal.json
```

This gives you cutflows and histograms.

---

## Trigger Efficiency Study

The study measures the efficiency of several triggers in one pass, with all of them stored as categories of a single `trigger_regions` axis. There is no longer a "run twice with the trigger cut commented in/out" step.

$$
\epsilon_{\mathrm{trig}} = \frac{N(\mathrm{aux} \cap \mathrm{trig})}{N(\mathrm{aux})}
$$

where `aux` is the reference (auxiliary) trigger, `IsoMu24` for the muon-tagged study, and the denominator is the `INC` category (see below).

### Triggers under study

| Short name | HLT path |
|---|---|
| `PFMET` | `HLT_PFMET120_PFMHT120_IDTight` |
| `PFMETnoMu` | `HLT_PFMETNoMu120_PFMHTNoMu120_IDTight` |
| `PromptDiTau` | `HLT_DoublePNetTauhPFJet30_Medium_L2NN_eta2p3` |
| `DisplacedDiTau` | `HLT_DoubleMediumChargedIsoDisplacedPFTauHPS32_Trk1_eta2p1` |

The list is defined by `TRIG_ORDER` in `stau_processor_trigger_common.py`. **The same list must be in the plotting script.**

### Trigger categories

`Trigger_categories` writes one boolean column per category. Histograms filled after `set_cat("trigger_regions", ...)` get a `trigger` axis with these slices:

| Category | Meaning |
|---|---|
| `trg_INC` | all events (common denominator) |
| `trg_INC_PFjet` | events with at least two selected PF jets (matches the HLT jet requirement) |
| `trg_PFMET` | `PFMET` path fired **and** has PF jets |
| `trg_PFMETnoMu` | `PFMETnoMu` path fired |
| `trg_PromptDiTau` | `PromptDiTau` path fired |
| `trg_DisplacedDiTau` | `DisplacedDiTau` path fired |

> **Note:** `trg_PFMET` is ANDed with the PF-jet requirement, so it is a subset of `INC_PFjet`. The other triggers are plain subsets of `INC`. If you change a denominator in the plotting script, make sure the numerator is a subset of it, otherwise the efficiency can exceed 1.

### Processor layout

Pepper only runs a class called `Processor`, so the shared code lives in a class that is *not* named `Processor`:

```
stau_processor_base.py                    BaseProcessor (shared with the main analysis)
        ↑
stau_processor_trigger_common.py          TriggerBase: all shared trigger-study logic
        ↑                       ↑
stau_processor_trigger_study.py          stau_processor_trigger_study_muontag.py
  Processor: signal only                   Processor: IsoMu24 + one tag muon (WCR / data)
```

| File | Use it for | Extra selection |
|---|---|---|
| `stau_processor_trigger_study.py` | Signal samples, pure trigger efficiency | none |
| `stau_processor_trigger_study_muontag.py` | W+jets and Muon data (WCR) | `IsoMu24` fired, exactly one tight tag muon; the tag muon is excluded from the loose-muon veto and jets overlapping it (`tag_muon_veto_dR`) are removed |

Both use the same config, `configs/proc_2024/stau2024_trigger_study.json`.

The difference between the two is implemented through three hooks in `TriggerBase` (`add_tag_selection`, `veto_exclusion_mask`, `remove_overlap`). To add another variant, subclass `TriggerBase` in a new file and name the class `Processor`.

### Running the processor

Debug mode (muon-tagged version):

```bash
python3 -m pepper.runproc stau_processor_trigger_study_muontag.py configs/proc_2024/stau2024_trigger_study.json --debug
```

Condor mode:

```bash
python3 -m pepper.runproc stau_processor_trigger_study_muontag.py configs/proc_2024/stau2024_trigger_study.json --condor 200 --output wcr_isomu_study
```

For the signal-only study, swap the processor file for `stau_processor_trigger_study.py` and choose a different `--output` directory (e.g. `signal_trigger_study`) so the two sets of histograms do not mix.

Each run is **one pass**. The efficiency for every trigger is obtained from the slices of the `trigger` axis afterwards.

---

## Trigger Turn-On Plots

`plot_turnon.py` reads the histograms from the run above and produces one turn-on plot per trigger per variable.

```bash
python3 plot_turnon.py
```

### What it does

For each variable and each trigger:

1. Finds the histogram file `Cut_*_<DEN_CUT>_<variable>.root` in `INDIR`.
2. Sums the chosen datasets (`groups`) for the denominator slice and for the trigger's own slice (numerator).
3. Computes `efficiency = numerator / denominator` per bin.
4. Draws the efficiency with uncertainty bands and 90% / 95% reference lines.

**Uncertainties** are the 68% central interval of a Beta distribution (quantiles 0.16 and 0.84, Clopper-Pearson-like). For weighted histograms, the effective counts `n_eff = N² / sum(w²)` are used. Bins with `n_eff < 1` are marked with a black **x** at efficiency 0 and labelled "Empty bin (no events)".

### Configuration (top of `plot_turnon.py`)

| Variable | Meaning |
|---|---|
| `INDIR` | Directory with the histogram ROOT files (the `--output` of the processor run, `.../hists`) |
| `OUTDIR` | Where the plots are written |
| `AUX_TRIGGER` | Reference trigger, only printed on the plot. Use `"HLT_IsoMu24"` for the muon-tagged study, `"None"` for signal |
| `DEN_CUT` | Offline selection at which the histograms were filled (see below) |
| `TRIG_ORDER` | Triggers to plot. **Must match the processor** |
| `DENOMINATOR` | Denominator slice per trigger (`INC` or `INC_PFjet`) |
| `groups` | Label → list of dataset names to sum, one marker series per label |
| `PLOTS` | `(xmax, histogram variable, x-axis label, output name)` |
| `DEBUG` | Prints per-bin numerator/denominator and the available keys |

Examples of `groups`:

```python
# WCR study
groups = {
    "W+jets":    ["WtoLNu-4Jets_Bin-3J", "WtoLNu-4Jets_Bin-4J"],
    "Muon data": ["Muon"],
}

# signal study
groups = {
    "Signal (all stau samples)": [
        f"SMS-TStauStau_MStau-{mass}_ctau-{ctau}mm_mLSP-1"
        for mass in (400, 500, 600) for ctau in (1, 10, 100)
    ],
}
```

### Choosing the offline selection (`DEN_CUT`)

Pick **one** final offline selection and use it for both numerator and denominator, so the comparison is consistent:

- `atleast_two_loose_jets_after_trigger`: loose jets only
- `two_tight_jets`: tight disTau-tag jets

Only histograms filled **after** the trigger categories exist carry the `trigger` axis, so the cuts before `Trigger_categories` cannot be used.

### Variables plotted

| Variable | Axis |
|---|---|
| `tau_leading_pt`, `tau_subleading_pt` | tau pT [GeV] |
| `tau_lead_dxy`, `tau_sublead_dxy` | tau dxy [cm] |
| `1st_jet_score`, `2nd_jet_score` | jet tag scores |
| `1st_jet_pt`, `2nd_jet_pt` | jet pT [GeV] |
| `PFMET_pt`, `HT_valid`, `HT_miss_valid`, `min_MET_MHT` | MET-related variables [GeV] |

The variable must exist as a histogram in the processor's histogram config. To add one, add an entry to `PLOTS` (and the histogram to the config if it is missing).

### Output

```
<OUTDIR>/
├── PFMET/
│   ├── tau_leading_pt.png
│   ├── PFMET_pt.png
│   └── ...
├── PFMETnoMu/
├── PromptDiTau/
└── DisplacedDiTau/
```

Each plot title names the trigger, and the plot header shows the HLT path, the denominator, the auxiliary trigger and the selection in use.

### Troubleshooting

- **`FileNotFoundError: ... found []`**: no file matches `Cut_*_<DEN_CUT>_<var>.root` in `INDIR`. Check `INDIR` and that `DEN_CUT` is a real cut name from the run.
- **`KeyError: No histograms found ...`**: the ROOT key layout differs from `<dataset>/<trigger slice>/hist`. Set `DEBUG = True` to print the keys and edit `hist_key()`.
- **Efficiency above 1**: the numerator is not a subset of the denominator slice. See the note under "Trigger categories".
- **Dataset missing from a plot**: its name in `groups` does not match the dataset name in the file (missing datasets are skipped silently unless `DEBUG = True`).