# Physics-Residual Digital Twin for Online Detection of Protective-State Transitions in CO₂ Corrosion

Data and code accompanying the paper *"Physics-Residual Digital Twin for Online Detection of Protective-State Transitions in CO₂ Corrosion"* (submitted to *Engineering Applications of Artificial Intelligence*).

The study detects, online and from a live corrosion-rate stream, the formation of a protective iron-carbonate (FeCO₃) scale during aqueous CO₂ corrosion of X65 carbon steel. A compact, empirically anchored physics baseline predicts the bare-surface corrosion rate for the current conditions; change detectors (CUSUM, EWMA, BOCPD) watch the noise-normalised residual between the measured rate and that baseline and raise a transition alarm on sustained negative drift. Raw-signal detectors and a lightweight GRU are included as references, and detection is evaluated as a latency problem under leave-one-condition-out (LOCO) validation with an explicit false-alarm budget.

This repository reproduces every number, table, and figure in the paper from the released data.

## Repository structure

```
feco3-digital-twin/
├── data/          Source dataset (Excel) + data dictionary
├── src/           Analysis pipeline (Python)
├── results/       Machine-readable outputs consumed by the paper
├── figures/       The six manuscript figures (SVG)
├── requirements.txt
├── CITATION.cff
└── LICENSE
```

## Data

`data/P1_Detection_of_Protective_State_Transitions_Data.xlsx` contains 36 digitised experimental runs (33 usable after quality control) and 775 time-stamped readings of LPR corrosion rate, free corrosion potential, and in-situ pH, across 40–80 °C, 1–10 wt.% NaCl, pH 6.3–6.8, and 0–2000 RPM. The values were transferred from figures in the source doctoral thesis under a documented provenance and quality-assurance procedure; see `data/DATA_DICTIONARY.md` for the sheet-by-sheet schema and the meaning of every column and quality flag.

## Requirements

Python 3.9+ and the packages in `requirements.txt`:

```bash
pip install -r requirements.txt
```

(`torch` is only needed for the GRU reference; everything else runs without it.)

## Reproducing the results

All scripts resolve paths relative to the repository root, so run them from the repo root in this order:

```bash
python src/rigorous.py      # LOCO pipeline: CUSUM/EWMA/BOCPD + raw-signal detectors
python src/gru.py           # GRU data-only reference
python src/consolidate.py   # secondary statistics (pre-peak residual bias, state classes)
python src/figure1_mpl.py   # Figure 1 (architecture schematic)
python src/figures_svg.py   # Figures 2–6
```

Outputs are written to `results/` and `figures/` and overwrite the committed copies with identical (seeded, deterministic) values.

| Script | Produces | Paper element |
|---|---|---|
| `rigorous.py` | `rigorous_results.json`, `per_run_master.csv`, `rq3_latency.csv` | Tables 4–5; Figures 3–6 inputs |
| `gru.py` | `gru_results.json` | GRU row of Table 4 |
| `consolidate.py` | `extra.json` | §5, §9 secondary statistics |
| `figure1_mpl.py` | `figures/Figure1_architecture.svg` | Figure 1 |
| `figures_svg.py` | `figures/Figure2…6.svg` | Figures 2–6 |

## Summary of findings

- Physics-residual CUSUM/EWMA detect the protective transition in **30 of 33 runs** at a median latency of **4.0 h / 4.25 h** relative to the rate peak (a median of 3 h *before* full protection), meeting a false-alarm budget of one per 20 h (realised **0.049 h⁻¹**).
- A self-referenced raw-signal detector is marginally **faster** (median 3.0 h; paired Wilcoxon *p* = 0.0014) but **exceeds** the false-alarm budget (0.066 h⁻¹) and needs in-run warm-up. The physics prior's value is false-alarm control, cold-start operation, interpretability, and a physically consistent latency ranking.
- Detection latency is strongly and significantly anti-correlated with **pH** (Spearman ρ = −0.78 per run; ρ = −0.75, *p* = 0.0006 per condition), consistent with FeCO₃ precipitation thermodynamics; temperature, salinity, and flow are not significant within the tested ranges.
- The supervised GRU's near-zero apparent latency is an artefact of labels derived from the same signal, not genuine early warning.

## Citation

If you use this dataset or code, please cite the paper (see `CITATION.cff`). A dataset DOI will be added on acceptance.

## License

Code is released under the MIT License (`LICENSE`). The dataset is released under CC BY 4.0; it is derived from the source doctoral thesis and should be cited accordingly.
