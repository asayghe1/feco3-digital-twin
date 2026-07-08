# Data dictionary

`P1_Detection_of_Protective_State_Transitions_Data.xlsx` has five sheets. Corrosion rates were obtained by linear polarization resistance (LPR) through the Stern–Geary relation with a fixed constant B = 26 mV/decade. All runs were digitised from figures in the source doctoral thesis.

## Sheet: `README`
Free-text description of the dataset and study identifier (DT-COND-01 / Paper 1).

## Sheet: `Conditions_Runs` (36 rows, one per run)
| Column | Meaning |
|---|---|
| `Run_ID` | Unique run identifier, e.g. `S-A-1.0-40` (cell–family–NaCl–temperature). |
| `Condition_ID` | Nominal experimental condition the run belongs to. |
| `Flow` | Hydrodynamic regime (static or rotating-cylinder electrode, RCE). |
| `NaCl_wt_pct` | Sodium chloride concentration (weight percent). |
| `Temp_C` | Temperature (°C). |
| `pH_initial` | Initial bulk pH. |
| `RPM` | Rotation speed of the RCE (0 for static cells). |
| `pCO2_bar` | CO₂ partial pressure (bar). |
| `n_rate_points` | Number of corrosion-rate readings recorded for the run. |
| `Source_Figures` | Thesis figure(s) the run was digitised from. |
| `pH_basis` | Whether pH was measured or adopted from the condition specification. |
| `QA_Flags` | Quality-assurance flags (e.g. `DIGFIX` marks digitisation-fidelity exclusions). |

## Sheet: `Sensor_Streams` (775 rows, long format)
| Column | Meaning |
|---|---|
| `Run_ID` | Run identifier (joins to `Conditions_Runs`). |
| `Time_h` | Immersion time (hours). |
| `Signal` | One of `rate_mm_yr` (corrosion rate, mm/yr), `potential_mV` (free corrosion potential, mV), `insitu_pH`. |
| `Value` | Numeric value of the signal at `Time_h`. |
| `Source_Figure` | Thesis figure the reading was digitised from. |
| `Stage_label` | Optional qualitative stage annotation. |

## Sheet: `GroundTruth_Labels` (36 rows, one per run)
Labels are derived mechanically from the measured trajectories, not assigned by hand.
| Column | Meaning |
|---|---|
| `Run_ID`, `Condition_ID` | Identifiers. |
| `Peak_rate` | Maximum corrosion rate (mm/yr). |
| `t_peak_h` | Time of the peak rate (hours) — the **primary event time** (onset of sustained decline). |
| `Final_rate` | Corrosion rate at the end of the run (mm/yr). |
| `Protection_pct` | Fractional reduction from peak to final rate (%). |
| `Onset_threshold` | Rate threshold used to define protection onset. |
| `Protection_onset_h` | First time the rate falls to the onset threshold (secondary event time). |
| `State_class` | `Protected`, `Partially protected`, or `Active` (never-protecting). |
| `S1_end_h`, `S2_end_h` | End times of stage 1 / stage 2 annotations. |
| `QA_Flags` | Quality-assurance flags for the label. |

## Sheet: `QA_Flags` (13 rows)
| Column | Meaning |
|---|---|
| `Flag` | Short flag code used elsewhere in the workbook. |
| `Detail` | Human-readable explanation of the flag. |
