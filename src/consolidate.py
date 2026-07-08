"""Compute secondary statistics (pre-peak residual bias, state-class counts) -> results/extra.json."""
# --- repository-relative paths (auto-added) -------------------------------
# Resolves all I/O against the repo root so the pipeline runs from a clone
# regardless of the current working directory.
from pathlib import Path as _Path
ROOT = _Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
RESULTS  = ROOT / "results"
FIGS     = ROOT / "figures"
RESULTS.mkdir(exist_ok=True); FIGS.mkdir(exist_ok=True)
DATA_XLSX = DATA_DIR / "P1_Detection_of_Protective_State_Transitions_Data.xlsx"
# -------------------------------------------------------------------------

import json, numpy as np, pandas as pd

rig=json.load(open((RESULTS / 'rigorous_results.json')))
gru=json.load(open((RESULTS / 'gru_results.json')))
master=pd.read_csv((RESULTS / 'per_run_master.csv'))
rq3=pd.read_csv((RESULTS / 'rq3_latency.csv'))

DATA=DATA_XLSX
xl=pd.ExcelFile(DATA)
cond=pd.read_excel(xl,'Conditions_Runs'); streams=pd.read_excel(xl,'Sensor_Streams'); labels=pd.read_excel(xl,'GroundTruth_Labels')
excluded=rig['excluded']; usable=[r for r in cond['Run_ID'] if r not in excluded]
condI=cond.set_index('Run_ID')
B=dict(b0=2.2189,b1=-1.9165,b2=0.2383,b3=0.5542); SIG_IND,SIG_AVG=0.101,0.101/np.sqrt(3)
familyA=rig['familyA']
T=cond['Temp_C']+273.15
cond['B0']=np.exp(B['b0']+B['b1']*(1000/T)+B['b2']*np.log(cond['NaCl_wt_pct'])+B['b3']*cond['pH_initial'])
cond['sigma']=np.where(cond['Run_ID'].isin(familyA),SIG_AVG,SIG_IND)
condI=cond.set_index('Run_ID')
rate=streams[streams['Signal']=='rate_mm_yr'].merge(cond[['Run_ID','B0','sigma']],on='Run_ID')
rate['z']=(rate['Value']-rate['B0'])/rate['sigma']
rate=rate[rate['Run_ID'].isin(usable)].sort_values(['Run_ID','Time_h'])
labI=labels[labels['Run_ID'].isin(usable)].set_index('Run_ID')
runs=list(rate['Run_ID'].unique())

# ---- baseline-bias check: pre-peak residual distribution
prez=[]
for r in runs:
    s=rate[rate['Run_ID']==r].sort_values('Time_h'); ev=labI.loc[r,'t_peak_h']
    pre=s[s['Time_h']<=ev]
    if len(pre): prez.append(pre['z'].mean())
prez=np.array(prez)
print(f"Pre-peak mean z across runs: mean={prez.mean():.2f} sd={prez.std():.2f} "
      f"median={np.median(prez):.2f} range=({prez.min():.1f},{prez.max():.1f})")

# ---- state-class distribution
sc=labI['State_class'].value_counts().to_dict()
print("State classes:", sc)

extra=dict(prepeak_z=dict(mean=float(prez.mean()),sd=float(prez.std()),
           median=float(np.median(prez)),lo=float(prez.min()),hi=float(prez.max())),
           state_classes=sc)
json.dump(extra, open((RESULTS / 'extra.json'),'w'), indent=2)
