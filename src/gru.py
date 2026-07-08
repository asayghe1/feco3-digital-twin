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

"""Lightweight GRU window-classifier as the data-only ML reference (LOCO)."""
import json, numpy as np, pandas as pd, torch, torch.nn as nn
torch.manual_seed(0); np.random.seed(0)

DATA=DATA_XLSX
xl=pd.ExcelFile(DATA)
cond=pd.read_excel(xl,'Conditions_Runs'); streams=pd.read_excel(xl,'Sensor_Streams'); labels=pd.read_excel(xl,'GroundTruth_Labels')
excluded=cond.loc[cond['QA_Flags'].astype(str).str.contains('DIGFIX',na=False),'Run_ID'].tolist()
usable=cond.loc[~cond['Run_ID'].isin(excluded),'Run_ID'].tolist()
condI=cond.set_index('Run_ID'); labI=labels[labels['Run_ID'].isin(usable)].set_index('Run_ID')
rate=streams[streams['Signal']=='rate_mm_yr']; rate=rate[rate['Run_ID'].isin(usable)]
runs=list(rate['Run_ID'].unique()); cond_of={r:condI.loc[r,'Condition_ID'] for r in runs}
conditions=sorted(set(cond_of.values()))
W=4  # window length

def run_arr(r):
    s=rate[rate['Run_ID']==r].sort_values('Time_h'); return s['Time_h'].values.astype(float), s['Value'].values.astype(float)

# global normalisation stats (data-only; CR and dCR)
allCR=np.concatenate([run_arr(r)[1] for r in runs]); mu,sd=allCR.mean(),allCR.std()

def windows(r):
    t,cr=run_arr(r); ev=labI.loc[r,'t_peak_h']
    X,Y,TT=[],[],[]
    z=(cr-mu)/sd; dz=np.gradient(z)
    for i in range(len(t)):
        lo=max(0,i-W+1); seq=np.stack([z[lo:i+1], dz[lo:i+1]],1)
        if len(seq)<W: seq=np.vstack([np.repeat(seq[:1],W-len(seq),0),seq])
        X.append(seq); Y.append(0 if (not pd.isna(ev) and t[i]<ev) else 1); TT.append(t[i])
    return np.array(X,dtype=np.float32),np.array(Y,dtype=np.float32),np.array(TT)

class GRU(nn.Module):
    def __init__(s,h=8):
        super().__init__(); s.g=nn.GRU(2,h,batch_first=True); s.f=nn.Linear(h,1)
    def forward(s,x):
        o,_=s.g(x); return s.f(o[:,-1,:]).squeeze(-1)

def train_eval():
    per_run={}
    for held in conditions:
        tr=[r for r in runs if cond_of[r]!=held]; te=[r for r in runs if cond_of[r]==held]
        Xtr=np.concatenate([windows(r)[0] for r in tr]); Ytr=np.concatenate([windows(r)[1] for r in tr])
        Xt=torch.tensor(Xtr); Yt=torch.tensor(Ytr)
        pos=Yt.mean().clamp(0.05,0.95); w=((1-pos)/pos)
        m=GRU(); opt=torch.optim.Adam(m.parameters(),lr=0.02,weight_decay=1e-4)
        lossf=nn.BCEWithLogitsLoss(pos_weight=torch.tensor(float(w)))
        m.train()
        for ep in range(120):
            opt.zero_grad(); out=m(Xt); l=lossf(out,Yt); l.backward(); opt.step()
        m.eval()
        with torch.no_grad():
            for r in te:
                X,Y,TT=windows(r); p=torch.sigmoid(m(torch.tensor(X))).numpy()
                ev=labI.loc[r,'t_peak_h']; fired=TT[p>0.5]
                post=[a for a in fired if pd.isna(ev) or a>=ev]; pre=[a for a in fired if (not pd.isna(ev)) and a<ev]
                per_run[r]=dict(event=None if pd.isna(ev) else float(ev),
                                detect=(float(post[0]) if post else None),
                                latency=(float(post[0]-ev) if (post and not pd.isna(ev)) else None),
                                pre_alarm=len(pre), pre_hours=(0.0 if pd.isna(ev) else float(ev)))
    return per_run

pr=train_eval()
lats=[v['latency'] for v in pr.values() if v['latency'] is not None]
hits=sum(v['detect'] is not None for v in pr.values())
fa_ep=sum(v['pre_alarm'] for v in pr.values()); fa_h=sum(v['pre_hours'] for v in pr.values())
res=dict(detector='GRU', n=len(pr), hit_rate=hits/len(pr), n_hit=hits,
         median_lat=float(np.median(lats)) if lats else None,
         iqr=[float(np.percentile(lats,25)),float(np.percentile(lats,75))] if lats else None,
         far=fa_ep/fa_h if fa_h>0 else 0.0, missed=sum(v['detect'] is None for v in pr.values()))
print(res)
json.dump({'GRU':res,'per_run':{r:v for r,v in pr.items()}}, open((RESULTS / 'gru_results.json'),'w'), indent=2, default=str)
