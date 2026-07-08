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
import matplotlib; matplotlib.use('svg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'svg.fonttype':'path','axes.grid':False})
from scipy.stats import spearmanr

OUT=str(FIGS)
import os; os.makedirs(OUT, exist_ok=True)
rig=json.load(open((RESULTS / 'rigorous_results.json')))
gru=json.load(open((RESULTS / 'gru_results.json')))
master=pd.read_csv((RESULTS / 'per_run_master.csv'))
rq3=pd.read_csv((RESULTS / 'rq3_latency.csv'))

DATA=DATA_XLSX
xl=pd.ExcelFile(DATA)
cond=pd.read_excel(xl,'Conditions_Runs'); streams=pd.read_excel(xl,'Sensor_Streams'); labels=pd.read_excel(xl,'GroundTruth_Labels')
excluded=rig['excluded']; usable=[r for r in cond['Run_ID'] if r not in excluded]
B=dict(b0=2.2189,b1=-1.9165,b2=0.2383,b3=0.5542); SIG_IND,SIG_AVG=0.101,0.101/np.sqrt(3)
familyA=rig['familyA']; T=cond['Temp_C']+273.15
cond['B0']=np.exp(B['b0']+B['b1']*(1000/T)+B['b2']*np.log(cond['NaCl_wt_pct'])+B['b3']*cond['pH_initial'])
cond['sigma']=np.where(cond['Run_ID'].isin(familyA),SIG_AVG,SIG_IND)
rate=streams[streams['Signal']=='rate_mm_yr'].merge(cond[['Run_ID','B0','sigma']],on='Run_ID')
rate['z']=(rate['Value']-rate['B0'])/rate['sigma']
rate=rate[rate['Run_ID'].isin(usable)].sort_values(['Run_ID','Time_h'])
labI=labels[labels['Run_ID'].isin(usable)].set_index('Run_ID')
runs=list(rate['Run_ID'].unique())

def save(fig,name):
    fig.savefig(f'{OUT}/{name}.svg'); plt.close(fig); print('wrote',name+'.svg')

# ---- Figure 2: example run
run='D-500-pH63-a'
s=rate[rate['Run_ID']==run].sort_values('Time_h'); ev=labI.loc[run,'t_peak_h']
det=master[(master['detector']=='CUSUM_resid')&(master['run']==run)]['detect']
det=None if det.isna().all() else float(det.iloc[0])
fig,ax=plt.subplots(2,1,figsize=(6.6,5.6),sharex=True,gridspec_kw={'height_ratios':[1.4,1]})
ax[0].plot(s['Time_h'],s['Value'],'o-',color='#1f6f8b',lw=1.8,ms=4,label='Measured CR(t)')
ax[0].axhline(s['B0'].iloc[0],color='#c0392b',ls='--',lw=1.5,label='Physics baseline $B_0$')
ax[0].axvline(ev,color='gray',ls=':',lw=1.2,label='Labelled $t_{peak}$')
if det is not None: ax[0].axvline(det,color='#27ae60',lw=1.6,label='CUSUM(z) alarm')
ax[0].set_ylabel('Corrosion rate (mm/yr)'); ax[0].legend(fontsize=8,frameon=False,loc='upper right')
ax[0].set_title(f'Run {run} — 3.5 wt.% NaCl, 60$^\\circ$C, pH 6.3, 500 RPM')
ax[1].plot(s['Time_h'],s['z'],'s-',color='#8e44ad',lw=1.5,ms=4)
ax[1].axhline(0,color='k',lw=0.8); ax[1].axhline(-3,color='#c0392b',ls=':',lw=1,label='z = -3')
ax[1].axvline(ev,color='gray',ls=':',lw=1.2)
if det is not None: ax[1].axvline(det,color='#27ae60',lw=1.6)
ax[1].set_ylabel('Normalized residual z(t)'); ax[1].set_xlabel('Immersion time (h)')
ax[1].legend(fontsize=8,frameon=False,loc='upper right'); fig.tight_layout()
save(fig,'Figure2_example_run')

# ---- Figure 3: latency by detector
order=['CUSUM_resid','EWMA_resid','BOCPD_resid','CUSUM_raw','EWMA_raw','GRU']
lab={'CUSUM_resid':'CUSUM\n(resid)','EWMA_resid':'EWMA\n(resid)','BOCPD_resid':'BOCPD\n(resid)',
     'CUSUM_raw':'CUSUM\n(raw)','EWMA_raw':'EWMA\n(raw)','GRU':'GRU\n(data-only)'}
data=[]
for dd in order:
    if dd=='GRU': data.append([v['latency'] for v in gru['per_run'].values() if v['latency'] is not None])
    else: data.append(master[(master['detector']==dd)]['latency'].dropna().tolist())
fig,ax=plt.subplots(figsize=(7.4,4.2))
colors=['#1f6f8b','#2e86ab','#5dade2','#e67e22','#f0a35e','#7f8c8d']
bp=ax.boxplot(data,tick_labels=[lab[dd] for dd in order],patch_artist=True,widths=0.55,showmeans=True,medianprops=dict(color='black'))
for patch,c in zip(bp['boxes'],colors): patch.set_facecolor(c); patch.set_alpha(0.4)
np.random.seed(3)
for i,vals in enumerate(data):
    ax.scatter(np.random.normal(i+1,0.05,len(vals)),vals,s=12,color=colors[i],alpha=0.75,zorder=3)
ax.axhline(0,color='gray',ls='--',lw=0.8)
ax.set_ylabel('Detection latency $t_{detect}-t_{peak}$ (h)')
ax.set_title('Detection latency by detector (leave-one-condition-out)')
for i,dd in enumerate(order):
    hr=gru['GRU']['hit_rate'] if dd=='GRU' else rig['results'][dd]['hit_rate']
    ax.text(i+1,ax.get_ylim()[1]*0.97,f'{int(round(hr*33))}/33',ha='center',fontsize=7,color='#444')
fig.tight_layout(); save(fig,'Figure3_latency_by_detector')

# ---- Figure 4: ablation residual vs raw  (renamed)
prR=master[master['detector']=='CUSUM_resid'].set_index('run')['latency']
prW=master[master['detector']=='CUSUM_raw'].set_index('run')['latency']
pairs=[(r,prR[r],prW[r]) for r in runs if pd.notna(prR[r]) and pd.notna(prW[r])]
fig,axz=plt.subplots(1,2,figsize=(9.6,4.2)); ax=axz[0]
for r,a,b in pairs: ax.plot([0,1],[a,b],'-',color='#bbb',lw=0.8,zorder=1)
ax.scatter([0]*len(pairs),[p[1] for p in pairs],s=22,color='#1f6f8b',zorder=2,label='resid')
ax.scatter([1]*len(pairs),[p[2] for p in pairs],s=22,color='#e67e22',zorder=2,label='raw')
ax.set_xticks([0,1]); ax.set_xticklabels(['Physics-residual\nCUSUM','Raw-signal\nCUSUM'])
ax.set_ylabel('Latency (h)'); ax.set_title(f'Paired latencies (n={len(pairs)})\nWilcoxon p={rig["wilcoxon"]["p"]:.3f}')
ax.axhline(0,color='gray',ls='--',lw=0.7)
ax2=axz[1]
hitr=[rig['results']['CUSUM_resid']['hit_rate'],rig['results']['CUSUM_raw']['hit_rate']]
far=[rig['results']['CUSUM_resid']['far'],rig['results']['CUSUM_raw']['far']]
x=np.arange(2); wd=0.35
ax2.bar(x-wd/2,hitr,wd,color='#1f6f8b',alpha=0.7,label='Hit rate')
ax2b=ax2.twinx(); ax2b.bar(x+wd/2,far,wd,color='#e67e22',alpha=0.7,label='FAR (/h)')
ax2b.axhline(1/20,color='red',ls=':',lw=1,label='FAR budget 1/20h')
ax2.set_xticks(x); ax2.set_xticklabels(['Physics-residual\n(resid)','Raw-signal\n(raw)'])
ax2.set_ylabel('Hit rate'); ax2b.set_ylabel('FAR (/h)'); ax2.set_ylim(0,1.1)
ax2.set_title('Ablation: removing the physics baseline')
l1,la1=ax2.get_legend_handles_labels(); l2,la2=ax2b.get_legend_handles_labels()
ax2.legend(l1+l2,la1+la2,fontsize=7,loc='lower center'); fig.tight_layout()
save(fig,'Figure4_residual_vs_raw_ablation')

# ---- Figure 5: latency vs conditions  (renamed)
fig,axs=plt.subplots(1,4,figsize=(11,3.1))
specs=[('T','Temperature ($^\\circ$C)'),('w','NaCl (wt.%)'),('pH','Initial pH'),('rpm','Rotation (RPM)')]
for ax,(v,xl_) in zip(axs,specs):
    ax.scatter(rq3[v],rq3['lat'],s=22,color='#1f6f8b',alpha=0.8)
    rho,p=spearmanr(rq3[v],rq3['lat'])
    for lv in sorted(rq3[v].unique()):
        m=rq3[rq3[v]==lv]['lat'].median(); ax.plot(lv,m,'D',color='#c0392b',ms=6)
    ax.set_xlabel(xl_); ax.set_title(f'$\\rho$={rho:.2f}, p={p:.3f}',fontsize=9)
axs[0].set_ylabel('Latency (h)')
fig.suptitle('Detection latency vs operating conditions — physics-residual EWMA (red = per-level median)',fontsize=10)
fig.tight_layout(); save(fig,'Figure5_latency_vs_conditions')

# ---- Figure 6: potential gate
pot=streams[streams['Signal']=='potential_mV']; best='EWMA_resid'
prb=master[master['detector']==best].set_index('run'); rows=[]
for r in runs:
    d=prb.loc[r,'detect']
    if pd.notna(d):
        p=pot[pot['Run_ID']==r].sort_values('Time_h')
        if len(p)>=2:
            m=(p['Time_h']>=d-4)&(p['Time_h']<=d+4); seg=p[m] if m.sum()>=2 else p
            sl=np.polyfit(seg['Time_h'],seg['Value'],1)[0] if len(seg)>=2 else np.nan
            rows.append(dict(run=r,latency=prb.loc[r,'latency'],slope=sl))
gdf=pd.DataFrame(rows).dropna()
fig,ax=plt.subplots(figsize=(6.2,4.2))
anod=gdf[gdf['slope']>0]; cath=gdf[gdf['slope']<=0]
ax.scatter(anod['slope'],anod['latency'],s=30,color='#27ae60',label=f'Anodic shift (n={len(anod)})')
ax.scatter(cath['slope'],cath['latency'],s=30,color='#c0392b',label=f'No anodic shift (n={len(cath)})')
ax.axvline(0,color='k',lw=0.8)
ax.set_xlabel('E$_{corr}$ slope near detection (mV/h)  —  positive = anodic')
ax.set_ylabel('Detection latency (h)'); ax.set_title('Potential-gate corroboration of residual detections')
ax.legend(fontsize=8,frameon=False); fig.tight_layout(); save(fig,'Figure6_potential_gate')
print('done')
