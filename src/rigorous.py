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

"""
Paper 1 (DT-COND-01) — rigorous analysis pipeline.
Physics-residual digital twin: detection of protective FeCO3-scale transitions.

Protocol:
  * 33 usable runs (36 - 3 DIGFIX).
  * B0(T,w,pH): fixed coefficients from Physics Baseline Spec v2 (NOT refit).
  * z(t) = (CR - B0)/sigma ; sigma = 0.101 (individual) or 0.101/sqrt(3) (Family-A averaged).
  * Detectors: CUSUM(z), EWMA(z), BOCPD(z)  [physics-residual family];
               CUSUM(raw), EWMA(raw)         [raw-signal family, self-referenced];
               GRU window classifier          [data-only ML reference].
  * Event time: t_peak (headline); protection-onset (secondary).
  * False-alarm budget: pooled FAR <= 1 per 20 h (= 0.05 / h), estimated on pre-event
    (bare-surface) segments, counting alarm episodes with detector reset.
  * Threshold selection: leave-one-condition-out. On each fold, pick the operating
    point on the 32 training conditions that (i) meets the FAR budget and (ii) minimises
    median training latency; apply it to the held-out condition. Report held-out metrics.
  * Statistics: paired Wilcoxon on per-run latency; bootstrap CIs on median latency;
    Spearman rank correlation of latency vs T/w/pH/RPM (RQ3).
"""
import json, numpy as np, pandas as pd
from scipy.stats import wilcoxon, spearmanr

rng = np.random.default_rng(20260707)
DATA = DATA_XLSX
B = dict(b0=2.2189, b1=-1.9165, b2=0.2383, b3=0.5542)
SIG_IND, SIG_AVG = 0.101, 0.101/np.sqrt(3)
FAR_BUDGET = 1/20.0  # per hour

# ----------------------------------------------------------------------------- load
xl = pd.ExcelFile(DATA)
cond = pd.read_excel(xl, 'Conditions_Runs')
streams = pd.read_excel(xl, 'Sensor_Streams')
labels = pd.read_excel(xl, 'GroundTruth_Labels')

excluded = cond.loc[cond['QA_Flags'].astype(str).str.contains('DIGFIX', na=False), 'Run_ID'].tolist()
usable = cond.loc[~cond['Run_ID'].isin(excluded), 'Run_ID'].tolist()
familyA = cond.loc[cond['Source_Figures'].astype(str).str.contains('6.3 / 6.4'), 'Run_ID'].tolist()

T = cond['Temp_C'] + 273.15
cond['B0'] = np.exp(B['b0'] + B['b1']*(1000/T) + B['b2']*np.log(cond['NaCl_wt_pct']) + B['b3']*cond['pH_initial'])
cond['sigma'] = np.where(cond['Run_ID'].isin(familyA), SIG_AVG, SIG_IND)
condI = cond.set_index('Run_ID')

rate = streams[streams['Signal']=='rate_mm_yr'].merge(cond[['Run_ID','B0','sigma']], on='Run_ID')
rate['z'] = (rate['Value'] - rate['B0'])/rate['sigma']
rate = rate[rate['Run_ID'].isin(usable)].sort_values(['Run_ID','Time_h'])
# raw self-reference = mean of first two in-run readings
ref = rate.groupby('Run_ID').apply(lambda g: g.sort_values('Time_h')['Value'].iloc[:2].mean())
rate['z_raw'] = (rate['Value'] - rate['Run_ID'].map(ref))/rate['sigma']
labI = labels[labels['Run_ID'].isin(usable)].set_index('Run_ID')
pot = streams[streams['Signal']=='potential_mV'].copy()

runs = list(rate['Run_ID'].unique())
cond_of = {r: condI.loc[r,'Condition_ID'] for r in runs}
conditions = sorted(set(cond_of.values()))

def series(r, col):
    s = rate[rate['Run_ID']==r].sort_values('Time_h')
    return s['Time_h'].values.astype(float), s[col].values.astype(float)

# ------------------------------------------------------------------- detectors
def cusum_alarms(t, s, k, h):
    """Return list of alarm times (downward CUSUM, reset after firing)."""
    g, out = 0.0, []
    for ti, si in zip(t, s):
        g = max(0.0, g - si - k)
        if g > h:
            out.append(ti); g = 0.0
    return out

def ewma_alarms(t, s, lam, L):
    e, lim, out = 0.0, L*np.sqrt(lam/(2-lam)), []
    for ti, si in zip(t, s):
        e = lam*si + (1-lam)*e
        if e < -lim:
            out.append(ti); e = 0.0
    return out

def bocpd_alarms(t, s, hazard, mu0, kappa0, alpha0, beta0, drop_frac=0.5, min_absz=2.0):
    """
    Adams-MacKay BOCPD, Normal-Gamma conjugate. Fire when the MAP run length collapses
    (a change point is declared) AND the new segment mean is below the old (protective
    drop). Returns alarm times.
    """
    n = len(s)
    R = np.zeros((n+1, n+1)); R[0,0] = 1.0
    mu, kap, al, be = [mu0], [kappa0], [alpha0], [beta0]
    map_rl = [0]; out = []
    for i in range(1, n+1):
        x = s[i-1]
        # predictive Student-t params
        mu_a = np.array(mu); kap_a = np.array(kap); al_a = np.array(al); be_a = np.array(be)
        scale2 = be_a*(kap_a+1)/(al_a*kap_a)
        df = 2*al_a
        # student-t pdf
        from math import lgamma
        coef = np.exp(np.array([lgamma(d/2+0.5)-lgamma(d/2) for d in df]))/np.sqrt(df*np.pi*scale2)
        pred = coef*(1+ (x-mu_a)**2/(df*scale2))**(-(df+1)/2)
        # growth / changepoint
        R[i,1:i+1] = R[i-1,0:i]*pred*(1-hazard)
        R[i,0] = np.sum(R[i-1,0:i]*pred*hazard)
        R[i,:i+1] /= R[i,:i+1].sum()
        # update sufficient stats (prepend prior for r=0)
        new_mu=[mu0]; new_kap=[kappa0]; new_al=[alpha0]; new_be=[beta0]
        for j in range(len(mu)):
            k_ = kap[j]; new_kap.append(k_+1)
            new_mu.append((k_*mu[j]+x)/(k_+1))
            new_al.append(al[j]+0.5)
            new_be.append(be[j]+ (k_*(x-mu[j])**2)/(2*(k_+1)))
        mu,kap,al,be = new_mu,new_kap,new_al,new_be
        cur = int(np.argmax(R[i,:i+1])); map_rl.append(cur)
        if i>=2 and map_rl[-1] < drop_frac*map_rl[-2] and map_rl[-2]>=2:
            # change point; require downward move
            if x < s[max(0,i-1-map_rl[-2])] or x < min_absz*-1:
                out.append(t[i-1])
    return out

DET = {
 'CUSUM_resid':  ('z',     'cusum'),
 'EWMA_resid':   ('z',     'ewma'),
 'BOCPD_resid':  ('z',     'bocpd'),
 'CUSUM_raw':    ('z_raw', 'cusum'),
 'EWMA_raw':     ('z_raw', 'ewma'),
}

def grids(det):
    kind = DET[det][1]
    if kind=='cusum': return [(k,h) for k in [0.25,0.5,0.75,1,1.5,2,3,5] for h in np.arange(0.5,26,0.5)]
    if kind=='ewma':  return [(lam,L) for lam in [0.1,0.2,0.3,0.4,0.5] for L in np.arange(0.5,10,0.25)]
    if kind=='bocpd': return [(hz, 0.0, 1.0, 2.0, b) for hz in [1/8,1/12,1/20] for b in [0.5,1.0,2.0,4.0]]

# Precompute alarms for every (detector, param, run) ONCE
_CACHE = {}
def _compute(det, params, r):
    col, kind = DET[det]
    t, s = series(r, col)
    if kind=='cusum': al = cusum_alarms(t, s, *params)
    elif kind=='ewma': al = ewma_alarms(t, s, *params)
    else: al = bocpd_alarms(t, s, *params)
    return t, al

print("precomputing detector alarms ...")
for det in DET:
    for p in grids(det):
        for r in runs:
            _CACHE[(det, p, r)] = _compute(det, p, r)
print("cache size:", len(_CACHE))

def fire_times(r, det, params):
    return _CACHE[(det, params, r)]

# ------------------------------------------------------- FAR + latency on a run set
def run_metrics(det, params, run_set, event_col='t_peak_h'):
    fa_episodes, fa_hours, lats, hits = 0, 0.0, [], 0
    for r in run_set:
        t, alarms = fire_times(r, det, params)
        ev = labI.loc[r, event_col]
        pre_hours = float(ev) if not pd.isna(ev) else 0.0
        fa_hours += pre_hours
        pre_alarms = [a for a in alarms if (not pd.isna(ev)) and a < ev]
        fa_episodes += len(pre_alarms)
        post = [a for a in alarms if pd.isna(ev) or a >= ev]
        if post:
            hits += 1
            if not pd.isna(ev):
                lats.append(post[0]-ev)
    far = fa_episodes/fa_hours if fa_hours>0 else 0.0
    return dict(far=far, hit_rate=hits/len(run_set), n_hit=hits,
                median_lat=(np.median(lats) if lats else np.nan), lats=lats)

# ---------------------------------------------------- LOCO threshold selection
def loco(det, event_col='t_peak_h'):
    G = grids(det)
    per_run = {}
    for held in conditions:
        train = [r for r in runs if cond_of[r]!=held]
        test  = [r for r in runs if cond_of[r]==held]
        best=None
        for p in G:
            m = run_metrics(det, p, train, event_col)
            if m['far'] <= FAR_BUDGET:
                key = (m['median_lat'] if not np.isnan(m['median_lat']) else 1e9, -m['hit_rate'])
                if best is None or key < best[0]:
                    best = (key, p)
        if best is None:  # relax: pick min-FAR
            fa_sorted = sorted(G, key=lambda p: run_metrics(det,p,train,event_col)['far'])
            best=(None, fa_sorted[0])
        p = best[1]
        for r in test:
            t, alarms = fire_times(r, det, p)
            ev = labI.loc[r,event_col]
            post = [a for a in alarms if pd.isna(ev) or a>=ev]
            pre  = [a for a in alarms if (not pd.isna(ev)) and a<ev]
            per_run[r] = dict(param=p, event=None if pd.isna(ev) else float(ev),
                              detect=(post[0] if post else None),
                              latency=(post[0]-ev) if (post and not pd.isna(ev)) else None,
                              pre_alarm=len(pre), pre_hours=(0.0 if pd.isna(ev) else float(ev)))
    return per_run

def summarize(per_run):
    lats = [v['latency'] for v in per_run.values() if v['latency'] is not None]
    hits = sum(v['detect'] is not None for v in per_run.values())
    fa_ep = sum(v['pre_alarm'] for v in per_run.values())
    fa_h  = sum(v['pre_hours'] for v in per_run.values())
    # bootstrap CI on median latency
    if lats:
        bs = [np.median(rng.choice(lats, len(lats), replace=True)) for _ in range(2000)]
        ci = (float(np.percentile(bs,2.5)), float(np.percentile(bs,97.5)))
    else:
        ci = (np.nan, np.nan)
    return dict(n=len(per_run), hit_rate=hits/len(per_run), n_hit=hits,
                median_lat=float(np.median(lats)) if lats else np.nan,
                iqr=[float(np.percentile(lats,25)), float(np.percentile(lats,75))] if lats else [np.nan,np.nan],
                lat_ci=ci, far=fa_ep/fa_h if fa_h>0 else 0.0,
                missed=sum(v['detect'] is None for v in per_run.values()))

results = {}
per_run_all = {}
for det in DET:
    pr = loco(det)
    per_run_all[det] = pr
    results[det] = summarize(pr)
    s = results[det]
    print(f"{det:12s} hit={s['hit_rate']:.2f} n_hit={s['n_hit']:2d} med_lat={s['median_lat']:.2f}h "
          f"IQR={s['iqr']} CI={tuple(round(x,1) for x in s['lat_ci'])} FAR={s['far']:.3f}/h missed={s['missed']}")

# ---------------------------------------------- paired Wilcoxon resid vs raw (CUSUM)
prR = per_run_all['CUSUM_resid']; prW = per_run_all['CUSUM_raw']
pairs = [(prR[r]['latency'], prW[r]['latency']) for r in runs
         if prR[r]['latency'] is not None and prW[r]['latency'] is not None]
a = np.array([p[0] for p in pairs]); b = np.array([p[1] for p in pairs])
stat, pval = wilcoxon(a, b)
print(f"\nPaired Wilcoxon CUSUM resid vs raw: n={len(pairs)} "
      f"med_resid={np.median(a):.2f} med_raw={np.median(b):.2f} stat={stat:.1f} p={pval:.4f}")

# hit-rate 2x2
h2 = dict(both=0, only_resid=0, only_raw=0, neither=0)
for r in runs:
    hr = prR[r]['detect'] is not None; hw = prW[r]['detect'] is not None
    if hr and hw: h2['both']+=1
    elif hr: h2['only_resid']+=1
    elif hw: h2['only_raw']+=1
    else: h2['neither']+=1
print("hit-rate 2x2:", h2)
missed_resid = [r for r in runs if prR[r]['detect'] is None]
print("resid misses:", [(r, labI.loc[r,'State_class']) for r in missed_resid])

# --------------------------------------------------------- RQ3 physics consistency
best_resid = 'EWMA_resid' if results['EWMA_resid']['hit_rate']>=results['CUSUM_resid']['hit_rate'] else 'CUSUM_resid'
pr = per_run_all[best_resid]
rows=[]
for r,v in pr.items():
    if v['latency'] is not None:
        c=condI.loc[r]
        rows.append(dict(run=r, lat=v['latency'], T=c['Temp_C'], w=c['NaCl_wt_pct'], pH=c['pH_initial'], rpm=c['RPM']))
rq3 = pd.DataFrame(rows)
corr={}
for var in ['T','w','pH','rpm']:
    rho,p = spearmanr(rq3[var], rq3['lat']); corr[var]=(float(rho),float(p))
    print(f"Spearman(lat,{var}) rho={rho:.3f} p={p:.3f} (detector={best_resid}, n={len(rq3)})")

# --------------------------------------------------------- potential gate (F6)
def potential_slope_near(r, t0, window=4.0):
    p = pot[pot['Run_ID']==r].sort_values('Time_h')
    if len(p)<2: return np.nan
    m = (p['Time_h']>=t0-window)&(p['Time_h']<=t0+window)
    seg = p[m] if m.sum()>=2 else p
    if len(seg)<2: return np.nan
    return float(np.polyfit(seg['Time_h'], seg['Value'],1)[0])  # mV/h; positive=anodic

gate_rows=[]
prb = per_run_all[best_resid]
for r,v in prb.items():
    if v['detect'] is not None:
        sl = potential_slope_near(r, v['detect'])
        gate_rows.append(dict(run=r, latency=v['latency'], anodic=(sl>0 if not np.isnan(sl) else None), slope=sl))
gate = pd.DataFrame(gate_rows)
n_with_pot = gate['anodic'].notna().sum()
n_anodic = (gate['anodic']==True).sum()
print(f"\nPotential gate: {n_with_pot} detections have a potential channel; "
      f"{n_anodic} ({100*n_anodic/max(n_with_pot,1):.0f}%) show anodic (rising) Ecorr at detection.")

# --------------------------------------------------------- persist everything
out = dict(
  n_runs=len(runs), n_conditions=len(conditions), excluded=excluded, familyA=familyA,
  results=results,
  wilcoxon=dict(n=len(pairs), med_resid=float(np.median(a)), med_raw=float(np.median(b)),
                stat=float(stat), p=float(pval)),
  hit_2x2=h2, resid_misses=[(r, str(labI.loc[r,'State_class'])) for r in missed_resid],
  rq3=dict(detector=best_resid, corr=corr, n=len(rq3)),
  gate=dict(detector=best_resid, n_with_potential=int(n_with_pot), n_anodic=int(n_anodic)),
)
json.dump(out, open((RESULTS / 'rigorous_results.json'),'w'), indent=2, default=str)
rq3.to_csv((RESULTS / 'rq3_latency.csv'), index=False)
# per-run master table
mrows=[]
for det,pr in per_run_all.items():
    for r,v in pr.items():
        c=condI.loc[r]
        mrows.append(dict(detector=det, run=r, condition=cond_of[r], param=str(v['param']),
                          T=c['Temp_C'], w=c['NaCl_wt_pct'], pH=c['pH_initial'], rpm=c['RPM'],
                          event=v['event'], detect=v['detect'], latency=v['latency'],
                          state=labI.loc[r,'State_class']))
pd.DataFrame(mrows).to_csv((RESULTS / 'per_run_master.csv'), index=False)
print("\nsaved rigorous_results.json, rq3_latency.csv, per_run_master.csv")
