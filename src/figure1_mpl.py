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

import matplotlib; matplotlib.use('svg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
plt.rcParams.update({'font.family':'DejaVu Sans','svg.fonttype':'path'})

fig,ax=plt.subplots(figsize=(11,4.4)); ax.set_xlim(0,14); ax.set_ylim(0,6); ax.axis('off')

boxes={
 'live': dict(cx=1.55,cy=3.0,w=2.15,h=1.5,fc='#dbeafe'),
 'phys': dict(cx=4.55,cy=4.35,w=2.5,h=1.25,fc='#fde8cf'),
 'cond': dict(cx=4.55,cy=1.65,w=2.5,h=1.25,fc='#eef2f7'),
 'res' : dict(cx=7.7,cy=3.0,w=2.15,h=1.5,fc='#e2f3e2'),
 'det' : dict(cx=10.7,cy=3.0,w=2.15,h=1.5,fc='#f0e2fb'),
 'alm' : dict(cx=12.95,cy=3.0,w=1.5,h=1.5,fc='#fde2e2'),
}
for b in boxes.values():
    ax.add_patch(FancyBboxPatch((b['cx']-b['w']/2,b['cy']-b['h']/2),b['w'],b['h'],
        boxstyle='round,pad=0.02,rounding_size=0.12',fc=b['fc'],ec='#3a3a3a',lw=1.3,mutation_aspect=1))

def arrow(x0,y0,x1,y1,elbow=None):
    pts=[(x0,y0)]+([elbow] if isinstance(elbow,tuple) else (elbow or []))+[(x1,y1)]
    for i in range(len(pts)-1):
        last=(i==len(pts)-2)
        ax.add_patch(FancyArrowPatch(pts[i],pts[i+1],arrowstyle='-|>' if last else '-',
            mutation_scale=14,lw=1.5,color='#333',shrinkA=0,shrinkB=0))

b=boxes
arrow(b['live']['cx']+1.08,3.3,3.30,4.0)
arrow(b['live']['cx']+1.08,2.7,3.30,2.0)
arrow(b['live']['cx']+1.08,3.0,6.63,3.0)                       # direct measured
arrow(5.80,4.35,6.63,3.22,elbow=[(6.20,4.35),(6.20,3.22)])     # physics->res
arrow(5.80,1.65,6.63,2.78,elbow=[(6.20,1.65),(6.20,2.78)])     # cond->res
arrow(8.78,3.0,9.63,3.0)                                       # res->det
arrow(11.78,3.0,12.20,3.0)                                     # det->alarm

def T(x,y,s,size=13,style='normal',weight='normal',color='#1a1a1a'):
    ax.text(x,y,s,ha='center',va='center',fontsize=size,fontstyle=style,fontweight=weight,color=color)

# Live sensor
T(1.55,3.44,'Live sensor',13); T(1.55,3.16,'stream',13)
T(1.55,2.86,r'$\mathrm{CR}(t),\ E_{\mathrm{corr}}$',12)
T(1.55,2.60,'(LPR / potential)',10,color='#333')
# Physics twin
T(4.55,4.62,'Physics twin',13)
T(4.55,4.33,r'$B_{0}(T,\,w,\,\mathrm{pH})$',12)
T(4.55,4.06,'bare-surface rate',10,color='#333')
# Operating conditions
T(4.55,1.90,'Operating',13); T(4.55,1.63,'conditions',13)
T(4.55,1.36,r'$T,\ w,\ \mathrm{pH}$',11,color='#333')
# Residual
T(7.7,3.44,'Residual',13)
T(7.7,3.13,r'$r=\mathrm{CR}-B_{0}$',12)
T(7.7,2.84,r'$z=r/\sigma$',12)
# Change detectors
T(10.7,3.42,'Change',13); T(10.7,3.15,'detectors',13)
T(10.7,2.86,r'CUSUM $\cdot$ EWMA',10.5,color='#333'); T(10.7,2.63,'BOCPD',10.5,color='#333')
# Alarm
T(12.95,3.34,'Alarm',12.5)
T(12.95,3.02,r'$+\,E_{\mathrm{corr}}$',10.5,color='#333'); T(12.95,2.78,'gate',10.5,color='#333')

# arrow label above the direct line
ax.text(4.0,3.18,r'measured $\mathrm{CR}(t)$',ha='center',va='bottom',fontsize=10,fontstyle='italic',color='#666')
# title + caption
ax.text(7.0,5.6,'Physics-residual digital twin for online protective-state detection',
        ha='center',va='center',fontsize=15,fontweight='bold',color='#111')
ax.text(7.0,0.42,r'Bare surface: $z\approx0$   $\cdot$   Protective FeCO$_3$ scale onset: sustained $z<0$  ($+$ anodic $E$ shift)',
        ha='center',va='center',fontsize=10,fontstyle='italic',color='#666')

fig.savefig(str(FIGS / 'Figure1_architecture.svg'),bbox_inches='tight',pad_inches=0.1)
print('wrote Figure1_architecture.svg (matplotlib)')
