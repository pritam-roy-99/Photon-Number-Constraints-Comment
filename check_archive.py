"""Audit archived Shannon data and analytic vacuum-discrimination curves.
Usage: python check_archive.py REPOSITORY.zip
Shannon curves are plotted and interpolated, not independently optimized.
"""
import sys, zipfile, io, csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parent
z=zipfile.ZipFile(sys.argv[1])
def load(name):
    return np.loadtxt(io.BytesIO(z.read(next(s for s in z.namelist() if s.endswith('/'+name)))),delimiter=',')
fig,ax=plt.subplots(1,2,figsize=(7.6,3.4))
colors={2:'#2364aa',3:'#bb4430',4:'#bb4430',8:'#138a72'}
for n in (2,3,4):
    mu,w=load(f'J_W_{n}SD_nK1.csv')
    om=1-np.exp(-mu)
    ana=np.where(om<1-1/n,(np.sqrt(1-om)+np.sqrt((n-1)*om))**2/n,1)
    print('vacuum discrimination',n,'points',len(mu),'max abs deviation',max(abs(w-ana)))
    ax[0].plot(mu,ana,color=colors[2 if n==2 else (3 if n==3 else 8)],lw=1.3,label=f'{n} states')
    ax[0].plot(mu[::8],w[::8],'o',ms=2.7,mfc='none',mec=colors[2 if n==2 else (3 if n==3 else 8)])
vals=[]
for n in (2,4,8):
    mu,h=load(f'Hmin_bpks_{n}bins.csv')
    if n==8:
        sh=np.concatenate([load(f'H_output_BPSK_8bins_{a}_{b}.csv') for a,b in [(1,5),(6,10),(11,15),(16,20)]],axis=1)
        alt=np.concatenate([load(f'H_output_BPSK_8bins_{a}_{b}n.csv') for a,b in [(1,5),(6,10),(11,15),(16,20)]],axis=1)
        ax[1].plot(alt[0],alt[1],':',color='gray',lw=1,label='8 bins (alternative files)')
    else:sh=load(f'H_output_BPSK_{n}bins.csv')
    vals.append((n,np.interp(.1,mu,h),np.interp(.1,*sh)))
    ax[1].plot(*sh,'-o',ms=2.5,lw=1.0,color=colors[n],label=f'{n} bins')
ax[0].set(xlabel=r'$\mu$',ylabel='Discrimination probability',ylim=(.2,1.03))
ax[1].set(xlabel=r'$\mu$',ylabel='Archived Shannon entropy (bits)')
for a in ax: a.legend(fontsize=7,frameon=False);a.grid(alpha=.2);a.tick_params(direction='in')
fig.tight_layout();fig.savefig(root/'archive_checks.pdf')
with (root/'archive_interpolation.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['bins','Hmin_at_0.1','Hmin_increase_pct','H_at_0.1','H_increase_pct'])
    for n,m,h in vals:
        row=[n,m,100*(m/vals[0][1]-1),h,100*(h/vals[0][2]-1)];w.writerow(row);print(row)
