import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

def phase_plot(rows,n,path):
 gs=sorted({r['g'] for r in rows}); aa=sorted({r['alpha_rad'] for r in rows}); z=np.full((len(aa),len(gs)),np.nan)
 for r in rows:
  if r['rank']==0:z[aa.index(r['alpha_rad']),gs.index(r['g'])]=r['psi5_abs']
 fig,ax=plt.subplots(figsize=(8,4.5));im=ax.pcolormesh(gs,np.degrees(aa),z,shading='nearest',vmin=0,vmax=1);fig.colorbar(im,ax=ax,label='|Psi5|');ax.set(xlabel='Dimensionless coupling g',ylabel='alpha (degrees)',title=f'C{n} constraint on five vertices');fig.tight_layout();fig.savefig(path,dpi=160);plt.close(fig)
