"""General/local views of a saved raw negative-curvature mode; no interpolation."""
from pathlib import Path
import csv, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
root=Path(__file__).resolve().parents[1]
out=root/'output'/'diagnose_czm_onset_modes'/sys.argv[1]
source=out/'p4_accepted_loading_raw_negative_nodes.csv'
with source.open(newline='') as f:r=list(csv.DictReader(f))
x,y,u,v=np.array([[float(a[k]) for k in ('x_m','y_m','ux','uy')] for a in r]).T
x*=1000;y*=1000
amp=np.hypot(u,v);amp/=amp.max()
cx,cy=x[1261],y[1261]
with plt.rc_context({'font.size':10,'axes.spines.top':False,'axes.spines.right':False}):
    fig,axs=plt.subplots(1,2,figsize=(10,4.6),layout='constrained')
    for ax in axs:
        sc=ax.scatter(x,y,c=amp,s=5,cmap='viridis',norm=Normalize(0,1),rasterized=True)
        ax.scatter([cx],[cy],marker='x',c='red',s=60,label='pair 1262 / 4229')
        ax.set(aspect='equal',xlabel='x [mm]',ylabel='y [mm]')
    axs[0].set(title='Global: raw negative eigenvector')
    axs[1].set(title='Local: computed nodal vectors',xlim=(cx-1.5,cx+1.5),ylim=(cy-1.5,cy+1.5))
    keep=np.hypot(x-cx,y-cy)<1.8
    factor=.65/np.max(np.hypot(u,v))
    axs[1].quiver(x[keep],y[keep],u[keep]*factor,v[keep]*factor,color='black',angles='xy',scale_units='xy',scale=1,width=.006)
    axs[1].legend(loc='lower left',fontsize=8)
    fig.colorbar(sc,ax=axs,label='Nodal amplitude / field maximum',shrink=.83)
    fig.suptitle('p4 loading side: negative curvature at the shared cohesive endpoint\nNo interpolation; dimensionless eigenvector; max displayed arrow = 0.65 mm',fontsize=12)
    fig.savefig(out/'p4_negative_mode.png',dpi=180,bbox_inches='tight')
    fig.savefig(out/'p4_negative_mode.svg',bbox_inches='tight')
    plt.close(fig)
(out/'figure_provenance.txt').write_text(f'Source: {source.name}\nMode: Euclidean-normalized raw negative eigenvector; sign from spectral CSV.\nColor: node magnitude / global maximum; no interpolation, smoothing or exclusions.\nLocal vectors: nodes within 1.8 mm; arrow scale fixed to maximum length 0.65 mm.\n')
