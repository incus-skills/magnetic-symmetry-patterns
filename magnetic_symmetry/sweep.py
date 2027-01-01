import argparse,csv,json
from pathlib import Path
import numpy as np
from .model import lam_from_g,stiffness
from .optimise import minima,linear_barrier
from .plot import phase_plot

def run(output='results',seeds=20,alpha_points=12,g_values=None):
 out=Path(output); out.mkdir(parents=True,exist_ok=True); gs=np.linspace(0,5,51) if g_values is None else np.asarray(g_values)
 rng=np.random.default_rng(20270101); rows=[]; summary={}
 for n in (4,6,8):
  alphas=np.arange(alpha_points)*2*np.pi/n/alpha_points
  for g in gs:
   for a in alphas:
    found=minima(n,a,lam_from_g(g,n),seeds,rng); cls='optimisation_failed' if not found else ('competing_minima_candidate' if len(found)>1 else ('regular_pentagon' if found[0]['psi5']>.999 else 'distorted_pentagon'))
    for rank,m in enumerate(found):
     barrier=linear_barrier(found[0]['angles'],m['angles'],n,a,lam_from_g(g,n)) if rank else ''
     rows.append({'n':n,'g':float(g),'alpha_rad':float(a),'rank':rank,'energy':m['energy'],'psi5_abs':m['psi5'],'angles_rad':json.dumps(m['angles'].tolist()),'classification':cls,'cluster_count':len(found),'linear_path_barrier_diagnostic':barrier})
  subset=[r for r in rows if r['n']==n]; cand=[r for r in subset if r['classification']=='competing_minima_candidate']
  summary[str(n)]={'kappa_mode':stiffness(n),'fourier_mode':min(n%5,5-n%5),'candidate_points':len({(r['g'],r['alpha_rad']) for r in cand}),'minimum_psi5_candidate':min((r['psi5_abs'] for r in cand),default=None)}
  phase_plot(subset,n,out/f'n{n}_phase.png')
 with (out/'sweep.csv').open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
 report={'parameters':{'k':6,'radius':1,'g':[float(gs.min()),float(gs.max())],'alpha_points':alpha_points,'seeds':seeds,'seed':20270101},'null_hypothesis_falsified':False,'interpretation':'Candidate counts and straight-line path diagnostics do not establish a new organisation or a validated barrier. See METHOD.md.','orders':summary}
 (out/'summary.json').write_text(json.dumps(report,indent=2)+'\n');return report
def main():
 p=argparse.ArgumentParser();p.add_argument('--output',default='results');p.add_argument('--seeds',type=int,default=20);p.add_argument('--alpha-points',type=int,default=12);a=p.parse_args();print(json.dumps(run(a.output,a.seeds,a.alpha_points),indent=2))
if __name__=='__main__':main()
