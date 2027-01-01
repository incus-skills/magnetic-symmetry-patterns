import argparse,csv,json
from pathlib import Path
import numpy as np
from .model import lam_from_g,stiffness
from .optimise import minima,linear_barrier
from .classify import classify,pentagon_displacements,star_edge_lengths
from .plot import phase_plot

def run(output='results',seeds=20,alpha_points=12,g_values=None):
    out=Path(output); out.mkdir(parents=True,exist_ok=True)
    gs=np.linspace(0,5,51) if g_values is None else np.asarray(g_values)
    rng=np.random.default_rng(20270101); rows=[]; summary={}
    for n in (4,6,8):
        alphas=np.arange(alpha_points)*2*np.pi/n/alpha_points
        for g in gs:
            for alpha in alphas:
                lam=lam_from_g(g,n)
                found=minima(n,alpha,lam,seeds,rng)
                outcome=classify(found,n,alpha)
                for rank,m in enumerate(found):
                    angles=m['angles']
                    barrier=linear_barrier(found[0]['angles'],angles,n,alpha,lam) if rank else ''
                    rows.append({
                        'n':n,'g':float(g),'alpha_rad':float(alpha),'rank':rank,
                        'energy':m['energy'],'psi5_abs':m['psi5'],
                        'angles_rad':json.dumps(angles.tolist()),
                        'angular_displacements_rad':json.dumps(pentagon_displacements(angles).tolist()),
                        'star_edge_lengths':json.dumps(star_edge_lengths(angles)),
                        'classification':outcome,'cluster_count':len(found),
                        'linear_path_barrier_diagnostic':barrier,
                    })
        subset=[r for r in rows if r['n']==n]
        candidates=[r for r in subset if r['classification']=='competing_minima_candidate']
        summary[str(n)]={
            'kappa_mode':stiffness(n),
            'fourier_mode':min(n%5,5-n%5),
            'candidate_points':len({(r['g'],r['alpha_rad']) for r in candidates}),
            'minimum_psi5_candidate':min((r['psi5_abs'] for r in candidates),default=None),
        }
        phase_plot(subset,n,out/f'n{n}_phase.png')
    with (out/'sweep.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    report={
        'parameters':{'k':6,'radius':1,'g':[float(gs.min()),float(gs.max())],
                      'alpha_points':alpha_points,'seeds':seeds,'seed':20270101},
        'null_hypothesis_falsified':False,
        'interpretation':'Competing minima are candidates only. Linear interpolation diagnostics are not validated saddle barriers; do not infer a new organisation without minimum-energy-path and stability validation.',
        'orders':summary,
    }
    (out/'summary.json').write_text(json.dumps(report,indent=2)+'\n')
    return report

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--output',default='results')
    parser.add_argument('--seeds',type=int,default=20)
    parser.add_argument('--alpha-points',type=int,default=12)
    args=parser.parse_args()
    print(json.dumps(run(args.output,args.seeds,args.alpha_points),indent=2))

if __name__=='__main__': main()
