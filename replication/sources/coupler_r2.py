"""R2: coupling extracted from modes; subsequent 2D transverse BPM of S bends."""
from pathlib import Path
import csv,json,math,time
import numpy as np
import optics_core as o

OUT=Path(__file__).resolve().parent
def save_json(name,data):
    (OUT/name).write_text(json.dumps(data,ensure_ascii=False,indent=2),encoding='utf-8')
def save_csv(name,rows):
    with (OUT/name).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def pair_modes(grid,separation_um,diameter_um=6.,delta_n=.0015,tol=1e-9):
    s=separation_um
    n=o.index_profile(grid,[(0,-s/2),(0,s/2)],[diameter_um]*2,delta_n)
    seeds=[np.exp(-((grid.X)**2+(grid.Y-s/2)**2)/(diameter_um**2)),
           np.exp(-((grid.X)**2+(grid.Y+s/2)**2)/(diameter_um**2))]
    initial=np.array([seeds[0]+seeds[1],seeds[0]-seeds[1]])
    r=o.solve_modes(grid,n,2,initial=initial,residual_tolerance=tol,refine_iterations=200)
    r['kappa_per_um']=(r['beta_um_inverse'][0]-r['beta_um_inverse'][1])/2
    r['kappa_paraxial_per_um']=(r['eps_um_inverse'][0]-r['eps_um_inverse'][1])/2
    return r

def mode_scan():
    rows=[]
    for width,dx in [(128.,.75),(128.,.5),(128.,.375),(160.,.5)]:
        grid=o.Grid(width,dx)
        for sep in [8.,10.,12.,14.,16.]:
            r=pair_modes(grid,sep)
            row={'domain_um':grid.width_um,'dx_um':grid.dx_um,'separation_um':sep,
                 'beta_plus_per_um':float(r['beta_um_inverse'][0]),'beta_minus_per_um':float(r['beta_um_inverse'][1]),
                 'eps_plus_per_um':float(r['eps_um_inverse'][0]),'eps_minus_per_um':float(r['eps_um_inverse'][1]),
                 'kappa_per_mm':float(r['kappa_per_um']*1000),
                 'kappa_paraxial_per_mm':float(r['kappa_paraxial_per_um']*1000),
                 'length_50_percent_mm':float(np.pi/(4*r['kappa_per_um'])/1000),
                 'residual_max_per_um':float(max(r['residual_um_inverse'])),
                 'converged':r['converged'],'seconds':r['wall_seconds']}
            rows.append(row);print(json.dumps(row),flush=True)
            save_csv('coupler_modes.csv',rows)
    save_json('coupler_modes.json',rows)
    return rows

if __name__=='__main__':mode_scan()
