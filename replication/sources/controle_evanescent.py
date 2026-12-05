"""Derivee locale du modele Photon X archive, pas de nouveau balayage."""
from pathlib import Path
import sys,json,hashlib,time
import numpy as np
B=Path(__file__).resolve().parent;SRC=B.parent/'revision-R2b-phases-2026-11-27'
sys.path.insert(0,str(SRC))
import optics_core as o
from coupler_r2 import pair_modes
s0=10.;diam=6.;tol=1e-11
def solve(s,dx):
    grid=o.Grid(128.,dx);r=pair_modes(grid,s,diameter_um=diam,tol=tol)
    assert r['converged'],r['residual_um_inverse']
    n=o.index_profile(grid,[(0,-s/2),(0,s/2)],[diam]*2)
    ea=np.exp(-4*(grid.X**2+(grid.Y+s/2)**2)/diam**2)
    eb=np.exp(-4*(grid.X**2+(grid.Y-s/2)**2)/diam**2)
    ns=o.DELTA_N*4/diam**2*(-(grid.Y+s/2)*ea+(grid.Y-s/2)*eb)
    k0=2*np.pi/o.WAVELENGTH_UM;beta0=r['beta0_um_inverse']
    Vs=k0*k0*n*ns/beta0
    deps=np.real(np.sum(abs(r['modes'])**2*Vs,axis=(-2,-1))*grid.cell_area)
    dbeta=beta0/r['beta_um_inverse']*deps
    parity=[]
    # Reflection about y=0 on periodic grid: index j -> -j mod N.
    for mode in r['modes']:
        reflected=mode[(-np.arange(grid.n))%grid.n,:]
        parity.append(float(np.real(grid.overlap(mode,reflected))))
    summary=dict(s_um=s,dx_um=dx,width_um=grid.width_um,
                 beta_per_um=r['beta_um_inverse'].tolist(),eps_per_um=r['eps_um_inverse'].tolist(),
                 beta_s_per_um2=dbeta.tolist(),kappa_s_per_um2=float((dbeta[0]-dbeta[1])/2),
                 beta_mean_s_per_um2=float(sum(dbeta)/2),parity=parity,
                 residual_per_um=r['residual_um_inverse'].tolist(),seconds=r['wall_seconds'])
    print(json.dumps(summary),flush=True)
    return summary,r,grid
start=time.perf_counter();central,r,g=solve(s0,.5)
np.savez_compressed(B/'modes_photonx_s10.npz',modes=r['modes'],x=g.x)
checks=[]
for h in [.1,.05]:
    lo,_,_=solve(s0-h,.5);hi,_,_=solve(s0+h,.5)
    fd=(np.array(hi['beta_per_um'])-np.array(lo['beta_per_um']))/(2*h)
    err=max(abs(fd-np.array(central['beta_s_per_um2'])))
    checks.append(dict(h_um=h,lo=lo,hi=hi,finite_difference_beta_s=fd.tolist(),max_error=float(err)))
refine,_,_=solve(s0,.375)
omega=2*np.pi*299792458/(o.WAVELENGTH_UM*1e-6)
force=np.array(refine['beta_s_per_um2'])*1e12/omega
assert checks[1]['max_error']<checks[0]['max_error']
assert max(abs(np.array(refine['beta_s_per_um2'])-central['beta_s_per_um2']))<1e-8
assert central['parity'][0]>.999 and central['parity'][1]<-.999
sources=[dict(path=str(SRC/n),sha256=hashlib.sha256((SRC/n).read_bytes()).hexdigest()) for n in
         ['optics_core.py','coupler_r2.py','coupler_model_parameters.json','coupler_modes.csv']]
out=dict(status='passed',central=central,refined=refine,finite_difference_checks=checks,
         force_per_length_per_power_N_per_m_W=force.tolist(),omega_radian_s=omega,
         mesh_derivative_max_difference=float(max(abs(np.array(refine['beta_s_per_um2'])-central['beta_s_per_um2']))),
         seconds=time.perf_counter()-start,sources=sources,
         scope='Scalar weak-guidance archived model; force coefficient conditional, not Maxwell-stress validation or material measurement')
(B/'resultats_evanescents.json').write_text(json.dumps(out,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')
print(json.dumps(dict(status='passed',force_coefficients=force.tolist(),seconds=out['seconds'])),flush=True)
