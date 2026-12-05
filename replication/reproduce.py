"""Six fresh R2b solves; independent analysis, NOT independent eigensolver.
Run: python reproduce.py. Requires only NumPy and copied sources/.
"""
from pathlib import Path
import sys, json, hashlib, platform, time, datetime
import numpy as np

B = Path(__file__).resolve().parent
sys.path.insert(0, str(B/'sources'))
sys.dont_write_bytecode = True
import optics_core as oc
from coupler_r2 import pair_modes

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def write(name, obj):
    (B/name).write_text(json.dumps(obj, indent=2, ensure_ascii=False)+'\n', encoding='utf-8')

def fresh(s, dx):
    grid=oc.Grid(128.,dx)
    r=pair_modes(grid,s,diameter_um=6.,tol=1e-11)
    if not r['converged']: raise RuntimeError('Eigen residual failed')
    modes=r['modes']; k0=2*np.pi/oc.WAVELENGTH_UM; beta0=r['beta0_um_inverse']
    n=oc.index_profile(grid,[(0,-s/2),(0,s/2)],[6.,6.])
    # Separate derivation: each Gaussian centre moves at +/-1/2.
    dn=np.zeros_like(n)
    for center, velocity in [(-s/2,-.5),(s/2,.5)]:
        gauss=np.exp(-4*(grid.X**2+(grid.Y-center)**2)/36.)
        dn+=oc.DELTA_N*gauss*(8/36.)*(grid.Y-center)*velocity
    Vprime=k0**2*n*dn/beta0
    expect=np.sum(abs(modes)**2*Vprime,axis=(-1,-2))*grid.cell_area
    deriv=expect*beta0/r['beta_um_inverse']
    # Recompute operator residual without apply_operator/rayleigh_ritz.
    freq=2*np.pi*np.fft.fftfreq(grid.n,d=dx)
    ksq=freq[:,None]**2+freq[None,:]**2
    ft=np.fft.fft2(modes)
    V=k0**2*(n*n-oc.silica_index()**2)/(2*beta0)
    applied=np.fft.ifft2(-ksq*ft)/(2*beta0)+V*modes
    res=np.sqrt(np.sum(abs(applied-r['eps_um_inverse'][:,None,None]*modes)**2,axis=(-1,-2))*grid.cell_area)
    tail=(abs(grid.X)>48)|(abs(grid.Y)>48)
    high=(abs(freq[:,None])>.5*np.pi/dx)|(abs(freq[None,:])>.5*np.pi/dx)
    spectral_tail=np.sum(abs(ft[:,high])**2,axis=1)/np.sum(abs(ft)**2,axis=(-1,-2))
    gram=np.einsum('aij,bij->ab',modes.conj(),modes)*grid.cell_area
    parity=np.sum(modes.conj()*modes[:,(-np.arange(grid.n))%grid.n,:],axis=(-1,-2))*grid.cell_area
    # FD derivative of material potential, no eigensolver reuse required.
    h=.001
    nlo=oc.index_profile(grid,[(0,-(s-h)/2),(0,(s-h)/2)],[6.,6.])
    nhi=oc.index_profile(grid,[(0,-(s+h)/2),(0,(s+h)/2)],[6.,6.])
    Vfd=k0**2*(nhi*nhi-nlo*nlo)/(4*beta0*h)
    deriv_fd_profile=np.sum(abs(modes)**2*Vfd,axis=(-1,-2))*grid.cell_area*beta0/r['beta_um_inverse']
    out=dict(s_um=s,dx_um=dx,n=grid.n,width_actual_um=grid.width_um,
        beta_per_um=r['beta_um_inverse'].tolist(),eps_per_um=r['eps_um_inverse'].tolist(),
        hf_beta_s_per_um2=deriv.tolist(),profile_fd_h_um=h,
        profile_fd_beta_s_per_um2=deriv_fd_profile.tolist(),
        profile_fd_minus_analytic=(deriv_fd_profile-deriv).tolist(),
        parity=parity.real.tolist(),gram_error_max=float(np.max(abs(gram-np.eye(2)))),
        recomputed_residual_per_um=res.tolist(),iterations=r['iterations'],
        power_outside_central_96um_square=np.sum(abs(modes[:,tail])**2,axis=1).tolist(),
        fractional_power_above_half_Nyquist=spectral_tail.tolist(),
        solver_seconds=r['wall_seconds'])
    out['power_outside_central_96um_square']=(np.array(out['power_outside_central_96um_square'])*grid.cell_area).tolist()
    if s==10.:
        np.savez_compressed(B/('modes_dx'+str(dx)+'.npz'),modes=modes,x=grid.x)
    print(json.dumps(out),flush=True)
    return out

def main():
    start=time.perf_counter()
    hashes={p.name:sha(p) for p in sorted((B/'sources').glob('*')) if p.is_file()}
    runs=[]
    for s,dx in [(10.,.5),(9.9,.5),(10.1,.5),(9.95,.5),(10.05,.5),(10.,.375)]:
        if time.perf_counter()-start>600: raise RuntimeError('Bounded runtime exceeded')
        runs.append(fresh(s,dx));write('progress.json',runs)
    c,r=runs[0],runs[-1]
    omega=2*np.pi*299792458/(oc.WAVELENGTH_UM*1e-6)
    df=lambda row:np.array(row['hf_beta_s_per_um2'])
    beta=lambda row:np.array(row['beta_per_um'])
    force=df(r)*1e12/omega
    fraction=force[1]/(force[1]-force[0]); weights=np.array([fraction,1-fraction])
    checks=[]
    for h,lo,hi in [(.1,runs[1],runs[2]),(.05,runs[3],runs[4])]:
        fd=(beta(hi)-beta(lo))/(2*h)
        second_hf=(df(hi)-df(lo))/(2*h)
        second_beta=(beta(hi)-2*beta(c)+beta(lo))/h**2
        checks.append(dict(h_um=h,fd_beta_s_per_um2=fd.tolist(),
            fd_minus_hf=(fd-df(c)).tolist(),max_error=float(max(abs(fd-df(c)))),
            beta_ss_from_hf_per_um3=second_hf.tolist(),beta_ss_from_beta_per_um3=second_beta.tolist(),
            modal_tangent_N_per_m2_W=(second_hf*1e18/omega).tolist(),
            balanced_tangent_N_per_m2_W=float(weights@second_hf*1e18/omega),
            balanced_tangent_from_beta_N_per_m2_W=float(weights@second_beta*1e18/omega)))
    tangents=[v['balanced_tangent_N_per_m2_W'] for v in checks]
    classification='unstable' if min(tangents)>0 else 'stable' if max(tangents)<0 else 'unresolved'
    vwork=[]
    for q in [np.array([.1,.3]),np.array([-.5,.5]),np.array([1.,1.])]:
        for f in force: vwork.append(abs(np.array([-f,f])@q-f*(q[1]-q[0])))
    old=json.loads((B/'sources/reference_results.json').read_text(encoding='utf-8'))
    oldc=old
    out=dict(status='completed',execution_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
        provenance='New agent analysis and real rerun of copied R2b solver, not independent eigensolver implementation',
        versions=dict(python=sys.version,numpy=np.__version__,platform=platform.platform(),executable=Path(sys.executable).name),
        source_sha256=hashes,script_sha256=sha(Path(__file__)),runs=runs,checks=checks,
        omega_rad_s=omega,force_N_per_m_W=force.tolist(),even_power_fraction=float(fraction),
        balanced_force_N_per_m_W=float(weights@force),classification=classification,
        virtual_work_max_error=float(max(vwork)),
        mesh_beta_max_difference=float(max(abs(beta(r)-beta(c)))),
        mesh_hf_max_difference=float(max(abs(df(r)-df(c)))),
        fd_error_reduction=checks[0]['max_error']/checks[1]['max_error'],
        comparison_archived=dict(force_difference=(force-old['force_per_length_per_power_N_per_m_W']).tolist(),
            tangent_difference=(np.array(tangents)-oldc['balanced_tangent_per_LP_N_per_m2W']).tolist(),
            central_beta_difference=(beta(c)-old['central_beta_per_um']).tolist()),
        wall_seconds=time.perf_counter()-start)
    write('results.json',out)
    print(json.dumps({k:out[k] for k in ['classification','force_N_per_m_W','checks','wall_seconds']}),flush=True)

if __name__=='__main__': main()
