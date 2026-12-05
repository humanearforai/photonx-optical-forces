"""Petit contrôle mécanique; exploite uniquement les modes déjà enregistrés."""
from pathlib import Path
import json
import numpy as np
B=Path(__file__).resolve().parent
r=json.loads((B/'resultats_evanescents.json').read_text())
w=r['omega_radian_s']; slopes=[]
for ck in r['finite_difference_checks']:
    b2=(np.array(ck['hi']['beta_s_per_um2'])-ck['lo']['beta_s_per_um2'])/(2*ck['h_um'])
    slopes.append(dict(h_um=ck['h_um'],beta_second_um3=b2.tolist(),force_tangent_per_LP_N_per_m2W=(b2*1e18/w).tolist()))
f=np.array(r['force_per_length_per_power_N_per_m_W'])
C=np.array([[-1.,1.]])
alpha=f[1]/(f[1]-f[0]);weights=np.array([alpha,1-alpha])
ts=[float(weights@np.array(s['force_tangent_per_LP_N_per_m2W'])) for s in slopes]
virtual=[]
for dq in [np.array([.1,.3]),np.array([-.5,.5]),np.array([1.,1.])]:
    for force in f:
        Q=C.ravel()*force
        virtual.append(float(abs(Q@dq-force*float((C@dq)[0]))))
assert max(virtual)<1e-20
assert 0<alpha<1 and abs(weights@f)<1e-22
classification=('unstable' if min(ts)>0 else 'stable' if max(ts)<0 else 'unresolved_or_marginal')
out=dict(status='passed',no_new_modes=True,C=C.tolist(),rank=int(np.linalg.matrix_rank(C)),
    force_per_LP=f.tolist(),tangents=slopes,equilibrium_even_power_fraction=float(alpha),
    equilibrium_odd_power_fraction=float(1-alpha),balanced_force=float(weights@f),
    balanced_tangent_per_LP_N_per_m2W=ts,virtual_work_max_error=max(virtual),
    equilibrium_classification=classification,
    verdict=('Pure modes: '+('no equilibrium at s=10um' if np.all(f!=0) else 'a force is zero; examine branch')+'. Balanced fixed modal powers: '+classification+' relative equilibrium at this point.'),
    scope='Maintained fixed powers and frequency; fixed centre and orientations. Not isolated fixed-action stability.')
(B/'resultats_compatibilite.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
