from pathlib import Path
import numpy as np,json
B=Path(__file__).resolve().parent
A=np.array([[0,1,0],[1,0,0],[0,0,0.]])
D=np.array([[0,0,0],[0,0,1],[0,1,0.]])
V=np.column_stack(([.5,1/np.sqrt(2),.5],[1/np.sqrt(2),0,-1/np.sqrt(2)],[.5,-1/np.sqrt(2),.5]))
assert np.max(abs(V.T@V-np.eye(3)))<1e-15
assert np.max(abs(V.T@(A+D)@V-np.diag([np.sqrt(2),0,-np.sqrt(2)])))<1e-15
minus=V.T@(A-D)@V/np.sqrt(2);plus=V.T@(A+D)@V/np.sqrt(2)
assert abs(minus[0,1]-1/np.sqrt(2))<1e-15
assert abs(minus[2,1]+1/np.sqrt(2))<1e-15
# Unitless phase parameter only, not a simulated trajectory nor chosen physical g.
errors=[]
for phase in [0,.3,1.1,2.,np.pi]:
 a=V@np.array([np.exp(-1j*phase),1,0])/np.sqrt(2)
 qm=-np.vdot(a,(A-D)@a).real/np.sqrt(2)
 qp=-np.vdot(a,(A+D)@a).real/np.sqrt(2)
 errors += [abs(qm+np.cos(phase)/np.sqrt(2)),abs(qp+.5)]
J=np.array([[1,-1/np.sqrt(2),-1/(3*np.sqrt(2))],[1,0,np.sqrt(2)/3],[1,1/np.sqrt(2),-1/(3*np.sqrt(2))]])
mass=J.T@J
assert np.max(abs(mass-np.diag([3,1,1/3])))<1e-15
C=np.array([[-1,1,0],[0,-1,1.]])
assert np.max(abs(C@np.ones(3)))==0
assert max(errors)<1e-15
out=dict(status='passed',no_trajectory=True,minus_matrix_per_gprime=minus.tolist(),plus_matrix_per_gprime=plus.tolist(),mass_matrix_per_m=mass.tolist(),force_formula_max_error=max(errors),rank_C=int(np.linalg.matrix_rank(C)))
(B/'verification.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out))
