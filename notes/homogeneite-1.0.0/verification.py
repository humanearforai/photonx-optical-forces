"""Independent reproducible check of the homogeneity obstruction. MIT license.
Run: python verification.py. Requires NumPy; no private inputs or network.
"""
from pathlib import Path
import json, sys
import numpy as np

OUT = Path(__file__).resolve().parent
edges = [(6*i+j, 6*((i+1)%6)+j) for i in range(6) for j in range(6)]
edges += [(6*i+j, 6*i+(j+1)%6) for i in range(6) for j in range(6)]
edges = np.array(edges)
B = np.zeros((72,36))
for e,(i,j) in enumerate(edges): B[e,i]=-1; B[e,j]=1
r0 = np.array([[np.cos(i*np.pi/3),np.sin(i*np.pi/3),
                np.cos(j*np.pi/3),np.sin(j*np.pi/3)]
               for i in range(6) for j in range(6)])

def energy(r):
    lengths = np.linalg.norm(B@r,axis=1)
    assert lengths.min()>0
    lap = B.T@((lengths**-2)[:,None]*B)
    eigenvalues = np.linalg.eigvalsh(lap)
    assert abs(eigenvalues[0])<1e-10 and eigenvalues[1]>0
    return float(np.sqrt(eigenvalues[1:]).sum()), eigenvalues

S, spec = energy(r0)
exact_spec = sorted(4-2*np.cos(a*np.pi/3)-2*np.cos(b*np.pi/3)
                    for a in range(6) for b in range(6))
spectral_error = float(np.max(abs(spec-exact_spec)))
assert spectral_error<1e-12
r1 = r0+0.04*np.sin(np.arange(144).reshape(36,4)*0.71)
scaling=[]
for name,r in [('regular',r0),('perturbed',r1)]:
    A,_=energy(r)
    for rho in [0.7,1.,1.3,2.]:
        U,_=energy(rho*r)
        error=abs(U-A/rho)
        assert error<1e-11
        scaling.append(dict(shape=name,rho=rho,energy=U,predicted=A/rho,error=error))
steps=[]
for h in [0.001,0.0005]:
    up,_=energy((1+h)*r0); um,_=energy((1-h)*r0)
    d1=(up-um)/(2*h);d2=(up-2*S+um)/h**2
    steps.append(dict(h=h,d1=d1,d2=d2,d1_error=abs(d1+S),d2_error=abs(d2-2*S)))
assert steps[1]['d1_error']<steps[0]['d1_error']/3.8
assert steps[1]['d2_error']<steps[0]['d2_error']/3.7
result=dict(model='conditional inverse-square graph; h_e=1; fixed equal actions',
            date='2026-12-06',vertices=36,edges=72,dimension=4,
            units='ell0=1, J*omega0=1; rho dimensionless',S0=S,
            radial_force=S,regular_gradient_norm=S/np.sqrt(72),
            unit_radial_curvature=2*S/72,spectral_error=spectral_error,
            spectrum=spec.tolist(),scaling=scaling,finite_differences=steps,
            python=sys.version,numpy=np.__version__)
(OUT/'RESULTATS.json').write_text(json.dumps(result,indent=2,ensure_ascii=False)+'\n',encoding='utf-8')

# Standalone SVG plot of the proven dimensionless law, not a trajectory.
xs=np.linspace(.5,2,150)
def curve(power):
    return ' '.join(f'{70+(x-.5)/1.5*640:.2f},{365-(x**(-power))/4*290:.2f}' for x in xs)
svg='''<svg xmlns="http://www.w3.org/2000/svg" width="800" height="450" viewBox="0 0 800 450">
<rect width="800" height="450" fill="white"/>
<g font-family="sans-serif" font-size="16" fill="#172638">
<text x="40" y="30" font-size="21">Dilatation libre : énergie décroissante, force positive</text>
<path d="M70 65 V365 H730" fill="none" stroke="#555"/>
'''
for x in [.5,1,1.5,2]:
    px=70+(x-.5)/1.5*640
    svg+=f'<text x="{px-10}" y="390">{x:g}</text>'
for y in [0,1,2,3,4]:
    py=365-y/4*290
    svg+=f'<text x="42" y="{py+5}">{y}</text><path d="M70 {py} H730" stroke="#eee"/>'
svg+=f'<polyline points="{curve(1)}" stroke="#2458a6" stroke-width="3" fill="none"/>'
svg+=f'<polyline points="{curve(2)}" stroke="#b64922" stroke-width="3" fill="none"/>'
svg+='''<text x="370" y="90" fill="#2458a6">E / A = 1 / rho</text>
<text x="370" y="120" fill="#b64922">F_rho / A = 1 / rho²</text>
<text x="320" y="420">rho : facteur d'échelle sans dimension</text>
</g></svg>'''
(OUT/'figure_homogeneite.svg').write_text(svg,encoding='utf-8')
print(json.dumps(result,indent=2))
