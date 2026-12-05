"""Shared R2 scalar weak-guidance spectral modes and paraxial BPM.

Units: micrometres, inverse micrometres, refractive index (dimensionless).
Power-normalized scalar envelope: integral |field|^2 dx dy = 1.
No Maxwell vector fields, back-reflection, fabrication loss or detector model.
"""
from dataclasses import dataclass
import math, time
import numpy as np

WAVELENGTH_UM=.635
DELTA_N=.0015

def silica_index(wavelength_um=WAVELENGTH_UM):
    """Malitson fused-silica Sellmeier; wavelength in micrometres."""
    w2=float(wavelength_um)**2
    return math.sqrt(1+sum(B*w2/(w2-C*C) for B,C in
        [(0.6961663,0.0684043),(0.4079426,0.1162414),(0.8974794,9.896161)]))

@dataclass
class Grid:
    width_um: float=128.
    dx_um: float=.5
    def __post_init__(self):
        self.n=int(round(self.width_um/self.dx_um))
        if self.n%2:self.n+=1
        self.width_um=self.n*self.dx_um
        self.x=(np.arange(self.n)-self.n/2)*self.dx_um
        self.X,self.Y=np.meshgrid(self.x,self.x,indexing='xy')
        k=2*np.pi*np.fft.fftfreq(self.n,d=self.dx_um)
        self.KX,self.KY=np.meshgrid(k,k,indexing='xy')
        self.K2=self.KX**2+self.KY**2
        self.cell_area=self.dx_um**2
    def power(self,field):return np.sum(np.abs(field)**2,axis=(-2,-1))*self.cell_area
    def normalize(self,field):
        f=np.asarray(field,dtype=np.complex128)
        p=self.power(f)
        if np.any(p<=0):raise ValueError('Cannot normalize zero field')
        return f/np.sqrt(p)[...,None,None]
    def overlap(self,a,b):return np.sum(np.conj(a)*b,axis=(-2,-1))*self.cell_area

def index_profile(grid,centers=((0.,0.),),diameters_um=(6.,),delta_n=DELTA_N,wavelength_um=WAVELENGTH_UM):
    """Gaussian INDEX contrast exp(-4*r^2/d^2), d is its 1/e diameter.

    Contrasts add when two written profiles overlap; this is an explicit
    material hypothesis, not an experimentally established fabrication law.
    """
    if np.isscalar(diameters_um):diameters_um=[diameters_um]*len(centers)
    if len(diameters_um)!=len(centers):raise ValueError('One diameter per guide')
    n=np.full((grid.n,grid.n),silica_index(wavelength_um))
    for (cx,cy),d in zip(centers,diameters_um):
        n+=delta_n*np.exp(-4*((grid.X-cx)**2+(grid.Y-cy)**2)/float(d)**2)
    return n

def potential(grid,nmap,wavelength_um=WAVELENGTH_UM):
    n0=silica_index(wavelength_um); k0=2*np.pi/wavelength_um; beta0=k0*n0
    return k0*k0*(np.asarray(nmap)**2-n0*n0)/(2*beta0),beta0

def apply_operator(grid,fields,V,beta0):
    return np.fft.ifft2(-grid.K2*np.fft.fft2(fields,axes=(-2,-1)),axes=(-2,-1))/(2*beta0)+V*fields

def orthonormalize(grid,fields):
    flat=fields.reshape(len(fields),-1)
    gram=(flat.conj()@flat.T)*grid.cell_area
    vals,vec=np.linalg.eigh(gram)
    if vals.min()<1e-24:raise ValueError('Linearly dependent initial modes')
    inv=(vec*(1/np.sqrt(vals)))@vec.conj().T
    return (inv.T@flat).reshape(fields.shape)

def rayleigh_ritz(grid,fields,V,beta0):
    fields=orthonormalize(grid,fields)
    A=apply_operator(grid,fields,V,beta0)
    F=fields.reshape(len(fields),-1); AF=A.reshape(len(fields),-1)
    small=(F.conj()@AF.T)*grid.cell_area
    eps,vec=np.linalg.eigh((small+small.conj().T)/2)
    order=np.argsort(eps)[::-1];eps=eps[order];vec=vec[:,order]
    fields=(vec.T@F).reshape(fields.shape)
    A=(vec.T@AF).reshape(fields.shape)
    residual=np.sqrt(grid.power(A-eps[:,None,None]*fields))
    return eps,fields,residual

def solve_modes(grid,nmap,nmodes=1,wavelength_um=WAVELENGTH_UM,initial=None,
                residual_tolerance=2e-8,schedule=((50.,150),(15.,150),(4.,150)),
                refine_iterations=120):
    """Largest eigenvalues of scalar transverse A by imaginary time + Ritz.

    Returns modes (nmodes,ny,nx), eps_um_inverse, beta_um_inverse, neff,
    residual_um_inverse, power, iterations, history, converged, wall_seconds.
    Residual is evaluated with unsplit spectral A (not the step propagator).
    Final preconditioned-residual Ritz refinement removes splitting bias.
    Positive eps identifies a bound mode above the uniform-cladding continuum.
    FFT domain is periodic; adequate domain and mesh must be demonstrated.
    """
    start=time.perf_counter();V,beta0=potential(grid,nmap,wavelength_um)
    if initial is None:
        bump=np.sqrt(np.maximum(V,0))+1e-20
        basis=[bump,bump*grid.X,bump*grid.Y,bump*(grid.X**2-grid.Y**2)]
        if nmodes>len(basis):raise ValueError('Provide initial basis for >4 modes')
        fields=np.asarray(basis[:nmodes],dtype=complex)
    else:
        fields=np.asarray(initial,dtype=complex)
        if fields.ndim==2:fields=fields[None]
        if len(fields)!=nmodes:raise ValueError('initial must have nmodes fields')
    fields=orthonormalize(grid,fields);history=[];iterations=0
    for dt,max_iter in schedule:
        half=np.exp((V-V.max())*dt/2)
        diffract=np.exp(-grid.K2*dt/(2*beta0))
        previous_res=float('inf')
        for it in range(max_iter):
            fields*=half
            fields=np.fft.ifft2(np.fft.fft2(fields,axes=(-2,-1))*diffract,axes=(-2,-1))
            fields*=half;iterations+=1
            if (it+1)%5==0:fields=orthonormalize(grid,fields)
            if (it+1)%25==0 or it+1==max_iter:
                eps,fields,res=rayleigh_ritz(grid,fields,V,beta0)
                history.append({'dt_um':dt,'iterations':iterations,'eps':eps.tolist(),'residual':res.tolist()})
                if max(res)<residual_tolerance:break
                if it>=49 and abs(max(res)-previous_res)<1e-3*max(res):break
                previous_res=max(res)
        if max(res)<residual_tolerance:break
    # Rayleigh-Ritz over the current modes and preconditioned residuals.
    # It uses the actual spectral operator, unlike the split imaginary step.
    preconditioner=1/(grid.K2/(2*beta0)+max(float(V.max()),.002))
    for it in range(refine_iterations):
        eps,fields,res=rayleigh_ritz(grid,fields,V,beta0)
        if max(res)<residual_tolerance:break
        A=apply_operator(grid,fields,V,beta0)
        R=A-eps[:,None,None]*fields
        R=np.fft.ifft2(np.fft.fft2(R,axes=(-2,-1))*preconditioner,axes=(-2,-1))
        F=fields.reshape(nmodes,-1);RF=R.reshape(nmodes,-1)
        projections=(F.conj()@RF.T)*grid.cell_area
        RF-=projections.T@F
        scales=np.sqrt(np.sum(np.abs(RF)**2,axis=1)*grid.cell_area)
        active=scales>1e-15
        if not np.any(active):break
        combined=np.concatenate([F,RF[active]/scales[active,None]],axis=0)
        gram=(combined.conj()@combined.T)*grid.cell_area
        gv,gvec=np.linalg.eigh((gram+gram.conj().T)/2)
        keep=gv>1e-9
        basis=((gvec[:,keep]/np.sqrt(gv[keep])).T@combined).reshape((-1,grid.n,grid.n))
        _,basis,_=rayleigh_ritz(grid,basis,V,beta0)
        fields=basis[:nmodes];iterations+=1
        if (it+1)%10==0:history.append({'method':'preconditioned_residual_Ritz','iterations':iterations,'residual':res.tolist()})
    eps,fields,res=rayleigh_ritz(grid,fields,V,beta0)
    beta=np.sqrt(beta0**2+2*beta0*eps)
    # Deterministic phase: largest-magnitude pixel is real-positive.
    for j,f in enumerate(fields):
        phase=np.angle(f.flat[np.argmax(np.abs(f))]);fields[j]*=np.exp(-1j*phase)
    return {'modes':fields,'eps_um_inverse':eps,'beta_um_inverse':beta,
            'neff':beta/(2*np.pi/wavelength_um),'residual_um_inverse':res,
            'power':grid.power(fields),'iterations':iterations,'history':history,
            'converged':bool(np.max(res)<residual_tolerance),
            'wall_seconds':time.perf_counter()-start,'beta0_um_inverse':beta0}

def absorber_alpha(grid,width_um=16.,alpha_max_per_um=.02):
    """Quartic edge sponge, amplitude attenuation exp(-alpha*dz)."""
    if width_um<=0:return np.zeros_like(grid.X)
    edge=grid.width_um/2-width_um
    ax=np.clip((np.abs(grid.X)-edge)/width_um,0,1)**4
    ay=np.clip((np.abs(grid.Y)-edge)/width_um,0,1)**4
    return alpha_max_per_um*(ax+ay)

def bpm(grid,field,index_at_z,length_um,dz_um=10.,wavelength_um=WAVELENGTH_UM,
        absorber_width_um=16.,absorber_alpha_per_um=.02,log_every=100,callback=None):
    """Second-order split-step scalar paraxial propagation, z midpoint index.

    index_at_z may be a fixed 2D index array or callable(z_um)->index array.
    field may be (ny,nx) or a batch (...,ny,nx). No automatic normalization.
    Output field retains its global cladding-removed phase. Radiation exits via
    the edge sponge; absorber loss is measured separately from modal mismatch.
    No backward wave exists in this equation: reflection cannot be evaluated.
    """
    start=time.perf_counter();field=np.array(field,dtype=complex,copy=True)
    nsteps=max(1,int(math.ceil(length_um/dz_um)));dz=length_um/nsteps
    _,beta0=potential(grid,np.full_like(grid.X,silica_index(wavelength_um)),wavelength_um)
    diffraction=np.exp(-1j*grid.K2*dz/(2*beta0))
    alpha=absorber_alpha(grid,absorber_width_um,absorber_alpha_per_um)
    damping=np.exp(-alpha*dz/2)
    dynamic=callable(index_at_z)
    if not dynamic:
        V,_=potential(grid,index_at_z,wavelength_um);half=np.exp(1j*V*dz/2)*damping
    initial_power=grid.power(field);absorbed=np.zeros_like(initial_power);log=[]
    for j in range(nsteps):
        zmid=(j+.5)*dz
        if dynamic:
            V,_=potential(grid,index_at_z(zmid),wavelength_um);half=np.exp(1j*V*dz/2)*damping
        before=grid.power(field)
        field*=half
        field=np.fft.ifft2(np.fft.fft2(field,axes=(-2,-1))*diffraction,axes=(-2,-1))
        field*=half
        after=grid.power(field);absorbed+=before-after
        if (j+1)%log_every==0 or j+1==nsteps:
            log.append({'z_um':(j+1)*dz,'power':np.asarray(after).tolist()})
            if callback is not None:callback((j+1)*dz,field)
    return {'field':field,'initial_power':initial_power,'final_power':grid.power(field),
            'absorbed_power':absorbed,'power_log':log,'steps':nsteps,'dz_um':dz,
            'wall_seconds':time.perf_counter()-start}

def mode_summary(result):
    """JSON-ready mode metadata, without large field arrays."""
    return {k:(v.tolist() if isinstance(v,np.ndarray) else v)
            for k,v in result.items() if k!='modes'}
