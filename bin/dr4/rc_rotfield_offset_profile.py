"""Profile of the rotation-field fit (--gaia dr4 --inner cf) over a FIXED CF offset d_cf (km/s), Powell ML from two starts
(2026-12-19). Usage: PYTHONPATH=src python bin/dr4/rc_rotfield_offset_profile.py <d_cf>
"""
import sys, numpy as np
sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__file__),'..')); import fit_rotation_field as F
from scipy.optimize import minimize
d0=float(sys.argv[1]); data=F.load_data('dr4','cf'); pb=F.Problem(data,F.Field('cylindrical'),1)
f=lambda q: -pb.lnpost(np.r_[q,d0])
best=None
for s in ([4.5,6.4,11.6,8.5,3.6,0.,40,104.4,232.8],[1.7,7.3,10.3,8.8,3.6,0.,43.6,104.1,232.8]):
    r=minimize(f,np.array(s,float),method='Powell',options=dict(maxiter=20000,xtol=1e-4,ftol=1e-6))
    if best is None or r.fun<best.fun: best=r
vl,ring,_=pb.model(np.r_[best.x,d0]); res=(data['pm_v']-ring)/data['pm_e']
print(f"d_cf {d0:+.2f}: lnpost {-best.fun:.2f} incl {best.x[6]:.2f} v30 {best.x[0]:.2f} v90 {best.x[1]:.2f} v200 {best.x[2]:.2f} chi2PM {np.sum(res**2):.1f} CFpulls {np.round(res[data['pm_src']==2],1)}")
