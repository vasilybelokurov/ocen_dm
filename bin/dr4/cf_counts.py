"""Source counts vs radius: Gaia DR4 crowded-field (SIF) vs standard (AGIS) solutions in omega Cen.

Writes plots/cf_counts.png and prints a ring table. CF quality = cf_dr4.quality_mask; standard quality = Q_DR4.
"New" CF stars have no standard-solution source (any quality) within 0.15 arcsec."""
import sys, numpy as np
from astropy.table import Table
from scipy.spatial import cKDTree
sys.path.insert(0, str(__import__('pathlib').Path(__file__).parent))
from dr4_rings import quality
from ocen_dm.kinematics.cf_dr4 import quality_mask, tangent_xy
a=Table.read('data/raw/gaia_dr4/ocen_dr4_agis.fits'); a=a[np.asarray(a['r_deg'],float)<0.26]
c=Table.read('data/raw/gaia_dr4/ocen_cf_src.fits')
ra=np.asarray(a['r_deg'],float)*3600; rc=np.asarray(c['r_deg'],float)*3600
spur=np.char.lower(np.asarray(c['is_spurious']).astype(str))=='true'
dup=np.asarray(c['astrometric_duplicate_source_id']); cfall=~spur&((dup==-9999)|(dup==0))
cfq=quality_mask(c); aq=quality(a,'dr4')
ga=np.asarray(a['phot_g_mean_mag'],float)
xa,ya=tangent_xy(np.asarray(a['ra'],float),np.asarray(a['dec'],float))
xc,yc=tangent_xy(np.asarray(c['ra'],float),np.asarray(c['dec'],float))
d,_=cKDTree(np.c_[xa,ya]).query(np.c_[xc,yc]); 
print('units check median nn',np.median(d))
new = d>0.15
print('ref epochs', set(np.unique(a['ref_epoch'])), set(np.unique(c['ref_epoch'])))
gc=np.asarray(c['phot_g_mean_mag'],float)
edges=[0,30,60,120,180,240,300,380,460,600,750,900]
print(f"{'ring':>9} {'std_all':>8} {'std_Q':>7} {'CF_all':>7} {'CF_Q':>7} {'CFQ_new':>8} {'CF_Q/std_Q':>10} {'(std_Q+new)/std_Q':>17}  area-dens std_Q CF_Q [/arcmin2]")
rows=[]
for lo,hi in zip(edges[:-1],edges[1:]):
    ka=(ra>=lo)&(ra<hi); kc=(rc>=lo)&(rc<hi)
    n=[ka.sum(), (ka&aq).sum(), (kc&cfall).sum(), (kc&cfq).sum(), (kc&cfq&new).sum()]
    A=np.pi*(hi**2-lo**2)/3600
    rows.append((lo,hi,*n))
    print(f"{lo:4d}-{hi:<4d} {n[0]:8d} {n[1]:7d} {n[2]:7d} {n[3]:7d} {n[4]:8d} {n[3]/max(n[1],1):10.1f} {(n[1]+n[4])/max(n[1],1):17.1f}  {n[1]/A:8.1f} {n[3]/A:8.1f}")
tot=np.sum(np.array(rows)[:,2:],0); print('total',tot)
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
R = np.array(rows, float); rm = 0.5 * (R[:, 0] + R[:, 1]); A = np.pi * (R[:, 1] ** 2 - R[:, 0] ** 2) / 3600
fig, ax = plt.subplots(1, 2, figsize=(11, 4.3))
for j, lab, c_, ls in [(2, "standard, all with PM", "0.45", "--"), (3, "standard, Q_DR4", "k", "-"),
                      (4, "CF, all", "tab:red", "--"), (5, "CF, quality", "tab:red", "-"), (6, "CF quality, new (no standard match)", "tab:purple", ":")]:
    ax[0].plot(rm, R[:, j] / A, ls, color=c_, marker="o", ms=3, label=lab)
ax[0].set_yscale("log"); ax[0].set_xlabel("R [arcsec]"); ax[0].set_ylabel("sources per arcmin$^2$"); ax[0].legend(fontsize=8)
ax[0].set_title("source density with proper motions")
ax[1].plot(rm, (R[:, 3] + R[:, 6]) / np.maximum(R[:, 3], 1), "o-", color="k", ms=3, label="(standard Q + new CF quality) / standard Q")
ax[1].plot(rm, R[:, 5] / np.maximum(R[:, 3], 1), "s--", color="tab:red", ms=3, label="CF quality / standard Q")
ax[1].set_yscale("log"); ax[1].axhline(1, color="0.5", lw=0.6); ax[1].set_xlabel("R [arcsec]"); ax[1].set_ylabel("ratio")
ax[1].legend(fontsize=8); ax[1].set_title("gain over the standard solution")
fig.tight_layout(); fig.savefig("plots/cf_counts.png", dpi=130)
