#!/usr/bin/env python3
"""Synthetic local gas profile: T100=20 K, Sigma100=1 g/cm2, M*=Msun.
T~r^-1/2, Sigma~r^-1; H=c_T/Omega, Gaussian vertical density. No data fit.
"""
import csv,math
from pathlib import Path
root=Path(__file__).resolve().parents[2]
with (root/'configs/research/irradiated_disk.csv').open('w') as f:
    f.write('# SYNTHETIC irradiated hydrostatic profile; not Oph163131 observations\n')
    w=csv.writer(f);w.writerow(['r_au','T_K','rho_gcc','ur_cms','H_au','Bz_G','Br_G','Sigma_gcm2','P_dyn_cm2'])
    for i in range(101):
        r=50+float(i);T=20*(r/100)**-.5;sigma=(r/100)**-1
        cs2=1.380649e-16*T/(2.3*1.67262192369e-24)
        omega=math.sqrt(1.3271244e26/(r*1.495978707e13)**3)
        H=math.sqrt(cs2)/omega;rho=sigma/(math.sqrt(2*math.pi)*H)
        w.writerow([r,T,rho,0,H/1.495978707e13,0,0,sigma,rho*cs2])
