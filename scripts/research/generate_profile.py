#!/usr/bin/env python3
"""Generate the explicitly synthetic, isothermal pressure-maximum fixture.
Uses only the Python standard library. This is not a disk structure solution.
"""
import csv
import math
from pathlib import Path


def generate(path):
    with Path(path).open("w") as stream:
        stream.write("# SYNTHETIC isothermal log-pressure parabola; P maximum 10 au\n")
        stream.write("# No Belmondo data; Gaussian vertical structure, T=100 K, H=0.3 au\n")
        writer = csv.writer(stream)
        writer.writerow(["r_au", "T_K", "rho_gcc", "ur_cms", "H_au", "Bz_G", "Br_G", "Sigma_gcm2", "P_dyn_cm2"])
        for i in range(161):
            r = 4 * (5.25 ** (i / 160))
            rho = 1e-11 * math.exp(-math.log(r / 10)**2)
            writer.writerow([r, 100, rho, -10, 0.3, 0, 0, math.sqrt(2*math.pi)*rho*0.3*1.495978707e13, rho*1.380649e-16*100/(2.3*1.67262192369e-24)])


if __name__ == "__main__":
    generate(Path(__file__).resolve().parents[2] / "configs/research/synthetic_disk.csv")
