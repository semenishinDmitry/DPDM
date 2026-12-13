#!/usr/bin/env python3
"""Headless plots from saved research bundles; no rerunning scientific models.
Usage: python scripts/research/plot.py results/my_experiment
"""
import argparse
import csv
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def plot(directory):
    directory = Path(directory)
    metadata = json.loads((directory / "metadata.json").read_text())
    if json.loads((directory / "summary.json").read_text())["status"] != "success":
        raise ValueError("cannot plot a failed experiment")
    with (directory / "diagnostics.csv").open() as stream:
        rows = [{k: float(v) for k, v in row.items()} for row in csv.DictReader(stream)]
    kind = metadata["module"]
    fig, ax = plt.subplots(figsize=(7, 4.5), constrained_layout=True)
    if kind == "traps":
        for a in sorted({r["a_cm"] for r in rows}):
            selected = [r for r in rows if r["a_cm"] == a and r["stable"]]
            ax.plot([r["field_G"] for r in selected], [r["r_au"] for r in selected], "o-", label=f"a = {a:g} cm")
        with (directory / "capture.csv").open() as stream:
            captures = [{k: float(v) for k, v in row.items()} for row in csv.DictReader(stream)]
        fields = sorted({r["field_G"] for r in captures})
        ax.set_xlim(min(fields)-0.1, max(fields)+0.3)
        for field in fields:
            if not any(r["field_G"] == field and r["stable"] for r in rows):
                ax.text(field, 0.08, "No stable\nroots", transform=ax.get_xaxis_transform(), ha="center")
        ax.set_xticks(fields)
        ax.set(xlabel="Prescribed B at 1 au [G]", ylabel="Stable drift equilibrium [au]", title="Synthetic dead-zone edge; signed magnetic stress")
    elif kind == "settling":
        all_rows = rows
        reference_size = sorted({r["a_cm"] for r in rows})[1]
        rows = [r for r in rows if r["gas_density_factor"] == 1 and r["a_cm"] == reference_size]
        x = [r["alpha_diffusion"] for r in rows]
        for size in sorted({r["a_cm"] for r in all_rows}):
            low = [r for r in all_rows if r["a_cm"] == size and r["gas_density_factor"] == 0.5]
            high = [r for r in all_rows if r["a_cm"] == size and r["gas_density_factor"] == 2]
            ax.fill_between(x, [r["H_exact_au"] for r in low], [r["H_exact_au"] for r in high], alpha=0.12, label=f"a={size:g} cm; gas ×0.5–2")
        for key, label in [("H_exact_au", "Zero-flux quadrature"), ("H_fv_au", "Finite volume")]:
            ax.plot(x, [r[key] for r in rows], "o-", label=label)
        ax.errorbar(x, [r["H_sde_au"] for r in rows], yerr=[1.96*r["sde_sigma_au"] for r in rows], fmt="s", label="SDE; approximate 95% sampling interval")
        ax.axhline(0.5, color="black", linestyle="--", label="Oph 163131 inferred upper limit")
        ax.annotate("allowed below limit", (x[0], 0.5), xytext=(x[0], 0.3), arrowprops={"arrowstyle": "<-"})
        ax.set(xscale="log", xlabel="Dust diffusivity parameter αD", ylabel="Geometric RMS dust height [au]", title="100 au; comparison to published model-inferred height")
    elif kind == "coagulation":
        for fraction in sorted({r["magnetic_fraction"] for r in rows}):
            selected = [r for r in rows if r["magnetic_fraction"] == fraction]
            ax.plot([r["time_s"] for r in selected], [r["mean_mass_g"] for r in selected], label=f"Magnetic volume fraction {fraction:g}")
        ax.set(xlabel="Time [s]", ylabel="Mean resolved grain mass [g]", yscale="log", title="Locked head-to-tail focusing; prescribed encounter speed")
    elif kind == "snapshots":
        for group, size in enumerate(sorted({r["a_cm"] for r in rows})):
            ids = sorted({r["particle"] for r in rows if r["a_cm"] == size})
            for order, particle in enumerate(ids[::max(1, len(ids)//8)]):
                selected = [r for r in rows if r["particle"] == particle and r["active"]]
                ax.plot([r["time_s"] for r in selected], [r["x_cm"] for r in selected], alpha=0.7, linewidth=0.8, color=f"C{group}", linestyle=["-", "--", ":"][group], label=f"a={size:g} cm" if order == 0 else None)
        ax.legend(fontsize=8)
        ax.set(xlabel="Time [s]", ylabel="Cartesian x [cm]", title="Prescribed evolving gas snapshots; dust trajectories")
        import numpy as np
        fig2, density_ax = plt.subplots(figsize=(7, 4.5), constrained_layout=True)
        bins = np.linspace(min(r["x_cm"] for r in rows), max(r["x_cm"] for r in rows), 26)
        for time in (min(r["time_s"] for r in rows), max(r["time_s"] for r in rows)):
            selected = [r for r in rows if r["time_s"] == time and r["active"]]
            mass, edges = np.histogram([r["x_cm"] for r in selected], bins=bins, weights=[r["weight_g"] for r in selected])
            density_ax.stairs(mass / np.diff(edges), edges, label=f"t={time:g} s")
        density_ax.set(xlabel="Cartesian x [cm]", ylabel="Dust line density [g cm⁻¹]", title="Weighted particle histogram; no transverse area assumed")
        density_ax.legend()
        fig2.savefig(directory / "figures" / "line_density.png", dpi=180)
        plt.close(fig2)
    elif kind == "feedback":
        time = [r["time_s"] for r in rows]
        ax.plot(time, [r["B_rms_G"] for r in rows], label="Population → chemistry → Ohmic diffusion")
        ax.plot(time, [r["B_fixed_rms_G"] for r in rows], "--", label="Frozen initial chemistry")
        ax.set(xlabel="Time [s]", ylabel="RMS transverse magnetic field [G]", title="Periodic 1D Ohmic response; prescribed gas")
        fig2, axes = plt.subplots(2, 1, sharex=True, figsize=(7, 6), constrained_layout=True)
        axes[0].plot(time, [r["electron_cm3"] for r in rows])
        axes[0].set(ylabel="Electron density [cm⁻³]")
        axes[1].plot(time, [r["eta_O_cm2_s"] for r in rows])
        axes[1].set(xlabel="Time [s]", ylabel="Ohmic diffusivity [cm² s⁻¹]")
        fig2.savefig(directory / "figures" / "chemistry.png", dpi=180)
        plt.close(fig2)
    if kind != "snapshots":
        ax.legend(fontsize=8)
    ax.grid(alpha=0.2)
    fig.savefig(directory / "figures" / "overview.png", dpi=180)
    fig.savefig(directory / "figures" / "overview.pdf")
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory")
    plot(parser.parse_args().directory)
