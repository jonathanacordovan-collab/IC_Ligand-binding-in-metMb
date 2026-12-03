"""
RDF O3(ligando)-O(agua) por region de la coordenada de reaccion (distancia Fe-O3),
para ONOO- (mb_pero) y ONOOH (mb_acid), sobre las replicas "arriba".

Regiones (sobre Fe-O3):  bulk 10-12 A,  bulk_wide 8-12 A,  barrier 5-6 A.

Para cada sistema/region acumula el histograma de distancias O3-Ow sobre todos
los frames (de todas las replicas) cuya distancia Fe-O3 cae en la region, y lo
normaliza a g(r) con la densidad media de agua de esos frames:
    g(r) = hist(r) / (Nframes * rho * Vcascaron(r)),   rho = <N_Ow> / <V_caja>

Salidas (en OUTDIR):
  rdf_<sys>_<region>.csv        columnas r, g_r
  rdf_<region>.png              overlay ONOOH (linea) vs ONOO- (punteada)

Uso:
  ~/miniconda3/envs/vaspenv/bin/python rdf_by_region.py           # ambos sistemas
  ~/miniconda3/envs/vaspenv/bin/python rdf_by_region.py pero
"""

import os
import sys
import time
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import MDAnalysis as mda
from MDAnalysis.lib.distances import capped_distance, calc_bonds
from MDAnalysis.lib.mdamath import box_volume

from hyd_common import (SYSTEMS, FE_SEL, WATER_O_SEL, O3_SEL, replica_trajs,
                        RDF_REGIONS, RDF_RMAX, RDF_BINWIDTH)

OUTDIR = os.path.dirname(os.path.abspath(__file__))
EDGES = np.arange(0.0, RDF_RMAX + RDF_BINWIDTH, RDF_BINWIDTH)
CENTERS = 0.5 * (EDGES[:-1] + EDGES[1:])
SHELL_VOL = (4.0 / 3.0) * np.pi * (EDGES[1:] ** 3 - EDGES[:-1] ** 3)


def accumulate(sysname):
    info = SYSTEMS[sysname]
    reps = replica_trajs(sysname)
    print(f"[{sysname}] {len(reps)} replicas 'arriba'", flush=True)

    acc = {reg: {"hist": np.zeros(len(CENTERS)), "nframes": 0, "rho_sum": 0.0}
           for reg in RDF_REGIONS}
    t0 = time.time()
    for k, (rep, nc) in enumerate(reps, 1):
        u = mda.Universe(info["top"], nc)
        fe = u.select_atoms(FE_SEL)
        o3 = u.select_atoms(O3_SEL.format(resname=info["resname"]))
        wat = u.select_atoms(WATER_O_SEL)
        nwat = len(wat)
        for ts in u.trajectory:
            box = ts.dimensions
            d = calc_bonds(o3.positions[0], fe.positions[0], box=box)
            for reg, (lo, hi) in RDF_REGIONS.items():
                if not (lo <= d <= hi):
                    continue
                dist = capped_distance(o3.positions, wat.positions,
                                       max_cutoff=RDF_RMAX, box=box,
                                       return_distances=True)[1]
                h, _ = np.histogram(dist, bins=EDGES)
                vol = box_volume(box)  # volumen real de la celda (octaedro truncado)
                acc[reg]["hist"] += h
                acc[reg]["nframes"] += 1
                acc[reg]["rho_sum"] += nwat / vol
        if k % 10 == 0 or k == len(reps):
            dt = time.time() - t0
            counts = {r: acc[r]["nframes"] for r in acc}
            print(f"  {k}/{len(reps)}  frames/region={counts}  "
                  f"(~{dt/k*(len(reps)-k)/60:.1f} min restantes)", flush=True)
    return acc


def finalize(acc):
    out = {}
    for reg, a in acc.items():
        nf = a["nframes"]
        if nf == 0:
            print(f"  WARNING region '{reg}': 0 frames", flush=True)
            continue
        rho = a["rho_sum"] / nf
        g = a["hist"] / (nf * rho * SHELL_VOL)
        out[reg] = g
    return out


def main():
    which = sys.argv[1:] or list(SYSTEMS)
    gofr = {}
    for s in which:
        acc = accumulate(s)
        g = finalize(acc)
        for reg, gr in g.items():
            df = pd.DataFrame({"r": CENTERS, "g_r": gr})
            p = os.path.join(OUTDIR, f"rdf_{s}_{reg}.csv")
            df.to_csv(p, index=False)
            gofr[(s, reg)] = gr
            print(f"  guardado {p}", flush=True)

    styles = {"pero": (":", "tab:blue"), "acid": ("-", "tab:red")}
    for reg in RDF_REGIONS:
        fig, ax = plt.subplots(figsize=(4.2, 3.3))
        for s in which:
            if (s, reg) not in gofr:
                continue
            ls, c = styles[s]
            ax.plot(CENTERS, gofr[(s, reg)], ls, color=c, label=SYSTEMS[s]["label"])
        ax.set_xlabel(r"r  (O3$-$O$_W$)  [$\AA$]")
        ax.set_ylabel("g(r)")
        ax.set_xlim(1.5, 6.0)
        ax.set_title(reg)
        ax.legend(frameon=False)
        fig.tight_layout()
        p = os.path.join(OUTDIR, f"rdf_{reg}.png")
        fig.savefig(p, dpi=300)
        print(f"guardado {p}", flush=True)


if __name__ == "__main__":
    main()
