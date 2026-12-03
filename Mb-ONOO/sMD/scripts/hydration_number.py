"""
Numero de hidratacion del ligando vs coordenada de reaccion (distancia Fe-O3),
para ONOO- (mb_pero) y ONOOH (mb_acid), sobre las replicas "arriba".

Para cada frame de cada replica calcula:
  rc          = |Fe - O3|   (con imagen minima)        (coordenada de reaccion)
  nhyd_whole  = nro de MOLECULAS de agua con algun atomo (O/H) a <= 3.45 A de
                CUALQUIER atomo del ligando
  nhyd_o3     = idem, respecto al atomo O3
                (misma definicion que 'watershell' de cpptraj, usada en el
                 analisis original de julio -> los numeros son comparables)

Despues bin-ea en 0.5 A de la RC de DOS maneras (se guardan las dos para comparar):
  pooled     : junta todos los frames de todas las replicas en cada bin
  byreplica  : promedio por replica en el bin (si tiene >=3 frames), luego
               promedio entre replicas; el SEM es entre replicas
               (metodo del analisis original de julio)

Salidas (en OUTDIR):
  raw_hydration_<sys>.csv.gz          datos por frame (replica, frame, rc, nhyd_*)
  hydration_binned_<sys>_pooled.csv
  hydration_binned_<sys>_byreplica.csv
  hydration_vs_rc_wholelig.png        comparacion ONOOH/ONOO-, whole-ligand, ambos metodos
  hydration_vs_rc_O3.png              idem para el shell de O3 solo

Uso:
  ~/miniconda3/envs/vaspenv/bin/python hydration_number.py           # ambos sistemas
  ~/miniconda3/envs/vaspenv/bin/python hydration_number.py pero      # uno solo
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

from hyd_common import (SYSTEMS, FE_SEL, WATER_O_SEL, O3_SEL, LIGAND_SEL, CUTOFF,
                        replica_trajs, RC_MIN, RC_MAX, RC_BINWIDTH, BARRIER_REGION)

OUTDIR = os.path.dirname(os.path.abspath(__file__))


def per_replica_series(top, nc, resname):
    u = mda.Universe(top, nc)
    fe = u.select_atoms(FE_SEL)
    o3 = u.select_atoms(O3_SEL.format(resname=resname))
    lig = u.select_atoms(LIGAND_SEL.format(resname=resname))
    wat = u.select_atoms("resname WAT")          # TODOS los atomos del agua (O, H1, H2)
    # id de residuo de agua por atomo, remapeado a 0..Nwat-1 para bincount
    wat_resids = wat.resindices
    _, wat_mol = np.unique(wat_resids, return_inverse=True)
    nwat_mol = wat_mol.max() + 1
    assert len(fe) == 1 and len(o3) == 1, (len(fe), len(o3))

    n = len(u.trajectory)
    rc = np.empty(n)
    nh_whole = np.empty(n, dtype=int)   # nro de MOLECULAS de agua con algun atomo <=CUTOFF del ligando
    nh_o3 = np.empty(n, dtype=int)      # idem respecto al atomo O3   (definicion cpptraj 'watershell')
    for i, ts in enumerate(u.trajectory):
        box = ts.dimensions
        rc[i] = calc_bonds(o3.positions[0], fe.positions[0], box=box)
        pw = capped_distance(lig.positions, wat.positions, max_cutoff=CUTOFF,
                             box=box, return_distances=False)
        nh_whole[i] = np.count_nonzero(np.bincount(wat_mol[pw[:, 1]], minlength=nwat_mol)) if len(pw) else 0
        po = capped_distance(o3.positions, wat.positions, max_cutoff=CUTOFF,
                             box=box, return_distances=False)
        nh_o3[i] = np.count_nonzero(np.bincount(wat_mol[po[:, 1]], minlength=nwat_mol)) if len(po) else 0
    return rc, nh_whole, nh_o3


def collect_system(sysname):
    info = SYSTEMS[sysname]
    reps = replica_trajs(sysname)
    print(f"[{sysname}] {len(reps)} replicas 'arriba'", flush=True)
    rows = []
    t0 = time.time()
    for k, (rep, nc) in enumerate(reps, 1):
        rc, nhw, nho = per_replica_series(info["top"], nc, info["resname"])
        for fr in range(len(rc)):
            rows.append((rep, fr, rc[fr], nhw[fr], nho[fr]))
        if k % 10 == 0 or k == len(reps):
            dt = time.time() - t0
            print(f"  {k}/{len(reps)}  ({dt/k:.1f} s/replica, ~{dt/k*(len(reps)-k)/60:.1f} min restantes)",
                  flush=True)
    df = pd.DataFrame(rows, columns=["replica", "frame", "rc", "nhyd_whole", "nhyd_o3"])
    raw = os.path.join(OUTDIR, f"raw_hydration_{sysname}.csv.gz")
    df.to_csv(raw, index=False)
    print(f"[{sysname}] guardado {raw}  ({len(df)} frames)", flush=True)
    return df


def bin_pooled(df, col, edges):
    centers = 0.5 * (edges[:-1] + edges[1:])
    idx = np.digitize(df["rc"].to_numpy(), edges) - 1
    vals = df[col].to_numpy()
    mean = np.full(len(centers), np.nan)
    sem = np.full(len(centers), np.nan)
    n = np.zeros(len(centers), dtype=int)
    for i in range(len(centers)):
        v = vals[idx == i]
        n[i] = len(v)
        if len(v):
            mean[i] = v.mean()
            sem[i] = v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else 0.0
    return centers, mean, sem, n


def bin_byreplica(df, col, edges, min_frames=3):
    centers = 0.5 * (edges[:-1] + edges[1:])
    mean = np.full(len(centers), np.nan)
    sem = np.full(len(centers), np.nan)
    nrep = np.zeros(len(centers), dtype=int)
    per_rep = {}
    for rep, g in df.groupby("replica"):
        idx = np.digitize(g["rc"].to_numpy(), edges) - 1
        v = g[col].to_numpy()
        means = np.full(len(centers), np.nan)
        for i in range(len(centers)):
            vi = v[idx == i]
            if len(vi) >= min_frames:
                means[i] = vi.mean()
        per_rep[rep] = means
    M = np.vstack(list(per_rep.values()))  # (n_rep, n_bins)
    for i in range(len(centers)):
        col_i = M[:, i]
        col_i = col_i[~np.isnan(col_i)]
        nrep[i] = len(col_i)
        if len(col_i):
            mean[i] = col_i.mean()
            sem[i] = col_i.std(ddof=1) / np.sqrt(len(col_i)) if len(col_i) > 1 else 0.0
    return centers, mean, sem, nrep


def main():
    which = sys.argv[1:] or list(SYSTEMS)
    edges = np.arange(RC_MIN, RC_MAX + RC_BINWIDTH, RC_BINWIDTH)

    binned = {}  # (sys, method) -> DataFrame
    for s in which:
        df = collect_system(s)
        for method, fn in (("pooled", bin_pooled), ("byreplica", bin_byreplica)):
            cW, mW, sW, nW = fn(df, "nhyd_whole", edges)
            cO, mO, sO, nO = fn(df, "nhyd_o3", edges)
            out = pd.DataFrame({
                "rc_center": cW,
                "nhyd_whole_mean": mW, "nhyd_whole_sem": sW,
                "nhyd_o3_mean": mO, "nhyd_o3_sem": sO,
                "n": nW,  # frames (pooled) o replicas (byreplica)
            })
            path = os.path.join(OUTDIR, f"hydration_binned_{s}_{method}.csv")
            out.to_csv(path, index=False)
            binned[(s, method)] = out
            print(f"  guardado {path}", flush=True)

    colors = {"pero": "tab:blue", "acid": "tab:red"}
    for shell, cmean, csem in (("wholelig", "nhyd_whole_mean", "nhyd_whole_sem"),
                               ("O3", "nhyd_o3_mean", "nhyd_o3_sem")):
        fig, axes = plt.subplots(1, 2, figsize=(9, 3.6), sharey=True)
        for ax, method in zip(axes, ("pooled", "byreplica")):
            ax.axvspan(*BARRIER_REGION, color="0.85", zorder=0)
            for s in which:
                d = binned[(s, method)]
                ax.errorbar(d["rc_center"], d[cmean], yerr=d[csem], fmt="-o", ms=3,
                            capsize=2, color=colors.get(s), label=SYSTEMS[s]["label"])
            ax.set_title(method)
            ax.set_xlabel(r"Fe$-$O3  [$\AA$]")
        axes[0].set_ylabel(f"N hidratacion ({shell})")
        axes[0].legend(frameon=False)
        fig.tight_layout()
        p = os.path.join(OUTDIR, f"hydration_vs_rc_{shell}.png")
        fig.savefig(p, dpi=300)
        print(f"guardado {p}", flush=True)


if __name__ == "__main__":
    main()
