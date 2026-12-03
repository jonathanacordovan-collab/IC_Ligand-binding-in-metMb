"""
Configuracion compartida para el re-analisis de hidratacion / RDF con MDAnalysis.

Reemplaza la seccion CONFIG de los scripts originales (hydration_number.py /
rdf_by_region.py), que asumian una estructura de carpetas onooh/ onoo/ y nombres
de atomos/residuos que NO son los de este sistema.

Nombres reales (verificados con la topologia):
  - hemo         : resname HEW, resid 154   -> Fe = "resname HEW and name FE"
  - ligando      : resid 155
                     ONOO-  (mb_pero)  resname PER  (atomos O1 N1 O2 O3)
                     ONOOH  (mb_acid)  resname PEH  (atomos O1 N1 O2 O3 H1)
  - O de la RC   : name O3   (el oxigeno que se pega al Fe; NO O1)
  - aguas        : resname WAT and name O

Replicas: solo las clasificadas "arriba" en
  mb_pero/analisis_hidratacion/00_seleccion_replicas/*_clasificacion.dat
  (243 para ONOO-, 161 para ONOOH), igual que el analisis original de julio.
"""

import os

SMD_ROOT = "/media/andresa/Expansion/Seagate/proj_Mb_ligandos/sMD"
CLS_DIR = f"{SMD_ROOT}/mb_pero/analisis_hidratacion/00_seleccion_replicas"

CUTOFF = 3.45          # A, primer minimo de la RDF O3-Ow en bulk (ONOO-)
FE_SEL = "resname HEW and name FE"
WATER_O_SEL = "resname WAT and name O"
O3_SEL = "resname {resname} and name O3"
LIGAND_SEL = "resname {resname}"

SYSTEMS = {
    "pero": {
        "label": "ONOO-",
        "top": f"{SMD_ROOT}/mb_pero/mb_pero.prmtop",
        "root": f"{SMD_ROOT}/mb_pero",
        "cls": f"{CLS_DIR}/onoo_anion_clasificacion.dat",
        "resname": "PER",
    },
    "acid": {
        "label": "ONOOH",
        "top": f"{SMD_ROOT}/mb_acid/mb_acid.prmtop",
        "root": f"{SMD_ROOT}/mb_acid",
        "cls": f"{CLS_DIR}/onooh_neutro_clasificacion.dat",
        "resname": "PEH",
    },
}


def replica_trajs(sysname, klass="arriba"):
    """Lista de (nombre_replica, ruta_nc) para las replicas de la clase pedida."""
    info = SYSTEMS[sysname]
    out = []
    with open(info["cls"]) as fh:
        for ln in fh:
            if ln.startswith("#") or not ln.strip():
                continue
            p = ln.split()
            if len(p) < 5:
                continue
            rep, origin, cl = p[0], p[1], p[4]
            if cl != klass:
                continue
            nc = os.path.join(info["root"], origin, f"{rep}.nc")
            if not os.path.exists(nc):
                raise FileNotFoundError(nc)
            out.append((rep, nc))
    return out


# bins de la coordenada de reaccion (distancia Fe-O3), en A
RC_MIN, RC_MAX, RC_BINWIDTH = 4.0, 12.5, 0.5
BARRIER_REGION = (5.0, 5.5)

# regiones para la RDF (sobre la distancia Fe-O3), en A
RDF_REGIONS = {
    "bulk": (10.0, 12.0),
    "bulk_wide": (8.0, 12.0),
    "barrier": (5.0, 6.0),
}
RDF_RMAX = 10.0
RDF_BINWIDTH = 0.1
