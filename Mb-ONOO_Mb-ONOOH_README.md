# Mb-peroxynitrite

Repositorio minimalista para reproducir las simulaciones y figuras del sistema
**mioglobina ferrica + peroxinitrito** (ONOO-/ONOOH, His64 "HID") del paper:

> "A mechanistic view of ligand binding in ferric myoglobin: the role of
> ligand acid-base effects and distal site interactions" -- Cordova, Messias
> et al. (Inorg. Chem.)

Solo la parte de peroxinitrito (de los 3 ligandos del paper: H2S/HS-, ONOOH/ONOO-,
HOOH). No incluye nada de H64A/H64L (mutantes) ni de His64-HIP: el paper usa
HID exclusivamente.

## Estructura

```
Mb-ONOO/          ligando ONOO- (anion), residuo PER
├── MD/           topologia + rst7 inicial + cadena de inputs .mdin + restraint.RST
├── sMD/          steered MD (Jarzynski): topologia + replica inicial + analisis final
│   ├── analysis/
│   └── scripts/  scripts de referencia (RDF / numero de hidratacion)
└── QM_MM/
    ├── NEB/      archivos para empezar la corrida + grafico final (alto spin)
    └── MBIS/     cargas atomicas finales + archivo combinado

Mb-ONOOH/         ligando ONOOH (neutro/protonado), residuo PEH
├── MD/
├── sMD/
│   └── analysis/
└── QM_MM/
    ├── NEB/
    └── MBIS/
```

Convencion de nombres de archivo del dataset original: `mb_pero`/`PER` = ONOO-,
`mb_acid`/`PEH` = ONOOH.

## MD

`prmtop` + `rst7` inicial (estructura de partida, antes de minimizar) + la
cadena completa de inputs AMBER (`.mdin`) + `restraint.RST` (DISANG,
referenciado por todos los `.mdin`).

Protocolo real, confirmado con los parametros `tempi`/`temp0`/`irest` de cada
`.mdin`: `opt` (minimizacion) -> `termalizacionrampaCA` -> `tconstante` ->
`tconstante2` -> `tconstante3` -> `tconstante4` (rampa de calentamiento NVT,
60K -> 300K en 5 etapas, `restraintmask` sobre CA/backbone) -> `pcte`
(equilibracion NPT a 300K, restart con velocidades) -> produccion
(`produccion_400ns.mdin` en ONOO-, `produccion_200ns.mdin` en ONOOH).

**Decision flagged (confirmada por el usuario):** en el dataset original de
ONOOH (`mb_acid/DM`) habia DOS protocolos de equilibracion no triviales: la
cadena de arriba (`tconstante*`) y una cadena alternativa `eq1.in`...`eq6.in`
(NPT, liberacion gradual de restraints) cuya corrida de produccion asociada
(`mb_acid_2.rst7`) estaba vacia (0 bytes, corrida incompleta/fallida). Se
incluyo solo la cadena `tconstante*`.

Nota: los archivos `term1.mdin`...`term5.mdin` del dataset original NO son
inputs validos (contienen texto de un log de energia/progreso, no un namelist
`&cntrl`) -- se excluyeron.

## sMD

Sin carpetas por ventana/replica. En la raiz de `sMD/`: `prmtop` + **una sola**
estructura inicial (`prod1.rst7`, la replica #1, representativa -- cada una de
las ~243/~161 replicas parte de un snapshot de produccion distinto, `prodN.rst7`,
confirmado en el script de submission original: `pmemd.cuda -c prod$i.rst7 -r
jar$i.rst7 ...`; para correr mas replicas hay que extraer mas snapshots de
`MD/` o de una produccion mas larga) + `.mdin` (produccion/Jarzynski) + `.rst`
(`jar.rst`, archivo DISANG de la coordenada de reaccion Fe-ligando).

`analysis/` (carpeta plana, sin subcarpetas):
- `delG.out` -- datos del perfil de energia libre Jarzynski+FD vs. coordenada
  de reaccion (Fig. 2a/c). No se incluye el `.png` ya renderizado.
- `works_hist_-1.png` -- distribucion de trabajo acumulado (Fig. S2).
- Solo en `Mb-ONOO/sMD/analysis/`: `rdf_bulk.png` + `rdf_barrier.png` +
  `rdf_{pero,acid}_{bulk,barrier}.dat` -- RDF O3-agua en bulk y en la
  barrera, **ambos ligandos** (Fig. S3); por eso vive solo del lado de
  ONOO- y no se duplica en `Mb-ONOOH/`.

**Nota (gap conocido, no reconstruido a pedido del usuario):** en una version
anterior de este repo minimizado tambien estaban incluidos `delG.png`, la
figura de numero de hidratacion vs. coordenada de reaccion (Fig. 2d,
`hydration_vs_rc_O3.png` + `hydration_binned_{pero,acid}_pooled.dat`), los
snapshots estructurales (`snap_acid5.png`/`snap_pero5.png`, paneles de
Fig. 2) y el ejemplo de la replica jar217 (Fig. S4b: `jar217_interaccion_His64.png`
+ `jar217_rc_Fe-O3.dat` + `jar217_His64ND1-O2.dat`, citado en el dataset
original con los numeros 54% His64 / 35% Lys45 / 11% agua). Estos archivos
se perdieron de este repo durante su construccion (no por una decision de
contenido) y, a pedido del usuario, no se volvieron a copiar en esta
version. Los datos originales estan intactos en el dataset completo si se
necesitan mas adelante.

**Excluido explicitamente** (habia mas analisis disponible en el dataset
original, pero sin confirmacion de que este en el paper -- ante la duda se
saco en vez de adivinar):
- `works.png` (trabajo acumulado de cada trayectoria superpuesto -- no es
  una "distribucion", a diferencia de `works_hist_-1.png`).
- `hydration_vs_rc_wholelig.png` (definicion alternativa de la coordenada,
  no la usada en el resto del paper).
- `rdf_bulk_wide.png` (ventana de bulk mas ancha, variante de chequeo).
- `figure_desolvation_full.png` (figura compuesta: no se pudo confirmar si
  se regenero despues de la correccion de MDAnalysis o si es una version
  vieja con los paneles RDF/hidratacion desactualizados).
- Los 9 pngs `ONOOH_ONOO-_promedio_*` (summary/top_contacts/top_hbonds/
  comparaciones de contactos y H-bonds, ventana Fe-O 5-8 A, promediado por
  trayectoria). Es un analisis real y correctamente hecho (ver
  `analisis_hidratacion/08_contactos_promedio_5-8/` en el dataset original
  si se necesita), pero **no se encontro ninguna referencia textual que
  confirme cual de los 9 paneles -- si alguno -- es el que aparece como
  Fig. S4**, a diferencia del ejemplo jar217 (que si esta citado). Se
  prefirio no adivinar cual.
- `SSA.out`/`SSA.png` (chequeo de stiff-spring approximation),
  `analyze.py`/scripts de extraccion, `MANIFEST.txt`, y todos los datos
  crudos por replica/frame (`resjar*.dat`, csvs `*_detailed.csv`,
  `dat_crudo/`) y la version piloto (`piloto_previo_18-17_replicas/`).

Si alguno de los items excluidos SI aparece en el paper, avisar para
reincorporarlo.

`scripts/` (solo del lado de ONOO-) -- los 3 scripts de MDAnalysis (version
corregida) usados para el analisis de RDF e hidratacion: `hyd_common.py`
(config/selecciones compartidas), `hydration_number.py`, `rdf_by_region.py`.
Generaron `rdf_bulk.png`/`rdf_barrier.png`/`rdf_*.dat` (incluidos arriba) y,
metodologicamente, tambien la figura de hidratacion (Fig. 2d, no incluida en
este repo por el gap mencionado arriba). **No corren tal cual estan**:
`hyd_common.py` tiene hardcodeado
`SMD_ROOT = "/media/andresa/Expansion/Seagate/proj_Mb_ligandos/sMD"` (una ruta
de otro disco) y dependen de las trayectorias crudas por replica y de los
archivos de clasificacion de `00_seleccion_replicas/`, ninguno incluido en
este repo minimizado. Se incluyen solo como referencia de la metodologia
(selecciones de atomos, cutoff de RDF, etc.), no para re-ejecutar sin mas.

## QM_MM

Por cada ligando, carpeta `NEB/` con solo lo necesario para *empezar* la
corrida de Nudged Elastic Band (20 imagenes, ORCA 6.0, alto spin/sextete
S=5/2 -- el que realmente corrio) + el archivo del grafico final de energia:
- `mb_per.ORCAFF.prms` / `mb_peh.ORCAFF.prms` -- campo de fuerza QM/MM.
- `mb_per_neb_reactant.pdb` / `mb_peh_neb_reactant.pdb` -- estructura de
  partida.
- `mb_per_neb.inp` / `mb_peh_neb.inp` -- input de ORCA (`* pdbfile <carga>
  6 ...`).
- `mb_per_neb.final.interp` / `mb_peh_neb.final.interp` -- datos del perfil
  de energia vs. coordenada de reaccion. ONOO-: barrera 28.67 kcal/mol,
  coincide con Tabla 2 (28.7).

**Discrepancia numerica flagged, no resuelta:** la barrera de ONOOH en
`mb_peh_neb.final.interp` da ~12.5 kcal/mol, mientras que la Tabla 2 del
paper reporta **10.1 kcal/mol**. La diferencia (~2.4 kcal/mol) no se
investigo mas a fondo -- si hay una version mas reciente/corregida de este
calculo en algun otro lugar, avisar.

**Nota (gap conocido, no reconstruido a pedido del usuario):** en una
version anterior de este repo tambien estaban incluidas, por ligando, las
carpetas de "adiabatic mapping" (scan relajado de la coordenada Fe-O, usado
solo para generar la estructura inicial del NEB) y los datos de bajo spin
(doblete S=1/2, usado solo como chequeo de que el estado fundamental es el
alto spin). Se perdieron durante la construccion de este repo (no por una
decision de contenido) y no se volvieron a reconstruir en esta version. El
dataset completo original los tiene intactos.

**Flagged, no resuelto:** no se encontro un `.inp` de bajo spin archivado
por separado (ni para ONOO- ni para ONOOH) -- el unico `.inp` presente en el
dataset original es el de alto spin. Correr bajo spin requiere el mismo
`.inp` con la multiplicidad cambiada de 6 a 2 en la linea `* pdbfile <carga>
<mult> ...`; esto no esta verificado contra lo que realmente se corrio, solo
inferido.

**MBIS/** (Fig. S6, cargas atomicas MBIS a lo largo de la coordenada de
reaccion): recortado a solo los valores de carga finales (ya extraidos, uno
por atomo, 20 puntos = 20 imagenes del NEB) y el archivo final combinado:
- ONOO-: `plot_Fe.dat`, `plot_O_ONOO.dat`, `plot_O_H2O.dat` (valores de carga,
  Fe / O del ligando / O del agua) + `cargas_mbis_todas` (archivo final
  combinado, formato Grace/xmgrace, los 3 juntos -- es la fuente de la
  figura).
- ONOOH: `plot_Fe.dat`, `plot_O_ONOOH.dat` (valores de carga) + `plot_O.dat`
  (archivo final combinado, mismo formato Grace -- **a pesar del nombre**,
  este es el equivalente a `cargas_mbis_todas` de ONOO-, no una serie de
  cargas de un solo atomo; incluye ahi mismo la curva del agua, que para
  ONOOH no existe como archivo `.dat` suelto).

Se excluyo todo lo demas: los 20 `mbis_N/` por imagen (`.out` + `.xyz`
crudos del calculo MBIS de ORCA, el grueso de los ~130 MB originales),
`cargas_N.dat` (bloque "MBIS ANALYSIS" crudo por imagen, todos los atomos),
`Fe.dat`/`O_ONOO.dat`/`O_H2O.dat` (paso intermedio de extraccion, antes del
recorte a 2 columnas de `plot_*.dat`), `cargas_mbis.bash` (script de
extraccion), `extraer_fragmentos.py`/`cargas_fragmentos.dat` (otro analisis,
no confirmado como figura del paper), y `distancias_reactivas_*` (no es
MBIS, es la distancia Fe-ligando). La carpeta `plots/` (render final .png/.svg
combinando ambos ligandos) tambien se excluyo -- no se pidio explicitamente;
si se quiere, avisar para reincorporarla.

**No incluido / no encontrado:** no se encontro un script de parametrizacion
(tleap/RESP) que coincida con los `.ORCAFF.prms` realmente usados en los
calculos finales. Se probo con
`proj_Mb_ligandos/QM-MM/mb_acid/ORCA/2/{PER.prm,PEH.prm}` pero su contenido
difiere casi por completo de los `.prms` que efectivamente estan incluidos
aqui -- es probablemente una parametrizacion anterior/abandonada. Los
`.ORCAFF.prms` necesarios para re-correr SI estan incluidos (uno por
ligando), pero no la receta de como se generaron originalmente. Si existe
ese script en otro lado, avisar para incorporarlo.
