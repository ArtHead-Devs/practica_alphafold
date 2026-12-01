CELDAS = [
("md", """
# ¿Hasta qué punto podemos confiar en AlphaFold?

Análisis de dos modelos de AlphaFold DB: **mioglobina humana** (`P02144`, referencia) y **p53 humana** (`P04637`, proteína elegida). Se estudian dos indicadores de confianza del modelo:

- **pLDDT**: confianza local de cada residuo (0-100).
- **PAE**: error esperado (en Å) entre pares de residuos.

Son estimaciones del modelo, no errores medidos contra una estructura experimental. Enunciado: [`enunciado.md`](enunciado.md).
"""),
("code", """
import json
from datetime import date
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import requests
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1

DATOS, FIGURAS, RESULTADOS = Path("datos"), Path("figuras"), Path("resultados")
for carpeta in (DATOS, FIGURAS, RESULTADOS):
    carpeta.mkdir(exist_ok=True)

PROTEINAS = {"P02144": "Mioglobina", "P04637": "p53"}


def descargar(nombre, url):
    \"\"\"Descarga la URL a datos/ si no existe (comprobando el código HTTP) y guarda su procedencia.\"\"\"
    ruta = DATOS / nombre
    if not ruta.exists():
        r = requests.get(url, timeout=60)
        assert r.status_code == 200, f"{url} -> HTTP {r.status_code}"
        ruta.write_bytes(r.content)
        info = {"url": url, "fecha_acceso": date.today().isoformat(), "http": r.status_code}
        (DATOS / f"{nombre}.procedencia.json").write_text(json.dumps(info, indent=1))
    return ruta
"""),
("md", """
## Fase 1. Exploración biológica

Datos básicos de UniProt de las dos proteínas.
"""),
("code", """
uniprot = {}
for acc in PROTEINAS:
    ruta = descargar(f"uniprot-{acc}.json", f"https://rest.uniprot.org/uniprotkb/{acc}.json")
    uniprot[acc] = json.loads(ruta.read_text(encoding="utf-8"))

pd.DataFrame([{
    "UniProt": acc,
    "Nombre": u["proteinDescription"]["recommendedName"]["fullName"]["value"],
    "Organismo": u["organism"]["scientificName"],
    "Longitud (aa)": u["sequence"]["length"],
} for acc, u in uniprot.items()])
"""),
("code", """
# Anotaciones de UniProt que usaremos después
for acc, u in uniprot.items():
    print(PROTEINAS[acc])
    for f in u["features"]:
        if f["type"] in ("DNA binding", "Binding site") or f.get("description") in ("Disordered", "Oligomerization"):
            print("  ", f["type"], f["location"]["start"]["value"], "-", f["location"]["end"]["value"], f.get("description", ""))
"""),
("md", """
- **Mioglobina:** almacena oxígeno en el músculo. Es una proteína globular compacta con un grupo hemo.
- **p53:** supresor tumoral. Tiene un dominio central de unión al ADN (102-292), una región de oligomerización (325-356) y varias regiones desordenadas.

En el visor de AlphaFold DB se espera la mioglobina casi toda en azul (confianza alta) y p53 con un núcleo azul y extremos y conectores en naranja o amarillo.

**Hipótesis**

- **H1:** el porcentaje de residuos con pLDDT < 70 es mucho mayor en p53 que en la mioglobina, y en p53 se agrupan en tramos largos. *Indicador: pLDDT.*
- **H2:** en p53, dos regiones con pLDDT alto pueden tener un PAE alto entre ellas. *Indicador: PAE.*
"""),
("md", """
## Fase 2. Obtención y procesamiento de los datos

Se consulta la API de AlphaFold DB, se elige el modelo de la secuencia completa y se descargan el PDB y el PAE del mismo registro.
"""),
("code", """
modelos, rutas = {}, {}
for acc in PROTEINAS:
    ruta = descargar(f"api-{acc}.json", f"https://alphafold.ebi.ac.uk/api/prediction/{acc}")
    secuencia = uniprot[acc]["sequence"]["value"]
    # Modelo de la secuencia canónica completa
    completos = [m for m in json.loads(ruta.read_text()) if m["sequence"] == secuencia]
    assert len(completos) == 1
    m = modelos[acc] = completos[0]
    base = f"{m['modelEntityId']}_v{m['latestVersion']}"
    rutas[acc] = {"pdb": descargar(f"{base}.pdb", m["pdbUrl"]), "pae": descargar(f"{base}_pae.json", m["paeDocUrl"])}

pd.DataFrame([{
    "Proteína": PROTEINAS[acc], "Modelo": m["modelEntityId"], "Versión": m["latestVersion"],
    "Gen": m["gene"], "Organismo": m["organismScientificName"], "Residuos": m["sequenceEnd"],
} for acc, m in modelos.items()])
"""),
("code", """
# Procedencia: URL, fecha de acceso y código HTTP de cada fichero
procedencia = pd.DataFrame([
    {"fichero": p.name.removesuffix(".procedencia.json"), **json.loads(p.read_text())}
    for p in sorted(DATOS.glob("*.procedencia.json"))
])
procedencia.to_csv(RESULTADOS / "procedencia.csv", index=False)
procedencia
"""),
("md", """
En un PDB cada línea `ATOM` tiene: nombre del átomo (cols. 13-16), residuo (18-20), cadena (22), número de residuo (23-26), coordenadas x, y, z (31-54) y **factor B** (61-66). En los modelos de AlphaFold el factor B guarda el **pLDDT**. Todos los átomos de un residuo tienen el mismo valor, así que se toma **una vez por residuo con el átomo Cα**.
"""),
("code", """
lineas = rutas["P04637"]["pdb"].read_text().splitlines()
print("\\n".join([l for l in lineas if l.startswith("ATOM")][:6]))
"""),
("code", """
parser = PDBParser(QUIET=True)
tablas = {}
for acc in PROTEINAS:
    cadena = next(parser.get_structure("m", rutas[acc]["pdb"]).get_chains())
    tablas[acc] = pd.DataFrame([{
        "posicion": r.id[1], "residuo": r.get_resname(),
        "x": r["CA"].coord[0], "y": r["CA"].coord[1], "z": r["CA"].coord[2],
        "plddt": r["CA"].get_bfactor(),
    } for r in cadena])
    tablas[acc].to_csv(RESULTADOS / f"tabla-{acc}.csv", index=False)

tablas["P04637"].head()
"""),
("md", "**Controles de calidad:** sin posiciones duplicadas, pLDDT entre 0 y 100, y secuencia igual a la de UniProt (cobertura completa)."),
("code", """
controles = []
for acc, df in tablas.items():
    secuencia = "".join(seq1(r) for r in df["residuo"])
    assert not df["posicion"].duplicated().any()
    assert df["plddt"].between(0, 100).all()
    assert secuencia == uniprot[acc]["sequence"]["value"]
    controles.append({"Proteína": PROTEINAS[acc], "Filas": len(df), "Posiciones duplicadas": 0,
                      "pLDDT mín": df["plddt"].min(), "pLDDT máx": df["plddt"].max(), "Secuencia = UniProt": True})
pd.DataFrame(controles)
"""),
("md", """
## Fase 3. Análisis de pLDDT

Bandas de confianza: muy baja (< 50), baja (50-70), confiable (70-90) y muy alta (≥ 90). Se usan porcentajes porque las proteínas tienen distinta longitud.
"""),
("code", """
filas = {}
for acc, df in tablas.items():
    p = df["plddt"]
    filas[PROTEINAS[acc]] = {
        "Residuos": len(p), "Media": p.mean(), "Mediana": p.median(),
        "% muy baja (<50)": 100 * (p < 50).mean(),
        "% baja (50-70)": 100 * ((p >= 50) & (p < 70)).mean(),
        "% confiable (70-90)": 100 * ((p >= 70) & (p < 90)).mean(),
        "% muy alta (>=90)": 100 * (p >= 90).mean(),
        "% pLDDT < 70": 100 * (p < 70).mean(),
    }
metricas = pd.DataFrame(filas).T.round(2)
metricas.to_csv(RESULTADOS / "metricas-plddt.csv")
metricas
"""),
("code", """
fig, ejes = plt.subplots(2, 1, figsize=(10, 6), sharey=True)
for eje, (acc, df) in zip(ejes, tablas.items()):
    eje.plot(df["posicion"], df["plddt"], color="black", lw=1)
    for umbral in (50, 70, 90):
        eje.axhline(umbral, ls="--", lw=1, label=f"pLDDT = {umbral}")
    eje.set_title(f"{PROTEINAS[acc]} ({acc})")
    eje.set_ylabel("pLDDT")
    eje.set_xlim(1, len(df))
ejes[0].legend(loc="lower right", ncol=3, fontsize=8)
ejes[1].set_xlabel("Posición del residuo")
fig.tight_layout()
fig.savefig(FIGURAS / "perfil-plddt.png", dpi=150)
plt.show()
"""),
("md", """
### Detector de tramos de baja confianza

Devuelve los intervalos `(inicio, fin)` de **3 o más residuos consecutivos con pLDDT < 70**. La racha termina si aparece un valor ≥ 70 o si hay un salto en la numeración. La racha que llega al final de la secuencia también cuenta.
"""),
("code", """
def tramos_baja_confianza(posiciones, plddt, umbral=70, minimo=3):
    tramos = []
    inicio = fin = None
    for pos, valor in zip(posiciones, plddt):
        if valor < umbral and inicio is not None and pos == fin + 1:
            fin = pos  # la racha continúa
        else:
            if inicio is not None and fin - inicio + 1 >= minimo:
                tramos.append((inicio, fin))  # la racha termina
            inicio, fin = (pos, pos) if valor < umbral else (None, None)
    if inicio is not None and fin - inicio + 1 >= minimo:  # racha al final de la secuencia
        tramos.append((inicio, fin))
    return tramos
"""),
("code", """
# Prueba 1: racha normal (1-3), racha de solo 2 (no cuenta), valor 70 (no es bajo),
# salto de numeración entre 12 y 14 y racha terminal (14-16)
pos = [1, 2, 3, 4, 5, 6, 7, 8, 10, 11, 12, 14, 15, 16]
val = [60, 65, 69, 80, 50, 60, 90, 70, 40, 40, 40, 30, 30, 30]
assert tramos_baja_confianza(pos, val) == [(1, 3), (10, 12), (14, 16)]

# Prueba 2: sin ningún intervalo válido
assert tramos_baja_confianza([1, 2, 3, 4, 5, 6], [60, 60, 90, 70, 70, 95]) == []
print("Pruebas correctas")
"""),
("code", """
tramos = {acc: tramos_baja_confianza(df["posicion"], df["plddt"]) for acc, df in tablas.items()}
for acc, t in tramos.items():
    mas_largo = max(t, key=lambda x: x[1] - x[0], default=None)
    print(PROTEINAS[acc], "- tramos:", t, "- más largo:", mas_largo)

# Comparación con las regiones desordenadas de UniProt (p53)
desordenadas = [(f["location"]["start"]["value"], f["location"]["end"]["value"])
                for f in uniprot["P04637"]["features"] if f.get("description") == "Disordered"]
print("Desordenadas en UniProt (p53):", desordenadas)

fig, eje = plt.subplots(figsize=(10, 3))
df = tablas["P04637"]
eje.plot(df["posicion"], df["plddt"], color="black", lw=1)
for inicio, fin in tramos["P04637"]:
    eje.axvspan(inicio, fin, color="orange", alpha=0.4)
for inicio, fin in desordenadas:
    eje.hlines(3, inicio, fin, color="purple", lw=5)
eje.set_title("p53: tramos detectados (naranja) y regiones desordenadas de UniProt (morado)")
eje.set_xlabel("Posición del residuo")
eje.set_ylabel("pLDDT")
fig.tight_layout()
fig.savefig(FIGURAS / "tramos-baja-confianza.png", dpi=150)
plt.show()
"""),
("md", """
**Resultados**

| | Mioglobina | p53 |
| --- | --- | --- |
| Media / mediana | 97,2 / 98,1 | 75,1 / 91,6 |
| % con pLDDT < 70 | 0,65 % | 40,2 % |
| Tramos detectados | ninguno | 4: 1-19, 26-93, 293-323, 356-393 |
| Tramo más largo | - | 26-93 (68 residuos) |

- **¿La media refleja la distribución?** En la mioglobina sí. En p53 no: la media (75,1) parece «confiable», pero la mediana es 91,6 y hay dos grupos, un núcleo muy fiable (52,7 % de residuos ≥ 90) y regiones muy poco fiables (29,8 % < 50). Casi ningún residuo está en el valor medio.
- **¿Coinciden lo visual y lo computacional?** Sí. Los tramos detectados coinciden con los extremos y conectores en naranja del visor, y 113 de sus 156 residuos caen en regiones que UniProt marca como desordenadas.
- **¿Por qué no son posiciones homólogas?** El residuo 50 de p53 y el 50 de la mioglobina son aminoácidos de dos proteínas sin relación y con numeraciones independientes. Solo se pueden comparar porcentajes y perfiles, no posiciones.
- **H1 se sostiene.**
"""),
("md", """
## Fase 4. Análisis del PAE

`PAE[i, j]` es el error esperado en la posición del residuo *j* si se alinea el modelo sobre el residuo *i*. **No es simétrica** y no se simetriza.
"""),
("code", """
pae = {}
for acc in PROTEINAS:
    contenido = json.loads(rutas[acc]["pae"].read_text())
    pae[acc] = np.array(contenido[0]["predicted_aligned_error"], dtype=float)
    n = len(tablas[acc])
    assert pae[acc].shape == (n, n)          # cuadrada y de la longitud del modelo
    assert np.isfinite(pae[acc]).all()       # valores finitos
    assert (pae[acc] >= 0).all()             # no negativos
    print(f"{PROTEINAS[acc]}: matriz {pae[acc].shape}, PAE medio {pae[acc].mean():.2f} Å")
"""),
("code", """
vmax = max(m.max() for m in pae.values())  # misma escala de color en los dos mapas
fig, ejes = plt.subplots(1, 2, figsize=(12, 5))
for eje, (acc, matriz) in zip(ejes, pae.items()):
    imagen = eje.imshow(matriz, cmap="viridis_r", vmin=0, vmax=vmax)
    eje.set_title(PROTEINAS[acc])
    eje.set_xlabel("Residuo evaluado (posición)")
    eje.set_ylabel("Residuo alineado (posición)")
fig.colorbar(imagen, ax=ejes, label="PAE (Å)", shrink=0.8)
fig.savefig(FIGURAS / "mapas-pae.png", dpi=150, bbox_inches="tight")
plt.show()
"""),
("md", """
### Análisis regional en p53

Dos regiones que no se solapan, tomadas de UniProt:

- **A:** dominio de unión al ADN (102-292).
- **B:** región de oligomerización (325-356).
"""),
("code", """
A, B = (102, 292), (325, 356)
P = pae["P04637"]
plddt = tablas["P04637"]["plddt"].to_numpy()


def bloque(filas, columnas):
    \"\"\"Submatriz del PAE (las posiciones empiezan en 1, los índices en 0).\"\"\"
    return P[filas[0] - 1:filas[1], columnas[0] - 1:columnas[1]]


def sin_diagonal(m):
    return m[~np.eye(len(m), dtype=bool)].mean()


regional = pd.DataFrame({
    "Comparación": ["Dentro de A", "Dentro de B", "A → B", "B → A"],
    "PAE medio (Å)": [sin_diagonal(bloque(A, A)), sin_diagonal(bloque(B, B)),
                      bloque(A, B).mean(), bloque(B, A).mean()],
}).round(2)
regional.to_csv(RESULTADOS / "pae-regiones.csv", index=False)
print(f"pLDDT medio: A = {plddt[A[0]-1:A[1]].mean():.1f}, B = {plddt[B[0]-1:B[1]].mean():.1f}")
regional
"""),
("md", """
- **Dentro de cada región** el PAE es bajo (3,5 y 3,0 Å) y el pLDDT alto (95,5 y 90,9): están bien predichas.
- **Entre las regiones** el PAE es de unos 20 Å, unas seis veces mayor: el modelo no sabe cómo se colocan una respecto a la otra. Las dos direcciones dan valores parecidos (20,1 y 20,9) pero no iguales.
- **Relación con pLDDT:** sí, regiones con pLDDT alto pueden tener una posición relativa incierta (A y B son el ejemplo). El pLDDT solo mira cada residuo por separado y el PAE aporta esa información. **H2 se sostiene.**
- **Límite:** es un modelo monomérico. Un PAE alto puede significar que el modelo no sabe o que esas regiones son realmente flexibles, y el PAE no distingue entre ambas cosas.
"""),
("md", "## Fase 5. Conclusión"),
("code", """
CONCLUSION = (
    "La hipótesis H1 se sostiene. La mioglobina, una proteína globular compacta, tiene un pLDDT medio de 97,2 y "
    "solo 1 residuo de 154 (0,65 %) por debajo de 70. En p53, en cambio, el 40,2 % de los residuos está por debajo "
    "de 70 y se agrupa en cuatro tramos (1-19, 26-93, 293-323 y 356-393), el más largo de 68 residuos. De los 158 "
    "residuos de baja confianza, 156 están dentro de esos tramos, y la mayoría coincide con regiones que UniProt "
    "anota como desordenadas. La media de p53 (75,1) engaña: la mediana es 91,6 y la distribución es bimodal, con un "
    "núcleo muy fiable y regiones muy poco fiables. El PAE aporta algo que el pLDDT no da. El dominio de unión al ADN "
    "(pLDDT medio 95,5) y la región de oligomerización (90,9) están bien predichos por separado, con un PAE interno de "
    "3,5 y 3,0 Å, pero el PAE entre ellos ronda los 20 Å: su disposición relativa es incierta aunque la confianza "
    "local sea alta, así que H2 también se sostiene. Los límites son claros. El modelo es un monómero y no "
    "representa el tetrámero ni la unión al ADN. Solo se han comparado dos proteínas, y los umbrales (70 y tres "
    "residuos) son convenciones. Un pLDDT bajo indica que el modelo no está seguro, no que la región esté "
    "desordenada con certeza. Además, comparar números de posición entre proteínas distintas no es comparar "
    "posiciones homólogas."
)
print(len(CONCLUSION.split()), "palabras")
assert 200 <= len(CONCLUSION.split()) <= 300
_ = (RESULTADOS / "conclusion.txt").write_text(CONCLUSION + "\\n", encoding="utf-8")
"""),
("md", """
**Confianza estimada frente a error medido.** pLDDT y PAE son estimaciones del propio modelo: aquí no se ha comparado ningún modelo con una estructura experimental. Un error medido sale de superponer el modelo con una estructura de cristalografía, RMN o crio-EM y calcular distancias entre residuos equivalentes, y depende de las condiciones experimentales y del estado de oligomerización. Por eso un pLDDT alto no garantiza que la estructura sea correcta, y uno bajo no demuestra desorden: puede ser una región que solo se pliega con una pareja, como en p53. La confianza sirve para decidir qué partes del modelo tomar con cautela, pero no sustituye a la validación experimental.
"""),
]
