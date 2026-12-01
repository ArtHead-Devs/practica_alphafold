# Práctica AlphaFold: ¿hasta qué punto podemos confiar en las predicciones?

Práctica de la asignatura **Bioinformática** (Bloque 3, estructural). Análisis de la confianza de dos modelos de AlphaFold DB: mioglobina humana (`P02144`, referencia común) y p53 humana (`P04637`, proteína candidata elegida). Se usan pLDDT (confianza local por residuo) y PAE (error alineado predicho). No se predice ni se entrena nada. Todo el trabajo está en un único cuaderno de Jupyter, `ejercicios.ipynb`. El enunciado está en [`enunciado.md`](enunciado.md).

## Autores

- Pablo Cabeza Lantigua
- Fabio Nesta Arteaga Cabrera

## Contenido del cuaderno

| Fase | Tema | Qué hace |
| --- | --- | --- |
| 1 | Exploración biológica y estructural | Identifica las dos proteínas con UniProt, resume su función y sus anotaciones y formula la hipótesis (H1: p53 tiene muchos más residuos de baja confianza, en tramos largos; H2: regiones con pLDDT alto pueden tener un PAE relativo alto) |
| 2 | Obtención y procesamiento | Consulta la API de AlphaFold DB, elige el modelo de la secuencia canónica completa, descarga PDB y PAE, registra la procedencia, lee el factor B (pLDDT) con el Cα de cada residuo y pasa los controles de calidad |
| 3 | Análisis de pLDDT | Media, mediana y porcentaje por banda, perfil y el detector de tramos con pLDDT < 70 (≥ 3 residuos, con pruebas sintéticas). Se cruza con las regiones desordenadas de UniProt |
| 4 | Análisis matricial del PAE | Comprueba la matriz, dibuja los mapas con la misma escala, calcula el PAE medio dentro y entre el dominio de unión al ADN (102-292) y la región de oligomerización (325-356) de p53, y lo relaciona con el pLDDT |
| 5 | Integración | Síntesis de 200 a 300 palabras y reflexión sobre confianza estimada frente a error medido |
| Ampliación | Sensibilidad y comparación experimental | Repite el detector con umbrales de 50 a 90 (`resultados/sensibilidad-umbral.csv`) y plantea, sin ejecutarlo, cómo compararlo con una estructura de RCSB PDB |

## Resultados principales

| | Mioglobina | p53 |
| --- | --- | --- |
| Residuos | 154 | 393 |
| pLDDT medio / mediana | 97,2 / 98,1 | 75,1 / 91,6 |
| % de residuos con pLDDT < 70 | 0,65 % | 40,2 % |
| Tramos de ≥ 3 residuos con pLDDT < 70 | 0 | 4 (1-19, 26-93, 293-323, 356-393) |
| PAE medio global | 2,67 Å | 20,59 Å |

En p53, el dominio de unión al ADN y la región de oligomerización tienen un pLDDT alto y un PAE interno bajo (3,5 y 3,0 Å), pero el PAE entre ambos es de unos 20 Å.

## Estructura del repositorio

```
.
├── ejercicios.ipynb       Cuaderno con las cinco fases
├── enunciado.md           Enunciado de la práctica
├── datos/                 Respuestas de UniProt y de la API de AlphaFold, ficheros PDB y PAE y su procedencia
├── resultados/            Tablas CSV con las métricas, la procedencia y el PAE por regiones
├── figuras/               Perfiles de pLDDT, tramos detectados y mapas de PAE
├── .gitignore
├── .python-version        Versión de Python
├── LICENSE
├── README.md
├── pyproject.toml         Dependencias del proyecto
└── uv.lock                Versiones fijadas de las dependencias
```

Las descargas solo se hacen si el fichero correspondiente no existe en `datos/`, así que el cuaderno se puede ejecutar sin conexión y siempre da los mismos resultados. Los modelos son la versión 6 de AlphaFold DB, consultada el 1 de diciembre de 2026 (las URL y fechas están en `resultados/procedencia.csv`).

## Requisitos

- Python 3.12 o superior.
- [uv](https://docs.astral.sh/uv/) como gestor de entornos y dependencias.
- Conexión a internet solo si se borran los ficheros de `datos/`.
- Dependencias, definidas en `pyproject.toml`: `biopython`, `matplotlib`, `numpy`, `pandas` y `requests`. Para el cuaderno también se usan `ipykernel`, `nbconvert` y `nbformat`, en el grupo de desarrollo.

## Instalación y ejecución

1. Clona el repositorio y entra en la carpeta.
2. Instala las dependencias:

   ```bash
   uv sync
   ```

3. Abre `ejercicios.ipynb` en VS Code o en Jupyter, selecciona el kernel del entorno `.venv` y ejecuta las celdas en orden. También puede ejecutarse entero desde la terminal:

   ```bash
   uv run jupyter nbconvert --to notebook --execute --inplace ejercicios.ipynb
   ```

## Decisiones y notas

- **Proteína candidata.** Se eligió p53 porque combina un dominio central muy bien predicho con regiones largas desordenadas, lo que da un contraste claro con la mioglobina.
- **Un pLDDT por residuo.** El factor B de los modelos de AlphaFold guarda el pLDDT. Se toma una vez por residuo con el átomo Cα.
- **Detector.** El umbral es estricto (`< 70`, así que 70 exacto no cuenta como bajo) y un salto en la numeración corta la racha.
- **PAE.** No se simetriza. Las regiones A y B se definen con anotaciones de UniProt, no con el mapa.
- **Límites.** El modelo es un monómero y la confianza que da AlphaFold no es una medida de error frente a una estructura experimental.
