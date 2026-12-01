# ¿Hasta qué punto podemos confiar en AlphaFold?

Enunciado original: <https://mltechdrawer.github.io/BIO/Bloque3_Bioinformatica_Estructural/alphafold/>

Bioinformática, Grado en Ciencia e Ingeniería de Datos (4.º). 120 minutos, parejas o grupos pequeños.

## Objetivo

Análisis reproducible de dos modelos publicados en AlphaFold DB (no se entrena ni se predice nada), usando pLDDT (confianza local por residuo) y PAE (error alineado predicho).

## Proteínas

- Referencia común: mioglobina humana, UniProt `P02144`.
- Elegida: p53 humana, UniProt `P04637` (alternativas: hemoglobina beta `P68871`, calmodulina 1 `P0DP23`).

## Fases

1. **Exploración biológica y estructural.** Identificador, organismo, longitud, función y una característica relevante de ambas proteínas. Hipótesis contrastable sobre sus perfiles de confianza y el indicador que la contrasta.
2. **Obtención y procesamiento.** Consulta a la API, selección del modelo canónico completo, descarga de PDB y PAE, procedencia (identificador, versión, URL, fecha), controles de calidad, lectura del campo B-factor (pLDDT) con el átomo Cα y tabla por proteína.
3. **Análisis de pLDDT.** Media, mediana y porcentaje en las cuatro bandas. Perfil por residuo. Función que detecta tramos de al menos 3 residuos consecutivos con pLDDT < 70 y al menos dos pruebas sintéticas. Tramo más largo y discusión.
4. **Análisis matricial del PAE.** Matriz cuadrada, finita y no negativa de dimensión igual a la longitud. Mapas de calor con los mismos límites de color, sin simetrizar. PAE medio dentro de dos regiones y entre ellas en ambos sentidos. Relación con pLDDT.
5. **Integración.** Síntesis de 200 a 300 palabras con diferencias, evidencia cuantitativa y límites. Reflexión sobre confianza estimada frente a error medido experimentalmente.

## Entrega

Un único cuaderno ejecutable con identificación y fuentes, hipótesis, código, controles de calidad, tabla de métricas, perfiles de pLDDT, detector y pruebas, mapas de PAE, análisis regional y conclusión. Las celdas se ejecutan en orden.

## Ampliación voluntaria

Sensibilidad del detector a otros umbrales y comparación con una estructura experimental de RCSB PDB.
