# Resistencia antimicrobiana en *E. coli*: análisis de antibiogramas públicos

Analicé los antibiogramas de *Escherichia coli* del portal AMR del EMBL-EBI para responder tres preguntas: qué tan frecuente es la resistencia a cada antibiótico, cuántos aislados son multirresistentes y si eso cambia según el sitio de aislamiento y el año. La descarga, el control de calidad y el análisis están en scripts que se pueden volver a correr.

> Hice este proyecto con ayuda de IA (Claude y GitHub Copilot). La IA me guió con algunas partes del código y métodos; yo ejecuté cada script y revisé las salidas.

## Datos

Los datos vienen del [AMR Portal del EMBL-EBI](https://www.ebi.ac.uk/amr/). Usé el archivo `phenotype.parquet` de la versión `2025-11`, que descargué en noviembre de 2026, y me quedé con *E. coli*: 364,276 filas que corresponden a 23,671 aislados.

Cada fila es un aislado probado con un antibiótico. Por eso hay muchas más filas que aislados, y por eso cualquier cifra sobre cuántas bacterias hay debe usar los 23,671.

Los datos crudos no están en el repositorio. El script 01 los descarga.

## Cómo está organizado

| Script | Qué hace |
|---|---|
| `scripts/01_fetch_amr_portal.py` | Descarga el parquet, filtra *E. coli* y guarda un CSV con 14 columnas |
| `scripts/02_qc_amr.py` | Revisa qué porcentaje de cada columna está vacío |
| `scripts/03_clean_amr.py` | Quita duplicados y crea `fenotipo_principal` y `fenotipo_sensibilidad` |
| `scripts/04_analisis_resistencia.py` | Calcula resistencia por antibiótico, MDR por sitio de aislamiento y tendencia por año |

## Qué decidí y por qué

**Duplicados.** Encontré 1,111 filas repetidas, de 131 aislados. Era el mismo antibiótico interpretado con CLSI y con EUCAST, y las filas de EUCAST no traían la medición. Dejé una fila por aislado y antibiótico; cuando había dos, me quedé con la de CLSI.

**Fenotipo principal.** Uso el `resistance_phenotype` original, pero solo cuando vale `susceptible`, `intermediate` o `resistant`. Dejé fuera `non-susceptible` y `susceptible-dose dependent` porque tienen muy pocas filas.

**Fenotipo de sensibilidad.** Como segunda versión del análisis, relleno los vacíos con `Updated_phenotype_CLSI` cuando es válido. Si las conclusiones se parecen en las dos versiones, son más confiables.

**Por qué CLSI.** Comparé el fenotipo original con los fenotipos actualizados. Con CLSI coincide en 97.1% de 136,427 filas; con EUCAST, en 89.7% de 140,599. Esa comparación solo se puede hacer donde existen ambos valores, así que es una validación parcial.

**Resistencia por antibiótico.** Calculo el porcentaje de pruebas `resistant` sobre las pruebas con fenotipo válido, con intervalo de Wilson al 95%. Solo reporto antibióticos con al menos 100 pruebas.

**Multirresistencia (MDR).** Sigo una versión simplificada de la definición de Magiorakos et al. (2012): un aislado es MDR si es no susceptible (`intermediate` o `resistant`) en tres o más clases de antibióticos. Solo evalúo aislados probados en al menos tres clases.

## Resultados

Las cifras usan el fenotipo principal. Describen esta muestra, no la frecuencia real de resistencia en ninguna población.

### Resistencia por antibiótico

55 antibióticos tuvieron al menos 100 pruebas válidas. Algunos de los más probados:

| Antibiótico | Pruebas | % resistente | IC 95% |
|---|---|---|---|
| ampicillin | 15,634 | 49.1 | 48.3-49.9 |
| tetracycline | 8,779 | 39.9 | 38.9-40.9 |
| cefotaxime | 8,019 | 25.8 | 24.8-26.7 |
| trimethoprim-sulfamethoxazole | 12,334 | 23.0 | 22.2-23.7 |
| ciprofloxacin | 16,674 | 19.7 | 19.1-20.3 |
| ceftriaxone | 9,197 | 19.5 | 18.7-20.3 |
| gentamicin | 16,392 | 12.6 | 12.1-13.1 |
| piperacillin-tazobactam | 9,850 | 6.0 | 5.5-6.5 |
| amikacin | 5,896 | 1.3 | 1.0-1.6 |
| meropenem | 13,198 | 1.0 | 0.8-1.2 |

![Resistencia por antibiótico](results/fenotipo_principal/resistencia_por_antibiotico.png)

### Multirresistencia

De 16,934 aislados evaluables, 30.7% son MDR. Por sitio de aislamiento, con las categorías que tienen al menos 50 aislados:

| Sitio | Aislados | % MDR |
|---|---|---|
| piel o tejido blando | 134 | 61.9 |
| sistema gastrointestinal | 1,470 | 38.3 |
| tracto urinario | 2,492 | 37.8 |
| sangre | 2,082 | 24.5 |

Estas cuatro categorías suman 6,178 de los 16,934 aislados evaluables. El resto no tiene sitio de aislamiento o está en categorías más pequeñas. La comparación es descriptiva.

### Tendencia por año

COMPLETAR: describir `results/fenotipo_principal/mdr_por_anio.png` (años con al menos 50 aislados, desde 2005).

![MDR por año](results/fenotipo_principal/mdr_por_anio.png)

### Análisis de sensibilidad

COMPLETAR: comparar `results/fenotipo_principal/` con `results/fenotipo_sensibilidad/` e indicar si las conclusiones cambian.

## Limitaciones

Los datos los envían laboratorios y estudios, así que no representan la prevalencia real. Además faltan muchos valores: 35% de las filas no tiene `resistance_phenotype`, 44% no tiene categoría de fuente, 15% no tiene año y 61% no indica el estándar de interpretación.

CLSI y EUCAST pueden interpretar distinto la misma medición, y `intermediate` es la categoría más inestable: coincide solo 59% entre el fenotipo original y el de CLSI.

Los intervalos de confianza son optimistas, porque suponen pruebas independientes y los datos están agrupados por estudio y laboratorio. Tampoco todos los antibióticos se probaron en los mismos aislados, así que comparar porcentajes entre ellos tiene reservas.

La lista de clases para MDR es una simplificación. Y las diferencias por sitio de aislamiento son descriptivas: no hice pruebas estadísticas ni controlé por país, año o laboratorio, así que no sirven para afirmar que un sitio cause más resistencia.

## Cómo repetirlo

```bash
git clone https://github.com/Azbrasanti-rgb/amr-surveillance-ecoli.git
cd amr-surveillance-ecoli
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt

python scripts/01_fetch_amr_portal.py
python scripts/02_qc_amr.py
python scripts/03_clean_amr.py
python scripts/04_analisis_resistencia.py
```

Corre los scripts desde la raíz del repositorio. El 01 descarga el parquet completo, y eso puede tardar unos minutos.

```
amr-surveillance-ecoli/
├── scripts/            # 01 a 04
├── results/            # tablas y gráficas
├── requirements.txt
└── README.md
```

## Referencias

- Magiorakos AP et al. (2012). Multidrug-resistant, extensively drug-resistant and pandrug-resistant bacteria: an international expert proposal for interim standard definitions for acquired resistance. *Clin Microbiol Infect* 18:268-281.
- EMBL-EBI AMR Portal: https://www.ebi.ac.uk/amr/ (revisa sus términos de uso).
