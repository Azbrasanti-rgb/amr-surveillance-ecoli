# 04_analisis_resistencia.py
# Objetivo: resistencia por antibiótico (con IC 95%) y multirresistencia (MDR)
# Entrada: data/processed/amr_ecoli_clean.csv
# Salida: results/<fenotipo>/*.csv y *.png

import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")          # permite guardar gráficas sin abrir ventanas
import matplotlib.pyplot as plt

RUTA_ENTRADA = "data/processed/amr_ecoli_clean.csv"
# Cambia a "fenotipo_sensibilidad" para repetir el análisis completando con CLSI
COLUMNA_FENOTIPO = "fenotipo_principal"
# Cada análisis guarda en su propia carpeta (results/fenotipo_principal, etc.)
CARPETA = f"results/{COLUMNA_FENOTIPO}"

MIN_PRUEBAS = 100          # mínimo de pruebas válidas para reportar un antibiótico
MIN_AISLADOS_FUENTE = 50   # mínimo de aislados para reportar una fuente
MIN_AISLADOS_ANIO = 50     # mínimo de aislados para reportar un año
ANIO_MINIMO = 2005         # provisional: casi no hay datos antes de ~2001

# Clases de antibióticos (versión simplificada basada en Magiorakos et al., 2012).
# Revisa que tus antibióticos importantes estén en la lista; los que no estén se ignoran en MDR.
CLASES = {
    "ampicillin": "penicilinas",
    "amoxicillin-clavulanic acid": "penicilinas + inhibidor",
    "piperacillin-tazobactam": "penicilinas antipseudomonas + inhibidor",
    "cefoxitin": "cefalosporinas (espectro no extendido)",
    "cefuroxime": "cefalosporinas (espectro no extendido)",
    "ceftriaxone": "cefalosporinas (espectro extendido)",
    "cefotaxime": "cefalosporinas (espectro extendido)",
    "ceftazidime": "cefalosporinas (espectro extendido)",
    "cefepime": "cefalosporinas (espectro extendido)",
    "meropenem": "carbapenémicos",
    "imipenem": "carbapenémicos",
    "ertapenem": "carbapenémicos",
    "gentamicin": "aminoglucósidos",
    "amikacin": "aminoglucósidos",
    "tobramycin": "aminoglucósidos",
    "ciprofloxacin": "fluoroquinolonas",
    "levofloxacin": "fluoroquinolonas",
    "trimethoprim-sulfamethoxazole": "inhibidores de la vía del folato",
    "tetracycline": "tetraciclinas",
    "chloramphenicol": "fenicoles",
}


def cargar_datos():
    """Lee el CSV limpio."""
    return pd.read_csv(RUTA_ENTRADA, low_memory=False)


def intervalo_wilson(exitos, n, z=1.96):
    """Intervalo de confianza 95% de Wilson para una proporción (funciona con columnas)."""
    p = exitos / n
    denom = 1 + z**2 / n
    centro = (p + z**2 / (2 * n)) / denom
    margen = z * np.sqrt(p * (1 - p) / n + z**2 / (4 * n**2)) / denom
    return centro - margen, centro + margen


def resistencia_por_antibiotico(df):
    """% de pruebas resistentes por antibiótico, con IC 95% y número de pruebas."""
    datos = df.dropna(subset=[COLUMNA_FENOTIPO])
    tabla = (
        datos.groupby("antibiotic_name")[COLUMNA_FENOTIPO]
        .agg(n="size", resistentes=lambda s: (s == "resistant").sum())
        .reset_index()
    )
    tabla = tabla[tabla["n"] >= MIN_PRUEBAS].copy()
    tabla["pct_resistente"] = tabla["resistentes"] / tabla["n"] * 100
    inf, sup = intervalo_wilson(tabla["resistentes"], tabla["n"])
    tabla["ic_inf"] = inf * 100
    tabla["ic_sup"] = sup * 100
    return tabla.sort_values("pct_resistente", ascending=False)


def grafica_resistencia(tabla, ruta):
    """Barras horizontales con IC 95% para los 25 antibióticos con más pruebas."""
    top = tabla.nlargest(25, "n").sort_values("pct_resistente")
    etiquetas = top["antibiotic_name"] + " (n=" + top["n"].astype(str) + ")"
    errores = [top["pct_resistente"] - top["ic_inf"], top["ic_sup"] - top["pct_resistente"]]
    plt.figure(figsize=(9, 8))
    plt.barh(etiquetas, top["pct_resistente"], xerr=errores, color="steelblue", capsize=3)
    plt.xlabel("% de pruebas resistentes (IC 95% de Wilson)")
    plt.title("Resistencia de E. coli por antibiótico")
    plt.tight_layout()
    plt.savefig(ruta, dpi=200)
    plt.close()


def clasificar_mdr(df):
    """Una fila por aislado: clases probadas, clases con no-susceptibilidad y si es MDR."""
    datos = df.dropna(subset=[COLUMNA_FENOTIPO]).copy()
    datos["clase"] = datos["antibiotic_name"].map(CLASES)
    datos = datos.dropna(subset=["clase"])
    # no susceptible = intermedio o resistente
    datos["no_susceptible"] = datos[COLUMNA_FENOTIPO].isin(["intermediate", "resistant"])

    probadas = datos.groupby("BioSample_ID")["clase"].nunique()
    con_ns = datos[datos["no_susceptible"]].groupby("BioSample_ID")["clase"].nunique()
    resumen = pd.DataFrame({"clases_probadas": probadas}).join(con_ns.rename("clases_ns")).fillna(0)

    # solo se evalúan aislados probados en al menos 3 clases
    evaluables = resumen[resumen["clases_probadas"] >= 3].copy()
    evaluables["mdr"] = evaluables["clases_ns"] >= 3

    # agregamos año y fuente (un valor por aislado)
    meta = df.drop_duplicates("BioSample_ID").set_index("BioSample_ID")[
        ["collection_year", "isolation_source_category"]
    ]
    return evaluables.join(meta)


def mdr_por_fuente(evaluables):
    """% de MDR por categoría de fuente de aislamiento."""
    d = evaluables.dropna(subset=["isolation_source_category"])
    tabla = d.groupby("isolation_source_category")["mdr"].agg(
        n="size", pct_mdr=lambda s: s.mean() * 100
    )
    return tabla[tabla["n"] >= MIN_AISLADOS_FUENTE].sort_values("pct_mdr", ascending=False)


def grafica_tendencia(evaluables, ruta):
    """% de MDR por año de recolección. Devuelve la tabla usada."""
    d = evaluables.dropna(subset=["collection_year"])
    d = d[d["collection_year"] >= ANIO_MINIMO]
    por_anio = d.groupby("collection_year")["mdr"].agg(n="size", pct_mdr=lambda s: s.mean() * 100)
    por_anio = por_anio[por_anio["n"] >= MIN_AISLADOS_ANIO]
    if por_anio.empty:
        print("[-] No hay años con suficientes aislados para la tendencia.")
        return por_anio
    plt.figure(figsize=(8, 5))
    plt.plot(por_anio.index, por_anio["pct_mdr"], marker="o")
    plt.xlabel("Año de recolección")
    plt.ylabel("% de aislados MDR")
    plt.title(f"Multirresistencia en E. coli (años con ≥{MIN_AISLADOS_ANIO} aislados)")
    plt.grid(True, linestyle=":", alpha=0.6)
    plt.tight_layout()
    plt.savefig(ruta, dpi=200)
    plt.close()
    return por_anio


def main():
    os.makedirs(CARPETA, exist_ok=True)
    df = cargar_datos()
    print(f"[*] Fenotipo usado: {COLUMNA_FENOTIPO}")

    # 1. resistencia por antibiótico
    tabla = resistencia_por_antibiotico(df)
    tabla.to_csv(f"{CARPETA}/resistencia_por_antibiotico.csv", index=False)
    grafica_resistencia(tabla, f"{CARPETA}/resistencia_por_antibiotico.png")
    print(f"\n[+] Antibióticos con ≥{MIN_PRUEBAS} pruebas válidas: {len(tabla)}")
    print(tabla.round(1).to_string(index=False))

    # 2. multirresistencia
    evaluables = clasificar_mdr(df)
    print(f"\n[+] Aislados evaluables para MDR (≥3 clases probadas): {len(evaluables):,}")
    print(f"[+] % MDR global: {evaluables['mdr'].mean() * 100:.1f}%")

    fuente = mdr_por_fuente(evaluables)
    fuente.to_csv(f"{CARPETA}/mdr_por_fuente.csv")
    print("\n[+] MDR por fuente de aislamiento:")
    print(fuente.round(1))

    anio = grafica_tendencia(evaluables, f"{CARPETA}/mdr_por_anio.png")
    anio.to_csv(f"{CARPETA}/mdr_por_anio.csv")
    print(f"\n[+] Resultados guardados en {CARPETA}/")


if __name__ == "__main__":
    main()