# 03_clean_amr.py
# Objetivo: agregar columnas de fenotipo utilizable sin borrar filas
# Entrada: data/raw/amr_phenotypes_ecoli.csv
# Salida: data/processed/amr_ecoli_clean.csv

import os
import pandas as pd

RUTA_ENTRADA = "data/raw/amr_phenotypes_ecoli.csv"
RUTA_SALIDA = "data/processed/amr_ecoli_clean.csv"
VALIDOS = ["susceptible", "intermediate", "resistant"]


def cargar_datos():
    """Lee el CSV de E. coli y devuelve un DataFrame."""
    return pd.read_csv(RUTA_ENTRADA, low_memory=False)

def agregar_fenotipo_principal(df):
    """Crea fenotipo_principal: el original, solo si es una categoría válida."""
    # 1. máscara: True donde el fenotipo es uno de los 3 válidos
    es_valido = df["resistance_phenotype"].isin(VALIDOS)
    # 2. where: conserva el valor donde la máscara es True; pone NaN donde es False
    df["fenotipo_principal"] = df["resistance_phenotype"].where(es_valido)
    # 3. reporte: cuántas filas quedaron utilizables y cuántas no
    print(f"[+] Con fenotipo principal: {df['fenotipo_principal'].notna().sum():,}")
    print(f"[+] Sin fenotipo principal: {df['fenotipo_principal'].isna().sum():,}")
    return df


def agregar_fenotipo_sensibilidad(df):
    """Crea fenotipo_sensibilidad: el principal y, si falta, el de CLSI válido."""
    # paso A: de la columna CLSI, deja solo los valores válidos
    es_valido = df["Updated_phenotype_CLSI"].isin(VALIDOS)
    clsi_valido = df["Updated_phenotype_CLSI"].where(es_valido)

    # paso B: rellena los vacíos de fenotipo_principal con clsi_valido
    df["fenotipo_sensibilidad"] = df["fenotipo_principal"].fillna(clsi_valido)

    # paso C: imprime cuántas filas tienen fenotipo ahora
    print(f"[+] Con fenotipo (sensibilidad): {df['fenotipo_sensibilidad'].notna().sum():,}")
    return df

def quitar_duplicados(df):
    """Una fila por aislado y antibiótico; si hay CLSI y EUCAST, conserva CLSI."""
    antes = len(df)
    # prioridad: CLSI = 0, EUCAST = 1, cualquier otro o vacío = 2
    prioridad = df["ast_standard"].map({"CLSI": 0, "EUCAST": 1}).fillna(2)
    df = (
        df.assign(prioridad=prioridad)
        .sort_values("prioridad", kind="stable")          # CLSI queda arriba
        .drop_duplicates(subset=["BioSample_ID", "antibiotic_name"], keep="first")
        .drop(columns="prioridad")
    )
    print(f"[+] Duplicados eliminados: {antes - len(df):,}")
    return df

def guardar(df):
    """Guarda el CSV limpio en data/processed."""
    os.makedirs("data/processed", exist_ok=True)
    df.to_csv(RUTA_SALIDA, index=False)
    print(f"[+] Guardado en: {RUTA_SALIDA}")
    print(f"[+] Dimensiones: {df.shape[0]} filas, {df.shape[1]} columnas")


def main():
    df = cargar_datos()
    df = quitar_duplicados(df)          
    df = agregar_fenotipo_principal(df)
    df = agregar_fenotipo_sensibilidad(df)
    guardar(df)


if __name__ == "__main__":
    main()