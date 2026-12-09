# Objetivo: control de calidad del CSV de E. coli (qué tan completo está)
# Entrada: data/raw/amr_phenotypes_ecoli.csv

import pandas as pd 

# Constantes
RUTA_CSV = "data/raw/amr_phenotypes_ecoli.csv"
 
# Funciones 
 
def cargar_datos():
     """Lee los CSV de E. coli y devuelve un DataFrame"""
     return pd .read_csv(RUTA_CSV)

def porcentaje_nulos(df):
    """Devuelve el porcentaje de valores vacios por columna"""
    return df.isna().mean() * 100

def resumen_basico(df):
    """Imprime número de aislados, valores de fenotipo y rango de años."""
    print(df["BioSample_ID"].nunique())
    print(df["resistance_phenotype"].value_counts(dropna=False))
    print(df["collection_year"].min())
    print(df["collection_year"].max())
 
def main():
    df = cargar_datos()
    print(porcentaje_nulos(df))
    resumen_basico(df)
    
if __name__ == "__main__":
    main()