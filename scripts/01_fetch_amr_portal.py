# 01_fetch_amr_portal.py
# Objetivo: obtener fenotipos de resistencia (antibiogramas) del portal AMR de EBI
# Fuente: https://ftp.ebi.ac.uk/pub/databases/amr_portal/releases
# Salida: data/raw/amr_phenotypes_ecoli.csv
# Cómo correrlo: desde la carpeta raíz del proyecto (amr_surveillance), con el
# entorno activado:  python scripts/01_fetch_amr_portal.py

# 0: Descargar el parquet una sola vez a data/raw (si no existe)      # >>> NUEVO
# 1: Usar duckdb para leer el archivo parquet de fenotipos (copia local)  # >>> CAMBIO
# 2: Imprimir el esquema (nombres y tipos de columnas) con DESCRIBE
# 3: Contar filas totales y valores distintos de especie
# 4: Filtrar una sola especie (Escherichia coli)
# 5: Guardar el resultado en data/raw como CSV
# 6: Imprimir dimensiones y las primeras 5 filas

# IMPORTS
import os
import duckdb
import urllib.request                                   

# CONSTANTES
PARQUET_URL = "https://ftp.ebi.ac.uk/pub/databases/amr_portal/releases/2025-11/phenotype.parquet"
RUTA_PARQUET = "data/raw/phenotype.parquet"             
ESPECIE = "Escherichia coli"
COLUMNA_ESPECIE = "species"
RUTA_SALIDA = "data/raw/amr_phenotypes_ecoli.csv"

# Nos quedamos solo con las columnas que responden nuestra pregunta.
# Traer menos columnas = CSV más manejable.
COLUMNAS = [
    "BioSample_ID", "species", "antibiotic_name", "resistance_phenotype",
    "ast_standard", "laboratory_typing_method", "measurement",
    "collection_year", "country", "geographical_region",
    "isolation_source_category", "host", "Updated_phenotype_CLSI", 
    "Updated_phenotype_EUCAST",
]


#  FUNCIONES 
# >>> NUEVO: toda esta función
def descargar_parquet():
    """Descarga el parquet una sola vez a data/raw."""
    os.makedirs("data/raw", exist_ok=True)
    # Si ya lo tenemos, no lo descargamos otra vez.
    if os.path.exists(RUTA_PARQUET):
        print(f"[+] Ya existe {RUTA_PARQUET}, no se descarga de nuevo.")
        return
    print("[*] Descargando parquet (puede tardar unos minutos)...")
    # Se baja a un archivo temporal (.part) y se renombra al final.
    # Así, si se corta la descarga, no queda un archivo incompleto con el nombre bueno.
    urllib.request.urlretrieve(PARQUET_URL, RUTA_PARQUET + ".part")
    os.replace(RUTA_PARQUET + ".part", RUTA_PARQUET)
    print(f"[+] Descargado en {RUTA_PARQUET}")


def conectar():
    """Crea la conexión a DuckDB."""                    
    # connect() sin argumentos crea una base de datos temporal en memoria.
    con = duckdb.connect()
    # >>> CAMBIO: se quitó INSTALL httpfs; LOAD httpfs;
    # Ya no hace falta: ahora leemos un archivo local, no uno por internet.
    return con


def ver_esquema(con):
    """Imprime nombres y tipos de columnas del archivo."""
    print("[*] Leyendo esquema del archivo...")
    # DESCRIBE devuelve una fila por columna.
    # .df() convierte el resultado en un DataFrame de pandas.
    esquema = con.execute(f"DESCRIBE SELECT * FROM read_parquet('{RUTA_PARQUET}')").df()  
    print(esquema[["column_name", "column_type"]].to_string(index=False))


def contar_filas(con):
    """Imprime cuántas filas tiene la tabla completa."""
    # fetchone() devuelve la primera (y única) fila; [0] toma su primer valor.
    total = con.execute(f"SELECT COUNT(*) FROM read_parquet('{RUTA_PARQUET}')").fetchone()[0]   
    # :, pone separador de miles (1,234,567) para leer mejor.
    print(f"[+] Filas totales en el archivo: {total:,}")


def ver_especies_con(con):
    """Muestra las 10 especies con más registros, escritas como están en los datos."""
    # Esto evita adivinar cómo está escrito el nombre: lo comprobamos con los datos.
    top = con.execute(f"""
        SELECT {COLUMNA_ESPECIE} AS especie, COUNT(*) AS n
        FROM read_parquet('{RUTA_PARQUET}')
        GROUP BY {COLUMNA_ESPECIE}
        ORDER BY n DESC
        LIMIT 10
    """).df()                                           
    print("\n[*] Especies con más registros:")
    print(top.to_string(index=False))


def filtrar_especie(con):
    """Devuelve un DataFrame solo con la especie elegida y las columnas útiles."""
    columnas_sql = ", ".join(COLUMNAS)
    # El "?" es un parámetro: DuckDB inserta la especie de forma segura.
    # La ruta va en f-string porque es una constante, no un texto de usuario.
    # ILIKE compara sin distinguir entre mayúsculas y minúsculas.
    consulta = f"""
        SELECT {columnas_sql}
        FROM read_parquet('{RUTA_PARQUET}')
        WHERE {COLUMNA_ESPECIE} ILIKE ?
    """                                                 
    df = con.execute(consulta, [ESPECIE]).df()
    print(f"[+] Filas de {ESPECIE}: {len(df):,}")
    return df


def guardar(df):
    """Guarda el DataFrame como CSV en data/raw y muestra un resumen."""
    # exist_ok=True evita el error si la carpeta ya existe.
    os.makedirs("data/raw", exist_ok=True)
    # index=False: no guardar la numeración automática de pandas como columna.
    df.to_csv(RUTA_SALIDA, index=False)
    print(f"[+] Guardado en: {RUTA_SALIDA}")
    print(f"[+] Dimensiones: {df.shape[0]} filas, {df.shape[1]} columnas")
    print(df.head())


# FUNCIÓN PRINCIPAL 
def main():
    descargar_parquet()                                 
    con = conectar()
    ver_esquema(con)
    contar_filas(con)
    ver_especies_con(con)

    df = filtrar_especie(con)

    # Revisión de seguridad: si no hay filas, algo está mal escrito (nombre o columna).
    if df.empty:
        print("[-] No se encontraron filas. Revisa ESPECIE contra tu lista de arriba.")
        return

    guardar(df)


# PUNTO DE ENTRADA
# Solo corre main() si ejecutas este archivo directamente (no si lo importan).
if __name__ == "__main__":
    main()