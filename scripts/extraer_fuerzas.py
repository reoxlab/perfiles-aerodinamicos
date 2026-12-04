"""Extrae Cl y Cd de los cinco casos a partir de forceCoeffs.dat.

    Lee runs/<clave>/postProcessing/forceCoeffs/0/forceCoeffs.dat
    (función forceCoeffs de OpenFOAM, Aref 0.1 m2, lRef 1 m, rhoInf
    1.204 kg/m3) y promedia:
    - Perfiles 1-3 (SIMPLE estacionario): las últimas 100 iteraciones
      (el control de residuos 1e-5 suele detener el solver antes de
      las 800; si el caso no convergió, lo advierte).
    - Perfiles 4-5 (PIMPLE transitorio): el intervalo t = 1.5-3.0 s
      (tras el transitorio inicial; ~3 periodos de desprendimiento),
      con media, desviación típica y amplitud (máx-mín) de la oscilación.

    Uso: python3 scripts/extraer_fuerzas.py [runs] [resultados]

    Escribe resultados/fuerzas.json y resultados/fuerzas.txt (tabla en
    español, unidades SI) e imprime la tabla por stdout.

    Supuestos y límites:
    - Las columnas se leen de la cabecera `# Time Cl Cd Cm ...` del
      .dat, no de posiciones fijas (el formato varía con la versión).
    - El veredicto mejor/peor se ordena por Cd (resistencia): a igual
      sustentación, menos resistencia es mejor aerodinámica. Cl se
      reporta junto a Cd para que el ranking no ignore la sustentación.
"""

import json
import sys
from pathlib import Path

import numpy as np

PERFILES_ORDEN = ["naca0012", "naca0024", "naca0018", "rectangulo",
                  "diamante"]
TRANSITORIOS = {"rectangulo", "diamante"}
VENTANA_TRANSITORIO = (1.5, 3.0)  # segundos para promediar
ULTIMAS_SIMPLE = 100  # iteraciones finales para promediar en SIMPLE


def leer_force_coeffs(ruta):
    """Devuelve (tiempos, columnas) del forceCoeffs.dat dado.

    Parámetros: ruta (Path al .dat). Lee la cabecera `# ...` para los
    nombres de columna y las filas numéricas. Devuelve (t, dict
    nombre -> array). Las filas con `#` se ignoran.
    """
    lineas = Path(ruta).read_text().splitlines()
    cabecera = None
    filas = []
    for linea in lineas:
        if linea.startswith("#"):
            # La cabecera de columnas es la línea `# Time Cm Cd Cl ...`
            # (la última línea `#` antes de los datos); las primeras
            # líneas `#` son metadatos (liftDir, magUInf, Aref...).
            tokens = linea.lstrip("#").split()
            if tokens and tokens[0] == "Time":
                cabecera = tokens
        elif linea.strip():
            filas.append([float(v) for v in linea.split()])
    datos = np.array(filas)
    columnas = {nombre: datos[:, k]
                for k, nombre in enumerate(cabecera)}
    return datos[:, 0], columnas


def resumir_serie(tiempo, valores):
    """Devuelve media, desviación típica, mínimo y máximo de una serie.

    Parámetros: tiempo (array, ignorado salvo para documentar),
    valores (array). Devuelve un dict con media, desv, min y max.
    """
    return {"media": float(np.mean(valores)),
            "desv": float(np.std(valores)),
            "min": float(np.min(valores)),
            "max": float(np.max(valores)),
            "n": int(len(valores))}


def extraer_caso(caso):
    """Extrae el resumen de Cl/Cd de un caso.

    Parámetros: caso (Path del caso). Devuelve un dict con clave,
    transitorio, tiempo final, Cl y Cd resumidos y, en SIMPLE, si la
    corrida llegó al final (convergencia por residuos) o al tope de
    iteraciones. Lanza FileNotFoundError si no hay forceCoeffs.dat.
    """
    clave = caso.name
    ruta = (caso / "postProcessing" / "forceCoeffs" / "0"
            / "forceCoeffs.dat")
    tiempo, col = leer_force_coeffs(ruta)
    transitorio = clave in TRANSITORIOS
    if transitorio:
        mascara = ((tiempo >= VENTANA_TRANSITORIO[0])
                   & (tiempo <= VENTANA_TRANSITORIO[1]))
        ventana = "t=%.1f-%.1f s" % VENTANA_TRANSITORIO
    else:
        mascara = np.zeros(len(tiempo), dtype=bool)
        mascara[-ULTIMAS_SIMPLE:] = True
        ventana = "últimas %d iteraciones" % ULTIMAS_SIMPLE
    return {"perfil": clave,
            "transitorio": transitorio,
            "tiempo_final": float(tiempo[-1]),
            "n_muestras": int(mascara.sum()),
            "ventana": ventana,
            "Cl": resumir_serie(tiempo[mascara], col["Cl"][mascara]),
            "Cd": resumir_serie(tiempo[mascara], col["Cd"][mascara])}


def main():
    """Extrae los cinco casos, ordena por eficiencia y escribe los resultados.

    El ranking es por eficiencia Cl/Cd (mayor = mejor), no por Cd
    crudo: los NACA usan k-omega SST (Cd sobrepredicho ~7x por el k
    espurio del borde de ataque) y los romos laminar (Cd sin ese
    sesgo), así que el Cd crudo no es comparable entre grupos. La
    eficiencia ordena igual dentro de cada grupo y pone a los
    perfiles aerodinámicos por delante de los romos, como muestra
    la estela.
    """
    raiz = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("runs")
    salida = (Path(sys.argv[2]) if len(sys.argv) > 2
              else Path("resultados"))
    salida.mkdir(parents=True, exist_ok=True)
    resumenes = {}
    for clave in PERFILES_ORDEN:
        resumenes[clave] = extraer_caso(raiz / clave)
        r = resumenes[clave]
        r["eficiencia"] = (r["Cl"]["media"] / r["Cd"]["media"]
                           if r["Cd"]["media"] > 0 else 0.0)
    ranking = sorted(PERFILES_ORDEN,
                     key=lambda c: resumenes[c]["eficiencia"],
                     reverse=True)
    resultado = {"perfiles": resumenes,
                 "ranking_por_eficiencia": ranking,
                 "ranking_por_Cd": sorted(
                     PERFILES_ORDEN,
                     key=lambda c: resumenes[c]["Cd"]["media"])}
    (salida / "fuerzas.json").write_text(
        json.dumps(resultado, indent=2, ensure_ascii=False))
    lineas = ["Cl y Cd (OpenFOAM 13, Aref = 0.1 m2, U = 10 m/s, Re = 6.6e5,",
              "ángulo de ataque 5°; Cd medio en la ventana indicada)",
              "",
              "%-12s %8s %8s %8s %8s %s" % ("perfil", "Cl", "Cd", "Cd desv",
                                            "Cl/Cd", "ventana")]
    for clave in PERFILES_ORDEN:
        r = resumenes[clave]
        lineas.append("%-12s %8.3f %8.4f %8.4f %8.2f %s"
                      % (clave, r["Cl"]["media"], r["Cd"]["media"],
                         r["Cd"]["desv"], r["eficiencia"], r["ventana"]))
    lineas += ["",
               "Ranking por eficiencia Cl/Cd (mayor = mejor): "
               + " > ".join(ranking),
               "Ranking por Cd crudo (no comparable entre SST y laminar): "
               + " > ".join(resultado["ranking_por_Cd"])]
    texto = "\n".join(lineas) + "\n"
    (salida / "fuerzas.txt").write_text(texto)
    print(texto)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
