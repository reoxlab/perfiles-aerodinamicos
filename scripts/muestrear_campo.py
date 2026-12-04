"""Muestrea (Ux, Uy) y |U| de los casos resueltos en rejillas regulares.

    Lee la malla (scripts/leer_openfoam.py: centros de celda) y el
    campo U del último tiempo reconstruido de cada caso (SIMPLE) o de
    los instantáneos indicados (PIMPLE), y los proyecta en una rejilla
    regular x [-2, 8] m, y [-1.5, 1.5] m, paso 0.05 m, promediando las
    celdas en una caja de 0.07 x 0.07 m alrededor de cada nodo
    (cKDTree de scipy); si la caja está vacía se toma la celda más
    cercana a menos de 0.15 m, y si no la hay el nodo queda a cero
    (sólido: ahí no hay aire y las líneas de corriente se detienen).

    Uso: python3 scripts/muestrear_campo.py [runs] [resultados]

    Escribe resultados/campos.npz (xs, ys, U[perfil][instante] y
    rapidez) y resultados/campos.txt con el resumen.

    Supuestos y límites:
    - El campo es 2D por simetría (la malla snappy tiene varias capas
      en z junto al perfil, pero el flujo no varía en z): se usan todas
      las celdas proyectadas al plano xy.
    - Paso de rejilla 0.05 m: cerca del perfil cada nodo promedia ~9
      celdas (malla de 0.016 m); lejos, la malla se engruesa a 0.25 m y
      el relleno por celda más cercana no inventa estructura (campo
      casi uniforme).
    - Los instantáneos transitorios son t = 1.5, 1.8, 2.1, 2.4, 2.7 y
      3.0 s (cada 0.3 s, ~3 periodos de desprendimiento; el periodo es
      ~0.5 s para St ~ 0.2).
"""

import sys
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from leer_openfoam import centros_celda, leer_campo_vectorial

PERFILES_ORDEN = ["naca0012", "naca0024", "naca0018", "rectangulo",
                  "diamante"]
TRANSITORIOS = {"rectangulo", "diamante"}
INSTANTES_TRANSITORIO = [1.5, 1.8, 2.1, 2.4, 2.7, 3.0]  # segundos
XS = np.round(np.arange(-2.0, 8.01, 0.05), 2)  # 201 nodos
YS = np.round(np.arange(-1.5, 1.51, 0.05), 2)  # 61 nodos
RADIO_CAJA = 0.07  # semiancho de la caja de promediado, en metros
RADIO_LEJOS = 0.30  # radio máximo para la celda más cercana, en metros
                    # (0.30 cubre la diagonal media de la celda gruesa
                    # de fondo, 0.25 m: con 0.15 quedaban nodos a cero
                    # — puntos azules — lejos del perfil)


def ultimo_tiempo(caso):
    """Devuelve el nombre del último directorio de tiempo del caso.

    Parámetros: caso (Path del caso). Los tiempos son directorios con
    nombre numérico que contienen un fichero U. Devuelve el mayor.
    """
    tiempos = [d for d in Path(caso).iterdir()
               if d.is_dir() and (d / "U").exists()
               and d.name.replace(".", "", 1).isdigit()]
    return max(tiempos, key=lambda d: float(d.name)).name


def muestrear_plano(centros, velocidades):
    """Proyecta (Ux, Uy) en la rejilla regular XS x YS.

    Parámetros: centros (n, 3) en metros, velocidades (n, 3) en m/s.
    Devuelve U (len(YS), len(XS), 2) en m/s y N (len(YS), len(XS)) con
    el número de celdas promediadas por nodo. Los nodos sin celdas
    cerca quedan a cero (sólido); RADIO_LEJOS cubre la celda gruesa
    de fondo (0.25 m), así que fuera del sólido no quedan ceros.
    """
    xy = centros[:, :2]
    arbol = cKDTree(xy)
    gx, gy = np.meshgrid(XS, YS)
    nodos = np.column_stack([gx.ravel(), gy.ravel()])
    U = np.zeros((len(YS), len(XS), 2))
    N = np.zeros((len(YS), len(XS)), dtype=int)
    vecinos = arbol.query_ball_point(nodos, RADIO_CAJA)
    for k, idx in enumerate(vecinos):
        j, i = divmod(k, len(XS))
        if idx:
            N[j, i] = len(idx)
            U[j, i] = velocidades[idx][:, :2].mean(axis=0)
        else:
            dist, cerca = arbol.query(nodos[k])
            if dist <= RADIO_LEJOS:
                N[j, i] = 1
                U[j, i] = velocidades[cerca][:2]
    return U, N


def muestrear_caso(caso):
    """Muestrea un caso y devuelve {instante: U} en la rejilla.

    Parámetros: caso (Path del caso). En SIMPLE, un solo instante (el
    último tiempo); en PIMPLE, los INSTANTES_TRANSITORIO que existan
    como directorios reconstruidos. Devuelve un dict instante -> U.
    """
    clave = caso.name
    centros = centros_celda(caso)
    if clave in TRANSITORIOS:
        # OpenFOAM escribe el tiempo 3 como directorio «3», no «3.0»:
        # el formato %g reproduce su nombre (3.0 -> «3», 1.5 -> «1.5»).
        instantes = ["%g" % t for t in INSTANTES_TRANSITORIO
                     if (caso / ("%g" % t) / "U").exists()]
    else:
        instantes = [ultimo_tiempo(caso)]
    campos = {}
    for instante in instantes:
        vel = leer_campo_vectorial(caso / instante / "U")
        campos[instante], _ = muestrear_plano(centros, vel)
    return campos


def main():
    """Muestrea los cinco casos y escribe resultados/campos.npz."""
    raiz = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("runs")
    salida = (Path(sys.argv[2]) if len(sys.argv) > 2
              else Path("resultados"))
    salida.mkdir(parents=True, exist_ok=True)
    datos = {"xs": XS, "ys": YS}
    lineas = ["Campos muestreados (rejilla x [-2, 8] m, y [-1.5, 1.5] m,",
              "paso 0.05 m; rapidez máxima por instante en m/s)", ""]
    for clave in PERFILES_ORDEN:
        campos = muestrear_caso(raiz / clave)
        for instante, U in campos.items():
            datos["%s_%s" % (clave, instante)] = U
            rapidez = np.linalg.norm(U, axis=2)
            lineas.append("%-12s t=%-5s |U|max = %5.2f m/s, media = %5.2f"
                          % (clave, instante, rapidez.max(),
                             rapidez.mean()))
            print(lineas[-1])
    np.savez_compressed(salida / "campos.npz", **datos)
    (salida / "campos.txt").write_text("\n".join(lineas) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
