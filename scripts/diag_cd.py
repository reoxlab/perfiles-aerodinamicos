"""Diagnóstico del Cd de naca0012: Cp en la pared, estela y nut.

    Uso: python3 scripts/diag_cd.py <caso> <tiempo>
    Lee el tiempo reconstruido, calcula Cp = p / q (q = 60.2 Pa) en
    las celdas pegadas al perfil, el déficit de velocidad en la
    estela a varias x y las estadísticas de nut junto a la pared.
    Sirve para localizar de dónde sale un Cd anómalo (presión en el
    borde de ataque, estela gorda, viscosidad turbulenta alta).
"""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "openfoam"))
from leer_openfoam import (centros_celda, leer_campo_escalar,
                           leer_campo_vectorial)
from perfiles import PERFILES, perfil_girado, poligono_cerrado

Q = 0.5 * 1.204 * 10.0 ** 2  # presión dinámica, Pa


def distancia_poligono(puntos, poligono):
    """Distancia mínima de cada punto a los segmentos del polígono.

    Parámetros: puntos (N, 2) en m; poligono (M, 2) en m.
    Devuelve: distancias (N,) en m.
    """
    dist = np.full(len(puntos), np.inf)
    for a, b in zip(poligono, np.roll(poligono, -1, axis=0)):
        ab = b - a
        largo2 = np.dot(ab, ab)
        t = np.clip(((puntos - a) @ ab) / largo2, 0.0, 1.0)
        proy = a + t[:, None] * ab
        dist = np.minimum(dist, np.linalg.norm(puntos - proy, axis=1))
    return dist


def main():
    """Lee el caso y el tiempo, imprime el diagnóstico de Cd."""
    caso = Path(sys.argv[1])
    tiempo = sys.argv[2]
    centros = centros_celda(caso)
    u = leer_campo_vectorial(caso / tiempo / "U")
    p = leer_campo_escalar(caso / tiempo / "p")
    nut = leer_campo_escalar(caso / tiempo / "nut")
    k = leer_campo_escalar(caso / tiempo / "k")
    xy = centros[:, :2]
    _, _, poligono = perfil_girado("naca0012")
    dist = distancia_poligono(xy, poligono)
    pared = dist < 0.01
    print(f"celdas pegadas a la pared (<0.01 m): {pared.sum()}")
    cp = p / Q
    # Cp en la pared ordenado por x, arriba (y > cuerda) y abajo.
    for nombre, mascara in (("SUPERIOR", pared & (xy[:, 1] > 0.0)),
                            ("INFERIOR", pared & (xy[:, 1] <= 0.0))):
        idx = np.where(mascara)[0]
        idx = idx[np.argsort(xy[idx, 0])]
        print(f"--- Cp {nombre} (x, Cp) ---")
        for i in idx[::max(1, len(idx) // 20)]:
            print(f"  x={xy[i, 0]:+.3f} y={xy[i, 1]:+.3f} Cp={cp[i]:+.3f}")
    print("--- estela (Ux mínimo y su y, por x) ---")
    for x0 in (1.5, 2.0, 4.0, 8.0):
        banda = (np.abs(xy[:, 0] - x0) < 0.1) & (np.abs(xy[:, 1]) < 0.5)
        idx = np.where(banda)[0]
        j = idx[np.argmin(u[idx, 0])]
        print(f"  x={x0}: Ux_min={u[j, 0]:+.2f} m/s en y={xy[j, 1]:+.2f}")
    cerca = dist < 0.05
    print("--- nut y k junto a la pared (<0.05 m) ---")
    print(f"  nut: mediana={np.median(nut[cerca]):.5f} media={np.mean(nut[cerca]):.5f} "
          f"max={np.max(nut[cerca]):.5f} m2/s (molecular 1.516e-5)")
    print(f"  k: mediana={np.median(k[cerca]):.4f} max={np.max(k[cerca]):.3f} m2/s2")
    print(f"  |U| max en el campo: {np.max(np.linalg.norm(u[:, :2], axis=1)):.2f} m/s")
    print("--- k y nut medianos junto a la pared, por tramo de cuerda ---")
    for x0 in np.arange(-0.1, 1.0, 0.1):
        banda = cerca & (xy[:, 0] >= x0) & (xy[:, 0] < x0 + 0.1)
        if banda.sum() > 0:
            print(f"  x=[{x0:+.1f},{x0 + 0.1:+.1f}): k_med={np.median(k[banda]):.3f} "
                  f"nut_med={np.median(nut[banda]):.5f} n={banda.sum()}")


if __name__ == "__main__":
    main()
