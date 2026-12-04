"""Tests de la geometría de perfiles (openfoam/perfiles.py)."""

import math

import numpy as np

from perfiles import (ALFA_GRADOS, CUERDA, PERFILES, girar_puntos,
                      naca_simetrico, perfil_girado, poligono_cerrado,
                      punto_en_poligono, reynolds)


def test_reynolds_en_rango_declarado():
    """El Reynolds con U=10 m/s y c=1 m cae en 1e5-1e6 (~6.6e5)."""
    re = reynolds()
    assert 1e5 < re < 1e6
    assert abs(re - 10.0 / 1.516e-5) < 1.0


def test_naca0012_espesor_y_cuerda():
    """NACA 0012: espesor máximo 12 % cerca de x=0.3; TE abierto fino."""
    sup, inf = naca_simetrico(0.12)
    assert sup[0, 0] == 0.0 and sup[-1, 0] == 1.0
    assert sup[0, 1] == 0.0
    # Borde de salida abierto estándar: ~1.26 mm por cara en el 0012.
    assert 0.0 < sup[-1, 1] < 0.002
    assert 0.0 < -inf[-1, 1] < 0.002
    espesor = sup[:, 1] - inf[:, 1]
    assert abs(espesor.max() - 0.12) < 0.002
    assert 0.25 < sup[np.argmax(espesor), 0] < 0.35


def test_naca0024_mas_grueso_que_0012():
    """NACA 0024 duplica el espesor del 0012 en toda la cuerda."""
    sup12, _ = naca_simetrico(0.12)
    sup24, _ = naca_simetrico(0.24)
    ratio = sup24[:, 1] / np.where(sup12[:, 1] == 0, 1, sup12[:, 1])
    interior = (sup12[:, 1] > 1e-6)
    assert np.allclose(ratio[interior], 2.0, atol=1e-9)


def test_rectangulo_y_diamante_geometria():
    """Rectángulo 1x0.12 con TE vertical y diamante con máximo en x=0.5."""
    from perfiles import diamante, rectangulo
    sup, inf = rectangulo(0.12)
    assert sup[1, 1] == 0.06 and inf[1, 1] == -0.06
    assert sup[-1, 0] == 1.0 and sup[-1, 1] == 0.06
    assert inf[-1, 0] == 1.0 and inf[-1, 1] == -0.06
    sup, inf = diamante(0.12)
    assert sup[1, 0] == 0.5 and sup[1, 1] == 0.06
    assert sup[0, 1] == 0.0
    # Punta del diamante truncada a 1 mm para cerrar la malla.
    assert abs(sup[-1, 1] - 0.0005) < 1e-12
    assert abs(inf[-1, 1] + 0.0005) < 1e-12


def test_giro_cinco_grados_alrededor_cuarto_cuerda():
    """El giro de 5 grados deja fijo el cuarto de cuerda y sube el morro."""
    puntos = np.array([[0.25, 0.0], [0.0, 0.0], [1.0, 0.0]])
    girados = girar_puntos(puntos)
    assert np.allclose(girados[0], [0.25, 0.0], atol=1e-12)
    assert girados[1, 1] > 0.0  # borde de ataque sube (morro arriba)
    assert girados[2, 1] < 0.0  # borde de salida baja
    assert abs(math.hypot(*(girados[2] - girados[1])) - 1.0) < 1e-12


def test_los_cinco_perfiles_existen_y_tienen_cuerda_uno():
    """El catálogo tiene 5 perfiles, todos con cuerda 1 m tras el giro."""
    assert len(PERFILES) == 5
    assert sorted(p["numero"] for p in PERFILES.values()) == [1, 2, 3, 4, 5]
    for clave in PERFILES:
        sup, inf, pol = perfil_girado(clave)
        xs = pol[:, 0]
        # Al girar 5 grados, la extensión en x supera la cuerda por el
        # espesor (hasta ~1.02 m en el NACA 0024): cota laxa, no 1.0.
        assert xs.max() - xs.min() <= 1.05
        # La cuerda se mide del borde de ataque al punto medio del TE.
        te_medio = 0.5 * (sup[-1] + inf[-1])
        assert abs(math.hypot(*(te_medio - sup[0])) - CUERDA) < 1e-9


def test_poligono_contiene_el_perfil_y_excluye_fuera():
    """El polígono cerrado contiene el centro del perfil y no el exterior."""
    sup, inf, pol = perfil_girado("naca0012")
    dentro = punto_en_poligono(np.array([0.25]), np.array([0.0]), pol)
    assert bool(dentro[0])
    fuera = punto_en_poligono(np.array([0.25]), np.array([0.5]), pol)
    assert not bool(fuera[0])
    assert len(pol) == len(sup) + len(inf) - 1
    # El rectángulo pierde el punto medio colineal (0, 0) del borde de
    # ataque: su polígono tiene 4 vértices, no 5.
    _, _, pol_rect = perfil_girado("rectangulo")
    assert len(pol_rect) == 4


def test_angulo_de_ataque_comun():
    """Todos los perfiles comparten el mismo ángulo de ataque (5 grados)."""
    assert ALFA_GRADOS == 5.0
