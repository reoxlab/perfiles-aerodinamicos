"""Tests de la malla snappy (openfoam/malla_snappy.py)."""

import re

import numpy as np

from generar_casos import (texto_campo_u, texto_control_dict,
                           texto_functions, texto_fv_solution,
                           texto_momentum_transport)
from malla_snappy import (area_poligono, escribir_stl,
                          texto_block_mesh_fondo,
                          texto_snappy_hex_mesh_dict)
from perfiles import PERFILES, perfil_girado


def test_stl_triangulos_y_solido_cerrado(tmp_path):
    """El STL tiene 2n laterales + 2(n-2) tapas y es un sólido cerrado.

    Cerrado = cada arista pertenece a exactamente 2 triángulos.
    """
    for clave in PERFILES:
        _, _, pol = perfil_girado(clave)
        ruta = tmp_path / ("%s.stl" % clave)
        n_tri = escribir_stl(pol, ruta)
        n = len(pol)
        assert n_tri == 2 * n + 2 * (n - 2)
        texto = ruta.read_text()
        assert texto.startswith("solid walls")
        assert texto.rstrip().endswith("endsolid walls")
        # Reconstruye los triángulos desde los vértices y cuenta aristas.
        aristas = {}
        verts = [(float(a), float(b), float(c)) for a, b, c in re.findall(
            r"vertex\s+([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)", texto)]
        assert len(verts) == 3 * n_tri
        for i in range(n_tri):
            t = [tuple(np.round(v, 6)) for v in verts[3 * i:3 * i + 3]]
            for a, b in ((t[0], t[1]), (t[1], t[2]), (t[2], t[0])):
                clave_arista = tuple(sorted((a, b)))
                aristas[clave_arista] = aristas.get(clave_arista, 0) + 1
        assert all(v == 2 for v in aristas.values())


def test_stl_normales_laterales_hacia_fuera(tmp_path):
    """Las normales de las caras laterales apuntan fuera del perfil."""
    for clave in PERFILES:
        _, _, pol = perfil_girado(clave)
        ruta = tmp_path / ("%s.stl" % clave)
        escribir_stl(pol, ruta)
        texto = ruta.read_text()
        facetas = re.findall(
            r"facet normal\s+([-\d.e+]+)\s+([-\d.e+]+)\s+([-\d.e+]+)\s+"
            r"outer loop\s+vertex\s+([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)",
            texto)
        centro = pol.mean(axis=0)
        for nx, ny, nz, vx, vy, _ in facetas:
            if abs(float(nz)) < 0.5:  # solo caras laterales
                hacia_fuera = np.array([float(vx) - centro[0],
                                        float(vy) - centro[1]])
                normal = np.array([float(nx), float(ny)])
                assert float(normal @ hacia_fuera) > 0


def test_area_poligono_coherente_con_stl():
    """El área del polígono es ~0.08 m2 (NACA 0012) y >0 en los demás."""
    _, _, pol12 = perfil_girado("naca0012")
    assert 0.05 < area_poligono(pol12) < 0.12
    _, _, pol24 = perfil_girado("naca0024")
    assert area_poligono(pol24) > area_poligono(pol12)
    _, _, pol_rect = perfil_girado("rectangulo")
    assert abs(area_poligono(pol_rect) - 0.12) < 0.005


def test_block_mesh_fondo_cartesiano():
    """El fondo es 100x80x1 con parches inlet/outlet/frontAndBack."""
    texto = texto_block_mesh_fondo()
    assert "hex (0 1 2 3 4 5 6 7) (100 80 1)" in texto
    assert "type patch" in texto
    assert "type empty" not in texto  # snappy no admite empty de fondo
    assert "inlet" in texto and "outlet" in texto
    assert "frontAndBack" in texto


def test_surface_features_dict(tmp_path):
    """El dict surfaceFeatures lista walls.stl con includedAngle 150."""
    from malla_snappy import texto_surface_features_dict
    texto = texto_surface_features_dict()
    assert '"walls.stl"' in texto
    assert "includedAngle   150" in texto
    assert "object      surfaceFeaturesDict" in texto


def test_snappy_dict_niveles_y_punto():
    """El dict snappy refina 3-4 en el perfil, 3 en la estela."""
    texto = texto_snappy_hex_mesh_dict()
    assert "level (4 5)" in texto
    assert "levels ((1.0 6))" in texto
    assert "cajaBA" in texto
    assert "cajaEstela" in texto
    assert "levels ((1.0 3))" in texto
    assert "locationInMesh (-5 0 0.05)" in texto
    assert "addLayers       true" in texto
    assert "nSurfaceLayers 20" in texto
    assert 'file        "walls.stl"' in texto
    assert "type        triSurface;" in texto


def test_functions_trae_direcciones_cinco_grados():
    """forceCoeffs usa liftDir/dragDir de 5 grados y Aref 0.1 m2."""
    texto = texto_functions()
    assert "liftDir         (-0.08716" in texto or "liftDir         (-0.08715" in texto
    assert "dragDir         (0.99619" in texto
    assert "Aref            0.1" in texto
    assert "rhoInf          1.204" in texto
    assert "magUInf         10" in texto
    assert 'libs            ("libforces.so")' in texto


def test_control_dict_simple_frente_a_pimple():
    """NACA usa SIMPLE 800 iter; romos usan PIMPLE dt 0.004 hasta 3 s."""
    simple = texto_control_dict(False)
    assert "endTime         800" in simple
    assert "deltaT          1" in simple
    transitorio = texto_control_dict(True)
    assert "endTime         3" in transitorio
    assert "deltaT          0.004" in transitorio
    assert "writeInterval   25" in transitorio  # 25 pasos = 0.1 s
    assert "incompressibleFluid" in simple and "incompressibleFluid" in transitorio


def test_fv_solution_trae_p_final():
    """fvSolution incluye pFinal: PIMPLE lo exige en el último corrector."""
    assert "pFinal" in texto_fv_solution(True)
    assert "pFinal" in texto_fv_solution(False)
    assert "UFinal" in texto_fv_solution(True)
    assert "kFinal" in texto_fv_solution(True)
    assert "omegaFinal" in texto_fv_solution(True)
    assert "nOuterCorrectors 2" in texto_fv_solution(True)


def test_momentum_transport_laminar_en_romos():
    """Romos: laminar; NACA: RAS k-omega SST; PIMPLE laminar sin k/omega."""
    assert "simulationType laminar" in texto_momentum_transport(True)
    sst = texto_momentum_transport(False)
    assert "simulationType RAS" in sst
    assert "kOmegaSST" in sst
    assert '"(k|omega)"' in texto_fv_solution(True, False)
    assert '"(k|omega)"' not in texto_fv_solution(True, True)


def test_campo_u_rampa_en_transitorios():
    """Transitorios: reposo inicial + rampa 0→10 m/s; fijos: 10 m/s."""
    fijo = texto_campo_u(False)
    assert "freestreamVelocity" in fijo
    assert "(10.000000 0 0)" in fijo
    variable = texto_campo_u(True)
    assert "uniformFixedValue" in variable
    assert "uniformValue    table" in variable
    assert "(0.5 (10 0 0))" in variable
    assert "value           uniform (0 0 0)" in variable
    assert "internalField   uniform (0 0 0)" in variable
