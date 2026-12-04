"""Malla snappyHexMesh 2D para los cinco perfiles.

    Sustituye a la malla C estructurada de blockMesh (véase docs/modelo.md
    §8: aquella daba 55 caras mal orientadas en el borde de salida, una
    no-ortogonalidad media de 46 grados y divergencia inmediata del
    SIMPLE incluso con esquemas estables). snappyHexMesh corta el perfil
    de una malla cartesiana de fondo: las celdas son hexágonos
    ortogonales por construcción y el perfil queda como parche `walls`.

    El flujo por perfil es: blockMesh (fondo) -> surfaceFeatures
    (aristas vivas, utilidad OF13 que sustituye a surfaceFeatureExtract)
    -> snappyHexMesh (castellated + snap + 8 capas prismáticas sobre
    `walls`; funciones de pared de Spalding) -> convertir
    delante/detrás a `empty` (la malla tiene una celda en z).

    Uso: python3 openfoam/malla_snappy.py [--salida runs]

    Supuestos y límites:
    - La malla de fondo es un rectángulo x [-10, 15], y [-10, 10],
      z [0, 1] con 100x80x1 celdas (0.25 m). El refinamiento de
      superficie (nivel 4-5) deja celdas de ~0.016-0.0078 m junto al
      perfil; las 8 capas prismáticas dejan la primera capa en
      ~0.002 m (y+ ~70, cubierto por nutUSpaldingWallFunction).
    - El STL es la extrusión del polígono del perfil (convexo en los
      cinco casos: la triangulación de las tapas es un abanico) de
      z = -1 a z = 2, más allá del dominio z [0, 1], para que las tapas
      no contaminen los planos delantero/trasero (véase la nota sobre
      STL_Z_MIN/STL_Z_MAX).
    - El punto locationInMesh (-5, 0, 0.05) está en el fluido, aguas
      arriba del perfil.
    - Envergadura (luz en z) de 0.1 m: snappy refina isotrópicamente y
      una luz de 1 m multiplicaba por 10 las celdas sin aportar nada
      al flujo 2D. Aref = cuerda x 0.1 m = 0.1 m2 (los coeficientes no
      dependen de la luz: la fuerza escala con ella).
    - Caja del borde de ataque (nivel 6, celdas de 0.0039 m) alrededor
      del borde de ataque: sin ella el radio del borde de ataque
      (0.016 m) quedaba facetado en 2-3 segmentos y el pico de succión
      salía débil (Cl = 0.30 en vez de ~0.55 en naca0012).
"""

import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from perfiles import PERFILES, perfil_girado

# Malla de fondo (metros y celdas).
X_MIN, X_MAX = -10.0, 15.0
Y_MIN, Y_MAX = -10.0, 10.0
Z_MIN, Z_MAX = 0.0, 0.1
NX, NY = 100, 80

# Extrusión del STL: más allá del dominio en z para que las tapas
# queden fuera de la malla de fondo. Si las tapas cayeran en z = 0 y
# z = 0.1, snappy las convertiría en caras `walls` sobre los planos
# delantero/trasero y checkMesh fallaría el chequeo 2D («faces on
# empty patches is not divisible by the number of cells»).
STL_Z_MIN, STL_Z_MAX = -1.0, 2.0

# Refinamiento snappy.
NIVEL_SUPERFICIE = (4, 5)   # (mínimo, máximo) junto al perfil
NIVEL_ESTELA = 3            # en la caja de estela x [0, 8], y [-0.6, 0.6]
NIVEL_BORDE_ATAQUE = 6      # en la caja del borde de ataque (radio
                            # del borde de ataque 0.016 m: nivel 6 deja
                            # celdas de 0.0039 m, ~4 por radio)
CAJA_ESTELA = ((0.0, -0.6, -0.5), (8.0, 0.6, 0.6))
CAJA_BORDE_ATAQUE = ((-0.05, -0.06, -0.5), (0.15, 0.1, 0.6))

CABECERA = """/*--------------------------------*- C++ -*----------------------------------*\\
  =========                 |
  \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\\\    /   O peration     | Website:  https://openfoam.org
    \\\\  /     A nd           | Version:  13
     \\\\/     M anipulation  |
\\*---------------------------------------------------------------------------*/
"""


def escribir_stl(poligono, ruta):
    """Escribe el STL ascii de la extrusión del polígono dado.

    Parámetros: poligono (array (n, 2) en metros, cerrado o abierto,
    convexo), ruta (Path del .stl). El sólido se llama `walls` para que
    snappyHexMesh cree el parche con ese nombre. Devuelve el número de
    triángulos escritos. Las tapas se triangulan en abanico desde el
    primer vértice (válido porque los cinco polígonos son convexos).
    """
    pol = np.asarray(poligono, dtype=float)
    if np.allclose(pol[0], pol[-1]):
        pol = pol[:-1]
    n = len(pol)
    # El polígono de perfiles.py es horario; el STL necesita antihorario
    # para que las normales laterales apunten hacia fuera del sólido.
    x, y = pol[:, 0], pol[:, 1]
    area_firmada = 0.5 * float(np.dot(x, np.roll(y, -1))
                               - np.dot(y, np.roll(x, -1)))
    if area_firmada < 0:
        pol = pol[::-1].copy()
    triangulos = []

    def tri(a, b, c):
        """Añade un triángulo (3 puntos 3D) a la lista."""
        triangulos.append((tuple(a), tuple(b), tuple(c)))

    def normal(a, b, c):
        """Devuelve la normal unitaria del triángulo (a, b, c)."""
        v1 = np.asarray(b) - np.asarray(a)
        v2 = np.asarray(c) - np.asarray(a)
        nrm = np.cross(v1, v2)
        norma = np.linalg.norm(nrm)
        return tuple(nrm / norma) if norma > 0 else (0.0, 0.0, 0.0)

    for i in range(n):
        j = (i + 1) % n
        p0 = (pol[i][0], pol[i][1], STL_Z_MIN)
        p1 = (pol[j][0], pol[j][1], STL_Z_MIN)
        p2 = (pol[j][0], pol[j][1], STL_Z_MAX)
        p3 = (pol[i][0], pol[i][1], STL_Z_MAX)
        # Cara lateral: el exterior queda a la derecha al recorrer el
        # polígono en sentido antihorario, así que el orden es p0,p1,p2.
        tri(p0, p1, p2)
        tri(p0, p2, p3)
    for i in range(1, n - 1):
        # Tapa inferior (z = STL_Z_MIN, normal -z) y superior (+z).
        abajo = ((pol[0][0], pol[0][1], STL_Z_MIN),
                 (pol[i + 1][0], pol[i + 1][1], STL_Z_MIN),
                 (pol[i][0], pol[i][1], STL_Z_MIN))
        arriba = ((pol[0][0], pol[0][1], STL_Z_MAX),
                  (pol[i][0], pol[i][1], STL_Z_MAX),
                  (pol[i + 1][0], pol[i + 1][1], STL_Z_MAX))
        tri(*abajo)
        tri(*arriba)
    lineas = ["solid walls"]
    for t in triangulos:
        nx, ny, nz = normal(*t)
        lineas.append("  facet normal %.6g %.6g %.6g" % (nx, ny, nz))
        lineas.append("    outer loop")
        for p in t:
            lineas.append("      vertex %.6f %.6f %.6f" % p)
        lineas.append("    endloop")
        lineas.append("  endfacet")
    lineas.append("endsolid walls")
    Path(ruta).write_text("\n".join(lineas) + "\n")
    return len(triangulos)


def area_poligono(poligono):
    """Devuelve el área del polígono por la fórmula de la lazada.

    Parámetros: poligono (array (n, 2) en metros). Devuelve el área en
    m2 (positiva). Se usa en los tests para validar el STL.
    """
    pol = np.asarray(poligono, dtype=float)
    x, y = pol[:, 0], pol[:, 1]
    return 0.5 * abs(float(np.dot(x, np.roll(y, -1))
                           - np.dot(y, np.roll(x, -1))))


def texto_block_mesh_fondo():
    """Devuelve el blockMeshDict de la malla cartesiana de fondo.

    Caja x [-10, 15], y [-10, 10], z [0, 1] con 100x80x1 celdas
    (0.25 m). Parches: inlet (oeste + arriba + abajo), outlet (este) y
    frontAndBack (z). Devuelve el texto completo.
    """
    return (CABECERA + """FoamFile
{
    format      ascii;
    class       dictionary;
    location    "system";
    object      blockMeshDict;
}

convertToMeters 1;

vertices
(
    (%(xmin)g %(ymin)g %(zmin)g)
    (%(xmax)g %(ymin)g %(zmin)g)
    (%(xmax)g %(ymax)g %(zmin)g)
    (%(xmin)g %(ymax)g %(zmin)g)
    (%(xmin)g %(ymin)g %(zmax)g)
    (%(xmax)g %(ymin)g %(zmax)g)
    (%(xmax)g %(ymax)g %(zmax)g)
    (%(xmin)g %(ymax)g %(zmax)g)
);

blocks
(
    hex (0 1 2 3 4 5 6 7) (%(nx)d %(ny)d 1) simpleGrading (1 1 1)
);

boundary
(
    inlet
    {
        type patch;
        faces ( (0 3) (0 0) (0 2) );
    }
    outlet
    {
        type patch;
        faces ( (0 1) );
    }
    frontAndBack
    {
        type patch;
        faces ( (0 4) (0 5) );
    }
);

// ************************************************************************* //
""" % {"xmin": X_MIN, "xmax": X_MAX, "ymin": Y_MIN, "ymax": Y_MAX,
       "zmin": Z_MIN, "zmax": Z_MAX, "nx": NX, "ny": NY})


def texto_snappy_hex_mesh_dict():
    """Devuelve el system/snappyHexMeshDict del caso.

    Refinamiento de superficie nivel 4-5 en `walls`, caja de estela
    nivel 3, snap activado y 8 capas prismáticas sobre `walls`
    (primera capa ~0.002 m, y+ ~70). La geometría usa el
    formato OF13: `walls { type triSurface; file "walls.stl"; }`.
    Devuelve el texto.
    """
    return (CABECERA + """FoamFile
{
    format      ascii;
    class       dictionary;
    location    "system";
    object      snappyHexMeshDict;
}

castellatedMesh true;
snap            true;
addLayers       true;

geometry
{
    walls
    {
        type        triSurface;
        file        "walls.stl";
    }

    cajaEstela
    {
        type        searchableBox;
        min         (%(exmin)g %(eymin)g %(ezmin)g);
        max         (%(exmax)g %(eymax)g %(ezmax)g);
    }

    cajaBA
    {
        type        searchableBox;
        min         (%(baxmin)g %(baymin)g %(bazmin)g);
        max         (%(baxmax)g %(baymax)g %(bazmax)g);
    }
}

castellatedMeshControls
{
    maxLocalCells 500000;
    maxGlobalCells 1000000;
    minRefinementCells 10;
    maxLoadUnbalance 0.10;
    nCellsBetweenLevels 2;

    features
    (
        {
            file "walls.eMesh";
            level 3;
        }
    );

    refinementSurfaces
    {
        walls
        {
            level (%(smin)d %(smax)d);
        }
    }

    resolveFeatureAngle 30;

    refinementRegions
    {
        cajaEstela
        {
            mode inside;
            levels ((1.0 %(wake)d));
        }

        cajaBA
        {
            mode inside;
            levels ((1.0 %(ba)d));
        }
    }

    locationInMesh (-5 0 0.05);
    allowFreeStandingZoneFaces true;
}

snapControls
{
    nSmoothPatch 3;
    tolerance 2.0;
    nSolveIter 30;
    nRelaxIter 5;
}

addLayersControls
{
    // Grosores relativos al tamaño de la celda sin refinar junto al
    // muro (celda de nivel 4-5: 0.016-0.0078 m). 20 capas, expansión
    // 1.25: primera capa ~8.6e-5 m (y+ ~1-2, régimen low-Re: la
    // primera celda cae en la subcapa viscosa) y espesor total
    // ~0.03 m, que cubre la capa límite (delta ~0.025 m en x = 1 m
    // a Re 6.6e5). Sin funciones de pared en la subcapa: omegaWall-
    // Function da en la pared omega ~ 6*nu/(beta*y^2), cuya
    // disipación frena el k espurio del punto de remanso que con
    // 8 capas (y+ ~70) inundaba la capa límite (k_med 6.3, Cd 0.086
    // en vez de ~0.01 en naca0012).
    relativeSizes true;

    layers
    {
        walls
        {
            nSurfaceLayers 20;
        }
    }

    expansionRatio 1.25;
    finalLayerThickness 0.77;
    minThickness 0.01;   // 0.01 x celda local: permite la primera capa
                         // de ~8.6e-5 m; con 0.1 snappy la recortaba
                         // a 7.8e-4 m y el y+ quedaba en ~58 (v3).
    nGrow 0;
    featureAngle 60;
    slipFeatureAngle 30;
    nRelaxIter 3;
    nSmoothSurfaceNormals 1;
    nSmoothNormals 3;
    nSmoothThickness 10;
    maxFaceThicknessRatio 0.5;
    maxThicknessToMedialRatio 0.3;
    minMedianAxisAngle 90;
    nBufferCellsNoExtrude 0;
    nLayerIter 75;
    nRelaxedIter 20;
}

meshQualityControls
{
    maxNonOrtho 65;
    maxBoundarySkewness 20;
    maxInternalSkewness 4;
    maxConcave 80;
    minVol -1e30;
    minTetQuality -1;
    minTwist 0.01;
    minDeterminant 0.001;
    minFaceWeight 0.05;
    minVolRatio 0.01;
    nSmoothScale 4;
    errorReduction 0.75;
    relaxed
    {
        maxNonOrtho 75;
    }
}

mergeTolerance 1e-6;

// ************************************************************************* //
""" % {"exmin": CAJA_ESTELA[0][0], "eymin": CAJA_ESTELA[0][1],
       "ezmin": CAJA_ESTELA[0][2], "exmax": CAJA_ESTELA[1][0],
       "eymax": CAJA_ESTELA[1][1], "ezmax": CAJA_ESTELA[1][2],
       "smin": NIVEL_SUPERFICIE[0], "smax": NIVEL_SUPERFICIE[1],
       "wake": NIVEL_ESTELA, "ba": NIVEL_BORDE_ATAQUE,
       "baxmin": CAJA_BORDE_ATAQUE[0][0],
       "baymin": CAJA_BORDE_ATAQUE[0][1],
       "bazmin": CAJA_BORDE_ATAQUE[0][2],
       "baxmax": CAJA_BORDE_ATAQUE[1][0],
       "baymax": CAJA_BORDE_ATAQUE[1][1],
       "bazmax": CAJA_BORDE_ATAQUE[1][2]})


def texto_surface_features_dict():
    """Devuelve system/surfaceFeaturesDict (utilidad surfaceFeatures).

    En OpenFOAM 13 surfaceFeatureExtract está obsoleta y la sustituye
    surfaceFeatures, con este dict (surfaces + includedAngle). Escribe
    walls.eMesh, que snappyHexMesh lee para refinar los bordes vivos.
    """
    return (CABECERA + """FoamFile
{
    format      ascii;
    class       dictionary;
    location    "system";
    object      surfaceFeaturesDict;
}

surfaces
(
    "walls.stl"
);

// Extrae un borde vivo cuando el ángulo entre caras < includedAngle
includedAngle   150;

trimFeatures
{
    minElem         10;
}

writeObj        yes;

// ************************************************************************* //
""")


def generar_malla(clave, raiz):
    """Genera la malla snappy del perfil bajo raiz/<clave>/.

    Parámetros: clave (una de PERFILES), raiz (Path del directorio de
    casos). Escribe constant/triSurface/walls.stl, system/blockMeshDict
    (fondo), system/snappyHexMeshDict y system/surfaceFeaturesDict.
    Devuelve (caso, n_triángulos). No ejecuta OpenFOAM (eso lo hace
    Allrun).
    """
    _, _, pol = perfil_girado(clave)
    caso = Path(raiz) / clave
    (caso / "constant" / "triSurface").mkdir(parents=True, exist_ok=True)
    (caso / "system").mkdir(parents=True, exist_ok=True)
    n_tri = escribir_stl(pol, caso / "constant" / "triSurface" / "walls.stl")
    (caso / "system" / "blockMeshDict").write_text(texto_block_mesh_fondo())
    (caso / "system" / "snappyHexMeshDict").write_text(
        texto_snappy_hex_mesh_dict())
    (caso / "system" / "surfaceFeaturesDict").write_text(
        texto_surface_features_dict())
    return caso, n_tri


def main():
    """Genera las mallas de los cinco perfiles y resume triángulos."""
    parser = argparse.ArgumentParser(description="Genera las mallas snappy")
    parser.add_argument("--salida", type=Path, default=None)
    args = parser.parse_args()
    raiz_proyecto = Path(__file__).resolve().parents[1]
    salida = args.salida or (raiz_proyecto / "runs")
    for clave in PERFILES:
        caso, n_tri = generar_malla(clave, salida)
        print("malla %s: %s (%d triángulos)" % (clave, caso, n_tri))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
