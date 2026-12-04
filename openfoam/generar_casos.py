"""Genera los cinco casos OpenFOAM 13 de perfiles-aerodinamicos.

    Para cada perfil de openfoam/perfiles.py escribe un caso completo en
    runs/<clave>/ con:

    - Malla snappyHexMesh 2D (openfoam/malla_snappy.py): fondo cartesiano
      100x80x1 (0.25 m), STL del perfil extruido, refinamiento de
      superficie nivel 4-5, caja de estela nivel 3 y caja del borde
      de ataque nivel 6. La malla C
      estructurada de blockMesh se abandonó (véase docs/modelo.md §8:
      55 caras mal orientadas en el borde de salida, no-ortogonalidad
      media de 46 grados y divergencia inmediata del SIMPLE).
    - 0/{U,p,k,omega,nut}, constant/{momentumTransport,physicalProperties},
      system/{controlDict,fvSchemes,fvSolution}: solver incompressibleFluid
      de OpenFOAM 13 lanzado con foamRun; k-omega SST en los NACA y
      laminar en los romos (el SST explota en la esquina viva de 90°);
      funciones forceCoeffs y forces (rhoInf 1.204, Aref 0.1 m2,
      lRef 1 m).
    - Perfiles 1-3 (NACA): SIMPLE estacionario, 800 iteraciones.
      Perfiles 4-5 (rectángulo, diamante): PIMPLE transitorio, dt 0.004 s
      hasta 3 s (750 pasos), escritura cada 0.1 s (el desprendimiento no
      es estacionario; las fuerzas se promedian en t = 1.5-3 s), con
      rampa de velocidad 0→10 m/s en 0,5 s y campo inicial en reposo.

    Uso: python3 openfoam/generar_casos.py [--salida runs]

    Supuestos y límites:
    - Con 8 capas prismáticas de snappy (primera capa ~0.002 m, y+ ~70)
      y nutUSpaldingWallFunction (ley de Spalding, válida en todo el
      rango de y+). Sin capas, la primera celda (~0.016 m, y+ ~450)
      daba en naca0012 Cl = -0.19 y Cd = 0.023 (véase docs/modelo.md §8).
    - La malla es 2D real (empty delante/detrás tras snappy); el Allrun
      la convierte y verifica con checkMesh.
"""

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from malla_snappy import generar_malla
from perfiles import (A_REF, ALFA_GRADOS, CUERDA, K_INICIAL, NUT_INICIAL,
                      OMEGA_INICIAL, PERFILES, RHO, U_INF,
                      direcciones_fuerza)

CABECERA = """/*--------------------------------*- C++ -*----------------------------------*\\
  =========                 |
  \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\\\    /   O peration     | Website:  https://openfoam.org
    \\\\  /     A nd           | Version:  13
     \\\\/     M anipulation  |
\\*---------------------------------------------------------------------------*/
"""


def _dict_cabecera(clase, objeto, ubicacion):
    """Devuelve la cabecera FoamFile de un diccionario OpenFOAM.

    Parámetros: clase (p. ej. 'volVectorField'), objeto (nombre del
    archivo) y ubicacion ('0', 'constant' o 'system').
    Devuelve la cadena de cabecera con el formato estándar.
    """
    return (CABECERA + "FoamFile\n{\n    format      ascii;\n"
            "    class       %s;\n    location    \"%s\";\n"
            "    object      %s;\n}\n// * * * * * * * * * * * * * * * * * * * "
            "* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * "
            "* * * * * * * * * //\n\n" % (clase, ubicacion, objeto))


def _campo(nombre, clase, dimensiones, interno, bordes):
    """Devuelve el texto de un campo inicial 0/<nombre>.

    Parámetros: nombre, clase, dimensiones (cadena de 7 enteros),
    interno (valor del internalField) y bordes (dict parche -> texto de
    la condición de contorno). Devuelve el contenido completo.
    """
    texto = _dict_cabecera(clase, nombre, "0")
    texto += "dimensions      %s;\n\n" % dimensiones
    texto += "internalField   uniform %s;\n\n" % interno
    texto += "boundaryField\n{\n"
    for parche, condicion in bordes.items():
        texto += "    %s\n    {\n%s    }\n\n" % (parche, condicion)
    texto += "}\n\n// ************************************************************************* //\n"
    return texto


def texto_campo_u(transitorio=False):
    """Devuelve el texto de 0/U.

    Parámetros: transitorio (True para rectángulo/diamante: el campo
    inicial es reposo (0,0,0) y la entrada rampa de 0 a 10 m/s en
    0,5 s con uniformFixedValue y tabla inline — sin rampa, el
    arranque impulsivo contra la esquina viva de 90° explotaba
    PIMPLE en el primer paso, Cl = 3,8; False: corriente libre
    10 m/s en +x). La salida sigue freestreamVelocity (valor
    10 m/s en +x).
    """
    if transitorio:
        cond_inlet = ("        type            uniformFixedValue;\n"
                      "        uniformValue    table\n"
                      "        (\n"
                      "            (0 (0 0 0))\n"
                      "            (0.5 (10 0 0))\n"
                      "            (3 (10 0 0))\n"
                      "        );\n"
                      "        value           uniform (0 0 0);\n")
        cond_outlet = ("        type            freestreamVelocity;\n"
                       "        freestreamValue uniform (10 0 0);\n")
        interno = "(0 0 0)"
    else:
        cond = ("        type            freestreamVelocity;\n"
                "        freestreamValue $internalField;\n")
        cond_inlet = cond
        cond_outlet = cond
        interno = "(%.6f 0 0)" % U_INF
    bordes = {
        "inlet": cond_inlet,
        "outlet": cond_outlet,
        "walls": "        type            noSlip;\n",
        "frontAndBack": "        type            empty;\n",
    }
    return _campo("U", "volVectorField", "[0 1 -1 0 0 0 0]",
                  interno, bordes)


def texto_campo_p():
    """Devuelve el texto de 0/p (presión cinemática, uniforme 0)."""
    cond = ("        type            freestreamPressure;\n"
            "        freestreamValue $internalField;\n")
    bordes = {
        "inlet": cond,
        "outlet": cond,
        "walls": "        type            zeroGradient;\n",
        "frontAndBack": "        type            empty;\n",
    }
    return _campo("p", "volScalarField", "[0 2 -2 0 0 0 0]", "0", bordes)


def texto_campo_k():
    """Devuelve el texto de 0/k (k-omega SST, k de entrada 0.00375)."""
    bordes = {
        "inlet": "        type            fixedValue;\n        value           $internalField;\n",
        "outlet": ("        type            inletOutlet;\n"
                   "        inletValue      $internalField;\n"
                   "        value           $internalField;\n"),
        "walls": ("        type            kqRWallFunction;\n"
                  "        value           uniform 1e-10;\n"),
        "frontAndBack": "        type            empty;\n",
    }
    return _campo("k", "volScalarField", "[0 2 -2 0 0 0 0]",
                  "%.6g" % K_INICIAL, bordes)


def texto_campo_omega():
    """Devuelve el texto de 0/omega (omega de entrada 1.6 1/s)."""
    bordes = {
        "inlet": "        type            fixedValue;\n        value           $internalField;\n",
        "outlet": ("        type            inletOutlet;\n"
                   "        inletValue      $internalField;\n"
                   "        value           $internalField;\n"),
        "walls": ("        type            omegaWallFunction;\n"
                  "        value           $internalField;\n"),
        "frontAndBack": "        type            empty;\n",
    }
    return _campo("omega", "volScalarField", "[0 0 -1 0 0 0 0]",
                  "%.6g" % OMEGA_INICIAL, bordes)


def texto_campo_nut():
    """Devuelve el texto de 0/nut (nut de entrada 0.00234 m2/s)."""
    bordes = {
        "inlet": "        type            fixedValue;\n        value           $internalField;\n",
        "outlet": ("        type            inletOutlet;\n"
                   "        inletValue      $internalField;\n"
                   "        value           $internalField;\n"),
        "walls": ("        type            nutUSpaldingWallFunction;\n"
                  "        value           uniform 0;\n"),
        "frontAndBack": "        type            empty;\n",
    }
    return _campo("nut", "volScalarField", "[0 2 -1 0 0 0 0]",
                  "%.6g" % NUT_INICIAL, bordes)


def texto_momentum_transport(laminar=False):
    """Devuelve constant/momentumTransport.

    Parámetros: laminar (True: sin modelo de turbulencia, para los
    perfiles romos — el k-omega SST explota en la esquina viva de
    90° aunque haya rampa de velocidad; el arrastre de un cuerpo
    romo es de presión por separación forzada y el laminar lo
    captura; False: RAS k-omega SST).
    """
    texto = _dict_cabecera("dictionary", "momentumTransport", "constant")
    if laminar:
        texto += ("simulationType laminar;\n\n"
                  "// ************************************************************************* //\n")
        return texto
    texto += ("simulationType RAS;\n\nRAS\n{\n"
              "    model           kOmegaSST;\n\n"
              "    turbulence      on;\n\n"
              "    printCoeffs     on;\n}\n\n"
              "// ************************************************************************* //\n")
    return texto


def texto_physical_properties():
    """Devuelve constant/physicalProperties (rho 1.204, nu 1.516e-5)."""
    texto = _dict_cabecera("dictionary", "physicalProperties", "constant")
    texto += ("viscosityModel  constant;\n\n"
              "rho             [1 -3 0 0 0 0 0] %.6g;\n\n"
              "nu              [0 2 -1 0 0 0 0] %.6g;\n\n"
              "// ************************************************************************* //\n"
              % (RHO, 1.516e-5))
    return texto


def texto_functions():
    """Devuelve el bloque functions (forces + forceCoeffs) del controlDict.

    Usa rhoInf 1.204 kg/m3, Aref 0.1 m2, lRef 1 m, CofR en cuarto de
    cuerda (0.25, 0, 0) y las direcciones de sustentación/resistencia
    para 5 grados de ataque. Devuelve la cadena del subdiccionario.
    """
    lift, drag = direcciones_fuerza(ALFA_GRADOS)
    fmt = lambda d: "(%.7f %.7f %.7f)" % d
    return ("""functions
{
    forces
    {
        type            forces;
        libs            ("libforces.so");
        patches         (walls);
        rho             rhoInf;
        rhoInf          %.6g;
        CofR            (0.25 0 0);
    }

    forceCoeffs
    {
        type            forceCoeffs;
        libs            ("libforces.so");
        patches         (walls);
        rho             rhoInf;
        rhoInf          %.6g;
        CofR            (0.25 0 0);
        liftDir         %s;
        dragDir         %s;
        pitchAxis       (0 0 1);
        magUInf         %.6g;
        lRef            %.6g;
        Aref            %.6g;
    }
}
""" % (RHO, RHO, fmt(lift), fmt(drag), U_INF, CUERDA, A_REF))


def texto_control_dict(transitorio):
    """Devuelve system/controlDict (SIMPLE o PIMPLE según el perfil).

    Parámetros: transitorio (True para rectángulo/diamante: PIMPLE,
    dt 0.004 s hasta 3 s, escritura cada 0.1 s; False para los NACA:
    SIMPLE, 800 iteraciones, escritura cada 100). Devuelve el texto.
    """
    texto = _dict_cabecera("dictionary", "controlDict", "system")
    if transitorio:
        texto += ("solver          incompressibleFluid;\n\n"
                  "startFrom       startTime;\n\nstartTime       0;\n\n"
                  "stopAt          endTime;\n\nendTime         3;\n\n"
                  "deltaT          0.004;\n\n"
                  "writeControl    timeStep;\n\nwriteInterval   25;\n\n"
                  "purgeWrite      0;\n\nwriteFormat     ascii;\n\n"
                  "writePrecision  6;\n\nwriteCompression off;\n\n"
                  "timeFormat      general;\n\ntimePrecision   6;\n\n"
                  "runTimeModifiable true;\n\n")
    else:
        texto += ("solver          incompressibleFluid;\n\n"
                  "startFrom       startTime;\n\nstartTime       0;\n\n"
                  "stopAt          endTime;\n\nendTime         800;\n\n"
                  "deltaT          1;\n\n"
                  "writeControl    timeStep;\n\nwriteInterval   100;\n\n"
                  "purgeWrite      0;\n\nwriteFormat     ascii;\n\n"
                  "writePrecision  6;\n\nwriteCompression off;\n\n"
                  "timeFormat      general;\n\ntimePrecision   6;\n\n"
                  "runTimeModifiable true;\n\n")
    texto += texto_functions()
    texto += "\n// ************************************************************************* //\n"
    return texto


def texto_fv_schemes(transitorio):
    """Devuelve system/fvSchemes (steadyState o Euler en ddt).

    Parámetros: transitorio (True usa Euler; False steadyState).
    Esquemas de segundo orden (linearUpwind + corrected), válidos con
    la malla snappy ortogonal; la malla C anterior los hacía diverger.
    Incluye div(div(phi,U)) para poder inicializar con potentialFoam.
    """
    texto = _dict_cabecera("dictionary", "fvSchemes", "system")
    ddt = "Euler" if transitorio else "steadyState"
    texto += ("""ddtSchemes
{
    default         %s;
}

gradSchemes
{
    default         Gauss linear;
}

divSchemes
{
    default         none;
    div(phi,U)      bounded Gauss linearUpwind grad(U);
    div(phi,k)      bounded Gauss upwind;
    div(phi,omega)  bounded Gauss upwind;
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
    div(div(phi,U)) Gauss linear;
}

laplacianSchemes
{
    default         Gauss linear corrected;
}

interpolationSchemes
{
    default         linear;
}

snGradSchemes
{
    default         corrected;
}

wallDist
{
    method          meshWave;
}

// ************************************************************************* //
""" % ddt)
    return texto


def texto_fv_solution(transitorio, laminar=False):
    """Devuelve system/fvSolution (SIMPLE o PIMPLE según el perfil).

    Parámetros: transitorio (True usa PIMPLE con 2 correctores externos
    e internos y 1 no-ortogonal; False usa SIMPLE con control de
    residuos 1e-5 y 1 corrector no-ortogonal) y laminar (True: el
    residualControl de PIMPLE no lista k/omega, que no existen sin
    modelo de turbulencia). Incluye el solver Phi para potentialFoam
    y pFinal (PIMPLE lo exige en el último corrector externo; SIMPLE
    lo ignora).
    """
    texto = _dict_cabecera("dictionary", "fvSolution", "system")
    texto += """solvers
{
    p
    {
        solver          GAMG;
        tolerance       1e-06;
        relTol          0.1;
        smoother        GaussSeidel;
    }

    Phi
    {
        solver          GAMG;
        tolerance       1e-06;
        relTol          0.1;
        smoother        GaussSeidel;
    }

    pFinal
    {
        $p;
        relTol          0;
    }

    U
    {
        solver          smoothSolver;
        smoother        GaussSeidel;
        nSweeps         2;
        tolerance       1e-08;
        relTol          0.1;
    }

    UFinal
    {
        $U;
        relTol          0;
    }

    k
    {
        solver          smoothSolver;
        smoother        GaussSeidel;
        nSweeps         2;
        tolerance       1e-08;
        relTol          0.1;
    }

    kFinal
    {
        $k;
        relTol          0;
    }

    omega
    {
        solver          smoothSolver;
        smoother        GaussSeidel;
        nSweeps         2;
        tolerance       1e-08;
        relTol          0.1;
    }

    omegaFinal
    {
        $omega;
        relTol          0;
    }
}

"""
    if transitorio:
        control_k_omega = ('        "(k|omega)"     1e-5;\n'
                           if not laminar else '')
        texto += """PIMPLE
{
    momentumPredictor yes;
    nOuterCorrectors 2;
    nCorrectors     2;
    nNonOrthogonalCorrectors 1;
    pRefCell        0;
    pRefValue       0;

    residualControl
    {
        p               1e-5;
        U               1e-5;
%s    }
}

relaxationFactors
{
    equations
    {
        ".*"            1;
    }
}
""" % control_k_omega
    else:
        texto += """SIMPLE
{
    nNonOrthogonalCorrectors 1;
    pRefCell        0;
    pRefValue       0;

    residualControl
    {
        p               1e-5;
        U               1e-5;
        "(k|omega)"     1e-5;
    }
}

relaxationFactors
{
    fields
    {
        p               0.3;
    }
    equations
    {
        U               0.7;
        "(k|omega)"     0.7;
    }
}
"""
    texto += "\n// ************************************************************************* //\n"
    return texto


def generar_caso(clave, raiz):
    """Genera el caso completo de un perfil bajo raiz/<clave>/.

    Parámetros: clave (una de PERFILES), raiz (Path del directorio de
    casos). Devuelve el Path del caso creado. Escribe la malla snappy
    (STL + diccionarios) y los diccionarios 0/constant/system.
    Sobrescribe los diccionarios si ya existen; no borra directorios
    de tiempo ni la malla generada.
    """
    info = PERFILES[clave]
    caso, n_tri = generar_malla(clave, raiz)
    (caso / "0").mkdir(parents=True, exist_ok=True)
    (caso / "constant").mkdir(parents=True, exist_ok=True)
    (caso / "0" / "U").write_text(texto_campo_u(info["transitorio"]))
    (caso / "0" / "p").write_text(texto_campo_p())
    if not info["laminar"]:
        (caso / "0" / "k").write_text(texto_campo_k())
        (caso / "0" / "omega").write_text(texto_campo_omega())
    (caso / "0" / "nut").write_text(texto_campo_nut())
    (caso / "constant" / "momentumTransport").write_text(
        texto_momentum_transport(info["laminar"]))
    (caso / "constant" / "physicalProperties").write_text(
        texto_physical_properties())
    (caso / "system" / "controlDict").write_text(
        texto_control_dict(info["transitorio"]))
    (caso / "system" / "fvSchemes").write_text(
        texto_fv_schemes(info["transitorio"]))
    (caso / "system" / "fvSolution").write_text(
        texto_fv_solution(info["transitorio"], info["laminar"]))
    return caso, n_tri


def main():
    """Genera los cinco casos y resume el tipo de solver en stdout.

    Parámetros: --salida (directorio de casos, por defecto runs junto
    a este archivo). Devuelve 0 si todo se escribió bien.
    """
    parser = argparse.ArgumentParser(description="Genera los casos OpenFOAM")
    parser.add_argument("--salida", type=Path, default=None)
    args = parser.parse_args()
    raiz_proyecto = Path(__file__).resolve().parents[1]
    salida = args.salida or (raiz_proyecto / "runs")
    for clave in PERFILES:
        caso, n_tri = generar_caso(clave, salida)
        info = PERFILES[clave]
        print("caso %s (%s): %s [%s, %d triángulos STL]" % (
            clave, info["nombre"], caso,
            "PIMPLE transitorio" if info["transitorio"] else "SIMPLE",
            n_tri))
    print("Re = %.4g (U=%.6g m/s, c=%.6g m, nu=%.6g m2/s)"
          % (U_INF * CUERDA / 1.516e-5, U_INF, CUERDA, 1.516e-5))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
