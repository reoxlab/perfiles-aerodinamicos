"""Geometría de los cinco perfiles 2D del proyecto perfiles-aerodinamicos.

    Define los cinco perfiles con la MISMA cuerda (1 m) y el MISMO ángulo
    de ataque (5 grados), girados alrededor del punto de cuarto de cuerda
    (0.25, 0) m:

    1. NACA 0012 — delgado aerodinámico (espesor 12 %).
    2. NACA 0024 — grueso aerodinámico (espesor 24 %).
    3. NACA 0018 — moderadamente grueso aerodinámico (espesor 18 %).
    4. Rectángulo romo — 1.00 x 0.12 m, bordes vivos.
    5. Diamante (rombo) — espesor máximo 12 % en el 50 % de la cuerda.

    Condiciones de flujo comunes (véase docs/modelo.md):
    aire a 20 C, rho = 1.204 kg/m3, nu = 1.516e-5 m2/s, U = 10 m/s,
    Re = U*c/nu ~ 6.6e5, ángulo de ataque 5 grados.

    Supuestos y límites:
    - Los NACA son simétricos de 4 dígitos con la ecuación clásica de
      espesor y coeficiente de borde de salida ABIERTO (-0.1015): el
      borde de salida tiene un espesor finito (2.5 mm en el 0012, 5 mm
      en el 0024), imprescindible para que blockMesh distinga la cara
      superior de la inferior (con el borde cerrado ambas caras serían
      el mismo quad y blockMesh la marcaría interna).
    - El diamante lleva el mismo truco: punta truncada a 1 mm de
      espesor (0.1 % de la cuerda) para cerrar la malla; el rectángulo
      ya tiene 120 mm de borde de salida.
    - El giro se aplica a todos los puntos del perfil, incluido el borde
      de ataque (0, 0) y el de salida (1, 0).
"""

import math

import numpy as np

# ---------------------------------------------------------------------------
# Condiciones comunes (unidades SI)
# ---------------------------------------------------------------------------
CUERDA = 1.0            # cuerda de todos los perfiles, en metros
ENVERGADURA = 0.1        # luz de la losa 2D en z, en metros (0.1 m en
                         # vez de 1 m: snappy refina isotrópicamente y
                         # una luz de 1 m multiplicaba por 10 las
                         # celdas sin aportar nada al flujo 2D)
A_REF = 0.1              # área de referencia = cuerda x envergadura
U_INF = 10.0            # velocidad de la corriente libre, en m/s
ALFA_GRADOS = 5.0       # ángulo de ataque común, en grados
RHO = 1.204             # densidad del aire a 20 C, en kg/m3
NU = 1.516e-5           # viscosidad cinemática del aire a 20 C, en m2/s
CENTRO_GIRO = (0.25, 0.0)  # punto de cuarto de cuerda, en metros

# Turbulencia de entrada (intensidad 0.5 %, escala 0.07 m; véase modelo.md).
K_INICIAL = 0.00375     # energía cinética turbulenta, en m2/s2
OMEGA_INICIAL = 1.6     # disipación específica, en 1/s
NUT_INICIAL = 0.00234   # viscosidad turbulenta de entrada, en m2/s

# Número de puntos por lado (extrados/intrados) para los splines NACA.
N_PUNTOS_NACA = 21


def reynolds():
    """Devuelve el número de Reynolds Re = U*c/nu (adimensional).

    Parámetros: ninguno (usa las constantes del módulo).
    Devuelve un flotante. Con los valores elegidos da ~6.6e5.
    """
    return U_INF * CUERDA / NU


def _ecuacion_espesor_naca(x, espesor):
    """Devuelve el semiespesor yt(x) de un NACA simétrico de 4 dígitos.

    Parámetros: x (array o flotante, fracción de cuerda 0-1, adimensional),
    espesor (fracción de cuerda, p. ej. 0.12 para NACA 0012).
    Devuelve yt en metros (cuerda 1 m). Usa el coeficiente -0.1036 del
    último término, que cierra el borde de salida (yt(1) = 0).
    """
    x = np.asarray(x, dtype=float)
    return (5.0 * espesor * (0.2969 * np.sqrt(np.maximum(x, 0.0))
                             - 0.1260 * x - 0.3516 * x ** 2
                             + 0.2843 * x ** 3 - 0.1015 * x ** 4))


def _puntos_cuerda(n):
    """Devuelve n posiciones x en [0, 1] con espaciamiento coseno.

    Parámetros: n (número de puntos, entero >= 2).
    Devuelve un array de n flotantes. El espaciamiento coseno concentra
    puntos cerca del borde de ataque y del de salida, donde la curvatura
    es mayor. Caso límite: n < 2 lanza ValueError.
    """
    if n < 2:
        raise ValueError("se necesitan al menos 2 puntos por lado")
    theta = np.linspace(0.0, math.pi, n)
    return 0.5 * (1.0 - np.cos(theta))


def naca_simetrico(espesor, n=N_PUNTOS_NACA):
    """Devuelve las dos caras (extrados, intrados) de un NACA simétrico.

    Parámetros: espesor (fracción de cuerda, p. ej. 0.12), n (puntos por
    lado). Devuelve (sup, inf): dos arrays (n, 2) en metros, del borde de
    ataque (0, 0) al borde de salida (1, +/-yt(1)), SIN girar (el giro
    lo aplica el llamador con girar_puntos). El borde de salida queda
    abierto con el espesor estándar (yt(1) > 0, véase arriba).
    """
    x = _puntos_cuerda(n)
    yt = _ecuacion_espesor_naca(x, espesor)
    sup = np.column_stack([x, yt])
    inf = np.column_stack([x, -yt])
    return sup, inf


def rectangulo(espesor=0.12):
    """Devuelve las dos caras del perfil rectangular romo.

    Parámetros: espesor (altura del rectángulo en metros, 0.12 por
    defecto). Devuelve (sup, inf): la cara superior recorre el borde de
    ataque vertical y la cara superior horizontal hasta la esquina
    (1, +h); la inferior es simétrica hasta (1, -h). El borde de salida
    es el segmento vertical entre ambas esquinas (cara del bloque de
    estela). Los puntos intermedios marcan las esquinas vivas (para
    polilínea, no spline). Sin girar.
    """
    h = espesor / 2.0
    sup = np.array([[0.0, 0.0], [0.0, h], [1.0, h]])
    inf = np.array([[0.0, 0.0], [0.0, -h], [1.0, -h]])
    return sup, inf


def diamante(espesor=0.12):
    """Devuelve las dos caras del perfil en diamante (rombo).

    Parámetros: espesor (espesor máximo en metros, 0.12 por defecto, en
    el 50 % de la cuerda). Devuelve (sup, inf): la cara superior une el
    borde de ataque (0, 0) con el vértice (0.5, h) y con el borde de
    salida (1, +0.0005); la inferior es simétrica. La punta lleva 1 mm
    de espesor para que blockMesh distinga ambas caras (véase el módulo).
    Sin girar.
    """
    h = espesor / 2.0
    sup = np.array([[0.0, 0.0], [0.5, h], [1.0, 0.0005]])
    inf = np.array([[0.0, 0.0], [0.5, -h], [1.0, -0.0005]])
    return sup, inf


def girar_puntos(puntos, grados=ALFA_GRADOS, centro=CENTRO_GIRO):
    """Gira puntos (n, 2) un ángulo en grados alrededor de centro.

    Parámetros: puntos (array (n, 2) en metros), grados (ángulo positivo
    = morro arriba, en grados), centro ((x, y) en metros).
    Devuelve un array (n, 2) en metros con los puntos girados.
    """
    ang = math.radians(grados)
    cos_a, sin_a = math.cos(ang), math.sin(ang)
    # Matriz horaria: un ángulo positivo sube el morro (borde de ataque
    # por encima del borde de salida) y da ángulo de ataque positivo.
    # (La matriz antihoraria habitual baja el morro: ese fue el error
    # de la primera versión, que daba Cl negativo en naca0012.)
    rot = np.array([[cos_a, sin_a], [-sin_a, cos_a]])
    return np.asarray(puntos, dtype=float) @ rot.T + (
        np.asarray(centro, dtype=float)
        - np.asarray(centro, dtype=float) @ rot.T)


def poligono_cerrado(sup, inf):
    """Devuelve el polígono cerrado del perfil para máscaras y dibujo.

    Parámetros: sup, inf (arrays (n, 2) en metros, del borde de ataque
    al de salida). Devuelve un array en metros: extrados de ataque a
    salida, cara del borde de salida, e intrados de salida a ataque sin
    duplicar el borde de ataque final. Se eliminan los vértices
    colineales con sus vecinos (p. ej. el punto medio (0, 0) del borde
    de ataque vertical del rectángulo): un vértice así no cambia la
    forma pero genera triángulos de área cero en el abanico del STL.
    """
    pol = np.vstack([sup, inf[::-1]])[:-1]
    # Quita vértices colineales (|producto vectorial| < 1e-12 m2).
    cambiado = True
    while cambiado and len(pol) > 3:
        cambiado = False
        for i in range(len(pol)):
            anterior = pol[i - 1]
            siguiente = pol[(i + 1) % len(pol)]
            v1 = pol[i] - anterior
            v2 = siguiente - pol[i]
            if abs(v1[0] * v2[1] - v1[1] * v2[0]) < 1e-12:
                pol = np.delete(pol, i, axis=0)
                cambiado = True
                break
    return pol


def punto_en_poligono(px, py, poligono):
    """Decide si puntos (px, py) caen dentro del polígono (ray casting).

    Parámetros: px, py (arrays de coordenadas en metros), poligono
    (array (m, 2) en metros). Devuelve un array booleano con la misma
    forma que px. Los puntos exactamente sobre el borde se consideran
    dentro. Caso límite: polígono con menos de 3 vértices da todo False.
    """
    px = np.asarray(px, dtype=float)
    py = np.asarray(py, dtype=float)
    dentro = np.zeros(px.shape, dtype=bool)
    if len(poligono) < 3:
        return dentro
    x, y = poligono[:, 0], poligono[:, 1]
    n = len(poligono)
    for i in range(n):
        x1, y1 = x[i], y[i]
        x2, y2 = x[(i + 1) % n], y[(i + 1) % n]
        cruza = ((y1 > py) != (y2 > py)) & (
            px < (x2 - x1) * (py - y1) / (y2 - y1 + 1e-300) + x1)
        dentro ^= cruza
    return dentro


# ---------------------------------------------------------------------------
# Catálogo de perfiles (clave -> descripción y constructor sin girar)
# ---------------------------------------------------------------------------
PERFILES = {
    "naca0012": {
        "numero": 1,
        "nombre": "NACA 0012",
        "titulo": "Delgado aerodinámico",
        "constructor": lambda: naca_simetrico(0.12),
        "tipo_borde": "spline",
        "transitorio": False,
        "laminar": False,
    },
    "naca0024": {
        "numero": 2,
        "nombre": "NACA 0024",
        "titulo": "Grueso aerodinámico",
        "constructor": lambda: naca_simetrico(0.24),
        "tipo_borde": "spline",
        "transitorio": False,
        "laminar": False,
    },
    "naca0018": {
        "numero": 3,
        "nombre": "NACA 0018",
        "titulo": "Moderadamente grueso",
        "constructor": lambda: naca_simetrico(0.18),
        "tipo_borde": "spline",
        "transitorio": False,
        "laminar": False,
    },
    "rectangulo": {
        "numero": 4,
        "nombre": "Rectángulo romo",
        "titulo": "Rectangular de bordes romos",
        "constructor": lambda: rectangulo(0.12),
        "tipo_borde": "polyLine",
        "transitorio": True,
        "laminar": True,
    },
    "diamante": {
        "numero": 5,
        "nombre": "Diamante",
        "titulo": "Rombo de bordes afilados",
        "constructor": lambda: diamante(0.12),
        "tipo_borde": "polyLine",
        "transitorio": True,
        "laminar": True,
    },
}


def perfil_girado(clave):
    """Devuelve (sup, inf, poligono) del perfil ya girado a 5 grados.

    Parámetros: clave (una de PERFILES). Devuelve tres arrays (n, 2) en
    metros: extrados e intrados del borde de ataque al de salida, y el
    polígono cerrado. Lanza KeyError si la clave no existe.
    """
    info = PERFILES[clave]
    sup, inf = info["constructor"]()
    sup = girar_puntos(sup)
    inf = girar_puntos(inf)
    return sup, inf, poligono_cerrado(sup, inf)


def direcciones_fuerza(grados=ALFA_GRADOS):
    """Devuelve (lift_dir, drag_dir) unitarios en el marco global.

    Parámetros: grados (ángulo de ataque en grados). Devuelve dos
    tuplas de 3 flotantes: la sustentación es perpendicular a la
    corriente libre (-sin, cos, 0) y la resistencia va con la corriente
    (cos, sin, 0). Con 5 grados: lift (-0.0872, 0.9962, 0).
    """
    ang = math.radians(grados)
    lift = (-math.sin(ang), math.cos(ang), 0.0)
    drag = (math.cos(ang), math.sin(ang), 0.0)
    return lift, drag
