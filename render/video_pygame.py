"""Renderiza los cinco perfiles en un vídeo vertical de Reox Lab.

    Vídeo 1080x1920, 30 fps, ~50 s, sin audio, renderizado EN MAGI
    (pygame headless + ffmpeg). Estructura como el reel de referencia
    (5 paneles apilados, flujo de izquierda a derecha, líneas de
    corriente), con diseño Reox Lab: cabecera con marca y lema, cada
    panel rotulado con nombre y número, escala de color con leyenda y
    unidades (m/s), valores de Cl/Cd por perfil, tarjeta final con el
    ranking de mejor a peor y tarjeta de suscripción al final (lema +
    @reoxlab, solo al final, sin voz). TODO el texto en español y todas
    las unidades en sistema métrico (m/s, m); el crédito «Modelado con
    OpenFOAM» aparece en la cabecera, en la tarjeta de título y en la
    tarjeta final.

    Entradas (resultados/): campos.npz (rejilla + U por perfil e
    instante), streamlines.npz (líneas RK4 por perfil e instante) y
    fuerzas.json (Cl/Cd y ranking). Los perfiles 1-3 son estacionarios
    (un instante); 4-5 ciclan sus 6 instantáneos (t = 1.5-3.0 s).

    Uso: python3 render/video_pygame.py
"""

import json
import os
import socket
import subprocess
import sys
from pathlib import Path

import numpy as np
import pygame

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "openfoam"))
from perfiles import PERFILES, perfil_girado  # noqa: E402

RAIZ = Path(__file__).resolve().parents[1]
FONT = Path("/home/rixuko/.fonts/Montserrat-Variable.ttf")
ANCHO, ALTO, FPS = 1080, 1920, 30
DURACION = 50  # segundos
CARBON, VINO, DORADO, CLARO = "#131315", "#80001E", "#CCA757", "#F7F2EA"
NEGRO = (0, 0, 0)
# Rampa de rapidez 0-15 m/s: azul -> verde -> amarillo -> naranja -> rojo.
RAMPAS = np.array([[28, 70, 170], [18, 150, 90], [245, 205, 60],
                   [235, 115, 30], [195, 40, 35]])
V_MAX = 15.0  # m/s, tope de la escala de color
X_PANEL, W_PANEL, H_PANEL = 32, 1016, 300
Y_CABECERA = 140  # altura de la cabecera, en px
H_ETIQUETA = 36  # altura de la fila de etiqueta de cada panel, en px
PASO_PANEL = H_ETIQUETA + H_PANEL  # 336 px por panel
# Nombres en español para la pantalla (el catálogo trae el nombre).
NOMBRES = {"naca0012": "NACA 0012 · delgado",
           "naca0024": "NACA 0024 · grueso",
           "naca0018": "NACA 0018 · medio",
           "rectangulo": "Rectángulo romo",
           "diamante": "Diamante"}
CLAVES = ["naca0012", "naca0024", "naca0018", "rectangulo", "diamante"]


def texto(lienzo, fuentes, mensaje, x, y, puntos, color=CLARO,
          centro=False, derecha=False):
    """Dibuja mensaje en (x, y) en píxeles.

    Parámetros: lienzo, fuentes (caché de fuentes), mensaje, x, y,
    puntos (tamaño en puntos), color; centro centra el texto en x y
    derecha alinea su borde derecho en x (ambos no a la vez). Devuelve
    el ancho del texto dibujado, en píxeles.
    """
    if puntos not in fuentes:
        fuentes[puntos] = pygame.font.Font(str(FONT), puntos)
        fuentes[puntos].set_bold(True)
    rotulo = fuentes[puntos].render(mensaje, True, color)
    if centro:
        x -= rotulo.get_width() // 2
    elif derecha:
        x -= rotulo.get_width()
    lienzo.blit(rotulo, (x, y))
    return rotulo.get_width()


def coma_decimal(valor, decimales=2):
    """Formatea un número con coma decimal (español) y decimales dados.

    Parámetros: valor (flotante), decimales. Devuelve la cadena, p. ej.
    «0,55». Las unidades van fuera, en el texto que llama.
    """
    return ("%.*f" % (decimales, valor)).replace(".", ",")


def color_rapidez(rapidez):
    """Devuelve el color RGB de la rapidez (m/s) por la rampa 0-15.

    Parámetros: rapidez (array en m/s). Devuelve un array uint8
    (..., 3) interpolando linealmente entre las 5 anclas.
    """
    niveles = np.clip(rapidez / V_MAX * 4, 0, 4)
    inferior = np.minimum(niveles.astype(np.intp), 3)
    fraccion = (niveles - inferior)[..., None]
    return (RAMPAS[inferior]
            + fraccion * (RAMPAS[inferior + 1] - RAMPAS[inferior])
            ).astype(np.uint8)


def a_pixeles(x_m, y_m):
    """Convierte coordenadas de la rejilla (m) a píxeles del panel.

    Parámetros: x_m en [-2, 8] m, y_m en [-1.5, 1.5] m. Devuelve
    (px, py) con el origen arriba a la izquierda del panel.
    """
    px = X_PANEL + (x_m + 2.0) / 10.0 * W_PANEL
    py = (1.5 - y_m) / 3.0 * H_PANEL
    return px, py


def superficie_campo(xs, ys, U):
    """Devuelve la Surface del campo de rapidez de un instante.

    Parámetros: xs, ys (nodos en metros), U (ny, nx, 2) en m/s.
    Devuelve una Surface de W_PANEL x H_PANEL con la rapidez
    coloreada (la fila y=1.5 queda arriba).
    """
    rapidez = np.linalg.norm(U, axis=2)
    pixeles = pygame.surfarray.make_surface(
        color_rapidez(rapidez[::-1, :]).swapaxes(0, 1))
    return pygame.transform.smoothscale(pixeles, (W_PANEL, H_PANEL))


def polilinea_pixeles(linea):
    """Convierte una línea de corriente (m) a píxeles del panel.

    Parámetros: linea (m, 2) en metros. Devuelve una lista de
    (px, py) en píxeles relativos al panel.
    """
    return [a_pixeles(float(x), float(y)) for x, y in linea]


def longitudes_acumuladas(linea):
    """Devuelve las longitudes acumuladas (m) de una línea en píxeles.

    Parámetros: linea (lista de (px, py)). Devuelve un array (m,) con
    la longitud acumulada en píxeles desde el inicio.
    """
    puntos = np.array(linea, dtype=float)
    pasos = np.linalg.norm(np.diff(puntos, axis=0), axis=1)
    return np.concatenate([[0.0], np.cumsum(pasos)])


def punto_en_linea(linea, acumulado, distancia):
    """Interpola el punto de una línea a la distancia dada (px).

    Parámetros: linea (lista de (px, py)), acumulado (longitudes
    acumuladas en px), distancia (px desde el inicio, con módulo sobre
    la longitud total). Devuelve (px, py).
    """
    total = acumulado[-1]
    d = distancia % total if total > 0 else 0.0
    i = int(np.clip(np.searchsorted(acumulado, d) - 1, 0, len(linea) - 2))
    tramo = acumulado[i + 1] - acumulado[i]
    f = 0.0 if tramo == 0 else (d - acumulado[i]) / tramo
    x = linea[i][0] + f * (linea[i + 1][0] - linea[i][0])
    y = linea[i][1] + f * (linea[i + 1][1] - linea[i][1])
    return x, y


def dibujar_panel(lienzo, fuentes, superficie, lineas, poligono, numero,
                  nombre, cl, cd, y_panel, fase):
    """Dibuja un panel: campo, perfil, líneas de corriente y etiqueta.

    Parámetros: lienzo, fuentes, superficie (campo), lineas (lista de
    polilíneas en px relativos al panel), poligono (vértices del perfil
    en metros), numero (1-5), nombre, cl, cd, y_panel (y del panel en
    px), fase (segundos: anima los puntos que viajan por las líneas).
    """
    texto(lienzo, fuentes, "%d · %s" % (numero, nombre), X_PANEL,
          y_panel, 30, DORADO)
    texto(lienzo, fuentes,
          "Cl %s · Cd %s" % (coma_decimal(cl), coma_decimal(cd, 3)),
          X_PANEL + W_PANEL, y_panel, 30, CLARO, derecha=True)
    y_campo = y_panel + H_ETIQUETA
    lienzo.blit(superficie, (X_PANEL, y_campo))
    silueta = [a_pixeles(float(x), float(y)) for x, y in poligono]
    silueta = [(px, y_campo + py) for px, py in silueta]
    pygame.draw.polygon(lienzo, NEGRO, silueta)
    pygame.draw.polygon(lienzo, DORADO, silueta, 2)
    for linea in lineas:
        desplazada = [(px, y_campo + py) for px, py in linea]
        pygame.draw.lines(lienzo, (235, 240, 235), False, desplazada, 1)
        acumulado = longitudes_acumuladas(linea)
        total = acumulado[-1]
        if total > 40:
            # Puntos brillantes que viajan aguas abajo (~60 px/s).
            for k in range(int(total // 90)):
                px, py = punto_en_linea(
                    linea, acumulado, fase * 60 + k * 90)
                pygame.draw.circle(lienzo, (255, 255, 255),
                                   (round(px), round(y_campo + py)), 3)
    pygame.draw.rect(lienzo, CLARO, (X_PANEL, y_campo, W_PANEL, H_PANEL),
                     2)


def cabecera(lienzo, fuentes):
    """Dibuja la cabecera Reox Lab con lema, condiciones y crédito."""
    pygame.draw.rect(lienzo, VINO, (0, 0, ANCHO, Y_CABECERA))
    texto(lienzo, fuentes, "REOX LAB", 32, 18, 52, CLARO)
    texto(lienzo, fuentes, "Ciencia y tecnología sin humo", 32, 78, 28,
          DORADO)
    texto(lienzo, fuentes, "Modelado con OpenFOAM", ANCHO - 32, 22, 30,
          CLARO, derecha=True)
    texto(lienzo, fuentes, "U = 10 m/s · Re = 6,6×10⁵ · ángulo de ataque 5°",
          ANCHO - 32, 62, 26, DORADO, derecha=True)


def barra_color(lienzo, fuentes, y):
    """Dibuja la escala de color horizontal con leyenda y unidades.

    Parámetros: lienzo, fuentes, y (posición vertical en px). La barra
    va de 0 a 15 m/s con marcas cada 5 m/s y el rótulo «Rapidez (m/s)».
    """
    texto(lienzo, fuentes, "Rapidez (m/s)", 32, y + 8, 28, CLARO)
    x0, ancho = 300, 560
    for px in range(ancho):
        color = tuple(int(v) for v in color_rapidez(
            np.array([px / (ancho - 1) * V_MAX]))[0])
        pygame.draw.line(lienzo, color, (x0 + px, y + 10),
                         (x0 + px, y + 34))
    for valor in (0, 5, 10, 15):
        px = x0 + round(valor / V_MAX * (ancho - 1))
        pygame.draw.line(lienzo, CLARO, (px, y + 36), (px, y + 46), 2)
        texto(lienzo, fuentes, str(valor), px, y + 50, 24, centro=True)


def tarjeta_titulo(lienzo, fuentes):
    """Dibuja la tarjeta de título (primeros 3 s)."""
    lienzo.fill(CARBON)
    pygame.draw.rect(lienzo, VINO, (64, 700, 12, 365))
    texto(lienzo, fuentes, "5 PERFILES,", 105, 720, 78)
    texto(lienzo, fuentes, "5 ESTELAS", 105, 810, 78, DORADO)
    texto(lienzo, fuentes, "¿Cuál tiene la mejor aerodinámica?",
          105, 958, 42)
    texto(lienzo, fuentes, "Misma velocidad, mismo Reynolds,",
          105, 1050, 34, DORADO)
    texto(lienzo, fuentes, "mismo ángulo de ataque: 5°", 105, 1098, 34,
          DORADO)
    texto(lienzo, fuentes, "Modelado con OpenFOAM", 105, 1210, 36, CLARO)
    texto(lienzo, fuentes, "Reox Lab", 105, 1300, 44, DORADO)


def tarjeta_ranking(lienzo, fuentes, fuerzas):
    """Dibuja la tarjeta final con el ranking de mejor a peor.

    Parámetros: lienzo, fuentes, fuerzas (dict de fuerzas.json con
    «perfiles» y «ranking_por_eficiencia»). El ranking se ordena por
    eficiencia Cl/Cd (mayor = mejor aerodinámica): el Cd crudo no es
    comparable entre los NACA (k-omega SST, Cd sobrepredicho) y los
    romos (laminar), pero la eficiencia ordena igual dentro de cada
    grupo y pone a los aerodinámicos por delante, como la estela.
    """
    lienzo.fill(CARBON)
    texto(lienzo, fuentes, "EL VEREDICTO", 64, 120, 72)
    texto(lienzo, fuentes, "De mejor a peor aerodinámica (mayor Cl/Cd)",
          64, 210, 34, DORADO)
    perfiles = fuerzas["perfiles"]
    for puesto, clave in enumerate(fuerzas["ranking_por_eficiencia"],
                                   start=1):
        y = 320 + (puesto - 1) * 190
        pygame.draw.line(lienzo, "#473C3D", (64, y - 18), (1016, y - 18),
                         2)
        texto(lienzo, fuentes, "%d." % puesto, 64, y, 54, DORADO)
        texto(lienzo, fuentes, NOMBRES[clave], 150, y, 46)
        r = perfiles[clave]
        texto(lienzo, fuentes,
              "Cl %s · Cd %s · Cl/Cd %s"
              % (coma_decimal(r["Cl"]["media"]),
                 coma_decimal(r["Cd"]["media"], 3),
                 coma_decimal(r["eficiencia"], 1)),
              150, y + 62, 36, CLARO)
    mejor = fuerzas["ranking_por_eficiencia"][0]
    peor = fuerzas["ranking_por_eficiencia"][-1]
    y = 320 + 5 * 190 + 30
    texto(lienzo, fuentes,
          "Gana %s: mayor eficiencia (Cl/Cd)."
          % NOMBRES[mejor], 64, y, 36)
    texto(lienzo, fuentes,
          "Pierde %s: estela ancha y desprendimiento."
          % NOMBRES[peor], 64, y + 58, 36)
    texto(lienzo, fuentes, "Modelado con OpenFOAM · OpenFOAM 13",
          64, y + 150, 32, DORADO)
    texto(lienzo, fuentes, "Reox Lab", 64, 1823, 35, DORADO)


def tarjeta_suscripcion(lienzo, fuentes):
    """Dibuja la tarjeta de suscripción (últimos 3 s, tras el ranking).

    Corta: lema «Ciencia y tecnología sin humo» y la cuenta @reoxlab.
    Solo al final del vídeo, nunca en medio de la explicación. Sin voz.
    """
    lienzo.fill(CARBON)
    pygame.draw.rect(lienzo, VINO, (64, 800, 12, 220))
    texto(lienzo, fuentes, "Ciencia y tecnología sin humo", 105, 820, 62)
    texto(lienzo, fuentes, "Suscríbete", 105, 920, 62, DORADO)
    texto(lienzo, fuentes, "@reoxlab", 105, 1060, 72, CLARO)
    texto(lienzo, fuentes, "Reox Lab", 105, 1200, 44, DORADO)


def cargar():
    """Carga campos, líneas y fuerzas de resultados/.

    Devuelve (campos, lineas, fuerzas): campos es el npz con xs/ys/U
    por perfil e instante, lineas el npz de streamlines y fuerzas el
    dict de fuerzas.json.
    """
    campos = np.load(RAIZ / "resultados/campos.npz")
    lineas = np.load(RAIZ / "resultados/streamlines.npz",
                     allow_pickle=True)
    fuerzas = json.loads((RAIZ / "resultados/fuerzas.json").read_text())
    return campos, lineas, fuerzas


def preparar_superficies(campos, lineas):
    """Prepara las Surfaces y polilíneas por perfil e instante.

    Parámetros: campos, lineas (npz cargados). Devuelve un dict
    (clave, instante) -> (superficie, [polilíneas]) y un dict
    clave -> [instantes ordenados].
    """
    xs, ys = campos["xs"], campos["ys"]
    superficies = {}
    instantes = {}
    for clave in CLAVES:
        nombres = sorted(k for k in campos.files
                         if k.startswith(clave + "_"))
        instantes[clave] = [k.split("_", 1)[1] for k in nombres]
        for nombre in nombres:
            instante = nombre.split("_", 1)[1]
            superficies[(clave, instante)] = (
                superficie_campo(xs, ys, campos[nombre]),
                [polilinea_pixeles(l) for l in lineas[nombre]])
    return superficies, instantes


def instante_para(clave, instantes, segundo):
    """Devuelve el instante a mostrar de un perfil en el segundo dado.

    Parámetros: clave, instantes (dict clave -> [instantes]),
    segundo (tiempo del vídeo en s). Los perfiles estacionarios
    tienen un solo instante; los transitorios ciclan sus 6
    instantáneos cada 0.5 s de vídeo.
    """
    lista = instantes[clave]
    if len(lista) == 1:
        return lista[0]
    return lista[int((segundo - 3) / 0.5) % len(lista)]


def renderizar():
    """Genera el vídeo 1080x1920 a 30 fps en Magi y entrega el archivo.

    Estructura: 3 s de título, 37 s de paneles, 7 s de ranking y 3 s
    de tarjeta de suscripción (lema + @reoxlab, solo al final).
    Escribe out/perfiles-aerodinamicos-9x16.mp4 (temporal .tmp.mp4).
    """
    if socket.gethostname().split(".")[0].lower() != "magi":
        raise SystemExit("El vídeo solo se renderiza en Magi")
    os.environ["SDL_VIDEODRIVER"] = "dummy"
    pygame.font.init()
    campos, lineas, fuerzas = cargar()
    superficies, instantes = preparar_superficies(campos, lineas)
    poligonos = {clave: perfil_girado(clave)[2] for clave in CLAVES}
    lienzo = pygame.Surface((ANCHO, ALTO))
    fuentes = {}
    salida = RAIZ / "out/perfiles-aerodinamicos-9x16.mp4"
    temporal = salida.with_suffix(".tmp.mp4")
    salida.parent.mkdir(exist_ok=True)
    comando = ["ffmpeg", "-y", "-loglevel", "error", "-f", "rawvideo",
               "-pix_fmt", "rgb24", "-s", "%dx%d" % (ANCHO, ALTO),
               "-r", str(FPS), "-i", "-", "-an", "-c:v", "libx264",
               "-preset", "fast", "-crf", "19", "-pix_fmt", "yuv420p",
               "-movflags", "+faststart", str(temporal)]
    with subprocess.Popen(comando, stdin=subprocess.PIPE) as proceso:
        cuadro = b""
        for i in range(DURACION * FPS):
            segundo = i / FPS
            if i in (0, 3 * FPS, 40 * FPS, 47 * FPS) or 3 <= segundo < 40:
                lienzo.fill(CARBON)
                if segundo < 3:
                    tarjeta_titulo(lienzo, fuentes)
                elif segundo < 40:
                    cabecera(lienzo, fuentes)
                    for numero, clave in enumerate(CLAVES, start=1):
                        instante = instante_para(clave, instantes, segundo)
                        superficie, lineas_panel = superficies[
                            (clave, instante)]
                        r = fuerzas["perfiles"][clave]
                        dibujar_panel(
                            lienzo, fuentes, superficie, lineas_panel,
                            poligonos[clave], numero, NOMBRES[clave],
                            r["Cl"]["media"], r["Cd"]["media"],
                            Y_CABECERA + (numero - 1) * PASO_PANEL,
                            segundo)
                    barra_color(lienzo, fuentes, ALTO - 100)
                    texto(lienzo, fuentes, "Reox Lab", ANCHO - 32,
                          ALTO - 92, 28, DORADO, derecha=True)
                elif segundo < 47:
                    tarjeta_ranking(lienzo, fuentes, fuerzas)
                else:
                    tarjeta_suscripcion(lienzo, fuentes)
                cuadro = pygame.image.tobytes(lienzo, "RGB")
            proceso.stdin.write(cuadro)
        proceso.stdin.close()
        if proceso.wait():
            raise RuntimeError("ffmpeg terminó con error")
    temporal.replace(salida)
    print("vídeo: %s" % salida)


if __name__ == "__main__":
    renderizar()
