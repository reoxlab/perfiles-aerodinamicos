# SPEC — Perfiles aerodinámicos v1.1.0 (re-render)

## Contexto

Vídeo Reox Lab construido a principios de diciembre de 2026 y
confirmado por Francisco el 14 dic 2026 16:50, tras ver el reel
de Baultro sobre el NACA 2412
(`https://www.instagram.com/reel/Dg5lLx1Bt-s/`, leído por
conector 14 dic 2026 16:47). El v1.0.0 quedó propuesto sin
confirmar, sin audio y fuera del calendario; ahora tiene fecha
y entra al programa de re-render al esqueleto maestro.

**Agendado jue 8 abr 2027 19:00 CST en las 5 redes** (primer
hueco libre tras diamantes-de-choque, 7 abr).

Estado actual: vídeo `~/workspace/reoxlab/perfiles-aerodinamicos-9x16.mp4`
(4 dic 2026, sin audio), texto de publicación en
`~/workspace/reoxlab/perfiles-aerodinamicos-texto-publicacion.md`
(revisar al re-renderizar: sin leyenda de crédito y con #cfd),
código y casos en `~/workspace/perfiles-build/` (README y
`docs/modelo.md` con el detalle). Verificar repos al
re-renderizar (Gitea `fpena/perfiles-aerodinamicos` + GitHub
`reoxlab/perfiles-aerodinamicos`; si faltan, se crean con el sí
expreso de Francisco tras su aviso de control de riesgo).

## La simulación ya hecha (no se re-corre)

Cinco perfiles 2D con las mismas condiciones, OpenFOAM 13 en
Magi (`incompressibleFluid`, k-omega SST; Python solo
postprocesa y renderiza): U = 10 m/s, cuerda 1 m, α = 5°, aire
a 20 °C, Re ≈ 6,6×10⁵. Perfiles: NACA 0012, NACA 0024, NACA
0018 (estacionarios, SIMPLE 800 iteraciones), rectángulo
1,00 × 0,12 m y diamante (PIMPLE transitorio, fuerzas
promediadas en t = 1,5–3 s).

Resultados medidos (README del repo, diciembre 2026), ranking
por eficiencia Cl/Cd: **NACA 0012 (6,50) > NACA 0018 (6,05) >
NACA 0024 (5,61) > diamante (2,29) > rectángulo (0,18)**. Cl:
0,494 / 0,492 / 0,473 / 0,088 / 0,027. Cd: 0,0760 / 0,0814 /
0,0844 / 0,0384 / 0,1473.

Límites honestos ya documentados y que se declaran: el SST
sobrepredice el Cd de los NACA (~7 veces el de literatura por
k espurio en el punto de remanso), así que el ranking va por
eficiencia y no por Cd crudo; los romos van en laminar. Las
cifras no cambian en el re-render: salen de los campos ya
calculados, sin re-correr el CFD.

## Re-render v1.1.0 al esqueleto maestro

45,0 s, 1080×1920, 30 fps, desde los campos existentes. Logo
v2 circuito dorado en cabecera desde el fotograma 0; pastilla
«Modelado con OpenFOAM»; español y unidades SI; una cifra por
plano; sin leyenda de crédito; tarjeta de suscripción solo al
final. La simulación llena el cuadro 9:16 y los perfiles van un
poco más grandes en pantalla. **Audio obligatorio** (el v1.0.0
es mudo): música propia CC0 1.0.

Fases: 0–3 s gancho, los cinco perfiles apilados con sus
estelas y pregunta breve, cero código; 3–10 s referencia, un
solo perfil (NACA 0012) con líneas de corriente; 10–20 s
cambio, entran los demás perfiles con las mismas condiciones;
20–24 s núcleo, fragmento fijo de 1–6 líneas clave (frontera o
turbulencia) más malla y parámetros reales sobre la simulación;
24–36 s contraste, el mejor contra el peor (0012 contra
rectángulo), misma escala de color; 36–42 s veredicto con el
ranking; 42–45 s tarjeta final.

## Entrega y publicación

- Entrega: `out/perfiles-aerodinamicos-9x16-v110.mp4` (45,0 s)
  y portada t=30 s. Nombre con versión nueva por la caché del
  teléfono.
- Publicación jue 8 abr 2027 19:00 CST en las 5 redes, con
  #cfd en los textos (vídeo de fluidos). Crons se crean tras
  verificar: IG/Threads 8 abr 19:00; FB/YT y X programar
  jue 11 mar 2027 19:00/19:15. TikTok en tanda posterior.
- El vídeo NACA «cuatro dígitos» del reel de Baultro queda como
  idea sin agendar; no es este vídeo.
