# Perfiles aerodinámicos — Reox Lab

Cinco perfiles 2D con las **mismas** condiciones de flujo, simulados
con OpenFOAM 13 en Magi. ¿Se distingue el mejor del peor solo por la
estela? El vídeo muestra los cinco a la vez, apilados, con líneas de
corriente sobre el campo de velocidad, y cierra con el ranking de
mejor a peor según los números de la simulación.

**Modelado con OpenFOAM** (OpenFOAM 13, solver `incompressibleFluid`,
k-omega SST). Solo OpenFOAM: no se usó Python/Numba para la
simulación (Python solo postprocesa y renderiza el vídeo).

## Condiciones (iguales para los cinco)

| Parámetro | Valor |
|---|---|
| Velocidad de entrada U | 10 m/s (36 km/h) |
| Cuerda c | 1 m |
| Envergadura (losa 2D) | 0,1 m |
| Ángulo de ataque α | 5° |
| Aire a 20 °C: ρ = 1,204 kg/m³, ν = 1,516×10⁻⁵ m²/s | |
| Reynolds Re = U·c/ν | ≈ 6,6×10⁵ |
| Turbulencia de entrada | Tu 0,5 % (k = 0,00375 m²/s², ω = 1,6 1/s) |
| Área de referencia Aref | 0,1 m² (cuerda × envergadura) |
| Longitud de referencia lRef | 1 m |
| Centro de momentos CofR | cuarto de cuerda (0,25, 0, 0) m |

## Perfiles

| N.º | Perfil | Geometría |
|---|---|---|
| 1 | NACA 0012 | Delgado aerodinámico, espesor 12 % |
| 2 | NACA 0024 | Grueso, espesor 24 % |
| 3 | NACA 0018 | Moderadamente grueso, espesor 18 % |
| 4 | Rectángulo | Romo, 1,00 × 0,12 m |
| 5 | Diamante | Rombo, espesor máximo 12 % en el 50 % de la cuerda |

Los perfiles 1–3 son estacionarios (SIMPLE, 800 iteraciones). Los
perfiles 4–5 desprenden vórtices de forma no estacionaria: se
resuelven con PIMPLE transitorio (Δt = 0,004 s hasta 3 s) y las
fuerzas se promedian en t = 1,5–3 s (unas 25 calles de vórtices).

## Resultados

| Perfil | Cl | Cd | Cm | Cl/Cd | Método |
|---|---|---|---|---|---|
| 1 NACA 0012 | 0,494 | 0,0760 | 0,006 | 6,50 | SST, SIMPLE |
| 2 NACA 0024 | 0,473 | 0,0844 | 0,003 | 5,61 | SST, SIMPLE |
| 3 NACA 0018 | 0,492 | 0,0814 | 0,006 | 6,05 | SST, SIMPLE |
| 4 Rectángulo | 0,027 | 0,1473 | 0,046 | 0,18 | laminar, PIMPLE |
| 5 Diamante | 0,088 | 0,0384 | −0,042 | 2,29 | laminar, PIMPLE |

Cl y Cd medios: últimas 100 iteraciones (SIMPLE) o t = 1,5–3 s
(PIMPLE; el Cl del rectángulo oscila ±0,11 por el desprendimiento,
su media es 0,027). Método de fuerzas: función `forceCoeffs` de
OpenFOAM sobre el parche `walls` (presión + viscosa), con `rhoInf`
= 1,204 kg/m³. Detalle completo en `docs/modelo.md`.

## Veredicto

Ranking por **eficiencia Cl/Cd** (mayor = mejor):

**1. NACA 0012 (6,50) > 2. NACA 0018 (6,05) > 3. NACA 0024 (5,61)
> 4. Diamante (2,29) > 5. Rectángulo (0,18).**

El perfil delgado gana: más sustentación por cada unidad de
resistencia, con la estela más estrecha y estable. El grueso pierde
un poco por el espesor. El diamante, pese a su Cd bajo, apenas
sustenta (Cl 0,09) porque el flujo se separa en los hombros. El
rectángulo pierde por goleada: casi no sustenta (Cl 0,03) y arrastra
mucho (Cd 0,147), con una calle de vórtices ancha y caótica.

El ranking es por eficiencia y no por Cd crudo: los NACA usan
k-omega SST (Cd sobrepredicho, ver límites) y los romos laminar,
así que el Cd crudo no es comparable entre grupos — el diamante
(Cd 0,038) saldría «mejor» que los NACA por Cd, lo cual es falso
(su estela es ancha y su Cl es 5 veces menor). La eficiencia ordena
igual dentro de cada grupo y pone a los aerodinámicos por delante,
como muestra la estela.

## Límites conocidos (honestos)

- **Cd sobrepredicho por el modelo SST (solo NACA).** El k-omega
  SST con funciones de pared produce k espurio en el punto de
  remanso del borde de ataque (medido: k mediana 6,3 m²/s² junto
  a la pared, frente a 0,00375 de entrada), lo que engrosa la capa
  límite y la estela. En naca0012 el Cd sale ~0,076 frente a ~0,01
  de la literatura (unas 7 veces). El Cl sale ~0,49 frente a ~0,55
  esperado (10 % bajo) y el Cm ~0,006 (correcto para un perfil
  simétrico). Los Cd de los NACA hay que leerlos como **cotas
  superiores con un sesgo común**; el ranking del vídeo es por
  eficiencia Cl/Cd (ver Veredicto), no por Cd crudo. Se probaron y
  descartaron con evidencia: SpalartAllmaras (diverge en esta
  malla), laminar en perfiles (separación laminar masiva,
  Cl = 0,06), malla low-Re y+~1 (snappy no crece capas más finas
  de ~0,003 m) y Tu de entrada 0,05 % (Cd 0,074, sin cambio).
  Detalle en `docs/modelo.md` §9.
- **Romos en laminar, no en SST.** El PIMPLE con SST explotaba en
  la esquina viva de 90° (k/ω sin converger, fuerzas a 10³⁵ en
  0,1 s) aunque hubiera rampa de velocidad. Los dos romos se
  resolvieron laminares: su arrastre es de presión por separación
  forzada y el laminar lo captura (Cd 0,147 rectángulo, 0,038
  diamante). Por eso el Cd crudo no se compara entre grupos.
- **Losa cuasi-3D.** snappyHexMesh refina isotrópicamente, así que
  la malla tiene varias capas en z (no es 2D limpia: `checkMesh`
  falla 1 chequeo, el de parches `empty`). El flujo se mantiene 2D
  por simetría y las fuerzas, integradas en la envergadura de 0,1 m
  con Aref = 0,1 m², dan los coeficientes por unidad de
  envergadura. Ver `docs/modelo.md` §8.
- El borde de salida queda en 6 mm (el STL es de 2,5 mm y el snap
  lo engrosa); efecto menor frente al sesgo del Cd.

## Vídeo

`out/perfiles-aerodinamicos-9x16.mp4` — 1080×1920, 30 fps, ~50 s,
sin audio. Estructura: 3 s de título, 37 s de cinco paneles con
líneas de corriente animadas, 7 s de ranking y 3 s de tarjeta de
suscripción («Ciencia y tecnología sin humo», @reoxlab). Cabecera
Reox Lab con el crédito «Modelado con OpenFOAM», cada panel con su
nombre y número, escala de color con leyenda (rapidez en m/s) y
valores de Cl/Cd por perfil. Todo el texto en español y todas las
unidades en sistema métrico.

## Reproducir

```sh
./Allrun            # los 5 perfiles, 4 procesos MPI
./Allrun naca0012   # un perfil
.venv/bin/python scripts/extraer_fuerzas.py
.venv/bin/python scripts/muestrear_campo.py
.venv/bin/python scripts/streamlines.py
.venv/bin/python render/video_pygame.py   # solo en Magi
.venv/bin/python -m pytest tests -q
```

OpenFOAM 13 en `/opt/openfoam13` (`source
/opt/openfoam13/etc/bashrc`). Referencia del vídeo original: reel
de @LearnAero DffhJ-EsqWP (2026-11-08); los cinco perfiles a la
vez, sin etiquetas ni números — este proyecto añade etiquetas,
leyenda, Cl/Cd y ranking, con la marca Reox Lab.
