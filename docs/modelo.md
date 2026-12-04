# Modelo — perfiles aerodinámicos

Simulación de cinco perfiles 2D con las mismas condiciones de flujo,
con OpenFOAM 13 en Magi. **Modelado con OpenFOAM** (solver
`incompressibleFluid`, k-omega SST). La simulación es solo OpenFOAM;
Python postprocesa (fuerzas, campos, líneas de corriente) y renderiza
el vídeo. No se usó Python/Numba para simular.

Todo en español y en sistema métrico (m, m/s, kg/m³, Pa).

## 1. Condiciones de flujo

Aire a 20 °C: densidad ρ = 1,204 kg/m³, viscosidad cinemática
ν = 1,516×10⁻⁵ m²/s. Velocidad de entrada U = 10 m/s (36 km/h).
Cuerda c = 1 m, envergadura de la losa 0,1 m, ángulo de ataque
α = 5° (el perfil gira alrededor del cuarto de cuerda, (0,25, 0)).

Reynolds:

    Re = U·c/ν = 10 × 1 / 1,516×10⁻⁵ ≈ 6,6×10⁵

Presión dinámica:

    q = ½·ρ·U² = 0,5 × 1,204 × 100 = 60,2 Pa

Turbulencia de entrada Tu 0,5 %: k = 0,00375 m²/s², ω = 1,6 1/s
(escala de longitud 0,07 m), nut = 0,00234 m²/s.

## 2. Perfiles

- (1) NACA 0012: simétrico de 4 dígitos, espesor 12 %.
- (2) NACA 0024: espesor 24 %.
- (3) NACA 0018: espesor 18 %.
- (4) Rectángulo 1,00 × 0,12 m, bordes romos.
- (5) Diamante (rombo): espesor máximo 12 % en el 50 % de la cuerda.

El polígono NACA se construye con la fórmula simétrica de 4
dígitos (100 puntos por cara) y se gira +5° con matriz horaria
alrededor del cuarto de cuerda (el borde de ataque sube, el borde
de salida baja). El borde de salida del STL mide 2,5 mm; el snap
lo engrosa a ~6 mm.

## 3. Ecuaciones y modelo de turbulencia

Flujo incompresible estacionario (SIMPLE) o transitorio (PIMPLE)
con las ecuaciones de Navier-Stokes promediadas (RANS) y el modelo
k-omega SST en los perfiles 1–3; los perfiles 4–5 (romos) van en
laminar (sin modelo de turbulencia: el SST explotaba en la esquina
viva, ver §9). Los transitorios parten del reposo con rampa de
velocidad 0→10 m/s en 0,5 s. Direcciones de fuerza: arrastre
(cos5°, sin5°, 0), sustentación (−sin5°, cos5°, 0), centro de
momentos en el cuarto de cuerda. Área de referencia Aref = 0,1 m²
(cuerda × envergadura), longitud de referencia lRef = 1 m,
rhoInf = 1,204 kg/m³.

Coeficientes (función `forceCoeffs` de OpenFOAM sobre el parche
`walls`, presión + viscosa):

    Cl = F_sustentación / (q·Aref),  Cd = F_arrastre / (q·Aref),
    Cm = M_cuarto_cuerda / (q·Aref·lRef)

Promedios: últimas 100 iteraciones (SIMPLE, 800 iteraciones,
residualControl 1×10⁻⁵) o t = 1,5–3 s (PIMPLE, Δt = 0,004 s hasta
3 s, 750 pasos; unas 25 calles de vórtices promediadas). Los casos
transitorios parten del reposo y la entrada rampa de 0 a 10 m/s en
0,5 s (`uniformFixedValue` con tabla): sin rampa, el arranque
impulsivo contra la esquina viva de 90° explotaba PIMPLE en el
primer paso (Cl = 3,8).

## 4. Condiciones de contorno

- Entrada (`inlet`, x = −10 m): `freestream` U = (9,96, 0,87, 0) m/s
  (10 m/s a 5°), p `freestream` 0, k/ω/nut fijos a los valores de
  entrada.
- Salida (`outlet`, x = 15 m): `freestream`.
- Paredes del perfil (`walls`): U = 0 (no deslizamiento), k con
  `kqRWallFunction`, ω con `omegaWallFunction`, nut con
  `nutUSpaldingWallFunction`, p gradiente cero.
- Delante/detrás (`frontAndBack`, z = 0 y z = 0,1 m): `empty`.

## 5. Malla

snappyHexMesh sobre una malla de fondo cartesiana de 100×80×1
celdas (x [−10, 15] m, y [−10, 10] m, z [0, 0,1] m; celda de
0,25 m). Geometría en STL extruido de z = −1 a z = 2 m (las tapas
quedan fuera del dominio). Refinamientos:

- Superficie del perfil: niveles (4, 5), celdas de 0,016–0,0078 m.
- Caja del borde de ataque (x [−0,05, 0,15], y [−0,06, 0,1] m):
  nivel 6, celdas de 0,0039 m (~4 por radio del borde de ataque,
  0,016 m). Sin ella el borde de ataque quedaba facetado en 2–3
  segmentos y el pico de succión salía débil (Cp −0,46 en vez de
  −1,07; Cl 0,30 en vez de ~0,49).
- Caja de estela (x [0, 8], y [−0,6, 0,6] m): nivel 3.
- Capas prismáticas: 20 solicitadas, expansión 1,25, última capa
  0,77 veces la celda adyacente; en la práctica snappy crece
  ~8 capas con primera celda ~0,0029 m (y+ ~58, zona logarítmica).

Malla de naca0012: 210.890 celdas, no-ortogonalidad máxima 60,9°,
media 7,2°, skewness máxima 0,70. `checkMesh` falla 1 chequeo (ver
§8); el solver corre bien.

## 6. Muestreo de campo y líneas de corriente

El campo (Ux, Uy) se proyecta en una rejilla regular x [−2, 8] m,
y [−1,5, 1,5] m, paso 0,05 m (cKDTree, celda más cercana hasta
0,15 m, resto a cero). Los casos transitorios se muestrean en
t = 1,5, 1,8, 2,1, 2,4, 2,7 y 3,0 s.

Líneas de corriente: integración RK4 en longitud de arco sobre el
campo muestreado (interpolación bilineal), paso ds = 0,0125 m,
parada si |U| < 0,08 m/s o a los 800 pasos (10 m), solo hacia
adelante. 29 semillas en x = −1,8 m, y de −1,4 a 1,4 m cada 0,1 m;
se descartan las líneas de menos de 1,0 m. El color de cada punto
es la rapidez local (rampa azul→verde→amarillo→naranja→rojo,
0–15 m/s).

## 7. Resultados

| Perfil | Cl | Cd | Cm | Cl/Cd | Régimen |
|---|---|---|---|---|---|
| 1 NACA 0012 | 0,494 | 0,0760 | 0,006 | 6,50 | SST, SIMPLE, 800 it. |
| 2 NACA 0024 | 0,473 | 0,0844 | 0,003 | 5,61 | SST, SIMPLE, 800 it. |
| 3 NACA 0018 | 0,492 | 0,0814 | 0,006 | 6,05 | SST, SIMPLE, 800 it. |
| 4 Rectángulo | 0,027 | 0,1473 | 0,046 | 0,18 | laminar, PIMPLE, prom. 1,5–3 s |
| 5 Diamante | 0,088 | 0,0384 | −0,042 | 2,29 | laminar, PIMPLE, prom. 1,5–3 s |

Cl y Cd medios: últimas 100 iteraciones (SIMPLE) o t = 1,5–3 s
(PIMPLE). El Cl del rectángulo oscila ±0,11 alrededor de 0,027
por el desprendimiento (su Cd oscila ±0,02 alrededor de 0,147);
el del diamante oscila menos (Cl 0,088 ± 0,03, Cd 0,038 ± 0,003).

Referencia de la literatura (NACA 0012, Re ~6×10⁵, α = 5°):
Cl ≈ 0,55, Cd ≈ 0,008–0,012, Cm ≈ 0 (perfil simétrico). El Cl
medido (0,494) queda 10 % bajo; el Cd (0,076) unas 7 veces alto
(ver §9). El Cm (~0,006) es correcto para un perfil simétrico.

**Veredicto (eficiencia Cl/Cd, mayor = mejor): 1. NACA 0012 (6,50)
> 2. NACA 0018 (6,05) > 3. NACA 0024 (5,61) > 4. Diamante (2,29)
> 5. Rectángulo (0,18).** El ranking es por eficiencia y no por Cd
crudo: los NACA usan SST (Cd sobrepredicho) y los romos laminar,
así que el Cd crudo no es comparable entre grupos (el diamante,
Cd 0,038, saldría «mejor» que los NACA por Cd, lo cual es falso:
su estela es ancha y su Cl es 5 veces menor). La eficiencia ordena
igual dentro de cada grupo y pone a los aerodinámicos por delante,
como muestra la estela.

Control de validación: el tutorial `airFoil2D` de OpenFOAM 13
(NACA 0018, cuerda 35,049 m, α ≈ 8,5°, Re 9,1×10⁷) con las mismas
referencias de `forceCoeffs` da Cl = 0,982 (esperado 0,95–1,0) y
Cm = 0,018. El pipeline de fuerzas está validado; el sesgo del Cd
es del modelo de turbulencia en mi malla, no de las referencias.

## 8. Historia de la malla (por qué snappy y por qué losa)

1. **Malla C de bloques (abandonada).** Dos intentos con blockMesh:
   borde de salida cerrado (imposible: las caras superior e
   inferior del perfil son el mismo quad) y borde de salida abierto
   (no-ortogonalidad máxima 89,9°, 7.235 caras >70°, 55 caras mal
   orientadas). SIMPLE divergía en 3–5 iteraciones en todos los
   intentos, incluso con esquemas `orthogonal`+upwind y relajación
   0,5; potentialFoam devolvía U rota (|Uz| hasta 1,78×10²¹ junto
   al borde de salida). Defecto de malla confirmado.
2. **snappyHexMesh.** Fondo cartesiano → celdas ortogonales por
   construcción. En OF13 `surfaceFeatureExtract` está obsoleta
   (usar `surfaceFeatures`); la geometría es `triSurface` (no
   `triSurfaceMesh`); `meshQualityControls` exige `maxConcave 80`.
3. **Losa cuasi-3D.** snappy refina isotrópicamente, así que la
   malla tiene varias capas en z junto al perfil: `checkMesh`
   falla el chequeo «faces on empty patches is not divisible by
   the number of cells» (8.335 aristas no alineadas en la primera
   malla). No es 2D limpia: es una losa de 0,1 m de espesor con
   varias capas en z. El flujo se mantiene 2D por simetría (sin
   forzado en z, malla simétrica en z) y las fuerzas, integradas
   en toda la envergadura con Aref = 0,1 m², dan los coeficientes
   por unidad de envergadura. Por eso la envergadura es 0,1 m y
   no 1 m: con 1 m el refinamiento isotrópico multiplicaba por 10
   las celdas sin aportar nada al flujo 2D.
4. **Errores corregidos en el camino:** librería correcta
   `libforces.so` para forces/forceCoeffs; solver `Phi` en
   fvSolution; `div(div(phi,U))` en fvSchemes; giro del perfil
   con matriz horaria (el antihorario daba α = −5°);
   `poligono_cerrado` perdía el punto del borde de salida
   inferior; centros de celda como promedio de vértices únicos
   (no de centros de cara); orden de columnas de forceCoeffs.dat
   en OF13: `Time Cm Cd Cl Cl(f) Cl(r)`.

## 9. El problema del Cd (documentado, no escondido)

El Cd medido en naca0012 (~0,076) es unas 7 veces el de la
literatura (~0,01), mientras el Cl (0,494) solo queda 10 % bajo
y el Cp en la pared es correcto (pico de succión Cp −1,07 en
x = 0,032 m; |U| máxima 13,67 m/s, esperada ~13,5). El
diagnóstico (`scripts/diag_cd.py`, tiempo 400) muestra:

- k junto a la pared: mediana 6,3 m²/s², máxima 78,6 (entrada
  0,00375). Por tramos: k mediana 13,9 en x ∈ [−0,1, 0) y 1,07
  en x ∈ [0,9, 1,0): **el k nace en el borde de ataque y decae
  aguas abajo** — anomalía clásica del punto de remanso del
  modelo k-omega SST (la producción ∝ S² con la deformación del
  punto de remanso, y el limitador no la frena porque ω también
  es grande junto a la pared).
- nut junto a la pared: mediana 0,0033 m²/s (220× la molecular).
- Estela gorda: Ux mínimo 7,72 m/s en x = 1,5 m (déficit 23 %),
  9,29 m/s en x = 8 m; espesor de cantidad de movimiento
  θ ≈ 0,043 m frente a ~0,005 m de placa plana turbulenta.

Experimentos descartados (con evidencia):

- **SpalartAllmaras** (misma malla): ν̃ explota a 10²¹ en ~100
  iteraciones (el término ν̃/(κ²d²) con la primera celda a
  0,001 m del muro), p llega a 10¹⁹ Pa y los coeficientes a
  10²². Con ν̃ inicial 5×10⁻⁵ también explota. El tutorial
  `airFoil2D` (SA, malla gruesa) sí funciona: Cl = 0,982.
- **Laminar** (`simulationType laminar`): separación laminar
  masiva en el extradós, Cl = 0,064, Cd = 0,032. Inútil para
  perfiles a Re 6,6×10⁵ (la capa límite real transiciona a
  turbulenta antes de separarse).
- **Malla low-Re (y+ ~1)**: 20 capas finas (primera ~8,6×10⁻⁵ m)
  pedidas a snappy; snappy no las crece — la primera capa real
  queda en 0,0029 m (y+ ~58) tanto con `minThickness` 0,1 como
  0,01 (la malla sale idéntica, 210.890 celdas). Límite interno
  de snappy sin resolver.
- **Tu de entrada 0,05 %** (k = 3,75×10⁻⁵, ω = 16 1/s): Cd 0,074
  (sin cambio). El k no viene de la entrada: nace localmente en
  el borde de ataque.
- **Refinamiento del borde de ataque** (caja nivel 6): sí ayudó
  — Cl 0,30 → 0,49 y Cp −0,46 → −1,07. El problema que queda es
  solo el Cd.

Consecuencia: los Cd de los NACA se publican como **cotas
superiores con un sesgo común del modelo SST** y el ranking del
vídeo se ordena por eficiencia Cl/Cd (ver §7), con esta salvedad
escrita en el README y aquí (en pantalla no cabe: los paneles
muestran Cl y Cd con el método en docs). El patrón de estela y el
Cl, que son lo que el vídeo muestra en pantalla, son correctos.

**Los romos van en laminar, no en SST.** El PIMPLE con SST
explotaba en la esquina viva de 90° del rectángulo: k y ω sin
converger (1.000 iteraciones del solver lineal), fuerzas a 10³⁵
en t = 0,1 s, aunque hubiera rampa de velocidad 0→10 m/s en 0,5 s
y campo inicial en reposo. La causa es la misma anomalía del
punto de remanso (§9), amplificada por la singularidad de la
esquina. Los dos romos se resolvieron laminares (`simulationType
laminar`, sin campos k/ω): su arrastre es de presión por
separación forzada en las esquinas y el laminar lo captura — el
rectángulo da Cd 0,147 con Cl oscilante (calle de vórtices) y el
diamante Cd 0,038 con Cl 0,088. El laminar en perfiles
aerodinámicos, en cambio, es inútil (separación laminar masiva,
Cl = 0,06 en naca0012), así que cada grupo usa el tratamiento que
le corresponde y el ranking se hace por eficiencia (ver §7).

## 10. Vídeo

Render en Magi (`render/video_pygame.py`, pygame headless +
ffmpeg): 1080×1920, 30 fps, ~50 s, sin audio. 3 s de título, 37 s
de cinco paneles (campo de color + líneas de corriente animadas
con puntos que avanzan, perfiles en negro), 7 s de ranking por
eficiencia Cl/Cd y 3 s de tarjeta de suscripción. Cabecera vino con REOX LAB, lema
«Ciencia y tecnología sin humo», crédito «Modelado con OpenFOAM»
y condiciones (U = 10 m/s · Re = 6,6×10⁵ · α = 5°). Cada panel
lleva nombre, número, Cl y Cd. Escala de color con leyenda
«Rapidez (m/s)» 0–15. Todo el texto en español, unidades
métricas, coma decimal.
