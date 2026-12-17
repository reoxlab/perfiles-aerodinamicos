# Perfiles aerodinámicos v1.1.0 · Control del montaje

Se utilizó el código de la rama dev con HEAD de render
`9637b1db196f3012e70dcd3d5616eb2fa097fcd9`. El commit posterior incorpora
el MP4, la portada y este informe. La base de los cálculos se conserva en
`5a79426099a98fc32b9e9c0bb107f582fc25d32c`.

Se ejecutó `python3 -m pytest -q` en Magi con resultado `31 passed`.
Graphify extrajo 360 nodos y 710 aristas mediante `extract . --code-only`.
El MD5 de `perfiles-aerodinamicos-9x16-v110.mp4` es
`c518e8dd2d9e67ec9567cbc3d0236a38`.

## Verificación de los archivos

Se obtuvieron los siguientes datos de las pistas con ffprobe.

```
stream|codec_name=h264|width=1080|height=1920|r_frame_rate=30/1|duration=45.000000|nb_frames=1350
stream|codec_name=aac|sample_rate=48000|channels=2|r_frame_rate=0/0|duration=45.000000|nb_frames=2111
```

El índice 2 del MD5 del nombre del proyecto módulo 3 seleccionó el tema
propio «pulso» (CC0 1.0). Con volumedetect sobre la pista AAC se obtuvo
un nivel medio de −15,9 dBFS y un máximo de −1,0 dBFS.

Se extrajeron y revisaron los PNG de los segundos 0, 6, 22, 30, 39 y 43,5.
Se verificaron la cabecera, la legibilidad del fragmento de OpenFOAM, el
contraste de las estelas, el orden de las eficiencias y la tarjeta final.
La portada de 1080 × 1920 se generó con el fotograma 900 antes de comprimir.

## Medidas y decisiones de montaje

De las medias de sustentación y resistencia en resultados/fuerzas.json
se obtuvo una eficiencia de 6,50 para el NACA 0012, 6,05 para el NACA 0018,
5,61 para el NACA 0024, 2,29 para el diamante y 0,18 para el rectángulo.
Se mantuvieron juntas en el veredicto para comparar una sola magnitud.
Para el rectángulo se corrigió en el README el redondeo de Cl de 0,027
a 0,026 según la media guardada de 0,02648544. Se conserva el JSON original.

Se tomó el número de celdas del registro log.checkMesh del NACA 0012
(210 890) y el fragmento de constant/momentumTransport. Se indican 10 m/s
y 5°. La escala de rapidez se mantuvo entre 0 y 15 m/s. Se comparó el
corte en x = 1,30 m en ambos perfiles. Los trazos animados indican el
sentido del flujo en las muestras existentes. No se recalculó el flujo.
El sesgo del arrastre de los NACA con SST y el tratamiento laminar del
diamante y el rectángulo limitan la comparación entre modelos.

Se entregaron los archivos en la raíz por la instrucción de entrega que
sustituye a out/. Se incluyó TikTok como sexta propuesta sin asignarle
fecha. Se conservó el 8 de abril de 2027 a las 19:00 CST para las otras
cinco redes. Los textos quedan pendientes de revisión por Francisco.
No se programaron publicaciones ni se enviaron cambios a remotos.
