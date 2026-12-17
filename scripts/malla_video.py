"""Extrae las caras de la malla original en z = 0, cerca del borde de ataque."""
from pathlib import Path
from PIL import Image, ImageDraw

def caras(archivo):
    """Lee una lista ASCII de OpenFOAM y entrega cada registro sin paréntesis."""
    with archivo.open() as flujo:
        for linea in flujo:
            if linea.strip() == '(':
                break
        for linea in flujo:
            if linea.strip() == ')':
                break
            yield linea.split('(')[1].split(')')[0].split()

def extraer():
    """Sin argumentos, guarda el recorte de 0,40 m de ancho y devuelve el número de caras."""
    base = Path('runs/naca0012/constant/polyMesh')
    puntos = {}
    for i, fila in enumerate(caras(base/'points')):
        x,y,z = map(float,fila)
        if z == 0 and -.3 < x < .4 and abs(y)<.3:
            puntos[i] = (600+5000*x,500-5000*y)
    imagen = Image.new('RGB',(2000,760),'#101c29')
    dibujo = ImageDraw.Draw(imagen)
    n = 0
    for fila in caras(base/'faces'):
        if int(fila[0]) in puntos:
            ids = list(map(int,fila))
            if all(i in puntos for i in ids):
                dibujo.polygon([puntos[i] for i in ids],outline='#61c6ca',width=2)
                n += 1
    imagen.resize((1000,380),Image.Resampling.LANCZOS).save('resultados/malla.png')
    return n

if __name__ == '__main__':
    print(extraer())
