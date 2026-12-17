"""Compone el vídeo vertical a partir de las muestras guardadas en el repositorio."""
import hashlib
import json
import subprocess
import sys
from functools import lru_cache
from pathlib import Path
import numpy as np
from PIL import Image, ImageDraw, ImageFont
sys.path.insert(0, 'openfoam')
from perfiles import perfil_girado

SLUG = 'perfiles-aerodinamicos'
TEMA = ['epica','ambiente','pulso'][int(hashlib.md5(SLUG.encode()).hexdigest(),16)%3]
DATOS = json.loads(Path('resultados/fuerzas.json').read_text())
ORDEN = DATOS['ranking_por_eficiencia']
NOMBRES = dict(zip(['naca0012','naca0018','naca0024','diamante','rectangulo'],
                   ['NACA 0012','NACA 0018','NACA 0024','Diamante','Rectángulo']))
U = np.load('resultados/campos.npz')
L = np.load('resultados/streamlines.npz',allow_pickle=True)
ORO, BLANCO, FONDO = '#CCA757','#faf8ef','#131315'
LOGO = Image.open('logo-reoxlab-v2.png').convert('RGB').crop((340,280,1260,1320)).resize((90,102))
PALETA = np.array([[19,16,44],[64,40,114],[25,87,147],[12,136,158],[104,220,185],[255,202,87],[246,82,62]])

@lru_cache(None)
def fuente(tam,peso):
    """Devuelve Montserrat para el tamaño en píxeles y peso pedidos, con sustitución local."""
    ruta = Path.home()/'.fonts/Montserrat-Variable.ttf'
    if not ruta.exists():
        return ImageFont.truetype('DejaVuSans-Bold.ttf',tam)
    f = ImageFont.truetype(str(ruta),tam)
    f.set_variation_by_axes([peso])
    return f

def texto(im,x,y,s,tam,color=BLANCO,peso=700,ancla='lm',ancho=920):
    """Pinta s en (x,y) en píxeles con color, peso y ancla dados. Ajusta al ancho sin devolver valor."""
    d = ImageDraw.Draw(im)
    while d.textlength(s,font=fuente(tam,peso))>ancho:
        tam -= 1
    d.text((x,y),s,font=fuente(tam,peso),fill=color,anchor=ancla)

def color(v):
    """Convierte la rapidez v en m/s a una imagen RGB, saturada entre 0 y 15."""
    return Image.fromarray(np.stack([np.interp(v,[0,5,8,10,11,12,15],c)
                                     for c in PALETA.T],axis=-1).astype('uint8'))

def valor(k):
    """Devuelve la eficiencia de la clave k con coma decimal y dos decimales."""
    return f"{DATOS['perfiles'][k]['eficiencia']:.2f}".replace('.',',')

def panel(im,k,y,h,r,instante,trazos,etiqueta=True):
    """Añade campo y silueta de k a im. y, h en px, r en px/m. Acumula líneas del instante sin devolver valor."""
    clave = [a for a in L.files if a.startswith(k+'_')]
    clave = clave[instante%len(clave)]
    v = np.linalg.norm(U[clave],axis=2)
    centro = h//2
    x0 = int((1000-r)*.32)
    caja = (40.5-x0*20/r,30.5-centro*20/r,40.5+(1000-x0)*20/r,30.5+(h-centro)*20/r)
    fondo = color(v[::-1]).resize((1000,h),Image.Resampling.BILINEAR,box=caja)
    d = ImageDraw.Draw(fondo,'RGBA')
    for j,linea in enumerate(L[clave]):
        p = np.rint(np.asarray(linea,dtype=float)*[r,-r]+[x0,centro]).astype(int)
        d.line(list(map(tuple,p)),fill=(225,255,255,77),width=2)
        ok = (p[:,0]>2)&(p[:,0]<998)&(p[:,1]>3)&(p[:,1]<h-4)
        if etiqueta:
            ok &= (p[:,1]>67)|(p[:,0]>300)
        for i in np.flatnonzero(ok[:-3]&ok[3:]):
            trazos[(int(i)-j*13)%40].append(tuple((p[[i,i+3]]+[40,y]).flatten().tolist()))
    pol = perfil_girado(k)[2]*[r,-r]+[x0,centro]
    d.polygon(list(map(tuple,pol)),fill=FONDO,outline=BLANCO,width=3)
    if etiqueta:
        d.rounded_rectangle((12,10,289,61),12,fill=(12,20,35,231))
        texto(fondo,30,35,NOMBRES[k],32,ancho=245)
    im.paste(fondo,(40,y))

def escala(im):
    """Dibuja en im la leyenda común de rapidez en unidades SI. No devuelve valor."""
    texto(im,49,1550,'Rapidez (m/s)',30)
    im.paste(color(np.linspace(0,15,600)[None,:]).resize((600,22)),(323,1524))
    for i in range(4):
        texto(im,323+i*200,1570,str(i*5),27,ancla='mm')

@lru_cache(10)
def escena(fase,instante):
    """Devuelve la base de cada fase narrativa y sus trazos para la muestra temporal indicada."""
    im = Image.new('RGB',(1080,1920),'#80001E' if fase==10 else FONDO)
    d = ImageDraw.Draw(im)
    trazos = [[] for _ in range(40)]
    im.paste(LOGO,(42,24))
    texto(im,157,76,'REOX LAB',55,ORO,800)
    d.rounded_rectangle((44,134,550,195),30,fill='#80001E' if fase!=10 else FONDO)
    texto(im,297,164,'Modelado con OpenFOAM',33,ancla='mm')
    if fase==10:
        im.paste(LOGO.resize((225,255)),(427,465))
        texto(im,540,865,'¡Suscríbete!',106,ORO,800,'mm')
        texto(im,540,1000,'Ciencia y tecnología sin humo',51,BLANCO,600,'mm')
        texto(im,540,1220,'@reoxlab',70,ORO,700,'mm')
        return im,trazos
    escala(im)
    if fase==0:
        texto(im,45,266,'¿Qué perfil gana?',75)
        texto(im,48,344,'Al final, las cinco eficiencias.',43,ORO)
        for i,k in enumerate(NOMBRES):
            panel(im,k,399+i*220,208,530,instante,trazos)
    elif fase<=5:
        k = ORDEN[fase-1]
        texto(im,45,298,NOMBRES[k],85)
        texto(im,48,400,['','Aire a 10 m/s','Aumenta el espesor','El perfil más grueso','Aparecen aristas','La cara frontal es plana'][fase],48,ORO)
        panel(im,k,490,725,775,instante,trazos,False)
        texto(im,48,1300,['','El aire rodea el perfil.','Se mantiene la cuerda.','Se ensancha la estela.','El flujo se separa.','Se forman vórtices.'][fase],51)
        texto(im,48,1400,'Ángulo de ataque constante',39,ORO,500)
    elif fase==6:
        texto(im,45,278,'Malla del NACA 0012',62)
        im.paste(Image.open('resultados/malla.png'),(40,350))
        texto(im,48,788,'210 890 celdas   ·   10 m/s   ·   5°',43,ORO)
        d.rounded_rectangle((40,855,1040,1070),20,fill='#24242a')
        for i,s in enumerate(['model           kOmegaSST;','turbulence      on;']):
            d.text((80,890+i*78),s,font=ImageFont.truetype('DejaVuSansMono.ttf',50),fill=BLANCO)
        panel(im,ORDEN[0],1110,366,665,0,trazos,False)
    elif fase<=8:
        texto(im,46,268,'¿Qué revela la estela?' if fase==7 else 'La rapidez en la estela',64)
        for i,k in enumerate([ORDEN[0],ORDEN[-1]]):
            y = 355+575*i
            panel(im,k,y,548,495,instante,trazos)
            if fase==8:
                # Corte en x = 1,3 m. La abscisa del gráfico se expresa en m/s.
                clave = [a for a in L.files if a.startswith(k+'_')]
                v = np.linalg.norm(U[clave[instante%len(clave)]][:,66],axis=1)
                x = 40+int((1000-495)*.32)+round(1.3*495)
                d.line((x,y+45,x,y+503),fill=BLANCO,width=2)
                d.rectangle((850,y,1040,y+547),fill='#102030')
                texto(im,945,y+28,'m/s',26,ORO,700,'mm')
                for j in (0,10,15):
                    xx = 872+9*j
                    d.line((xx,y+53,xx,y+490),fill='#456070',width=2)
                    texto(im,xx,y+516,str(j),23,ancla='mm')
                d.line([(872+9*v[j],y+274-495*U['ys'][j]) for j in range(22,39)],fill='#ffce64',width=5)
        if fase==8:
            for grupo in trazos:
                grupo[:] = [seg for seg in grupo if max(seg[0],seg[2])<850]
    else:
        texto(im,45,283,'Eficiencia  Cl/Cd',71)
        texto(im,48,376,'Sustentación por unidad de resistencia',39,ORO)
        panel(im,ORDEN[0],458,345,650,0,trazos)
        for i,k in enumerate(ORDEN):
            y = 884+i*103
            c = ORO if i==0 else BLANCO
            texto(im,55,y,NOMBRES[k],46,c)
            texto(im,920,y,valor(k),53,c,800,'rm')
            d.rectangle((55,y+37,55+int(865*DATOS['perfiles'][k]['eficiencia']/DATOS['perfiles'][ORDEN[0]]['eficiencia']),y+43),fill=ORO)
        texto(im,50,1430,'El modelo SST sobrestima el arrastre.',36,ORO)
    return im,trazos

def cuadro(n):
    """Devuelve el fotograma RGB n a 30 fps. Los trazos indican sentido, sin escala temporal física."""
    fase = int(np.searchsorted([3,10,12.5,15,17.5,20,24,27,36,42],n/30,side='right'))
    base,trazos = escena(fase,(n//20)%6 if fase in (0,4,5,7,8) else 0)
    im = base.copy()
    d = ImageDraw.Draw(im,'RGBA')
    for j,a in enumerate([255,144,65]):
        for segmento in trazos[(n-j*3)%40]:
            d.line(segmento,fill=(255,255,245,a),width=4-j)
    return im

def render():
    """Sin argumentos, escribe portada y vídeo con el tema local. Propaga los errores de FFmpeg."""
    wav = Path.home()/f'musica-reoxlab/reoxlab-tema-{TEMA}-45s-norm.wav'
    cuadro(900).save(SLUG+'-portada.png')
    cmd = 'ffmpeg -loglevel error -y -f rawvideo -pix_fmt rgb24 -s 1080x1920 -r 30 -i - -i'.split()
    cmd += [str(wav)]+'-t 45 -c:v libx264 -preset veryfast -crf 17 -pix_fmt yuv420p -c:a aac -b:a 192k -movflags +faststart'.split()
    with subprocess.Popen(cmd+[SLUG+'-9x16-v110.mp4'],stdin=subprocess.PIPE) as p:
        for n in range(1350):
            p.stdin.write(cuadro(n).tobytes())
    if p.returncode:
        raise RuntimeError(p.returncode)

if __name__=='__main__':
    render()
