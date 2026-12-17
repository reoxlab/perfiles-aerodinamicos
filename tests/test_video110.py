"""Pruebas del montaje con los campos publicados."""
import numpy as np
from video110 import cuadro, ORDEN, valor, DATOS, TEMA, U

def test_medidas():
    """Sin parámetros ni retorno, verifica los cocientes de medias y su orden."""
    assert [valor(k) for k in ORDEN] == ['6,50','6,05','5,61','2,29','0,18']
    for k in ORDEN:
        f = DATOS['perfiles'][k]
        assert np.isclose(f['Cl']['media']/f['Cd']['media'],f['eficiencia'])

def test_montaje():
    """Sin parámetros ni retorno, verifica tema, corte, dimensiones y movimiento inicial."""
    assert TEMA == 'pulso'
    assert np.isclose(U['xs'][66],1.3)
    assert cuadro(0).size == (1080,1920)
    assert cuadro(0).tobytes() != cuadro(1).tobytes()
    assert cuadro(1259).getpixel((0,0)) != cuadro(1260).getpixel((0,0))

def test_instantaneas():
    """Sin parámetros ni retorno, comprueba que se dibujan los seis campos transitorios."""
    for n in range(810,930,20):
        assert cuadro(n).mode == 'RGB'
    for n in range(450,570,20):
        assert cuadro(n).mode == 'RGB'
