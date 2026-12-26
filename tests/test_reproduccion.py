"""Valores publicados. Si uno falla, no se sigue adelante con el proyecto."""

import pytest

from puntociego import datos
from puntociego.ajuste import Problema


def mejora(p):
    return p.ajusta(False).chi2 - p.ajusta(True).chi2


def test_desi_solo_lcdm():
    a = Problema(bao=datos.desi_dr2()).ajusta(False)
    assert a.parametros["om"] == pytest.approx(0.2975, abs=0.001)  # 2503.14738, ec. 17


def test_dovekie_solo_lcdm():
    a = Problema(sn=datos.dovekie()).ajusta(False)
    assert a.parametros["om"] == pytest.approx(0.330, abs=0.002)  # 2511.07517, tabla 10


def test_desi_con_cmb_comprimido():
    p = Problema(bao=datos.desi_dr2(), cmb=True)
    assert mejora(p) == pytest.approx(8.0, abs=0.4)  # 2503.14738, tabla 6


def test_desi_con_pantheonplus():
    p = Problema(sn=datos.pantheonplus(), bao=datos.desi_dr2())
    assert mejora(p) == pytest.approx(4.9, abs=0.2)  # 2503.14738, tabla 6
