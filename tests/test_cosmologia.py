import camb
import numpy as np
import pytest

from puntociego import cosmologia as cos

CASOS = [(-1.0, 0.0), (-0.8, -0.7)]


def camb_de(p):
    q = camb.CAMBparams()
    q.set_cosmology(H0=100 * p.h, ombh2=p.wb, omch2=p.wbc - p.wb, mnu=0.06, omk=0, tau=0.054)
    q.set_dark_energy(w=p.w0, wa=p.wa, dark_energy_model="ppf")
    return camb.get_background(q)


@pytest.mark.parametrize("w0,wa", CASOS)
def test_distancias_coinciden_con_camb(w0, wa):
    p = cos.Parametros(0.31, 0.68, 0.0223, w0, wa)
    z = np.array([0.01, 0.1, 0.5, 1.0, 2.33])
    esperado = camb_de(p).comoving_radial_distance(z)
    np.testing.assert_allclose(cos.distancia_comovil(z, p), esperado, rtol=2e-4)


@pytest.mark.parametrize("w0,wa", CASOS)
@pytest.mark.parametrize("om", [0.29, 0.31, 0.35])
def test_theta_star_coincide_con_camb(om, w0, wa):
    p = cos.Parametros(om, (0.1427 / om) ** 0.5, 0.0223, w0, wa)
    esperado = camb_de(p).get_derived_params()["thetastar"] / 100
    # un tercio del error del prior (2.6e-6) seria demasiado: se exige 1e-6
    assert cos.theta_star(p) == pytest.approx(esperado, abs=1e-6)


def test_horizonte_de_sonido_en_el_punto_de_referencia():
    h = 0.68
    p = cos.Parametros((0.1432 + cos.OMEGA_NU) / h**2, h, 0.02236)
    assert cos.horizonte_sonido(p) == pytest.approx(147.05)


def test_rechaza_redshift_fuera_de_la_malla():
    with pytest.raises(ValueError, match="fuera de"):
        cos.distancia_comovil(3.0, cos.Parametros(0.3, 0.7, 0.022))


def test_rechaza_universo_sin_expansion():
    with pytest.raises(ValueError, match="no positivo"):
        cos.hubble(0.5, cos.Parametros(5.0, 0.7, 0.022, w0=1.0))
