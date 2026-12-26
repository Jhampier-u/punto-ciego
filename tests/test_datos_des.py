import numpy as np

from puntociego import datos


def test_el_orden_de_des_es_el_de_cobaya():
    t, sn = datos.tabla_des("des/DES-Dovekie_HD.csv"), datos.dovekie()
    np.testing.assert_array_equal(t["zHD"].astype(float), sn.z_hd)
    np.testing.assert_array_equal(t["MU"].astype(float), sn.mu)


def test_los_patrones_reconstruyen_la_covarianza_total():
    sigma = 1 / np.sqrt(np.diag(datos.dovekie(solo_estadistica=True).precision))
    v = np.hstack(list(datos.patrones_des().values())) / sigma[:, None]
    publicada = np.linalg.inv(datos.dovekie().precision) / np.outer(sigma, sigma)
    sistematica = publicada - np.eye(len(sigma))
    error = np.linalg.norm(v @ v.T - sistematica) / np.linalg.norm(sistematica)
    assert error < 0.01


def test_el_patron_de_masa_afecta_a_las_masas_correctas():
    # MASSLOC mueve 0.3 dex la frontera de masa, que esta en 10. Los metadatos vienen
    # en otro orden: si el cruce por identificador fallara, no habria contraste.
    hd = datos.tabla_des("des/DES-Dovekie_HD.csv")
    meta = datos.tabla_des("des/DES-Dovekie_Metadata.csv")
    donde = {clave: i for i, clave in enumerate(zip(meta["CID"], meta["IDSURVEY"], strict=True))}
    orden = [donde[clave] for clave in zip(hd["CID"], hd["IDSURVEY"], strict=True)]
    masa = meta["HOST_LOGMASS"].astype(float)[orden]
    patron = np.abs(datos.patrones_des()["MASSLOC"][:, 0])
    dentro = (masa > 10) & (masa < 10.3)
    assert patron[dentro].mean() > 5 * patron[~dentro].mean()
