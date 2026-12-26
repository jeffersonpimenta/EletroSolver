"""Defasagem angular de transformadores Dyn/YNd."""
import warnings
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from Faltas import EstudoCurtoCircuito, Gerador, Ramo
from _seq_data import TIPOS, sistema_dummy, verificar_kcl


def _estudo(ligacao="Dyn", defasagem=None, **kw):
    # barra 1 -linha- 2 -trafo- 3 -linha- 4, fontes nas pontas
    return EstudoCurtoCircuito(
        sistema_dummy(4),
        [Gerador(1, X1=.1, X2=.13, X0=.05), Gerador(4, X1=.3, X0=.1)],
        [Ramo(1, 2, z1=.1j, z0=.3j, b1=.05, b0=.03),
         Ramo(2, 3, z1=.08j, z0=.08j, tap=.95, ligacao=ligacao,
              defasagem=defasagem),
         Ramo(3, 4, z1=.02 + .1j, z0=.3j)], **kw)


def test_dyn_falta_monofasica_no_lado_yn_resultado_classico():
    # Livro-texto: 1 pu no lado yn => duas fases com 1/sqrt(3) no lado delta.
    est = EstudoCurtoCircuito(
        sistema_dummy(2), [Gerador(1, X1=.1)],
        [Ramo(1, 2, z1=.1j, z0=.1j, ligacao="Dyn")])
    res = est.falta_monofasica(2)
    Ia = res["I_fase"]["a"]
    lin = res["contrib_linha"][0]
    np.testing.assert_allclose(
        [lin["I_fase"][f] / Ia for f in "abc"],
        [1 / np.sqrt(3), -1 / np.sqrt(3), 0], atol=1e-12)
    np.testing.assert_allclose(
        [lin["I_fase_para"][f] / Ia for f in "abc"], [1, 0, 0], atol=1e-12)
    np.testing.assert_allclose(
        [res["contrib_gerador"][0]["I_fase"][f] / Ia for f in "abc"],
        [1 / np.sqrt(3), -1 / np.sqrt(3), 0], atol=1e-12)


@pytest.mark.parametrize("ligacao, esperado", [
    ("Dyn", 30), ("YNd", 30), ("linha", 0), ("YNyn", 0), ("Dd", 0)])
def test_defasagem_padrao(ligacao, esperado):
    est = _estudo(ligacao)
    np.testing.assert_allclose(est.falta_trifasica(1)["defasagem"],
                               [0, 0, esperado, esperado])
    np.testing.assert_allclose(est.falta_trifasica(4)["defasagem"],
                               [-esperado, -esperado, 0, 0])


@pytest.mark.parametrize("tipo", TIPOS)
@pytest.mark.parametrize("barra", [1, 2, 3, 4])
def test_so_angulos_mudam_e_kcl_vale(tipo, barra):
    com = _estudo()
    sem = _estudo(incluir_defasagem=False)
    rc = getattr(com, f"falta_{tipo}")(barra)
    rs = getattr(sem, f"falta_{tipo}")(barra)
    k = barra - 1
    assert rc["Vf"] == rs["Vf"]
    np.testing.assert_allclose(rc["I_seq"], rs["I_seq"])
    np.testing.assert_allclose(rc["V_fase"][k], rs["V_fase"][k], atol=1e-12)
    np.testing.assert_allclose(np.abs(rc["V_seq"]), np.abs(rs["V_seq"]),
                               atol=1e-12)
    np.testing.assert_allclose(rc["V_seq"][0], rs["V_seq"][0])
    phi = np.radians(rc["defasagem"])
    np.testing.assert_allclose(rc["V_seq"][1], rs["V_seq"][1] * np.exp(1j * phi),
                               atol=1e-12)
    np.testing.assert_allclose(rc["V_seq"][2],
                               rs["V_seq"][2] * np.exp(-1j * phi), atol=1e-12)
    assert not rs["defasagem"].any()
    verificar_kcl(com, rc)
    verificar_kcl(sem, rs)


@pytest.mark.parametrize("lado", [1, -1])
def test_equivale_a_tap_complexo_na_matriz(lado):
    """Referencia independente: rede com tap complexo no transformador."""
    est = _estudo()
    k, m = 3, (1, 2)
    fase = np.exp(-1j * lado * np.radians(30))   # V_para = V_de / (tap*fase)
    Y = (est.Y1 if lado == 1 else est.Y2).copy()
    Y[m] /= np.conj(fase)
    Y[m[::-1]] /= fase
    Z = np.linalg.inv(Y)
    res = est.falta_monofasica(k + 1)
    if lado == 1:
        Vpre = np.exp(1j * np.radians([-30, -30, 0, 0]))
        esperado = Vpre - Z[:, k] * res["I_seq"][1]
    else:
        esperado = -Z[:, k] * res["I_seq"][2]
    np.testing.assert_allclose(res["V_seq"][1 if lado == 1 else 2], esperado,
                               atol=1e-12)


def test_sem_defasagem_reproduz_resultado_antigo():
    # valores fechados do modelo sem rotacao: lado delta com I1 = I2 = I0f.
    est = EstudoCurtoCircuito(
        sistema_dummy(2), [Gerador(1, X1=.1)],
        [Ramo(1, 2, z1=.1j, z0=.1j, ligacao="Dyn")], incluir_defasagem=False)
    res = est.falta_monofasica(2)
    lin = res["contrib_linha"][0]
    np.testing.assert_allclose(lin["I_seq"], [0, -2j, -2j], atol=1e-12)
    np.testing.assert_allclose(res["V_seq"][1], [.8, .6])
    np.testing.assert_allclose(res["V_seq"][2], [-.2, -.4])


def _malha(def_a, def_b):
    return EstudoCurtoCircuito(
        sistema_dummy(2), [Gerador(1, X1=.1, X0=.05)],
        [Ramo(1, 2, z1=.1j, z0=.1j, ligacao="Dyn", defasagem=def_a),
         Ramo(1, 2, z1=.1j, z0=.1j, ligacao="Dyn", defasagem=def_b)])


def test_malha_inconsistente_avisa_e_desliga():
    with pytest.warns(UserWarning, match="defasagem"):
        est = _malha(30, -30)
        res = est.falta_monofasica(2)
    assert not res["defasagem"].any()
    assert np.isclose(np.angle(res["V_seq"][1][0]), 0)
    verificar_kcl(est, res)


def test_malha_consistente_modulo_360_nao_avisa():
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        res = _malha(330, -30).falta_monofasica(2)
    np.testing.assert_allclose(res["defasagem"], [30, 0])
