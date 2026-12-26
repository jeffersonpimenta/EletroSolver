"""Deteccao estrutural de redes de sequencia sem caminho para a terra."""
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from Faltas import Carga, EstudoCurtoCircuito, Gerador, Ramo
from _seq_data import sistema_dummy, verificar_kcl


def test_redes_nao_aterradas_aleatorias_sempre_detectadas():
    rng = np.random.default_rng(0)
    for _ in range(200):
        z = rng.uniform(.01, 1, (3, 2)) @ np.array([1, 1j])
        est = EstudoCurtoCircuito(
            sistema_dummy(3), [Gerador(1, X1=.1, X0=.05, aterrado=False)],
            [Ramo(1, 2, z1=z[0], z0=3 * z[0]),
             Ramo(2, 3, z1=z[1], z0=3 * z[1]),
             Ramo(1, 3, z1=z[2], z0=3 * z[2])])
        with pytest.raises(np.linalg.LinAlgError, match="singular"):
            _ = est.Z0
        with pytest.raises(np.linalg.LinAlgError, match="terra"):
            est.falta_monofasica(2)


def _com_barra_atras_de_dd():
    return EstudoCurtoCircuito(
        sistema_dummy(4), [Gerador(1, X1=.1, X0=.05)],
        [Ramo(1, 2, z1=.1j, z0=.3j),
         Ramo(2, 3, z1=.1j, z0=.1j, ligacao="Dd"),
         Ramo(3, 4, z1=.1j, z0=.3j)])


def test_z0_parcial():
    Z0 = _com_barra_atras_de_dd().Z0
    assert np.allclose(Z0[:2, :2], [[.05j, .05j], [.05j, .35j]])
    assert (Z0[:2, 2:] == 0).all() and (Z0[2:, :2] == 0).all()
    assert np.isnan(Z0[2:, 2:]).all()


@pytest.mark.parametrize("tipo", ["monofasica", "bifasica_terra"])
def test_componente_isolado_nao_bloqueia_demais_barras(tipo):
    est = _com_barra_atras_de_dd()
    res = getattr(est, f"falta_{tipo}")(2)
    assert np.isfinite(res["V_fase"]).all()
    assert (res["V_seq"][0][2:] == 0).all()
    verificar_kcl(est, res)
    for barra in (3, 4):
        with pytest.raises(np.linalg.LinAlgError,
                           match=f"barra {barra}.*caminho para a terra"):
            getattr(est, f"falta_{tipo}")(barra)
        assert est.falta_bifasica(barra) is not None


def test_b0_aterra_somente_quando_incluido():
    dados = ([Gerador(1, X1=.1)], [Ramo(1, 2, z1=.1j, z0=.3j, b0=.1)])
    est = EstudoCurtoCircuito(sistema_dummy(2), *dados)
    verificar_kcl(est, est.falta_monofasica(2))
    est = EstudoCurtoCircuito(sistema_dummy(2), *dados,
                              incluir_shunt_linha=False)
    with pytest.raises(np.linalg.LinAlgError):
        est.falta_monofasica(2)


def test_aterramento_fraco_nao_e_falso_positivo():
    est = EstudoCurtoCircuito(
        sistema_dummy(2), [Gerador(1, X1=.1, X0=.05, Zn=1e4)],
        [Ramo(1, 2, z1=1e-4j, z0=1e-4j)])
    assert np.isclose(abs(est.falta_monofasica(2)["I_seq"][0]), 1 / 3e4,
                      rtol=1e-3)


def test_ressonancia_exata_detectada():
    # X0 = 0.5 (y = -2j) cancela b0/2 = 2 na barra 1; barra 2 idem.
    est = EstudoCurtoCircuito(
        sistema_dummy(2), [Gerador(1, X1=.1, X0=.5), Gerador(2, X1=.1, X0=.5)],
        [Ramo(1, 2, z1=.1j, z0=.3j, b0=4.0)])
    with pytest.raises(np.linalg.LinAlgError, match="singular"):
        est.falta_monofasica(1)


def test_sequencia_positiva_sem_fonte():
    ger, ramos = [Gerador(1, X1=.1)], [Ramo(2, 3, z1=.13j)]
    with pytest.raises(np.linalg.LinAlgError, match="positiva.*2, 3"):
        EstudoCurtoCircuito(sistema_dummy(3), ger, ramos)
    # uma carga ja fornece caminho shunt
    est = EstudoCurtoCircuito(sistema_dummy(3), ger, ramos,
                              cargas=[Carga(3, 1.0, .2)])
    assert np.isfinite(est.Z1).all()
    with pytest.raises(np.linalg.LinAlgError):
        EstudoCurtoCircuito(sistema_dummy(3), ger, ramos,
                            cargas=[Carga(3, 1.0, .2)], incluir_cargas=False)
