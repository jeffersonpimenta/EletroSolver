"""Contribuicoes de ramo nas duas extremidades: KCL em todas as sequencias."""
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from Faltas import Carga, EstudoCurtoCircuito, Gerador, Ramo
from _seq_data import TIPOS, sistema_dummy, verificar_kcl


@pytest.mark.parametrize("tipo", TIPOS)
@pytest.mark.parametrize("barra", [1, 2])
@pytest.mark.parametrize("ligacao", ["linha", "Dyn", "YNd"])
def test_kcl_com_tap(tipo, barra, ligacao):
    est = EstudoCurtoCircuito(
        sistema_dummy(2),
        [Gerador(1, X1=0.1, X0=0.05), Gerador(2, X1=0.2, X0=0.1)],
        [Ramo(1, 2, z1=0.1j, z0=0.3j, tap=0.9, ligacao=ligacao)],
        cargas=[Carga(2, P=0.5, Q=0.2)])
    verificar_kcl(est, getattr(est, f"falta_{tipo}")(barra))


def test_tap_corrente_difere_entre_extremidades():
    est = EstudoCurtoCircuito(
        sistema_dummy(2), [Gerador(1, X1=0.1, X0=0.05)],
        [Ramo(1, 2, z1=0.1j, z0=0.3j, tap=0.9)])
    res = est.falta_trifasica(2)
    lin = res["contrib_linha"][0]
    assert np.isclose(lin["I_seq_para"][1], res["I_seq"][1])
    assert np.isclose(lin["I_seq"][1], res["I_seq"][1] / 0.9)
    assert np.isclose(lin["I_fase_para"]["a"], res["I_fase"]["a"])


@pytest.mark.parametrize("ligacao, falta, aterrada, outra", [
    ("Dyn", 2, "I_seq_para", "I_seq"), ("YNd", 1, "I_seq", "I_seq_para")])
def test_corrente_de_terra_do_enrolamento_aterrado(ligacao, falta, aterrada,
                                                   outra):
    # Unico caminho de terra na barra em falta: o proprio transformador.
    est = EstudoCurtoCircuito(
        sistema_dummy(2), [Gerador(3 - falta, X1=0.1, X0=0.05)],
        [Ramo(1, 2, z1=0.1j, z0=0.1j, ligacao=ligacao)])
    res = est.falta_monofasica(falta)
    sinal = 1 if aterrada == "I_seq_para" else -1   # sentido de -> para
    lin = res["contrib_linha"][0]
    assert np.isclose(lin[aterrada][0], sinal * res["I_seq"][0])
    assert np.isclose(lin[aterrada][0], sinal * -2j)
    assert lin[outra][0] == 0
    verificar_kcl(est, res)


@pytest.mark.parametrize("ligacao", ["linha", "YNyn", "Dyn", "YNd"])
@pytest.mark.parametrize("tipo", ["trifasica", "bifasica"])
def test_sem_sequencia_zero_i0_nulo(ligacao, tipo):
    est = EstudoCurtoCircuito(
        sistema_dummy(2), [Gerador(1, X1=0.1, X0=0.05)],
        [Ramo(1, 2, z1=0.1j, z0=0.3j, b1=0.1, b0=0.1, ligacao=ligacao)])
    _ = est.Z0  # rede ja montada nao pode contaminar o resultado
    res = getattr(est, f"falta_{tipo}")(2)
    for lista in ("contrib_linha", "contrib_gerador", "contrib_shunt_linha"):
        for c in res[lista]:
            assert c["I_seq"][0] == 0
            assert c.get("I_seq_para", (0,))[0] == 0


@pytest.mark.parametrize("semente", range(25))
def test_kcl_redes_mistas_aleatorias(semente):
    """Malhas com taps, cargas, shunts, defasagens e todas as ligacoes."""
    rng = np.random.default_rng(semente)
    n = 7
    ligacoes = ["linha", "YNyn", "Dyn", "YNd", "Dd", "Yy", "Yyn", "YNy"]
    pot = rng.choice([0, 30, -30, 150], n)   # potencial de fase => coerente
    pares = [(int(rng.integers(1, j)), j) for j in range(2, n + 1)]
    pares += [(1, n), (n, 3), (2, 5)]
    ramos = [
        Ramo(i, j, z1=complex(0.01, rng.uniform(.05, .2)),
             z2=complex(0.01, rng.uniform(.05, .2)),
             z0=complex(0.03, rng.uniform(.1, .5)),
             b1=rng.uniform(0, .1), b0=rng.choice([0, .05]),
             tap=rng.uniform(.9, 1.1), ligacao=str(rng.choice(ligacoes)),
             defasagem=float(pot[j - 1] - pot[i - 1]))
        for i, j in pares]
    est = EstudoCurtoCircuito(
        sistema_dummy(n),
        [Gerador(1, X1=.1, X2=.12, X0=.05, R1=.01, Zn=.02),
         Gerador(n, X1=.2, X0=.08)],
        ramos, cargas=[Carga(3, 1.0, .4), Carga(5, .3, -.1)])
    estudados = 0
    for barra in range(1, n + 1):
        for tipo in TIPOS:
            try:
                res = getattr(est, f"falta_{tipo}")(barra, Zf=0.01)
            except np.linalg.LinAlgError:
                assert "terra" in tipo or tipo == "monofasica"
                assert np.isnan(est.Z0[barra - 1, barra - 1])
                continue
            estudados += 1
            assert np.isfinite(res["V_fase"]).all()
            verificar_kcl(est, res)
    assert estudados >= 2 * n
