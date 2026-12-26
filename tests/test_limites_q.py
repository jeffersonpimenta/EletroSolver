"""Limites de reativo (Qmin/Qmax) em barras PV."""
import copy
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import EletroSolver as es
from EletroSolver import Barra, Linha, SistemaPotencia, montar_ybus
from _helpers import sistema_5
from _ieee_data import CASE14, build_system


def _resolver(sistema):
    sistema.calcular_fluxo()
    assert sistema.convergiu
    return np.array([(b.V, b.theta, b.P, b.Q) for b in sistema.barras])


def _conferir(sistema, tol=1e-5):
    """Balanco de potencia e complementaridade entre Q e V em cada PV."""
    V, th = np.array([(b.V, b.theta) for b in sistema.barras]).T
    P, Q = sistema.fluxo_potencia(V, th)
    for i, b in enumerate(sistema.barras):
        assert np.isclose(b.P, P[i], atol=tol) and np.isclose(b.Q, Q[i], atol=tol)
        if b.tipo != 2:
            continue
        lado = sistema.pv_limitadas.get(i + 1)
        if lado is None:
            assert b.V == b.Vset
            assert b.Qmin is None or b.Q >= b.Qmin - tol
            assert b.Qmax is None or b.Q <= b.Qmax + tol
        elif lado == "Qmax":
            assert b.Q == b.Qmax and b.V <= b.Vset + tol
        else:
            assert b.Q == b.Qmin and b.V >= b.Vset - tol


def _quatro_barras():
    """PV 2 estoura Qmax com V alta e empurra a PV 3 para baixo de Qmin.

    Ao limitar a 2 a tensao cai e a 3 deve voltar a PV.
    """
    linhas = [Linha(1, 2, z=0.02 + 0.2j), Linha(2, 3, z=0.01 + 0.05j),
              Linha(3, 4, z=0.02 + 0.2j), Linha(1, 4, z=0.02 + 0.2j)]
    barras = [Barra(0, 3, 1.0, 0, 0, 0),
              Barra(1, 2, 1.08, 0, 0.2, 0, Qmax=0.1),
              Barra(2, 2, 1.0, 0, 0.1, 0, Qmin=-0.3, Qmax=0.5),
              Barra(3, 1, 1.0, 0, -0.5, -0.2)]
    return SistemaPotencia(barras, montar_ybus(4, linhas), linhas=linhas)


def test_limites_folgados_nao_mudam_nada():
    livre, folgado = build_system(CASE14), build_system(CASE14)
    for b in folgado.barras:
        b.Qmin, b.Qmax = -10, 10
    assert np.array_equal(_resolver(livre), _resolver(folgado))
    assert livre.pv_limitadas == folgado.pv_limitadas == {}
    assert livre.convergencia == folgado.convergencia


def test_qmax_limita_e_equivale_a_barra_pq():
    sistema = build_system(CASE14)
    sistema.alterar_barra(3, Qmax=-0.05)
    res = _resolver(sistema)
    assert sistema.pv_limitadas == {3: "Qmax"}
    assert sistema.barras[2].tipo == 2
    assert sistema.barras[2].V < 1.01 and sistema.barras[2].Vset == 1.01
    _conferir(sistema)

    pq = build_system(CASE14)
    pq.alterar_barra(3, tipo=1, Q=-0.05)
    assert np.allclose(res, _resolver(pq), atol=1e-6)
    # A Jacobiana final trata a barra limitada como PQ.
    assert sistema.calcular_sensibilidade().shape == pq.calcular_sensibilidade().shape


def test_qmin_limita_e_tensao_sobe():
    sistema = build_system(CASE14)
    livre = _resolver(build_system(CASE14))
    sistema.alterar_barra(3, Qmin=livre[2, 3] + 0.1)
    _resolver(sistema)
    assert sistema.pv_limitadas == {3: "Qmin"}
    assert sistema.barras[2].V > 1.01
    _conferir(sistema)


def test_barra_volta_a_pv():
    livre = _quatro_barras()
    livre.alterar_barra(2, Qmax=float("inf"))
    livre.alterar_barra(3, Qmin=float("-inf"))
    _resolver(livre)
    assert livre.barras[1].Q > 0.1 and livre.barras[2].Q < -0.3

    sistema = _quatro_barras()
    _resolver(sistema)
    assert sistema.pv_limitadas == {2: "Qmax"}
    assert sistema.barras[2].V == 1.0
    _conferir(sistema)


def test_teto_de_trocas_evita_ciclo(monkeypatch):
    monkeypatch.setattr(es, "MAX_RETORNOS_PV", 0)
    sistema = _quatro_barras()
    with pytest.warns(UserWarning, match="retorn"):
        sistema.calcular_fluxo()
    assert sistema.convergiu
    assert sistema.pv_limitadas == {2: "Qmax", 3: "Qmin"}


def test_idempotente():
    for sistema in (_quatro_barras(), build_system(CASE14)):
        if sistema.n_barras == 14:
            sistema.alterar_barra(3, Qmax=-0.05)
        a = _resolver(sistema)
        limitadas = dict(sistema.pv_limitadas)
        for _ in range(3):
            assert np.allclose(_resolver(sistema), a, atol=1e-6)
            assert sistema.pv_limitadas == limitadas


def test_setpoint_segue_a_barra_para_outro_sistema():
    sistema = _quatro_barras()
    a = _resolver(sistema)
    outro = SistemaPotencia(copy.deepcopy(sistema.barras), sistema.Y)
    assert np.allclose(_resolver(outro), a, atol=1e-6)


@pytest.mark.parametrize("direto", [True, False])
def test_usuario_muda_V_ou_limite(direto):
    sistema = _quatro_barras()
    _resolver(sistema)
    barra = sistema.barras[1]
    limitada = barra.V
    assert limitada < 1.08
    # Afrouxar o limite recupera o set-point original.
    sistema.alterar_barra(2, Qmax=5.0)
    _resolver(sistema)
    assert barra.V == 1.08 and sistema.pv_limitadas == {3: "Qmin"}
    # Um novo V, mesmo igual ao resultado limitado, vira o set-point.
    sistema.alterar_barra(2, Qmax=0.1)
    _resolver(sistema)
    novo = barra.V
    if direto:
        barra.V = novo
    else:
        sistema.alterar_barra(2, V=novo)
    sistema.alterar_barra(2, Qmax=5.0)
    _resolver(sistema)
    assert barra.V == barra.Vset == novo


def test_sem_limites_troca_de_tipo_usa_V_atual():
    # Comportamento historico: PQ resolvida que vira PV segura a tensao atual.
    sistema = sistema_5()
    _resolver(sistema)
    V = sistema.v(2)
    sistema.alterar_barra(2, tipo=2)
    _resolver(sistema)
    assert sistema.v(2) == V


def test_nao_convergencia_preserva_estado_e_setpoint():
    sistema = _quatro_barras()
    a = _resolver(sistema)
    sistema.alterar_barra(4, P=-50)
    with pytest.warns(UserWarning):
        sistema.calcular_fluxo()
    assert not sistema.convergiu and sistema.pv_limitadas == {}
    assert [b.V for b in sistema.barras] == list(a[:, 0])
    sistema.alterar_barra(4, P=-0.5)
    assert np.allclose(_resolver(sistema), a, atol=1e-6)


def test_validacao():
    with pytest.raises(ValueError):
        Barra(0, 2, 1.0, 0, 0, 0, Qmin=1, Qmax=0)
    with pytest.raises(ValueError):
        Barra(0, 2, 1.0, 0, 0, 0, Qmin=float("nan"))
    sistema = _quatro_barras()
    with pytest.raises(ValueError):
        sistema.alterar_barra(3, Qmin=0.6)      # acima do Qmax ja definido
    assert sistema.barras[2].Qmin == -0.3
    sistema.alterar_barra(3, Qmin=0.6, Qmax=0.7)
    sistema.barras[2].Qmax = 0.0                # atribuicao direta incoerente
    with pytest.raises(ValueError):
        sistema.calcular_fluxo()
