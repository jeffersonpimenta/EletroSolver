"""Divergencia sem corromper as barras, nucleo vetorizado e caminho esparso."""
import os
import sys
import warnings

import numpy as np
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import EletroSolver as es
from EletroSolver import Barra, Linha, SistemaPotencia, montar_ybus
from _helpers import sistema_5
from _ieee_data import CASE14, build_system


def _estado(sistema):
    return [(b.V, b.theta, b.P, b.Q) for b in sistema.barras]


def _duas_barras(P):
    Y = np.array([[-10j, 10j], [10j, -10j]])
    return SistemaPotencia([Barra(0, 3, 1.0, 0, 0, 0), Barra(1, 1, 1.0, 0, P, 0)], Y)


# --- Nao-convergencia ---

def test_divergencia_nao_corrompe_o_estado():
    sistema = _duas_barras(-8)
    antes = _estado(sistema)
    with pytest.warns(UserWarning, match="nao convergiu"):
        sistema.calcular_fluxo()
    assert sistema.convergiu is False and sistema.convergencia is None
    assert _estado(sistema) == antes

    sistema.alterar_barra(2, P=-1)
    sistema.calcular_fluxo()
    assert sistema.convergiu
    assert np.isclose(sistema.v(2), 0.99494, atol=1e-4)


def test_jacobiano_singular_preserva_o_estado():
    Y = np.zeros((3, 3), dtype=complex)
    Y[:2, :2] = [[-10j, 10j], [10j, -10j]]
    sistema = SistemaPotencia([Barra(0, 3, 1.0, 0, 0, 0), Barra(1, 1, 1.0, 0, -1, 0),
                               Barra(2, 1, 1.0, 0, -1, 0)], Y)
    antes = _estado(sistema)
    with pytest.raises(np.linalg.LinAlgError):
        sistema.calcular_fluxo()
    assert _estado(sistema) == antes and not sistema.convergiu


def test_estado_nao_finito_para_cedo():
    sistema = _duas_barras(float("nan"))
    chamadas = []
    original = es._RedeDensa.injecoes
    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(es._RedeDensa, "injecoes",
                   lambda *a: chamadas.append(1) or original(*a))
        with pytest.warns(UserWarning, match="nao finito"):
            sistema.calcular_fluxo()
    assert len(chamadas) == 1
    assert sistema.v(2) == 1.0


# --- Vetorizacao: mesmos valores e ordem das formulas escalares ---

def _referencia(s, V, th):
    n, G, B = s.n_barras, s.Y.real, s.Y.imag

    def c(i, j):
        d = th[i] - th[j]
        return G[i, j] * np.cos(d) + B[i, j] * np.sin(d)

    def g(i, j):
        d = th[i] - th[j]
        return G[i, j] * np.sin(d) - B[i, j] * np.cos(d)

    P = np.array([sum(V[i] * V[j] * c(i, j) for j in range(n)) for i in range(n)])
    Q = np.array([sum(V[i] * V[j] * g(i, j) for j in range(n)) for i in range(n)])
    ns = [i for i, b in enumerate(s.barras) if b.tipo != 3]
    pq = [i for i, b in enumerate(s.barras) if b.tipo == 1]

    def bloco(linhas, colunas, fora, diag):
        return np.array([[diag(i) if i == j else fora(i, j) for j in colunas]
                         for i in linhas])

    H = bloco(ns, ns, lambda i, j: V[i] * V[j] * g(i, j),
              lambda i: -Q[i] - V[i] ** 2 * B[i, i])
    N = bloco(ns, pq, lambda i, j: V[i] * c(i, j),
              lambda i: P[i] / V[i] + V[i] * G[i, i])
    M = bloco(pq, ns, lambda i, j: -V[i] * V[j] * c(i, j),
              lambda i: P[i] - V[i] ** 2 * G[i, i])
    L = bloco(pq, pq, lambda i, j: V[i] * g(i, j),
              lambda i: Q[i] / V[i] - V[i] * B[i, i])
    return P, Q, np.block([[H, N], [M, L]])


def test_nucleo_bate_com_formulas_escalares():
    sparse = es._importar_scipy()
    rng = np.random.default_rng(3)
    for sistema in (sistema_5(), build_system(CASE14)):
        n = sistema.n_barras
        V, th = rng.uniform(0.9, 1.1, n), rng.uniform(-0.4, 0.4, n)
        P0, Q0, J0 = _referencia(sistema, V, th)
        P, Q = sistema.fluxo_potencia(V, th)
        J = sistema.calcular_jacobiano(V, th, P, Q)
        assert np.allclose(P, P0, atol=1e-11) and np.allclose(Q, Q0, atol=1e-11)
        assert np.allclose(J, J0, atol=1e-11)

        if sparse is None:
            continue
        rede = es._RedeEsparsa(sistema.Y, sparse)
        ns, pq = sistema._indices_incognitas()
        assert np.allclose(rede.injecoes(V, th), (P0, Q0), atol=1e-11)
        assert np.allclose(rede.jacobiano(V, th, P, Q, ns, pq).toarray(), J0, atol=1e-11)


def test_sistema_so_com_slack():
    sistema = SistemaPotencia([Barra(0, 3, 1.0, 0, 0, 0)], np.array([[0.1 + 0j]]))
    sistema.calcular_fluxo()
    assert sistema.convergiu and np.isclose(sistema.barras[0].P, 0.1)
    assert sistema.ultimajacobiana.shape == (0, 0)


# --- Caminho esparso ---

def _rede_grande(n=520, isolada=False):
    rng = np.random.default_rng(7)
    ultimo = n - 1 if isolada else n
    linhas = [Linha(i, i + 1, z=0.002 + 0.01j, b=0.01) for i in range(1, ultimo)]
    linhas += [Linha(i, i + 12, z=0.004 + 0.02j, tap=0.99)
               for i in range(1, ultimo - 12, 5)]
    barras = [Barra(i, 3 if i == 0 else (2 if i % 10 == 0 else 1), 1.0, 0.0,
                    0.0 if i == 0 else rng.uniform(-0.03, 0.02),
                    rng.uniform(-0.01, 0.005)) for i in range(n)]
    return SistemaPotencia(barras, montar_ybus(n, linhas), linhas=linhas)


def test_esparso_igual_ao_denso(monkeypatch):
    pytest.importorskip("scipy")
    esparso, denso = _rede_grande(), _rede_grande()
    assert isinstance(esparso._criar_rede(), es._RedeEsparsa)
    esparso.calcular_fluxo()
    # Sem SciPy instalado o solver recua para NumPy.
    monkeypatch.setattr(es, "_importar_scipy", lambda: None)
    assert isinstance(denso._criar_rede(), es._RedeDensa)
    denso.calcular_fluxo()
    assert esparso.convergiu and esparso.convergencia == denso.convergencia
    assert np.allclose(_estado(esparso), _estado(denso), atol=1e-9)
    assert isinstance(esparso.ultimajacobiana, np.ndarray)
    assert np.allclose(esparso.ultimajacobiana, denso.ultimajacobiana, atol=1e-7)
    S = esparso.calcular_sensibilidade()
    assert np.allclose(S @ denso.ultimajacobiana, np.eye(len(S)), atol=1e-6)


def test_esparso_singular_levanta_linalgerror():
    pytest.importorskip("scipy")
    sistema = _rede_grande(isolada=True)
    antes = _estado(sistema)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        with pytest.raises(np.linalg.LinAlgError):
            sistema.calcular_fluxo()
    assert _estado(sistema) == antes


def test_rede_pequena_ou_densa_usa_numpy():
    assert isinstance(sistema_5()._criar_rede(), es._RedeDensa)
    grande = _rede_grande()
    grande.Y = np.ones((520, 520), dtype=complex)
    assert isinstance(grande._criar_rede(), es._RedeDensa)


def test_ultimajacobiana_inexistente_antes_do_fluxo():
    sistema = sistema_5()
    assert not hasattr(sistema, "ultimajacobiana")
    with pytest.raises(ValueError):
        sistema.calcular_sensibilidade()


def test_alterar_barra_invalida_nao_altera_nada():
    sistema = sistema_5()
    with pytest.raises(ValueError):
        sistema.alterar_barra(4, tipo=1, P=9, V=-1)
    assert sistema.barras[3].tipo == 2 and sistema.barras[3].P == -0.21
