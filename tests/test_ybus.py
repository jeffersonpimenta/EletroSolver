"""montar_ybus (modelo pi com tap) e coerencia entre Y e linhas."""
import os
import sys
import warnings

import numpy as np
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from EletroSolver import Barra, Linha, SistemaPotencia, montar_ybus
from _helpers import barras_5, Y_5
from _ieee_data import BASE_MVA, CASE9, CASE14, build_ybus

LINHAS_5 = [
    Linha(1, 2, z=0.05 + 0.2j), Linha(1, 4, z=0.05 + 0.25j),
    Linha(2, 3, z=0.05 + 0.15j), Linha(2, 5, z=0.1 + 0.3j),
    Linha(3, 4, z=0.05 + 0.2j), Linha(4, 5, z=0.05 + 0.1j),
]


def test_bate_com_ybus_dos_casos_ieee():
    for caso in (CASE9, CASE14):
        n = len(caso["buses"])
        linhas = [Linha(f, t, z=complex(r, x), b=b, tap=(tap or 1.0))
                  for f, t, r, x, b, tap in caso["branches"]]
        gb = [(bus, gs, bs) for bus, _, _, _, gs, bs in caso["buses"] if gs or bs]
        shunts = {bus: complex(gs, bs) / BASE_MVA for bus, gs, bs in gb}
        Y = montar_ybus(n, linhas, shunts)
        assert np.iscomplexobj(Y)
        assert np.allclose(Y, build_ybus(n, caso["branches"], gb), atol=1e-12)


def test_tap_do_lado_de_e_b_dividido():
    Y = montar_ybus(2, [Linha(2, 1, z=0.1j, b=0.4, tap=0.5)])
    ys = 1 / 0.1j
    assert np.allclose(Y, [[ys + 0.2j, -ys / 0.5], [-ys / 0.5, (ys + 0.2j) / 0.25]])


def test_paralelas_somam_e_sem_linhas_da_zeros():
    lin = Linha(1, 2, z=0.02 + 0.1j, b=0.1)
    assert np.allclose(montar_ybus(2, [lin, Linha(2, 1, z=0.02 + 0.1j, b=0.1)]),
                       2 * montar_ybus(2, [lin]))
    assert np.array_equal(montar_ybus(3, []), np.zeros((3, 3)))


@pytest.mark.parametrize("linha", [
    Linha(1, 3, z=0.1j), Linha(0, 1, z=0.1j), Linha(1, 1, z=0.1j),
    Linha(1, 2, z=0), Linha(1, 2, z=0.1j, tap=0), Linha(1, 1.5, z=0.1j),
])
def test_linha_invalida(linha):
    with pytest.raises(ValueError):
        montar_ybus(2, [linha])


@pytest.mark.parametrize("n, shunts", [(0, None), (2, {0: 1j}), (2, {3: 1j})])
def test_n_ou_shunt_invalido(n, shunts):
    with pytest.raises(ValueError):
        montar_ybus(n, [], shunts)


def test_Y_coerente_nao_avisa_mesmo_com_shunt_na_diagonal():
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        SistemaPotencia(barras_5(), Y_5(), linhas=LINHAS_5)
        SistemaPotencia(barras_5(), Y_5() + np.diag([0.3j] * 5), linhas=LINHAS_5)
        # Y toda nula e um "dummy" (estudos so de curto): sem aviso.
        SistemaPotencia(barras_5(), np.zeros((5, 5)), linhas=LINHAS_5)


def test_Y_incoerente_com_linhas_avisa_sem_lancar():
    Y = Y_5()
    Y[0, 1] *= 1.05
    with pytest.warns(UserWarning, match="1-2"):
        SistemaPotencia(barras_5(), Y, linhas=LINHAS_5)
    # Ramo que existe na Y mas falta em linhas.
    with pytest.warns(UserWarning, match="4-5"):
        SistemaPotencia(barras_5(), Y_5(), linhas=LINHAS_5[:-1])


def test_indice_de_barra_fora_da_posicao():
    barras = [Barra(0, 3, 1.0, 0, 0, 0), Barra(2, 1, 1.0, 0, 0, 0)]
    with pytest.raises(ValueError, match="indice"):
        SistemaPotencia(barras, np.zeros((2, 2), dtype=complex))
