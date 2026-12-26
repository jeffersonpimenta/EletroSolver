"""Validacao dos dados de entrada do estudo de curto-circuito."""
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from Faltas import Carga, EstudoCurtoCircuito, Gerador, Ramo
from _seq_data import estudo_1barra, sistema_dummy

GER = Gerador(1, X1=.1, X0=.05)


@pytest.mark.parametrize("campos, msg", [
    ({"ligacao": "Zz"}, "ligacao desconhecida"),
    ({"z1": 0}, "z1"),
    ({"z2": 0j}, "z2"),
    ({"z0": 0}, "z0"),
    ({"tap": 0}, "tap"),
    ({"tap": -1.0}, "tap"),
    ({"tap": float("nan")}, "tap"),
    ({"tap": 1 + .1j}, "tap"),
    ({"z1": complex(float("nan"), .1)}, "z1"),
    ({"z0": float("inf")}, "z0"),
    ({"b1": float("inf")}, "b1"),
    ({"b0": float("nan")}, "b0"),
    ({"defasagem": float("nan")}, "defasagem"),
    ({"z1": None}, "z1"),
])
def test_ramo_invalido(campos, msg):
    dados = {"z1": .1j, "z0": .3j, **campos}
    with pytest.raises(ValueError, match=f"ramo 1-2.*{msg}"):
        EstudoCurtoCircuito(sistema_dummy(2), [GER], [Ramo(1, 2, **dados)])


@pytest.mark.parametrize("campos, msg", [
    ({"X1": 0}, "positiva"),
    ({"X2": 0}, "negativa"),
    ({"X0": 0}, "zero"),
    ({"X1": float("nan")}, "X1"),
    ({"X0": float("inf")}, "X0"),
    ({"Zn": float("inf")}, "Zn"),
])
def test_gerador_invalido(campos, msg):
    dados = {"X1": .1, **campos}
    with pytest.raises(ValueError, match=f"gerador na barra 1.*{msg}"):
        EstudoCurtoCircuito(sistema_dummy(1), [Gerador(1, **dados)], [])


def test_x0_nulo_aceito_com_zn_ou_sem_aterramento():
    EstudoCurtoCircuito(sistema_dummy(1), [Gerador(1, X1=.1, X0=0, Zn=.1)],
                        []).falta_monofasica(1)
    EstudoCurtoCircuito(sistema_dummy(1),
                        [Gerador(1, X1=.1, X0=0, aterrado=False)], [])


def test_z0_nula_ignorada_quando_ligacao_bloqueia():
    EstudoCurtoCircuito(sistema_dummy(2), [GER],
                        [Ramo(1, 2, z1=.1j, z0=0, ligacao="Dd")])


def test_carga_nao_finita():
    with pytest.raises(ValueError, match="carga na barra 1.*P"):
        EstudoCurtoCircuito(sistema_dummy(1), [GER], [],
                            cargas=[Carga(1, float("nan"), 0)])


@pytest.mark.parametrize("args", [{"Zf": float("nan")}, {"Zg": float("inf")}])
def test_impedancia_de_falta_nao_finita(args):
    with pytest.raises(ValueError, match="finit"):
        estudo_1barra().falta_monofasica(1, **args)


def test_impedancia_de_falta_ressonante():
    with pytest.raises(np.linalg.LinAlgError, match="nula"):
        estudo_1barra().falta_trifasica(1, Zf=-.2j)
