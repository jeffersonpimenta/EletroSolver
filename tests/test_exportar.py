"""exportar(): JSON sempre valido e nunca truncado."""
import json
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from _helpers import sistema_5


def _ler(caminho):
    def recusar(token):
        raise AssertionError(f"JSON invalido: {token}")
    return json.loads(caminho.read_text(encoding="utf-8"), parse_constant=recusar)


def test_tipos_numpy_sao_serializados(tmp_path):
    sistema = sistema_5()
    sistema.calcular_fluxo()
    for b in sistema.barras:
        b.tipo, b.indice = np.int64(b.tipo), np.int64(b.indice)
    sistema.tolerancia, sistema.max_iter = np.float32(1e-6), np.int32(100)
    sistema.convergiu = np.bool_(True)
    sistema.exportar(str(tmp_path / "s.json"))
    dados = _ler(tmp_path / "s.json")
    assert [b["tipo"] for b in dados["barras"]] == [3, 1, 1, 2, 1]
    assert dados["parametros"]["convergiu"] is True
    assert set(dados) >= {"barras", "fluxos", "perdas", "parametros", "matriz_admitancia"}
    y = dados["matriz_admitancia"][0][1]
    assert complex(y["real"], y["imag"]) == sistema.Y[0, 1]


def test_nao_finitos_viram_null(tmp_path):
    sistema = sistema_5()
    sistema.barras[1].P = float("nan")
    sistema.barras[3].Qmax = float("inf")
    sistema.exportar(str(tmp_path / "s.json"))
    dados = _ler(tmp_path / "s.json")
    assert dados["barras"][1]["potencia_ativa"] is None
    assert dados["barras"][3]["q_max"] is None


def test_falha_nao_trunca_arquivo_existente(tmp_path):
    arq = tmp_path / "s.json"
    arq.write_text("intacto", encoding="utf-8")
    sistema = sistema_5()
    sistema.sbase = object()
    with pytest.raises(TypeError):
        sistema.exportar(str(arq))
    assert arq.read_text(encoding="utf-8") == "intacto"


def test_caminho_invalido_levanta_oserror(tmp_path):
    with pytest.raises(OSError):
        sistema_5().exportar(str(tmp_path / "nao" / "existe.json"))
