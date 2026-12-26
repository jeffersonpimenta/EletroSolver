"""Analise de curto-circuito (corrente de faltas) por componentes simetricas.

Monta as redes de sequencia positiva, negativa e zero a partir dos dados de
geradores, ramos (linhas/trafos) e cargas, e calcula:
  - falta trifasica simetrica (3f);
  - falta monofasica (fase-terra, FT);
  - falta bifasica (fase-fase, FF);
  - falta bifasica-terra (FFT).

E independente do caminho de fluxo de potencia: usa o SistemaPotencia apenas
para n_barras, base (Sbase) e, opcionalmente, as tensoes pre-falta convergidas.

Convencao de componentes simetricas: fase = A @ sequencia, com a ordem de
sequencia [zero, positiva, negativa] = [I0, I1, I2].

As "contribuicoes" (por ramo, gerador e carga) sao dadas no sentido de
superposicao (rede de variacao): quanto de corrente cada elemento injeta em
direcao a falta em relacao ao estado pre-falta. Por construcao, a soma das
contribuicoes que chegam a barra em falta e igual a corrente de falta (KCL).

Ramos tem duas extremidades: `I_seq`/`I_fase` e a corrente que sai da barra
'de' para o ramo; `I_seq_para`/`I_fase_para` e a que sai do ramo para a barra
'para'. As duas diferem com tap != 1, defasagem, ou quando so um enrolamento e
aterrado (Dyn/YNd: I0 circula apenas no lado aterrado). O carregamento
capacitivo da linha fica fora dos ramos, em `contrib_shunt_linha`.

Defasagem de transformadores: as redes Z1/Z2/Z0 sao montadas sem ela; os
resultados sao depois girados de +phi (seq. positiva) e -phi (seq. negativa),
com phi = defasagem de cada barra em relacao a barra em falta. As correntes na
barra em falta e os modulos de sequencia nao dependem da defasagem.

Limites do modelo:
  - a sequencia zero nunca e girada (nao representa, p.ex., YNyn6, que inverte
    a polaridade tambem em sequencia zero);
  - em Dyn/YNd, z0 e referida a barra do lado aterrado e nao e corrigida pelo
    tap; impedancia de neutro do transformador deve ser somada a z0 (3*Zn);
  - Yyn/YNy bloqueiam a sequencia zero (sem impedancia de magnetizacao);
  - prefault='fluxo' supoe fluxo resolvido SEM defasagem na Ybus: a rotacao
    dos transformadores e aplicada aqui sobre essas tensoes.
"""
import warnings
from dataclasses import dataclass

import numpy as np

# Operador de rotacao de 120 graus.
ALFA = np.exp(2j * np.pi / 3)

# Matriz de transformacao: fase = A @ sequencia ([I0, I1, I2]).
A = np.array([
    [1, 1, 1],
    [1, ALFA ** 2, ALFA],
    [1, ALFA, ALFA ** 2],
])

# Modulo minimo de tensao para tratar uma barra como energizada (evita divisao
# por zero ao converter carga em admitancia).
TOL_TENSAO = 1e-9

# Ligacoes de transformador que conduzem sequencia zero atraves dos enrolamentos.
_LIGACOES_PASSANTES = ("linha", "YNyn")
# Ligacoes que aterram apenas o lado estrela-aterrado (delta isola o outro lado).
_LIGACOES_ATERRAM_DE = ("YNd",)     # estrela aterrada no 'de', delta no 'para'
_LIGACOES_ATERRAM_PARA = ("Dyn",)   # delta no 'de', estrela aterrada no 'para'
# Ligacoes que bloqueiam totalmente a sequencia zero.
_LIGACOES_BLOQUEIO = ("Dd", "Yy", "Yyn", "YNy")
_LIGACOES = (_LIGACOES_PASSANTES + _LIGACOES_ATERRAM_DE
             + _LIGACOES_ATERRAM_PARA + _LIGACOES_BLOQUEIO)

# Defasagem padrao (graus) de Dyn e YNd: grupo horario 11 ('para' adiantado).
DEFASAGEM_PADRAO = 30.0
# Tolerancia (graus) ao conferir a soma das defasagens em malhas.
TOL_DEFASAGEM = 1e-6
# Menor valor singular aceito para a Y normalizada pelos elementos de cada
# barra; abaixo disto a rede e numericamente singular (ex.: ressonancia).
TOL_SINGULAR = 1e-13


@dataclass
class Gerador:
    """Maquina sincrona vista pela falta (reatancias subtransitorias, pu).

    X1 = X''d (sequencia positiva); X2 default = X1; X0 e Zn so entram na
    sequencia zero e somente se `aterrado`. Zn entra como 3*Zn.
    """
    barra: int                 # 1-based
    X1: float                  # = X''d, pu
    X2: float = None           # None => assume X1
    X0: float = None           # None => nao contribui em sequencia zero
    Zn: complex = 0.0          # impedancia de aterramento do neutro (entra como 3*Zn)
    aterrado: bool = True      # False => sem caminho de terra em sequencia zero
    R1: float = 0.0
    R2: float = 0.0
    R0: float = 0.0


@dataclass
class Ramo:
    """Linha ou transformador, com impedancias de sequencia (pu).

    b1/b0 sao a susceptancia shunt TOTAL da linha (carregamento capacitivo) nas
    sequencias positiva/negativa e zero, modelo pi (metade em cada extremidade).

    `defasagem` e o angulo (graus) de que a tensao de sequencia positiva da
    barra 'para' esta adiantada em relacao a da barra 'de'. None => +30 em
    Dyn/YNd (grupo 11) e 0 nas demais ligacoes; para o grupo 1 use -30.
    """
    de: int                    # 1-based
    para: int                  # 1-based
    z1: complex                # serie sequencia positiva
    z2: complex = None         # None => assume z1
    z0: complex = None         # obrigatoria p/ FT/FFT; roteada por `ligacao`
    b1: float = 0.0            # shunt total sequencia +/- (carregamento de linha)
    b0: float = 0.0            # shunt total sequencia zero (carregamento de linha)
    ligacao: str = "linha"     # "linha"|"YNyn"|"Dyn"|"YNd"|"Dd"|"Yy"|"Yyn"|"YNy"
    tap: float = 1.0           # relacao no lado 'de' (> 0)
    defasagem: float = None    # graus; None => padrao da ligacao


@dataclass
class Carga:
    """Carga modelada como impedancia constante (P, Q consumidos em pu).

    Y_L = conj(P + jQ) / |Vpre|^2, aplicada em sequencia positiva e negativa.
    Sequencia zero e omitida (carga tipicamente em delta ou nao aterrada).
    """
    barra: int                 # 1-based
    P: float                   # potencia ativa consumida, pu
    Q: float                   # potencia reativa consumida, pu (>0 indutiva)


class EstudoCurtoCircuito:
    """Estudo de curto-circuito por componentes simetricas.

    Recebe um SistemaPotencia ja construido (para n_barras, Sbase e tensoes
    pre-falta), a lista de geradores, a lista de ramos e, opcionalmente, a lista
    de cargas. Indexacao da API e 1-based (compativel com o restante do projeto).

    `incluir_defasagem=False` ignora a defasagem dos transformadores. Se as
    defasagens somarem um valor nao nulo (modulo 360) em alguma malha, emite um
    aviso e tambem as ignora em todo o estudo.

    Cada falta devolve um dict com: tipo, barra, Vf, I_seq (I0, I1, I2), I_fase,
    V_seq (V0, V1, V2), V_fase (n x 3), contrib_linha, contrib_gerador,
    contrib_carga, contrib_shunt_linha e defasagem (graus, por barra, relativa
    a barra em falta; ja aplicada a V_seq, V_fase e contribuicoes).

    Erros: ValueError para dados invalidos; numpy.linalg.LinAlgError quando a
    rede de sequencia necessaria nao tem caminho para a terra na barra pedida.
    """

    def __init__(self, sistema, geradores, ramos, cargas=None,
                 incluir_cargas=True, incluir_shunt_linha=True,
                 prefault="flat", incluir_defasagem=True):
        if not geradores:
            raise ValueError(
                "e necessario ao menos um gerador (caminho de terra das "
                "sequencias positiva/negativa)."
            )
        if prefault not in ("flat", "fluxo"):
            raise ValueError(
                f"prefault invalido: {prefault!r} (use 'flat' ou 'fluxo')"
            )

        self.sistema = sistema
        self.n = sistema.n_barras
        self.sbase = sistema.sbase
        self.geradores = list(geradores)
        self.ramos = list(ramos)
        self.cargas = list(cargas) if cargas else []
        self.incluir_cargas = incluir_cargas
        self.incluir_shunt_linha = incluir_shunt_linha
        self.prefault = prefault

        for g in self.geradores:
            self._validar_gerador(g)
        for r in self.ramos:
            self._validar_ramo(r)
        for c in self.cargas:
            self._validar_indice(c.barra)
            for nome in ("P", "Q"):
                self._validar_numero(getattr(c, nome),
                                     f"carga na barra {c.barra}: {nome}",
                                     real=True)

        # Ilhas eletricas (seq. +/-) e angulo de cada barra dentro da sua ilha.
        self._ilhas = self._componentes(self.ramos)
        self._angulos = np.zeros(self.n)
        self.incluir_defasagem = (bool(incluir_defasagem)
                                  and self._calcular_angulos())

        # Tensoes pre-falta (sequencia positiva) e admitancias de carga por barra.
        self.Vpre = self._tensoes_prefalta()
        self.Yc = self._admitancias_carga()

        # Carregamento capacitivo de linha, agregado por barra (shunt a terra).
        self.bsh1 = self._shunt_carregamento("pos")   # seq. positiva/negativa
        self._bsh0_vec = None                          # seq. zero (sob demanda)

        # Redes de sequencia positiva e negativa (Z0 e calculada sob demanda).
        self.Y1, self.Z1 = self._resolver_rede("pos")
        self.Y2, self.Z2 = self._resolver_rede("neg")
        self._Y0 = None
        self._Z0 = None

    # ------------------------------------------------------------------ utils
    def _validar_indice(self, indice: int) -> None:
        if not (1 <= indice <= self.n):
            raise ValueError(f"indice {indice} fora da faixa [1, {self.n}]")

    @staticmethod
    def _validar_numero(valor, nome, real=False):
        """Exige numero finito (real, se pedido); devolve-o como complexo."""
        try:
            z = complex(valor)
        except (TypeError, ValueError):
            raise ValueError(f"{nome} invalido: {valor!r}") from None
        if not np.isfinite(z):
            raise ValueError(f"{nome} deve ser finito (recebido {valor!r})")
        if real and z.imag != 0:
            raise ValueError(f"{nome} deve ser real (recebido {valor!r})")
        return z

    def _validar_gerador(self, g):
        self._validar_indice(g.barra)
        rotulo = f"gerador na barra {g.barra}"
        for nome in ("X1", "X2", "X0", "R1", "R2", "R0"):
            valor = getattr(g, nome)
            if valor is None and nome in ("X2", "X0"):
                continue
            self._validar_numero(valor, f"{rotulo}: {nome}", real=True)
        self._validar_numero(g.Zn, f"{rotulo}: Zn")
        for seq, nome in (("pos", "positiva"), ("neg", "negativa"),
                          ("zero", "zero")):
            if self._z_gerador(g, seq) == 0:
                raise ValueError(
                    f"{rotulo}: impedancia de sequencia {nome} nula"
                )

    def _validar_ramo(self, r):
        self._validar_indice(r.de)
        self._validar_indice(r.para)
        if r.de == r.para:
            raise ValueError(f"ramo invalido: 'de' == 'para' == {r.de}")
        rotulo = f"ramo {r.de}-{r.para}"
        if r.ligacao not in _LIGACOES:
            raise ValueError(
                f"{rotulo}: ligacao desconhecida: {r.ligacao!r} "
                f"(use {', '.join(_LIGACOES)})"
            )
        for nome in ("z1", "z2", "z0"):
            valor = getattr(r, nome)
            if valor is None and nome != "z1":
                continue
            z = self._validar_numero(valor, f"{rotulo}: {nome}")
            # z0 nao e usada quando a ligacao bloqueia a sequencia zero.
            if z == 0 and not (nome == "z0"
                               and r.ligacao in _LIGACOES_BLOQUEIO):
                raise ValueError(f"{rotulo}: {nome} nao pode ser zero")
        for nome in ("b1", "b0"):
            self._validar_numero(getattr(r, nome), f"{rotulo}: {nome}",
                                 real=True)
        if r.tap is not None:
            tap = self._validar_numero(r.tap, f"{rotulo}: tap", real=True)
            if tap.real <= 0:
                raise ValueError(
                    f"{rotulo}: tap deve ser positivo (recebido {r.tap!r}; "
                    f"use 1.0 para relacao nominal)"
                )
        if r.defasagem is not None:
            self._validar_numero(r.defasagem, f"{rotulo}: defasagem",
                                 real=True)

    @staticmethod
    def _para_fase(I0, I1, I2):
        """Converte componentes de sequencia em fasores de fase a, b, c."""
        Iabc = A @ np.array([I0, I1, I2])
        return {"a": Iabc[0], "b": Iabc[1], "c": Iabc[2]}

    def _tensoes_prefalta(self):
        if self.prefault == "flat":
            return np.ones(self.n, dtype=complex)
        if not getattr(self.sistema, "convergiu", False):
            raise ValueError(
                "prefault='fluxo' exige fluxo de potencia convergido "
                "(rode sistema.calcular_fluxo() antes)."
            )
        return np.array(
            [b.V * np.exp(1j * b.theta) for b in self.sistema.barras],
            dtype=complex,
        )

    # ------------------------------------------------- admitancias elementares
    @staticmethod
    def _z_gerador(g, seq):
        """Impedancia do gerador na sequencia; None se nao ha caminho."""
        if seq == "pos":
            return complex(g.R1, g.X1)
        if seq == "neg":
            return complex(g.R2, g.X2 if g.X2 is not None else g.X1)
        if g.aterrado and g.X0 is not None:
            return complex(g.R0, g.X0) + 3 * g.Zn
        return None

    def _y_gerador(self, g, seq):
        z = self._z_gerador(g, seq)
        return 0.0 if z is None else 1.0 / z

    def _y_carga(self, c):
        """Admitancia da carga (seq. +/-); None se a barra esta sem tensao."""
        vmag2 = abs(self.Vpre[c.barra - 1]) ** 2
        if vmag2 < TOL_TENSAO:
            return None
        return np.conj(complex(c.P, c.Q)) / vmag2

    @staticmethod
    def _tap(r):
        return 1.0 if r.tap is None else r.tap

    @staticmethod
    def _y_ramo(r, seq):
        """Admitancia serie do ramo na sequencia ('pos', 'neg' ou 'zero')."""
        if seq == "pos":
            return 1.0 / r.z1
        if seq == "neg":
            return 1.0 / (r.z2 if r.z2 is not None else r.z1)
        if r.z0 is None:
            raise ValueError(
                f"ramo {r.de}-{r.para}: z0 ausente "
                f"(necessaria para sequencia zero)"
            )
        return 1.0 / r.z0

    def _admitancias_carga(self):
        """Admitancia shunt equivalente das cargas por barra (sequencia +/-)."""
        Yc = np.zeros(self.n, dtype=complex)
        if self.incluir_cargas:
            for c in self.cargas:
                Yc[c.barra - 1] += self._y_carga(c) or 0.0
        return Yc

    # ------------------------------------------------------ topologia da rede
    def _componentes(self, ramos):
        """Componentes conexos (listas de indices 0-based) formados por `ramos`."""
        vizinhos = [[] for _ in range(self.n)]
        for r in ramos:
            vizinhos[r.de - 1].append(r.para - 1)
            vizinhos[r.para - 1].append(r.de - 1)
        visto = [False] * self.n
        componentes = []
        for raiz in range(self.n):
            if visto[raiz]:
                continue
            visto[raiz] = True
            comp = [raiz]
            for i in comp:           # a lista cresce durante a varredura
                for j in vizinhos[i]:
                    if not visto[j]:
                        visto[j] = True
                        comp.append(j)
            componentes.append(sorted(comp))
        return componentes

    @staticmethod
    def _defasagem_ramo(r):
        if r.defasagem is not None:
            return float(r.defasagem)
        if r.ligacao in _LIGACOES_ATERRAM_DE + _LIGACOES_ATERRAM_PARA:
            return DEFASAGEM_PADRAO
        return 0.0

    def _calcular_angulos(self):
        """Percorre os ramos e acumula a defasagem de cada barra (graus).

        Devolve False (com aviso e angulos nulos) se alguma malha for
        inconsistente.
        """
        vizinhos = [[] for _ in range(self.n)]
        for r in self.ramos:
            d = self._defasagem_ramo(r)
            vizinhos[r.de - 1].append((r.para - 1, d))
            vizinhos[r.para - 1].append((r.de - 1, -d))
        angulos = [None] * self.n
        for ilha in self._ilhas:
            angulos[ilha[0]] = 0.0
            fila = [ilha[0]]
            for i in fila:
                for j, d in vizinhos[i]:
                    if angulos[j] is None:
                        angulos[j] = angulos[i] + d
                        fila.append(j)
        for r in self.ramos:
            erro = (angulos[r.de - 1] + self._defasagem_ramo(r)
                    - angulos[r.para - 1])
            if abs(self._normalizar_graus(erro)) > TOL_DEFASAGEM:
                warnings.warn(
                    f"defasagem inconsistente na malha que contem o ramo "
                    f"{r.de}-{r.para}: a soma das defasagens nao e multipla "
                    f"de 360 graus. A defasagem dos transformadores sera "
                    f"ignorada neste estudo (ajuste Ramo.defasagem).",
                    UserWarning, stacklevel=3)
                return False
        self._angulos = np.array(angulos)
        return True

    @staticmethod
    def _normalizar_graus(x):
        """Reduz angulos em graus a faixa (-180, 180]."""
        return 180.0 - (180.0 - x) % 360.0

    def _defasagem_relativa(self, k):
        """Defasagem (graus) das barras em relacao a barra em falta k.

        Barras de outras ilhas ficam referidas a primeira barra da sua ilha.
        """
        phi = self._angulos.copy()
        for ilha in self._ilhas:
            if k in ilha:
                phi[ilha] -= phi[k]
        return self._normalizar_graus(phi)

    @staticmethod
    def _estampar_serie(Y, i, j, ys, tap, bc=0.0):
        """Estampa um ramo serie com tap (modelo MATPOWER, defasagem nula)."""
        Y[i, i] += (ys + bc) / (tap * tap)
        Y[j, j] += ys + bc
        Y[i, j] += -ys / tap
        Y[j, i] += -ys / tap

    def _shunt_carregamento(self, seq):
        """Susceptancia shunt de linha agregada por barra (modelo pi).

        seq 'pos'/'neg' usa b1; 'zero' usa b0 e so para ramos que conduzem
        sequencia zero (linha/YNyn). Metade do carregamento em cada extremidade,
        com a extremidade 'de' referida pelo tap (consistente com a serie).
        """
        bsh = np.zeros(self.n, dtype=complex)
        if not self.incluir_shunt_linha:
            return bsh
        for r in self.ramos:
            i, j = r.de - 1, r.para - 1
            tap = self._tap(r)
            if seq == "zero":
                if r.ligacao not in _LIGACOES_PASSANTES:
                    continue
                bc = 1j * r.b0 / 2.0
            else:
                bc = 1j * r.b1 / 2.0
            if bc == 0:
                continue
            bsh[i] += bc / (tap * tap)
            bsh[j] += bc
        return bsh

    def _bsh0(self):
        if self._bsh0_vec is None:
            self._bsh0_vec = self._shunt_carregamento("zero")
        return self._bsh0_vec

    # ------------------------------------------------------- montagem das Ybus
    def _montar_rede(self, seq):
        """Monta a rede de uma sequencia ('pos', 'neg' ou 'zero').

        Devolve (Y, escala, terra): a Ybus, a soma dos modulos dos elementos
        ligados a cada barra e se a barra tem algum caminho shunt para a terra.
        """
        Y = np.zeros((self.n, self.n), dtype=complex)
        escala = np.zeros(self.n)
        terra = np.zeros(self.n, dtype=bool)

        def shunt(k, y, estampar=True):
            if y != 0:
                if estampar:
                    Y[k, k] += y
                escala[k] += abs(y)
                terra[k] = True

        for r in self.ramos:
            i, j = r.de - 1, r.para - 1
            if seq == "zero" and r.ligacao in _LIGACOES_BLOQUEIO:
                continue
            ys = self._y_ramo(r, seq)
            if seq == "zero" and r.ligacao in _LIGACOES_ATERRAM_DE:
                shunt(i, ys)
            elif seq == "zero" and r.ligacao in _LIGACOES_ATERRAM_PARA:
                shunt(j, ys)
            else:
                tap = self._tap(r)
                b = r.b0 if seq == "zero" else r.b1
                bc = 1j * b / 2.0 if self.incluir_shunt_linha else 0.0
                self._estampar_serie(Y, i, j, ys, tap, bc)
                escala[i] += abs(ys) / (tap * tap)
                escala[j] += abs(ys)
                shunt(i, bc / (tap * tap), estampar=False)
                shunt(j, bc, estampar=False)

        for g in self.geradores:
            shunt(g.barra - 1, self._y_gerador(g, seq))
        if seq != "zero":
            for k in range(self.n):
                shunt(k, self.Yc[k])
        return Y, escala, terra

    def _resolver_rede(self, seq):
        """Monta e inverte a rede de uma sequencia, componente a componente.

        Um componente e singular se nao tem caminho para a terra (criterio
        estrutural) ou se e numericamente singular. Em sequencia +/- isso e
        erro; em sequencia zero o bloco fica nan, e so e erro se nenhum
        componente for valido.
        """
        Y, escala, terra = self._montar_rede(seq)
        comps = self._ilhas if seq != "zero" else self._componentes(
            [r for r in self.ramos if r.ligacao in _LIGACOES_PASSANTES])
        Z = np.zeros((self.n, self.n), dtype=complex)
        validos = 0
        for comp in comps:
            bloco = np.ix_(comp, comp)
            Zc = (self._inverter(Y[bloco], escala[comp])
                  if terra[comp].any() else None)
            if Zc is not None:
                Z[bloco] = Zc
                validos += 1
            elif seq == "zero":
                Z[bloco] = complex(np.nan, np.nan)
            else:
                nome = "positiva" if seq == "pos" else "negativa"
                barras = ", ".join(str(i + 1) for i in comp)
                raise np.linalg.LinAlgError(
                    f"rede de sequencia {nome} singular na(s) barra(s) "
                    f"{barras}: sem fonte ou caminho para a terra (ou em "
                    f"ressonancia) - verifique geradores e conexoes."
                )
        if not validos:
            raise np.linalg.LinAlgError(
                "rede de sequencia zero singular em todas as barras: sem "
                "caminho para a terra (ou em ressonancia) - verifique "
                "aterramento e ligacoes."
            )
        return Y, Z

    @staticmethod
    def _inverter(Y, escala):
        """Inversa de Y, ou None se for (quase) singular.

        O teste usa Y normalizada pelos elementos de cada barra, de modo que
        nao depende da ordem de grandeza das impedancias.
        """
        try:
            Z = np.linalg.inv(Y)
        except np.linalg.LinAlgError:
            return None
        s = np.sqrt(escala)
        # norma da inversa da Y normalizada >= 1 / (menor valor singular)
        if not np.linalg.norm(Z * np.outer(s, s)) < 1.0 / TOL_SINGULAR:
            return None
        return Z

    @property
    def Z0(self):
        """Matriz de impedancia de sequencia zero (calculada sob demanda).

        Entre componentes desconexos da rede de sequencia zero o acoplamento e
        0; dentro de componentes sem caminho para a terra os valores sao nan.
        Levanta LinAlgError se nenhum componente for aterrado.
        """
        if self._Z0 is None:
            self._Y0, self._Z0 = self._resolver_rede("zero")
        return self._Z0

    def _z0_falta(self, k):
        """Z0 vista da barra k; LinAlgError se nao ha retorno pela terra."""
        z0 = self.Z0[k, k]
        if np.isnan(z0):
            raise np.linalg.LinAlgError(
                f"falta a terra na barra {k + 1} impossivel de calcular: rede "
                f"de sequencia zero singular nessa barra, sem caminho para a "
                f"terra (ou em ressonancia) - verifique aterramento e "
                f"ligacoes."
            )
        return z0

    # ------------------------------------------------------------- resultados
    def _montar_resultado(self, tipo, k, I0, I1, I2, usar_z0):
        dV1 = -self.Z1[:, k] * I1
        dV2 = -self.Z2[:, k] * I2
        if usar_z0:
            dV0 = -self.Z0[:, k] * I0
        else:
            dV0 = np.zeros(self.n, dtype=complex)

        # Defasagem dos transformadores: gira cada barra em relacao a k. Vale
        # tambem para as correntes, pois cada uma e linear nas tensoes (dV) e
        # pertence a uma unica barra (ver _correntes).
        phi = self._defasagem_relativa(k)
        giro = np.exp(1j * np.radians(phi))
        V0 = dV0
        V1 = (self.Vpre + dV1) * giro
        V2 = dV2 * giro.conj()

        dV = (dV0, dV1, dV2)
        return {
            "tipo": tipo,
            "barra": k + 1,
            "Vf": self.Vpre[k],
            "I_seq": (I0, I1, I2),
            "I_fase": self._para_fase(I0, I1, I2),
            "V_seq": (V0, V1, V2),
            # Tensoes de fase por barra (n x 3, colunas a/b/c).
            "V_fase": (A @ np.vstack([V0, V1, V2])).T,
            "defasagem": phi,
            "contrib_linha": self._contrib_ramos(dV, giro, usar_z0),
            "contrib_gerador": self._contrib_geradores(dV, giro),
            "contrib_carga": self._contrib_cargas(dV, giro),
            "contrib_shunt_linha": self._contrib_shunt_linha(
                dV, giro, usar_z0),
        }

    def _correntes(self, I_seq, giro_k, sufixo=""):
        """Campos I_seq/I_fase de um elemento, ja girados para a sua barra."""
        I0, I1, I2 = I_seq
        I1, I2 = I1 * giro_k, I2 * np.conj(giro_k)
        return {
            f"I_seq{sufixo}": (I0, I1, I2),
            f"I_fase{sufixo}": self._para_fase(I0, I1, I2),
        }

    def _corrente_ramo(self, r, seq, dV):
        """Correntes (sai de 'de', chega em 'para') do ramo numa sequencia."""
        dVi, dVj = dV[r.de - 1], dV[r.para - 1]
        if seq == "zero":
            if r.ligacao in _LIGACOES_BLOQUEIO:
                return 0.0, 0.0
            # So um enrolamento aterrado: I0 circula entre ele e a terra.
            if r.ligacao in _LIGACOES_ATERRAM_DE:
                return self._y_ramo(r, seq) * dVi, 0.0
            if r.ligacao in _LIGACOES_ATERRAM_PARA:
                return 0.0, -self._y_ramo(r, seq) * dVj
        tap = self._tap(r)
        i_para = self._y_ramo(r, seq) * (dVi / tap - dVj)
        return i_para / tap, i_para

    def _contrib_ramos(self, dV, giro, usar_z0):
        linhas = []
        for r in self.ramos:
            # Sem sequencia zero, z0 pode nem existir: nao consultar.
            i0 = (self._corrente_ramo(r, "zero", dV[0]) if usar_z0
                  else (0.0, 0.0))
            i1 = self._corrente_ramo(r, "pos", dV[1])
            i2 = self._corrente_ramo(r, "neg", dV[2])
            de, para = zip(i0, i1, i2)
            linhas.append({
                "linha": f"{r.de} -> {r.para}",
                **self._correntes(de, giro[r.de - 1]),
                **self._correntes(para, giro[r.para - 1], "_para"),
            })
        return linhas

    def _contrib_shunt(self, barra, y0, y1, y2, dV, giro):
        """Contribuicao de um shunt: -y * dV (superposicao) em cada sequencia."""
        k = barra - 1
        I_seq = tuple(-y * v[k] if y != 0 else 0.0
                      for y, v in zip((y0, y1, y2), dV))
        return {"barra": barra, **self._correntes(I_seq, giro[k])}

    def _contrib_geradores(self, dV, giro):
        return [
            self._contrib_shunt(g.barra, *(self._y_gerador(g, seq) for seq in
                                           ("zero", "pos", "neg")), dV, giro)
            for g in self.geradores
        ]

    def _contrib_shunt_linha(self, dV, giro, usar_z0):
        """Contribuicao capacitiva do carregamento de linha (shunt a terra)."""
        if not self.incluir_shunt_linha:
            return []
        bsh0 = self._bsh0() if usar_z0 else np.zeros(self.n, dtype=complex)
        return [
            self._contrib_shunt(k + 1, bsh0[k], self.bsh1[k], self.bsh1[k],
                                dV, giro)
            for k in range(self.n) if self.bsh1[k] != 0 or bsh0[k] != 0
        ]

    def _contrib_cargas(self, dV, giro):
        if not self.incluir_cargas:
            return []
        out = []
        for c in self.cargas:
            y = self._y_carga(c)
            if y is not None:
                out.append(self._contrib_shunt(c.barra, 0.0, y, y, dV, giro))
        return out

    # ----------------------------------------------------------------- faltas
    def _preparar_falta(self, barra, Zf, Zg=0):
        """Valida os argumentos de uma falta e devolve o indice 0-based."""
        self._validar_indice(barra)
        self._validar_numero(Zf, "Zf")
        self._validar_numero(Zg, "Zg")
        return barra - 1

    @staticmethod
    def _somar_z(*zs):
        """Soma impedancias usadas como divisor; erro se a soma se anula."""
        total = sum(zs)
        if abs(total) <= 1e-12 * sum(abs(z) for z in zs):
            raise np.linalg.LinAlgError(
                "impedancia total de falta nula (ressonancia): corrente de "
                "falta indeterminada."
            )
        return total

    def falta_trifasica(self, barra: int, Zf: complex = 0):
        """Falta trifasica simetrica na `barra` (1-based)."""
        k = self._preparar_falta(barra, Zf)
        I1 = self.Vpre[k] / self._somar_z(self.Z1[k, k], Zf)
        return self._montar_resultado("trifasica", k, 0.0, I1, 0.0,
                                      usar_z0=False)

    def falta_monofasica(self, barra: int, Zf: complex = 0, Zg: complex = 0):
        """Falta monofasica (fase a - terra) na `barra` (1-based)."""
        k = self._preparar_falta(barra, Zf, Zg)
        Iseq = self.Vpre[k] / self._somar_z(
            self.Z1[k, k], self.Z2[k, k], self._z0_falta(k), 3 * Zf, 3 * Zg)
        return self._montar_resultado("monofasica", k, Iseq, Iseq, Iseq,
                                      usar_z0=True)

    def falta_bifasica(self, barra: int, Zf: complex = 0):
        """Falta bifasica (fases b-c, sem terra) na `barra` (1-based)."""
        k = self._preparar_falta(barra, Zf)
        I1 = self.Vpre[k] / self._somar_z(self.Z1[k, k], self.Z2[k, k], Zf)
        return self._montar_resultado("bifasica", k, 0.0, I1, -I1,
                                      usar_z0=False)

    def falta_bifasica_terra(self, barra: int, Zf: complex = 0,
                             Zg: complex = 0):
        """Falta bifasica-terra (fases b-c + terra) na `barra` (1-based)."""
        k = self._preparar_falta(barra, Zf, Zg)
        Za = self.Z2[k, k] + Zf
        Zb = self._z0_falta(k) + Zf + 3 * Zg
        Zab = self._somar_z(Za, Zb)
        I1 = self.Vpre[k] / self._somar_z(self.Z1[k, k], Zf, Za * Zb / Zab)
        I2 = -I1 * Zb / Zab
        I0 = -I1 * Za / Zab
        return self._montar_resultado("bifasica_terra", k, I0, I1, I2,
                                      usar_z0=True)

    # ----------------------------------------------------------- relatorios
    def corrente_kA(self, I_pu: complex, kV_base: float) -> float:
        """Converte corrente em pu para kA, dada a tensao base de linha (kV)."""
        return abs(I_pu) * self.sbase / (np.sqrt(3) * kV_base)

    def potencia_curto_MVA(self, barra: int, tipo: str = "trifasica") -> float:
        """Potencia de curto-circuito (MVA) para o tipo de falta indicado."""
        metodo = {
            "trifasica": self.falta_trifasica,
            "monofasica": self.falta_monofasica,
            "bifasica": self.falta_bifasica,
            "bifasica_terra": self.falta_bifasica_terra,
        }.get(tipo)
        if metodo is None:
            raise ValueError(f"tipo de falta desconhecido: {tipo!r}")
        res = metodo(barra)
        return self.sbase * max(abs(res["I_fase"][f]) for f in "abc")

    def imprimir_falta(self, resultado, cd: int = 4) -> None:
        """Imprime o resumo de uma falta no estilo dos imprimir_* do projeto."""
        I_fase = resultado["I_fase"]
        print(f"Falta {resultado['tipo']} na barra {resultado['barra']}:")
        print("-" * 40)
        for fase in ("a", "b", "c"):
            print(f"  I_{fase} = {abs(I_fase[fase]):.{cd}f} pu "
                  f"/_ {np.degrees(np.angle(I_fase[fase])):.{cd}f} graus")
        print("-" * 40)
