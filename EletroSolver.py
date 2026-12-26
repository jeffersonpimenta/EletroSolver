import json
import math
import time
import warnings
from dataclasses import dataclass

import numpy as np

# Modulo minimo de Y[i, j] para considerar duas barras conectadas.
# Evita comparacoes de igualdade exata com complexos (sujeitas a erro de ponto flutuante).
TOL_CONEXAO = 1e-12

# Tolerancia relativa, por elemento, ao comparar Y com a Ybus montada das linhas.
TOL_YBUS = 1e-3

# Redes com pelo menos ESPARSO_N_MIN barras e, em media, ate ESPARSO_NNZ_POR_BARRA
# elementos nao nulos por linha de Y usam scipy.sparse, se o SciPy existir. Abaixo
# disso o NumPy ganha: so importar o SciPy custa cerca de 1 s.
ESPARSO_N_MIN = 500
ESPARSO_NNZ_POR_BARRA = 6

# Quantas vezes uma barra PV limitada em Q pode voltar a PV numa mesma solucao.
# Ao esgotar, ela fica no limite: garante que o ajuste termina, sem ciclos.
MAX_RETORNOS_PV = 3


@dataclass
class Linha:
    """Ramo (linha ou transformador) para o calculo exato de transito/perdas.

    Modelo pi com tap (convencao MATPOWER, defasagem nula): a susceptancia b e
    o carregamento shunt TOTAL da linha (metade em cada extremidade); o tap
    refere a extremidade 'de'.
    """
    de: int          # 1-based
    para: int        # 1-based
    z: complex       # impedancia serie (pu)
    b: float = 0.0   # susceptancia shunt total da linha (modelo pi)
    tap: float = 1.0


def _validar_linhas(n, linhas) -> None:
    """Valida os ramos de uma rede de n barras (ValueError se houver erro)."""
    for lin in linhas:
        if not (1 <= lin.de <= n) or not (1 <= lin.para <= n):
            raise ValueError(
                f"linha {lin.de}-{lin.para}: indice fora da faixa [1, {n}]"
            )
        if lin.de != int(lin.de) or lin.para != int(lin.para):
            raise ValueError(
                f"linha {lin.de}-{lin.para}: os indices devem ser inteiros"
            )
        if lin.de == lin.para:
            raise ValueError(
                f"linha invalida: 'de' == 'para' == {lin.de}"
            )
        if lin.z == 0:
            raise ValueError(
                f"linha {lin.de}-{lin.para}: impedancia serie z nao pode ser 0"
            )
        if lin.tap == 0:
            raise ValueError(
                f"linha {lin.de}-{lin.para}: tap nao pode ser 0"
            )


def montar_ybus(n: int, linhas, shunts=None) -> np.ndarray:
    """Monta a matriz de admitancias n x n a partir dos ramos (`Linha`).

    Modelo pi com tap no lado 'de' (convencao MATPOWER, defasagem nula); ramos
    paralelos sao somados. `shunts` e um dict {barra 1-based: admitancia
    complexa G + jB em pu}, somado a diagonal.
    """
    if n < 1:
        raise ValueError("n deve ser >= 1")
    linhas = list(linhas)
    _validar_linhas(n, linhas)
    Y = np.zeros((n, n), dtype=complex)
    for lin in linhas:
        i, j = int(lin.de) - 1, int(lin.para) - 1
        ys = 1.0 / lin.z
        lateral = ys + 1j * lin.b / 2.0
        Y[i, i] += lateral / (lin.tap * lin.tap)
        Y[j, j] += lateral
        Y[i, j] -= ys / lin.tap
        Y[j, i] -= ys / lin.tap
    for barra, y in (shunts or {}).items():
        if not (1 <= barra <= n) or barra != int(barra):
            raise ValueError(f"shunt na barra {barra}: indice invalido (1 a {n})")
        Y[int(barra) - 1, int(barra) - 1] += complex(y)
    return Y


def _validar_limites_q(Qmin, Qmax) -> None:
    """Exige Qmin <= Qmax (None = sem limite)."""
    qmin = -math.inf if Qmin is None else float(Qmin)
    qmax = math.inf if Qmax is None else float(Qmax)
    if not qmin <= qmax or qmin == math.inf or qmax == -math.inf:
        raise ValueError(
            f"limites de reativo invalidos: Qmin={Qmin!r}, Qmax={Qmax!r} "
            f"(esperado Qmin <= Qmax)"
        )


class Barra:
    """Barra (no) do sistema eletrico.

    tipo: 1 = PQ, 2 = PV, 3 = Slack (referencia).
    V em pu, theta em radianos, P/Q injetados em pu (ou na base usada).

    Qmin/Qmax (opcionais, None = sem limite) limitam o Q liquido injetado e so
    atuam em barras PV. Atribuir V define tambem o set-point `Vset`; quando a
    barra PV bate num limite, o solver altera so V e preserva o set-point.
    """

    def __init__(self, indice: int, tipo: int, V: float, theta: float,
                 P: float, Q: float, Qmin=None, Qmax=None) -> None:
        if tipo not in (1, 2, 3):
            raise ValueError(
                f"tipo de barra invalido: {tipo!r} (esperado 1=PQ, 2=PV, 3=Slack)"
            )
        if V <= 0:
            raise ValueError(f"tensao V deve ser > 0 (recebido {V!r})")
        _validar_limites_q(Qmin, Qmax)
        self.indice = indice  # Indice da barra (0-based)
        self.tipo = int(tipo)  # 1 = PQ, 2 = PV, 3 = Slack
        self.V = float(V)     # Tensao na barra (pu)
        self.theta = float(theta)  # Angulo de fase (rad)
        self.P = float(P)     # Potencia ativa injetada
        self.Q = float(Q)     # Potencia reativa injetada
        self.Qmin = None if Qmin is None else float(Qmin)
        self.Qmax = None if Qmax is None else float(Qmax)

    @property
    def V(self) -> float:
        """Tensao atual (pu). Atribuir redefine tambem o set-point."""
        return self._V

    @V.setter
    def V(self, valor) -> None:
        self._V = valor
        self._Vset = valor

    @property
    def Vset(self) -> float:
        """Set-point de tensao: ultimo V atribuido (difere de V so se limitada)."""
        return self._Vset

    def _gravar_V_limitada(self, valor: float) -> None:
        """Grava a tensao resolvida de uma PV limitada, sem perder o set-point."""
        self._V = valor


def _importar_scipy():
    """Retorna scipy.sparse (com linalg carregado) ou None se nao instalado."""
    try:
        import scipy.sparse
        import scipy.sparse.linalg
    except ImportError:
        return None
    return scipy.sparse


class _RedeDensa:
    """Injecoes, Jacobiano e solucao linear com matrizes densas (NumPy)."""

    def __init__(self, Y) -> None:
        self.Y = Y

    def injecoes(self, V, theta):
        Vc = V * np.exp(1j * theta)
        S = Vc * np.conj(self.Y @ Vc)
        return S.real, S.imag

    def jacobiano(self, V, theta, P, Q, nao_slack, pq):
        fase = np.exp(1j * theta)
        Vc = V * fase
        # A[i, j] = Vi conj(Yij) e^(j(theta_i - theta_j)): as quatro submatrizes
        # sao partes reais/imaginarias de A, com correcao apenas na diagonal.
        A = np.conj(self.Y * fase) * Vc[:, None]
        w = fase * np.conj(self.Y @ Vc)
        n_ns = len(nao_slack)
        J = np.empty((n_ns + len(pq),) * 2)
        for ini, linhas, dtheta, diag_theta, dV, diag_V in (
                (0, nao_slack, A.imag, -Q, A.real, w.real),      # H, N (dP)
                (n_ns, pq, -A.real, P, A.imag, w.imag)):         # M, L (dQ)
            fim = ini + len(linhas)
            bloco = dtheta * V
            bloco[np.diag_indices_from(bloco)] += diag_theta
            J[ini:fim, :n_ns] = bloco[np.ix_(linhas, nao_slack)]
            bloco = dV.copy()
            bloco[np.diag_indices_from(bloco)] += diag_V
            J[ini:fim, n_ns:] = bloco[np.ix_(linhas, pq)]
        return J

    @staticmethod
    def resolver(J, b):
        return np.linalg.solve(J, b)


class _RedeEsparsa:
    """Mesma interface de _RedeDensa, usando scipy.sparse."""

    def __init__(self, Y, sparse) -> None:
        self.sparse = sparse
        self.Y = sparse.csr_matrix(Y)
        coo = self.Y.tocoo()
        self.i, self.j, self.y = coo.row, coo.col, coo.data

    def injecoes(self, V, theta):
        Vc = V * np.exp(1j * theta)
        S = Vc * np.conj(self.Y @ Vc)
        return S.real, S.imag

    def jacobiano(self, V, theta, P, Q, nao_slack, pq):
        n = len(V)
        fase = np.exp(1j * theta)
        Vc = V * fase
        a = Vc[self.i] * np.conj(self.y * fase[self.j])
        w = fase * np.conj(self.Y @ Vc)
        diag = np.arange(n)
        # Os termos da diagonal entram como entradas repetidas, que o formato
        # COO soma na conversao.
        i = np.concatenate([self.i, diag])
        j = np.concatenate([self.j, diag])
        a_theta = a * V[self.j]
        H = np.concatenate([a_theta.imag, -Q])
        N = np.concatenate([a.real, w.real])
        M = np.concatenate([-a_theta.real, P])
        L = np.concatenate([a.imag, w.imag])

        # Posicao de cada barra nas equacoes/incognitas (-1 = ausente).
        n_ns = len(nao_slack)
        dim = n_ns + len(pq)
        pos_theta = np.full(n, -1)
        pos_theta[nao_slack] = np.arange(n_ns)
        pos_V = np.full(n, -1)
        pos_V[pq] = np.arange(n_ns, dim)
        lin = np.concatenate([pos_theta[i], pos_theta[i], pos_V[i], pos_V[i]])
        col = np.concatenate([pos_theta[j], pos_V[j], pos_theta[j], pos_V[j]])
        val = np.concatenate([H, N, M, L])
        ok = (lin >= 0) & (col >= 0)
        return self.sparse.csc_matrix((val[ok], (lin[ok], col[ok])),
                                      shape=(dim, dim))

    def resolver(self, J, b):
        # splu (o mesmo SuperLU do spsolve) lanca erro em matriz singular; o
        # spsolve so avisa e devolve nan.
        try:
            return self.sparse.linalg.splu(J).solve(b)
        except RuntimeError as exc:
            raise np.linalg.LinAlgError(str(exc)) from exc


class SistemaPotencia:
    """Resolve o fluxo de potencia por Newton-Raphson.

    A barra slack (tipo 3) pode ocupar qualquer posicao da lista de barras; o
    construtor exige exatamente uma barra tipo 3 e guarda sua posicao em
    self.slack_idx. O Jacobiano e a atualizacao de estado usam listas explicitas
    de indices nao-slack e PQ (em vez de assumir a slack no indice 0).

    Apos calcular_fluxo():
      - self.convergiu  -> bool indicando se o metodo convergiu.
      - self.convergencia -> numero de iteracoes ate convergir (None se nao convergiu).
      - self.pv_limitadas -> dict {barra 1-based: "Qmin" ou "Qmax"} com as PV
        presas num limite de reativo (o `tipo` delas continua 2).

    Se o metodo nao convergir, as barras mantem o estado anterior.
    """

    def __init__(self, barras, Y, tolerancia: float = 1e-6,
                 max_iter: int = 100, Sbase: float = 100, linhas=None) -> None:
        n = len(barras)
        Y = np.asarray(Y)
        if Y.shape != (n, n):
            raise ValueError(f"matriz Y deve ser {n}x{n}, recebida {Y.shape}")
        if tolerancia <= 0:
            raise ValueError("tolerancia deve ser > 0")
        if max_iter < 1:
            raise ValueError("max_iter deve ser >= 1")
        if Sbase <= 0:
            raise ValueError("Sbase deve ser > 0")
        slacks = [i for i, b in enumerate(barras) if b.tipo == 3]
        if len(slacks) != 1:
            raise ValueError(
                f"sistema deve ter exatamente uma barra slack (tipo 3); "
                f"encontradas {len(slacks)}"
            )
        if linhas is not None:
            linhas = list(linhas)
            _validar_linhas(n, linhas)
        for i, b in enumerate(barras):
            if b.indice != i:
                raise ValueError(
                    f"barra na posicao {i} da lista tem indice {b.indice}; o "
                    f"indice (0-based) deve ser igual a posicao"
                )
        if linhas is not None:
            self._avisar_ybus_incoerente(Y, linhas)

        self.barras = barras  # Lista de objetos Barra
        self.slack_idx = slacks[0]  # Indice (0-based) da barra slack, em qualquer posicao
        self.Y = Y            # Matriz de admitancias
        self.linhas = linhas  # Dados de ramo (None => transito aproximado via Ybus)
        self.n_barras = n
        self.tolerancia = tolerancia
        self.max_iter = max_iter
        self.sbase = Sbase
        self.convergencia = None
        self.convergiu = False
        self.pv_limitadas = {}  # {barra 1-based: "Qmin"|"Qmax"}
        self._jacobiana = None  # Ultima Jacobiana (densa ou esparsa)

    @staticmethod
    def _avisar_ybus_incoerente(Y, linhas) -> None:
        """Avisa se os elementos fora da diagonal de Y nao batem com `linhas`.

        A diagonal nao e comparada, pois pode conter shunts de barra. Y toda
        nula e aceita como matriz de enchimento (estudos so de curto).
        """
        if not np.any(Y):
            return
        ref = montar_ybus(len(Y), linhas)
        tol = np.maximum(TOL_YBUS * np.maximum(abs(Y), abs(ref)), TOL_CONEXAO)
        difere = ~(abs(Y - ref) <= tol)
        np.fill_diagonal(difere, False)
        pares = sorted({(min(i, j) + 1, max(i, j) + 1)
                        for i, j in np.argwhere(difere).tolist()})
        if pares:
            lista = ", ".join(f"{i}-{j}" for i, j in pares[:5])
            if len(pares) > 5:
                lista += f" e mais {len(pares) - 5}"
            warnings.warn(
                f"matriz Y incoerente com `linhas` nos pares de barras: {lista}. "
                f"O fluxo usa Y, mas transito e perdas usam `linhas` "
                f"(veja montar_ybus).",
                stacklevel=3,
            )

    @property
    def ultimajacobiana(self):
        """Jacobiana (densa) da ultima solucao; so existe apos calcular_fluxo().

        Barras em pv_limitadas entram como PQ (com linha e coluna de V).
        """
        if self._jacobiana is None:
            raise AttributeError("ultimajacobiana")
        if not isinstance(self._jacobiana, np.ndarray):
            self._jacobiana = self._jacobiana.toarray()
        return self._jacobiana

    @ultimajacobiana.setter
    def ultimajacobiana(self, J) -> None:
        self._jacobiana = J

    def _validar_indice_1based(self, indice: int) -> None:
        if not (1 <= indice <= self.n_barras):
            raise ValueError(
                f"indice {indice} fora da faixa [1, {self.n_barras}]"
            )

    def v(self, indice: int) -> float:
        """Retorna a tensao em pu da barra `indice` (1-based)."""
        self._validar_indice_1based(indice)
        return self.barras[indice - 1].V

    def theta(self, indice: int) -> float:
        """Retorna o angulo em radianos da barra `indice` (1-based)."""
        self._validar_indice_1based(indice)
        return self.barras[indice - 1].theta

    def inicializar_estado(self):
        """Inicializa os vetores de tensoes e angulos.

        PV e slack partem do set-point; PQ, da tensao atual.
        """
        V = np.array([barra.V if barra.tipo == 1 else barra.Vset
                      for barra in self.barras], dtype=float)
        theta = np.array([barra.theta for barra in self.barras], dtype=float)
        return V, theta

    def alterar_barra(self, indice: int, tipo=None, V=None, theta=None,
                      P=None, Q=None, Qmin=None, Qmax=None) -> None:
        """Altera as propriedades de uma barra (`indice` 1-based).

        None mantem o valor atual; para remover um limite de reativo use
        Qmin=float("-inf") ou Qmax=float("inf"). Se algum valor for invalido,
        nada e alterado.
        """
        self._validar_indice_1based(indice)
        barra = self.barras[indice - 1]
        if tipo is not None:
            if tipo not in (1, 2, 3):
                raise ValueError(f"tipo de barra invalido: {tipo!r}")
            # Preserva o invariante validado no construtor: exatamente 1 slack.
            tipos = [b.tipo for b in self.barras]
            tipos[indice - 1] = tipo
            n_slacks = tipos.count(3)
            if n_slacks != 1:
                raise ValueError(
                    f"alteracao deixaria o sistema com {n_slacks} barras slack "
                    f"(tipo 3); deve haver exatamente 1"
                )
        if V is not None and V <= 0:
            raise ValueError(f"tensao V deve ser > 0 (recebido {V!r})")
        if Qmin is not None or Qmax is not None:
            _validar_limites_q(barra.Qmin if Qmin is None else Qmin,
                               barra.Qmax if Qmax is None else Qmax)

        if tipo is not None:
            barra.tipo = int(tipo)
            self.slack_idx = tipos.index(3)
        for nome, valor in (("V", V), ("theta", theta), ("P", P), ("Q", Q),
                            ("Qmin", Qmin), ("Qmax", Qmax)):
            if valor is not None:
                setattr(barra, nome, float(valor))

    def _criar_rede(self):
        """Escolhe o nucleo numerico (esparso ou denso) para a Y atual."""
        n = self.n_barras
        if (n >= ESPARSO_N_MIN
                and np.count_nonzero(self.Y) <= ESPARSO_NNZ_POR_BARRA * n):
            sparse = _importar_scipy()
            if sparse is not None:
                return _RedeEsparsa(self.Y, sparse)
        return _RedeDensa(self.Y)

    def _indices_incognitas(self, limitadas=()):
        """Indices (0-based, crescentes) das barras nao-slack e das PQ.

        Barras em `limitadas` sao tratadas como PQ.
        """
        nao_slack = [i for i, b in enumerate(self.barras) if b.tipo != 3]
        pq = [i for i, b in enumerate(self.barras)
              if b.tipo == 1 or i in limitadas]
        return np.array(nao_slack, dtype=int), np.array(pq, dtype=int)

    def _newton(self, rede, V, theta, limitadas):
        """Newton-Raphson a partir de (V, theta), alterados no lugar.

        `limitadas` ({indice 0-based: "Qmin"|"Qmax"}) sao PV com Q fixo no
        limite. Retorna (iteracoes, P_calc, Q_calc); iteracoes e None se nao
        convergiu.
        """
        nao_slack, pq = self._indices_incognitas(limitadas)
        n_ns = len(nao_slack)
        P_alvo = np.array([b.P for b in self.barras], dtype=float)
        Q_alvo = np.array([getattr(b, limitadas[i]) if i in limitadas else b.Q
                           for i, b in enumerate(self.barras)], dtype=float)

        for k in range(self.max_iter):
            P_calc, Q_calc = rede.injecoes(V, theta)
            dX = np.concatenate([(P_alvo - P_calc)[nao_slack],
                                 (Q_alvo - Q_calc)[pq]])
            erro = np.linalg.norm(dX)
            if not np.isfinite(erro):
                self._motivo_falha = f": estado nao finito na iteracao {k + 1}"
                return None, P_calc, Q_calc

            # Tambem calculada no ponto convergido (usada na sensibilidade).
            J = self._jacobiana = rede.jacobiano(V, theta, P_calc, Q_calc,
                                                 nao_slack, pq)
            if erro < self.tolerancia:
                return k + 1, P_calc, Q_calc

            try:
                delta_X = rede.resolver(J, dX)
            except np.linalg.LinAlgError as exc:
                raise np.linalg.LinAlgError(
                    "Jacobiano singular — sistema mal-condicionado ou ilhado."
                ) from exc

            # A slack mantem theta fixo (fora de nao_slack); as PV mantem V fixo
            # (fora de pq).
            theta[nao_slack] += delta_X[:n_ns]
            V[pq] += delta_X[n_ns:]

        self._motivo_falha = (f" em {self.max_iter} iteracoes "
                              f"(tolerancia {self.tolerancia})")
        return None, P_calc, Q_calc

    def _ajustar_limites(self, V, Q_calc, limitadas, retornos) -> bool:
        """Atualiza `limitadas` com base na solucao atual; True se mudou algo.

        PV fora da faixa passa a ter Q fixo no limite. So quando nao ha novas
        violacoes, volta a PV quem ja consegue segurar o set-point: em Qmax com
        V acima dele, ou em Qmin com V abaixo.
        """
        tol = self.tolerancia
        novas = {}
        for i, b in enumerate(self.barras):
            if b.tipo != 2 or i in limitadas:
                continue
            if b.Qmax is not None and Q_calc[i] > b.Qmax + tol:
                novas[i] = "Qmax"
            elif b.Qmin is not None and Q_calc[i] < b.Qmin - tol:
                novas[i] = "Qmin"
        if novas:
            limitadas.update(novas)
            return True

        mudou = False
        presas = []
        for i, lado in list(limitadas.items()):
            desvio = V[i] - self.barras[i].Vset
            if (desvio if lado == "Qmax" else -desvio) <= tol:
                continue
            if retornos.get(i, 0) >= MAX_RETORNOS_PV:
                presas.append(i + 1)
                continue
            retornos[i] = retornos.get(i, 0) + 1
            del limitadas[i]
            V[i] = self.barras[i].Vset
            mudou = True
        if presas and not mudou:
            warnings.warn(
                f"barras PV {presas} atingiram o maximo de {MAX_RETORNOS_PV} "
                f"retornos a PV e ficaram no limite de reativo.",
                stacklevel=3,
            )
        return mudou

    def calcular_fluxo(self) -> None:
        """Resolve o fluxo de potencia usando o metodo de Newton-Raphson.

        Com Qmin/Qmax nas barras PV, resolve de novo, com Q fixo no limite, as
        que o violarem; `convergencia` soma as iteracoes de todas as rodadas
        (max_iter vale para cada uma). Se nao convergir, as barras nao mudam.
        """
        start_time = time.time()
        self.convergiu = False
        self.convergencia = None
        self.pv_limitadas = {}
        for b in self.barras:
            _validar_limites_q(b.Qmin, b.Qmax)

        V, theta = self.inicializar_estado()
        rede = self._criar_rede()
        limitadas = {}  # {indice 0-based: "Qmin"|"Qmax"}
        retornos = {}   # {indice 0-based: vezes que voltou a PV}
        total = 0
        # Estouros ao divergir sao tratados pelo teste de estado nao finito.
        with np.errstate(over="ignore", invalid="ignore"):
            while True:
                iteracoes, P_calc, Q_calc = self._newton(rede, V, theta, limitadas)
                if iteracoes is None:
                    break
                total += iteracoes
                if not self._ajustar_limites(V, Q_calc, limitadas, retornos):
                    self.convergiu = True
                    self.convergencia = total
                    break

        if self.convergiu:
            self.pv_limitadas = {i + 1: limitadas[i] for i in sorted(limitadas)}
            for i, barra in enumerate(self.barras):
                barra.theta = float(theta[i])
                if i in limitadas:
                    barra._gravar_V_limitada(float(V[i]))
                    barra.Q = getattr(barra, limitadas[i])
                    continue
                barra.V = float(V[i])
                # Grava as injecoes resolvidas onde elas eram incognitas: P e Q
                # da slack e Q das PV. Os alvos das PQ nao sao tocados, entao
                # re-resolver o sistema continua dando o mesmo resultado.
                if barra.tipo == 3:
                    barra.P = float(P_calc[i])
                if barra.tipo != 1:
                    barra.Q = float(Q_calc[i])

        self.tempo = time.time() - start_time

        if not self.convergiu:
            warnings.warn(
                f"Fluxo de potencia nao convergiu{self._motivo_falha}. "
                f"As barras mantem o estado anterior.",
                stacklevel=2,
            )

    def calcular_desvios(self, P_calc, Q_calc):
        """Desvios (dP das nao-slack, dQ das PQ) em relacao aos alvos."""
        dP = np.array([b.P - P_calc[i] for i, b in enumerate(self.barras)
                       if b.tipo != 3])
        dQ = np.array([b.Q - Q_calc[i] for i, b in enumerate(self.barras)
                       if b.tipo == 1])
        return dP, dQ

    def calcular_jacobiano(self, V, theta, P_calc, Q_calc):
        """Monta a Jacobiana densa [H N; M L].

        H = dP/dtheta, N = dP/dV, M = dQ/dtheta, L = dQ/dV, com barras nao-slack
        e PQ em ordem crescente (a mesma de calcular_desvios).
        """
        return _RedeDensa(self.Y).jacobiano(
            np.asarray(V, dtype=float), np.asarray(theta, dtype=float),
            np.asarray(P_calc, dtype=float), np.asarray(Q_calc, dtype=float),
            *self._indices_incognitas())

    def fluxo_potencia(self, V, theta):
        """Calcula a potencia ativa e reativa injetada em cada barra."""
        return _RedeDensa(self.Y).injecoes(np.asarray(V, dtype=float),
                                           np.asarray(theta, dtype=float))

    def transito(self, de: int, para: int):
        """Calcula o transito de potencia entre duas barras (1-based).

        Convencao: S_ij e a potencia que SAI da barra `de` em direcao a `para`,
        medida na extremidade `de` (positiva no sentido de -> para).

        Com `linhas` fornecidas no construtor, usa o modelo pi com tap
        (MATPOWER) e soma os ramos paralelos entre o par — exato inclusive com
        tap e carregamento shunt. Sem `linhas`, usa -Y[de, para] * (Vi - Vj),
        exato apenas para ramo serie puro (sem tap nem carregamento).
        """
        self._validar_indice_1based(de)
        self._validar_indice_1based(para)
        if de == para:
            raise ValueError("as barras 'de' e 'para' devem ser diferentes")
        i = de - 1
        j = para - 1

        # Tensoes complexas nas barras.
        Vi = self.barras[i].V * (np.cos(self.barras[i].theta) + 1j * np.sin(self.barras[i].theta))
        Vj = self.barras[j].V * (np.cos(self.barras[j].theta) + 1j * np.sin(self.barras[j].theta))

        if self.linhas is not None:
            # Corrente total saindo de `de`, somando ramos paralelos.
            I_ij = 0.0 + 0.0j
            achou = False
            for lin in self.linhas:
                ys = 1.0 / lin.z
                bc = 1j * lin.b / 2.0
                tap = lin.tap
                if lin.de == de and lin.para == para:
                    # Lado 'de' do ramo (referido pelo tap).
                    I_ij += (ys + bc) / (tap * tap) * Vi - (ys / tap) * Vj
                    achou = True
                elif lin.de == para and lin.para == de:
                    # Lado 'para' do ramo.
                    I_ij += (ys + bc) * Vi - (ys / tap) * Vj
                    achou = True
            if not achou:
                raise ValueError(
                    f"nao ha linha entre as barras {de} e {para}"
                )
        else:
            # Y[i, j] = -y_serie (convencao Ybus): corrente de i para j.
            I_ij = -self.Y[i, j] * (Vi - Vj)

        # Potencia complexa de i para j.
        S_ij = Vi * np.conj(I_ij)
        P_ij = S_ij.real
        Q_ij = S_ij.imag

        return {"S_ij": S_ij, "P_ij": P_ij, "Q_ij": Q_ij}

    def losses(self, de: int, para: int):
        """Calcula as perdas de potencia na linha entre duas barras.

        P_loss e Q_loss sao somas com sinal das duas extremidades: P_loss >= 0
        em rede passiva; Q_loss negativo indica que a linha gera reativo
        (carregamento capacitivo). S_loss e o modulo da perda complexa.
        """
        transito_ij = self.transito(de, para)
        transito_ji = self.transito(para, de)

        S_loss = abs(transito_ij["S_ij"] + transito_ji["S_ij"])
        P_loss = transito_ij["P_ij"] + transito_ji["P_ij"]
        Q_loss = transito_ij["Q_ij"] + transito_ji["Q_ij"]

        return {"S_loss": S_loss, "P_loss": P_loss, "Q_loss": Q_loss}

    def _pares_conectados(self):
        """Gera pares (i, j) 0-based com i < j conectados.

        Com `linhas`, os pares vem da lista de ramos (paralelos deduplicados);
        sem, da varredura da Ybus (|Y[i, j]| > TOL_CONEXAO).
        """
        if self.linhas is not None:
            vistos = set()
            for lin in self.linhas:
                par = (min(lin.de, lin.para) - 1, max(lin.de, lin.para) - 1)
                if par not in vistos:
                    vistos.add(par)
                    yield par
            return
        for i in range(self.n_barras):
            for j in range(i + 1, self.n_barras):
                if abs(self.Y[i, j]) > TOL_CONEXAO:
                    yield i, j

    def totlosses(self):
        """Calcula as perdas totais de potencia ativa e reativa do sistema."""
        total_P_loss = 0.0
        total_Q_loss = 0.0
        for i, j in self._pares_conectados():
            perdas = self.losses(i + 1, j + 1)
            total_P_loss += perdas["P_loss"]
            total_Q_loss += perdas["Q_loss"]
        return {"P_loss": total_P_loss, "Q_loss": total_Q_loss}

    def calcular_sensibilidade(self):
        """Retorna a matriz de sensibilidade (inversa da ultima Jacobiana)."""
        if not hasattr(self, 'ultimajacobiana'):
            raise ValueError(
                "A Jacobiana ainda nao foi calculada. Rode calcular_fluxo() antes."
            )
        try:
            return np.linalg.inv(self.ultimajacobiana)
        except np.linalg.LinAlgError as exc:
            raise np.linalg.LinAlgError(
                "Jacobiano singular — sensibilidade indefinida."
            ) from exc

    def exportar(self, arquivo: str = "sistema.json") -> None:
        """Exporta todas as informacoes do sistema para um arquivo JSON (UTF-8).

        Valores nao finitos (nan, inf) sao gravados como null.
        """
        def serializar_valor(valor):
            """Converte complexos, numpy e colecoes em um formato serializavel."""
            if isinstance(valor, dict):
                return {str(c): serializar_valor(v) for c, v in valor.items()}
            if isinstance(valor, np.ndarray):
                valor = valor.tolist()
            if isinstance(valor, (list, tuple)):
                return [serializar_valor(v) for v in valor]
            if isinstance(valor, np.generic):
                valor = valor.item()
            if isinstance(valor, complex):
                return {"real": serializar_valor(valor.real),
                        "imag": serializar_valor(valor.imag)}
            if isinstance(valor, float) and not math.isfinite(valor):
                return None
            return valor

        fluxos = []
        for i, j in self._pares_conectados():
            fluxos.append({
                "linha": f"{i + 1} -> {j + 1}",
                **self.transito(i + 1, j + 1)
            })
            fluxos.append({
                "linha": f"{j + 1} -> {i + 1}",
                **self.transito(j + 1, i + 1)
            })

        dados = {
            "barras": [
                {
                    "indice": barra.indice + 1,
                    "tipo": barra.tipo,
                    "tensao": barra.V,
                    "angulo": barra.theta,
                    "potencia_ativa": barra.P,
                    "potencia_reativa": barra.Q,
                    "tensao_especificada": barra.Vset,
                    "q_min": barra.Qmin,
                    "q_max": barra.Qmax
                }
                for barra in self.barras
            ],
            "fluxos": fluxos,
            "perdas": self.totlosses(),
            "parametros": {
                "tolerancia": self.tolerancia,
                "max_iteracoes": self.max_iter,
                "sbase": self.sbase,
                "convergiu": self.convergiu,
                "tempo_solucao": getattr(self, 'tempo', None),
                "iteracoes": self.convergencia,
                "pv_limitadas": self.pv_limitadas
            },
            "matriz_admitancia": self.Y.astype(complex)
        }
        # Serializa tudo antes de abrir: uma falha nao deixa arquivo truncado.
        texto = json.dumps(serializar_valor(dados), indent=4, allow_nan=False)

        try:
            with open(arquivo, 'w', encoding='utf-8') as f:
                f.write(texto)
        except OSError as exc:
            raise OSError(f"Falha ao exportar para '{arquivo}': {exc}") from exc
        print(f"Informacoes exportadas para {arquivo}.")

    def imprimir_estado(self, cd: int = 4) -> None:
        print("Estado do Sistema:")
        print("-" * 40)
        for barra in self.barras:
            print(f"Barra {barra.indice + 1}: V = {barra.V:.{cd}f} pu, "
                  f"theta = {barra.theta:.{cd}f} rad")
        print("-" * 40)

    def imprimir_transito(self, cd: int = 4) -> None:
        """Imprime o transito de potencia em todas as linhas do sistema."""
        print("Transito de Potencias:")
        print("-" * 40)
        for i, j in self._pares_conectados():
            transito = self.transito(i + 1, j + 1)
            print(f"Linha {i + 1} -> {j + 1}: "
                  f"P = {transito['P_ij']:.{cd}f} pu, Q = {transito['Q_ij']:.{cd}f} pu")
        print("-" * 40)

    def imprimir_perdas(self, cd: int = 4) -> None:
        """Imprime as perdas de potencia em todas as linhas do sistema."""
        print("Perdas de Potencia nas Linhas:")
        print("-" * 40)
        for i, j in self._pares_conectados():
            perdas = self.losses(i + 1, j + 1)
            print(f"Linha {i + 1} -> {j + 1}: "
                  f"P_loss = {perdas['P_loss']:.{cd}f} pu, "
                  f"Q_loss = {perdas['Q_loss']:.{cd}f} pu")
        print("-" * 40)
