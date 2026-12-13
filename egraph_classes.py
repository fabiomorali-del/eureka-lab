"""Agrupa expressoes simbolicas em CLASSES DE EQUIVALENCIA algebrica.

Problema que isto resolve: ao ler a fronteira de Pareto do PySR, varias
equacoes parecem "hipoteses diferentes" mas sao reformulacoes algebricas da
MESMA funcao (`1 - k/r` vs `(r-k)/r`, `(a+b)*c` vs `a*c + b*c`). Comparar
essas reformulacoes como se fossem descobertas distintas queima rodadas.

E-graphs (equality saturation) respondem exatamente isso: dado um conjunto de
regras algebricas, provam quais expressoes caem na mesma e-classe, e -- tao
importante quanto -- RECUSAM provar as que nao caem. A recusa e' o certificado
de que a diferenca e' real, nao notacional.

Uso:
    from egraph_classes import classificar, REGRAS_BASICAS
    grupos = classificar({"cx6": e6, "cx7": e7}, regras=REGRAS_BASICAS)

Dependencia: pip install egglog  (bindings Python do egglog, reescrita do egg)

LIMITE HONESTO: a gramatica e' explicita. O e-graph so prova o que as regras
permitem. `sqrt` nao entra porque nao ha regra para irracionais racionalizar;
para esses casos use a comparacao numerica de `diferenca_numerica`, que diz se
as curvas SAO diferentes (sem provar igualdade).
"""

from __future__ import annotations

from typing import Callable, Iterable, Mapping

try:
    from egglog import EGraph, Expr, StringLike, i64, rewrite
except ImportError as exc:  # pragma: no cover
    raise ImportError(
        "egglog nao instalado. Rode: pip install egglog"
    ) from exc

ESCALA = 1_000_000  # inteiros exatos; f64 satura a saturacao de igualdade


class E(Expr):
    """Mini linguagem: constantes, variavel, +, -, *, /."""

    def __init__(self, v: i64) -> None: ...
    @classmethod
    def var(cls, n: StringLike) -> "E": ...
    def __add__(self, o: "E") -> "E": ...
    def __sub__(self, o: "E") -> "E": ...
    def __mul__(self, o: "E") -> "E": ...
    def __truediv__(self, o: "E") -> "E": ...


def const(x: float) -> "E":
    return E(i64(round(x * ESCALA)))


def REGRAS_BASICAS(eg: EGraph) -> None:
    """Leis usadas por padrao: comutatividade, associatividade, distributividade,
    cancelamento e as constantes de + - * /."""

    @eg.register
    def _r(a: E, b: E, c: E, i: i64, j: i64):
        yield rewrite(a + b).to(b + a)
        yield rewrite(a * b).to(b * a)
        yield rewrite((a + b) + c).to(a + (b + c))
        yield rewrite((a * b) * c).to(a * (b * c))
        yield rewrite(a * (b + c)).to(a * b + a * c)
        yield rewrite(a * (b - c)).to(a * b - a * c)
        yield rewrite((a - b) / c).to(a / c - b / c)
        yield rewrite((a + b) / c).to(a / c + b / c)
        yield rewrite(a * (b / c)).to((a * b) / c)
        yield rewrite(a / a).to(const(1.0))
        yield rewrite(a * const(1.0)).to(a)
        yield rewrite(a + const(0.0)).to(a)
        yield rewrite(a - const(0.0)).to(a)
        yield rewrite(a * const(0.0)).to(const(0.0))
        # NAO envolver em i64(): os parametros i, j JA sao i64, e
        # egglog/runtime.py:321 faz assert isinstance(args[0], int|float|str|bool)
        # ao construir um literal. Passar i64 para i64() levanta AssertionError
        # no REGISTRO da regra, o que derrubava REGRAS_BASICAS inteira.
        yield rewrite(E(i) + E(j)).to(E(i + j))
        yield rewrite(E(i) * E(j)).to(E(i * j))
        yield rewrite(E(i) - E(j)).to(E(i - j))


def _traduzir(expr, var: "E", sym) -> "E":
    """Traduz uma expressao sympy para a mini linguagem E."""
    import sympy as sp

    if expr == sym:
        return var
    if expr.is_Number:
        return const(float(expr))
    if isinstance(expr, sp.Add):
        acc = _traduzir(expr.args[0], var, sym)
        for a in expr.args[1:]:
            acc = acc + _traduzir(a, var, sym)
        return acc
    if isinstance(expr, sp.Mul):
        acc = _traduzir(expr.args[0], var, sym)
        for a in expr.args[1:]:
            acc = acc * _traduzir(a, var, sym)
        return acc
    if isinstance(expr, sp.Pow):
        base, expo = expr.args
        if expo == -1:
            return const(1.0) / _traduzir(base, var, sym)
        raise ValueError(f"expoente {expo} fora da gramatica (so x^-1)")
    raise ValueError(f"no fora da gramatica: {type(expr).__name__} {expr}")


def provar_iguais(a, b, regras: Callable[[EGraph], None] = REGRAS_BASICAS,
                  sym=None) -> bool:
    """True so' se o e-graph PROVAR a == b. Recusa => provavelmente diferente."""
    import sympy as sp

    if sym is None:
        syms = sorted(getattr(a, "free_symbols", set()) | getattr(b, "free_symbols", set()),
                      key=str)
        if len(syms) != 1:
            raise ValueError(f"esperava 1 variavel, achei {syms}")
        sym = syms[0]

    eg = EGraph()
    var = E.var(str(sym))
    ea, eb = _traduzir(a, var, sym), _traduzir(b, var, sym)
    regras(eg)
    try:
        # visualize=False e OBRIGATORIO: o default e True, e saturate() serializa
        # o e-graph a cada passo e chama webbrowser.open(). Esta funcao roda em
        # loop pareado O(n^2) (classificar), entao o default abria dezenas de abas
        # no navegador do usuario. Tambem evita o custo de serializacao.
        #
        # let() ANTES do saturate(): sem registrar as expressoes no e-graph,
        # `eg.check(ea == eb)` compara termos que nao pertencem a e-graph nenhum
        # e levanta EggSmolError ("Check failed") sempre -- inclusive quando os
        # dois lados sao literalmente identicos. Medido: sem let, 2+r vs r+2
        # falhava; com let, prova.
        ea = eg.let("ea", ea)
        eb = eg.let("eb", eb)
        eg.saturate(visualize=False)
        eg.check(ea == eb)
        return True
    except Exception:
        return False


def classificar(exprs: Mapping[str, object],
                regras: Callable[[EGraph], None] = REGRAS_BASICAS,
                sym=None) -> list[list[str]]:
    """Agrupa nomes por equivalencia provada. O(n^2) provas pareadas."""
    nomes = list(exprs)
    pai = {n: n for n in nomes}

    def find(x: str) -> str:
        while pai[x] != x:
            pai[x] = pai[pai[x]]
            x = pai[x]
        return x

    for i, a in enumerate(nomes):
        for b in nomes[i + 1:]:
            if find(a) == find(b):
                continue
            try:
                igual = provar_iguais(exprs[a], exprs[b], regras, sym)
            except ValueError:
                continue  # fora da gramatica: deixa em classes distintas
            if igual:
                pai[find(a)] = find(b)

    grupos: dict[str, list[str]] = {}
    for n in nomes:
        grupos.setdefault(find(n), []).append(n)
    return sorted(grupos.values(), key=lambda g: (-len(g), g[0]))


def diferenca_numerica(a, b, dominio: Iterable[float]) -> float:
    """max |a(x) - b(x)| no dominio. Para casos fora da gramatica do e-graph."""
    import numpy as np
    import sympy as sp

    syms = sorted(getattr(a, "free_symbols", set()) | getattr(b, "free_symbols", set()),
                  key=str)
    if len(syms) != 1:
        raise ValueError(f"esperava 1 variavel, achei {syms}")
    x = syms[0]
    diff = sp.lambdify(x, a - b, "numpy")
    xs = np.asarray(list(dominio), dtype=float)
    return float(np.nanmax(np.abs(diff(xs))))
