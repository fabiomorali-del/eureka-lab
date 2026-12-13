"""Receitas PySR 2.x verificadas no Experimento #01.

Cada função aqui foi executada em ~/eureka-lab e o comportamento medido está
documentado em docs/LICOES.md. Este módulo existe para não redescobrir as
mesmas armadilhas a cada experimento.

Uso:
    from receitas import ajustar, extrair_limite, avaliar_fronteira
"""

import numpy as np
import sympy as sp
from pysr import PySRRegressor


def ajustar(X, y, variable_names, niterations=40, seed=42, deterministico=False,
            X_units=None, y_units=None, **kwargs):
    """Ajusta a PySR com defaults que funcionaram.

    deterministico=True exige parallelism="serial" (senão ValueError).
    Custo medido: mesmas respostas, busca reprodutível semanticamente.
    """
    config = dict(
        niterations=niterations,
        random_state=seed,
        binary_operators=["+", "-", "*", "/"],
        unary_operators=["sqrt", "square"],
        maxsize=15,
        model_selection="best",
        populations=20,
        verbosity=0,
        progress=False,
    )
    if deterministico:
        config["deterministic"] = True
        config["parallelism"] = "serial"
    else:
        config["procs"] = 8
    config.update(kwargs)

    modelo = PySRRegressor(**config)
    fit_kwargs = {"variable_names": variable_names}
    if X_units is not None:
        fit_kwargs["X_units"] = X_units
    if y_units is not None:
        fit_kwargs["y_units"] = y_units
    modelo.fit(X, y, **fit_kwargs)
    return modelo


def equacao_selecionada(modelo):
    """A equação escolhida por model_selection, NÃO a mais complexa.

    Usar equations_.iloc[-1] pega a candidata mais complexa da fronteira, que
    erra 20-85x mais na extrapolacao (docs/LICOES.md, L1).
    """
    return modelo.sympy()


def extrair_limite(expr, valor=0.0):
    """Resolve expr == valor para a variável e devolve a maior raiz real.

    Extrai o símbolo da própria expressão: criar sp.Symbol("r", positive=True)
    faz o solver devolver lista vazia para sqrt((r-a)/r) normalizado pela PySR
    (docs/LICOES.md, L9).
    """
    simbolo = next(iter(expr.free_symbols))
    raizes = sp.solve(sp.Eq(expr, valor), simbolo)
    if not raizes:
        return float("nan")
    reais = []
    for r in raizes:
        n = complex(sp.N(r))
        if abs(n.imag) < 1e-12:
            reais.append(n.real)
    return max(reais) if reais else float("nan")


def avaliar_fronteira(modelo, X, y_real):
    """Erro de cada equação da fronteira de Pareto contra y_real.

    É o teste que separa lei física de ajuste de curva: as equações de maior
    complexidade costumam ter menor loss de treino e extrapolar pior
    (docs/LICOES.md, L2).
    """
    linhas = []
    for idx, linha in modelo.equations_.iterrows():
        pred = modelo.predict(X, index=idx)
        linhas.append({
            "complexidade": int(linha["complexity"]),
            "loss_treino": float(linha["loss"]),
            "eq": linha["equation"],
            "erro": float(np.mean(np.abs(pred - y_real))),
        })
    return sorted(linhas, key=lambda d: d["complexidade"])


def resumo(modelo, X, y, X_guarda, y_guarda):
    """Uma linha com equação, erro no treino e erro na zona de guarda."""
    eq = equacao_selecionada(modelo)
    return {
        "equacao": str(eq),
        "constante_critica": extrair_limite(eq),
        "erro_treino": float(np.mean(np.abs(modelo.predict(X) - y))),
        "erro_guarda": float(np.mean(np.abs(modelo.predict(X_guarda) - y_guarda))),
    }
