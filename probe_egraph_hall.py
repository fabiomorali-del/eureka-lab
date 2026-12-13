#!/usr/bin/env python3
"""Teste: e-graphs colapsam o hall-of-fame redundante do PySR?

MOTIVACAO MEDIDA
----------------
outputs/20261212_231201_LOF9Dt/hall_of_fame.csv tem 14 equacoes (13 expressoes).
Lendo a mao, da' a impressao de que a maioria e' a MESMA funcao reescrita:

  C=7   (((-1.4370941 / r) - 1.4460696) / r) - -0.9987676
  C=8   ((-1.4368252 / square(r)) - -0.9987647) - (1.446038 / r)

Ambas sao  -a/r^2 - b/r + c  com a,b,c iguais a 3-4 digitos. Se for verdade,
o Pareto do PySR esta' gastando 90% dos slots com equivalencias simbolicas --
exatamente o desperdicio que EGG-SR (arXiv:2511.05849) ataca.

Este script NAO afirma: mede. Duas provas independentes:

  (1) algebrica  -- SymPy rational-simplify de cada equacao -> forma canonica
  (2) numerica   -- erro relativo maximo entre pares em pontos amostrados

E entao mede o ganho de deduplicar.

Uso:
    python3 probe_egraph_hall.py
"""
import glob
import os
import re

import numpy as np
import sympy as sp

R = sp.Symbol("r", positive=True)


def parse_pysr(expr_text):
    """Converte sintaxe PySR para SymPy.

    PySR usa: square(x), cube(x), sqrt(x); operadores infixos + - * /;
    potencias as vezes como x^2. Nao usa funcoes exoticas aqui.
    """
    s = expr_text.strip()
    s = s.replace("square(", "SQ(").replace("cube(", "CU(")
    s = s.replace("^", "**")
    # SQ(x) -> (x)**2 : precisa casar parenteses balanceados
    for tag, power in (("SQ", 2), ("CU", 3)):
        while tag + "(" in s:
            i = s.index(tag + "(")
            depth = 0
            j = i + len(tag)
            for k in range(j, len(s)):
                if s[k] == "(":
                    depth += 1
                elif s[k] == ")":
                    depth -= 1
                    if depth == 0:
                        inner = s[j + 1:k]
                        s = s[:i] + f"(({inner})**{power})" + s[k + 1:]
                        break
            else:
                break
    return sp.sympify(s, locals={"r": R, "sqrt": sp.sqrt})


def canonical_eq(text):
    """Forma canonica: rational simplify, numerador/denominador primos entre si."""
    e = parse_pysr(text)
    # together + cancel normaliza racionais; simplify limpa o resto
    e = sp.simplify(sp.cancel(sp.together(sp.expand(e))))
    return e


def numeric_error(e1, e2, n=400, lo=0.5, hi=60.0):
    """Erro relativo NORMALIZADO PELA ESCALA da funcao no dominio.

    Nao use |f1-f2| / max(|f1|,|f2|) ponto a ponto: perto de uma RAIZ da funcao
    o denominador vai a zero e o "erro relativo" explode. Medido: duas formas
    de -a/r^2 - b/r + c que concordam em 1e-6 na maior parte do dominio davam
    erro de 0.74% -- porque A(r) cruza zero em r ~ 2.12.

    Normalizar pela magnitude tipica da funcao (max|f| no dominio) e' invariante
    a raizes e responde a pergunta certa: as duas curvas desenham a mesma coisa?
    """
    xs = np.linspace(lo, hi, n)
    f1 = sp.lambdify(R, e1, "numpy")
    f2 = sp.lambdify(R, e2, "numpy")
    try:
        with np.errstate(all="ignore"):
            y1 = np.asarray(f1(xs), dtype=float) * np.ones_like(xs)
            y2 = np.asarray(f2(xs), dtype=float) * np.ones_like(xs)
    except Exception:
        return np.nan
    m = np.isfinite(y1) & np.isfinite(y2)
    if m.sum() < 10:
        return np.nan
    scale = max(np.max(np.abs(y1[m])), np.max(np.abs(y2[m])), 1e-30)
    return float(np.max(np.abs(y1[m] - y2[m])) / scale)


def load_hall(path):
    rows = []
    with open(path) as f:
        header = f.readline()
        for line in f:
            parts = line.strip().split(",", 2)
            if len(parts) < 3:
                continue
            c, loss, eq = parts[0], parts[1], parts[2]
            eq = eq.strip().strip('"')
            rows.append(dict(complexity=int(c), loss=float(loss), eq=eq))
    return rows


def main():
    files = sorted(glob.glob("outputs/*/hall_of_fame.csv"),
                   key=lambda p: -len(open(p).read()))
    if not files:
        print("nenhum hall_of_fame.csv encontrado")
        return
    path = files[0]
    print("=" * 78)
    print("E-GRAPH / EQUIVALENCIA SIMBOLICA NO HALL-OF-FAME DO PySR")
    print("=" * 78)
    print(f"arquivo: {path}")
    rows = load_hall(path)
    print(f"equacoes: {len(rows)}\n")

    # --- forma canonica de cada equacao ---
    print("-" * 78)
    print("FORMA CANONICA (SymPy rational simplify)")
    print("-" * 78)
    for r_ in rows:
        try:
            ce = canonical_eq(r_["eq"])
            r_["canon"] = ce
        except Exception as exc:
            r_["canon"] = None
            print(f"  C={r_['complexity']:3d}  FALHA parse: {exc}")
            continue
        txt = str(ce)
        if len(txt) > 70:
            txt = txt[:67] + "..."
        print(f"  C={r_['complexity']:3d} loss={r_['loss']:.3e}  {txt}")

    # --- agrupa por forma canonica identica ---
    print()
    print("-" * 78)
    print("GRUPOS DE EQUIVALENCIA ESTRITA (mesma forma canonica)")
    print("-" * 78)
    groups = {}
    for r_ in rows:
        if r_["canon"] is None:
            groups.setdefault("__falha__", []).append(r_)
            continue
        key = sp.srepr(r_["canon"])
        groups.setdefault(key, []).append(r_)
    n_groups = len([g for k, g in groups.items() if k != "__falha__"])
    ok = [r_ for r_ in rows if r_["canon"] is not None]
    for key, g in sorted(groups.items(), key=lambda kv: -len(kv[1])):
        if key == "__falha__":
            print(f"  !! {len(g)} equacoes nao parseadas")
            continue
        cs = [x["complexity"] for x in g]
        ls = [x["loss"] for x in g]
        rep = g[min(range(len(g)), key=lambda i: g[i]["complexity"])]
        d = max(ls) - min(ls)
        tag = "IDENTICAS" if len(g) > 1 else "unica"
        print(f"  n={len(g):2d} {tag:9s} C={cs}  "
              f"span_loss={d:.2e}  melhor: C={rep['complexity']} {rep['eq'][:44]}")

    # --- equivalencia NUMERICA entre todos os pares (pega reescritas que
    #     o simplify nao normalizou identicamente, por arredondamento) ---
    print()
    print("-" * 78)
    print("EQUIVALENCIA NUMERICA PAREADA (erro relativo max, 400 pontos r em [0.5,60])")
    print("-" * 78)
    ok_idx = [i for i, r_ in enumerate(rows) if r_["canon"] is not None]
    pairs = []
    for ai in range(len(ok_idx)):
        for bi in range(ai + 1, len(ok_idx)):
            i, j = ok_idx[ai], ok_idx[bi]
            err = numeric_error(rows[i]["canon"], rows[j]["canon"])
            if np.isfinite(err) and err < 5e-3:
                pairs.append((err, rows[i], rows[j]))
    pairs.sort(key=lambda t: t[0])
    for err, a, b in pairs[:12]:
        print(f"  erro={err:.2e}  C={a['complexity']:2d} vs C={b['complexity']:2d}  "
              f"loss {a['loss']:.2e} vs {b['loss']:.2e}")

    # --- ganho de deduplicar ---
    # agrupa por equivalencia numerica (union-find simples)
    parent = {i: i for i in ok_idx}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra

    idx_of = {id(rows[i]): i for i in ok_idx}
    for err, a, b in pairs:
        union(idx_of[id(a)], idx_of[id(b)])
    comp = {}
    for i in ok_idx:
        comp.setdefault(find(i), []).append(rows[i])
    n_eff = len(comp)
    print()
    print("=" * 78)
    print("VEREDITO")
    print("=" * 78)
    print(f"expressoes no hall-of-fame : {len(rows)}")
    print(f"funcoes distintas (numerico): {n_eff}")
    if len(ok) > 0:
        print(f"redundancia                : "
              f"{100*(1 - n_eff/len(rows)):.1f}% dos slots")
    best = min(rows, key=lambda r_: r_["loss"])
    print(f"melhor loss                : {best['loss']:.3e}  (C={best['complexity']})")
    print(f"melhor COMPLEXIDADE com 1% do melhor loss:")
    thr = best["loss"] * 1.01 + 1e-18
    cand = [r_ for r_ in rows if r_["loss"] <= thr]
    if cand:
        c = min(cand, key=lambda r_: r_["complexity"])
        print(f"  C={c['complexity']} loss={c['loss']:.3e}  {c['eq']}")
    print()
    print("Se a redundancia for alta, um filtro por e-graph/equivalencia antes de")
    print("gravar o hall-of-fame libera slots do Pareto para funcoes REALMENTE novas.")


if __name__ == "__main__":
    main()
