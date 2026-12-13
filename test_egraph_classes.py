#!/usr/bin/env python3
"""Teste de regressao de egraph_classes.py — roda em segundos, sem aba de browser.

Por que existe: o modulo esteve quebrado em TRES pontos ao mesmo tempo, e o
primeiro bug mascarava os outros dois. Sem este teste, qualquer um dos tres
volta sem ninguem notar.

Historico medido (2026-12-13):
  BUG-1  egraph_classes.py:75  E(i64(i + j))  -> AssertionError no REGISTRO
         (egglog/runtime.py:321 exige int|float|str|bool, nao i64).
         Efeito: REGRAS_BASICAS nao registrava; provar_iguais/classificar
         levantavam AssertionError em vez de retornar.
  BUG-2  provar_iguais chamava eg.check(ea == eb) sem eg.let(), entao as
         expressoes nao pertenciam a e-graph nenhum e o check falhava SEMPRE
         -- inclusive para 2+r vs r+2, que sao identicos depois de traduzir.
         Efeito: provar_iguais retornava False para tudo.
  BUG-3  nao havia regra a*(b/c) -> (a*b)/c, entao o exemplo do proprio
         docstring, (r-k)/r == 1 - k/r, nao era provado.
         NAO CORRIGIDO (ver LIMITE abaixo).

Uso:
    python test_egraph_classes.py
"""
import sys

import sympy as sp

import egraph_classes as M

r = sp.Symbol("r")

# (nome, a, b, esperado)
CASOS = [
    # --- positivos: a gramatica cobre (so x^-1, sem x^2) ---
    ("POS-1 comut", 2 + r, r + 2, True),
    ("POS-2 distrib", 2 * (r + 3), 2 * r + 6, True),
    # --- negativos: nao devem provar ---
    ("NEG-1 soma", 2 + r, 3 + r, False),
    ("NEG-2 escala", r, 2 * r, False),
]

# Casos que a gramatica NAO cobre hoje. Nao sao falhas do teste: sao o limite
# documentado. Se algum dia passarem, o limite mudou e o doc precisa mudar.
FORA_DA_GRAMATICA = [
    ("(r-k)/r == 1 - k/r", (r - 3) / r, 1 - 3 / r,
     "falta a*(b/c)->(a*b)/c; adiciona-la dispara panic de overflow i64 "
     "(ESCALA=1e6, const*const chega a 1e12 e estoura 2^63 depois de saturar)"),
    ("x^-2 fora da gramatica", (r - 3) / r, 1 - 3 / r ** 2,
     "ValueError explicito: so x^-1 e suportado"),
]


def main() -> int:
    falhas = 0

    print("=" * 78)
    print("TESTE DE REGRESSAO — egraph_classes")
    print("=" * 78)

    # 0. O registro das regras precisa funcionar (BUG-1)
    try:
        from egglog import EGraph
        eg = EGraph()
        M.REGRAS_BASICAS(eg)
        print("BUG-1  REGRAS_BASICAS registra ............ OK")
    except Exception as exc:  # noqa: BLE001
        print(f"BUG-1  REGRAS_BASICAS registra ............ FALHA: {exc}")
        falhas += 1

    # 1. Casos dentro da gramatica (BUG-2)
    print()
    print(f"{'caso':16s} {'obtido':7s} {'esperado':9s} veredito")
    print("-" * 50)
    for nome, a, b, esperado in CASOS:
        try:
            got = M.provar_iguais(a, b)
        except Exception as exc:  # noqa: BLE001
            print(f"{nome:16s} EXCECAO  {type(exc).__name__}")
            falhas += 1
            continue
        ok = got == esperado
        falhas += 0 if ok else 1
        print(f"{nome:16s} {str(got):7s} {str(esperado):9s} {'OK' if ok else 'FALHA'}")

    # 2. Limite documentado — nao conta como falha, so reporta
    print()
    print("FORA DA GRAMATICA (limite conhecido, nao e regressao):")
    for nome, a, b, motivo in FORA_DA_GRAMATICA:
        try:
            got = M.provar_iguais(a, b)
            status = f"retornou {got}"
        except ValueError as exc:
            status = f"ValueError: {str(exc)[:44]}"
        except Exception as exc:  # noqa: BLE001
            status = f"{type(exc).__name__}"
        print(f"  {nome:26s} -> {status}")
        print(f"  {'':26s}    {motivo}")

    print()
    print("=" * 78)
    if falhas:
        print(f"REPROVADO: {falhas} falha(s)")
        return 1
    print("PASSOU: registro + 4/4 casos dentro da gramatica")
    print("=" * 78)
    return 0


if __name__ == "__main__":
    sys.exit(main())
