# E-Graphs (egraphs-good/egg) — avaliação medida

**Data:** 2026-12-13
**Pergunta:** egg/egglog ajuda neste projeto (regressão simbólica) e no alife-genesis?

## Resumo

| Uso | Veredito | Evidência |
|---|---|---|
| Provar equivalência entre formas do PySR | **NÃO** | egglog não provou em nenhuma das 4 configs; SymPy provou em 135 ms |
| Deduplicar o hall-of-fame | **marginal** | 21,4% de redundância (14 → 11 funções) |
| Acelerar a busca (como EGG-SR faz) | **não testado / improvável** | exigiria integrar ao laço evolutivo do PySR |
| alife-genesis | **irrelevante** | não há termo-reescrita lá |

## O que é

`egg` (Rust, MIT, 1882 estrelas) e `egglog` (bindings Python, `pip install egglog`,
Python ≥3.12) implementam **e-graphs com equality saturation**: uma estrutura que
mantém *muitas formas equivalentes de uma expressão ao mesmo tempo*, aplica
regras de reescrita até saturar e extrai a forma de menor custo.

Literatura relevante descoberta: **EGG-SR** (arXiv:2511.05849, Jiang/Wang/Xue,
v2 fev/2026) integra e-graphs a MCTS, DRL e LLMs para regressão simbólica, com
ganho teórico (regret do MCTS mais apertado, variância do gradiente menor) e
empírico. Existe também `eggp` (F. O. de França) que usa e-graphs para podar o
espaço de busca.

## Medição 1 — o hall-of-fame do PySR é redundante?

Arquivo: `outputs/20261212_231201_LOF9Dt/hall_of_fame.csv` (14 equações).
Via `probe_egraph_hall.py` (SymPy: forma canônica + erro numérico pareado).

Resultado: **14 expressões → 11 funções distintas = 21,4% de slots redundantes.**

Pares equivalentes detectados (erro normalizado pela escala da função):
```
erro 1.49e-04   C=9  vs C=10
erro 1.38e-03   C=23 vs C=25
erro 4.25e-03   C=21 vs C=23
```

Ganho de deduplicar: modesto. Não justifica trocar o motor de busca.

## Medição 2 — egglog prova equivalência?

Caso: duas formas de `−1.4371/r² − 1.4461/r + 0.9988`.

| conjunto de regras | saturação | provou? |
|---|---|---|
| comut + assoc | 0.247 s | não |
| + subtração/identidades | 0.071 s | não |
| + soma de frações (2 sentidos) | 0.125 s | não |
| + (a/c)/c ↔ a/(c·c) | **5.009 s** | não |

**SymPy:** `simplify(A−B)` → `0` em **135 ms**.

**Causa:** em `egglog`, `E(1.4460696)` é um símbolo opaco. O eqsat não sabe
aritmética de reais; nenhuma quantidade de regras de reescrita resolve
`c0 − c1/r − c2/r²` vs `((−c2/r − c1)/r) + c0` sem embutir as leis de corpo
ordenado. Enquanto isso o SymPy faz isso nativamente, mais rápido.

## O erro de métrica que quase me enganou

Primeira versão do `numeric_error` usava `|f1−f2| / max(|f1|,|f2|)` ponto a
ponto. Deu **0,74%** de "erro" para duas funções que concordam em 1e-6 — porque
`A(r)` cruza zero em `r ≈ 2.12` e o denominador vai a zero. Resultado: o script
relatou **0% de redundância** quando havia 21,4%.

Correção: normalizar pela magnitude da função no domínio
(`max|f|`), invariante a raízes.

**Regra:** erro relativo ponto a ponto é inútil perto de raízes. Normalize pela
escala da função.

## Conclusão

- **eureka-lab:** não adotar egglog como provador (SymPy ganha por 37×).
  Considerar só se o objetivo virar *aceleração da busca* como em EGG-SR — aí o
  e-graph entra dentro do laço evolutivo, não como pós-processador.
- **alife-genesis:** nenhuma aplicação. O projeto é dinâmica de partículas; não
  há termo-reescrita a saturar.
- **Ideia que sobrevive:** o valor do EGG-SR está em **agregar recompensa entre
  expressões equivalentes** durante a busca. Isso poderia ser feito sem e-graph
  (hash da forma canônica SymPy), que já está implementado no
  `probe_egraph_hall.py`. Custo baixo, testável.

## Código

- `probe_egraph_hall.py` — forma canônica + equivalência numérica do hall.
