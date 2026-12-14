# EXPERIMENTO #26 — ERRATA: `r_min = 3.2` **não** é o ISCO

**Data:** 2026-12-14
**Código:** `experimento_26_errata_isco.py` · **JSON:** `resultados/resultado_26.json`

> Corrige uma afirmação que eu repeti nos #20–#24 e em quatro lições. É o erro
> mais factual da série: uma constante física trocada por um parâmetro de grade.

---

## 1. O erro

Desde o #20 eu escrevi que `r_min = 3.2` era **o ISCO de Kerr**, e portanto
"fisicamente fixo". **É falso.**

Os parâmetros do projeto são `M = 1.5`, `A = 0.8` (`experimento_02/03/06/07/08`).
O ISCO de Kerr prograde é:

```
r_isco(a) = M [3 + Z₂ − √((3−Z₁)(3+Z₁+2Z₂))]
Z₁ = 1 + (1−a²)^(1/3) [(1+a)^(1/3) + (1−a)^(1/3)]
Z₂ = √(3a² + Z₁²)
```

Fórmula validada contra BPT (1972) em `M=1`:

| `a` | calculado | tabelado |
|---|---|---|
| 0.00 | 6.0000 | 6.0000 |
| 0.50 | 4.2330 | 4.2330 |
| 0.90 | 2.3209 | 2.3209 |
| 0.99 | 1.4545 | 1.4545 |
| 1.00 | 1.0000 | 1.0000 |

Com `M=1.5, a=0.8`:

```
r_isco = 4.359966
R_MIN da grade = 3.2
razão = 0.7340 → 26.6% ABAIXO do ISCO
```

**`3.2` é o piso da grade** (`experimento_13` usa `R_MIN, R_MAX = 3.2, 200.0`),
não o ISCO. E a grade entra **dentro** da região sem órbita circular estável.

| `a` | `r_isco` | `3.2` está |
|---|---|---|
| 0.00 | 9.0000 | dentro (inválido) |
| 0.50 | 6.3495 | dentro (inválido) |
| 0.70 | 5.0897 | dentro (inválido) |
| **0.80** | **4.3600** | **dentro (inválido)** |
| 0.90 | 3.4813 | dentro (inválido) |
| 0.95 | 2.9059 | fora (ok) |
| 1.00 | 1.5000 | fora (ok) |

---

## 2. Consequência: eu reportei números bons demais

`Var ~ r_min^(2m+c−1)`. Usar `3.2` em vez de `4.36` **divide** a variância por:

| m | `(4.36/3.2)^(2m+5)` |
|---|---|
| 2 | 16.2× |
| 4 | 55.8× |
| 6 | 192.2× |
| 8 | 662.2× |

A fórmula do #22 está certa. O `r_min` usado é que não correspondia ao que eu
disse que era.

---

## 3. O que a álgebra **não** perde

Tudo isto são identidades **algébricas em `r`** — valem para qualquer `r`,
feche grade ou não:

| resultado | status |
|---|---|
| `G = D H D` (#21) | válido |
| `G(c·r) = D_c G D_c` (#21) | válido |
| `det G = r^(−2S) det H` (#21) | válido |
| `Var = σ² r^(2m+c−1) (H⁻¹)_mm` (#22) | válido |
| `Var ~ r^(−2m)`, `det ~ r^(−N²)` (#24, #25) | válido |

O que estava errado era a **interpretação** de `r` como ISCO.

**A leitura correta:**

```
r_min é uma ALAVANCA LIVRE de desenho.
a física impõe um PISO (o ISCO), não o valor.
baixar r_min abaixo do ISCO "melhora" a precisão mas mede o vazio.
```

Isto é **melhor** para o projeto, não pior: `r_min` deixa de ser uma constante
que eu não podia mexer e passa a ser um parâmetro de desenho com restrição.

---

## 4. O ganho real: spin alto baixa o ISCO

`Var ~ r_min^(2m+c−1)` e `r_min ≥ r_isco(a)`. Baixar o ISCO por spin é a
**única alavanca física**.

Ganho de variância relativo a `a=0.8` (o projeto):

| `a` | `r_isco` | m=2 | m=4 | m=6 | m=8 |
|---|---|---|---|---|---|
| 0.80 | 4.3600 | 1.00 | 1.00 | 1.00 | 1.00 |
| 0.90 | 3.4813 | 7.6 | 18.6 | 45.9 | 113.1 |
| 0.95 | 2.9059 | 38.5 | 195.2 | 990.2 | 5022 |
| 0.99 | 2.1817 | 508.2 | 8111 | 1.3e5 | 2.1e6 |
| 1.00 | 1.5000 | 1.48e4 | 1.06e6 | 7.55e7 | 5.39e9 |

E o número de ordens (`n_max = log(1/tol)/log(4r_min)`, tol=1e-8):

| `a` | `r_isco` | `n_max` | ganho |
|---|---|---|---|
| 0.00 | 9.0000 | 5.14 | 1.000 |
| 0.80 | 4.3600 | 6.44 | 1.254 |
| 0.90 | 3.4813 | 6.99 | 1.361 |
| 0.99 | 2.1817 | 8.50 | 1.654 |
| 1.00 | 1.5000 | 10.28 | 2.000 |

**Ganho de ordens: 2.0× — modesto. Ganho de variância: 1.48e4 a 5.39e9 —
enorme.** A alavanca do spin é de precisão por ordem, não de número de ordens.

**Cuidado:** `a=1.0` é extremal. Spins altos vêm com custo de estabilidade da
órbita e de luminosidade. `a=0.9` já dá 7.6× a 113×, que é o regime realista.

---

## 5. Lição de método

O erro não foi de cálculo — a aritmética estava certa nos quatro experimentos.
Foi de **importar uma constante sem conferir o valor**, e depois **repetir a
frase quatro vezes** sem re-derivar. O `3.2` entrou como `R_MIN` na sonda do
#20 e virou "o ISCO" no texto por plausibilidade: 3.2 é um número que parece
plausível para um ISCO, e ninguém checou.

Registrado como **L80**.

---

## 6. Arquivos

- `experimento_26_errata_isco.py` — 4 partes
- `resultados/resultado_26.json`
- `scratch/probe_kerr_isco.py` — a sonda onde o erro apareceu
- `scratch/probe_kerr_real.py` — a correção com `M=1.5, a=0.8`

**Editados com errata:** `docs/EXPERIMENTO-22.md`, `docs/LICOES.md` (L64, L70,
L73).
