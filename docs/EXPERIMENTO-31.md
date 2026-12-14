# EXPERIMENTO #31 — A lacuna que pensei ter encontrado: `β = 2m + 2c·p_max`

**Data:** 2026-12-14
**Código:** `experimento_31_ruido_multiplicativo.py` · **JSON:** `resultados/resultado_31.json`

> Eu achei que tinha encontrado uma lacuna real no artigo de 2026: eles usam
> informação de Fisher **escalar** (ruído homocedástico), e nosso objeto tem
> ruído multiplicativo. Medi a generalização. Funciona. Depois busquei o prior
> art — e o "novo" termo tem **60 anos**.

---

## 1. O resultado medido (correto)

```
β = 2m + 2c·p_max

Var(k̂) ~ r_min^β
```

Verificação em 18 combinações de `(m, c, p_max)`:

| m | c | p_max | `2m+2c·p_max` | medido | erro |
|---|---|---|---|---|---|
| 2 | 0.0 | 1.5 | 4.0 | 4.0000 | 0.0000 |
| 2 | 1.0 | 1.5 | 7.0 | 7.0000 | −0.0000 |
| 2 | 2.0 | 1.5 | 10.0 | 10.0000 | −0.0000 |
| 3 | 0.0 | 1.5 | 6.0 | 6.0000 | −0.0000 |
| 3 | 1.0 | 1.5 | 9.0 | 9.0000 | −0.0000 |
| 3 | 2.0 | 1.5 | 12.0 | 12.0000 | −0.0000 |
| 4 | 2.0 | 1.5 | 14.0 | 14.0000 | −0.0000 |

**18/18 dentro de 2e−3.** Os dois casos com erro `~1e-3` são `p_max = 1.0`,
onde a quadratura é mais sensível — não é a lei.

O desvio em relação à minha previsão anterior (`2m−1+2c·p_max`) é **exatamente
1.0000** e **não depende de** `N` (200 a 200000), `C` (0 a 5), ou `c` (0 e 2).
É estrutural, não discretização.

---

## 2. O que isso corrige

| experimento | afirmou | correto |
|---|---|---|
| #28 | `β = 2c·p_max + 2m − 1` | `β = 2m + 2c·p_max` |
| #28 | forma fechada `(P−1)rmin^(P−1)` | soma discreta tem expoente `P`, não `P−1` |
| #29 | `β = 2m−1+2cp`, "9.0000 exato" | `β = 12` para `m=3,c=2,p=1.5` |
| #27 | "expoente efetivo 9.70" | era quadratura; o valor é `2m+2c·p_max` |

**A causa raiz do erro do #28:** tratei `Σ w·t²` (uma **soma**) como
`∫ w·t² dr` (uma **integral**). Para um integrando `r^(−P)`, a integral dá
expoente `P−1`; a soma sobre grade log com `N` fixo dá `P`. Medi:

| N | soma | integral |
|---|---|---|
| 100 | 4.106158e-36 | 9.090909e-35 |
| 1000 | 3.665732e-35 | 9.090909e-35 |
| 10000 | 3.623761e-34 | 9.090909e-35 |

A soma **cresce com `N`** e não tem o expoente da integral. E a variância nem
é `1/soma` — é `1/(XᵀWX)` com os outros regressores. Eu derivei de uma
integral que não descreve o objeto.

---

## 3. A parte desconfortável: o prior art

Eu declarei no #31 (antes de buscar) que o termo `2c·p_max` seria **nosso**,
porque o artigo de 2026 usa Fisher escalar. Busquei. Dois achados:

### Harvey (1976) — "Estimating Regression Models with Multiplicative Heteroscedasticity"

```
σᵢ² = σ² Xᵢ^(2λ)
```

**É exatamente o meu `σ_u = ε·u^c`**, com `λ = c`. E o paper diz
explicitamente que o caso geral já estava em **Park (1966)**, Geary,
Goldfeld–Quandt, Kmenta e Lancaster.

### Entropy 21, 337 (2019) — CHVR para scaling urbano

```
yᵢ = Y₀ pᵢ^β e^(εᵢ),   var(εᵢ) = σ² (Y₀ pᵢ^β)^(2θ)
```

**É exatamente o meu modelo**: lei de potência com ruído multiplicativo cuja
variância é potência da média, com estimação por máxima verossimilhança.

---

## 4. Veredito

O "ruído multiplicativo com variância proporcional a uma potência do
regressor" é **heterocedasticidade multiplicativa** — literatura de
**1966–2019**. Meu `c` é o `λ` de Harvey. Não é lacuna.

**O que sobra:** a forma específica `2m + 2c·p_max` como expoente de
degradação da variância em `r_min` não está, que eu tenha achado, escrita
assim. Mas é uma **instanciação** de Harvey + GLS/CRLB, não uma lei nova.

---

## 5. Padrão da série, agora com 3 casos

| experimento | declarei novo | prior art encontrado |
|---|---|---|
| #27 | variância = inverso da Gram projetada | arXiv 2609.21638 (2026) |
| #29 | lei só vale assintoticamente | arXiv 2611.13534 (2026) |
| #31 | ruído multiplicativo muda o expoente | Harvey 1976 / Park 1966 |

Três tentativas de novidade, três rebaixamentos. O padrão não é azar: é que eu
estou trabalhando em terreno **intensamente cultivado** (regressão com ruído,
leis de potência, limites de detecção) e sem ler antes de calcular.

Registrado como **L94**.

---

## 6. O que eu deveria ter feito

Todas as três vezes, a busca certa levou **uma consulta**. O custo de buscar
primeiro era ~2 minutos. O custo de não buscar foi 11 experimentos (#21–#31)
construídos em cima de resultados publicados.

---

## 7. Arquivos

- `experimento_31_ruido_multiplicativo.py` — 4 partes
- `resultados/resultado_31.json`
- `scratch/probe_hetero.py` — onde a forma `2m+2c·p_max` apareceu
- `scratch/probe_const_08.py` — onde provei que o desvio é estrutural
- Fontes: Harvey (1976) · Park (1966) · Entropy 21, 337 (2019)
