# Experimento #15 — Superposição com interferência: a fórmula fechada para a indistinguibilidade entre ordens

**Data:** 2026-12-13. **Código:** `experimento_15_superposicao.py`.
**JSON:** `resultados/resultado_15.json`.

---

## A pergunta, e a resposta honesta

Pergunta: podemos usar o princípio da superposição da mecânica quântica?

**Não** no sentido quântico: não temos espaço de Hilbert, não temos fase
complexa, não temos medição projetiva. Chamar o que fazemos de "superposição
quântica" seria decorativo.

**Sim** no sentido que é literalmente verdadeiro na nossa coordenada, e que
produz um resultado fechado: a coordenada `u = 1/Ω` é **linear** nas
deformações, e a projeção `M_w` é **linear**. Logo

```
u = u_Kerr + Σ_m c_m / r^m
```

superpõe exatamente. O que **não** superpõe é `e²`, que é quadrático:

```
e²(c) = (1/N) cᵀ G c ,    G_mn = ⟨M_w t_m , M_w t_n⟩_w
```

`G` é a matriz de Gram das deformações projetadas. Os termos fora da diagonal
são a **interferência** — e ela é o objeto interessante.

## Dois erros que cometi e derrubei

**Erro 1 — o "stealth".** Calculei os autovalores de `G` e achei um autovetor
com `e² = 2.9e−19` contra o maior de 76 — razão **3.9e−21**, ou seja, uma
deformação "invisível". Era ruído numérico: a razão está abaixo de `ε_máquina
= 2.2e−16`. Teste de estabilidade em `N = 400, 800, 1600, 3200` deu
`3.6e−18, 7.3e−19, 3.1e−19, 4.2e−19` — sem convergência. Condição da matriz
`1.5e16`. Descartei.

**Erro 2 — "as ordens são quase ortogonais".** Li a diagonal errada da Gram e
concluí que `R ≈ 0`. Na verdade `R(m,m+1) → 0.999`. Foi só ao imprimir a matriz
inteira que vi a estrutura.

Ambos os erros estão preservados em `scratch/probe_interferencia.py` e
`scratch/probe_gram2.py`.

## O resultado: a matriz de correlação é quase a identidade

Correlação entre os resíduos das ordens `m` e `m+1`, com o peso correto:

| m | R(m,m+1) |
|---|---|
| 2 | +0.996 |
| 3 | +0.997 |
| 4 | +0.998 |
| 6 | +0.999 |
| 9 | +0.999 |

Não há interferência destrutiva. Há **coerência quase total**: ordens
adjacentes produzem deformações quase idênticas no espaço de resíduos.

## A lei fechada

Com peso `w ∝ r⁻⁶` (porque `σ_u ∝ r⁻³` e `w = 1/σ_u²`):

```
R(m,m+1) = √(1 − 1/(2m+7)²)
```

**Derivação.** As integrais são `∫ r^−k dr/r = (a^−k − b^−k)/k ≈ a^−k/k`.
No numerador aparece `r_min^{−(2m+7)}/(2m+7)`; no denominador,
`√(r_min^{−(2m+6)}/(2m+6) · r_min^{−(2m+8)}/(2m+8))`. E

```
(2m+6) + (2m+8) = 4m + 14 = 2(2m+7)   exatamente
```

Os fatores `r_min` **cancelam**. Sobra apenas a estrutura aritmética dos
expoentes:

```
R = √((2m+6)(2m+8)) / (2m+7) = √((2m+7)² − 1)/(2m+7) = √(1 − 1/(2m+7)²)
```

**Verificação numérica** (1.600 pontos, peso real, projeção real):

| m | R numérico | R fórmula | diferença |
|---|---|---|---|
| 2 | 0.9956520 | 0.9958592 | −2.07e−04 |
| 4 | 0.9976687 | 0.9977753 | −1.07e−04 |
| 6 | 0.9985521 | 0.9986140 | −6.19e−05 |
| 8 | 0.9990153 | 0.9990544 | −3.90e−05 |
| 11 | 0.9993835 | 0.9994053 | −2.18e−05 |

Acerta a 1e−4 a 2e−4, e o erro **decresce com `m`** (é a correção de ordem
seguinte da expansão assintótica das integrais).

**Independência de `r_min`:** a fórmula não contém `r_min`, e variar
`r_min = 2.0, 3.2, 5.0, 8.0` deixa `R` numérico em 0.99675, 0.99689, 0.99696,
0.99700 — convergindo para o valor da fórmula (0.99704) conforme `r_max/r_min`
cresce. Confirmado.

## A consequência física

```
1 − R(m,m+1) = 1/(2(2m+7)²) + O(1/(2m+7)⁴)
```

| m | 1 − R | 1/(2(2m+7)²) |
|---|---|---|
| 2 | 4.141e−03 | 4.132e−03 |
| 4 | 2.225e−03 | 2.222e−03 |
| 6 | 1.386e−03 | 1.385e−03 |
| 10 | 6.861e−04 | 6.859e−03 |
| 20 | 2.264e−04 | 2.263e−04 |
| 50 | 4.367e−05 | 4.367e−05 |

Concorda a **3 dígitos** em `m = 2..50`.

**Interpretação:** a resolução entre ordens adjacentes decai como `1/m²`. Ordem
superior não é só mais fraca (o #14 mediu `r_min⁴` por ordem em custo) — é
também **mais indistinguível da vizinha**, e essa indistinguibilidade é
**independente de `r_min`**. Aumentar a precisão radial não resolve: o que
separa `m` de `m+1` é puramente a estrutura dos expoentes.

**Consequência prática:** para separar `m` de `m+1` com significância `z`, é
preciso um ganho de precisão de `~2(2m+7)²` em `e`. Isso é **além** do custo
`r_min⁴` do #14. Os dois custos se multiplicam: identificar a ordem é bem mais
caro que detectar a deformação.

## Relação com o L36 do #09

O #09 já tinha medido, empiricamente, que "detectar que o modelo está errado é
barato; dizer QUAL ordem falta é caro e frágil", com margens de BIC **negativas**
em sementes individuais para Bardeen (−5.8) e Simpson-Visser (−6.4).

Este experimento **explica por quê**: as ordens adjacentes têm `R ≈ 0.999`.
A margem negativa não era ruído de Monte Carlo — era a coerência estrutural
entre ordens. O #09 achou o sintoma; o #15 dá a causa e a fórmula.

## O que é nosso

Verificado na web. Não é nosso: `e⁻⁴` (chi² não-central), `π(m)` (R² parcial),
hierarquia decrescente (arXiv:2209.10564), potência 1/4 em detecção
(arXiv:1603.08955), falta-de-ajuste em desenho ótimo (Goos et al.).

**Possivelmente nosso:**

1. **A fórmula fechada `R(m,m+1) = √(1 − 1/(2m+7)²)`.** Não encontrei esta
   expressão. Ela não depende do objeto, da massa, do spin nem de `r_min` —
   só da ordem. Se estiver certa em geral, é uma constante estrutural da
   hierarquia de deformações `1/r^m` sob peso `r^-6`.
2. **A interpretação como "indistinguibilidade independente de precisão".**
   A literatura diz que ordens superiores são menos constrangidas
   (EHT Sgr A* VI: "fatores de alguns menos rigorosos a cada ordem").
   Não encontrei ninguém notando que a razão é `1/(2(2m+7)²)` e que é
   **invariante a `r_min`** — o que significa que o limite não é experimental.

## Limites

- Só ordens **adjacentes**. Não derivei `R(m, m+k)` para `k > 1`; a fórmula
  provavelmente generaliza, mas não testei.
- Só peso `r^-6`. Se o ruído não for absoluto em `Ω`, o expoente do peso muda
  e a fórmula muda (os expoentes deixam de cancelar de forma tão limpa).
- Uma família (`span{r^{3/2}, 1}`). A forma `√(1−1/(2m+7)²)` depende de os
  expoentes do numerador somarem exatamente `2×` o do meio — isso vale para
  esta família e peso. Em outra base, o `7` seria outro número.
- A derivação usa a aproximação `≈ a^−k/k` (faixa larga). Para `r_max/r_min`
  pequeno, a correção é o resíduo de 1e−4 observado.

## Resposta direta à pergunta

Superposição quântica, não — não temos o aparato matemático e forçá-lo seria
enfeite. Mas a **estrutura linear com interferência** é o que dá o resultado:
`e²` é uma forma quadrática, e a matriz dessa forma quadrática tem uma
estrutura fechada que explica, de uma vez, por que detectar é barato e
identificar é caro.

Se há um princípio a importar da mecânica quântica, não é a superposição: é o
de que **o que não é observável não é uma amplitude pequena, é uma direção do
espaço que o seu aparelho não separa**. Aqui, as ordens altas não são
"pequenas" — são quase o mesmo vetor.
