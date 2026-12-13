# Experimento #03 — A assinatura angular quebra a degenerescência

**Status:** medido, reprodutível, com um viés conhecido e explicado.
**Data:** 2026-12-13. **Código:** `experimento_03_angular.py`. **Dados:** `resultados/resultado_03.json`.

---

## Por que este experimento existe

O #02 provou duas coisas desconfortáveis:

1. `dτ/dt` de um observador estático é **exatamente cego ao sinal** do spin (a=+0.8 e a=−0.8 dão telemetria idêntica, diferença 0.0).
2. A leitura do **módulo** também não é específica: um termo `u³`, um `u⁴`, um newtoniano `1−1.5/r` e um `1/r²` direto — todos fora da família correta — foram lidos como `α` entre 0.25 e 0.54. Qualquer curvatura de segunda ordem vira "α".

A conclusão do #02 não foi "o método falhou". Foi: **um ângulo só não tem informação suficiente para etiquetar a origem da curvatura.**

Dois consultores IAS independentes (deepseek-v4-pro e gemini-3.8-flash), sem se verem, convergiram no mesmo mecanismo: a degenerescência não se quebra em `r`, quebra-se em **θ**.

---

## O mecanismo

Em Kerr (Boyer-Lindquist), o termo de spin em `g_tt` é

```
Σ = r² + a² cos²θ   →   g_tt = −(1 − 2Mr/Σ)
```

Expandindo `y² = 1 − 2Mr/(r² + A_a)` com `A_a = a² cos²θ`:

```
y² = 1 − 2M/r + 2M·A_a/r³ − 2M·A_a²/r⁵ + ...
                  └──────┬──────┘
                    α(θ) = r_s a² cos²θ
```

O coeficiente de segunda ordem carrega **cos²θ**. Uma curvatura escalar (as alternativas do #02) carrega uma **constante**. As duas hipóteses fazem predições diferentes sobre a mesma medição — isso é falsificação, não ajuste.

| θ | cos²θ | α predito por Kerr (a=0.8) | α predito por escalar |
|---|---|---|---|
| 0° | 1.000 | +1.920 | +c |
| 40° | 0.587 | +1.127 | +c |
| 80° | 0.030 | +0.058 | +c |

---

## Resultado 1 — Kerr é reconhecido como Kerr

Dados gerados com Kerr, a=0.8, σ=0.0015, 120 pontos por ângulo, 5 ângulos:

| θ | cos²θ | α medido | ±σ | previsão Kerr |
|---|---|---|---|---|
| 0° | 1.0000 | +1.82198 | 0.01158 | +1.92000 |
| 25° | 0.8214 | +1.50372 | 0.01055 | +1.57708 |
| 40° | 0.5868 | +1.09181 | 0.01183 | +1.12670 |
| 60° | 0.2500 | +0.46480 | 0.00911 | +0.48000 |
| 80° | 0.0302 | +0.04712 | 0.00751 | +0.05790 |

Ajuste das hipóteses (1 parâmetro cada, comparação justa por AIC):

```
H_escalar (α = c)        chi2 = 24211.66   AIC = 24213.66
H_Kerr     (α = K cos²θ) chi2 =     4.49   AIC =     6.49
                                    ΔAIC = 24207 a favor de KERR
```

`a` recuperado: **0.7815 ± 0.0016**.

---

## Resultado 2 — controle negativo adversarial

Este é o teste que decide se o método presta. Gero dados com uma curvatura **escalar pura** (α constante, sem θ), calibrada para dar **o mesmo α que Kerr a 40°**:

```
amplitude = 1.12670 em TODOS os ângulos
```

Um teste de ângulo único não distingue os dois casos — é exatamente o #02.

| θ | α medido |
|---|---|
| 0° | +1.13456 |
| 25° | +1.12648 |
| 40° | +1.13011 |
| 60° | +1.11929 |
| 80° | +1.11210 |

```
H_escalar  chi2 =     2.86   AIC =     4.86
H_Kerr      chi2 = 17214.86   AIC = 17216.86
                            ΔAIC = 17212 a favor de ESCALAR
```

**Classificado corretamente como escalar.** O método não responde "Kerr" por default.

## Resultado 3 — nulo

Schwarzschild puro: α médio = −0.00232, classificado como escalar com c≈0. Correto.

---

## Reprodutibilidade e o viés que encontramos

10 seeds independentes:

```
seed   a_rec    sd_a   desvio   ΔAIC_Kerr  vencedor
   0  0.7818  0.0017     10.5       22647  KERR
   1  0.7811  0.0016     12.2       22269  KERR
   2  0.7791  0.0018     11.9       21929  KERR
   3  0.7821  0.0018     10.1       20594  KERR
   4  0.7846  0.0017      9.0       22555  KERR
   5  0.7804  0.0017     11.8       21414  KERR
   6  0.7839  0.0018      9.2       21591  KERR
   7  0.7776  0.0016     14.4       25508  KERR
   8  0.7800  0.0018     11.0       19953  KERR
   9  0.7806  0.0018     11.0       20002  KERR
```

**10 de 10 escolhem KERR**, ΔAIC mínimo 19953. Reprodutível.

Mas há dois problemas que não podemos esconder:

- **Viés sistemático:** média 0.7811 contra verdade 0.8 → **−0.0189 (−2.4%)**.
- **Barras de erro subestimadas:** dispersão real entre seeds 0.0021, mas a barra declarada é ~0.0017 — 8× menor que o desvio aparente de 0.019. Reportar `±0.0016` seria mentira; a incerteza real é a dispersão entre seeds.

### Diagnóstico do viés — fechado

Duas hipóteses testadas:

| hipótese | teste | resultado |
|---|---|---|
| truncamento (termo `−2Ma⁴/r⁵` ignorado) | ajustar dados SEM esse termo | **a = 0.8008 (+0.0008)** — viés desaparece |
| ângulo de 80° poluindo | usar só 0°/25°/40° | 0.7813 — idêntico, **não é isso** |

**O viés é truncamento puro.** Ajustar Kerr exato com modelo truncado em `1/r³` desloca `a` em −2.4%; ajustar dados igualmente truncados recupera 0.8008. A conversão `α = r_s a² = 2M a²` está exata (razão 1.000000), não é a fonte.

**Regra:** quando o modelo ajustado e a física geradora têm truncamentos diferentes, o parâmetro recuperado carrega um viés de truncamento. Medir com o mesmo truncamento nos dois lados, ou incluir o termo seguinte.

---

## O que este experimento prova, e o que não prova

**Prova:** a assinatura angular `cos²θ` separa Kerr de uma curvatura escalar degenerada com ΔAIC ~2×10⁴, e o controle negativo confirma que o teste discrimina nas duas direções. A degenerescência do #02 era um problema de **desenho de observável**, não de algoritmo.

**Não prova:** nada sobre a natureza de um objeto real. Os dados continuam sintéticos e nós injetamos Kerr. É circular por construção, como o #02. O que medimos é o **poder discriminante do desenho experimental** — mais forte que o do #02 (que era nulo fora do equador), mas ainda um poder, não uma descoberta.

**Continua cego ao sinal** se o observável for `dτ/dt` apenas. Para o sinal, é preciso `g_tφ` (arrasto de referenciais), que é `O(a¹)` e máximo no equador — o oposto do que `g_tt` oferece.
