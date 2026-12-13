# Experimento #11 — O que é α, e de quem é o custo

**Data:** 2026-12-13. **Status:** medido. Corrige a genealogia de #04/#09.
**Código:** `experimento_11_alpha_interpretacao.py`. **Log:** `resultados/log_11.txt`.
**JSON:** `resultados/resultado_11.json`.

---

## Parte A — O erro de família que se propagou por dois experimentos

O laboratório publicou "α" em três experimentos. Nunca disse qual grandeza física
ele é. Ao ir verificar, encontrei que **dois deles medem coisas diferentes**:

| arquivo | família | termo |
|---|---|---|
| `experimento_02_alpha.py` | `1 − r_s/r + α·(r_s/r)²` | `α·r_s²/r²` |
| `experimento_04` (e o #09) | `1 − r_s/r + α/r³` | `α/r³` |

O `experimento_04_falsos_positivos.py`, linha 61, documenta a segunda como
*"Família do #02: y² = 1 − rs/r + α/r³"*. **Isso é falso.** São termos com
dimensões diferentes:

```
α/r³ = α₀₂·r_s²/r²   ⟹   α = α₀₂ · r_s² · r
```

O coeficiente de `1/r³` tem dimensão de comprimento ao cubo e **depende do `r` em
que se ajusta**. Não é adimensional, não é carga, e não é a mesma grandeza do #02.
Consequência: todo número de detecção medido no #04 e no #09 em `1/r³` descreve um
problema estatístico **distinto** do #02. Comparar taxas entre eles é comparar
duas perguntas.

Há um teste de regressão na parte C que falha se alguém reintroduzir o rótulo:
`max|f_{1/r²}(0.06) − f_{1/r³}(0.06)| = 0.0509` — não são a mesma função.

## Parte A — O que α é, de fato, na base do #02

```
Reissner-Nordström:  f = 1 − r_s/r + Q²/r²
Identificando:       Q² = α·r_s²   ⟹   Q = √α · r_s
```

**α é o quadrado da razão carga/massa**: em `G=c=1`, `α = (Q/M)²/4`. Não é "uma
deformação" — é carga elétrica ao quadrado.

Para o α selado do #02 (`0.06185823479810308`) com `r_s = 3` km:

| grandeza | valor |
|---|---|
| `Q²` | 0.556724 km² |
| `Q` | 0.746139 km |
| `Q/M` | 0.497426 |

### Onde deixa de ser realidade: `α = 1/4`

```
r± = (r_s/2)(1 ± √(1−4α))
```

| α | r₊ (km) | r₋ (km) | regime |
|---|---|---|---|
| −0.0345 | 3.1002 | −0.1002 | 1 horizonte, r₊ > r_s — **Q²<0, não é RN** |
| −0.0300 | 3.0875 | −0.0875 | idem (limite do prior do #02) |
| 0.0000 | 3.0000 | 0.0000 | Schwarzschild |
| **0.0619** | **2.8013** | 0.1987 | 2 horizontes (RN não-extremo) |
| 0.2000 | 2.1708 | 0.8292 | 2 horizontes |
| **0.2500** | **1.5000** | **1.5000** | **EXTREMAL** |
| 0.3000 | — | — | **sem horizonte: singularidade nua** |

O limite de validade é **α = 1/4**. Acima disso o objeto deixa de ser buraco negro.

### O prior do #02 estava certo

`U(−0.03, +0.12)` corresponde a `r₊ ≥ 3.0875` km, isto é, ao horizonte **fora** da
janela de validação `[3.1, 60]`. Confere: `α = −0.0345 → r₊ = 3.1002` km.
O prior não era arbitrário — era a condição de o horizonte não invadir a amostra.
Isso o #02 acertou e este experimento confirma.

## Parte B — O custo não é da geometria: é da geometria × base

O #09 publicou "Simpson–Visser exige 1.8×10⁶ pontos" como se fosse propriedade da
geometria. Varri cinco bases, medindo `e` sem ruído (N=20000, `r ∈ [3.05, 60]`):

| física | 1/r² | 1/r³ | 1/r²,1/r⁴ | 1/r³,1/r⁵ | 1/r²,1/r³ |
|---|---|---|---|---|---|
| Hayward | 0.8091 | 0.3288 | 0.0131 | 0.0419 | 0.0896 |
| Bardeen | 1.3216 | 0.2942 | 0.2776 | 0.0089 | 0.1084 |
| Simpson–Visser | 0.5496 | 0.0703 | 0.0951 | 0.0015 | 0.0259 |
| Exponencial | 0.1872 | 1.6089 | 0.0273 | 0.6386 | 0.0030 |

E o `N95 = 2((z_a+z_b)/e²)²` correspondente — a coluna que importa:

| física | 1/r² | 1/r³ | 1/r²,1/r⁴ | 1/r³,1/r⁵ | 1/r²,1/r³ |
|---|---|---|---|---|---|
| Hayward | 101 | 3 690 | 1.48e9 | 1.40e7 | 6.71e5 |
| **Bardeen** | **14** | 5 758 | 7 271 | 6.94e9 | 3.12e5 |
| Simpson–Visser | 473 | **1.77e6** | 5.28e18 | 9.58e7 | 9.58e7 |
| **Exponencial** | **35 130** | **6** | 7.75e7 | 259 | 5.62e11 |

### A inversão, explicitamente

| física | base 1/r² | base 1/r³ |
|---|---|---|
| Bardeen | **a mais fácil**: e=1.32, N=14 | 3ª de 4: e=0.29, N=5 758 |
| Exponencial | **a mais difícil**: e=0.19, N=35 130 | **a mais fácil**: e=1.61, N=6 |
| Simpson–Visser | 3ª de 4: N=473 | **a mais difícil**: N=1.77e6 |

Conclusão medida: **"qual geometria é difícil" não é propriedade da geometria. É da
geometria × base.** O #09 estava correto na base dele (`1/r³`) e errado ao tratar o
número como fato sobre o objeto. Em `1/r²`, a geometria mais difícil não é
Simpson–Visser, é a **exponencial** — e por um fator de 74.

## Frase máxima honesta

> Na base `1/r²` que o #02 de fato usou, α = (Q/M)²/4 — o quadrado da razão
> carga/massa em Reissner–Nordström, com Q = 0.7461 km para o α selado — e o
> limite de validade é α = 1/4 (horizonte extremo). O #04 e o #09 mediram um
> coeficiente de `1/r³` e o chamaram de "a família do #02"; são grandezas de
> dimensões diferentes (α_{1/r³} = α₀₂·r_s²·r), e os números daqueles dois
> experimentos descrevem um problema estatístico distinto. Medido: o custo de
> informação não é propriedade da geometria, é da geometria × base — com `1/r²`,
> Hayward/Bardeen/Simpson–Visser custam 101/14/473 pontos e a Exponencial 35 130;
> com `1/r³` a ordem inverte e a Exponencial passa a custar 6 enquanto
> Simpson–Visser vira 1.77×10⁶.

**O que NÃO está provado:**

1. Que alguma dessas bases seja a fisicamente correta para uma métrica qualquer.
   Todas são aproximadores de Laurent. E **escolher a base que minimiza `e²` é uma
   forma de sobreajuste de base que eu não quantifiquei aqui** — é o próximo furo
   da técnica do #09, e eu o declaro em vez de escondê-lo.
2. Que a interpretação de α como carga sobreviva a correções de ordem superior.
   Na base `1/r³` ele **não** é carga, e nada garante que a expansão de uma
   geometria exótica em `1/r²` preserve o significado de Q.
3. Nada sobre a natureza. Os dados são gerados por nós. O que se mediu foi a
   consistência interna do nosso vocabulário e do nosso custo, não uma propriedade
   do espaço-tempo.
