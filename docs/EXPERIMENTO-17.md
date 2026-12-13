# Experimento #17 — A lei da identificação

**Data:** 2026-12-13. **Código:** `experimento_17_lei_identificacao.py`.
**Log:** `resultados/log_17.txt`. **JSON:** `resultados/resultado_17.json`.

> **Numeração:** `#16` pertence a outro experimento desta janela (posto ~1 da
> matriz de deformações). Este é o **#17**. Uma v1 deste experimento foi
> commitada por engano dentro do commit do #16; ela estava errada e está
> corrigida aqui.

---

## A lei

```
N_det = 2 (z_a + z_b)² / e⁴                     [detecção, lei do #09]
N_id  = 4 z_b² / (e² · u(m))                    [identificação]

N_id / N_det = [2 z_b²/(z_a+z_b)²] · e² / u(m)
             = 0.2508 · e² / u(m)

com u(m) = 1 − R²(m, m+1) → 1/(2m+7)²
```

| m | `u` medido | `1/(2m+7)²` | `u·(2m+7)²` |
|---|---|---|---|
| 2 | 7.2839e−03 | 8.2645e−03 | 0.8814 |
| 3 | 5.3452e−03 | 5.9172e−03 | 0.9033 |
| 4 | 4.0866e−03 | 4.4444e−03 | 0.9195 |
| 5 | 3.2239e−03 | 3.4602e−03 | 0.9317 |
| 6 | 2.6073e−03 | 2.7701e−03 | 0.9412 |

A forma do #15 (`u = 1/(2m+7)²`) é o **limite** de `u` medido; a razão tende a 1
conforme `m` cresce.

## A estrutura — o que é de fato nosso

A escolha entre duas ordens vizinhas **vive num espaço de dimensão 2**, mesmo
quando o problema tem milhares de pontos:

```
Δ = χ_m − χ_p = a·u·(A + ξ₁)² − b·u·ξ₂²
u = 1 − R²,  A² = e²N/a,  ξ ~ N(0, G⁻¹)
```

Verificado numericamente, sem aproximação:

| m | e² | N | `E[Δ]` medido | `e²Nu` | `sd` medido | `sd` teórico |
|---|---|---|---|---|---|---|
| 2 | 0.3 | 500 | 1.092 | 1.093 | 2.100 | 2.097 |
| 2 | 0.3 | 5000 | 10.926 | 10.926 | 6.622 | 6.613 |
| 2 | 1.0 | 5000 | 36.421 | 36.420 | 12.087 | 12.071 |
| 4 | 0.3 | 5000 | 6.130 | 6.130 | 4.960 | 4.953 |
| 4 | 1.0 | 5000 | 20.434 | 20.433 | 9.054 | 9.041 |

`E[Δ] = e²Nu` e `Var[Δ] = 4u(e²N + 1)` — batem a 3 casas. **É por isso que a
lei tem forma fechada: identificação de ordem é um problema 2×2, não um
problema N-dimensional.**

## Validação no pipeline completo (não no modelo 2×2)

No N previsto pela lei, refaz o fit base+termo e compara χ²:

| e² | m | N_id | N_det | razão | lei | poder real |
|---|---|---|---|---|---|---|
| 0.3 | 2 | 4 952 | 479 | 10.33 | 10.33 | 0.950 |
| 0.3 | 3 | 6 749 | 479 | 14.08 | 14.08 | 0.960 |
| 0.3 | 4 | 8 827 | 479 | 18.41 | 18.41 | 0.946 |
| 0.3 | 5 | 11 189 | 479 | 23.34 | 23.34 | 0.942 |
| 1.0 | 2 | 1 485 | 43 | 34.41 | 34.43 | 0.942 |
| 1.0 | 5 | 3 356 | 43 | 77.77 | 77.80 | 0.950 |
| 3.0 | 2 | 495 | 5 | 103.24 | 103.30 | 0.944 |
| 3.0 | 5 | 1 118 | 5 | 233.19 | 233.39 | 0.938 |

**Poder médio 0.949 (alvo 0.95). Razão medida/lei: desvio padrão 0.0%.**

## A consequência não óbvia

Como `N_id/N_det ∝ e²`, para **sinal fraco** as duas perguntas custam quase o mesmo:

| e² | m | N_det | N_id | razão | poder det | poder id |
|---|---|---|---|---|---|---|
| **0.03** | 2 | 47 944 | 49 528 | **1.03** | 0.92 | 0.93 |
| **0.03** | 4 | 47 944 | 88 279 | 1.84 | 0.93 | 0.95 |
| 0.10 | 2 | 4 315 | 14 858 | 3.44 | 0.93 | 0.94 |
| 0.30 | 2 | 479 | 4 952 | 10.33 | 0.92 | 0.96 |
| 1.00 | 2 | 43 | 1 485 | 34.43 | 0.80 | 0.94 |

A frase do #09 — "identificar é caro" — é um enunciado de **sinal forte**, não
uma propriedade geral. Em `e² = 0.03` identificar custa **1.03×** detectar.

## Os quatro erros da v1

Registro os erros porque eles importam mais que o resultado:

1. **`(2m+7)⁴` estava errado por um fator `(2m+7)²`.** O correto é
   `N_id/N_det ∝ e²(2m+7)²`.
2. **O Monte Carlo da v1 tinha bug de unidades.** Usei
   `e = sqrt(mean(w·d²)/mean(w))`, mas `w = 1/σ²` já está em unidades de σ.
   A divisão reduziu o sinal por ~10⁷ e inflou a amplitude injetada em ~7000×.
   O teste "validava" porque a deformação injetada era gigante. Corrigido:
   `e = sqrt(mean(w·d²))`.
3. **Limiar errado.** Usei `Δ > log N`. Mas as duas famílias (base + termo m) e
   (base + termo m+1) têm o **mesmo `k`** — os `k·ln N` do BIC **cancelam**.
   O limiar correto é `Δ > 0`.
4. **`z_a` no lugar de `z_b`.** O teste de identificação não tem hipótese nula;
   não há corte em 3σ. O fator relevante é `z_b` (poder). Isso deu o fator 2
   que separa `(2m+7)⁴` de `(2m+7)²`.

## Precedência

**Não é novo:** χ² não-central e poder (`λ = N·w²`, Cohen 1988); teste de
diferença de χ² para modelos aninhados (Bollen 1989); `w = sqrt(Δχ²/(N·Δdf))`
como tamanho de efeito (Dziak, Lanza & Tan 2014).

**Estrutural aqui:** a redução explícita a **2 dimensões** para escolha entre
ordens vizinhas de uma expansão em série, dando `N_id = 4z_b²/(e²u)` com
`u = 1−R²` medido — e a consequência de que a assimetria detectar/identificar
**depende do regime de sinal**, invertendo para `e² ≪ 1`. Não encontrei essa
forma na literatura; declaro como possivelmente nova, não como certa.

## Frase máxima honesta

> Identificar **qual** ordem de deformação falta custa `N_id = 4z_b²/(e²u(m))`
> pontos, contra `N_det = 2(z_a+z_b)²/e⁴` para apenas detectar que o modelo base
> está errado. A razão é `0.2508·e²/u(m)`: 1.03 em `e²=0.03` e 34.4 em `e²=1.0`,
> para `m=2`. A estrutura que produz a forma fechada é que a escolha entre duas
> ordens vizinhas vive num espaço de dimensão 2, com
> `Δ = a·u·(A+ξ₁)² − b·u·ξ₂²` e `u = 1−R²`. Verifiquei `E[Δ]=e²Nu` e
> `Var[Δ]=4u(e²N+1)` a 3 casas contra simulação, e que no N previsto o pipeline
> completo entrega poder **0.949** (alvo 0.95) em doze combinações de `e²` e `m`.
> Isso explica a fase 6b do #09: as margens de BIC saíram negativas porque usei
> N de detecção para uma pergunta de identificação, e a razão era **10–30×** —
> não as quatro ordens de grandeza que a v1 afirmou.

**O que NÃO está provado:**

1. Que a lei valha com amplitudes comparáveis em duas ordens. Tudo assume uma
   ordem dominante; o #09 já mostrou que a exponencial quebra a previsão de `e`
   (razão 0.634).
2. Que `u(m)` seja independente do desenho em todos os regimes. Medi variação de
   até 25% em `q`, o que muda o coeficiente mas não a potência de `e²`.
3. Que a redução a 2 dimensões sobreviva a ruído correlacionado — o #10 mostrou
   que `s²` do OLS mente nesse regime.
4. Nada sobre a natureza. Os dados são gerados por nós; isto mede o custo do
   nosso instrumento.
