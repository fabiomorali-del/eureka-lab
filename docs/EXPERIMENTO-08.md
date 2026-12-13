# Experimento #08 — A linha de base exata até o ISCO, e o limite do detector

**Data:** 2026-12-13. **Status:** concluído. Um resultado forte, um negativo claro.

---

## O que foi testado

Duas fraquezas que o #07 deixou em aberto:

1. `γ` (termo de deformação) tinha `sd = 7.8` com σ=1e−6 — fracamente
   identificável na faixa `r = 6..150`.
2. O controle de deformação era **ad-hoc** (mexia no denominador de Ω). O
   parecer `gemini-3.8-flash` foi direto: *"teste contra uma métrica modificada
   com ação bem definida (ex.: Kerr-Newman ou EdGB), não uma deformação ad-hoc"*.

Atacar as duas exige uma métrica real. Kerr-Newman é solução exata de
Einstein-Maxwell, tem ação bem definida, e com `Q ≠ 0` não é Kerr.

## Erros que cometi no caminho (e como caíram)

Três tentativas antes de acertar as componentes. Todas registradas porque o
diagnóstico importa:

| tentativa | erro | sintoma |
|---|---|---|
| 1 | usei `g_tt` **polar** (`Σ = r²+a²`) num problema equatorial (`Σ = r²`) | desvio 6.5e−2 vs forma fechada |
| 2 | `g_tφ = −a(2Mr−Q²)/r` — potência errada | desvio 1.3e−1; `a_rec` saiu **negativo** |
| 3 | `g_tφ = −a(2Mr−Q²)/r²` | **3.6e−16** vs Kerr. Correto |

O erro 3→2 só foi visto porque eu conferi `Q=0` contra a forma fechada de Kerr
**antes** de olhar qualquer resultado. Sem esse portão eu teria reportado
"a linearização quebra perto do ISCO" a partir de um bug de digitação.

**Regra operacional:** todo código de métrica tem que reproduzir um caso
conhecido a ≤1e−12 antes de gerar um único número de resultado.

## Resultado 1 — a reta é exata até 5% do ISCO

`r_ISCO(a=0.8) = 4.359966` para `M = 1.5`.

| faixa de r | a recuperado | resíduo relativo |
|---|---|---|
| 4.58–150 | +0.8000000000 | 1.35e−14 |
| 6.54–150 | +0.8000000000 | 4.30e−15 |
| 8.00–150 | +0.8000000000 | 1.42e−15 |
| 20.00–150 | +0.8000000000 | 8.46e−16 |

A forma `1/Ω = r^{3/2}/√M + a` **não degrada perto do ISCO**. Isso era o que
faltava para dar alavanca ao termo de deformação.

E a alavanca funciona, parcialmente:

| faixa | sd(γ) |
|---|---|
| 4.58–150 | **3.73** |
| 6.54–150 | 8.19 |
| 8.72–150 | 12.77 |
| 8.00–150 | 13.44 |

`sd(γ)` cai 3.6× usando a faixa do ISCO. Mas **3.73 continua grande demais** —
`γ` segue não identificável. O teste de deformação por `γ` não sai do papel.

## Resultado 2 — Kerr-Newman quebra a reta, limpo e monotônico

| Q | a_rec | resíduo relativo |
|---|---|---|
| 0.00 | +0.8000000000 | **1.19e−14** |
| 0.05 | +0.8025486536 | 1.17e−04 |
| 0.10 | +0.8101974670 | 4.69e−04 |
| 0.20 | +0.8408356055 | 1.87e−03 |
| 0.40 | +0.9640804583 | 7.37e−03 |
| 0.60 | +1.1719999371 | 1.62e−02 |

O resíduo cresce monotonicamente, e `a_rec` se desvia junto — o que é correto:
a carga se disfarça de spin. **Isto é um teste de identidade de modelo contra
uma métrica com ação bem definida**, exatamente o que a comissão pediu.

## Resultado 3 (negativo) — o detector de Q não é utilizável

Sem ruído o sinal é enorme: `RSS` vai de 1.09e−24 (Kerr) a 6.30e−05 (Q=0.05),
um fator de 5.8e19. Parece um detector perfeito.

Contra o ruído, morre:

| σ_abs | ε_rel em Ω | limiar | Q=.02 | Q=.05 | Q=.1 | Q=.2 |
|---|---|---|---|---|---|---|
| 1e−9 | 3.3e−8 | 8.26e−05 | 0% | **80%** | 100% | 100% |
| 1e−8 | 3.3e−7 | 8.26e−03 | 0% | 0% | 1% | 100% |
| 1e−7 | 3.3e−6 | 8.26e−01 | 0% | 0% | 0% | 0% |
| 1e−6 | 3.3e−5 | 8.31e+01 | 0% | 0% | 0% | 0% |

**Precisa de precisão relativa de ~3e−8 em Ω para ver Q = 0.05.** Nenhuma
telemetria real chega perto disso.

A razão física: `1/Ω` é dominado por `r^{3/2}/√M`. A carga entra em
`O(r^{−3})–O(r^{−4})`, ordens de grandeza abaixo.

**Conclusão: o teste funciona e não serve.** É útil como demonstração de que a
reta é exata, não como detector de carga elétrica.

## Um bug meu que quase virou resultado

Na primeira rodada do detector, o poder saiu 0–2% em Q=0.05 — inclusive com
δ ruído pequeno, o que contradizia o sinal enorme visto sem ruído.

Causa: `limiar` era um dicionário indexado só pela faixa de `r` e era
**reescrito dentro do loop de σ**. A função `detecta` lia o último valor
escrito (o de σ=1e−5, o maior), com critério absurdamente frouxo.

O poder 0% era artefato. Corrigido calibrando o limiar dentro de cada σ, o
poder em σ=1e−9 subiu para 80% (Q=0.05). **A conclusão final não mudou** — o
teste continua inutilizável — mas por um fator de 1e8 de precisão, não por um
bug.

## O que fica

**Positivo, e sólido:**
- `1/Ω` contra `r^{3/2}` é uma reta exata de 5% do ISCO até 150 (resíduo 1.4e−14).
- O spin sai do intercepto nessa faixa inteira, sem série.
- Kerr-Newman quebra a reta de forma monotônica em Q — teste de identidade real.

**Negativo, e medido:**
- `γ` não é identificável nem com alavanca do ISCO (`sd = 3.73`).
- O detector de Q exigiria ε_rel ~ 3e−8, que não existe.
- A detecção de deformação **continua aberta**, agora com o motivo quantificado.

## Limites

- Órbita circular equatorial. Excentricidade, inclinação e precessão nodal não
  foram testadas — e a forma exata não as cobre.
- `r` é assumido observável. A invariância de escala do #07 vale para erro
  multiplicativo; erro aditivo destrói.
- Kerr-Newman tem `Q` real e `a` real; a degenerescência `Q↔a` vista em
  `a_rec` crescente é real, não numérica.
- Tudo sintético, ruído branco gaussiano.
