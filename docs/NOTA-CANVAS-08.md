# Eureka #08 — A reta até o ISCO, e o limite do detector

## Positivo: a forma exata não degrada perto do ISCO

`r_ISCO(a=0.8) = 4.359966` (M=1.5).

| faixa de r | a recuperado | resíduo |
|---|---|---|
| 4.58–150 | +0.8000000000 | 1.35e−14 |
| 6.54–150 | +0.8000000000 | 4.30e−15 |
| 20.00–150 | +0.8000000000 | 8.46e−16 |

`1/Ω = r^{3/2}/√M + a` continua **reta exata até 5% do ISCO**. A alavanca que
faltava existe — e o spin sai do intercepto nessa faixa inteira.

## Kerr-Newman: métrica real, não deformação ad-hoc

A comissão (gemini) pediu: *"teste contra métrica modificada com ação bem
definida, não deformação ad-hoc"*. Feito.

| Q | a_rec | resíduo |
|---|---|---|
| 0.00 | +0.8000000000 | **1.19e−14** |
| 0.05 | +0.8025486536 | 1.17e−04 |
| 0.10 | +0.8101974670 | 4.69e−04 |
| 0.20 | +0.8408356055 | 1.87e−03 |
| 0.60 | +1.1719999371 | 1.62e−02 |

Quebra monotônica em Q. E `a_rec` se desvia junto — a carga **se disfarça de
spin**, que é fisicamente correto e não um artefato numérico.

## Negativo: o detector de Q não serve

Sem ruído o sinal é gigante (RSS de 1.09e−24 para 6.30e−05). Contra ruído:

| σ_abs | ε_rel em Ω | Q=.05 | Q=.1 | Q=.2 |
|---|---|---|---|---|
| 1e−9 | 3.3e−8 | **80%** | 100% | 100% |
| 1e−8 | 3.3e−7 | 0% | 1% | 100% |
| ≥1e−7 | ≥3.3e−6 | 0% | 0% | 0% |

**Precisa de precisão relativa de 3e−8 em Ω.** Não existe em telemetria real.

Razão física: `1/Ω` é dominado por `r^{3/2}/√M`; a carga entra em
`O(r^{−3})–O(r^{−4})`. Ordens de grandeza abaixo.

**O teste funciona e não serve.** Vale como demonstração de que a reta é
exata, não como detector de carga.

## Três erros meus (todos pegos pelo mesmo portão)

| tentativa | erro | sintoma |
|---|---|---|
| 1 | `g_tt` polar num problema equatorial | desvio 6.5e−2 |
| 2 | `g_tφ = −a(2Mr−Q²)/r` (é `/r²`) | **a_rec = −0.0116** |
| 3 | correto | 3.6e−16 vs Kerr |

O erro 2 produziu spin negativo onde a verdade era +0.8. Foi pego porque eu
conferia `Q=0` contra a forma fechada de Kerr **antes** de olhar resultado.

Sem esse portão, a conclusão seria "a linearização quebra perto do ISCO" — e a
causa seria um dígito.

**Regra: todo código de métrica reproduz um caso conhecido a ≤1e−12 antes de
gerar um único número.**

## Um bug que quase virou resultado

Primeira rodada do detector: poder 0–2% em Q=0.05. Parecia "o teste não
funciona" — a conclusão esperada.

Causa: `limiar` era um dict por faixa de r, **reescrito dentro do loop de σ**.
A função de poder lia o último valor (σ=1e−5, o maior), critério frouxo.

Corrigido, o poder em σ=1e−9 subiu para **80%**. A conclusão final sobreviveu
(o teste segue inutilizável), mas por um fator de **1e8 de precisão**, não por
um bug.

Bug que empurra o resultado na direção da sua hipótese é o mais perigoso.

## Onde a detecção de deformação está

- `sd(γ)` caiu de 13.4 para **3.73** com a faixa do ISCO (3.6× melhor).
- **Ainda grande demais.** `γ` não é identificável.
- O teste de deformação segue aberto, agora com o motivo quantificado.

## Limites

Órbita circular equatorial. Excentricidade, inclinação e precessão nodal não
foram testadas. `r` assumido observável (invariância de escala do #07 vale só
para erro multiplicativo). Tudo sintético, ruído branco gaussiano.
