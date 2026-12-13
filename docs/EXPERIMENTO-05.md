# Experimento #05 — O teste que o #04 não fez: extrapolação

**Status:** medido. O teste proposto pelo painel IAS **não salva** o pipeline.
**Data:** 2026-12-13. **Código:** `experimento_05_extrapolacao.py`.

---

## Por que este experimento existe

O #04 mediu 75–100% de falso positivo usando `χ²_red`. O parecer do painel IAS
apontou o defeito exato:

> *"O `χ²_red` é um teste de **qualidade de ajuste**, não de **seleção de
> modelo**; ele não pune a flexibilidade nem pergunta 'qual geometria?'. Mecanismo
> concreto para separar: … validação cruzada por extrapolação em r — treinar no
> intervalo interno e prever fora dele, onde o truncamento de Laurent explode e a
> geometria verdadeira não."*

É um argumento estruturalmente correto: a família é um truncamento de série, e
truncamento deveria explodir fora da janela. Testei.

## Protocolo

- **Treino:** `r = linspace(8, 20, 80)` — a sonda só vê a faixa intermediária.
- **Previsão perto:** `r = linspace(3.1, 7, 60)` — extrapolação para dentro.
- **Previsão longe:** `r = linspace(25, 60, 60)` — extrapolação para fora.
- Erro reportado em unidades de σ (σ = 0.0015).

---

## Resultado — família de 2 parâmetros

| física | dentro | **perto (r<8)** | longe (r>20) | fator vs controle |
|---|---|---|---|---|
| Hayward (regular BH) | 0.1σ | 5.0σ | 0.1σ | ×1.1 — não separa |
| Bardeen (núcleo de vácuo) | 0.1σ | 3.4σ | 0.1σ | ×0.8 — não separa |
| Simpson–Visser (bounce) | 0.1σ | 3.7σ | 0.1σ | ×0.8 — não separa |
| Exponencial | 0.1σ | 22.4σ | 0.3σ | **×5.2 — SEPARA** |
| **Schwarzschild (controle)** | 0.1σ | **4.3σ** | 0.1σ | referência |

**1 de 4 separadas.** E o problema maior: o **controle correto também extrapola
4.3σ**. Um teste que condena o modelo certo não serve de critério.

## Resultado — família de 3 parâmetros

| física | dentro | **perto (r<8)** | longe (r>20) | fator vs controle |
|---|---|---|---|---|
| Hayward | 0.1σ | 54.2σ | 0.1σ | ×1.0 |
| Bardeen | 0.1σ | 51.6σ | 0.1σ | ×0.9 |
| Simpson–Visser | 0.1σ | 53.5σ | 0.1σ | ×1.0 |
| Exponencial | 0.1σ | 76.9σ | 0.2σ | ×1.4 |
| **Schwarzschild (controle)** | 0.1σ | **54.4σ** | 0.1σ | referência |

**0 de 4 separadas** — e agora o controle erra 54σ.

---

## O achado, que é mais importante que o resultado negativo

**O `β/r⁵` destrói a extrapolação do próprio modelo correto** (4.3σ → 54.4σ).
Um termo a mais absorve o ruído na janela de treino e depois inventa estrutura
onde não há dado.

Isso inverte a intuição usual de que "mais flexibilidade = melhor ajuste". Aqui:
mais flexibilidade = pior física. O modelo com **menos** parâmetros extrapola 12×
melhor, mesmo sendo o mesmo Schwarzschild verdadeiro nos dois casos.

**A família é um aproximador universal no intervalo, e nenhuma validação radial
separa as geometrias.** O que separa continua sendo só a mudança de classe
funcional — a exponencial (22.4σ, ×5.2), e apenas com a família de 2 parâmetros.

## O que o teste de extrapolação ensinou

Ele não serve para selecionar geometria, mas serve para **detectar
sobre-parametrização**. Se sua família extrapola pior que o ruído justifica,
você tem termos demais — e o critério é comparar o erro de extrapolação contra o
erro de um modelo mais restrito, não contra zero.

**Regra operacional:** treine numa janela, preveja fora dela, e use o erro de
extrapolação para **escolher o número de termos**, não para escolher a física.

## Ressalva honesta sobre o próprio teste

O controle Schwarzschild extrapolar 4.3σ (e 54.4σ) é em parte esperado: com 80
pontos em [8,20] e σ=0.0015, o ajuste de `r_s` tem incerteza que se amplifica
para fora da janela. Isso não é falha do teste — é a variância de extrapolação
sendo honesta. O que importa é que a física exótica **não erra mais** que o
controle, exceto a exponencial.

## A frase honesta

> Validar por extrapolação não separa geometrias que compartilham a mesma classe
> funcional: Hayward, Bardeen e Simpson–Visser erram tanto quanto o Schwarzschild
> verdadeiro. E acrescentar um termo em `1/r⁵` degrada a extrapolação do modelo
> correto de 4.3σ para 54.4σ. A flexibilidade compra ajuste às custas da física.
