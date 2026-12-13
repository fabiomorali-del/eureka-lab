# Experimento #13 — A lei de projeção: o que decide se uma física nova é visível

**Data:** 2026-12-13. **Código:** `experimento_13_lei_projecao.py`.
**JSON:** `resultados/resultado_13.json`. **Log:** `resultados/log_13.txt`.

> Numeração: #11 e #12 pertencem a outros experimentos desta janela
> (`alpha_interpretacao`, `teto_guardiao`). Este é o #13.

---

## O que eu achei que tinha encontrado (e era errado)

O #07 reportou `sd(gamma) = 7.8` com ruído 1e−6 e poder de detecção **0.0%** em
eps=1e−5 e 1e−4. A L28 chamou isso de "fraca identificabilidade" e não
quantificou.

Minha hipótese: o #07 teria inflado o poder por **viés de Jensen**. Ele ajusta
em `u = 1/Ω`, mas o ruído é aditivo em Ω:

```
E[1/(Ω+ε)] − 1/Ω = ε²/Ω³ + O(ε⁴)
```

Esse viés cresce como `r⁴·⁵` e **imita** uma deformação `A/r²`.

**Fui checar `resultado_07.json`: o #07 reportou poder 0.0%.** Não inflou nada.
E o viés medido é **4.2 contra `sd = 57.7`** — 7% da variância. O #07 disse a
verdade; minha hipótese estava errada.

Registro honesto: eu ia publicar um experimento inteiro em cima de uma
hipótese não checada. O que salvou foi ler o JSON do #07 antes.

## A causa real: projeção, não viés

Toda deformação `δu = A/r^m` precisa sobreviver à projeção fora do espaço do
modelo:

```
π(m) = ‖M_w (1/r^m)‖ / ‖1/r^m‖_w ,    M_w = I − X(X'WX)⁻¹X'W
```

| m | π sem peso | π com o peso correto |
|---|---|---|
| 2 | 0.811 | **0.149** |
| 3 | 0.877 | 0.219 |
| 4 | 0.909 | 0.281 |
| 6 | 0.940 | 0.383 |
| 8 | 0.955 | 0.461 |

Sem peso a deformação sobrevive quase inteira. **Com o peso correto, π(2) cai
para 0.149 — a projeção devolve 85% do sinal.** A informação existe; o
funcional a descarta.

Por quê: o peso `1/σ_u² ∝ Ω⁴ ∝ r⁻⁶` concentra tudo em `r` pequeno, e lá
`1/r²` é quase paralelo a `r^{3/2}`. O ajuste absorve a deformação em `(α, β)`
e não sobra resíduo.

## A lei

```
e(m) ≈ (A/σ_eff) · π(m) · r_eff^{−(m−3/2)}
```

Expoente medido: **−1.075**. Isso implica `r_eff = e^{1.075} = 2.93`, contra
`r_min = 3.20` — **9% de erro**. O geométrico seria 25.3 (fora por 9×).

**A escala da hierarquia é o horizonte da amostragem, não o raio típico.**
Cada ordem em `1/r^m` custa `r_min` por ordem.

## Existe um `r_max` ótimo — e não é "o mais longe possível"

Densidade fixa (`t⁶`), variando só o teto da faixa:

| r_max | e(m=2) | ganho vs 200 |
|---|---|---|
| 4.5 | 4.14 | 0.37× |
| 10 | 12.32 | 1.11× |
| **20** | **13.20** | **1.19×** |
| 50 | 12.44 | 1.12× |
| 200 | 11.07 | 1.00× |
| 800 | 9.85 | 0.89× |

**Ótimo em r_max ≈ 20.** Abaixo, falta cauda e a deformação degenera com `α`.
Acima, os pontos extras têm peso `∝ r⁻⁶` e só **diluem** `e`. Reportar até 800
é 11% pior que até 20, e 30% pior que o ótimo.

Isso contraria "mais faixa é melhor", que o #04, #05, #07 e #09 todos assumiram.

## Três erros meus neste experimento

1. **Hipótese de viés de Jensen** — plausível, testável, e falsa. Custo: um
   experimento de rascunho. Pego ao ler `resultado_07.json`.
2. **Pesos invertidos.** Escrevi `pesos(r) = u**4`, mas `u = 1/Ω`, logo
   `Ω⁴ = u⁻⁴`. O peso ficou ao contrário — concentrava em `r` grande, o mais
   ruidoso. A previsão "concentrar aumenta `e`" veio **0.40×** (falsificada).
   Corrigido, virou 1.12×. O bug está preservado no docstring de `pesos()`.
3. **Confundi densidade com faixa.** Testei "100% em [3.2, 4.5]" → 0.56× e
   concluí que a previsão era falsa. Errado: truncar a faixa destrói a
   identificabilidade; adensar mantendo a cauda melhora. São coisas diferentes
   e eu as tinha juntado num só teste.

Cada um foi pego por um teste escrito para verificar a afirmação — não por
revisão.

## O que é novo e o que é clássico (verificado na web)

**Já existe, e eu redescobri:**

- **Estatística de detecção.** `E[χ²_red] = 1 + e²` é a chi-quadrado
  **não-central** com `λ = N·e²`; poder `N ∝ e⁻⁴`. Padrão em detecção de
  sinais e em *spoofing* GNSS (Konovaltsev et al., DLR). É o L34, e **não é
  nosso**.
- **π(m) é projeção de resíduos.** `M = I − X(X'X)⁻¹X'`; `π(m) = √(R²)` é o
  **coeficiente de determinação parcial** entre `1/r^m` e o modelo. Clássico.
- **Hierarquia em ordens.** A literatura de BN já sabe que modificações
  `∝ (r_H/r)^k` produzem correções menores conforme `k` cresce
  (arXiv:2209.10564) e que ordens superiores afetam a sombra mais fracamente
  (EHT Sgr A* VI). O **fato** é conhecido.
- **Desenho para falta de ajuste.** Existe *lack-of-fit optimal design*
  (Goos et al., GD-optimality; DP-optimality) que formaliza exatamente esta
  pergunta. É o objetivo do #13.

**O que não encontrei na busca, e que pode ser nosso:**

1. **A taxa quantitativa `r_min` por ordem, e não `r_H`.** A literatura diz
   "decai com k". Eu medi **como**: `e(m) ∝ r_min^{−(m−3/2)}`, com
   `r_eff = 2.93 ≈ r_min = 3.20` (9% de erro). Se confirmado, `r_min` — uma
   escolha do **observador** — controla a hierarquia, não `r_H`. Falsificável,
   com consequência prática em planejamento de observação.
2. **O `r_max` ótimo finito.** Não vi ninguém reportar que estender a faixa
   *piora* a detectabilidade. É consequência direta do peso `∝ r⁻⁶`, mas o
   ótimo em ≈20 é concreto e contraria a prática usual.
3. **O colapso `π(2): 0.81 → 0.149`** ao entrar o peso correto. A literatura
   faz o ajuste; não vi o fator de projeção reportado como diagnóstico
   separado. Transforma "a família não detecta" num número.

**Nenhum desses três é lei da física.** São leis sobre o **método**.

## O que este experimento não prova

- Que exista física nova. Prova quanto custa **ver** uma.
- Que `r_eff = r_min` seja universal. Uma família, uma faixa, uma métrica.
- Que a lei valha fora do regime assintótico (para `m` grande há poucos pontos).
- Nada sobre ruído correlacionado — o #10 mostrou que aí a barra inteira muda.

## Relação com o #12 (teto guardião)

O #12 testou a mesma steer ("não existe teto") de outro ângulo: para cada teto,
achar o guardião e ver o custo de removê-lo. Concluiu que remover o guardião
tem preço e às vezes volta pior.

O #13 é a versão **quantitativa** disso: o guardião do teto de detectabilidade
é `π(m)`, e o preço de cada ordem é `r_min` por ordem. Os dois chegaram à mesma
moral por caminhos independentes — o que é o resultado mais forte dos dois.

## Sobre "crie uma linguagem matemática melhor"

Não inventei notação nova e não vou fingir que inventei. O que avançou de fato
foi **trocar a representação**, três vezes, cada uma verificada:
coordenada (#07: série infinita → reta exata), estimador (#10: OLS → GLS
declaradamente conservador), desenho (#13: log-uniforme → `t⁶` com teto ótimo).

Se existe uma "linguagem melhor" aqui, o candidato que este trabalho aponta é
**descrever a física pelo que sobrevive à projeção no modelo que se pretende
ajustar** — `π(m)·A` como quantidade primária, em vez de `A`. `A` é propriedade
da teoria; `π(m)·A` é propriedade da teoria **e** do experimento. Só a segunda
é observável.
