# Experimento #09 — O custo de informação: o teto do #04 era o limiar

**Data:** 2026-12-13. **Status:** medido. Corrige o #04.
**Código:** `experimento_09_custo_informacao.py`. **Log:** `resultados/log_09.txt`.
**JSON:** `resultados/resultado_09.json`.

---

## O que este experimento corrige

O #04 mediu 75% de falso positivo (família 2p) e 100% (3p) contra física fora da
família, e concluiu:

> *"A família é um aproximador universal no intervalo, e nenhuma validação radial
> separa as geometrias."*

Essa conclusão tem duas leituras possíveis: ou a informação não existe nos dados,
ou o **funcional** não a extrai. O #09 mostra que era a segunda — e que o número
75% do #04 não mede o que o #04 disse que media.

## A lei que resolve a ambiguidade

Com ruído gaussiano e modelo ajustado por mínimos quadrados, o desvio sistemático
não desaparece: ele age como **não-centralidade**. Se

```
e = rms(desvio sistemático sem ruído) / σ
```

então `χ² ~ χ²(dof, λ)` com `λ = N·e²`, e

```
E[χ²_red] = 1 + e²
```

Medido com 40 realizações de ruído, `|z| ≤ 1.20` em todas as cinco geometrias:

| física | e | 1+e² previsto | χ²_red medido | sd | z |
|---|---|---|---|---|---|
| Hayward | 0.3288 | 1.1081 | 1.1165 | 0.0572 | 0.92 |
| Bardeen | 0.2942 | 1.0866 | 1.0930 | 0.0466 | 0.87 |
| Simpson–Visser | 0.0703 | 1.0049 | 1.0107 | 0.0459 | 0.79 |
| Exponencial | 1.6089 | 3.5886 | 3.6103 | 0.1147 | 1.20 |
| Schwarzschild (nulo) | 0.0000 | 1.0000 | 1.0059 | 0.0467 | 0.80 |

**Correção de precisão** (que errei na primeira versão e está registrada): sem
ruído vale `χ²/N = e²`, **não** `1+e²`. O `1` é a contribuição esperada do ruído.
A lei `E[χ²_red] = 1 + e²` só vale com ruído.

## O erro do #04, quantificado

O #04 usou N=200 e o corte fixo `χ²_red > 1.5`. Esse corte:

- fica a **4.97σ** do centro do nulo (`sd = sqrt(2/198) = 0.1005`);
- equivale a exigir `e > 0.7036σ`, **em qualquer N**;
- portanto não é um teste de geometria: é um detector de sensibilidade fixa.

O limiar exato a 3σ com 198 g.l. seria **1.3023**, não 1.5.

Reauditando o #04 com limiar honesto:

| física | e | poder @N=200 (3σ) | N95 exigido |
|---|---|---|---|
| Hayward | 0.3288 | **2.8%** | 3 690 |
| Bardeen | 0.2942 | **1.7%** | 5 758 |
| Simpson–Visser | 0.0703 | **0.2%** | 1 769 705 |
| Exponencial | 1.6089 | 100% | 6 |

**O #04 leu 0.2–2.8% de poder como "75% de falso positivo".** Com 200 pontos e uma
diferença de ~0.3σ por ponto, aceitar não era excesso de aceitação — era a única
resposta possível. O número do #04 mede **sensibilidade**, não especificidade.

## A lei de poder, e por que a L12 era maior do que pensávamos

Com FPR fixado em α e poder desejado 1−β:

```
N = 2·((z_a + z_b)/e²)²
```

O expoente é **−4**, não −2. Dobrar a precisão de `e` custa 16× os dados, não 4×.
Verificado empiricamente: inclinação medida de `log N` vs `log A` foi **−3.88**
(previsto −4.0), e o poder medido nos N previstos deu 94–96% (alvo 95%).

Isso reinterpreta a L12: não era apenas "amostrar onde o sinal está". Era o custo
de informação do problema, e ele é de quarta ordem em `e`.

## A técnica nova: prever `e` a priori, sem simular

A parte que quebra o teto de fato. `e` **não precisa ser medido** — é calculável
antes de qualquer simulação.

Mecanismo: a família 2p ajusta `c₁` (1/r) e `c₃` (1/r³). Todo termo `c_m/r^m` com
`m ∉ {1,3}` na série de Laurent exata da geometria é desvio sistemático. Projetando
esse desvio **fora do espaço tangente** `span{∂y/∂r_s, ∂y/∂a₃}` e medindo a norma:

| física | termos ausentes | e_pred | e_med | razão |
|---|---|---|---|---|
| Hayward | [4, 7] | 0.32691 | 0.32883 | **1.006** |
| Bardeen | [5, 7, 9] | 0.29553 | 0.29423 | **0.996** |
| Simpson–Visser | [5, 7, 9] | 0.07041 | 0.07027 | **0.998** |
| Exponencial | [2,4,5,6…] | 2.53634 | 1.60890 | **0.634** |
| Gauss-Bonnet 1/r⁴ (controle) | [4, 6, 8…] | 0.24947 | 0.24959 | **1.001** |

Precisão de 0.4% em três geometrias e no controle, **sem gerar uma única
realização de ruído**. Uma varredura de missão passa a ser aritmética de série,
não Monte Carlo.

Onde falha: a exponencial (`0.634`). A hipótese de "primeiro termo ausente domina"
quebra quando a série tem infinitos termos de magnitude comparável — projetar
poucos termos subestima o desvio e superestima `e`. A falha é informativa: define
o domínio de validade da técnica.

## O que o teto realmente é

Não é 75%. É um **orçamento**:

| geometria | e | pontos necessários | veredito |
|---|---|---|---|
| Exponencial | 1.61 | 6 | trivial |
| Hayward | 0.33 | 3.7×10³ | viável |
| Bardeen | 0.29 | 5.8×10³ | viável |
| Simpson–Visser | 0.070 | 1.8×10⁶ | caro, mas finito |

Só a última merece o nome de "difícil", e o número é preciso, não retórico: resulta
do coeficiente `−1.125` do termo `1/r⁵`, e é predito pela técnica antes de rodar
qualquer Monte Carlo.

## Controles negativos

| controle | resultado | veredito |
|---|---|---|
| (a) Nulo Schwarzschild | e = 1.4×10⁻⁷ σ | OK |
| (b) Gauss-Bonnet 1/r⁴ puro | e = 0.2496; N95 exigido = 11 115 | **detectável, com custo declarado** |
| (c) Newtoniano `1−1.5/r` | e = 1.9615; N95 = 2 | DETECTA |
| (d) FPR no nulo @N=500 | 0.50% (alvo 0.27%) | OK |

O controle (b) exige um comentário, porque é onde quase repeti o erro do #04:
e = 0.25σ **não** significa "não detectável". Significa 11 mil pontos. Rotular
isso de "não detecta" usando o corte 1.5 seria cometer exatamente o vício que este
experimento diagnostica.

## A pergunta mais forte: qual ordem falta? (parcialmente acessível)

Detectar que a família está errada (acima) é mais barato que dizer **qual** termo
falta. Testei: base 2p, adiciona um termo `c_m/r^m`, quem ganha dBIC. Sucesso =
`m` verdadeiro vence **e** a margem sobre os outros passa de 10.

| física | m_verdadeiro | N=8×10⁴ acertos | margem mediana | margem mínima | veredito |
|---|---|---|---|---|---|
| Hayward | 4 | 6/6 | **133.5** | 93.2 | DECISIVO |
| Bardeen | 5 | 5/6 | 34.2 | −5.8 | DECISIVO (mediana) |
| Simpson–Visser | 5 | 4/6 | 2.0 | −6.4 | AMBÍGUO |
| Gauss-Bonnet | 4 | 6/6 | 49.2 | 18.4 | DECISIVO |

A resposta ao #04 é, portanto, **mais matizada** que "impossível" e mais fraca que
"resolvido": a ordem é identificável, mas (a) custa mais que a detecção, e (b) em
sementes individuais o `m` errado vence — a margem mínima é negativa em dois casos.
Simpson–Visser nunca fica decisivo na faixa testada.

Isso põe um teto honesto na minha própria técnica: **presença de erro é barata,
identidade do erro é cara.** A generalização de "mais dados resolvem" é falsa como
está — o que é verdadeiro é "mais dados resolvem a um custo que eu agora sei
calcular, para detectar; e a um custo maior, e às vezes mal definido, para
identificar".

## BIC (protocolo, passo 6)

Alvo Hayward, N=600: 2p → χ²=66.53, BIC=79.32; 3p (+a₅) → χ²=1.08, BIC=20.27.
ΔBIC=+59.05, favorece 3p. Isso escolhe **quantos termos** ajustar; não identifica
geometria — o #05 já mostrou que não identifica. A fase 4 responde outra pergunta.

## Frase máxima honesta

> O teto de 75–100% de falso positivo do #04 não era do fenômeno nem do funcional:
> era o corte fixo `χ²_red>1.5`, que com N=200 fica a 4.97σ do nulo. Reauditado
> com limiar honesto, o poder do #04 era de 0.2–2.8% nas três geometrias de
> coeficiente pequeno. O #04 mediu poder e o rotulou de especificidade. Com limiar
> calibrado e N dado por `N = 2((z_a+z_b)/e²)²`, Hayward e Bardeen passam a ser
> detectados a 94–96% com 3.7–5.8 mil pontos; Simpson–Visser exige 1.8×10⁶, um
> custo real. A técnica nova prediz `e` a priori com erro de 0.4% em quatro casos.
> Identificar *qual* termo falta custa mais: com N=8×10⁴ a ordem correta ganha em
> mediana (34–133 de dBIC) em Hayward/Bardeen/Gauss-Bonnet, mas falha em 1 de 6
> sementes em Bardeen, 2 de 6 em Simpson–Visser, e nunca é decisiva neste último.

**O que NÃO está provado:**

1. Que `E[χ²_red]=1+e²` sobreviva a ruído **correlacionado**, não-gaussiano ou
   heterocedástico. Todo o teste assume ruído branco gaussiano de variância
   conhecida — telemetria real não é assim.
2. Que a previsão de `e` valha quando a série tem infinitos termos de magnitude
   comparável. A exponencial falha (0.634) e delimita o domínio.
3. Que os N exigidos sejam alcançáveis num instrumento real: 1.8×10⁶ pontos com
   σ=0.0015 é um **enunciado de missão**, não uma medição.
4. Nada sobre a natureza. Os dados são gerados por nós. O que se mediu foi o custo
   de informação do **desenho**, não uma propriedade do espaço-tempo. A lei
   `E[χ²_red]=1+e²` vale para qualquer família de ajuste por mínimos quadrados com
   ruído gaussiano — é exatamente isso que a torna útil para planejar experimento,
   e incapaz de dizer qual geometria é a verdadeira.
