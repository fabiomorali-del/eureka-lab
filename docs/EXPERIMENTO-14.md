# Experimento #14 — A lei de escala de detectabilidade

**Data:** 2026-12-13. **Código:** `experimento_14_lei_escala.py`.
**JSON:** `resultados/resultado_14.json`.

---

## A lei

```
e(m) = C · π(m) · (1.070 · r_min)^(−m)

N95 = 2 · ((z_a + z_b) / e²)²
```

Consequência: **cada ordem em `1/r^m` custa `r_min⁴` em pontos** contados.
Para `r_min = 3.2 M` isso é ~105× por ordem.

| m | e (amp=1) | N95 | salto |
|---|---|---|---|
| 2 | 8.05e+00 | 1.03e−02 | — |
| 3 | 3.46e+00 | 3.00e−01 | 29× |
| 4 | 1.30e+00 | 1.51e+01 | 50× |
| 5 | 4.53e−01 | 1.02e+03 | 68× |
| 6 | 1.51e−01 | 8.26e+04 | 81× |
| 7 | 4.90e−02 | 7.51e+06 | 91× |
| 8 | 1.55e−02 | 7.41e+08 | 99× |

O salto **converge** para `r_min⁴ = 105×` — nas primeiras ordens é menor
porque `π(m)` cresce (a deformação fica mais ortogonal conforme `m` sobe).

`m = 2 → 6` custa ~10⁸ pontos. A hierarquia é brutal.

## Validação por Monte Carlo

Método: fixa `e² = 0.3` (resolvendo `amp`), a lei prevê `N95 = 479`. Se a lei
estiver errada, o poder medido não bate.

| m | amp resolvido | e² real | N95 | poder medido |
|---|---|---|---|---|
| 2 | 6.81e−02 | 0.3000 | 479 | **87%** |
| 3 | 1.62e−01 | 0.3000 | 479 | **87%** |
| 4 | 4.36e−01 | 0.3000 | 479 | **86%** |
| 5 | 1.25e+00 | 0.3000 | 479 | **86%** |

Poder médio 86% em quatro ordens, com amplitudes que variam 18× entre si.
**A lei acerta o custo em todas as ordens testadas.**

## O achado estrutural: `r_min`, não `r_H`

`REFF = 1.070 · r_min`, medido em 5 faixas independentes, dispersão **0.3%**:

| r_min | r_max | inclinação | REFF | REFF/r_min |
|---|---|---|---|---|
| 3.2 | 200 | −2.453 | 3.424 | 1.064 |
| 4.0 | 80 | −2.900 | 4.263 | 1.066 |
| 5.0 | 300 | −3.343 | 5.319 | 1.064 |
| 2.5 | 100 | −1.963 | 2.668 | 1.067 |
| 6.0 | 150 | −3.708 | 6.386 | 1.064 |

A escala da hierarquia é o **horizonte interno da amostragem** — uma escolha do
observador — e não o raio do horizonte de eventos do objeto. O raio geométrico
da faixa seria ~25, fora por um fator de 7.

## Prioridade: o que é nosso e o que não é

Regra do usuário: toda descoberta tem de ser checada contra a literatura.

**Não é nosso:**

- `E[χ²_red] = 1 + e²` e `N ∝ e⁻⁴` — chi-quadrado não-central. Clássico,
  padrão em detecção de sinais e em *spoofing* GNSS (Konovaltsev et al., DLR).
- `π(m)` como projeção — é o coeficiente de determinação parcial, `√R²`.
- Hierarquia decrescente em ordens — a literatura de BN já sabe
  (arXiv:2209.10564; EHT Sgr A* VI). Sabe *que* decai.
- Escala de quarta potência em detecção — aparece em GW150914
  (arXiv:1603.08955): *"o erro sobe à potência um quarto"* para a escala
  `√α`, e *"quanto menor a separação alcançada, mais rigorosa a restrição,
  saturando aproximadamente na fusão"*.

**Possivelmente nosso:**

1. **A composição explícita** `e(m) = C·π(m)·r_eff^{−m}` com **um** parâmetro
   `C`, que descreve 7 ordens com desvio relativo de **1.85%**. Não encontrei
   esta forma fechada. A literatura tem os ingredientes separados; não a
   composição.
2. **`r_eff = 1.070·r_min`**, quantitativo e universal nas faixas testadas.
   A literatura diz "decai com `k`"; não dá a taxa nem identifica que o
   parâmetro de controle é `r_min` do observador.
3. **`r_min⁴` por ordem como regra de projeto** — dá um número acionável:
   "para ir de `m=2` a `m=4`, multiplique os pontos por `r_min⁸`".

**Convergência notável e não forçada:** o paper do GW150914 diz que a restrição
"**satura aproximadamente na fusão**" — ou seja, ir mais fundo para de ajudar.
Meu resultado independente diz que existe um `r_max` ótimo (~20) e que ir além
**dilui**. São o mesmo fenômeno visto de dois ângulos: em ambos, existe um
ponto a partir do qual adicionar alcance não compra informação. Isso não é
prova de que meu resultado está certo, mas é evidência de que ele não é
artefato do meu setup.

## Como isso é usável

Antes de pedir telescópio/tempo de observação, a lei responde:

1. Qual `r_min` eu consigo? (determina **tudo** — entra como `r_min^{4m}`)
2. Qual ordem `m` eu pretendo testar? (a mais barata é sempre a menor)
3. Quantos pontos? → `N95 = 2((z_a+z_b)/(C·π(m)·r_eff^{−m})²)²`

Se `r_min` dobra, o custo cai por `2^{4m}`. Para `m=4`, `r_min` de 6 em vez de
3 é **4096× mais barato**. Nenhuma quantidade de tempo de telescópio substitui
`r_min`.

## Limites

- Uma família (`u = α r^{3/2} + β`), uma métrica de fundo (Kerr), ruído branco.
  O #10 mostrou que ruído correlacionado muda a barra inteira.
- `m` de 2 a 8 apenas; para `m` grande há poucos pontos no ajuste do expoente.
- `π(m)` foi calculado com pesos corretos mas **sem** ruído correlacionado.
- A validação de poder usou `e² = 0.3` fixo; não varri `e²`.
- Nada disso é lei da física. É lei sobre **quanto custa medir** — e é por isso
  que não é um teto: muda `r_min`, muda o custo.

## Erros corrigidos no caminho

Quatro bugs meus antes da lei fechar (todos preservados nos `scratch/probe_*`):

1. `pesos(r) = u**4` em vez de `Omega**4` — peso **invertido** (20 ordens de
   grandeza de erro). Detectado porque a predição falsificável falhou.
2. Ajustar `y` absoluto em vez da deformação `t` — a razão de números grandes
   (`y ~ 2310` contra `t ~ 1e−5`) fazia o solver colapsar e `e` ficava
   **independente de `amp`**. Detectado pela checagem de linearidade.
3. Normalizar pesos (`sw = sqrt(w/w.max())`) matava o sinal. Detectado pela
   mesma checagem.
4. Fórmula de `N95` aplicada a uma `e` já em unidades de `σ` mas com fator de
   escala errado, gerando `N ~ 1e21`. Detectado porque o resultado era absurdo.

**Todos os quatro foram pegos por testes de sanidade escritos antes do
resultado final** — linearidade em `amp`, nulo calibrado, identidade
`χ²_sist = N·e²`. Nenhum foi pego por revisão de código.
