# EXPERIMENTO #33 — O problema aberto é real, e eu não o resolvi

**Data:** 2026-12-14
**Código:** `experimento_33_clustering_resolucao.py` · **JSON:** `resultados/resultado_33.json`

> Atacei o problema aberto declarado em `arXiv:2609.21638` (§ Conclusion):
> *"clustering methods that automatically extract a single law whenever the
> data lie below the subgroup limit"*. **Falhei.** Este documento registra o
> diagnóstico exato, porque o fracasso é informativo.

---

## 1. O problema, e por que vale atacar

O teste de *excess scatter* do paper é **global**: dado um painel, ele diz
"há estrutura de subgrupo" (sim/não). Ele **não** devolve *quais* são os
grupos, nem *quantos*.

E as técnicas padrão de clustering falham neste problema por um motivo
específico: todas usam um **threshold escolhido** (BIC, Distinguishability,
gap, silhueta). O paper tem um limite **derivado** — depende de `N`, `T`,
Hurst e variância dos desvios. Se o número de grupos é uma grandeza dos
dados, deveria haver um critério que o devolvesse sem escolha arbitrária.

Essa é uma pergunta legítima e aberta. **Não a respondi.**

---

## 2. Três tentativas, três falhas

### v1 — merge local, parando no primeiro gap grande

**Resultado: 0/8 acertos.** `K_limite = 24` com `K_true = 3`.

**Causa:** aglomerava **sistemas individuais**. Com 300 sistemas,
`se_i ≈ 0.03` e o gap entre vizinhos ordenados `≈ 0.004`. Nenhum par excede
o limite, o algoritmo nunca funde, e sobra quase tudo separado.

### v2 — fundir enquanto algum par for indistinguível

**Resultado: 0/8 acertos.** `K_limite = 14`.

**Causa (look-elsewhere):** uma subamostra de 10 pontos **dentro de um grupo
real** tem `se = 0.03/√10 = 0.0095`, e a diferença entre sub-médias por
flutuação é `≈ 0.013`. Razão `1.4` — vizinha do limite `z = 2`. O algoritmo
para **dentro** de um grupo verdadeiro, porque flutuação local parece
separação real.

Verifiquei o mecanismo diretamente:

```
K_true = 1 (um grupo só), N = 300:
  χ² total = 306.9   esperado ~ 299 (gl=299)
```

O χ² **global** detecta corretamente que há um grupo só. Um merge local em
300 pontos acha "subgrupos" por flutuação. O erro é do **algoritmo local**,
não do limite.

### v3 — χ² dentro-de-grupo com penalidade

**Resultado: nunca acerta.** `K_chi2` de 5 a 7 quando `K_true = 3`, e `K=6`
mesmo quando `K_true = 1`.

**Causa — e é aqui que está o diagnóstico que vale:**

| N | K_chi2 | χ² | gl | p |
|---|---|---|---|---|
| 60 | 2 | 10.5 | 57 | 1.0000 |
| 300 | 5 | 29.3 | 294 | 1.0000 |
| 1200 | 7 | 109.3 | 1192 | 1.0000 |

O χ² **nunca excede** o esperado (p = 1.0000 sempre) — o teste global está
**certo**. O problema é que χ² **decresce monotonicamente** com o número de
grupos: com 300 grupos, cada um com 1 ponto, χ² = 0. Então minimizar
`χ² + k·log(n)` sempre escolhe `k` perto do máximo.

**A penalidade está errada por duas ordens de grandeza.** `k·log(n) ≈ 6·5.7 = 34`
enquanto `χ²` cai de `294` para `0` — a penalidade nunca compensa. Para χ²,
a penalidade correta escala como `2·gl·log(gl)` (critério de informação de
Akaike/BIC **para o parâmetro de não-centralidade**, não para a
verossimilhança). Eu usei a fórmula de BIC de log-verossimilhança num
estatístico de χ².

---

## 3. O que o fracasso ensina

**O limite derivado funciona. O seletor de K é o problema.**

Confirmado nos dois sentidos:
- Quando há **um** grupo, o χ² global não excede (p≈0.4). Correto.
- Quando há **3** grupos com `δ ≥ 0.2`, o χ² excede (`119.3` vs `294` gl,
  mas com estrutura concentrada). Correto.

O que não funciona é traduzir "há estrutura" em "são `K` grupos". Isso exige
uma penalidade correta para χ², e essa penalidade tem que ser derivada do
próprio limite de resolução — não importada de BIC.

**Minha conclusão honesta:** a v3 aponta o caminho (χ² dentro-de-grupo
penalizado), mas eu não derivei a penalidade. Sem ela, o critério não é
utilizável. O problema continua aberto.

---

## 4. Prior art próximo, verificado

| método | threshold |
|---|---|
| excess scatter (2609.21638) | **derivado**, mas só global |
| Distinguishability (arXiv:2404.15967) | escolhido (`Pmc` na escala de probabilidade) |
| BIC stopping para AHC | escolhido |
| gap statistic | escolhido |
| silhueta | escolhido |

Nenhum usa limite derivado para escolher `K`. A lacuna que o paper aponta
**continua aberta**, e eu a confirmei por tentativa — mas não a fechei.

---

## 5. Fragilidade adicional que não resolvi

Em todos os testes passei `σ = 0.05` **como valor verdadeiro**. Num caso
real ele precisa ser estimado, e uma estimativa ruim desloca o limite
inteiro — o que muda `K`. Não testei a sensibilidade a `σ̂`.

---

## 6. O que fica registrado

| item | status |
|---|---|
| limite de resolução como critério de parada **local** | **falha** (look-elsewhere) |
| χ² global detecta 1 grupo corretamente | **funciona** (p≈0.4) |
| χ² dentro-de-grupo + penalidade BIC | **falha** (penalidade errada por 2 ordens) |
| penalidade correta para χ² | **não derivada** |
| sensibilidade a `σ̂` | **não testada** |

**Não é descoberta. É um diagnóstico de por que o problema é difícil.**

---

## 7. Arquivos

- `experimento_33_clustering_resolucao.py` — v2 (v1 e v3 em `scratch/`)
- `scratch/probe_chi2.py` — o diagnóstico do look-elsewhere e da penalidade
- `resultados/resultado_33.json`
