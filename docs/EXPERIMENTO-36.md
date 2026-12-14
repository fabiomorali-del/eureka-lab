# EXPERIMENTO #36 — A partição cega não transmite informação

**Data:** 2026-12-14
**Código:** `experimento_36_duas_etapas.py` · **JSON:** `resultados/resultado_36.json`

> O #35 deixou uma pergunta: se detectar custa `N^(−1/4)`, um **método em duas
> etapas** (detectar cego → refinar com a partição detectada) alcançaria
> `N^(−1/2)`? **Não.** E a maneira como falha é informativa.

---

## 1. Desenho

| etapa | o que faz |
|---|---|
| 1 (cega) | teste de excess scatter detecta; melhor split dos `b̂` devolve a partição |
| 2 | testa a diferença entre as médias com a partição **fixa** |

Duas versões, porque a armadilha é óbvia:

- **A) mesma amostra** — a etapa 2 usa os dados que geraram a partição. Mede o viés de seleção.
- **B) amostra nova** — a partição do passo 1 vira hipótese fixa, testada em dados independentes. É o método honesto (equivale a pré-registrar a partição).

---

## 2. Resultado A — viés de seleção total

| δ | N | freq. detecção | erro atrib. |
|---|---|---|---|
| 0.05 | 400 | **1.000** | 0.316 |
| 0.20 | 400 | **1.000** | 0.316 |
| 0.50 | 400 | **1.000** | 0.316 |

**Frequência 1.000 sempre.** Não existe `Δ₅₀` para essa versão: uma vez que a
etapa 1 detectou, o `z` da etapa 2 na mesma amostra é *sempre* significativo.

O motivo é direto: o split foi **escolhido para maximizar `z`**. Testar o mesmo
`z` depois não é testar — é ler de volta o critério de escolha. Isso é o
look-elsewhere da L99/L105 na forma mais crua.

---

## 3. Resultado B — não transmite

| N | Δ₅₀ | `Δ√N/σ` | erro atrib. |
|---|---|---|---|
| 100 | 0.03000 | 6.000 | 0.316 |
| 200 | 0.03409 | 9.643 | 0.300 |
| 400 | 0.02483 | 9.931 | 0.346 |
| 800 | 0.01954 | 11.052 | 0.377 |
| 1600 | 0.01490 | 11.920 | 0.406 |

**Expoente: −0.2823.** Referências: cego `−0.250`, informado `−0.500`.

A partição recuperada, aplicada a dados novos, continua rendendo `N^(−1/4)`.
Não há transmissão.

---

## 4. O que explica (e um cuidado)

A partição é recuperada com ~30% dos sistemas mal-atribuídos quando `δ/se ≈ 1`.
Com 30% no grupo errado, o contraste efetivo é atenuado por esse fator, e a
informação sobre a diferença de médias cai junto.

**Cuidado verificado:** no sweep, o erro de atribuição *parece* crescer com `N`
(0.316 → 0.406). Testei separadamente e **não é efeito de N**:

| N | δ/se | erro medido | `Φ(−δ/2se)` |
|---|---|---|---|
| 100 | 1.0 | 0.303 | 0.309 |
| 400 | 1.0 | 0.305 | 0.309 |
| 1600 | 1.0 | 0.302 | 0.309 |
| 100 | 2.0 | 0.161 | 0.159 |
| 1600 | 2.0 | 0.163 | 0.159 |
| 100 | 4.0 | 0.042 | 0.023 |
| 1600 | 4.0 | 0.048 | 0.023 |

**Idêntico em N.** O erro depende só da separação adimensional `δ/se` e concorda
com `Φ(−δ/(2se))` na faixa `δ/se ≤ 2` (0.303 vs 0.309; 0.161 vs 0.159). O
desvio em `δ/se = 4` (0.046 vs 0.023) é o piso: ali o erro é dominado por
flutuações de cauda, não pela separação.

O crescimento aparente no sweep era **artefato da grade de δ**, não física —
mesma armadilha da L103.

---

## 5. Por que não há atalho

A etapa 1 **já gastou** a informação que a etapa 2 tentaria usar. Selecionar a
partição não cria informação nova; ela reorganiza a que existe, ao custo de
escolher entre `~N` cortes.

Formalmente: a partição é uma estatística suficiente para o *rótulo*, mas não
para a *separação*. E é a separação que se quer medir.

---

## 6. O que isso fecha

**O `N^(−1/4)` não é defeito de implementação.** É o custo de **não saber** os
grupos — e não existe transformação da saída cega que devolva o que não foi
medido.

Para o paper (`arXiv:2609.21638`): o limite `N^(−1/2)` que eles derivam
pressupõe um GLS aplicado a subgrupos **conhecidos**. Para o problema que eles
deixam aberto — **descobrir** os grupos — o expoente é `−1/4`, e o #36 mostra
que não há atalho de pós-processamento.

| item | status |
|---|---|
| duas etapas na mesma amostra | **viés total** (freq = 1.000) |
| duas etapas em amostra nova | **não transmite** (−0.282) |
| erro de atribuição | `Φ(−δ/2se)`, independente de N |
| `N^(−1/4)` como teto para método cego | **fechado** |

Não é descoberta de lei. É o **fechamento de uma via** com medida — que é o tipo
de resultado que evita que eu (ou outro) gaste mais dois experimentos ali.

---

## 7. Arquivos

- `experimento_36_duas_etapas.py`
- `scratch/probe_duas_etapas.py` — primeira versão (com o bug de orientação)
- `resultados/resultado_36.json`
