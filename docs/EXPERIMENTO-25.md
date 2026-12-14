# EXPERIMENTO #25 — O determinante por duas rotas, e o que a taxa média revela

**Data:** 2026-12-14
**Código:** `experimento_25_duas_rotas.py` · **JSON:** `resultados/resultado_25.json`

---

## 1. Validação cruzada de `G = D·H·D`

Duas rotas **independentes** para `½ log det G`:

- **Rota A** — a identidade do #21: `det G(r) = r^(−2S)·det H`, com `det H` por
  Cauchy em mpmath.
- **Rota B** — monta `G` elemento por elemento e chama `mp.det`. **Não usa
  `D·H·D` em lugar nenhum.**

| N | `r_min` | rota A | rota B | dif |
|---|---|---|---|---|
| 5 | 2.0 | −48.773935 | −48.773935 | `0.00e+00` |
| 8 | 3.2 | −136.918214 | −136.918214 | `0.00e+00` |
| 12 | 10.0 | −408.113768 | −408.113768 | `0.00e+00` |
| 16 | 10.0 | −666.466259 | −666.466259 | `0.00e+00` |

**12/12 combinações concordam com diferença `0.0e+00`** (mpmath `dps=200`).

A identidade do #21 passa por um teste que não a pressupõe. Isso é o mais
próximo de prova numérica que consigo.

---

## 2. `1/(4r)` é **teto**, não média

Extraindo a taxa geométrica **média** que o determinante implica:

```
ρ_eff = exp( (log prod − N·ln σ₁) / (N(N−1)/2) )
```

| N | `r` | log prod real | previsto com `1/(4r)` | real/prev | `ρ_eff` | `1/(4r)` |
|---|---|---|---|---|---|---|
| 8 | 3.2 | −136.9182 | −121.7163 | 1.1249 | **0.045394** | 0.078125 |
| 12 | 3.2 | −271.3817 | −243.7611 | 1.1133 | **0.051409** | 0.078125 |
| 16 | 3.2 | −447.6949 | −406.5971 | 1.1011 | **0.055469** | 0.078125 |
| 8 | 10.0 | −209.8420 | −194.9380 | 1.0765 | **0.014682** | 0.025000 |
| 12 | 10.0 | −408.1138 | −380.9402 | 1.0713 | **0.016563** | 0.025000 |
| 16 | 10.0 | −666.4663 | −625.9644 | 1.0647 | **0.017839** | 0.025000 |

**`ρ_eff < 1/(4r)` sempre**, e **sobe com `N`** aproximando `1/(4r)` por baixo.

Leitura: `1/(4r)` é o **teto assintótico** de `σ_(k+1)/σ_k`, não a média. As
primeiras ordens decaem muito mais rápido (do #23: `0.0646` em `k=4` contra
`0.0785` em `k=26`, para `r=3.2`). Então o determinante acumula decaimento
**acima** do teto.

**Consequência prática:** prever o determinante com `ρ = 1/(4r)` **supera** o
determinante real em 6–12%. O #24 já avisava (desvio 1–5% na razão); aqui o
acumulado em `N(N−1)/2` passos foi medido.

---

## 3. Lei de escala **exata** do determinante

```
S(N) = Σ_{m=2}^{N+1} (m + (c−1)/2) = N(N+1)/2 + 2N + N(c−1)/2
```

| N | S | S/N² | S − N²/2 | custo marginal |
|---|---|---|---|---|
| 4 | 24.0 | 1.5000 | 16.00 | 8.5 |
| 8 | 64.0 | 1.0000 | 32.00 | 12.5 |
| 16 | 192.0 | 0.7500 | 64.00 | 20.5 |
| 32 | 640.0 | 0.6250 | 128.00 | 36.5 |
| 64 | 2304.0 | 0.5625 | 256.00 | 68.5 |
| 128 | 8704.0 | 0.5312 | 512.00 | 132.5 |

```
log det G(r, N) = −2S(N)·log r + log det H_N
```

O coeficiente de `log r` é **exatamente** `−2S(N)`, e `S ~ N²/2`. Portanto:

- `det G ~ r^(−N²)` assintoticamente — **quadrático** em `N`, não linear.
- O **custo marginal** de adicionar a ordem `N` é `(N + 2.5)·log r` —
  **cresce linearmente com `N`**: cada ordem nova custa mais que a anterior.

Isto é **exato**, vem do #21, e não depende do ajuste do #24.

---

## 4. O que fica

| resultado | status |
|---|---|
| `G = D H D` passa em teste independente | **12/12 a `0.0e+00`** |
| `ρ_eff < 1/(4r)` sempre | **medido** |
| `ρ_eff` sobe com `N` rumo a `1/(4r)` | **medido** |
| `1/(4r)` é teto assintótico, não média | **consequência** |
| `det G ~ r^(−N²)` | **exato** |
| custo marginal `(N+2.5)·log r` | **exato** |

---

## 5. Prioridade

**Clássico:** determinante de Cauchy, `r^−2S·det H` é álgebra elementar uma vez
que `G = D H D` se sabe. A escala `N²` também é contagem, não descoberta.

**O que pode ser nosso:** a leitura de que o **teto de precisão** de um ajuste
de lei de potência é assintótico (não médio), e portanto **prever o
determinante pela capacidade superestima** a informação total em 6–12%. Essa
distinção teto/média eu não vi formulada para este objeto.

**Honestamente:** o #25 é o mais sólido da série #23–#25 porque a parte
principal é **validação cruzada** (diferença exata zero), não uma lei nova.
A parte empírica (`ρ_eff`) é caracterização, não identidade.

---

## 6. Arquivos

- `experimento_25_duas_rotas.py` — 3 partes
- `resultados/resultado_25.json`
- `scratch/probe_produto2.py` — a sonda que achou a taxa média
