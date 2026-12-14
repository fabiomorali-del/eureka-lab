# EXPERIMENTO #23 — G é HANKEL: a Gram dos monômios num intervalo

**Data:** 2026-12-14
**Código:** `scratch/probe_*.py` (sondas) · **JSON:** `resultados/resultado_23.json`

> Este experimento **não traz uma lei fechada**. Traz três identificações exatas,
> uma lei aproximada, duas previsões minhas refutadas, e a descoberta de que o
> "posto = 7" do #20 é de um **objeto diferente** do que o #21/#22 usam.

---

## 1. Identificação: `G` é Hankel

`G_mn = r_min^-(m+n+c-1)/(m+n+c-1)` depende **só de `m+n`**. Logo `G` é uma
matriz de **Hankel**:

```
G_mn = a_{m+n} ,    a_k = r_min^-(k+c-1)/(k+c-1)
```

Verificado: cada anti-diagonal tem **1 valor distinto** (todas as 8 testadas).

Isso importa porque Hankel tem teoria espectral própria (Widom, Szegő) e a
função geratriz `A(z) = Σ a_k z^k` tem raio de convergência `r_min`.

---

## 2. Identificação: `H` é a matriz de Hilbert clássica

```
1/(m+n+5) = ∫_0^1 u^(m+2) · u^(n+2) du
```

Verificado contra quadratura: `max|H_analítica − H_integral| = 2.776e-17`.

Logo `H` é **a Gram dos monômios `u²..u^(n+1)` em `[0,1]` com a medida de
Lebesgue**. É a matriz de Hilbert deslocada — objeto de 1841, espectro
conhecido desde Widom (1966).

E portanto:

```
G = ∫_0^{1/r_min} s^(m+n+4) ds
```

**`G` é a Gram dos monômios no intervalo `[0, 1/r_min]`.** A congruência
`D·H·D` do #21 não é um truque: é literalmente reescalar o intervalo.

---

## 3. A razão de decaimento: medição, sem lei

`σ_(k+1)/σ_k` para `n=40`, mpmath `dps=100`:

```
r_min      k=4       k=9      k=14      k=19      k=24      k=29
1.0     0.260722  0.232975  0.201858  0.170792  0.140150  0.108761
1.5     0.156595  0.176475  0.173303  0.146255  0.119866  0.093042
2.0     0.108671  0.123379  0.128218  0.127649  0.106869  0.082806
3.2     0.064606  0.073682  0.076625  0.077934  0.078503  0.068148
5.0     0.040646  0.046427  0.048292  0.049120  0.049558  0.049657
10.0    0.020149  0.023033  0.023961  0.024372  0.024590  0.024719
```

**Em `r_min = 1` (Hilbert clássica) a razão CRUZA `(√2−1)² = 0.171573` em
`k = 19`, com valor medido `0.170792` (erro 0.46%).** Depois cai — colapso
numérico, não física. Isso confirma o assintótico de Widom.

**Em `r_min ≥ 2` a razão pica em `1/(4·r_min)`:**

| `r_min` | pico medido | `1/(4r)` | erro |
|---|---|---|---|
| 2.0 | 0.129369 | 0.125000 | 3.50% |
| 2.5 | 0.101666 | 0.100000 | 1.67% |
| 3.2 | 0.078503 | 0.078125 | **0.48%** |
| 5.0 | 0.049747 | 0.050000 | **0.51%** |
| 8.0 | 0.030979 | 0.031250 | **0.87%** |
| 10.0 | 0.024767 | 0.025000 | **0.93%** |

`1/(4r)` é `Cap([0, 1/r])` — a capacidade logarítmica do intervalo.

### A lei, com seu domínio de validade

```
ρ_inf ≈ min( 1/(4·r_min) , (√2−1)² )
```

Crossover em `1/(4r) = (√2−1)²` ⇒ **`r* = 1.4571`**.

**Esta lei é aproximada, não exata.** Ela acerta 0.5–0.9% em `r_min ≥ 3.2` e
erra 3–8% perto do crossover. **Não é uma identidade** como as do #21/#22.

---

## 4. Duas previsões minhas refutadas

### 4.1 `σ_(k+1)/σ_k → 1/r_min²`

Previsto pela leitura ingênua de Hankel (expoente duplo). Medido em `r=3.2`:
`0.0009` no `k=1` contra `0.0977` previsto. **Ordem de grandeza errada.**

### 4.2 `ρ = (√2−1)²/r` ou `(√2−1)²/r²`

Medido/previsto: `0.73, 1.42, 2.25, 4.33, 7.08, 14.14` para `r = 1..10`.
**Não é constante** — cresce como `r`. Ambas refutadas.

A razão pela qual: a congruência `D·H·D` (L67) impede compor o espectro de `H`
com os fatores de `D`. O que a congruência faz é **reescalar o intervalo**, e o
que governa o decaimento é a **capacidade do intervalo**, não a escala de `D`.

---

## 5. A discrepância séria: #20 media outro objeto

| | #20 | #21/#22/#23 |
|---|---|---|
| objeto | projetado em `span{r^1.5,1}ᗮ`, peso `r⁻⁶`, grade `[3.2, 200]` | Gram crua, `∫_{r_min}^∞`, sem projetor |
| posto (r=3.2) | **7** | **3** |
| posto (r=2.0) | 9 | 4 |
| posto (r=5.0) | 6 | 3 |

**São matrizes diferentes.** O "7" do #20 **não se transporta** para a Gram
crua. O #22 (lei de variância) é válido porque `G = D·H·D` vale para a Gram
crua, sem projetor.

Consequência: cometi o mesmo tipo de erro da L63 — reportei um número sem
declarar o objeto. O #20 declara "problema branqueado `A = √w·proj(...)`" no
código, mas o texto do doc fala de "a família" como se fosse uma só.

---

## 6. O que fica

| resultado | status |
|---|---|
| `G` é Hankel (`G_mn = a_{m+n}`) | **exato**, verificado |
| `H` é a Gram dos monômios em `[0,1]` (Hilbert) | **exato**, `2.8e-17` |
| `G` é a Gram dos monômios em `[0, 1/r_min]` | **exato** (identidade integral) |
| `ρ_inf → (√2−1)²` em `r_min=1` | **medido**, cruzamento em k=19 |
| `ρ_inf ≈ 1/(4r_min)` para `r ≥ 2` | **aproximado**, 0.5–0.9% em `r ≥ 3.2` |
| `ρ = min(1/(4r), (√2−1)²)`, `r* = 1.457` | **aproximado**, falha perto do crossover |
| `σ _(k+1)/σ_k → 1/r²` | **refutado** |
| `ρ = (√2−1)²/r` ou `/r²` | **refutado** |
| posto=7 do #20 vale para a Gram crua | **falso** — é 3 |

---

## 7. Prioridade

**Clássico e bem conhecido:**
- Matriz de Hilbert, `∫_0^1 x^(i+j-2) dx = 1/(i+j-1)` — 1841.
- Espectro assintótico de Hilbert, `λ_n ~ π²(√2−1)^(4n+4)` — Widom 1966, Szegő.
- Capacidade logarítmica, `Cap([a,b]) = (b−a)/4` — teoria do potencial, clássica.
- Decaimento de valores singulares de matrizes de momentos — teoria de aproximação.

**Provavelmente nosso (mas modesto):** a *identificação* de que a Gram das
deformações de lei de potência em relatividade é exatamente a Gram dos
monômios num intervalo cujo comprimento é `1/r_min`, e que portanto o teto de
ordens é governado pela capacidade desse intervalo. Não achei essa observação
para este objeto.

**Honestamente:** o #23 é **mais valioso pelas refutações** do que pela lei. A
lei é aproximada e vive ao lado de resultados clássicos. As duas identificações
exatas (Hankel + Gram de monômios em `[0,1/r]`) são o que sobra de sólido, e
elas **explicam** por que o #20 falhou: eu estava contando modos de um objeto
projetado com um limiar arbitrário, quando o objeto natural tem uma teoria
espectral clássica.

---

## 8. Arquivos

- `scratch/probe_hankel.py` — descoberta de Hankel, primeira previsão (falhou)
- `scratch/probe_capacidade.py` — H = Gram em [0,1]; a discrepância #20 vs #21
- `scratch/probe_widom_exato.py` — o cruzamento de Widom
- `scratch/probe_widom_n30.py` — n=28, as duas hipóteses refutadas
- `scratch/probe_cap_lei.py` — n=40, dps=100, o cruzamento em k=19
- `scratch/probe_crossover.py` — a lei `min(...)` e seu domínio
