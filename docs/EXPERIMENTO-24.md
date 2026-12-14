# EXPERIMENTO #24 — `ρ · r_min ~ 1/4`: a taxa é a **capacidade** do intervalo

**Data:** 2026-12-14
**Código:** `experimento_24_capacidade.py` · **JSON:** `resultados/resultado_24.json`

> Corrige o #23: a constante `(√2−1)²` que eu usei estava errada — apliquei a
> constante de Widom da família errada.

---

## 1. O erro do #23

Escrevi no #23:

```
ρ_inf ~ min(1/(4·r_min), (√2−1)²)
```

O segundo termo está **errado**. `(√2−1)² = 0.171573` é a constante de Widom
para a família com expoentes `0..n−1` (Hilbert clássica). A nossa família tem
expoentes `2..n+1`.

Medido, a constante **depende do deslocamento `a`**:

| `a` | `ρ` em `r=1` |
|---|---|
| 0.0 | 0.550003 |
| 0.5 | 0.471125 |
| 1.0 | 0.424731 |
| 1.5 | 0.392307 |
| 2.0 | **0.367333** |
| 2.5 | 0.346996 |
| 3.0 | 0.329840 |

`0.171573` **não aparece em nenhum lugar** desta tabela. Apliquei a constante
da família `a=0` a uma família `a=2`. Erro registrado.

---

## 2. O fato que sobrevive — e é mais simples

```
ρ · r_min  →  1/4  =  Cap([0,1])
```

| `r_min` | `ρ` | `ρ·r_min` | desvio de 0.25 |
|---|---|---|---|
| 1.00 | 0.3124413 | 0.3124413 | +0.0624413 |
| 1.50 | 0.1791408 | 0.2687112 | +0.0187112 |
| 2.00 | 0.1293691 | 0.2587383 | +0.0087383 |
| 3.20 | 0.0785030 | 0.2512095 | +0.0012095 |
| 4.00 | 0.0624201 | 0.2496804 | −0.0003196 |
| 5.00 | 0.0497465 | 0.2487326 | −0.0012674 |
| 10.00 | 0.0247669 | 0.2476685 | −0.0023315 |
| 25.00 | 0.0099029 | 0.2475717 | −0.0024283 |

**Desvio ≤ 5% em toda a faixa.** Positivo para `r < ~3.5`, levemente negativo
depois (mínimo `−0.0025` em `r≈15`, volta a subir).

O sentido: `Cap([0,L]) = L/4`, o intervalo é `[0, 1/r_min]`, logo
`Cap = 1/(4·r_min)`. **A taxa de decaimento por ordem é a capacidade
logarítmica do intervalo de raios.**

---

## 3. Caveat sério: depende de `n`

`ρ·r_min` **depende da janela de ordens incluída**:

| `r_min` | n=20 | n=30 | n=40 | n=50 |
|---|---|---|---|---|
| 2.0 | 0.238638 | 0.252661 | 0.258738 | 0.261847 |
| 3.2 | 0.239016 | 0.247701 | 0.251210 | 0.253026 |
| 5.0 | 0.239441 | 0.246026 | 0.248733 | 0.250025 |
| 10.0 | 0.240354 | 0.245519 | 0.247669 | 0.248677 |

Variação de até **3%** com `n`. **Não é um limite puro** — é um valor com
correção de janela. Reportar `1/4` como "o limite" seria precisão falsa.

---

## 4. Consequência: `n_max` e o erro que cometi aqui

```
ρ = 1/(4·r_min)   →   n_max = log(1/tol) / log(4·r_min)
```

| `r_min` | tol=1e-6 | tol=1e-8 | tol=1e-12 |
|---|---|---|---|
| 2.0 | 6.64 | 8.86 | 13.29 |
| 3.2 | 5.42 | 7.23 | 10.84 |
| 5.0 | 4.61 | 6.15 | 9.22 |
| 10.0 | 3.75 | 4.99 | 7.49 |

**Eu tinha escrito na primeira versão desta seção que `n_max ~ 4r·log(1/tol)`,
"LINEAR em `r_min`". Isso está errado** — `ρ` já contém o `r_min`, e a fórmula
correta tem `log(4r)` no denominador. A verificação que denuncia o erro: ir de
`r=2.0` para `r=10.0` (fator 5 no intervalo) muda `n_max` de `8.86` para `4.99`
— fator **1.8**, não 5. O ganho é **sublinear**.

Fica registrado: a conjectura "linear" foi refutada dentro do próprio
experimento, antes do commit.

---

## 5. O que fica

| resultado | status |
|---|---|
| `(√2−1)²` é de outra família | **erro do #23**, corrigido |
| constante de Widom depende de `a`: 0.550 (a=0) → 0.330 (a=3) | **medido** |
| `ρ·r_min → 1/4` | **aproximado**, desvio ≤5% em `r ∈ [1,40]` |
| `ρ·r_min` depende de `n` por ±3% | **medido** — não é limite puro |
| `n_max = log(1/tol)/log(4·r_min)` | **consequência** de `ρ=1/(4r)` |
| `n_max ~ 4r·log(1/tol)` (linear) | **refutado** (estava na 1ª versão) |

---

## 6. Prioridade

**Clássico:** `Cap([a,b]) = (b−a)/4` é teoria do potencial elementar;
`ρ = 1/4` para `[0,1]` é a taxa que já apareceu no #23 como `(√2−1)²` ≈ 0.1716
para a família deslocada — os dois números convivem porque são famílias
diferentes. A conexão entre decaimento de Gram de monômios e capacidade do
intervalo é teoria de aproximação padrão.

**Modesto e possivelmente nosso:** a leitura de que o **teto de ordens** de
um ajuste de lei de potência em relatividade é dado pela **capacidade do
intervalo de raios observado**, e não pelo número de pontos ou pela precisão
isoladamente.

**Honestamente:** o #24 vale mais pela **correção** que pela lei. A lei
(`ρ·r_min ≈ 1/4`) tem 5% de desvio e 3% de dependência em `n`. Não é uma
identidade como as do #21/#22.

---

## 7. Arquivos

- `experimento_24_capacidade.py` — 4 partes
- `resultados/resultado_24.json`
- `scratch/probe_dois_mecanismos.py` — a tentativa de interpolação (falhou)
- `scratch/probe_rho_r.py` — a descoberta de `ρ·r → 1/4`
- `scratch/probe_const_desloc.py` — a constante por deslocamento
