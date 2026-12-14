# EXPERIMENTO #21 — A ESTRUTURA É ALGÉBRICA: `G = D·H·D`

**Data:** 2026-12-13
**Código:** `experimento_21_algebra.py` · **JSON:** `resultados/resultado_21.json`

> Continua o #20. Lá eu parei num ajuste (`ln(s₁/s₈) = 10.958 + 7.302 ln r_min`,
> R²=0.9997). Ajuste com R² alto não é estrutura. Aqui eu troco o ajuste por
> identidades exatas — e no caminho refuto uma previsão minha.

---

## 1. A identidade central

A Gram das deformações `r⁻ᵐ` com peso `r⁻ᶜ`, integrada de `r_min` ao infinito:

```
G_mn(r_min) = ∫_{r_min}^{∞} r^-(m+n) · r^-c dr
            = r_min^-(m+n+c-1) / (m+n+c-1)
```

Isso é **exatamente** uma matriz de Hilbert deslocada graduada:

```
G = D · H · D ,    D = diag(r_min^-(m+(c-1)/2)) ,    H_mn = 1/(m+n+c-1)
```

Nenhuma grade. Nenhuma projeção em `span{r^1.5, 1}`. Nenhum ajuste. É álgebra.

**Verificação dupla:**

| teste | resultado |
|---|---|
| fórmula fechada vs quadratura de Gauss (2000 pts, 12 décadas) | `6e-12` relativo |
| `‖G − DHD‖ / ‖G‖` em `r_min=3.2`, `N=16` | **`1.27e-16`** |

A quadratura independente confirma que a integral fechada é o objeto certo, e
`D·H·D` confirma que é Hilbert graduada.

---

## 2. Identidade 2: a lei de escala é congruência exata

```
G(c·r_min) = D_c · G(r_min) · D_c ,    D_c = diag(c^-(m+(c-1)/2))
```

| `r_min` | `c` | dif relativa |
|---|---|---|
| 1.0 | 2 | `6.25e-17` |
| 1.0 | 1000 | `1.97e-19` |
| 3.2 | 2 | `2.68e-16` |
| 3.2 | 1000 | `4.33e-16` |

Escalar `r_min` não altera a estrutura de forma complicada — é congruência com
`D_c` **conhecido**. Toda a estrutura espectral herda essa simetria. É o
oposto de um ajuste: é uma simetria exata do problema.

---

## 3. Identidade 3: o determinante

```
det G(r) = r^(-2S) · det H ,    S = Σ_m (m + (c-1)/2)
```

Para `N=16` ordens 2..17, `c=6`: **`S = 192`**, expoente **`−384`**.

`det H` por Cauchy em aritmética exata (`Fraction`):

```
det H = ∏_{i<j}(m_i−m_j)² / ∏_{i,j}(m_i+m_j+5) = 1.302455e-195
ln det H = −448.739843
```

Verificação com **mpmath dps=80**, `det G` calculado diretamente (sem passar
por Cauchy):

```
r_min     ln det G exato     mpmath direto        dif
1.00      −448.739843        −448.739843          0.0
3.20      −895.389753        −895.389753         −9.31e-57
10.00    −1332.932518       −1332.932518         −3.02e-56
```

**Exato a 1e-55.** Sem aproximação.

### Aviso de precisão (L50 de novo)

`np.linalg.slogdet(H)` retorna `−388.99` quando o exato é `−448.74` — erro de
**60** em escala logarítmica, por subfluxo de autovalores (`cond(H) ≈ 1e18`).
Qualquer afirmação exata aqui **tem** que passar por mpmath ou `Fraction`.

---

## 4. A previsão que falhou

No #20 eu supus:

```
s_k(G) = r^-(m_k+(c-1)/2) · √(λ_k(H))        ← ERRADO
```

`D·H·D` é **congruência**, não similaridade. Similaridade (`D⁻¹GD`) preserva o
espectro; congruência não preserva nada.

| k | `s_k(G)` medido | previsão #20 | razão |
|---|---|---|---|
| 1 | 1.8520e-03 | 4.6632e-03 | 0.3972 |
| 2 | 5.5518e-05 | 3.2029e-04 | 0.1733 |
| 4 | 1.3749e-07 | 1.1230e-06 | 0.1224 |
| 7 | 3.6303e-11 | 1.6750e-10 | 0.2167 |
| 10 | 1.5924e-14 | 1.4429e-14 | 1.1036 |

A razão varia por um fator **9** e **cruza 1**. A previsão não tem valor
preditivo. Registrado.

---

## 5. O expoente 7.302 do #20, explicado

Se o autovetor dominante estivesse 100% localizado numa única ordem `m`:

```
s₁/s₈ = r^(m₈ − m₁) = r^7        (o expoente de D cancela)
```

**Expoente exato: 7.** O #20 ajustou 7.302.

O expoente local (derivada de `ln(s₁/s₈)` em `ln r`):

| `r_min` | expoente local | ordens com peso > 1% | peso máximo |
|---|---|---|---|
| 1.0 | −5.96 | 16 | 0.130 |
| 2.0 | −7.90 | 3 | 0.796 |
| 3.2 | −7.34 | 2 | 0.921 |
| 5.0 | −7.13 | 2 | 0.968 |
| 10.0 | −7.03 | 1 | 0.992 |
| 30.0 | −7.00 | 1 | 0.999 |
| 100.0 | **−6.998** | 1 | 0.9999 |

O expoente **tende a 7** conforme `D` domina e os autovetores localizam. Em
`r_min = 3.2` (ISCO) a mistura entre ordens vizinhas ainda acrescenta `+0.34`.

**O 7.302 não era ruído: era 7 (grau de `D`) mais a mistura da Hilbert.**

---

## 6. O que isso significa

A lei do #20 tem duas partes, e só agora estão separadas:

```
parte algébrica (EXATA):     det G(r) = r^(-2S) det H ,   S = Σ(m+(c−1)/2)
parte espectral (MISTURA):   s_k = √(eig_k(D H D))       — sem grade, mas não
                                                           em forma fechada
```

Para o **determinante** não há aproximação: é `r^−384 · det H` e ponto.

Para o **espectro**, a "lei de potência com expoente 7" é a *aproximação de
localização*, com erro ~5% em `r_min = 3.2` e erro → 0 conforme `r_min` cresce.

---

## 7. Prioridade

**Clássico:** a fórmula de Cauchy para `det(1/(xᵢ+yⱼ))` é de **1841**, e a
fatoração `D·H·D` de uma matriz de Hilbert graduada é álgebra elementar.

**O que pode ser nosso:** a *aplicação* a este problema — reconhecer que a Gram
das deformações de lei de potência projetadas, integrada de `r_min` ao
infinito, é exatamente uma Hilbert graduada, e que portanto toda a estrutura
(escala, determinante, condicionamento) é algebraica e calculável sem
simulação. Duas buscas não encontraram essa observação para bases de lei de
potência em relatividade.

**Honestamente:** isto é mais um **método de cálculo** do que uma lei nova. Mas
é um método que substitui 3 experimentos de grade por 3 linhas de álgebra, e
é o que permite afirmar o determinante com 55 dígitos em vez de "medir" com
`eigvalsh` e errar por 60.

---

## 8. Arquivos

- `experimento_21_algebra.py` — 5 partes
- `resultados/resultado_21.json`
- `scratch/probe_DHD.py` — a identidade e a refutação da previsão
- `scratch/probe_det_exato.py` — Cauchy em `Fraction`, e o aviso do `slogdet`
- `scratch/probe_expoente.py` — a explicação do 7.302 por localização
- `scratch/probe_lei_analitica.py` — a primeira tentativa (falhou, registrada)
