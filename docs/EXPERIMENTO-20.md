# EXPERIMENTO #20 — AUTOCORREÇÃO: o PR do #16–#19 era da parametrização

**Data:** 2026-12-13
**Código:** `experimento_20_autocorrecao.py` · **JSON:** `resultados/resultado_20.json`

> Este experimento **derruba** parte do meu próprio trabalho publicado nos
> commits `d00f8bb` (#16), `abad5e4` (#18) e `677b3d3` (#19). Leia junto com
> eles: os números estão lá, a interpretação aqui.

---

## 1. O erro

Medi o *posto efetivo* (participation ratio) da matriz de Gram das
deformações `1/r^m` no #16, e herdei a ideia no #18 e #19. Concluí que a
família tem "posto ~1" e apresentei isso como propriedade **física**.

**É falso.** O `PR` não é invariante a reparametrização.

O subespaço `span{1/r², …, 1/r¹¹}` projetado é um objeto geométrico único, mas
posso parametrizá-lo por `T → T·V` com `V` invertível. A Gram vira `VᵀGV` e a
correlação muda. Medido, no **mesmo** subespaço:

```
parametrização                        PR      λ₁
monômios 1/r^m (canônica)         1.0507    9.7527
escala de coluna (diagonal)       1.0507    9.7527   ← única equivalência
ortonormal (QR)                   3.2835    4.2368
Gram-Schmidt (mantém a ordem)    10.0000    1.0000
Chebyshev no índice m             1.0257    9.8732
mistura aleatória (det ≠ 0)      1.0069    9.9657
```

**PR de 1.0069 a 10.0000** para o mesmo subespaço físico. O número não
significa nada sem fixar a base.

---

## 2. O que sobrevive

### 2.1 Os ângulos `R(m,n)` — invariantes

```
par (m,n)     R medido    R do Exp #16      dif
(2,3)        0.9958609      0.9958592    1.75e-06
(2,6)        0.9583355      0.9583148    2.07e-05
(3,5)        0.9897485      0.9897433    5.16e-06
(4,7)        0.9843164      0.9843059    1.05e-05
(2,11)       0.8807803      0.8806948    8.56e-05
```

A fórmula de Cauchy `R_mn = √((2m+c)(2n+c))/(m+n+c)` **sobrevive**. Ela fala
dos produtos internos de elementos **fixos** do espaço de funções — que são
geométricos e não dependem de como escrevo a base.

O erro do #16 foi **extrapolar de ângulos (invariante) para autovalores da
Gram de coeficientes (dependente de base)**.

### 2.2 O posto numérico — invariante robusto

`posto` = número de `s_k > 1e-8·s₁` do problema branqueado `A = √w · proj(1/r^m)`.

```
variável          valor     posto
n ordens           8..80      7      (todas)
peso c             0..10      7      (todas)
r_max            20..10000    7      (todas)
base r^p       0.5..3.0       7      (todas)
```

**Invariante a `n`, ao peso, a `r_max` e à base do modelo.** Isso sim é física
— ou pelo menos, é invariante a tudo o que tentei variar.

### 2.3 A lei do posto

Depende **só de `r_min`**, com um máximo:

```
r_min   posto    s₁/s₈
0.50      8     4.15e+07
0.80     10     7.83e+05
1.00     10     2.51e+05
1.30     10     4.36e+05
1.60      9     1.55e+06
2.00      9     8.13e+06
2.50      8     4.63e+07
3.20      7     3.00e+08
5.00      6     7.76e+09
10.00     5     1.06e+12
```

Máximo de **10** em `r_min ≈ 1.0`. Nosso caso `r_min = 3.2` (ISCO de Kerr,
fisicamente fixo) dá **7**. `r_max` não importa nada.

A razão de escala segue lei de potência limpa:

```
ln(s₁/s₈) = 10.958 + 7.302 · ln(r_min)        R² = 0.9997
```

O expoente **7.302 ≈ 7** é o índice do autovalor. Não é coincidência — é
contabilidade de expoentes: o peso `w = r⁻⁶` mais o decaimento `1/r^m`.

---

## 3. O veredito

### CAI (era artefato de base)

| resultado | por quê |
|---|---|
| #16 "a família tem posto ~1" | não é invariante; dá 1.0 a 10.0 |
| #16 `PR(N) = 0.918 + 0.0620 ln N` | idem |
| #18 `PR = ln(x_max/x_min)/4` | idem — vale só para grade uniforme em `ln x`, que é **uma** parametrização |
| #19 `λ₁·PR = N·I₁/I₂` | idem — é contabilidade de uma base específica, não lei física |

### FICA (invariante a base)

| resultado | por quê |
|---|---|
| #15 `R(m,m+1) = √(1 − 1/(2m+7)²)` | ângulo entre elementos fixos |
| #16 `R_mn = √((2m+c)(2n+c))/(m+n+c)` | idem |
| #16 `det R` fechado (Cauchy), independente de `a` e `b` | determinante de Gram normalizada com elementos fixos |
| #20 posto = 7 (`r_min=3.2`), máximo 10 em `r_min≈1` | invariante a `n`, peso, `r_max`, base |
| #20 `ln(s₁/s₈) = 10.96 + 7.30 ln(r_min)`, `R²=0.9997` | — |

---

## 4. O que aprendi (e o que isso custa)

Três experimentos construídos sobre um número que dependia da escolha de
coordenadas. Não é erro de aritmética — as contas estão certas. É erro de
**inferência**: tratar uma grandeza dependente de base como se fosse física.

A distinção que faltava:

```
produtos internos de elementos FIXOS  →  geométricos, invariantes
autovalores da Gram de COEFICIENTES   →  dependem de base, a menos que
                                          a base seja ortonormal
```

O #16 tinha os dois na mesma seção e eu não distingui.

**Regra para o futuro:** antes de reportar qualquer posto, número de modos
efetivos, ou entropia espectral, declarar a base **e** mostrar que o número
não muda sob `T → T·V` com `V` invertível aleatório. Se muda, não é resultado.

---

## 5. O que fica de pé no projeto

O projeto não perdeu o rumo — perdeu três afirmações secundárias:

- **#07** lei exata `1/Ω = r^1.5/√M + a` (resíduo 1.1e−14) — intacta
- **#08** reta até ISCO, Kerr-Newman quebra com `Q` — intacta
- **#09** `E[χ²_red] = 1 + e²`, custo `e⁻⁴` — intacta
- **#10** barra do OLS mente 3.23× sob AR(1) — intacta
- **#13/#14** lei `e(m) = C·π(m)·(1.070·r_min)^−m` — intacta
- **#15** `R(m,m+1) = √(1 − 1/(2m+7)²)` — intacta
- **#16** forma de Cauchy, `det` fechado — intacta (só o "posto ~1" cai)
- **#17** (outro agente) `N_id/N_det = 0.2508·e²/u` — intacta
- **#20** posto = 7, invariante — novo e sólido

O que muda na estratégia: **o número real é 7, não "~1"**. Não é
"a família é uni-dimensional, então não adianta adicionar ordens". É
"a família separa 7 ordens com `r_min = 3.2`, e isso não melhora com mais
ordens, mais dados, nem outro peso — só com `r_min` menor, que é fixado pela
física".

---

## 6. Arquivos

- `experimento_20_autocorrecao.py` — 5 partes
- `resultados/resultado_20.json`
- `scratch/probe_basedependencia.py` — o teste que revelou o erro
- `scratch/probe_invariante_real.py`, `probe_posto_real.py`, `probe_lei_posto.py`
