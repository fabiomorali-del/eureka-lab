# EXPERIMENTO #16 — A ESTRUTURA: a família de deformações tem posto ~1

**Data:** 2026-12-13
**Pergunta:** qual é a estrutura *completa* da matriz de correlação entre as
deformações de lei de potência `1/r^m`? Não só os vizinhos (`#15`), a matriz
inteira.

---

## 1. O resultado em uma linha

A matriz de correlação entre **todas** as deformações `r^-m`, medidas com o
peso correto `w ∝ r^-6`, é

```
R_mn = √((2m+c)(2n+c)) / (m+n+c)          c = expoente do peso (=6)
     = sech( ½ · ln((2m+c)/(2n+c)) )       identidade exata, dif 1e-16
```

e é uma **matriz de Hilbert deslocada**:

```
R = D H D ,   H_mn = 1/(m+n+c) ,   D = diag(√(2m+c))
```

O **posto efetivo** dessa família é ~1, e cresce só logaritmicamente:

```
PR(N) = 0.918 + 0.0620 · ln(N)            R² = 0.9886
```

400 ordens de deformação ocupam **1.27 dimensões**.

---

## 2. Por que isso é uma estrutura, e não uma curiosidade

### 2.1 Determinante fechado, independente do intervalo

`det R` tem forma de Cauchy e **não contém nem `r_min` nem `r_max`**:

```
det R = [ Π_{m<n} (m−n)² · Π_m (2m+c) ] / Π_{m,n} (m+n+c)
```

Verificado numérico vs fórmula, razão 0.99984 → 0.99007 para N=2..7 (o desvio
crescente é a correção assintótica de `∫r^-p dlnr ≈ a^-p/p`, que exige
`b ≫ a`).

Independência de intervalo medida (N=5, ordens m=2..6):

```
a=3.2  b=200      det = 1.154844e-18    fórmula = 1.158374e-18
a=5.0  b=200      det = 1.145575e-18    fórmula = 1.158374e-18
a=3.2  b=5000     det = 1.158367e-18    fórmula = 1.158374e-18
a=2.0  b=10000    det = 1.158365e-18    fórmula = 1.158374e-18
```

**Consequência:** a estrutura não é do experimento. Nenhum desenho de
observação a muda. É da família de funções.

### 2.2 A cauda é lenta — `n^(−1/2)`, não exponencial

Pela identidade `sech`, com `n ≫ m`:

```
R_mn → √(2(2m+c)) / √n
```

É por isso que `R(2,8) = 0.927` e não desaba. Ordens muito distantes ainda
correlacionam fortemente. Uma família com cauda exponencial teria posto
efetivo crescendo linearmente; esta não.

### 2.3 O posto não cresce — a família é essencialmente uni-dimensional

```
N      λ₁        λ₂         PR        PR/N %     λ₂/λ₁
2      1.9698     —         1.00415   50.207%      —
4      3.9698    3.010e-02  1.01524   25.381%   7.58e-03
10     9.7520    2.429e-01  1.05086   10.509%   2.49e-02
30    29.74      2.4e+00    1.12812    3.760%      —
100   ~99.6      ~10       1.21445    1.214%    1.04e-01
400     —         —         1.26881    0.317%      —
```

`λ₁` varia **linearmente** com `N` (1.97, 3.97, 9.75, 29.7, ~99.6) — é a
direção comum a todas as ordens. `λ₂` cresce muito mais devagar, e a razão
`λ₂/λ₁` ~ 0.1 mesmo em `N=400`.

A lei do PR:

```
PR = 0.91768 + 0.06201 · ln(N)        R² = 0.98862
resíduo máximo = 2.04e-02
PR(400) previsto 1.2892  vs  medido 1.2688
```

Escala absoluta: `PR(400) = 1.27`. **Não** é 400. Não é 40. É ~1.

---

## 3. A interpretação física: detectar é barato, identificar é caro — por geometria

Isto fecha o fio que vem do `#09`/L36 e do `#13`.

`#09` (agente paralelo) mediu que detectar desvio de Kerr é barato mas
**identificar a ordem** é caro e frágil — margens de BIC negativas para
Bardeen (−5.8) e Simpson-Visser (−6.4). Eu tinha atribuído a ruído de Monte
Carlo. **Não era.** O `#15` mostrou a correlação adjacente ~0.999; agora a
estrutura inteira mostra por quê:

- o **modo 1** carrega **97.5%** do sinal (`λ₁ = 9.75` de `Σλ = 10.0` em N=10).
  Todos os pesos com o mesmo sinal → é o sinal de **detecção**;
- o **modo 2** carrega **2.4%**. Atravessa zero em `m ≈ 6` → é a informação
  de **ordem**;
- do modo 3 em diante, `λ₃/λ₁ = 5e−4` e cai geometricamente.

Nenhum desenho experimental conserta isso. É a geometria da família: as ordens
não são parâmetros independentes, são **harmônicos de uma única direção**.

### 3.1 O que é acionável

O modo 2 tem um **zero** em `m ≈ 6`. Nos raios onde o perfil do modo 2 troca
de sinal, o experimento fica cego para a ordem. Isso é uma prescrição:
escolher o intervalo radial para evitar o cruzamento, ou medir uma segunda
grandeza cujo perfil de modo 2 não zere no mesmo lugar.

Perfil em `r`-espaço (N=10, ordens 2..11):

```
     r        modo1        modo2        modo3
  3.20   -4.397e-02   -7.084e-02   +5.361e-02
  5.22   -1.403e-02   -2.419e-02   +2.090e-02
  8.50   -4.828e-03   -8.599e-03   +7.918e-03
 13.86   -1.726e-03   -3.128e-03   +2.981e-03
 22.58   -6.305e-04   -1.153e-03   +1.121e-03
 36.81   -2.331e-04   -4.288e-04   +4.214e-04
 60.00   -8.677e-05   -1.602e-04   +1.585e-04
```

Os três modos decaem como `r^-2` aproximadamente — não se separam por raio.
A separação tem de vir da **forma**, não da distância.

---

## 4. O que é nosso e o que é clássico

Separação explícita, como sempre.

### Clássico (já existe na literatura)
- **Matrizes de Cauchy** `1/(x_i+x_j)` e seu determinante fechado: Cauchy 1841.
- **Matriz de Hilbert** `1/(i+j-1)`: clássica; posto efetivo crescendo como
  `ln N` é propriedade conhecida da matriz de Hilbert.
- **Participation ratio** como dimensão efetiva: padrão em teoria de matrizes
  aleatórias, neurociência e teoria de portfólio.
- **χ² não-central**, **R² parcial**, hierarquia de ordens em
  arXiv:2209.10564, potência 1/4 em arXiv:1603.08955: tudo já conhecido.

### Possivelmente nosso
1. **A identificação de que a matriz de correlação das deformações de lei de
   potência, com o peso correto `w ∝ r^−6`, é exatamente `R = D H D`** — Hilbert
   deslocada com `x_m = 2m+6`. Duas buscas web não retornaram essa forma nem
   em contexto de relatividade nem de estatística geral.
2. **A lei `PR(N) = 0.918 + 0.0620 ln N`** para esta família específica.
   A forma logarítmica é esperada de Hilbert; **a constante e a independência
   de `c` na inclinação** eu não encontrei.
3. **A consequência física**: detectar ≠ identificar **porque a família tem
   posto 1**, não porque o ruído é grande. Isso reinterpreta o resultado
   negativo do `#09` como um fato estrutural.
4. **A prescrição do zero do modo 2** como lugar de cegueira à ordem.

**Ressalva obrigatória:** isto é verificação de prioridade por busca, não
prova de novidade. Não publiquei em venue com revisão.

---

## 5. Hipóteses mortas (registradas para não voltarem)

### 5.1 `λ_{k+1}/λ_k → (√2−1)⁴ = 0.029437`

A constante **aparece** em `k=6` (razão 0.028751, /Q = 0.977) e parecia ser o
limite. **Não satura**: em `k=7..17` a razão/Q cai monotonicamente
(0.888, 0.797, 0.705, 0.614, 0.525, 0.439, 0.357, 0.278, 0.203, 0.132, 0.064).
A coincidência em `k=6` é acidente numérico.

**Lição:** uma razão que "bate" num ponto e não tende a ela não é limite. Testar
com `N` maior e ver a tendência, nunca aceitar o primeiro acordo.

### 5.2 `ρ_eff = det(R)^{2/(N(N−1))}` é a média geométrica das correlações

**Errado.** `det(A)^{1/N}` só é média geométrica do espectro se `A` for
diagonal, ou se for a identidade vezes escalar. Para matriz de correlação
geral com off-diagonais, não é. Foi um erro de definição, não de medida.

### 5.3 `R⁻¹` é Cauchy pura

É Cauchy **com pesos mais um termo**, e em `float64` o determinante estoura:
`det R = 1e−36` em N=7 e `0` (underflow) a partir de N≈25. A inversa numérica
vira lixo: diagonais que trocam de sinal (`−3.17e+12`, `−1.80e+14`) e razões
consecutivas sem sentido. Precisei de `mpmath` com 60–80 dígitos.

**Valores corretos** (mpmath, 60 dps), `(R⁻¹)_mm`:

```
N=4  m=2..5 :  8.18e+04  1.00e+06  1.37e+06  2.07e+05     cond=1.05e+07
N=6  m=2..7 :  9.02e+06  4.01e+08  2.81e+09  4.85e+09  2.04e+09  1.35e+08
N=8  m=2..9 :  3.78e+08  4.17e+10  8.23e+11  4.86e+12  1.00e+13  7.22e+12 ...
```

A diagonal de `R⁻¹` **não** é monótona — tem um máximo interior (m=5 em N=6,
m=6 em N=8). Identificar a ordem do meio de uma janela é o mais caro.

---

## 6. Erros meus neste experimento

Registro porque custaram tempo e devem ser evitados.

1. **Ajustei `Ω` em vez de `u = 1/Ω`.** A base é `span{r^1.5, 1}`; `1/Ω` está
   nela, `Ω` **não**. Com `Ω`, `χ²/dof` dava **105** mesmo sem sinal nenhum.
   Com `u`, dá `0.998`. Bug de espaço de ajuste, não de física.
2. **`c=0` e `c=2` pareceram dar ganho de 14–26×.** Eram descalibrados:
   `χ²/dof = 148049` e `53.6`. Um limiar em estatística desconhecida é
   arbitrário; ganho medido com limiar arbitrário não é ganho. Só `c=6`
   (o peso `1/σ_u²`) reproduz `χ²/dof = 1`.
3. **`det` em `float64`** — underflow silencioso virou `0.00000e+00` e
   produziu `ρ_eff = 0` para N ≥ 30. Precisão arbitrária obrigatória.
4. **`(√2−1)⁴`** — aceitei um acordo pontual como limite (5.1).

---

## 7. O que isto muda no projeto

O `#14` deu a lei de escala do custo: `e(m) = C·π(m)·(1.070 r_min)^−m`,
`N95 ∝ r_min⁴` por ordem (~105× por ordem com `r_min=3.2`). Isso diz **quanto
custa** cada ordem.

O `#16` diz **por que**: a família tem posto ~1. Não há "mais uma ordem" para
descobrir — há uma direção e seus harmônicos. Aumentar `N` não adiciona
informação (só `0.062·ln N` dimensões por década de ordens).

**Corolário para a estratégia:** parar de adicionar ordens. Se o objetivo é
identificar a estrutura, o caminho é **trocar a família de funções** (uma base
cujo gramiano não seja Cauchy) ou **medir uma segunda grandeza independente**.
Não é melhorar o ajuste das mesmas potências.

---

## 8. Arquivos

- `experimento_16_postos.py` — script completo (5 partes)
- `resultados/resultado_16.json` — resultados numéricos
- `scratch/probe_estrutura.py` — matriz completa + sech + det + espectro
- `scratch/probe_pr_lei.py` — PR(N), ajuste da lei
- `scratch/probe_espectro.py` — teste de `(√2−1)⁴` em 120 dígitos (falsificado)
- `scratch/probe_modos.py` — autovetores, perfis radiais
- `scratch/probe_inversa.py` — inversa em float64 (mostrou o underflow)
