# EXPERIMENTO #22 — A LEI DE PRECISÃO

**Data:** 2026-12-13
**Código:** `experimento_22_precisao.py` · **JSON:** `resultados/resultado_22.json`

> Consequência direta da identidade `G = D·H·D` do #21. Nada de novo é medido:
> tudo é derivado, e verificado em mpmath a 55 dígitos.

---

## 1. A lei

```
Var(ĉ_m) = σ² · r_min^(2m+c-1) · (H⁻¹)_mm
```

**Argumento (três linhas):**

```
Var(ĉ) = σ² G⁻¹
G = D H D          →   G⁻¹ = D⁻¹ H⁻¹ D⁻¹
D = diag(r^-(m+(c-1)/2))
→   (G⁻¹)_mm = r^(2m+c-1) · (H⁻¹)_mm
```

O fator `r^(2m+c-1)` é **exato** e não depende de `H` nem de `N`. É a diagonal
de `D⁻²` — e a **congruência preserva a diagonal**, ao contrário do espectro
(que é o que a L67 registra).

Como `(H⁻¹)_mm` não depende de `r_min`, a precisão da ordem `m` decai como
`r_min^(2m)` **exatamente**. Dobrar `m` dobra o expoente.

---

## 2. Verificação

`(G⁻¹)_mm / r^(2m+c-1)` tem razão **max/min = 1.0000** para todos os `m` e todos
os `r ∈ {1, 2, 3.2, 10}`:

| m | r=1.0 | r=2.0 | r=3.2 | r=10.0 | max/min |
|---|---|---|---|---|---|
| 2 | 2.12751396e+10 | 2.12751396e+10 | 2.12751396e+10 | 2.12751396e+10 | **1.0** |
| 5 | 5.852179446e+15 | 5.852179446e+15 | 5.852179446e+15 | 5.852179446e+15 | **1.0** |
| 8 | 1.292432433e+17 | 1.292432433e+17 | 1.292432433e+17 | 1.292432433e+17 | **1.0** |
| 11 | 2.63595943e+14 | 2.63595943e+14 | 2.63595943e+14 | 2.63595943e+14 | **1.0** |

E o expoente, por regressão em `ln r`:

| m | expoente medido | `2m+c−1` exato | erro |
|---|---|---|---|
| 2 | 9.000000 | 9 | 4.3e-46 |
| 6 | 17.000000 | 17 | 5.0e-46 |
| 11 | 27.000000 | 27 | 4.9e-46 |

Erro ~`1e-46` — o piso do mpmath a dps=60. **A lei é exata, não ajustada.**

---

## 3. Consequência de desenho

`Var(c_m)` cai pelo fator `(r₁/r₂)^(2m+c−1)` ao baixar `r_min`:

| m | 3.2 → 1.0 | 3.2 → 2.0 | 3.2 → 2.5 |
|---|---|---|---|
| 2 | 3.5e+04 | 6.9e+01 | 9.2e+00 |
| 4 | 3.7e+06 | 4.5e+02 | 2.5e+01 |
| 6 | 3.9e+08 | 3.0e+03 | 6.6e+01 |
| 8 | 4.1e+10 | 1.9e+04 | 1.8e+02 |
| 10 | 4.3e+12 | 1.3e+05 | 4.8e+02 |

> **ERRATA (Exp #26):** escrevi aqui que `r_min = 3.2` era o ISCO. **Não é.**
> Com `M = 1.5` e `a = 0.8` (parâmetros do projeto), `r_isco = 4.3600`. O `3.2`
> é apenas o piso da grade, e está 27% **abaixo** do ISCO. A fórmula e a tabela
> acima continuam válidas como álgebra; o que estava errado era a leitura
> física de `r_min`. Ver `docs/EXPERIMENTO-26.md`.

`r_min = 3.2` **não** é o ISCO — é o piso da grade. O ISCO real é `4.36`, e
a grade entra 27% dentro dele.

E o custo é **exponencial em `m`**: cada ordem adicional multiplica o requisito
de precisão por `r_min² = 10.24`.

---

## 4. Ordens utilizáveis

`Var(c_m)/σ²` (a ordem serve quando `σ < 1/√Var`):

| r_min | m=2 | m=4 | m=6 | m=8 |
|---|---|---|---|---|
| 1.0 | 2.1e+10 | 3.4e+14 | 3.9e+16 | 1.3e+17 |
| 2.0 | 1.1e+13 | 2.8e+18 | 5.1e+21 | 2.7e+23 |
| 3.2 | 7.5e+14 | 1.3e+21 | 1.5e+25 | 5.2e+27 |
| 10.0 | 2.1e+19 | 3.4e+27 | 3.9e+33 | 1.3e+38 |

**Não existe um "número de ordens" que seja propriedade só da base.** O corte
depende de `σ`, e é geométrico (fator `r_min² = 10.24` por ordem).

Sobre o posto = 7 do #20: o **mecanismo** é o mesmo (decaimento geométrico da
informação com `m`, fator `r_min²` por ordem). Mas o 7 vinha de um limiar ad hoc
(`s > 1e-8·s₁`), então a correspondência é **qualitativa**. Não apresento isto
como derivação do 7.

---

## 5. A lição de precisão, em ação

`cond(G) = 6.5e22`. `np.linalg.inv(G)` erra a diagonal de `G⁻¹` por **30%**:

| m | numpy | mpmath | erro rel |
|---|---|---|---|
| 2 | 5.2871e+14 | 7.4855e+14 | 2.9e-01 |
| 5 | 1.5370e+23 | 2.2109e+23 | 3.1e-01 |
| 11 | 8.4105e+27 | 1.1481e+28 | 2.7e-01 |

Em `cond ~ 1e30` ele troca o sinal. **A lei deste experimento só é visível
porque passei por mpmath.** Em float64, um erro de 30% na variância seria lido
como "a lei tem a constante errada" em vez de "o float errou".

É a L68 de novo, e agora com um caso concreto de quanto custa.

---

## 6. Prioridade

**Clássico:** `Var(β̂) = σ²(XᵀX)⁻¹` é GLS padrão. Nada disso é novo.

**O que pode ser nosso:** a *fatoração concreta* para esta base —
`G⁻¹ = D⁻¹ H⁻¹ D⁻¹` com `D` diagonal de expoente conhecido — que transforma
"condicionamento de matriz" em "expoente `2m+c−1`, exato, independente de
`N`". Duas buscas retornaram só GLS genérico; não achei a forma explícita para
bases de lei de potência.

**Honestamente:** é um resultado de **engenharia de estimador**, não de física
nova. Vale porque (a) é exato, (b) explica qualitativamente o teto de ordens
sem simulação, e (c) dá o preço em `r_min` — que é a única alavanca física.

---

## 7. Arquivos

- `experimento_22_precisao.py` — 5 partes
- `resultados/resultado_22.json`
- `scratch/probe_precisao.py` — a primeira tentativa (mal montada, registrada)
- `scratch/probe_Hinv.py`, `probe_Hinv2.py` — a busca pela forma fechada de
  `H⁻¹` (falhou: não é posto 1; a lei não precisa dela)
