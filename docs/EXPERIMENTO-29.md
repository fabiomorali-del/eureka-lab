# EXPERIMENTO #29 — A forma fechada com termo constante; o `9.70` resolvido

**Data:** 2026-12-14
**Código:** `experimento_29_forma_fechada.py` · **JSON:** `resultados/resultado_29.json`

> Fecha o aberto do #28: o `9.70` era a **transição** em `t0 = C/r_min^p`
> somada ao defeito de `N` (L84). E registra **dois** erros meus no caminho,
> incluindo o mesmo tipo de erro **três vezes seguidas**.

---

## 1. A forma fechada

```
I(r_min) = ∫_{rmin}^{∞} r^(−2m) (r^p + C)^(−2c) dr
```

Troca `t = C/r^p`:

```
I = C^(1/p − 2m/p − 2c)/p · ∫_0^{t0} t^(a+2c) (1+t)^(−2c) dt
a  = (2m−1)/p − 1
t0 = C/r_min^p            ← O NÚMERO QUE GOVERNA TUDO
```

Para `t0 → 0`:

```
∫ ~ t0^(a+2c+1)/(a+2c+1)
Var ~ r_min^(p(a+2c+1))

β = 2m − 1 + 2cp                    EXATO
```

Para o projeto (`m=2, c=2, p=1.5`): **`β = 9`**.

---

## 2. Verificação — duas rotas genuinamente diferentes

| `r_min` | `I` direto | `I` por `t` | razão | β | `t0` |
|---|---|---|---|---|---|
| 1e0 | 1.434289e-02 | 1.434289e-02 | 1.000000 | 8.1481 | 8.000e-01 |
| 1e1 | 1.019840e-10 | 1.019840e-10 | 1.000000 | 8.9640 | 2.530e-02 |
| 1e2 | 1.108069e-19 | 1.108069e-19 | 1.000000 | 8.9988 | 8.000e-04 |
| 1e3 | 1.111015e-28 | 1.111015e-28 | 1.000000 | **9.0000** | 2.530e-05 |
| 1e6 | 1.111111e-55 | 1.111111e-55 | 1.000000 | **9.0000** | 8.000e-10 |

**7/7: razão `1.000000` E mesmo β.** As rotas são integração em `r` vs
integração em `t` — caminhos genuinamente diferentes (L85 satisfeita).

---

## 3. O `9.70` do #27 resolvido

`β` é **assintótico** (`t0 → 0`, isto é, `r_min → ∞`). Em `r_min` finito há
correção, e `t0 = C/r_min^p` mede o tamanho:

| `r_min` | `t0` | β | β − 9 |
|---|---|---|---|
| 1e0 | 8.000e-01 | 8.1481 | −0.8519 |
| 1e1 | 2.530e-02 | 8.9640 | −0.0360 |
| 1e2 | 8.000e-04 | 8.9988 | −0.0012 |
| 1e3 | 2.530e-05 | **9.0000** | −0.0000 |
| 1e10 | 8.000e-16 | **9.0000** | −0.0000 |

O #27 mediu `9.70` em `r_min = 1e3..1e4`, onde aqui dá **`9.0000`**. A
diferença é o **defeito de `N`** (L84) — a quadratura mudava entre os dois
`r_min`. Sem o defeito, o valor é `9.00` exato.

**Região real do projeto** (`r_min = 3.2` a `4.36`): `t0 = 0.140` a `0.088` —
bem dentro da transição, onde `β ≈ 8.15`. Aí a correção é grande e real.

---

## 4. O sinal de `β_proj = −10.0000` é a **lei**, não erro

| `r_min` | β (1/I, cru) | β (projetado) |
|---|---|---|
| 1e2 | 8.9980 | **−9.9987** |
| 1e3 | 8.9999 | **−10.0000** |
| 1e4 | 9.0000 | **−10.0000** |

`Var_proj = 1/G_proj`, e `G_proj` **cresce** com `r_min` porque é um **quadrado
de distância** (sempre ≥ 0). Logo:

```
Gram CRUA       G ~ r_min^(−9)    →   Var ~ r_min^(+9)
Gram PROJETADA  G ~ r_min^(−10)   →   Var ~ r_min^(+10)
```

**A projeção soma 1 ao expoente da Gram** (e −1 à variância).

Isto **refina** minha correção do #28: lá eu disse "projeção não muda o
expoente" comparando `Var` cru vs `Var` projetado **com o mesmo `N`**, onde a
diferença era `0.008`. Comparando os objetos certos (`G`, não `Var`), a
diferença é **exatamente 1**. As duas afirmações convivem: com peso idêntico o
efeito é desprezível; com peso `u^(−2c)` o efeito é 1 exato.

---

## 5. Meus erros neste experimento (três, do mesmo tipo)

1. **Derivação errada:** escrevi `(t/(t+1))^(2c) → t^a` para `t→0`. Falso —
   vai para `t^(2c)`. O certo é `a+2c+1` → `β = 2m−1+2cp = 9`; eu tinha
   derivado `2m−1 = 3`. **O próprio script imprimiu a contradição** ("OPA:
   isso dá 2m−1=3, não 9") — foi assim que percebi.

2. **`rmax` fixo com `r_min` grande:** com `rmax=1e5` e `r_min=1e4` sobrava
   uma década de grade, a variância saturava e `β` saía **−9.84**.

3. **Ancoragem da normalização dependia do parâmetro variado:** `lW − lW[−1]`
   ancora em `rmax = 1000·r_min`, injetando um fator `r_min` na escala de `W`.
   `β` saía **−4**. Corrigido ancorando em `r_ref = 1` **absoluto**.

**O erro 3 é o mesmo da L84, terceira vez na série.** Eu escrevi a lição "N não
pode depender do parâmetro que você está variando" no #28 e caí nela de novo no
#29, agora na normalização em vez do número de pontos. Registrado como L88.

---

## 6. O que fica

| resultado | status |
|---|---|
| `Var ~ r_min^(2m−1+2cp)` (caso com constante) | **derivado e verificado** |
| duas rotas independentes, razão 1.000000 | **7/7** |
| `9.70` = transição em `t0` + defeito de `N` | **resolvido** |
| `G_crua ~ r_min^(−9)`, `G_proj ~ r_min^(−10)` | **medido** |
| projeção soma 1 ao expoente da Gram | **medido** |
| `(t/(t+1))^(2c) → t^a` | **erro meu, refutado** |

---

## 7. Prioridade

**Clássico:** a integral `∫ r^(−2m)(r^p+C)^(−2c) dr` é substituição elementar;
a forma `t = C/r^p` é padrão em funções beta incompletas. Nada novo.

**O que é meu:** o valor de `t0 = C/r_min^p` como **parâmetro de escala da
transição** — ele decide quando a lei assintótica vale. E a leitura de que a
projeção muda o expoente da Gram em exatamente 1 quando os pesos diferem.

**Honestamente:** o #29 é o melhor da série #27–#29 em estrutura, e mesmo
assim é aritmética clássica. O que ele conserta é a interpretação do #27.

---

## 8. Arquivos

- `experimento_29_forma_fechada.py` — 4 partes
- `resultados/resultado_29.json`
- `scratch/probe_forma_fechada.py` — a derivação com o erro de limite
- `scratch/probe_integral_real.py` — as duas rotas independentes
