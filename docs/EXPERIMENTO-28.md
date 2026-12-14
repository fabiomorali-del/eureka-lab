# EXPERIMENTO #28 — A forma fechada do expoente, e três correções minhas

**Data:** 2026-12-14
**Código:** `experimento_28_forma_fechada.py` · **JSON:** `resultados/resultado_28.json`

> Este experimento tem **um** resultado verificado e **três** erros meus
> derrubados no caminho. O resultado verificado é pequeno; as correções são o
> que importa.

---

## 1. O resultado verificado: forma fechada do expoente

Caso **puro** — `W = r^(−a)` exatamente, sem constante, sem termo de
deformação em `u`:

```
Var = 1 / ∫_{rmin}^{rmax} r^(−a) · r^(−2m) dr
    = 1 / ∫ r^(−(a+2m)) dr

∫ = (rmin^(1−P) − rmax^(1−P))/(P−1),    P = a + 2m
Var = (P−1) / (rmin^(1−P) − rmax^(1−P))
    ~ (P−1) · rmin^(P−1)          para rmax ≫ rmin
```

```
Var = (2c·p_max + 2m − 1) · r_min^(2c·p_max + 2m − 1)          EXATO
```

Verificado quadratura vs álgebra:

| a | m | `a+2m` | expoente | numérico | fechada | razão |
|---|---|---|---|---|---|---|
| 3 | 2 | 7 | 6 | 5.999994e+18 | 6.000000e+18 | 0.9999990 |
| 3 | 3 | 9 | 8 | 7.999987e+24 | 8.000000e+24 | 0.9999984 |
| 6 | 2 | 10 | 9 | 8.999983e+27 | 9.000000e+27 | 0.9999981 |
| 6 | 3 | 12 | 11 | 1.099997e+34 | 1.100000e+34 | 0.9999972 |
| 7 | 2 | 11 | 10 | 9.999977e+30 | 1.000000e+31 | 0.9999977 |
| 7 | 3 | 13 | 12 | 1.199996e+37 | 1.200000e+37 | 0.9999968 |

**6/6 com razão 1.000000 a 1e−4.** Isto é validação de verdade: um lado é
quadratura numérica, o outro é álgebra.

Para o projeto (`c=2`, `p_max=1.5`, `m=2`): `a = 6`, expoente `= 6+4−1 = 9`.
**O 9 do #22 estava certo no assintótico.**

---

## 2. Correção 1 — a projeção **não** muda o expoente

Eu escrevi que o "+1" vinha da projeção FWL. **Falso:**

| m | cru | projetado | dif |
|---|---|---|---|
| 2 | 9.6998 | 9.7081 | **0.0084** |
| 3 | 11.6999 | 11.7061 | **0.0062** |

Diferença de `0.008`. A projeção muda a **constante** (o 43.9× do #27), não o
expoente. Minha afirmação inicial era falsa.

---

## 3. Correção 2 — `N` dependente de `r_min` inventa off-by-one

Eu usava `N = 60·ln(rmax/rmin)`. Isso faz `N` **depender de `r_min`**, logo
comparar dois `r_min` usa duas quadraturas diferentes:

| N | expoente | esperado |
|---|---|---|
| 200 | 11.0052 | 11 |
| 1000 | 11.0002 | 11 |
| 4000 | 11.0000 | 11 |

Com `N` **fixo**, mede `11.0000` (o certo para `a=6, m=3`). Com `N`
dependente, saía `12.0000` — off-by-one artificial.

**O #27 tem o mesmo defeito.** Os "expoentes locais subindo de 9.09 a 9.95"
estão **contaminados** por ele. A deriva que reportei como fenômeno físico era,
em parte, artefato da minha própria quadratura.

---

## 4. Correção 3 — a fórmula com `p_local` está refutada

Elaborei `β(r) = 2c·p_local(r) + 2m − 1` para explicar o 9.70:

| janela | `p_local` | predito | medido | erro |
|---|---|---|---|---|
| 1e1–1e2 | 1.4933 | 8.9731 | 9.8531 | **0.8800** |
| 1e2–1e3 | 1.4998 | 8.9991 | 9.8240 | **0.8249** |
| 1e3–1e4 | 1.5000 | 9.0000 | 9.7081 | **0.7082** |

**Refutada**, erro ~0.88. Motivo: `p_local` de `u = r^1.5 + 0.8` **nunca excede
1.5** (`r=1→0.83`, `r=10→1.46`, `r=1000→1.50`), então `2·2·1.5+4−1 = 9` é o
máximo — não pode produzir `9.70 > 9`.

---

## 5. Circularidade admitida

```
#27 reportou        : 9.7041
este experimento    : 9.7081
```

O sweep mede **o mesmo objeto** que o #27. Concordar não valida nada — é
recálculo.

**A única validação independente deste experimento é o caso puro da seção 1.**

Isto é uma armadilha em que eu caí na primeira versão do #28: montei uma
tabela de 27 combinações "com erro < 1%" e ia apresentar como confirmação da
lei. Era o mesmo cálculo repetido. A lei original (`2c·p_max + 2m`, sem o −1)
tinha nascido dessa tabela circular e estava errada em 1.

---

## 6. O que fica aberto

**Por que 9.70 e não 9?**

Pista medida: `W = (r^1.5 + 0.8)^(−4)` é **menor** que `r^(−6)` em `r`
pequeno (`0.0953` contra `1` em `r=1`). O peso é **suprimido** perto de
`r_min`, e o integral se comporta como se começasse em `r_min` maior — o que
dá expoente **efetivo** acima do assintótico.

A forma fechada para isso **não foi derivada**. Fica registrado como aberto.

---

## 7. Prioridade

**Clássico:** a forma fechada é integração elementar. `∫ r^(−P) dr = r^(1−P)/(1−P)`.
Nada novo.

**O que é meu:** o registro de que a deriva de expoente que reportei no #27 era
parcialmente artefato da minha quadratura, e que a "lei" que construí por cima
dela (`2c·p_max + 2m` sem o `−1`) foi refutada pela própria verificação.

**Honestamente:** o #28 é o experimento mais fraco da série em resultado novo
(um único resultado, clássico) e o mais forte em **correção de método**. Três
erros meus, todos pegos por mim, todos registrados.

---

## 8. Arquivos

- `experimento_28_forma_fechada.py` — 4 partes
- `resultados/resultado_28.json`
- `scratch/probe_offbyone.py` — onde o off-by-one apareceu
- `scratch/probe_local_exp.py` — onde a hipótese `p_local` morreu
