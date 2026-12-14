# EXPERIMENTO #34 — Split recursivo com o teste global: 5/8 e não monótono

**Data:** 2026-12-14
**Código:** `experimento_34_split_recursivo.py` · **JSON:** `resultados/resultado_34.json`

> O #33 falhou três vezes tentando estimar `K`. O #34 achou **por que** as
> três falharam, e propôs um método que funciona melhor — mas **não resolve**
> o problema aberto.

---

## 1. O teste que matou a via do #33

Pergunta que eu devia ter feito primeiro: **o χ² dentro-de-grupo cai porque há
estrutura, ou cai sempre que eu particiono?**

Medi: partição por quantis vs partição **aleatória**.

| δ | K_true | χ² quantis | χ² aleatória | razão |
|---|---|---|---|---|
| 0.000 | 1 | 55.2 | 280.3 | **0.197** |
| 0.050 | 3 | 83.9 | 712.2 | 0.118 |
| 0.200 | 3 | 763.9 | 8304.5 | 0.092 |
| 0.400 | 3 | 3906.5 | 33119.7 | 0.118 |

A razão é **~0.1 tanto com quanto sem estrutura**. χ² dentro sempre "melhora"
com mais grupos, porque agrupar vizinhos reduz variância — não porque achou
`K`.

**O defeito era o estatístico, não a penalidade.** Eu passei o #33 inteiro
tentando calibrar uma penalidade para um número que não informa `K`. A L100
estava certa mas incompleta: o problema era anterior a ela.

---

## 2. O que funciona: o teste global é calibrado

| δ | K_true | χ² | gl | χ²/gl | p | veredito |
|---|---|---|---|---|---|---|
| 0.000 | 1 | 285.6 | 299 | 0.955 | 0.7023 | 1 grupo |
| 0.005 | 3 | 326.7 | 299 | 1.093 | 0.1302 | 1 grupo |
| 0.010 | 3 | 311.6 | 299 | 1.042 | 0.2957 | 1 grupo |
| **0.020** | 3 | **387.1** | 299 | **1.295** | **0.0004** | **ESTRUTURA** |
| 0.050 | 3 | 818.7 | 299 | 2.738 | 0.0000 | ESTRUTURA |
| 0.200 | 3 | 9251.9 | 299 | 30.943 | 0.0000 | ESTRUTURA |

Transição nítida entre `δ = 0.01` e `0.02`. O teste do paper **detecta**
corretamente. Ele só não diz *quantos*.

---

## 3. A proposta: split recursivo com o teste como bloco

```
divide(S, α):
  p = p_global(S)                       # H0: S é um grupo só
  se p > α / (#divisões até agora): return [S]
  corte = argmax da separação entre-grupos (scan 1D)
  return divide(esq) + divide(dir)
```

Correção de Bonferroni sobre os testes efetivamente realizados.

### Resultado: 20 réplicas por δ (N=300, T=40, σ=0.05)

| δ | K_true | K_médio | dp | moda | freq=1 | freq=2 | freq=3 | freq>3 |
|---|---|---|---|---|---|---|---|---|
| 0.000 | 1 | 1.05 | 0.22 | 1 | **0.95** | 0.05 | 0.00 | 0.00 |
| 0.005 | 3 | 1.15 | 0.36 | 1 | 0.85 | 0.15 | 0.00 | 0.00 |
| 0.010 | 3 | 1.35 | 0.48 | 1 | 0.65 | 0.35 | 0.00 | 0.00 |
| 0.015 | 3 | 1.70 | 0.46 | 2 | 0.30 | 0.70 | 0.00 | 0.00 |
| 0.020 | 3 | 2.00 | 0.00 | 2 | 0.00 | 1.00 | 0.00 | 0.00 |
| 0.050 | 3 | 2.00 | 0.00 | 2 | 0.00 | 1.00 | 0.00 | 0.00 |
| 0.100 | 3 | 3.90 | 0.30 | 4 | 0.00 | 0.00 | 0.10 | 0.90 |
| 0.200 | 3 | 3.90 | 0.30 | 4 | 0.00 | 0.00 | 0.10 | 0.90 |
| 0.400 | 3 | 3.50 | 0.59 | 3 | 0.00 | 0.00 | 0.55 | 0.45 |

---

## 4. Meu erro de leitura, registrado

No #34c eu declarei "**alvo 3** para todo δ > 0" e contei 5/8. **Estava
errado.** Com `δ = 0.02` e `se ≈ 0.03` por sistema, só **dois** grupos são
resolvíveis. Devolver `2` é o comportamento **certo** — é literalmente o que o
paper pede: *"extrair uma lei única quando os dados estão abaixo do limite"*.

O critério de sucesso não é acertar `K_true`. É:

1. **devolver 1 quando não há estrutura** → `freq(K=1) = 0.95` em `δ=0` ✓
2. **crescer com a separação real** → 1.05 → 1.15 → 1.35 → 1.70 → 2.00 → 2.00 → 3.90 → 3.90 → 3.50
3. **saturar perto do `K` verdadeiro quando δ é grande** → 3.50 em `δ=0.4` (verdadeiro 3)

---

## 5. O defeito que sobrevive: **não é monótono**

O script verificou e deu **`monotono: False`**. A sequência sobe até `δ=0.2`
e depois **cai**: `3.90 → 3.90 → 3.50`.

Isso é incoerente: mais separação deveria dar *mais ou igual* grupos, nunca
menos. A causa é o scan do corte — com `δ` grande, o corte ótimo escolhido por
máxima estatística não é o corte "verdadeiro", e o Bonferroni derruba uma das
divisões seguintes.

**Portanto minha afirmação de monotonia no docstring estava errada e o próprio
código a refutou.** Registrado.

---

## 6. Veredito

**Não resolvi o problema aberto do `arXiv:2609.21638`.**

O que entreguei:

| propriedade | status |
|---|---|
| devolve 1 sem estrutura | ✓ (0.95) |
| usa limite **derivado** (N, T), não threshold escolhido | ✓ |
| cresce com a separação | ✓ até δ=0.2 |
| monótono | ✗ **cai** em δ=0.4 |
| satura no K verdadeiro | parcial (3.50 vs 3) |
| sobreestima na faixa δ=0.1–0.2 | ✗ (+1) |

A diferença para o estado da arte é real e verificável: **BIC, silhueta,
gap e Distinguishability escolhem `K` por threshold arbitrário; aqui o
threshold é o limite de resolução do paper, que depende de `N` e `T`**. Mas
a saturação exata — e a monotonia — não estão resolvidas.

---

## 7. Prior art (buscado antes, L91/L94)

| método | threshold | limite derivado? |
|---|---|---|
| excess scatter (2609.21638) | derivado | ✓ mas só global (sim/não) |
| Distinguishability (arXiv:2404.15967) | escolhido (`Pmc`) | ✗ |
| BIC stopping para AHC | escolhido | ✗ |
| gap statistic | escolhido | ✗ |
| silhueta | escolhido | ✗ |

A lacuna do paper continua aberta. O #34 é uma tentativa documentada, não uma
solução.

---

## 8. Arquivos

- `experimento_34_split_recursivo.py` — método + 20 réplicas
- `scratch/probe_penal2.py` — o teste decisivo (quantis vs aleatória)
- `scratch/probe_split.py` — primeira versão (5/8, uma seed — inválido, L85)
- `resultados/resultado_34.json`
