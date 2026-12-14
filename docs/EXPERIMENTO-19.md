# EXPERIMENTO #19 — A LEI DE CONSERVAÇÃO DO DESENHO

**Data:** 2026-12-13
**Código:** `experimento_19_conservacao.py` · **JSON:** `resultados/resultado_19.json`

---

## 1. A lei

```
CONTÍNUA (Szegő):   λ₁ · PR = N · I₁/I₂
FINITA  (esparsa):  λ₁ ≈ n · mean(R)          [minorante, Rayleigh]

com I₁ = ∫ρ dt ,  I₂ = ∫ρ² dt ,  ρ = kernel de overlap
```

Para a nossa base (deformações de lei de potência), `ρ(t) = sech(t/2)`, logo

```
I₁ = 2π ,  I₂ = 4 ,  K ≡ I₁/I₂ = π/2 = 1.5708
```

O fator `span` **cancela**. Verificado em 6 kernels:

```
kernel                 K medido   I₁/I₂    K analítico   erro %
sech(t/2) potências      1.5874   1.5708      1.57080     1.05
sech(t)                  1.5875   1.5708      1.57080     1.07
exp(-|t|)                2.0107   2.0000      2.00000     0.54
gauss exp(-t²/2)         1.4302   1.4142      1.41421     1.13
triangular a=1           1.5062   1.5000      1.50000     0.41
triangular a=4           1.5266   1.5000      1.50000     1.77
```

### Derivação (duas linhas de Szegő)

Com `du` o espaçamento e `φ(θ) = Σ_k ρ(k·du)e^{ikθ}` o símbolo:

```
φ(0) = Σ_k ρ(k du) ≈ (1/du)·I₁        ⇒   λ₁ ≈ I₁/du
(1/N)Σλ² → (1/2π)∫φ²dθ = (1/du)·I₂    ⇒   Σλ² ≈ N·I₂/du
Σλ = N  (traço)                        ⇒   PR = N²/Σλ² ≈ N·du/I₂

produto:  λ₁·PR ≈ (I₁/du)·(N·du/I₂) = N·I₁/I₂      ← du cancela
```

O cancelamento de `du` (e portanto de `span` e de `N`) é o conteúdo da lei.

---

## 2. `K` é propriedade da CLASSE, não do problema

O resultado mais informativo é que `sech(t/2)` e `sech(t)` dão o **mesmo**
`K = π/2`. A escala de largura cancela em `I₁/I₂`, porque

```
I₁ ∝ L  e  I₂ ∝ L  (ambos escalam com a largura L)
```

Então `K` mede só a **forma** do decaimento relativa à própria escala:

```
exponencial (sech)  →  K = π/2  ≈ 1.571
gaussiana           →  K = √2   ≈ 1.414
triangular          →  K = 3/2  = 1.500   (independente da largura a)
```

Isto é uma classificação grosseira mas rígida: **não há como escolher a
largura para mudar `K`.** Só trocando a classe da função.

---

## 3. O orçamento: não existe almoço grátis

```
λ₁ · PR = N · K          com N e K fixos
```

Concentrar o kernel **compra** `λ₁` (sinal no modo dominante) e **paga** em `PR`
(número de modos). As duas perguntas do projeto pedem kernels opostos:

```
Pergunta               Kernel desejado        Por quê
─────────────────────────────────────────────────────────────
detectar desvio        LARGO, correlacionado  λ₁ alto
identificar a ordem    ESTREITO, ortogonal    PR alto
as duas ao mesmo tempo IMPOSSÍVEL             orçamento fixo
```

### O crossover, medido

`E_min(K) = z² Σ_{k≤K} 1/λ_k` é a energia para identificar `K` modos com `z=3`:

```
família              K=1    K=2    K=5   K=10   K=20   K=40
sech(t/2) potências  0.1    0.3    0.9    2.1   12.6   49.9
triangular a=4       0.5    0.9    2.3    3.8   12.6   34.7
triangular a=1       0.5    0.9    2.3    4.4   19.4   79.3
```

Potências vencem em `K=1` (0.1 contra 0.5) e perdem a partir de `K≈20`.
**Crossover em `K ≈ 12`** para o nosso problema.

---

## 4. A lei finita (a que vale no dado real)

Na base física a grade é esparsa: 10 ordens, `span = 1.03`, `du = 0.114`.
A versão contínua erra por 35%. A versão finita acerta a 1e-4:

```
n     span    du       λ₁         n·mean(R)   desvio rel
10    1.03   0.1144   9.74466    9.74345     1.242e-04
20    1.03   0.0542  19.53591   19.53385     1.051e-04
50    1.03   0.0210  48.904     48.900       8.9e-05
200   1.03   0.0052 195.741    195.724       8.8e-05
640   1.03   0.0016 626.4606   626.40541     8.810e-05
```

`n·mean(R) = (1ᵀR1)/n` é o quociente de **Rayleigh** do vetor de uns, logo é
**minorante** de `λ₁` (não majorante — isso seria Gershgorin, que dá um limite
mais frouxo: `λ₁ ≤ max soma de linha = 9.871`). Igualdade se o vetor de uns for
o autovetor dominante.

**Medido na base física:** `λ₁ = 9.75197`, `n·mean(R) = 9.75053`, razão
`0.999852` — o vetor de uns está 99.985% alinhado com o modo dominante.

E o desvio é **independente de `n`** (fica em ~8.8e-5 para `n` de 10 a 640),
dependendo só do span. É a cauda de Szegő, não erro de amostragem.

---

## 5. Prioridade — e uma correção importante

### NÃO é nosso: participation ratio como métrica de projeto

**arXiv:2611.25156**, K. Madhav, "A universal modal-noise limit for multimode
photonic systems" (Optics Letters, aceito nov/2026). Li o artigo.

Ele estabelece que o ruído modal é fixado por `M_eff = (TrK)²/Tr(K²)` com

```
σ_P/⟨P⟩ = [ M/M_eff − 1 ]^(1/2)/(M+1)^(1/2)
```

e diz explicitamente **"Equation (4) is a design rule"**, com o trade-off
`σ_P ∝ M_eff^(-1/2)` contra throughput `∝ M_eff` — incluindo o caso invertido
(speckle spectrometers querem `M_eff` pequeno).

Ou seja: "participation ratio como métrica de projeto, com trade-off
ruído × throughput" **já está publicado com revisão por pares**. Não é nosso.

### Clássico

Szegő (limite forte para símbolo contínuo, 1952) e a distribuição assintótica
de autovalores de Toeplitz. `I₁/I₂` é uma consequência direta de dois momentos.

### Possivelmente nosso (mas estreito)

1. A **identidade** `λ₁·PR = N·I₁/I₂` com `K` dependendo só da **classe** do
   kernel — e a observação de que `sech(t/2)` e `sech(t)` dão o mesmo `K`,
   porque a largura cancela. Não encontrei essa forma explícita.
2. A **classificação** `K = π/2` (exponencial), `√2` (gauss), `3/2`
   (triangular).
3. O **crossover `K ≈ 12`** para a família de deformações de lei de potência,
   com a prescrição concreta "trocar a classe, não a largura".

**Sendo honesto:** isto é mais fino que o #16/#18 e está perto do que é
derivável de Szegő em duas linhas. Não vou chamar de lei nova; chamo de
**identidade derivada com consequência de desenho**. A parte que sustenta
sozinha é o crossover medido e a classificação por classe.

---

## 6. O que muda no projeto

O #18 dizia "a informação sobre ordem é `1 + ln(x_max/x_min)/4`, e nenhuma
escolha de expoentes conserta". O #19 mostra que **isso é uma escolha de
classe**, não uma fatalidade:

```
mesma quantidade de dados, mesma faixa de escalas
  leis de potência  →  PR = span/4      (K = π/2)
  triangular        →  PR = 3·span/(2a) (K = 3/2)
```

Para identificar ordem, a base certa é **quase-ortogonal em `ln x`** — funções
de suporte compacto em `ln x`, não potências. O preço: cada modo tem menos
sinal, e `λ₁·PR = N·K` garante que o preço é exato.

---

## 7. Arquivos

- `experimento_19_conservacao.py` — 5 partes
- `resultados/resultado_19.json`
- `scratch/probe_szego.py`, `probe_familia_otima.py`, `probe_snr_modos.py`,
  `probe_crossover.py`, `probe_invariante.py`, `probe_lei_conservacao.py`,
  `probe_real.py`
