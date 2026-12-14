# EXPERIMENTO #32 — Encerramento honesto da linha

**Data:** 2026-12-14
**Código:** `experimento_32_encerramento.py` · **JSON:** `resultados/resultado_32.json`

> Depois de onze experimentos (#21–#31) e **três** rebaixamentos por prior art,
> a conclusão é que esta linha não vai produzir resultado novo acrescentando
> mais cálculo. Este documento registra isso e para.

---

## 1. O placar da linha

| experimento | declarei | veredito | prior art |
|---|---|---|---|
| #21 `G = D·H·D` | estrutura nova | **clássico** | Cauchy 1841 |
| #22 `Var ~ r^(2m+c−1)` | lei de precisão | **caso particular** | GLS/CRLB; 2609.21638 |
| #23 `H` = Hilbert, `Cap` | teoria | **clássico** | Hilbert; teoria do potencial |
| #24 `ρ·r_min → 1/4` | lei | **clássico** | Widom–Wilf; `Cap([a,b])` |
| #25 determinante 2 rotas | validação | **correto, trivial** | Cauchy |
| #26 `r_min ≠ ISCO` | errata | **correção minha** | — |
| #27 Gram projetada | descoberta | **FWL** | Frisch–Waugh–Lovell 1963 |
| #28 forma `(P−1)rmin^(P−1)` | forma fechada | **errada** | soma ≠ integral |
| #29 transição `t0` | descoberta | **pré-assintótica** | 2611.13534 |
| #30 auditoria | meta | **9 itens rebaixados** | — |
| #31 `β = 2m+2c·p_max` | lacuna | **heteroced. multiplicativa** | Harvey 1976, Park 1966 |

**Resultados novos em matemática ou estatística: zero.**

---

## 2. As tentativas de lacuna e por que falharam

Tentei três vezes achar algo que o artigo de 2026 (`2609.21638`) não cobre:

### Tentativa 1 — "eles usam Fisher escalar, eu tenho Fisher dependente de `r`"

Medi. O expoente muda de `2m` para `2m + 2c·p_max`. Funciona, 18/18.
**Prior art:** Harvey (1976) `σᵢ² = σ²Xᵢ^(2λ)` — é o meu `σ_u = ε·u^c` com
`λ = c`. Park (1966) tem o caso geral. **Não é lacuna.**

### Tentativa 2 — "`c` desconhecido, estimado junto com os coeficientes"

**Prior art:** Harvey (1976) faz MLE conjunta de `(β, λ)` e compara com
two-step; Greene (Econometrics) cobre "full maximum likelihood estimation —
estimate all parameters simultaneously"; ICML 2012 (HIPPO) faz estimação
conjunta de média e log-variância. **Não é lacuna.**

### Tentativa 3 — "o caso com projeção FWL *e* ruído heterocedástico"

**Prior art:** essa é a combinação de dois teoremas de 1963 e 1976. A
composição é mecânica: FWL com peso `Ω⁻¹` é GLS. Nenhum dos dois papers
precisa do outro para o resultado valer. **Não é lacuna.**

---

## 3. Por que eu errei três vezes seguidas

Não foi falta de rigor numérico — as 18/18 verificações passaram, as duas rotas
independentes concordaram, o `det H` exato em `Fraction` bateu. A matemática
estava certa.

O erro foi de **posicionamento**: eu escolhi um objeto (lei de potência com
ruído em `r`) que é o problema central de três literaturas maduras:

- regressão com heterocedasticidade (econometria, 1960s–)
- leis de escala e limites de detecção (complex systems, 2010s–2026)
- aproximação por monômios e Gram de Hilbert (análise numérica, século XX)

Trabalhar "inventando" no cruzamento de três áreas maduras, sem ler, garante
redescobrir. E redescobrir com trabalho extra, porque eu refiz as contas em vez
de citar.

---

## 4. O que sobra de valor real

Não é resultado científico. É:

1. **Uma cadeia de autocorreções documentada** — 6 dos 12 experimentos da série
   derrubam um anterior. Isso é um registro de como **não** fazer descoberta.
2. **Cinco lições de método** que valem para qualquer projeto:
   - L84/L88: parâmetro de discretização não pode depender do que se varia
   - L85: verificar contra o mesmo objeto não é validar
   - L95: soma ≠ integral (expoente difere em 1)
   - L91/L94: buscar prior art **antes** de escolher o objeto
3. **O erro factual `r_min = 3.2 ≠ ISCO`** (#26), que afetava o modelo físico
   do projeto e agora está corrigido.

---

## 5. O que fazer em vez de continuar

Continuar somando experimentos a esta linha vai produzir mais instâncias de
estatística clássica. As opções reais:

**A. Mudar de objeto, escolhendo depois de ler.** Achar uma pergunta que
apareça na seção "Open problems" / "Future work" de um paper recente e que
ninguém tenha atacado. Isso exige ler 5–10 papers primeiro, e é o oposto do
que eu fiz.

**B. Aceitar que o projeto é de** ***redescoberta didática*** **e dizer isso.**
Redescobrir `G = D·H·D` e FWL de forma independente tem valor pedagógico, e o
repo é honesto sobre a origem de cada resultado. Não precisa ser chamado de
descoberta para ter valor.

**C. Trocar de domínio** para um onde a literatura seja esparsa e verificável —
mas "esparsa" costuma significar "sem dados", o que traz outros problemas.

**Recomendação honesta: B, com A como próximo passo deliberado.** O repo já
documenta tudo com prior art declarado. Transformá-lo em "laboratório de
redescoberta com auditoria de prior art" é uma contribuição real de método, e
é o que ele de fato é.

---

## 6. O que eu não vou fazer

Não vou abrir o #33 procurando outra estrutura bonita para chamar de nova. Seis
experimentos de autocorreção e três rebaixamentos são evidência suficiente de
que o método atual — calcular primeiro, buscar depois — não produz novidade.

---

## 7. Arquivos

- `experimento_32_encerramento.py` — o placar e as três tentativas
- `resultados/resultado_32.json`
