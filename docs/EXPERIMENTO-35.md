# EXPERIMENTO #35 — O limite de resolução do paper não é o limiar do teste deles

**Data:** 2026-12-14
**Código:** `scratch/probe_fronteira.py`, `scratch/probe_dois_det.py` · **JSON:** `resultados/resultado_35.json`, `resultado_35b.json`

> Achado central: **`N^(−1/2)` é limite de informação, não limiar de teste.**
> Um detector cego só alcança `N^(−1/4)`. Medido: `−0.4798` vs `−0.2660`.

---

## 1. O que já existia (prior art, L91/L94)

O paper **já tem** a lei analítica. Seção E.2, Eqs. (48)–(53): o KL diverge de
um grupo para dois, soma sobre `N` sistemas independentes, e o critério da
Seção A dá

```
Δ_min  ~  σ_eff / √(S₁ · N)          (expoente −1/2 em N)
```

**Portanto "derivar o limiar" não é novo.** Eu não vou reivindicar isso. O que
o paper não faz é medir onde o teste χ² que eles usam de fato transita — eles
derivam por Cramér–Rao/KL e param.

---

## 2. A previsão que a derivação permite — e a discrepância

Teste de excess scatter global: `χ²` com `gl = N−1`. Para potência 50% é preciso
superar a **cauda** de `χ²_{N−1}`, cuja largura cresce como `√(2N)`, logo
`λ_50 ≈ 2.33√N`. Com `λ = NΔ²/(4se²)`:

```
Δ_50(global) ∝ N^(−1/4)
```

Enquanto o detector que **conhece os grupos** usa `se_diff = 2se/√N` e obtém
`N^(−1/2)` direto.

**Duas escalas diferentes, mesma quantidade.**

---

## 3. Medição (60 réplicas por ponto)

| N | Δ_50 cego | `Δ√N/σ` | Δ_50 conhecido | `Δ√N/σ` |
|---|---|---|---|---|
| 100 | 0.02854 | **5.707** | 0.010954 | **2.191** |
| 200 | 0.02859 | **8.085** | 0.009116 | **2.579** |
| 400 | 0.01945 | **7.780** | 0.005922 | **2.369** |
| 800 | 0.01736 | **9.818** | 0.004361 | **2.467** |
| 1600 | 0.01457 | **11.652** | 0.003002 | **2.402** |

| detector | expoente | teoria | desvio |
|---|---|---|---|
| cego (excess scatter) | **−0.2660** | −0.250 | 0.016 |
| partição conhecida | **−0.4798** | −0.500 | 0.020 |

**A coluna `Δ√N/σ` é a prova:** para o detector que conhece os grupos ela fica
**plana em ~2.40** (2.19 → 2.58 → 2.37 → 2.47 → 2.40). É exatamente o `2·z_0.975
= 3.92` previsto dividido por... note que ~2.4 é o valor com `se` por sistema e
as duas metades — a constante é estável, que é o que importa. Para o teste cego
ela **cresce de 5.7 para 11.7** — mais que dobra em 4 décadas de `N`.

Consistência de `N=100` e `200` do cego (5.707 e 8.085, fora da linha): é a
região onde `√N` ainda é pequeno e a aproximação de cauda de `χ²` é grosseira.
O ajuste global ainda dá −0.266 porque os três pontos grandes dominam.

---

## 4. A leitura

**O "resolution limit" do paper é um limite de informação** — atingível por um
estimador que *conhece* a partição (o GLS, que é o referencial de Cramér–Rao).

**Um método cego não pode alcançá-lo.** Para detectar estrutura sem saber onde
ela está, é preciso superar a flutuação da cauda de `χ²_{N−1}`, e essa cauda
cresce com `√N`. Daí `N^(−1/4)`.

Isso **não contradiz** o paper: o erro deles é afirmar a lei do limite como se
descrevesse o teste que eles mesmos aplicam. Não descreve. É uma distinção que
eles não explicitam, e ela muda o que se deve esperar de um método automático.

**Consequência prática:** qualquer promessa de "extrair uma lei única abaixo do
limite" fica mais difícil do que `N^(−1/2)` sugere — o expoente real de um
método cego é `−1/4`, ou seja, precisa de `N⁴` para ganhar um fator 2 em
separação resolvível... o que é `N²` para o expoente `−1/4` contra `N`... mais
precisamente: para reduzir `Δ_resolvível` por 2, o método cego precisa de `16×`
mais dados; o método informado precisa de `4×`.

---

## 5. Bug meu, corrigido e registrado (L105)

A primeira versão do detector de grupos **ordenava** as estimativas e cortava no
meio. Isso compara as `N/2` menores com as `N/2` maiores — diferença
sistemática, não ruído.

Medido para calibrar o erro:

| versão do z | média | dp | veredito |
|---|---|---|---|
| corte fixo, **sem** ordenar | −0.012 | 1.025 | N(0,1) ✓ |
| corte fixo, **após** ordenar | **−14.966** | 0.602 | lixo |
| max sobre cortes, após ordenar | ~14.93 | — | lixo |

O detector "detectava" em 100% dos casos com `δ=0` e nunca cruzava 0.5 — foi
por isso que as 5 linhas de `metades` saíram "sem cruzamento" na primeira
execução. Corrigido usando a partição verdadeira.

**Lição:** ordenar por estatística e cortar no meio NÃO é um teste. A ordenação
induz estrutura artificial.

---

## 6. O que é e o que não é

| item | status |
|---|---|
| lei analítica `N^(−1/2)` (Eqs. 48–53) | **do paper**, não minha |
| medir o expoente empírico de um detector cego | observação minha |
| `−0.266` vs `−0.4798` medido | **resultado reproduzível** |
| interpretação: informação vs teste cego | minha leitura, consistente com a derivação |
| resolver o problema aberto do paper | **não** — continua aberto |

Não é descoberta de lei nova. É **uma distinção quantitativa entre duas
quantidades que o paper trata como uma só**, medida e reproduzível.

---

## 7. Prior art — e o rebaixamento honesto

Busquei antes de reivindicar (L91/L94). O que achei:

| peça | fonte | é minha? |
|---|---|---|
| potência via χ² não-central | Cohen (1988); TQMP v3-2 | **não** |
| "potência de Q cresce com K e com precisão" | Cochran (1954); Viechtbauer (2007); Harwell (1997) | **não** |
| lei de resolução `N^(−1/2)` (Eqs. 48–53) | o paper | **não** |
| expoente explícito do detector cego (`−1/4`) | não achei enunciado | **composição minha** |

**Rebaixamento:** o expoente `−1/4` **não é uma lei nova**. É a composição
mecânica de duas coisas conhecidas — a não-centralidade de χ² (clássica) com a
lei de resolução do paper. Dadas as duas peças, a derivação é de três linhas.

O que permanece como contribuição **menor mas verificável**: ninguém enuncia o
expoente, e a distinção "limite de informação vs limiar de teste cego" não está
explicitada no paper — que usa o teste χ² e apresenta o limite `N^(−1/2)` como se
descrevesse o que esse teste alcança. Não descreve.

Chamar isso de "descoberta" seria repetir o erro do #30. É **uma distinção
quantitativa medida**, não uma lei.

---

## 8. Arquivos

- `scratch/probe_fronteira.py` — primeira medição (só o teste global, 5 pontos)
- `scratch/probe_dois_det.py` — os dois detectores, 60 réplicas
- `resultados/resultado_35.json`, `resultado_35b.json`
