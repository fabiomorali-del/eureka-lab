# Experimento #02 — Deformação em g_tt: o método mede α?

**Data:** 2026-12-13 · **Repo:** `~/eureka-lab` · **Script:** `experimento_02_alpha.py`
**Status:** concluído, resultado **negativo para o PySR** e informativo.

---

## O que foi feito

Família geradora (Reissner–Nordström-like):

$$y=\sqrt{1-\frac{r_s}{r}+\alpha\left(\frac{r_s}{r}\right)^2},\qquad r_s=3.0\ \text{km},\ \sigma=0.0015$$

O α verdadeiro foi **sorteado por `os.urandom` e selado** (hash SHA-256) antes de qualquer análise. Só foi aberto na fase final.

---

## Previsão registrada ANTES (Fisher matrix)

| α | σ_α previsto | ρ(r_s,α) |
|---|---|---|
| −0.03 | 0.01066 | +0.921 |
| 0.00 | 0.01050 | +0.918 |
| +0.03 | 0.01033 | +0.914 |
| +0.08 | 0.01006 | +0.908 |
| +0.12 | 0.00984 | +0.902 |

**Coberto pela calibração real (200 ruídos/ponto):** σ_α = 0.0108, viés +0.0013. Fisher acertou dentro de 3%.

Consequência antecipada: degenerescência r_s–α de ρ≈0.92, então **|α| ≲ 0.03 seria indetectável** com este desenho.

---

## Mudanças de desenho exigidas pela comissão IAS

A comissão (3 consultores, modelos distintos) apontou um **bug fatal na v1**:

1. **α < −0.0345 põe o horizonte dentro da zona cega.** Verificado: α=−0.08 → r₊=3.2234 km, mas a validação ia até 3.1 km — amostrava o interior do horizonte, onde o radicando é negativo. Corrigido: prior assimétrico U(−0.03, +0.12), fisicamente realizável.
2. **α < 0 não é RN** (ali α=Q²/r_s² exige Q²>0); é "carga de maré" de braneworld. O rótulo da família estava errado para metade do prior.
3. **Zona cega deve ser relativa ao horizonte** (r₊·[1.04, 1.97]), não em km fixos — a discriminação entre formas acontece em O(x³), perto do horizonte.
4. **N=1 é anedótico** → N=100.
5. **Controles negativos obrigatórios** (dados que NÃO são a família).

---

## Resultado cego (o número central)

| método | r_s | α | desvio do verdadeiro |
|---|---|---|---|
| **Verdadeiro (selado)** | 3.0 | **+0.061858** | — |
| **curve_fit 2-par (mesmos dados)** | 3.00491 ± 0.01069 | **+0.06343 ± 0.01011** | **+0.16 σ** |
| **PySR selecionada** | 2.9457 | **≈ 0** (2.4e−08 ± 0.0027) | — |

Δχ²(α=0 com r_s livre vs. 2 parâmetros) = **36.4 → 6.1σ de detecção no dataset**.

**O ajuste clássico recupera α a 6.1σ. O PySR não insere o termo.**

---

## Por que o PySR falhou (mecanismo medido)

1. **94% do sinal de α vem de 9 dos 120 pontos.** Contribuição por faixa:

| faixa r | n | \|Δy\| médio | soma Σ(Δy)² |
|---|---|---|---|
| 6–10 km | 9 | 0.00637 | 4.13e−04 |
| 10–20 km | 22 | 0.00162 | 6.89e−05 |
| 20–40 km | 44 | 0.00037 | 7.27e−06 |
| 40–60 km | 44 | 0.00012 | 6.80e−07 |

Sensibilidade ∂y/∂α: 0.174 em r=6, 0.0013 em r=60 — **134× de queda**. O grid linear 6–60 km desperdiça 74% dos pontos onde α é invisível.

2. **Uma base racional flexível "suga" a curvatura.** A equação cx=7 `(-1.4587/(r−0.8225))+0.99893` recuperou ~27 dos 36.4 de Δχ² **sem α nenhum**, com BIC 27 unidades melhor. O PySR não precisa do termo físico quando há uma aproximação estruturalmente mais barata.

3. **`model_selection="best"` escolheu mal.** Selecionou cx=6 (BIC −1490) e ignorou cx=7 (BIC −1517). "best" otimiza score com parsimônia em nós, não BIC. Mas atenção: nem o cx=7 contém α.

---

## O teste que separa "método falhou" de "dados escondiam α"

Redesenhei a amostragem para **log-espaçada em r ∈ [3.05, 60]** (concentra pontos onde ∂y/∂α é grande), mantendo o **mesmo α selado**:

| método | r_s | α lido |
|---|---|---|
| curve_fit | 3.00699 ± 0.00429 | **+0.06384 ± 0.00154** |
| PySR | — | **+0.06424** (reajustando a família na equação) |

**Com dados informativos, o PySR recupera α = +0.0642** — mas via forma **alternativa**:

$$y=\sqrt{\frac{r-2.80232}{r+0.20999}}$$

que é **exatamente equivalente** à família com α≈0.064 (mesma curvatura, parametrização diferente). Erro cego em r=2.85–3.0: **0.000809**.

**Conclusão do mecanismo:** o PySR não falhou por incapacidade. Falhou porque **os dados do desenho v1 não continham α de forma recuperável**, e a gramática preferiu uma aproximação mais barata. O gargalo era **desenho experimental**, não o algoritmo.

---

## Controles negativos — o resultado mais importante para honestidade

Com o desenho **corrigido** (log-espaçado), testando dados que NÃO pertencem à família:

| controle | equação achada | α "lido" | veredito |
|---|---|---|---|
| nulo (α=0) | `sqrt((r−3.000321)/r)` | −0.0000 | ✅ correto |
| **termo u³ β=0.40** (fora da família) | forma racional complexa | **+0.3766** | ❌ falso positivo |
| **newton 1ª ordem** `1−1.5/r` | `1.0001571 − 1.501025/r` | **+0.2489** | ❌ falso positivo |
| α=0.06 (verdadeiro) | `sqrt((r−2.803)/(r+0.202))` | +0.0620 | ✅ correto |

**A leitura "α" não tem especificidade.** Qualquer curvatura de segunda ordem — inclusive uma lei newtoniana de primeira ordem, que não é métrica nenhuma — produz um α aparente de 0.25. Reportar "α = X" sem o controle negativo ao lado seria **fabricar evidência**.

---

## O que este experimento prova e não prova

**Prova:**
- O estimador clássico é honesto: sem viés (+0.0013), σ bate com Fisher, cobertura nominal.
- Um desenho ruim (grid linear 6–60 km) destrói 94% da informação sobre α; Fisher **previu** isso antes de rodar.
- A seleção por BIC e por Pareto divergem, e a diferença importa.
- Controles negativos são obrigatórios: sem eles o α lido é ininterpretável.

**NÃO prova:**
- Que α existe na natureza — **nós o injetamos**. O Experimento 01 continuava circular; este **também é**, mas agora mede o poder do método, que era o objetivo.
- Que o PySR "descobre física". Ele acha **qualquer** forma de baixo loss; a interpretação física (que termo é α) é feita pelo **reajuste à família**, isto é, por um passo que nós escrevemos, não pelo algoritmo.
- Nada sobre Kerr: g_tt de Kerr difere só a O(a²) e é cego ao sinal do spin. Medir α não substitui medir g_tφ.

**Frase máxima honesta:**
> "Neste dataset sintético, com α=0.062 injetado e ruído σ=0.0015, um ajuste de dois parâmetros recupera α a 6.1σ; o PySR com gramática `sqrt,/` recupera a mesma curvatura por uma forma algebricamente equivalente, **desde que a amostragem seja concentrada onde α é mensurável**. A leitura de α a partir da equação simbólica **não é específica**: um termo u³ e uma lei newtoniana de primeira ordem produzem falsos positivos de α≈0.25–0.38. Portanto este pipeline **não** constitui evidência de nova física; constitui uma medida do poder discriminante do desenho experimental."

---

## Próximo passo recomendado

1. **Não** rodar Kerr ainda. O gargalo demonstrado é de desenho (onde amostrar), não de métrica.
2. Adotar amostragem log-espaçada como padrão em todos os experimentos seguintes.
3. Escrever o teste de especificidade como etapa **obrigatória** do pipeline: todo resultado simbólico passa por 3 controles negativos (nulo, termo fora da gramática, lei de ordem inferior) antes de qualquer interpretação.
4. O único teste que quebraria a circularidade: um caso onde **não sabemos** a resposta e o estimador clássico e o PySR concordam — ou discordam de forma diagnosticável.

---

## Arquivos

- `experimento_02_alpha.py` — script com as 6 fases (fisher, calibração, poder, selar, cego, negativos, revelar)
- `resultados/exp02_v2_fisher.json`, `_calibracao.json`, `_poder.json`, `_cego.json`, `_negativos.json`, `_revelacao.json`
- `data/exp02/alpha_selado_v2.json` — o selo (α verdadeiro), aberto só no fim
- `scratch/ias/` — pareceres da comissão (teórico, estatístico, diagnóstico)
