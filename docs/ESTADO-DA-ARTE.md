# Estado da arte — levantamento para o Projeto Eureka

Varredura em dez/2026: arXiv (179 papers triados), GitHub, e documentação oficial.
Objetivo: o que existe, o que é instalável aqui, e o que muda o nosso roteiro.

**Critério de inclusão:** só entra o que muda uma decisão. Levantamento por
levantamento é ruído.

---

## 1. O achado que mais importa: LLM como gerador de hipótese

O campo mudou de "regressão simbólica pura" para "LLM propõe a estrutura, busca
numérica testa". Cinco trabalhos independentes convergem nisso.

| paper | id | citações | ideia central |
|---|---|---|---|
| **LLM-SR** (ICLR 2025 Oral) | 2404.18400 | 205 | LLM gera *skeleton* de equação como programa Python; busca evolutiva otimiza parâmetros. Ganha dos baselines SR sobretudo em **out-of-domain** |
| **LLM-SRBench** (ICML 2025 Oral) | 2504.10415 | 109 | 239 problemas desenhados para impedir memorização: `LSR-Transform` (reescreve leis conhecidas em forma incomum) e `LSR-Synth` (sintéticos) |
| **SR-Scientist** (ICLR 2026) | 2510.11661 | 52 | LLM com interpretador de código: analisa dados, implementa a equação, submete, itera no erro. +6% a +35% absoluto sobre baselines em 4 disciplinas |
| **Physics-guided LLM Agent** | 2602.12259 | 27 | Agente guiado por conhecimento físico para descoberta de equações |
| **MOT-SR** | 2607.29561 | 1 | Multi-objetivo + ferramentas, LLM como núcleo |

**Por que importa para nós:** o Experimento #01 usou o LLM **depois** (interpretar
o resultado). O estado da arte usa o LLM **dentro do loop** (propor a forma).
É a diferença entre um parecerista e um pesquisador.

**Relevante e barato de replicar:** o `LLM-SR` tem repo MIT
(`deep-symbolic-mathematics/LLM-SR`, 291 stars) e aceita qualquer backend
OpenAI-compatible — inclusive o `opencode` que já temos.

---

## 2. Capacidades da PySR 2.x que não estamos usando

Verificado nesta máquina (PySR 2.7.3, 110 parâmetros de construtor):

| recurso | parâmetro | estado | medido aqui |
|---|---|---|---|
| Restrição dimensional | `X_units`, `y_units`, `dimensional_constraint_penalty` | existe | funciona; neutro no #01 (variáveis já adimensionais) |
| Template (impor forma) | `TemplateExpressionSpec` | existe | `sqrt(1-f(r))` → erro cego 0.000340, igual ao livre |
| Semente de hipótese | `guesses`, `fraction_replaced_guesses` | existe | funciona com literal; palpite errado ancora mal |
| Determinismo | `deterministic` + `parallelism="serial"` | existe | exige serial, senão `ValueError` |
| Operador diferencial | `combine="... D(f,1) ..."` | existe | permite descobrir **antiderivada** e montar PDE |
| N-ários | `operators={1:[...],2:[...],3:[...]}` | existe | `clamp` etc. |
| Loss customizada | `elementwise_loss` | existe | ex.: loss em espaço log + penalidade de sinal |
| Autodiff alternativo | `autodiff_backend="Enzyme"` | experimental | não testado |

**O item mais subestimado:** `D(f, 1)` dentro de template. Ele transforma
regressão em **descoberta de equação diferencial** — o passo que separa ajustar
`g_tt(r)` de descobrir uma *métrica* consistente.

---

## 3. O problema teórico central: gravidade é restrita por identidades

Três papers, em ordem de relevância:

**`Machine-learning hidden symmetries`** (2109.09721, 76 citações) — o mais
diretamente inspirador. Quantifica assimetria como violação de EDPs e minimiza
sobre transformações invertíveis (redes neurais invertíveis). Redescobriu a
métrica de **Gullstrand–Painlevé** a partir de Schwarzschild — uma simetria que
levou 17 anos para ser encontrada à mão. Tabela de operadores que usam:
invarância translacional, Lie, equivariância canônica, Hamiltonicidade,
modularidade.

**`Discovering interpretable physical models using symbolic regression and
discrete exterior calculus`** (2632-2153/ad1af2) — o mais importante
metodologicamente. A razão: em física, uma equação não pode ser qualquer função
que ajusta os dados; ela tem de satisfazer **identidades de conservação**. Usar
cálculo exterior discreto codifica isso como restrição estrutural.

**`Bayesian Symbolic Regression for Missing Physics`** (2603.14918) e
**`Bayesian symbolic regression: Automated equation discovery from a physicists'
perspective`** (2507.19540) — quantificação de incerteza, que hoje não temos.

**Lacuna identificada:** nos 179 papers, `symbolic regression AND Schwarzschild`
devolve **zero** resultados; `symbolic regression AND general relativity` não
devolve nenhum trabalho aplicado a métricas. A literatura aplica SR a
populações de buracos negros (GWTC-4, 2604.20941) e a equações de estado
(2511.08784, 2504.19962), mas não a descobrir a métrica. **Isso é espaço aberto.**

---

## 4. Dados reais disponíveis (verificado instalável)

| fonte | pacote | status nesta máquina |
|---|---|---|
| LIGO/Virgo/KAGRA strain pública | `gwosc` 0.8.3 | **instalado e respondendo** |
| Análise GW | `gwpy` | instala sem conflito (dry-run ok) |
| Kepler/TESS curvas de luz | `lightkurve` 2.6.0 | instala sem conflito |
| Relatividade em Python | `einsteinpy` 0.5.0 | instala sem conflito |

Nota: `gwosc.datasets.find_datasets(...)` devolve nomes de catálogo, não a
lista de eventos — a API mudou de assinatura (`run_datasets` → `_run_datasets`
privado; `query_events` agora quer string de `select`). Ver `docs/TRILHA.md`
para o jeito que funciona.

---

## 4b. O contraexemplo que devemos temer (Foucart 2025)

**`Disk mass predictions for binary neutron star mergers: limitations of
proposed symbolic regression models`** (2511.11887, François Foucart).

Reanalisa fórmulas de massa de disco obtidas por SR publicadas por outro grupo:
(a) o ganho sobre o modelo anterior vinha em boa parte de **usar outra métrica
de erro** no ajuste, não da forma simbólica; (b) **muitas das fórmulas dão
resultados não-físicos** quando usadas na faixa completa de parâmetros relevante,
o que as torna perigosas em pipelines de inferência.

**Por que é sobre nós:** o #01 produz uma fórmula que ajusta e extrapola bem
*naquele cenário*. Nada nele garante que a expressão se comporte fisicamente em
outros regimes — e publicar sem essa checagem é exatamente o erro que Foucart
expôs. Antes de qualquer resultado sair como "lei descoberta", testar o
comportamento nos limites e verificar se a expressão permanece física.

## 4c. Teste que fizemos e FALHOU (restrição de forma)

A ideia de que impor forma física eliminaria as equações overfitadas da fronteira
(o parecer do Thorne sugeriu isso, citando `Shape-constrained Symbolic Regression`,
2103.15624) **não se confirmou** no nosso caso.

Procedimento: augmentar o dataset sem revelar `r_s` — 4 pontos em `r =
200..1600` com `y = 1` e peso 5, mais 40 pontos pareados impondo monotonicidade.

| | equações com erro cego < 0.002 |
|---|---|
| baseline | **1 de 7** |
| com restrição de forma | **1 de 7** |

As equações de complexidade alta continuam presentes: cx=7 passou de erro cego
0.0173 para 0.0302, cx=9 aparece com 0.0304. A restrição **não podou nada** — só
mudou quais formas espúrias a busca preferiu.

**Conclusão honesta:** a ideia do paper não se transfere automaticamente. A
restrição de forma (segundo o paper) é implementada por aritmética intervalar e
descarte de soluções inviáveis *no passo de seleção* do algoritmo evolutivo. O
que testamos aqui foi uma aproximação via dados aumentados de um otimizador de
força bruta — que é uma coisa diferente e não impõe a restrição.

**Reabre se:** alguém implementar a restrição no passo de seleção (Operon tem
suporte a isso; a PySR não expõe). Aí o teste vale de novo.

## 5. Benchmarks — a régua que nos falta

Sem benchmark, "funcionou no #01" não é evidência de nada.

| benchmark | id / repo | uso |
|---|---|---|
| **LLM-SRBench** | 2504.10415, MIT | 239 problemas anti-memorização; é a régua do estado da arte para LLM+SR |
| **ERBench** | 2606.09276 | foco em recuperação de equação |
| **SRBench** | `cavalab/srbench`, 334★ | o clássico, para basear métodos não-LLM |
| **SymbolicArena** | 2609.35113 | destilação de benchmark + avaliação dinâmica |
| **DiscoverPhysics** | 2605.26087 | benchmark de *raciocínio* científico dos LLMs (não de ajuste) |

**Armadilha documentada:** `LSR-Transform` existe porque LLM + SR tende a
recitar leis memorizadas em vez de raciocinar. Qualquer avaliação nossa tem de
usar problemas transformados ou sintéticos, senão medimos memória do modelo.

---

## 6. O que NÃO vale a pena agora

- **KAN / KAN 2.0** (2408.10205): interessante, mas a promessa de
  interpretabilidade via nós simbólicos não superou SR em descoberta de
  equação nos benchmarks. Reabrir se aparecer benchmark onde KAN ganha de PySR.
- **Neural symbolic regression end-to-end** (SymbolicGPT, NeSymReS): precisa
  treino em larga escala de dataset sintético; nosso gargalo é física, não
  inferência em tempo real.
- **PDE discovery em geral** (EPDE, SymPlex, DeSyR): relevante só quando
  tivermos dados espaço-temporais. Para o #01 (1 variável) não agrega.

---

## 7. Roteiro recomendado

**#02 — Kerr (a pergunta que o #01 deixou aberta).** `dτ/dt` só sonda `g_tt`;
é cego ao sinal do spin. Discriminador: arrasto de referenciais. Medir
`Ω_prógrada − Ω_retrógrada` no plano equatorial (em Schwarzschild são iguais;
em Kerr separam-se por ΔΩ ∝ a), ou o raio do ISCO (6M em a=0; ~1M–9M em a=±1).
Fonte: o parecer do Thorne em `resultados/parecer_thorne.md`, e a literatura de
ISCO em Kerr.

**#03 — LLM no loop, não no fim.** Adaptar `LLM-SR` para propor a forma e deixar
a PySR otimizar. Medir contra o baseline puro no `LLM-SRBench` para saber se o
ganho é real ou ilusão de memorização.

**#04 — Restrição estrutural.** Só depois de ter métrica candidata: impor
`G_μν = 8πG T_μν` como restrição via `elementwise_loss` ou simetria, seguindo
`discrete exterior calculus`. Sem isso, qualquer "métrica descoberta" é ajuste
de curva — exatamente a crítica que o parecer do Thorne fez ao #01.

---

## Fontes primárias

arXiv, todas verificadas via API em 2026-12-13:
`2512.15920` (intro SR física, 2025) · `2508.20257` (SR em sistemas dinâmicos) ·
`2404.18400` (LLM-SR) · `2504.10415` (LLM-SRBench) · `2510.11661` (SR-Scientist) ·
`2109.09721` (hidden symmetries) · `2204.00887` (units equivariance) ·
`2507.18332` (Hi-π) · `2607.04156` (LLM controla busca) ·
`2602.12259` (physics-guided agent) · `2606.09276` (ERBench) ·
`2605.26087` (DiscoverPhysics) · `2604.20941` (GWTC-4 via SR) ·
`2511.08784` (BNS scaling laws) · `2504.19962` (raios de NS) ·
`1905.11481` (AI Feynman) · `2307.01876` (expansões assintóticas)
