# eureka-lab

Laboratório de descoberta científica automatizada: regressão simbólica evolutiva
(PySR) propõe leis a partir de dados brutos, e o papel de físico teórico é
exercido por um agente LLM que interpreta a fronteira de Pareto — com a
honestidade de separar o que foi medido do que foi pressuposto.

A regra do laboratório: nenhuma "descoberta" é publicada sem (a) validação cega
fora da distribuição de treino, (b) controle estatístico do erro, e (c) uma
declaração explícita de quais hipóteses foram colocadas à mão.

## Experimento #01 — Planeta de Miller (*Interestelar*)

Uma sonda mede `r` (km) e a taxa de passagem do tempo própria `dτ/dt` perto de
um objeto compacto. O PySR recebe **apenas** os pares `(r, dτ/dt)` com ruído
gaussiano σ = 0.0015, treinados só em `r ∈ [6, 60] km`. Ele nunca vê a fórmula
verdadeira.

### Resultado

| | valor |
|---|---|
| Lei descoberta | `dτ/dt = sqrt((r − 3.001326) / r)` |
| Constante crítica deduzida | `r = 3.001326 km` |
| Verdade oculta | `r_s = 3.0 km` |
| Erro na constante | 0.0442 % |
| Erro na zona cega (r = 3.1–5.9 km) | **0.000336** |

### O achado metodológico

A fronteira de Pareto continha equações com **menor** erro de treino que a
vencedora. Elas erraram ~50× mais na extrapolação:

| cx | equação | erro treino | erro zona cega |
|----|---------|-------------|----------------|
| 1  | 0.931488 | 2.98e-03 | 0.392687 |
| 5  | 1.0050206 − 1.7077558/r | 7.45e-06 | 0.072999 |
| **6** | **sqrt((r − 3.001326)/r)** | **1.38e-06** | **0.000336** |
| 7  | 0.9991511 − 1.4647137/(r − 0.98695534) | 1.33e-06 | 0.017574 |
| 9  | 0.9991054 − 2.9258301/((r−1.9884012)+r) | 1.32e-06 | 0.017054 |
| 11 | ((r−1.9761555)/(r−1.6126144))^4 · 0.9988945 | 1.33e-06 | 0.020888 |

Menor erro de treino ≠ melhor lei. Foram os graus de liberdade espúrios
(os deslocamentos ≈ 0.987 e ≈ 1.988) absorvendo ruído dos 120 pontos. Só o teste
cego fora da distribuição separou lei física de ajuste de curva.

### Controles estatísticos

- Ajuste clássico de 1 parâmetro nos mesmos dados: `r_s = 3.001333 ± 0.003336 km`
- PySR: `3.001326 km` → desvio de **0.40 σ**: é ruído, não viés do PySR
- Monte Carlo (500 ruídos independentes): média `3.000023`, desvio `0.004141 km`
- Repetição com 3 seeds: `2.99865` / `3.00133` / `2.99870` — mesma forma funcional

### O que este experimento NÃO prova

Não é uma derivação da equação de Einstein. É a recuperação, por ajuste de curva,
de uma lei que já gerava os dados. Assumiu-se simetria esférica, estaticidade e
que a resposta estivesse no vocabulário do motor (`sqrt`, divisões). Por Birkhoff,
qualquer teoria com vácuo esférico produz essa mesma `g_tt`; um gravastar ou uma
estrela de bósons tem o mesmo exterior. A incerteza citada é estatística — erros
sistemáticos (calibração de `r`, spin não modelado, movimento da sonda) não estão
nela. Nenhuma massa foi medida por via independente: a relação `r_s = 2GM/c²` é
posta à mão.

Sobre o filme: a dilatação do Planeta de Miller (fator ~6×10⁴) **não** é sustentada
por estes números. Em `r = 3.1 km` o fator é ≈ 5.57.

### Próximo experimento (discriminador Schwarzschild vs Kerr)

`dτ/dt` só sonda `g_tt`, que em Kerr difere apenas a O(a²) e é cego ao sinal do
spin. O discriminador é o arrasto de referenciais: medir a frequência orbital
prógrada vs retrógrada no plano equatorial (em Schwarzschild `Ω₊ = Ω₋`; em Kerr
se separam por ΔΩ ∝ a), o raio do ISCO (6M para a=0, ~1M–9M para a=±1), ou a
precessão de um giroscópio embarcado (Lense–Thirring, nula se a=0).

## Experimento #02 — Deformação em `g_tt`: o método mede α?

Família Reissner–Nordström-like `y = sqrt(1 - rs/r + alpha*(rs/r)^2)`, `rs=3.0 km`,
`σ=0.0015`. O α verdadeiro foi **sorteado por `os.urandom` e selado** (SHA-256)
antes da análise e só aberto no fim: **α = +0.061858**.

### Resultado

| método | r_s | α | desvio |
|---|---|---|---|
| verdadeiro (selado) | 3.0 | +0.061858 | — |
| `curve_fit` 2-par, mesmos dados | 3.00491 ± 0.01069 | **+0.06343 ± 0.01011** | **0.16 σ** |
| PySR (`model_selection="best"`) | 2.9457 | **≈ 0** | falhou |

Δχ²(α=0) = 36.4 → **6.1 σ**. O estimador clássico recupera α; o PySR **não inseriu
o termo quadrático**, e nenhuma equação da fronteira continha a família correta.

### O mecanismo, medido

**94% do sinal de α vinha de 9 dos 120 pontos** (r = 6–10 km). `∂y/∂α` vale 0.174
em r=6 km e 0.0013 em r=60 km — fator **134**. Uma base racional flexível
(`cx=7: -1.4587/(r-0.8225)+0.99893`) absorvia 27 dos 36.4 de Δχ² **sem α**, com
BIC 27 unidades melhor que a equação selecionada.

Redesenhando a amostragem para `geomspace(3.05, 60)` com o **mesmo α selado**:

- `curve_fit`: α = +0.06384 ± 0.00154 (41 σ)
- **PySR achou a curvatura**, mas por forma algebricamente equivalente
  `sqrt((r-2.80232)/(r+0.20999))` → reajustada dá α = +0.06424; erro cego 0.000809.

**O gargalo era o desenho de amostragem, não o algoritmo.**

### Controles negativos — o achado mais importante

| dados gerados por | α "lido" | |
|---|---|---|
| α = 0 (nulo) | −0.0000 | ✅ |
| α = 0.06 | +0.0620 | ✅ |
| termo `u³`, β = 0.40 (**fora da família**) | **+0.3766** | ❌ falso positivo |
| `1 − 1.5/r` (newtoniano, **não é métrica**) | **+0.2489** | ❌ falso positivo |

**A leitura de α não é específica.** Qualquer curvatura de segunda ordem produz
um α aparente de 0.25–0.38. Reportar "α = X" sem esses controles ao lado seria
fabricar evidência.

### O que o #02 NÃO prova

Continua **circular**: nós injetamos α. O experimento mede o **poder discriminante
do desenho**, não a natureza. Não diz nada sobre Kerr (que exige `g_tφ`, e cujo
`g_tt` difere só a O(a²), cego ao sinal do spin).

Detalhe completo em `docs/EXPERIMENTO-02.md`; lições novas em `docs/LICOES.md`
(L12–L16).

## Experimento #03 — A assinatura angular quebra a degenerescência

O #02 mostrou que `α` não é específico. Dois consultores IAS independentes
convergiram no mesmo mecanismo: em Kerr, `α(θ) = r_s a² cos²θ`; qualquer
alternativa escalar tem `α` constante. Medindo em 5 ângulos, as hipóteses fazem
predições diferentes.

| caso | ΔAIC | veredito |
|---|---|---|
| dados de Kerr | **+24207** | KERR correto |
| escalar adversarial (idêntico a 40°) | **−17212** | ESCALAR correto |
| nulo (Schwarzschild) | — | c = −0.0023, correto |

`a = 0.7815 ± 0.0016` contra verdade 0.8, em 10/10 seeds. O viés de −2.4% foi
diagnosticado como **truncamento** (termo `−2Ma⁴/r⁵` ignorado): com dados
igualmente truncados recupera 0.8008.

## Experimento #04 — Taxa de falso positivo: o resultado negativo

Todos os anteriores geraram dados de uma física que **estava** na família. O #04
gera dados de física que **não está** e mede se o pipeline recusa.

| física (fora da família) | χ²_red (2p) | veredito |
|---|---|---|
| Hayward (regular BH) | 1.07 | **aceitou** |
| Bardeen (núcleo de vácuo) | 1.03 | **aceitou** |
| Simpson–Visser (bounce) | 0.96 | **aceitou** |
| Exponencial | 3.42 | recusou (correto) |

**75% de falso positivo** com 2 parâmetros; **100%** com um termo `β/r⁵` a mais.
`χ²_red ≈ 1` não valida nada — as três geometrias diferem do controle por 49–180σ
em r=3.1 km e passam do mesmo jeito.

## Experimento #05 — Extrapolação não salva

O painel IAS sugeriu validar por extrapolação (treinar em `[8,20]`, prever em
`[3.1,7]`), já que a família é truncamento de Laurent. Testado: **1 de 4**
separadas com 2 parâmetros, **0 de 4** com 3.

O achado maior: acrescentar `β/r⁵` degrada a extrapolação do modelo **correto**
de 4.3σ para **54.4σ**. Mais flexibilidade compra ajuste às custas da física.

## Protocolo obrigatório do pipeline

Todo resultado simbólico passa por estas etapas **antes** de qualquer
interpretação física. Ordem não é negociável.

1. **Previsão registrada antes.** Fisher matrix (ou equivalente analítico) para
   `σ` dos parâmetros e a correlação esperada. Gravar em JSON com timestamp.
   No #02 a previsão foi σ_α = 0.0105; a calibração real deu 0.0108 (3%).
2. **Selo real.** O parâmetro a recuperar é sorteado de `os.urandom`, gravado em
   arquivo com SHA-256 do dataset, e **não é lido** por nenhum código de análise
   até a fase final. Nada derivável dele (horizonte, massa, raio) pode ir para
   stdout antes da revelação — isso vazou parcialmente no #02.
3. **Amostragem informativa.** Log-espaçada em r, concentrando onde a derivada
   parcial do termo novo é grande. Grid linear desperdiça pontos (#02: 74%).
4. **Baseline clássico no mesmo dataset.** `curve_fit` com o número certo de
   parâmetros. Se o clássico vê o efeito e o PySR não, o problema é orçamento
   ou gramática — não os dados.
5. **Três controles negativos.** (a) nulo, (b) termo **fora** da gramática,
   (c) lei de ordem inferior. Sem eles o número não é uma medida: no #02 um
   newtoniano puro deu α aparente = 0.25 (#L15).
6. **BIC ao lado da escolha do PySR.** `model_selection="best"` não otimiza BIC
   (#L14); divergência é diagnóstico.
7. **Frase máxima honesta.** Escrever explicitamente o que o experimento não
   prova, inclusive a circularidade quando o gabarito foi fornecido por nós.

## Estrutura

```
experimento_01_interestelar.py      # telemetria, PySR, teste cego, gráfico
experimento_02_alpha.py             # deformação α: Fisher, selo os.urandom, controles
experimento_02_kerr.py              # cegueira ao spin: 3 versões, limite de Fisher
experimento_03_angular.py           # assinatura cos²θ: Kerr vs escalar, controle adversarial
experimento_04_falsos_positivos.py  # taxa de falso positivo contra física fora da família
experimento_05_extrapolacao.py      # validação por extrapolação: quantos termos, não qual física
experimento_06_assinatura_coeficientes.py  # sinal do spin por consistência algébrica
experimento_07_linearizacao.py      # a lei é exata na coordenada 1/Ω
experimento_08_*.py                 # linha de base exata até o ISCO (Kerr-Newman)
experimento_09_custo_informacao.py  # o teto do #04 era o limiar: lei E[chi²]=1+e² e custo e^-4
experimento_10_ruido_correlacionado.py  # AR(1): o custo e^-4 sobrevive a correlação
experimento_11_alpha_interpretacao.py   # α é base, não amplitude
experimento_12_teto_guardiao.py     # todo teto tem guardião
experimento_13_lei_projecao.py      # π(m): a lei de projeção
experimento_14_lei_escala.py        # e(m) = C·π(m)·(1.070 r_min)^-m
experimento_15_superposicao.py      # R(m,m+1) = √(1−1/(2m+7)²)
experimento_16_postos.py            # postos da Gram  (DERRUBADO pelo #20)
experimento_17_lei_identificacao.py # identificação      (DERRUBADO pelo #20)
experimento_18_modos.py             # modos             (DERRUBADO pelo #20)
experimento_19_conservacao.py       # conservação       (DERRUBADO pelo #20)
experimento_20_autocorrecao.py      # derruba o PR dos #16-#19: não é grandeza física
experimento_21_algebra.py           # G = D·H·D (Cauchy 1841)
experimento_22_precisao.py          # Var(ĉ_m) = σ²r^(2m+c-1)(H⁻¹)_mm
experimento_23_hankel.py            # G é Hankel; H é a matriz de Hilbert
experimento_24_capacidade.py        # ρ·r_min → 1/4 = Cap([0,1])
experimento_25_duas_rotas.py        # det G por quadro e por fórmula: 12/12
experimento_26_errata_isco.py       # ERRATA: r_min=3.2 NÃO é o ISCO (é 4.36)
experimento_27_modelo_real.py       # a Gram PROJETADA é a física (FWL, 1963)
experimento_28_forma_fechada.py     # 3 autocorreções (a forma (P-1) estava errada)
experimento_29_forma_fechada.py     # transição em t0 = C/r_min^p
experimento_30_auditoria.py         # AUDITORIA DE PRIOR ART: 9 itens não são nossos
experimento_31_ruido_multiplicativo.py  # β = 2m+2c·p_max (Harvey 1976 tem o termo)
experimento_32_encerramento.py      # PLACAR: 0 resultados novos em 11 experimentos
experimento_33_clustering_resolucao.py  # tentei um problema aberto e falhei
experimento_34_split_recursivo.py   # split com teste global: nao monotono
experimento_35_fronteira_deteccao.py  # cego N^(-1/4) vs informado N^(-1/2)
experimento_36_duas_etapas.py       # a particao cega NAO transmite (-0.28)
receitas.py                          # receitas PySR 2.x testadas (reuso)
docs/
  LICOES.md                          # 109 lições medidas — incluindo os erros cometidos
  EXPERIMENTO-02..36.md              # um documento por experimento
  TESTE-NAO-CIRCULAR.md              # desenho: as rotas para sair da circularidade
  ESTADO-DA-ARTE.md                  # varredura arXiv/GitHub: o que muda o roteiro
  TRILHA.md                          # comandos verificados nesta máquina
  referencias-verificadas.json       # 22 refs de agente, checadas na API do arXiv
resultados/
  resultado_01..36.json              # fronteiras, Fisher, vereditos
  experimento_01.png                 # lei descoberta vs verdade oculta
  parecer_thorne.md                  # parecer do físico teórico (agente LLM)
  ias/CONSOLIDADO.md                 # painel IAS: convergências, dissent, o que falhou
```

## Lições que este repo guarda

`docs/LICOES.md` registra **109 coisas** medidas aqui, incluindo erros meus que
foram corrigidos. As mais caras:

- **L91/L94 — busque o prior art ANTES de construir.** O #30 achou dois artigos
  de 2026 e dois de 1976 que cobrem os resultados centrais dos #27/#29/#31. Cada
  busca certa levava *uma* consulta; o custo de não buscar foi 11 experimentos.
- **L84/L88 — parâmetro de discretização não pode depender do que se varia.**
  Usei `N = 60·ln(rmax/rmin)` e ancorei o peso em `rmax`, os dois dependentes de
  `r_min`. O expoente saía errado por um inteiro — e o inteiro parecia física.
- **L85 — verificar contra o mesmo objeto não é validar.** Ia publicar 27
  combinações "com erro < 1%" que eram o mesmo cálculo repetido.
- **L95 — soma ≠ integral.** Derivei `(P−1)r_min^(P−1)` de uma integral quando o
  objeto é uma soma discreta; o expoente difere em 1. Publiquei o errado no #28.
- **L99/L100 — look-elsewhere e unidades.** Um limite derivado para *uma*
  comparação não vale para ~N; e BIC é `−0.5·k·log(n)` **só** para
  log-verossimilhança, não para χ². Errei os dois no #33.
- **L102 — teste o estatístico contra uma partição ALEATÓRIA antes de calibrar
  a penalidade.** Passei o #33 inteiro calibrando um χ² que caía igual com e
  sem estrutura. Custa 10 linhas e teria poupado 2 experimentos.
- **L104 — se você afirma uma propriedade no docstring, o código tem que
  verificá-la.** Escrevi "cresce monotonicamente"; o script imprimiu
  `monotono: False`. Propriedade afirmada e não testada é propaganda.
- **L93 — 55% de autocorreção é sintoma de pressa, não de rigor.** Seis dos onze
  experimentos da linha derrubam um anterior ou a si mesmos.

- li `equations_.iloc[-1]` (a equação mais **complexa**) e concluí que a forma era
  instável entre seeds; lendo o modelo **selecionado** ela é estável em 5/5 e a
  dispersão cai para 0.0027 km. Por isso `receitas.py` nunca expõe `iloc[-1]`.
- no #02 usei `1 − 2Mr/(r² + a²)` no equador, que é fisicamente errado — `Σ = r² +
  a²cos²θ` faz o spin desaparecer no equador. Medi antes de perceber.
- no #04 vi três `χ²_red = 0.76` idênticos e suspeitei de bug; não era bug, era a
  família de 3 parâmetros ajustando bem demais. Investigar salvou o experimento.

## Roteiro

**Feito (#01–#15):** #01 Schwarzschild via PySR · #02 cegueira ao spin ·
#03 assinatura angular · #04 taxa de falso positivo · #05 extrapolação ·
#06 sinal do spin · #07 linearização exata · #08 Kerr-Newman até o ISCO ·
#09 custo de informação · #10 ruído correlacionado (AR(1)) ·
#11 α é base · #12 todo teto tem guardião · #13 lei de projeção ·
#14 lei de escala · #15 superposição com interferência.

**Linha #16–#31 — a estrutura da Gram (ENCERRADA, ver #32).**
#16–#19 propuseram o PR como grandeza física; **#20 derrubou** (mesmo
subespaço, `V` diferente ⇒ PR de 1.0069 a 10.0000). A estrutura verdadeira é
algébrica: `G = D·H·D` (#21), com `H` a matriz de Hilbert (#23). Daí a lei de
precisão (#22), a taxa de capacidade (#24), a validação cruzada (#25).

Depois vieram **cinco autocorreções**:
- #26 — `r_min = 3.2` **não é o ISCO**; com `M=1.5, a=0.8` o ISCO é **4.36**
- #27 — a Gram **projetada** é a física (FWL 1963); a crua erra por 43.9×
- #28 — três erros meus; a forma `(P−1)r_min^(P−1)` estava **errada** (soma ≠ integral)
- #29 — o expoente só vale assintoticamente; transição em `t0 = C/r_min^p`
- #31 — `β = 2m + 2c·p_max`, e Harvey (1976) já tem o termo

**#30 — auditoria de prior art: 9 itens rebaixados. #32 — o placar: 0 resultados
novos em 11 experimentos.** Tudo em `docs/EXPERIMENTO-32.md`, com as fontes.

**#36 — fechei a via do pós-processamento.** Se o custo cego é `N^(−1/4)`,
um método em duas etapas recuperaria `N^(−1/2)`? **Não.** Na mesma amostra a
detecção dá **freq = 1.000 sempre** (o split foi escolhido para maximizar `z` —
testar depois é ler de volta o critério). Em amostra nova, expoente **−0.2823**,
praticamente o cego. A partição tem ~30% de erro de atribuição, e esse erro
depende só de `δ/se`, não de `N` (verificado: 0.303/0.305/0.302 em
N=100/400/1600). O `N^(−1/4)` é **teto real**, não defeito corrigível. Ver
`docs/EXPERIMENTO-36.md`.

**#35 — o achado mais sólido da linha.** O limite de resolução do paper
(`Δ ~ N^(−1/2)`, Eqs. 48–53) **não é o limiar do teste que eles usam**. Medi os
dois: o detector que **conhece** os grupos dá expoente **−0.4798**; o teste
**cego** de excess scatter dá **−0.2660**. A normalizada `Δ√N/σ` fica plana em
~2.4 no primeiro e cresce de 5.7 para 11.7 no segundo. Motivo: o teste cego
precisa superar a cauda de `χ²_{N−1}`, que cresce com `√(2N)`. Rebaixado —
`−1/4` é composição de χ² não-central (Cohen 1988) com a lei do paper, **não
lei nova**. Mas a distinção não está no paper, e muda a expectativa sobre
qualquer método automático. Ver `docs/EXPERIMENTO-35.md`.

**#33/#34 — ataquei o problema aberto do `arXiv:2609.21638` ("clustering que
extrai uma lei única quando os dados estão abaixo do limite de subgrupo").
Não resolvi.** O #34 achou por que as três tentativas do #33 falhavam: o
χ² dentro-de-grupo cai igual com partição real e com partição **aleatória**
(razão ~0.1 nos dois casos) — não mede estrutura, e nenhuma penalidade
conserta isso. O teste global, ao contrário, é calibrado (p=0.70 sem estrutura,
p=0.0004 com δ=0.02). O split recursivo sobre ele devolve 1 lei em 95% dos
casos sem estrutura e cresce com a separação, mas **não é monótono** (cai de
3.90 para 3.50 em δ=0.4). Ver `docs/EXPERIMENTO-33.md` e `-34.md`.

**Próximo — deliberadamente sem cálculo primeiro:** ler a seção *Open problems*
de 5–10 papers recentes antes de escolher o objeto. A lição L91/L94 é que
novidade vem de escolher onde computar, não de computar mais.

## Reproduzir

```bash
python3 -m venv .venv && source .venv/bin/activate
pip install numpy scipy sympy matplotlib pysr
python experimento_01_interestelar.py
```

A primeira execução baixa a linguagem Julia em segundo plano (2–5 min); a busca
em si leva ~22 s em 8 processos.

O parecer do físico teórico é gerado por um agente separado (`opencode run -m ...`)
com um prompt autocontido — o agente recebe os números medidos, não acesso ao
código, para que sua interpretação não seja contaminada pelo gabarito.
