# Lições validadas — e erros cometidos

Regra: cada lição aqui foi medida neste repositório, não copiada de tutorial.
Cada erro registra o número medido, o mecanismo e a condição de reabertura.

---

## L1. `model_selection="best"` ≠ `equations_.iloc[-1]`

**Medido.** Rodando 5 seeds e comparando as duas leituras:

| seed | equação selecionada (`m.sympy()`) | erro cego | erro do `iloc[-1]` | cx do `iloc[-1]` |
|---|---|---|---|---|
| 0 | `sqrt(0.99973124 - 2.9977636/r)` | 0.000289 | 0.024860 | 11 |
| 1 | `sqrt((r - 3.0013258)/r)` | 0.000336 | 0.022959 | 15 |
| 2 | `sqrt((r - 3.0013258)/r)` | 0.000336 | 0.029128 | 15 |
| 3 | `sqrt(0.9997456 - 2.9979389/r)` | 0.000260 | 0.024392 | 13 |
| 4 | `sqrt(0.999732 - 2.9978144/r)` | 0.000277 | 0.006107 | 12 |

O `iloc[-1]` é a equação **mais complexa** da fronteira de Pareto, não a
selecionada. Erra **20× a 85× mais** na extrapolação.

**Regra:** sempre `m.sympy()` / `m.predict(X)` (usa a selecionada). Para uma
candidata específica, `m.predict(X, index=<idx>)` com o índice explícito.

**Erro que isso causou aqui:** a primeira versão deste relatório afirmou
"5 seeds: erro médio 0.000324 ± 0.000018" lendo `iloc[-1]`, e concluiu que "a
forma da equação não é estável". As duas conclusões estavam erradas — a forma
selecionada é estável (`sqrt(1 - C/r)` em 5/5 seeds) e o erro médio real é
0.000299 ± 0.000031.

**Reabre se:** você quiser deliberadamente a fronteira inteira para análise de
trade-off — aí itere `modelo.equations_.iterrows()` e reporte o erro cego de
cada uma, como em `avaliar_fronteira()`.

---

## L2. Menor erro de treino perde para menor erro fora da distribuição

**Medido** (uma execução, 40 iterações):

| cx | equação | loss treino | erro zona cega |
|---|---|---|---|
| 6 | `sqrt((r - 3.001326)/r)` | 1.38e-06 | **0.000336** |
| 7 | `0.9991511 - 1.4647137/(r - 0.98695534)` | 1.33e-06 | 0.017574 (**52×**) |
| 9 | `0.9991054 - 2.9258301/((r-1.9884012)+r)` | 1.32e-06 | 0.017054 (**51×**) |

As duas de complexidade maior têm loss de treino **menor** e extrapolam ~50×
pior. Os deslocamentos espúrios (≈0.987, ≈1.988) absorvem ruído dos 120 pontos.

**Regra:** o conjunto de validação precisa ser escolhido onde o fenômeno é
crítico (perto do horizonte), não numa fração aleatória do domínio treinado.

---

## L3. O desvio na constante é ruído, não viés do PySR

**Medido.** PySR: `r_s = 3.001326`. Ajuste clássico de 1 parâmetro
(`scipy.optimize.curve_fit`) nos mesmos dados: `3.001333 ± 0.003336`.
Monte Carlo com 500 ruídos independentes: média `3.000023`, desvio `0.004141`.

`|3.001326 − 3.0| / 0.003336 = 0.40 σ`. O valor do PySR está no percentil 60.8
da distribuição de estimativas.

**Regra:** antes de chamar um desvio de "erro do método", compare-o com a
incerteza estatística do estimador clássico no mesmo dataset.

---

## L4. `deterministic=True` exige `parallelism="serial"`

**Medido.** `random_state=42, deterministic=True, procs=8` levanta
`ValueError: To ensure deterministic searches, you must set parallelism='serial'`.

Aviso que aparece sem isso: "Setting `random_state` without also setting
`deterministic=True` and `parallelism='serial'` will result in
non-deterministic searches."

**Custo medido** (serial, 40 iterações, 20 populações): `deterministic` deu
`r_s=2.998802`, erro cego 0.000235, cx=14 — tão bom quanto o paralelo. A busca
é estocástica de qualquer forma; para reprodutibilidade de artigo, pague o
serial.

---

## L5. `TemplateExpressionSpec` não exporta para SymPy

**Medido.** `m.sympy()` levanta
`ValueError: expression_spec=TemplateExpressionSpec(...) does not support sympy export`.

Colunas disponíveis em `m.equations_` com template:
`['complexity','loss','equation','score','julia_expression','lambda_format']`
(perde `sympy_format`).

**Regra:** com template, leia `equations_['equation']` e trate a raiz
numericamente, ou reconstrua a expressão à mão.

Template testado (`combine="sqrt(1 - f(r))"`, `maxsize=8`): achou
`f = (#1 + (3.001322 / #1)) - #1`, cx=7, erro cego **0.000340** — mesmo
desempenho, com a forma física imposta em vez de descoberta.

---

## L6. `guesses` precisa de literal numérico, não símbolo livre

**Medido.** `guesses=["sqrt(1 - c/r)"]` → erro de parse no Julia
(`_parse_guess_expression`). `guesses=["sqrt(1 - 3/r)"]` funciona.

E o palpite **não garante** o resultado: com `sqrt(1 - 1/r)` como semente a
busca convergiu para cx=9, `r_s=2.462383`, erro cego **0.016703** — 50× pior.
Palpite errado ancora a população no lugar errado.

**Regra:** use `guesses` para acelerar quando a forma é conhecida, e sempre
valide o resultado fora da distribuição — a semente não protege contra ajuste ruim.

---

## L7. Restrição dimensional funciona, mas não melhora este caso

**Medido.** `X_units=["km"], y_units=""` (adimensional) +
`dimensional_constraint_penalty=1e5`: `r_s=3.001333`, erro cego 0.000338, cx=14.

Praticamente idêntico ao baseline (3.001326 / 0.000336). Faz sentido: aqui as
duas variáveis já são adimensionais/da mesma unidade, então a análise
dimensional não poda nada.

**Onde vai importar** (Experimento #02+): `r` em km, `M` em kg, `c` em m/s →
a restrição passa a eliminar famílias inteiras de candidatas inválidas.

---

## L8. A primeira execução baixa o Julia (2–5 min)

**Medido.** `import pysr` na primeira vez: `real 2m40s`, com
`juliapkg` instalando `SymbolicRegression.jl`, `PythonCall`, `OpenSSL_jll`.
Execuções seguintes: a busca em si leva **~22 s** com `procs=8`.

Não confunda o bootstrap com lentidão do método. Em contexto de agente com
timeout, rode o bootstrap uma vez e mantenha o venv.

---

## L9. `m.sympy()` pode devolver raiz não resolvida por símbolo positivo

**Medido.** Com `sp.Symbol('r', positive=True)` o `sp.solve` devolveu lista
vazia para `sqrt((r-3.0013)/r)`; com o símbolo extraído da própria expressão
(`next(iter(eq.free_symbols))`) resolve `3.0013258` corretamente. O PySR
normaliza para `sqrt(r - a)/sqrt(r)`, cuja raiz o solver trata diferente.

**Regra:** extraia o símbolo da expressão, não o reconstrua.

---

## L10. Ameaça de publicação: fórmula que extrapola bem e ainda assim é perigosa

**Fonte.** Foucart, *Disk mass predictions for binary neutron star mergers:
limitations of proposed symbolic regression models* (arXiv:2511.11887).

Reanálise de fórmulas de SR publicadas por outro grupo, com dois achados:

1. O ganho atribuído à regressão simbólica vinha em boa parte de ter usado
   **outra métrica de erro** no ajuste dos parâmetros — não da forma simbólica.
2. **Muitas das fórmulas produzem resultados não-físicos** na faixa completa de
   parâmetros relevante, o que as torna perigosas em pipelines de inferência.

**Regra para nós:** "extrapolou bem na zona cega" não é suficiente. Antes de
chamar algo de lei descoberta, varrer os limites (`r → ∞`, `r → 0`, sinal,
monotonicidade) e verificar se a expressão permanece física em TODO o domínio
de uso pretendido — não só onde validamos.

---

## L11. Comparar métricas de erro só vale se o denominador for o mesmo

**Origem.** Mesmo paper (L10), achado 1. É a mesma armadilha que o manual do
karpathy-coding-rules registra: `0.000336` treinado em MSE e `0.017574` em MAE
não são comparáveis; e `loss` da PySR normaliza de forma diferente de `np.mean(abs(...))`.

**Medido aqui:** a coluna `loss` da PySR (1.38e-06) e o `erro_zona_cega`
(0.000336) usam escalas diferentes. Reportar "51× pior" exige comparar a MESMA
métrica nos dois conjuntos — o que fizemos (erro cego de cada candidata), mas
não podemos chamar de "51× pior no treino".

**Regra:** ao dizer "X vezes melhor/pior", diga a métrica e o conjunto de dados.
Comparar `loss` da PySR com erro absoluto médio é comparar coisas distintas.


---

## L12. Onde amostrar decide o que é descobrível (Experimento #02)

**Medido.** Família `y=sqrt(1-rs/r+alpha*(rs/r)^2)`, alpha=0.061858 selado por
`os.urandom`, sigma=0.0015, 120 pontos.

| desenho | alpha recuperável pelo curve_fit? | sigma_alpha |
|---|---|---|
| `linspace(6,60)` | sim, +0.0634 (6.1 sigma) | 0.0101 |
| `geomspace(3.05,60)` | sim, +0.0638 (41 sigma) | 0.0015 |

O grid linear tinha **94% do sinal de alpha em 9 dos 120 pontos** (r=6–10 km).
Sensibilidade `dy/dalpha = u²/(2y)`: 0.174 em r=6, 0.0013 em r=60 — fator 134.

**Regra:** amostrar em escala logarítmica de r, concentrando onde a derivada
parcial do termo novo é grande. Fisher matrix calculada ANTES do experimento
previu sigma_alpha=0.0105 e a calibração real deu 0.0108 (erro 3%).

**Reabre se:** o fenômeno não for multiplicativo em potências de 1/r.

---

## L13. PySR não "perde" o termo pequeno — ele acha algo mais barato

**Medido.** No dataset do #02, o PySR devolveu `sqrt((r-2.9457)/r)` (alpha=0
exato) e ignorou o termo quadrático, enquanto um `curve_fit` de 2 parâmetros no
MESMO dataset recuperava alpha a 6.1 sigma.

Mecanismo: a fronteira continha `cx=7: -1.4587/(r-0.8225)+0.99893`, com **BIC 27
unidades melhor** que a selecionada, que reproduzia **27 dos 36.4** de Δχ² **sem
alpha nenhum**. Uma base racional flexível absorve a curvatura a custo menor.

**Regra:** se o termo físico é pequeno, o PySR pode substituí-lo por uma
aproximação estruturalmente mais barata. Comparar sempre com um ajuste
paramétrico clássico no mesmo dataset. Se o clássico vê e o PySR não, o problema
pode ser orçamento/gramática, não dados.

**Verificado depois:** com amostragem log-espaçada, o PySR ACHOU a curvatura,
mas por forma **algebricamente equivalente e diferente**:
`sqrt((r-2.80232)/(r+0.20999))`, que reajustada dá alpha=0.0642.

---

## L14. `model_selection="best"` não otimiza BIC

**Medido.** Selecionou cx=6 (BIC −1489.7) e ignorou cx=7 (BIC −1517.2). O custo
em BIC de um nó a mais nesta escala é ln(120)≈4.8 unidades de chi², mas o score
interno do PySR conta **nós**, não parâmetros livres.

**Regra:** reportar BIC da fronteira ao lado da escolha do PySR. Divergência é
sinal de que a seleção "best" não é a melhor aproximação disponível.

---

## L15. Sem controle negativo, "alpha" não significa nada

**Medido** (desenho log-espaçado, todos os controles com a mesma gramática):

| dados gerados por | alpha "lido" pela família |
|---|---|
| alpha=0 (nulo) | −0.0000 ✅ |
| alpha=0.06 | +0.0620 ✅ |
| **termo u³, beta=0.40** (fora da família) | **+0.3766** ❌ |
| **1 − 1.5/r** (newtoniano, nem é métrica) | **+0.250000** ❌ |

A leitura de alpha **não é específica**: qualquer curvatura de segunda ordem
produz um alpha aparente de 0.25–0.38. Reportar "alpha=X" sem os controles ao
lado é fabricar evidência.

**Adendo (verificado em SymPy, apontado pelo painel IAS):** o caso newtoniano não
é "parece 1/4", é **identidade exata**:

```
(1 − 3/(2r))² = 1 − 3/r + (9/4)/r²  =  1 − 3/r + (1/4)·(3/r)²
```

isto é, `1 − 1.5/r` é a raiz quadrada da família com α = 1/4. Reajustar a família
a `1 − 1.5/r` devolve α = 0.250000 com diferença 0.0000. Consequência dura: o
limite de extremalidade `α ≤ 1/4` **não filtra nada** — ele é a fronteira de
bifurcação da própria parametrização, e a lei newtoniana de primeira ordem cai
exatamente nela. "Usar o limite físico como filtro" foi **descartado**.

**Regra do pipeline:** todo resultado simbólico passa por 3 controles (nulo,
termo fora da gramática, lei de ordem inferior) ANTES de qualquer interpretação
física. Sem isso, o número não é uma medida.

---

## L16. Selar com `os.urandom` funciona, mas cuidado com vazamento por log

**Medido.** `alpha` e `semente` sorteados de `os.urandom(8)`, gravados em
`alpha_selado_v2.json`, hash SHA-256 do `.npz` registrado. O processo de análise
nunca leu o JSON até a fase final.

**Falha residual encontrada:** o script imprimiu `r+ = 2.8013 km` ao selar, e
`r+` determina `alpha` por fórmula fechada. Vazou ~parcialmente qualitativamente
(alpha>0). Corrigir: imprimir só o hash.

**Regra:** nada derivável do parâmetro secreto pode aparecer em stdout antes da
revelação — nem quantidades "auxiliares" como horizonte, massa, ou raio.

---

## L17. A degenerescência não se quebra em `r`, quebra-se em `θ` (Experimento #03)

**Medido.** O #02 mostrou que qualquer curvatura de 2ª ordem é lida como `α`
(termo `u³` → 0.377, newtoniano `1−1.5/r` → 0.249). Tentar resolver com mais
amostras ou melhor algoritmo é o caminho errado.

A saída é mudar o que se mede. Em Kerr o coeficiente de segunda ordem é

```
α(θ) = r_s a² cos²θ
```

enquanto qualquer alternativa escalar tem `α` constante. A mesma medição, em
5 ângulos, separa as duas hipóteses:

| caso | ΔAIC |
|---|---|
| dados de Kerr | **+24207 a favor de Kerr** |
| escalar adversarial (α calibrado para ser idêntico a 40°) | **−17212 a favor de escalar** |
| nulo (Schwarzschild) | escalar, c≈0 |

`a` recuperado 0.7815 ± 0.0016 contra verdade 0.8, em 10/10 seeds (ΔAIC mínimo
19953).

**Regra:** quando um parâmetro é degenerado com uma família inteira de
alternativas, a solução raramente é mais dados do mesmo tipo — é um observável
com uma **assinatura que a alternativa não consegue imitar**. Procure a
dependência que só a hipótese correta tem (aqui: `cos²θ`) e meça-a.

**Reabre se:** o observável alternativo também tiver modulação angular
(então a assinatura não é exclusiva).

---

## L18. Truncamento diferente nos dois lados produz viés no parâmetro

**Medido.** Ajustando dados de Kerr exato com um modelo truncado em `1/r³`,
`a` sai **0.7811** em vez de 0.8 — viés de **−2.4%**, reprodutível em 10 seeds.

O teste que fecha o diagnóstico:

| dados ajustados com modelo truncado | `a` recuperado |
|---|---|
| Kerr **truncado** (sem o termo `−2Ma⁴/r⁵`) | **0.8008** (+0.0008) |
| Kerr **exato** (com o termo) | 0.7818 (−0.0182) |

O viés é o termo ignorado, não o algoritmo. Testar o ângulo de 80° como suspeito
deu 0.7813 nos dois casos — não era isso.

**Regra:** se você ajusta uma expansão truncada a dados gerados pela forma
fechada, o parâmetro carrega viés de truncamento. Ou iguale o truncamento dos
dois lados, ou inclua o termo seguinte e mostre que o valor estabiliza. Nunca
reporte o valor truncado como se fosse o exato.

---

## L19. Barras de erro do `curve_fit` não são a incerteza real

**Medido.** No #03, o `curve_fit` declara `σ_a ≈ 0.0016` por seed, mas a
dispersão real entre 10 seeds é 0.0021 e o viés sistemático é 0.019 — **8× a
barra declarada**. Reportar `a = 0.7815 ± 0.0016` sugere 12σ de desvio da verdade
quando o número real é um viés de truncamento de −2.4%.

A barra do `curve_fit` cobre só a propagação do ruído assumindo o modelo
correto. Não cobre erro de modelo, truncamento nem viés.

**Regra:** reporte sempre as duas coisas — a barra estatística **e** a dispersão
entre sementes/realizações. Se a segunda for maior, é ela que o leitor precisa
ver. E antes de chamar um desvio de "significativo", verifique se ele é
viés de modelo em vez de flutuação.

---

## L20. `chi2_reduzido ~ 1` não valida uma família (Experimento #04)

**Medido.** Três geometrias radicalmente diferentes — Hayward (regular BH),
Bardeen (núcleo de vácuo), Simpson–Visser (bounce) — ajustadas com a família
`y² = 1 − r_s/r + α/r³`:

| física | χ²_red | p-valor |
|---|---|---|
| Hayward | 1.07 ± 0.09 | 0.29 |
| Bardeen | 1.03 ± 0.08 | 0.41 |
| Simpson–Visser | 0.96 ± 0.08 | 0.62 |
| Schwarzschild (verdadeira) | 0.96 ± 0.08 | 0.62 |

Todas passam. A diferença entre cada uma e o controle verdadeiro é de **49σ a
180σ** em r=3.1 km, mas a família as absorve.

**Regra:** χ²_red ≈ 1 diz que o modelo não é grosseiramente incompatível, não que
ele seja o certo. Um bom ajuste é condição **necessária**, nunca suficiente.
Sempre rodar um controle adversarial vindo de uma física fora da família.

---

## L21. Cada parâmetro livre compra ajuste com poder discriminante

**Medido no mesmo desenho, só mudando o número de termos:**

| família | taxa de falso positivo |
|---|---|
| `1 − r_s/r + α/r³` (2 param) | **75%** |
| `1 − r_s/r + α/r³ + β/r⁵` (3 param) | **100%** |

O `β/r⁵` engoliu até a exponencial, que a família de 2 parâmetros recusava com
χ²_red = 3.42 (5/5 seeds).

**Regra:** ao reportar "a família ajusta os dados", diga quantos parâmetros livres
foram usados e qual a taxa de falso positivo medida contra alternativas. Uma
família com folga suficiente ajusta qualquer coisa — inclusive o que está errado.
Prefira a família **mais restrita** que ainda ajusta, e justifique cada termo
extra com física, não com χ².

**O que o pipeline consegue distinguir:** mudança de **classe funcional**
(potência → exponencial). Não distingue valores de parâmetros, geometrias
regulares, nem truncamentos diferentes.

---

## L22. Dois números independentes idênticos: investigar, não celebrar

**Medido.** Ao rodar o #04 pela primeira vez, três físicas diferentes deram
χ²_red = 0.76 **exatamente**. Suspeitei de bug e fui depurar.

**Não havia bug.** O χ²_red idêntico era real: a família de 3 parâmetros as
ajustava igualmente bem. O erro estava acima — eu comparava uma família de 3
parâmetros com o resultado do #02 de 2 parâmetros, medindo uma configuração
diferente da que queria testar.

**Regra:** quando dois resultados independentes coincidem em muitos dígitos, há
duas possibilidades — bug ou degenerescência real. Investigue as duas antes de
reportar qualquer uma. Aqui, suspeitar de bug foi o que revelou o erro de desenho.

---

## L23. Extrapolação separa CLASSE, e detecta sobre-parametrização (Exp #05)

**Medido.** Treinando em `r=[8,20]` e prevendo em `r=[3.1,7]` (o parecer IAS
propôs isso como o teste que o χ² não faz):

| física | 2 params: erro perto | 3 params: erro perto |
|---|---|---|
| Hayward | 5.0σ | 54.2σ |
| Bardeen | 3.4σ | 51.6σ |
| Simpson–Visser | 3.7σ | 53.5σ |
| Exponencial | **22.4σ** | 76.9σ |
| **Schwarzschild (verdadeiro)** | **4.3σ** | **54.4σ** |

Nenhuma geometria exótica extrapola pior que o controle, exceto a exponencial —
que muda de classe funcional. **1 de 4 separadas** com 2 parâmetros, **0 de 4**
com 3.

**O achado maior está no controle:** o Schwarzschild verdadeiro passa de 4.3σ
para **54.4σ** só por ganhar um termo `β/r⁵`. Um parâmetro a mais absorve ruído
dentro da janela e inventa estrutura fora dela.

**Regras:**
1. Se sua família extrapola pior do que o ruído justifica, você tem termos
   demais. Compare contra um modelo mais restrito, não contra zero.
2. Use o erro de extrapolação para escolher **quantos termos**, nunca **qual
   física**.
3. More flexibility = worse physics is the normal case, not the exception.

---

## L24. Hook global em venv: use `.pth`, nunca `sitecustomize.py`

**Medido** no venv compartilhado `~/eureka-lab/.venv` (Python 3.12.3).

**O problema.** O default de uma biblioteca abria abas no navegador do usuário
(`EGraph.saturate(visualize=True)` → `webbrowser.open("data:text/html;base64,…")`,
ver L25). A correção local é passar `visualize=False`, mas a defesa em
profundidade para um venv **compartilhado por vários agentes** é neutralizar
`webbrowser` no ambiente.

**A armadilha.** A primeira tentativa natural é um `sitecustomize.py` dentro de
`site-packages/` do venv. **Ele nunca roda.**

```
ordem de sys.path:  ... /usr/lib/python3.12  ANTES  <venv>/lib/.../site-packages
```

O `site` importa `sitecustomize` pelo nome — e o primeiro encontrado vence. Se
existe `/usr/lib/python3.12/sitecustomize.py` do sistema, o do venv é sombra
permanente. Medido: o hook não executa; nenhuma mensagem, nenhum erro.

**A solução.** Um arquivo `.pth` em `site-packages/`, porque o `site` processa
**todos** os `.pth` de todos os `site-packages` que estão no `sys.path`, sem
shadowing. Uma linha: `import _eureka_nobrowser` (o módulo faz o monkeypatch).

```python
# <venv>/lib/python3.12/site-packages/_eureka_nobrowser.pth
import _eureka_nobrowser
```

**Verificado.** Com `EUREKA_ALLOW_BROWSER` não definido, `webbrowser.open(...)`
retorna `False` e registra em `~/.hermes/blocked-browser.log`. Com
`EUREKA_ALLOW_BROWSER=1`, passa.

**Regra:** para hook global de processo em venv, `.pth`; `sitecustomize.py` só
funciona se não houver um do sistema adiante no `sys.path` — e você não controla
isso numa máquina que não é sua.

**Escopo honesto:** interceptar `webbrowser.open` só cobre o caminho que passa
por ali. Se a biblioteca chamar `subprocess` com `xdg-open`, ou `os.startfile`,
a guarda não vê. É defesa em profundidade, **não** é a correção — a correção é o
flag certo na chamada (`visualize=False`). E note o custo escondido: o
`visualize=True` também **serializa o e-graph a cada passo**, o que é CPU
desperdiçada mesmo quando a aba é bloqueada.

---

## L25. Um módulo pode estar "testado" e nunca ter rodado

**Medido** em `egraph_classes.py`, 2026-12-13. Três bugs simultâneos, e o
primeiro mascarava os outros dois.

| # | local | mecanismo | efeito observável |
|---|---|---|---|
| 1 | `:75` `E(i64(i + j))` | `egglog/runtime.py:321` faz `assert isinstance(args[0], int\|float\|str\|bool)`; `i64` não passa | `AssertionError` no **registro** de `REGRAS_BASICAS` |
| 2 | `provar_iguais` | `eg.check(ea == eb)` sem `eg.let()` — as expressões não pertencem a e-graph nenhum | `check` falha **sempre**, inclusive para dois lados idênticos |
| 3 | `REGRAS_BASICAS` | falta `a*(b/c) → (a*b)/c` | o exemplo do próprio docstring não é provado |

**O ponto epistemológico, que é o motivo desta lição existir:**

O `docs/EGRAPHS-AVALIACAO.md` concluía "egglog não provou em nenhuma das 4
configurações, SymPy ganha por 37×". O veredito **estava certo**, mas por um
caminho que não era o documentado: os números daquela tabela vieram de um script
descartável (`t_egglog_rules.py`, classe `E` própria com `f64`), **não** do
módulo do repositório. O módulo nunca rodou. A tabela era reprodutível; o
caminho de código citado ao lado dela não era.

**Regras:**
1. Toda conclusão medida cita **o arquivo que a gerou** — se o número veio de um
   scratch, ou o scratch entra no repo ou a citação muda.
2. Um módulo sem teste de fumaça é uma hipótese, não uma ferramenta. Um teste
   de 5 linhas (`test_egraph_classes.py`) teria pegado os três bugs.
3. Bug no **registro** (decorator, schema, import-time) esconde bugs no uso:
   nada depois da linha que levanta executa.

**Reabre se:** alguém adicionar `a*(b/c) → (a*b)/c`. Testado: **dispara panic
de overflow** (`ESCALA = 1e6`, dobra de constantes chega a `1e12` e satura além
de `2^63`). Corrigir exige baixar `ESCALA` ou trocar a dobra de `i64` para
racional — é outra decisão, não um bugfix.

## L26. O teto de falso positivo nao era do problema, era da pergunta

**Medido** em `experimento_06_assinatura_coeficientes.py`, 2026-12-13.

O #04 mediu 75% de falso positivo com `chi2_red` (2 parametros) e 100% com 3.
Parecia um teto: a familia de ajuste absorve qualquer geometria regular. Nao e.

O mesmo problema, com outra pergunta:

| teste | falso positivo |
|---|---|
| `chi2_red`, 2 parametros | 75% |
| `chi2_red`, 3 parametros | 100% |
| consistencia algebrica `C*A/B^2 = 1` | **0%** |

`chi2_red` pergunta "o ajuste ficou bom?". A consistencia algebrica pergunta "os
coeficientes sao mutuamente compativeis com Kerr?" — uma relacao que Kerr impoe
entre tres coeficientes que um ajuste livre trata como independentes.

**Nao foi mais dado nem melhor otimizador. Foi a pergunta.**

**Regra:** antes de aceitar um teto medido, verifique se ele e do fenomeno ou do
funcional que voce escolheu. Um limite de 75% em `chi2_red` nao diz nada sobre
outros funcionais dos mesmos dados.

**Reabre se:** alguem mostrar um funcional que va abaixo de 0% de FP — ou seja,
que nao seja possivel. Atualmente nao ha falso positivo a eliminar neste regime.

## L27. Todo teste de consistencia tem um piso de truncamento, e ele mente bonito

**Medido** no mesmo experimento.

Testar `C` contra `B^2/A` com Kerr EXATO (ruido zero) deu **z = -94.31**. Nao ha
ruido: o residuo e 100% truncamento da serie, e `s2` (que mede residuo) tambem
encolhe. O vies e declarado "significante" por um erro-padrao minusculo.

Tabela medida (Kerr exato, z deveria ser ~N(0,1)):

| nterm | sigma_rel | z mediano | veredito |
|---|---|---|---|
| 3 | 0 | -94.31 | truncamento puro |
| 3 | 1e-5 | -11.16 | ainda truncamento |
| 3 | 1e-4 | -1.12 | limpo |
| 4 | 0 | -49.95 | truncamento |
| 4 | 1e-6 | -0.59 | limpo |
| 5 | 1e-6 | 0.83 | limpo, mas sd=7.4 |

**Regras:**
1. Antes de chamar um desvio de descoberta, rode o teste com ruido ZERO. Se o
   desvio nao desaparecer, e truncamento, nao sinal.
2. Adicionar termos limpa o vies mas explode a variancia (nterm=5: sd 1.5 -> 6.3).
   Existe um numero de termos por nivel de ruido, e ele NAO e universal.
3. Nao existe `nterm` otimo global: com sigma<=1e-5, 4 termos; com sigma>=1e-4,
   3 termos. Medido na fronteira do #06.

## L28. Antes de aceitar um piso de precisao, procure a coordenada em que a lei e exata

**Medido** em `experimento_07_linearizacao.py`, 2026-12-13.

O #06 mediu um piso: `z = -94` com ruido zero, e precisava de 4 termos para
funcionar em sigma <= 1e-5. Parecia limite de precisao do metodo.

Nao era. A mesma lei, invertida, e exata:

    Omega = sqrt(M)/(r^1.5 + a sqrt(M))     <- serie infinita em r
    1/Omega = r^1.5/sqrt(M) + a             <- RETA, residuo 1.1e-14

| | #06 (serie) | #07 (linearizado) |
|---|---|---|
| termos | 4 | **2** |
| residuo com ruido zero | z = -94 sigma | **1.1e-14** |
| sinal correto ate | 1e-5 | **3e-5** |
| piso de truncamento | sim | **nao existe** |

**Regra:** serie truncada e sintoma de base mal escolhida, nao de limite fisico.
Antes de reportar um piso, teste se existe transformacao (inversao, log, mudanca
de variavel) que torne a lei exata. Se existir, o piso era da coordenada.

**Cuidado:** a transformacao pode trocar um problema por outro. Aqui a base
linearizada tornou `gamma` (o termo de deformacao) fracamente identificavel —
`sd(gamma) = 7.8` com ruido `1e-6`. O que sobreviveu robusto foi o intercepto,
nao o teste de deformacao.

## L29. Invariancia algebrica e mais forte que robustez numerica, e mais estreita

**Medido** no mesmo experimento.

O aviso da comissao IAS era: "o mapeamento de r gera degenerescencia entre r e a".
Testado, e falso para erro MULTIPLICATIVO:

| escala de r | a recuperado | desvio |
|---|---|---|
| 1.0 | 0.800000000000 | 1.8e-14 |
| 0.9 | 0.800000000000 | 2.1e-14 |
| 2.0 | 0.800000000000 | -1.8e-14 |
| **10.0** | **0.800000000000** | **-1.8e-14** |

Erro de escala de 10x em r nao move `a`. Nao e robustez numerica: e exatidao
algebrica (`x = r^1.5 -> s^1.5 x` e absorvido pela inclinacao).

Mas erro ADITIVO destroi:

| offset em r | a recuperado |
|---|---|
| 0 | 0.8000 |
| -0.5 | 3.1907 |
| +0.5 | -1.6087 |

**Regras:**
1. Uma invariancia medidas com ordem de grandeza, nao so "funcionou na minha
   faixa". Se for algebrica, vale em 10x, 100x, sem degradar.
2. Toda invariancia tem um grupo. Escala nao e offset. Saber QUAL erro e
   absorvido e o que permite dizer qual calibracao importa.

## L30. Todo codigo de metrica precisa reproduzir um caso conhecido antes de gerar resultado

**Medido** em `experimento_08_isco_kerr_newman.py`, 2026-12-13.

Tentei tres vezes antes de acertar as componentes de Kerr-Newman:

| tentativa | erro | sintoma |
|---|---|---|
| 1 | `g_tt` polar (`Sigma=r^2+a^2`) num problema equatorial (`Sigma=r^2`) | desvio 6.5e-2 |
| 2 | `g_tphi = -a(2Mr-Q^2)/r` (potencia errada, devia ser `/r^2`) | desvio 1.3e-1, `a_rec` NEGATIVO |
| 3 | `g_tphi = -a(2Mr-Q^2)/r^2` | 3.6e-16 vs Kerr |

O segundo erro produziu `a_rec = -0.0116` numa faixa onde o valor verdadeiro e
+0.8. Foi pego porque existia o portao `Q=0 -> comparar com a forma fechada de
Kerr`.

**Regra:** antes de olhar qualquer resultado, o codigo de metrica tem de
reproduzir um caso conhecido a <=1e-12. Sem esse portao, "a linearizacao
quebra perto do ISCO" seria a conclusao, e a causa seria um digito.

## L31. Sinal enorme sem ruido nao garante detector utilizavel

**Medido** no mesmo experimento.

O residuo da reta para Kerr-Newman vs Kerr:

| caso | RSS |
|---|---|
| Kerr exato | 1.09e-24 |
| KN Q=0.05 | 6.30e-05 |
| Kerr + ruido 1e-8 | 2.04e-03 |
| Kerr + ruido 1e-7 | 2.04e-01 |

O sinal de Q=0.05 e **33x MENOR** que o ruido de sigma=1e-8. Precisao exigida:
eps_rel ~3e-8 em Omega. Nenhuma telemetria real chega perto.

Poder medido (limiar calibrado por sigma, N=300):
  sigma=1e-9 -> Q=0.05 detectado em 80% ; Q=0.1 em 100%
  sigma=1e-8 -> Q=0.1 detectado em 1%   ; Q=0.2 em 100%
  sigma>=1e-7 -> nada e detectado

**Regra:** compare a escala do sinal com a do ruido ANTES de calibrar limiar.
Um fator de 1e19 entre modos exatos diz o comportamento assintotico, nao a
utilidade pratica. E o numero que importa e o do ponto de operacao.

## L32. Bug de escopo em calibracao de limiar produz conclusao errada na direcao "segura"

**Medido** no mesmo experimento (primeira rodada, descartada).

`limiar` era um dict indexado so pela faixa de `r`, reescrito dentro do loop de
`sigma`. A funcao de poder lia o ultimo valor escrito (sigma=1e-5, o maior), e o
criterio ficava frouxo. O poder saiu 0-2% em Q=0.05 -- parecia "o teste nao
funciona", que era a conclusao esperada.

Corrigido (limiar calibrado dentro de cada sigma), o poder em sigma=1e-9 subiu
a 80%. **A conclusao final sobreviveu** (o teste segue inutilizavel), mas por um
fator de 1e8 de precisao, nao por um bug.

**Regra:** bug que empurra o resultado na direcao da sua hipotese e o mais
perigoso. Calibre limiares no escopo do parametro que voce esta varrendo.

---

## L33. Um corte fixo em `chi2_red` nao mede especificidade — mede um `e` fixo

**Medido** em `experimento_09_custo_informacao.py`, 2026-12-13.

O #04 usou `chi2_red > 1.5` com N=200 e reportou 75-100% de falso positivo.
Mas `sd(null) = sqrt(2/dof)`, entao esse corte fica a **4.97 sigma** do centro do
nulo com 198 gl. E o `e` exigido para passar vale:

    e_min = sqrt((1.5-1)*dof/N) -> 0.7071  para TODO N

Um detector de sensibilidade constante **nao aproveita dado novo**. Medido:

| N | e_min @1.5 | e_min @calibrado 3sigma | ganho |
|---|---|---|---|
| 200 | 0.7036 | 0.5471 | 1.3x |
| 6 000 | 0.7070 | 0.2270 | 3.1x |
| 100 000 | 0.7071 | 0.1117 | 6.3x |

Reauditado com limiar honesto a 3 sigma, o poder do #04 era **0.2-2.8%**
(Hayward 2.8%, Bardeen 1.7%, Simpson-Visser 0.2%). O experimento leu baixo poder
como excesso de aceitacao.

**Regra:** antes de chamar um aceite de "falso positivo", calcule o poder do teste
com o limiar efetivamente usado. Taxa de aceite alta pode ser simplesmente um
teste cego. E se o corte nao e derivado de `chi2.isf(alpha, dof)`, ele nao esta no
nivel de significancia que voce diz que esta.

**Reabre se:** alguem mostrar que com N=200 o poder dessas geometrias passa de 50%.
Nao passa: `e = 0.33` da `lambda = 22` e `z = 1.1`.

---

## L34. O custo em pontos e `e^-4`, nao `e^-2`

**Medido** no mesmo experimento, validado contra Monte Carlo.

    e = rms(desvio sistematico sem ruido)/sigma
    E[chi2_red] = 1 + e^2 ,  chi2_red-1 ~ N(e^2, 2/dof)
    Poder = Phi(e^2*sqrt(dof/2) - z_a)
    =>  N95 = 2*((z_a+z_b)/e^2)^2

O expoente e -4 em `e`. Dobrar a precisao do desvio custa 16x os dados.

| fisica | e | N95 predito | poder medido |
|---|---|---|---|
| Hayward | 0.3288 | 3 690 | 94% |
| Bardeen | 0.2942 | 5 758 | 94% |
| Simpson-Visser | 0.0703 | 1 769 705 | 96% |
| Exponencial | 1.6089 | 6 | 100% |

Inclinacao medida de `log N` vs `log A` (amplitude do termo fora da familia) foi
**-3.88**, previsto -4.0.

**Regra:** quando alguem disser "com mais dados eu resolvo", exija o expoente.
Se o sinal e uma diferenca relativa pequena, o preco e de quarta ordem — e
`1.8e6` pontos e' um enunciado de missao, nao um detalhe de engenharia.

**Reabre se:** o ruido nao for branco. Com ruido correlacionado, `dof` efetivo cai
e a potencia de N no denominador deixa de ser 1.

---

## L35. `e` e' predizivel a priori: projete o termo ausente fora do espaco tangente

**Medido** no mesmo experimento. A parte que quebra o teto de fato.

A familia ajusta coefs de `1/r` e `1/r^3`. Todo termo `c_m/r^m`, `m` nao em {1,3},
da serie de Laurent exata e' desvio sistematico. Projetado **fora** de
`span{dy/dr_s, dy/da_3}` (peso uniforme, desvio em `y = sqrt(f)`):

    e_pred = || P_perp [ (sum_m c_m r^-m) / (2y) ] || / sigma

| fisica | e_pred | e_med | razao |
|---|---|---|---|
| Hayward | 0.32691 | 0.32883 | **1.006** |
| Bardeen | 0.29553 | 0.29423 | **0.996** |
| Simpson-Visser | 0.07041 | 0.07027 | **0.998** |
| Gauss-Bonnet 1/r^4 (controle) | 0.24947 | 0.24959 | **1.001** |
| Exponencial | 2.53634 | 1.60890 | 0.634 |

Quatro casos com erro de 0.4%, **sem gerar uma unica realizacao de ruido**.
Planejar missao vira aritmetica de serie, nao Monte Carlo.

**Onde falha (e por que e' informativo):** a exponencial. A hipotese "o primeiro
termo ausente domina" quebra quando a serie tem infinitos termos de magnitude
comparavel; truncar a projecao subestima o desvio e superestima `e` em 58%.

**Regra:** um teto numerico medido por Monte Carlo pode ser substituido por uma
predicao analitica quando a fonte do limite e' truncamento deterministico — nao
ruido. O criterio de validade e' o decaimento da serie de Laurent.

**Reabre se:** a familia de ajuste nao for linear nos parametros (a projecao usa
`lstsq`). Para familia nao-linear, o espaco tangente e' local e a projecao deixa
de ser exata.

---

## L36. Detectar que o modelo esta errado e' barato; dizer QUAL ordem falta e' caro e fragil

**Medido** na fase 6b do `experimento_09_custo_informacao.py`, 2026-12-13.

O #04 concluiu que "nenhuma validacao radial separa as geometrias". Separei duas
perguntas que estavam fundidas:

| pergunta | custo (N95) | status |
|---|---|---|
| "esta familia esta errada?" (detectar `e`) | 3.7e3 (Hayward) | **resolvido** |
| "qual ordem m falta?" (identificar) | 8e4 e ainda ambiguo | **parcial** |

Base 2p, adiciona um termo `c_m/r^m`, quem ganha dBIC; sucesso exige o m
verdadeiro vencer E margem >10:

| fisica | m_true | acertos @N=8e4 | margem mediana | margem MINIMA |
|---|---|---|---|---|
| Hayward | 4 | 6/6 | +133.5 | +93.2 |
| Bardeen | 5 | 5/6 | +34.2 | **-5.8** |
| Simpson-Visser | 5 | 4/6 | +2.0 | **-6.4** |
| Gauss-Bonnet 1/r^4 | 4 | 6/6 | +49.2 | +18.4 |

**Regra:** nao aceite "mais dados resolvem" sem separar deteccao de identificacao.
A primeira tem custo calculavel e escala como `e^-4` (L34). A segunda e mais cara e
a margem entre modelos candidatos pode ser negativa em semente individual -- o que
significa que uma unica rodada pode escolher a ordem errada com confianca.

**Consequencia pratica:** reportar sempre a margem MINIMA entre seeds, nao so a
mediana ou a taxa de acerto. Mediana positiva com margem minima negativa e' um
detector que funciona em media e falha em casos concretos.

**Reabre se:** alguem achar um funcional que identifique ordem com margem >10 em
todas as sementes a um custo menor que 8e4. Nao testei familias nao-lineares nos
parametros, onde a projecao deixa de ser exata.

## L37. `s2` do OLS mente por 3x sob ruido correlacionado, e nenhum metodo padrao conserta

**Medido** em `experimento_10_ruido_correlacionado.py`, 2026-12-13.

Ruido AR(1), `x[i] = phi x[i-1] + e[i]`, em r=4.6..150 (140 pontos), sigma=1e-6.

| phi | sd OLS | sd real | mentira |
|---|---|---|---|
| 0.00 | 5.31e-02 | 4.20e-02 | 0.79 |
| 0.60 | 4.84e-02 | 8.30e-02 | 1.72 |
| 0.90 | 3.72e-02 | 1.20e-01 | **3.23** |

O estimador NAO fica viesado (3000 amostras: |z| <= 1.6). O que quebra e a
BARRA.

Cinco metodos testados, razao barra/sd_real (1.00 = honesta), phi=0.9:
  OLS 0.31 | HAC 0.39 | bootstrap em blocos 0.46 | GLS(phi conhecido) 1.69 |
  GLS(phi estimado) 0.74

**Nenhum acerta.** Os tres "robustos" subestimam.

Por que cada um falha:
1. HAC/Bartlett: precisa L ~ 1/(1-phi). Mesmo L=60 chega so a 0.56, porque o
   kernel pesa lags decrescentes e o AR(1) decai geometricamente.
2. Bootstrap em blocos de r: QUEBRA a relacao funcional r <-> 1/Omega. Nao e
   um estimador valido aqui. Erro meu de desenho.
3. GLS: superestima, mas erra para o lado SEGURO.

**Regra:** nunca reportar `s2` do OLS como barra sem testar autocorrelacao nos
residuos. Havendo correlacao, reportar GLS e DECLARAR que e conservadora. Nao
existe barra honesta e nao-conservadora com n=140 e correlacao forte; o que
existe e escolher para que lado errar.

## L38. Invariancia algebrica vale para o erro inteiro, nao so para o vies

**Medido** no mesmo experimento.

O #07 mostrou que erro multiplicativo em r nao move o spin (`s=10` -> desvio
1.8e-14). Aqui testei o caso forte: MESMA realizacao de ruido, escalas 1x/10x/100x.

| phi | desvio s=1 | desvio s=10 | desvio s=100 |
|---|---|---|---|
| 0.00 | -4.636178e-02 | -4.636178e-02 | -4.636178e-02 |
| 0.90 | -9.824481e-02 | -9.824481e-02 | -9.824481e-02 |

Identico digito por digito. Nao e so o vies: o ERRO INTEIRO e invariante a
escala de r, com qualquer estrutura de ruido.

Consequencia: erro de calibracao de escala (distancia, massa) nao afeta o spin,
nem em vies nem em variancia. A informacao do spin esta inteiramente no
intercepto, que nao sabe onde esta a origem de r.

**Regra:** quando achar uma invariancia, teste com o MESMO ruido em escalas
diferentes. Se o desvio for identico e nao apenas pequeno, a invariancia e do
modelo e vale para todo erro -- nao apenas para o vies.

## L39. Antes de escrever resultado, verifique qual arquivo ja existe

**Medido** na pratica, 2026-12-13.

Numerei meu experimento como #09 e sobrescrevi `resultados/resultado_09.json`,
que pertencia ao experimento de custo de informacao de outro agente
(`experimento_09_custo_informacao.py`, doc de 172 linhas).

O write_file recusou o .md por conteudo nao lido -- e so por isso o dano nao
foi maior. O JSON foi sobrescrito e teve de ser restaurado com `git checkout`.

**Regras:**
1. Antes de criar `docs/EXPERIMENTO-NN.md` ou `resultados/resultado_NN.json`,
   rode `ls` no diretorio. Numero livre nao e numero seu.
2. Nunca escrever em `resultados/` sem `git status` limpo naquele arquivo.
3. A recusa do write_file em arquivo nao lido nao e burocracia: foi o unico
   guarda que funcionou.

## L40. Antes de culpar o estimador, leia o que ele reportou

**Custo real, 2026-12-13.** Eu ia publicar um experimento inteiro sobre "o #07
inflou o poder por vies de Jensen". A hipotese era plausivel e testavel: ajustar
em `u = 1/Omega` com ruido aditivo em `Omega` produz vies `O(eps^2)` que cresce
como `r^4.5` e imita `A/r^2`.

Fui ler `resultado_07.json`: o #07 reportou poder **0.0%** em eps=1e-5 e 1e-4.
Ele nao inflou nada. E o vies medido e' 4.2 contra `sd = 57.7` -- **7%**.

**Regra:** antes de acusar um resultado anterior de erro, abra o artefato que
ele produziu (JSON, log) e leia o numero. "O codigo parece ter este defeito"
nao e' o mesmo que "o numero publicado esta errado". Os dois passos custam
minutos; pular o segundo custou um experimento de rascunho.

**Corolario:** um vies pequeno contra uma variancia grande e' irrelevante. Antes
de reportar vies, calcule `vies/sd`. Se < 0.1, o problema e' outro.

## L41. O peso importa mais que o modelo: `Omega^4`, nao `u^4`

**Medido** em `experimento_13_lei_projecao.py` (bug corrigido no caminho).

No ajuste em `u = 1/Omega` com ruido ABSOLUTO `eps` em `Omega`:

    sigma_u = eps/Omega^2   =>   peso correto = 1/sigma_u^2 = Omega^4/eps^2

Como `u = 1/Omega`, isso e' `u^-4`, NAO `u^4`. Escrevi `u**4` e o peso ficou
invertido -- concentrava em `r` grande, que e' o ponto MAIS ruidoso.

Medido (`scratch/probe_peso.py`): o peso correto cai por fator 3.2e10 de r_min
a r_max; o invertido sobe pelo mesmo fator. A diferenca e' de 20 ordens de
grandeza na razao entre os pontos extremos.

O bug foi detectado porque a PREDICAO FALSIFICAVEL falhou (0.40x em vez de
>1x). Sem uma predicao registrada antes, o resultado errado teria sido
publicado como "lei".

**Regra:** ao trocar de coordenada por conveniencia algebrica, rederive o peso.
Se a coordenada nova e' uma funcao `1/x`, todo expoente de peso muda de sinal.
E registre a predicao ANTES de rodar -- foi o unico detector que funcionou.

## L42. Ha um `r_max` otimo: reportar longe demais DILUI o sinal

**Medido** no mesmo experimento, densidade fixa `t^6`, variando so o teto.

| r_max | e(m=2) | ganho vs 200 |
|---|---|---|
| 4.5 | 4.14 | 0.37x |
| **20** | **13.20** | **1.19x** |
| 200 | 11.07 | 1.00x |
| 800 | 9.85 | 0.89x |

Existe um otimo finito (aqui ~20). Abaixo dele falta cauda e a deformacao
degenera com o coeficiente dominante. Acima, os pontos extras tem peso
`~Omega^4 ~ r^-6` e apenas DILUEM `e`.

**Regra:** "mais dados" e "mais faixa" nao sao a mesma coisa. Em ajuste
ponderado com peso que decai, estender a faixa adiciona pontos de peso ~0 que
dividem `e` por `sqrt(N)` sem contribuir no numerador. Sempre varra o teto da
faixa antes de assumir que o maximo possivel e' o melhor.

**Reabre se:** o peso nao decair (ruido homoscedastico) -- ai mais faixa sempre
ajuda, ate o limite de validade do modelo.

## L43. Antes de numerar um experimento, `ls` o diretorio -- duas vezes no mesmo dia

**Custo real, 2026-12-13.** Segunda colisao de numeracao no mesmo dia.

Colisao 1: escrevi L33-L35 enquanto outro agente escrevia L33-L36. Corrigido
renumerando para L37-L39.

Colisao 2: criei `experimento_11_lei_projecao.py` e `resultado_11.json`
enquanto outro agente ja tinha `experimento_11_alpha_interpretacao.py`,
`experimento_12_teto_guardiao.py`, `docs/EXPERIMENTO-11.md` e
`resultados/resultado_11.json`. Meu script SOBRESCREVEU o `resultado_11.json`
dele. Nenhum dos dois estava commitado, entao `git checkout` nao restaurou --
tive de REGERAR o artefato dele rodando o script dele.

Meu experimento virou #13.

**Regra:** antes de criar `experimento_NN`, `docs/EXPERIMENTO-NN.md` ou
`resultados/resultado_NN.json`, rode:

    ls experimento_*.py docs/EXPERIMENTO-*.md resultados/resultado_*.json

Numero livre nao e' numero seu. E `git status` limpo nao protege arquivo que
nunca foi commitado.

**Corolario:** escreva artefatos para um caminho que inclua o NOME do
experimento, nao so o numero. `resultado_lei_projecao.json` nao colide;
`resultado_11.json` colide.

## L44. Teste de sanidade antes do resultado: 3 checagens que pegam tudo

**Medido** em `experimento_14_lei_escala.py`. Quatro bugs meus, todos pegos
pelas MESMAS tres checagens, escritas antes do resultado final:

1. **Linearidade no parametro de sinal.** Se `e(amp)` nao for exatamente
   proporcional a `amp`, o ajuste esta quebrado. Medido: `e/amp = 7.88279`
   identico a 6 digitos em `amp` de 1e-4 a 1e-1. Quando deu `1.0419e+01`
   CONSTANTE em `amp` e em `m`, era o sinal de que `amp` estava sendo
   cancelado -- bug no ajuste.

2. **Nulo calibrado.** Com deformacao ZERO, `chi2/dof` tem de dar ~1. Medi
   0.995 com FP 0.0%. Se desse 1.3, o teste estaria inflado e todo poder
   medido seria espurio.

3. **Identidade algebrica conhecida.** `chi2_sistematico = N * e^2` tem de
   valer EXATAMENTE. Medi razao 1.000000.

**Regra:** escreva estas tres antes de medir qualquer coisa que dependa de
estatistica de teste. Elas custam 5 minutos e pegam 4 bugs em sequencia. Sem
elas, o bug 2 (sinal independente de amp) produziria uma "lei" com expoente
zero publicada como descoberta.

## L45. Escala numerica: ajuste a DEFORMACAO, nao o valor absoluto

**Medido** no mesmo experimento.

O modelo e' `u = u0 + t` com `u0 ~ 2310` em r_max e `t ~ 1e-5`. Ajustar
`y = 1/om` (absoluto) com pesos `w ~ Omega^4` que variam por 3.2e10 faz o
solver devolver coeficientes que absorvem `t` inteiramente -- `e` fica
independente de `amp`.

Correcao: ajuste `t` (a deformacao) contra a MESMA base `X` e os MESMOS pesos.
Linearidade e' preservada e `e/amp` fica constante a 6 digitos.

**Regra:** quando o sinal for ordens de grandeza menor que o valor de fundo,
separe os dois ANTES de ajustar. Ajuste a perturbacao, nao a soma. Verifique
com o teste de linearidade (L44.1).

**Corolario:** nao normalize os pesos (`w/w.max()`) "por seguranca" -- isso
muda a estatistica. `e` e' `sqrt(mean((res/sigma_u)^2))` com `sigma_u`
ABSOLUTO. Normalizar cancela o sinal.

## L46. Autovalor abaixo de `eps_maquina` nao e' descoberta, e' ruido

**Custo real, 2026-12-13.** Calculei a Gram das deformacoes projetadas e achei
um autovetor "stealth" com `e^2 = 2.9e-19` contra o maior de `76` -- razao
`3.9e-21`. Parecia um resultado espetacular: uma deformacao INVISIVEL.

Era ruido numerico. A razao esta abaixo de `eps_maquina = 2.2e-16`.

**Os tres testes que derrubaram, e que devem virar rotina:**
1. **Estabilidade em N.** `N = 400/800/1600/3200` deu
   `3.6e-18, 7.3e-19, 3.1e-19, 4.2e-19` -- oscila, nao converge.
2. **Numero de condicao.** `cond = 1.5e16 > 1/eps = 4.5e15`. Autovalor abaixo
   disso nao tem digitos significativos.
3. **Escala fisica.** `3.9e-21` e' 21 ordens abaixo; nenhum efeito fisico faz
   isso. Se fosse real, seria o achado do seculo.

**Regra:** antes de reportar um autovalor pequeno (ou qualquer grandeza que
"quase cancela"), imprima `cond` e refaca com 2-3 valores de N e de
resolucao. Se o valor oscila, e' ruido.

**Corolario:** diagonalize a matriz NORMALIZADA (correlacao, diagonal 1). Se a
condicao continuar alta, o problema e' estrutural e os autovalores pequenos
nao sao interpretaveis.

## L47. A matriz de correlacao das ordens e' quase-IDENTIDADE, e tem forma fechada

**Medido** em `experimento_15_superposicao.py`.

A correlacao entre os residuos das deformacoes `1/r^m` e `1/r^(m+1)`, com o
peso correto `w ~ r^-6`:

    R(m,m+1) = sqrt(1 - 1/(2m+7)^2)        <- formula fechada
    1 - R    = 1/(2(2m+7)^2)               <- concordando a 3 digitos ate m=100

INDEPENDENTE de r_min, da massa e do spin. A derivacao: com
`int r^-k dr/r ~ a^-k/k`,

    numerador   ~ rmin^-(2m+7)/(2m+7)
    denominador ~ sqrt[rmin^-(2m+6)/(2m+6) * rmin^-(2m+8)/(2m+8)]

e `(2m+6)+(2m+8) = 2(2m+7)` EXATAMENTE -> os rmin cancelam.

**Interpretacao:** ordens adjacentes NAO sao ortogonais; sao quase o MESMO
vetor (R -> 0.999). A resolucao entre elas decai como `1/m^2`.

**Consequencia:** identificar a ordem e' muito mais caro que detectar a
deformacao, e este custo e' INDEPENDENTE de r_min -- nao adianta mais
precisao radial. Explica a margem de BIC negativa medida no #09 (L36) para
Bardeen (-5.8) e Simpson-Visser (-6.4): nao era ruido de Monte Carlo, era
coerencia estrutural entre ordens.

**Regra:** quando dois modelos aninhados tem residuos com correlacao > 0.99,
a selecao de modelo entre eles vai falhar em amostras individuais mesmo com
sinal grande. A correlacao e' a causa; a margem negativa e' o sintoma.

## L48. Superposicao "quantica": nao; superposicao linear com interferencia: sim

**Medido** no mesmo experimento.

Nao temos espaco de Hilbert, fase complexa nem medicao -- chamar o que fazemos
de superposicao quantica seria enfeite. Mas:

    u = u_Kerr + sum_m c_m/r^m        <- LINEAR, superpoe EXATO
    e^2(c) = (1/N) c' G c             <- QUADRATICO, nao superpoe
    G_mn = <M_w t_m, M_w t_n>_w       <- Gram = a INTERFERENCIA

Verificado: a forma quadratica `c' G c / N` reproduz `e^2` medido com razao
`1.0000000000` em 4 combinacoes aleatorias. As amplitudes superpoem; o
observavel e' quadratico.

**O que vale importar da MQ nao e' a superposicao.** E' o criterio: o que nao
e' observavel nao e' uma amplitude pequena, e' uma DIRECAO que o aparelho nao
separa. Aqui as ordens altas nao sao pequenas -- sao quase o mesmo vetor.
Isso e' mais informativo que "a amplitude e' minuscula", porque diz o que
mudar no aparato (a base), nao quanto aumentar o sinal.

## L49. Uma razão que "bate" num ponto e não tende a ele não é limite

**Custo real, 2026-12-13.** As razões espectrais consecutivas da matriz de
correlação deram `0.0427, 0.0388, 0.0358, 0.0335, 0.0312, 0.0288, 0.0261, ...`
E `(sqrt2-1)^4 = 0.0294373`. Em `k=6` deu `0.028751` -- acordo de 2.4%.

Parecia identidade. **Nao era.** De `k=7` em diante a razão/Q cai
monotonicamente: `0.888, 0.797, 0.705, 0.614, 0.525, 0.439, 0.357, 0.278,
0.203, 0.132, 0.064`. A razão nao converge para Q; **passa por** Q.

**Regra:** antes de declarar uma constante, calcule a sequencia em `N` bem
maior e olhe a TENDENCIA, nao o primeiro acordo. Se a diferença a um valor
fixo cresce monotonicamente depois do acordo, e' cruzamento, nao limite.

**Corolario:** as constantes classicas (aurea, `sqrt2-1`, `pi`) aparecem em
sequencias por acidente com probabilidade nao desprezivel. Uma coincidencia
de 3 digitos num ponto nao e' evidencia; precisa de 3 digitos em `N -> inf`.

## L50. `det(A)^{1/N}` nao e' media geometrica do espectro (e o `float64` mente no `det`)

**Dois erros no mesmo item, ambos meus.**

**(a) Definicao.** Chamei `rho_eff = det(R)^{2/(N(N-1))}` de "media geometrica
das correlacoes". Isso so vale se `R` for diagonal. Para matriz de correlacao
geral com off-diagonais, `det(A)^{1/N}` e' o produto de TODOS os autovalores,
nao uma media das correlacoes de par. O numero estava certo, a interpretacao
errada -- e a interpretacao errada ia virar "lei" no doc.

**(b) Underflow.** `np.linalg.det` em `float64` deu `0.00000e+00` para
`N >= 30`. O determinante real e' `~1e-274` em `N=20` e nao nulo em lugar
nenhum. O script imprimiu `rho_eff = 0` e `1-rho_eff = 1.000` sem uma unica
mensagem de erro.

**Regra:** qualquer determinante que decaia geometricamente com `N` precisa
de `mpmath` (dps >= 60). `float64` tem piso `1e-308` e o silencio e' total.

**Regra:** ao definir um "invariante", escreva a formula e verifique a
definicao em 2x2 a mao antes de confiar na generalizacao.

## L51. A estrutura que faltava: a familia de potencias tem posto ~1

**Medido** em `experimento_16_postos.py`. A matriz de correlacao inteira das
deformacoes `r^-m` (nao so vizinhas) e' uma **matriz de Hilbert deslocada**:

    R = D H D,  H_mn = 1/(m+n+c),  D = diag(sqrt(2m+c))
    R_mn = sech( (1/2) ln((2m+c)/(2n+c)) )      identidade exata, 1e-16

`PR(N) = 0.918 + 0.0620 ln(N)`, `R^2 = 0.9886`. **400 ordens ocupam 1.27
dimensoes.** `lambda_1` cresce LINEAR em `N`; `lambda_2/lambda_1 ~ 0.1` mesmo
em `N=400`.

**Por que isso e' util e nao so bonito:** explica de uma vez o resultado
negativo do #09 (margem de BIC negativa ao tentar IDENTIFICAR a ordem).
Nao era ruido de Monte Carlo -- e' que o modo 1 carrega 97.5% do sinal e o
modo 2 apenas 2.4%, e o modo 3 cai para 5e-4. As ordens nao sao parametros
independentes: sao harmonicos de UMA direcao.

**Regra estrategica:** quando uma familia de bases tem gramiano de Cauchy, o
numero de parametros ajustaveis e' ficcao. Adicionar ordens nao adiciona
informacao. Se o objetivo e' discriminar estrutura, mude a FAMILIA ou meca
outra grandeza -- nao melhore o ajuste da mesma familia.

**Como detectar cedo:** calcule o participation ratio do gramiano antes de
ajustar. Se `PR/N < 5%`, o ajuste de `N` parametros e' ilusao de resolucao.

## L52. Identificar custa `e^-2`, detectar custa `e^-4` — e por isso a assimetria INVERTE em sinal fraco

**Medido, 2026-12-13 (Exp #17).** Duas perguntas parecem a mesma e não são:

```
detectar que o modelo base esta errado :  N_det = 2(z_a+z_b)^2 / e^4
identificar QUAL ordem m falta         :  N_id  = 4 z_b^2 / (e^2 u(m))

N_id/N_det = 0.2508 * e^2 / u(m),   u(m) = 1 - R^2(m,m+1)
```

Consequência que ninguém espera: como a razão é `∝ e²`, para **sinal fraco** as
duas custam quase o mesmo. Medido em `e²=0.03`: `N_id/N_det = 1.03`. Em
`e²=1.0`: `34.4`. A frase "identificar é caro" é enunciado de **sinal forte**,
não propriedade geral.

**A estrutura que dá forma fechada:** a escolha entre duas ordens vizinhas vive
num espaço de **dimensão 2**, não N:
`Δ = a·u·(A+ξ₁)² − b·u·ξ₂²`, com `E[Δ]=e²Nu` e `Var[Δ]=4u(e²N+1)` — ambos
verificados a 3 casas. Identificação de ordem é um problema 2×2.

**Regra:** antes de dizer "o custo é X", pergunte *qual* das duas perguntas está
sendo feita. Elas têm expoentes diferentes em `e`, então a razão entre elas não
é constante — e o regime onde ela inverte é justamente o regime de descoberta.

## L53. Mesmo `k` nas duas famílias ⇒ os `k·ln N` do BIC CANCELAM

**Erro meu, 2026-12-13.** Comparei "base + termo m" com "base + termo m+1" usando
limiar `Δχ² > ln N`. Mas as duas famílias têm o **mesmo número de parâmetros** —
os `k·ln N` são idênticos e se cancelam. O limiar correto é `Δχ² > 0`.

Consequência: eu tinha um fator `2` errado no coeficiente, e por isso publiquei
`(2m+7)^4` quando o certo era `(2m+7)^2`. **Um limiar errado por um fator
constante vira uma potência errada na lei.**

**Regra:** ao usar BIC/AIC para comparar dois modelos, escreva `k` de cada lado
antes de qualquer algebra. Se `k` é igual, o critério é χ² puro — não há
penalização a aplicar.

## L54. Teste de identificação não tem hipótese nula: use `z_b`, não `z_a`

**Erro meu, 2026-12-13.** No Exp #17 apliquei `z_a = 3` ao teste de
identificação. Mas o teste de identificação compara **dois modelos entre si**;
não há "rejeitar o nulo" a 3σ. O único fator de poder é `z_b = 1.6449`.

Isso deu exatamente o fator 2 que separa a lei errada da certa. **Diagnóstico
geral:** se uma derivação sua tem um `z_a` num lugar onde não existe hipótese
nula, o coeficiente está errado e a lei vai sair com a potência errada.

## L55. Bug de unidades: se `w = 1/σ²`, então `e = sqrt(mean(w·d²))` — nunca divida por `mean(w)`

**Erro meu, 2026-12-13.** Escrevi `e = sqrt(mean(w*d^2)/mean(w))` "para
normalizar". `w` já está em unidades de `σ^-2`, então `w·d²` já é adimensional em
σ. A divisão reduziu o sinal por ~10⁷ e **inflou a amplitude injetada em ~7000×**.

O Monte Carlo então deu poder **1.00** em `N=479` e "confirmou" uma lei falsa. O
teste não testava nada: a deformação era gigante.

**Regra:** com pesos, `chi² = Σ w·r²`. Se aparece um `mean(w)` no denominador de
uma quantidade que já é um χ², é bug. **Sintoma:** poder 100% em N pequeno e
resultado que "confirma" a hipótese sem esforço — desconfie do teste, não
celebre.

## L56. `git checkout HEAD -- arquivo` restaura a versão de OUTRO agente, não a sua

**Custo real, 2026-12-13.** Ao detectar que outro agente tinha commitado meus
arquivos junto dos dele, rodei `git checkout HEAD -- experimento_16_*.py` para
"limpar". Isso restaurou a **v1 errada** que ele havia commitado e apagou a v2
correta que eu tinha no disco e ainda não havia commitado.

**Regra:** antes de `git checkout HEAD -- <arquivo>`, rode
`git show HEAD:<arquivo> | head` e confirme que a versão em HEAD é a que você
quer. Se o seu trabalho só existe no disco, `checkout` é destrutivo.
Alternativa segura: `cp arquivo arquivo.bak` antes, ou `git stash push arquivo`.

## L57. `2*sqrt(ab)/(a+b)` nao simplifica para `2/sqrt(r+1/r)`

**Custo real.** Escrevi a matriz de correlacao como `2/sqrt(r + 1/r)` com
`r = x_m/x_n`, achando que era a forma estavel de `2 sqrt(x_m x_n)/(x_m+x_n)`.

    correto:  2 sqrt(ab)/(a+b) = 2/(sqrt r + 1/sqrt r) = sech(dl/2)
    errado:   2/sqrt(r + 1/r)

So coincidem em `r=1`. `max|erro| = 0.414` na matriz inteira. Resultado:
`PR = 16.32` onde o correto era `12.877` -- **27% de erro com cara de numero**.

**Regra:** ao "estabilizar" uma expressao algebrica, verifique contra a
definicao em >= 3 pontos assimetricos (razoes tipo 2, 10, 0.1). Verificar so
em `r=1` (onde quase tudo coincide) e' o erro classico.

**Forma correta e estavel:** `R = 1/cosh(dl/2)` com `dl = ln(x_m/x_n)`.
Nao estoura (cosh so' overflow em `dl > 1420`) e e' exata.

## L58. `PR` de matriz quase-singular: use `(tr R)^2/tr(R^2)`, nao `eigvalsh`

A matriz de correlacao das deformacoes tem `cond = 7.4e301` com `N=600`.
Autovalores abaixo de `1e-14` sao ruido puro do `float64` -- e o `PR` MUDA
conforme o threshold, o que e' assinatura de medicao nao resolvida.

Solucao: `PR = (tr R)^2 / tr(R^2) = (sum lambda)^2 / sum lambda^2`, calculado
por traco. Identidade exata para qualquer matriz simetrica, sem diagonalizar,
imune ao ruido abaixo de `eps`. Confirmado: bateu com `eigvalsh` a 6 digitos
quando a diagonalizacao era confiavel, e continuou valido onde ela falhava.

**Regra:** `PR` (ou qualquer momento espectral) de matriz com `cond > 1e12`
deve sair de tracos, nao de autovalores.

## L59. O "posto ~1" do #16 era amontoamento, nao fisica: `PR = ln(x_max/x_min)/4`

**Medido** em `experimento_18_modos.py`. A lei correta do numero de modos:

    PR = min(N, 1 + ln(x_max/x_min)/4)      x_m = 2m + c

Constante **4 exato** (nao `2pi`). Verificado: `span/PR = 3.883, 3.940, 3.970,
3.979, 3.987` para span 50..500, convergindo para 4.

**A correcao:** o #16 mediu `PR(N) = 0.918 + 0.062 ln N` e concluiu "a fisica
tem posto 1". Errado. Com `m=2,3,4,...` o espaçamento `ln((2m+8)/(2m+6)) -> 0`:
os pontos AMONTOAM em `u=ln(2m+c)`. O span cresce so' como `ln M`, entao
`span/4 << M` sempre e o PR fica preso perto de 1. M=800 da 1.28 -- nao e' a
fisica, e' a grade.

**O que NAO ajuda (testado e refutado):** escolher expoentes geometricos da
ganho de apenas **1.09x** (1.00x em M=8, 1.09x em M=100). Um teste anterior
sugeriu 2-4x porque comparava SPANS diferentes -- comparacao invalida.

**O que o numero diz:** identificar K ordens exige `x_max/x_min = e^{4(K-1)}`,
isto e', com `x=2m+6`: K=3 pede `m ~ 1.5e4`, K=5 pede `m ~ 4.4e7`, K=6 pede
`m ~ 2.4e9`. Custo duplamente exponencial, nao so' `r_min^4` por ordem.

**Regra:** antes de concluir "a natureza tem posto baixo", verifique se o
espacamento da sua grade nao esta amontoando. Calcule o span em variavel de
log e compare `span/4` com `N`. Se `span/4 << N`, o posto baixo e' seu desenho.

## L60. Szego em duas linhas da a lei de conservacao do desenho

**Medido** em `experimento_19_conservacao.py`. Para base com overlap
`rho(u_m-u_n)`, com `I1=int rho` e `I2=int rho^2`:

    CONTINUA:  lambda_1 * PR = N * I1/I2       (span e du CANCELAM)
    FINITA:    lambda_1 ~= n * mean(R)          (base esparsa)

Derivacao: `phi(0)=sum_k rho(k du) ~ I1/du`, e `(1/N)sum lam^2 ~ I2/du`, e
`sum lam = N` (traco). Produto: `(I1/du)*(N du/I2) = N*I1/I2`. `du` cancela.

Para `sech(t/2)`: `I1=2pi`, `I2=4`, `K=pi/2`.

**A parte informativa:** `sech(t/2)` e `sech(t)` dao o MESMO `K=pi/2`. A
largura cancela em `I1/I2` porque ambos escalam linearmente com ela. Logo
`K` mede a FORMA relativa ao proprio decaimento, nao a largura:
  exponencial `pi/2`, gaussiana `sqrt2`, triangular `3/2` (indep. de `a`).

**Regra:** nao tente ajustar a LARGURA do kernel para mudar a razao
sinal/modos -- ela cancela. So' trocando a CLASSE da funcao (exponencial ->
triangular -> gaussiana) o `K` muda.

## L61. A lei finita e' Rayleigh (minorante), nao Gershgorin (majorante)

Confundi os dois e quase publiquei a desigualdade invertida.
`n*mean(R) = (1'R1)/n` e' o quociente de Rayleigh do vetor de uns, logo e'
**minorante** de `lambda_1`. Igualdade sse o vetor de uns for o autovetor
dominante.

Gershgorin da um limite diferente e mais frouxo: `lambda_1 <= max soma de
linha`. Na base fisica: `max soma = 9.871` contra `lambda_1 = 9.752` --
util mas nao o que eu uso.

Medido: `n*mean(R)/lambda_1 = 0.999852` na base fisica (10 ordens). O desvio
`1-razao = 8.8e-5` e' **independente de n** (10 a 640), so' depende do span.
E' cauda de Szego, nao erro de amostragem.

## L62. Antes de chamar de novo, leia o artigo que a busca achou

**Custo real.** Eu ia publicar "participation ratio como metrica de projeto com
trade-off sinal x modos" como descoberta nossa. A busca retornou arXiv:2611.25156
(Madhav, Optics Letters 2026). **Li o artigo** e ele diz, explicitamente,
"Equation (4) is a design rule", com `sigma_P ~ M_eff^(-1/2)` contra throughput
`~ M_eff`, incluindo o caso invertido (speckle spectrometers querem `M_eff`
pequeno). **Ja' estava publicado com revisao por pares.**

Sobrou nosso apenas: a identidade `lambda_1*PR = N*I1/I2`, o `K` por classe
(`pi/2`, `sqrt2`, `3/2`) e o crossover `K~12` medido. Muito mais estreito.

**Regra:** quando a busca retorna um paper com o termo exato do seu resultado,
LEIA antes de reivindicar. Snippet de busca nao basta -- o resumo do meu
resultado estava no corpo, nao no abstract. Reivindicar novidade sobre coisa
publicada custa mais credibilidade que a descoberta rende.

## L63. Posto efetivo (PR) NAO e' invariante a reparametrizacao da mesma familia

**O erro mais caro ate' agora.** Medi o participation ratio da Gram das
deformacoes `1/r^m` e conclui "posto ~1" nos #16, #18 e #19. Apresentei como
propriedade FISICA. **Nao e'.**

O subespaco projetado e' o mesmo objeto, mas posso escreve-lo como `T -> T V`
com `V` invertivel. A Gram vira `V'GV` e a correlacao muda. Medido no MESMO
subespaco:

    monomios 1/r^m (canonica)    PR = 1.0507
    ortonormal (QR)              PR = 3.2835
    Gram-Schmidt (mantem ordem)  PR = 10.0000
    Chebyshev no indice m        PR = 1.0257
    mistura aleatoria det!=0     PR = 1.0069

PR de 1.007 a 10.000. O numero descreve as coordenadas, nao a fisica.

**A distincao que faltava:**

    produtos internos de elementos FIXOS  -> geometricos, INVARIANTES
    autovalores de Gram de COEFICIENTES   -> dependem de base, a menos que
                                             a base seja ortonormal

O #16 tinha os dois na mesma secao e eu nao distingui. A formula de Cauchy
`R_mn` sobrevive (angulos). O "posto ~1" cai.

**Regra:** antes de reportar posto, numero de modos efetivos, entropia
espectral ou dimensionalidade intrinseca, (a) declare a base e (b) mostre que
o numero nao muda sob `T -> T*V` com `V` invertivel aleatorio. Se muda, nao
e' resultado. E' uma escolha de coordenadas disfarcada.

## L64. O invariante de verdade: posto = 7, so' dependente de r_min

Depois de derrubar o PR, procurei o que NAO muda. O posto numerico
(`# s_k > 1e-8 s_1` do problema branqueado `A = sqrt(w) proj(1/r^m)`):

    INVARIANTE a: numero de ordens (8..80), peso c (0..10),
                  r_max (20..10000), base do modelo (r^0.5 .. r^3)
    DEPENDE de:   r_min

    r_min: 0.5->8  0.8->10  1.0->10  1.6->9  2.0->9  2.5->8
           3.2->7  5.0->6   10.0->5

Maximo 10 em `r_min ~ 1`. Nosso caso (`r_min=3.2`) da **7**. [CORRIGIDO pela L80: 3.2 NAO e ISCO]
E a razao de escala segue, com `R^2 = 0.9997`:

    ln(s_1/s_8) = 10.958 + 7.302 ln(r_min)

O expoente `7.302 ~ 7` e' o INDICE do autovalor -- contabilidade de expoentes:
peso `r^-6` mais decaimento `1/r^m`.

**Consequencia pratica:** 7 e' o numero de ordens que o dado separa de fato.
Nao melhora com mais ordens, mais dados ou outro peso. So' com `r_min` menor.

[CORRIGIDO pela L80: eu escrevi que `r_min` e' fixado pela fisica no ISCO.
ERRADO -- ver L80. `r_min=3.2` e' piso de grade; o ISCO e' 4.36.]

## L65. Trate a base como hipotese, nao como notacao

Corolario da L63, e vale alem deste projeto. Toda vez que escrevi "a base
`{1/r^2, 1/r^3, ...}`", eu estava escolhendo uma parametrizacao e lendo
propriedades dela como se fossem do objeto. Isso passou por tres experimentos
(#16, #18, #19) sem ser pego, porque cada um validava o anterior usando a
MESMA base.

**Regra:** quando um resultado depende de uma escolha (base, gauge,
normalizacao, unidade), refaca o calculo com uma escolha DIFERENTE antes de
publicar. Se o numero muda, o resultado era sobre a escolha. E' o mesmo teste
que a L29 (invariancia de escala) prescreve -- eu apliquei a escala mas nao a
base.

## L66. R^2 alto num ajuste nao e' estrutura; congruencia e' estrutura

O #20 terminou com `ln(s1/s8) = 10.958 + 7.302 ln(r_min)`, `R^2 = 0.9997`.
Eu quase publiquei como "lei de potencia". Nao e' lei: e' um ajuste que
descreve o regime onde medi.

A estrutura verdadeira, do #21:

    G_mn = int_{r_min}^inf r^-(m+n+c-1) = r_min^-(m+n+c-1)/(m+n+c-1) = D H D
    D = diag(r_min^-(m+(c-1)/2)),  H_mn = 1/(m+n+c-1)

Duas identidades verificadas a 1e-16 e uma a 1e-55 (mpmath dps=80):
  G = D H D                          (1.27e-16)
  G(c r) = D_c G(r) D_c              (4.33e-16)  <- congruencia EXATA
  det G(r) = r^(-2S) det H           (1e-55), S = sum(m+(c-1)/2)
  com N=16, c=6: S = 192, expoente -384

O que o ajuste `7.302` era: 7 (grau de D) mais a mistura dos autovetores da
Hilbert. Medindo o expoente LOCAL: -5.96 (r=1), -7.34 (r=3.2), -7.03 (r=10),
-6.998 (r=100). Converge a 7 quando D domina e os autovetores localizam
(99.19% do peso em m=2 em r=10). O 7.302 nao era ruido -- era 7 + mistura.

**Regra:** um ajuste com R^2 ~ 1 numa faixa de 2 decadas nao prova nada. Tente
achar a IDENTIDADE. Aqui a identidade era uma congruencia, que da' de graca:
escala, determinante, condicionamento. E a identidade tambem me diz ONDE a
lei de potencia falha (na mistura), o que o ajuste nunca diria.

## L67. Congruencia D G D nao preserva o espectro; similaridade D^-1 G D preserva

Errei isso no #20 e o #21 refutou numericamente. Supus
`s_k(G) = r^-(m_k+(c-1)/2) * sqrt(lam_k(H))` para `G = D H D`. ERRADO.

  similaridade:  D^-1 G D   ->  mesmo espectro exato
  congruencia:   D G D      ->  espectro completamente outro

Medido: razao `s_k(G)/predicao` = 0.397, 0.173, 0.130 ... 0.514, 1.104.
Fator 9 de variacao e CRUZA 1 -- nenhum valor preditivo.

**Regra:** ao fatorar uma matriz como `D H D`, o espectro de `H` nao tem
relacao simples com o de `G` a menos que `D` seja escalar ou unitaria. Se
precisar do espectro de `G`, calcule `eig(D H D)` -- nao componha espectros.

## L68. Teste de aceitacao para qualquer "lei" nossa: sobrevive a mpmath?

O `np.linalg.slogdet(H)` com `cond(H) = 1e18` retorna `-388.99` quando o valor
exato e' `-448.74` -- erro de 60 em ln. A causa e' subfluxo: os autovalores
vao a 1e-195 e o `log` de valores desnormalizados vira lixo.

Se eu tivesse aceito o `slogdet` como "medicao", a lei do determinante teria
sido publicada com 60 de erro. Verifiquei em mpmath `dps=80` e em `Fraction`:
erro < 1e-55.

**Regra:** toda identidade que envolvE `det`, `slogdet`, condicionamento ou
autovalores menores que `1e-150` de uma matriz mal condicionada tem que ser
confirmada em precisao arbitraria (mpmath ou Fraction) antes de ser reportada.
float64 nao e' evidencia para esse tipo de afirmacao.

## L69. Congruencia D G D preserva a DIAGONAL e destrói o espectro

Desfaz a impressao pessimista da L67. Para `G = D H D` com `D` diagonal:

    ESPECTRO:    eig_k(D H D)  !=  qualquer funcao simples de eig_k(H)  (L67)
    DIAGONAL:    (D H D)_mm = D_mm^2 * H_mm        EXATO, elementar
    INVERSA:     (D H D)^-1 = D^-1 H^-1 D^-1  =>  (G^-1)_mm = D_mm^-2 (H^-1)_mm

Logo, embora o espectro seja intratavel, a diagonal de `G^-1` -- que e'
exatamente a VARIANCIA de cada coeficiente no GLS -- e' explicita:

    Var(c_m) = sigma^2 * r_min^(2m+c-1) * (H^-1)_mm

Verificado: razao `max/min = 1.0` em todos os `m` e todos os `r`, e expoente
`2m+c-1` com erro 1e-46 (mpmath dps=60).

**Regra:** congruencia diagonal e' um BOM objeto, nao um mau. Ela preserva
diagonal, traco ponderado, e a diagonal da inversa. Se o que voce quer e'
variancia por parametro (o caso comum), a congruencia te da' a resposta exata.
So' nao use congruencia para inferir ESPECTRO -- use similaridade para isso
(que nesse caso nao existe, porque `H` e' mal condicionada e voce nao vai
diagonalizar `G` em float de qualquer jeito).

## L70. Var por ordem decai como r_min^(2m): o teto de ordens nao e' da base

Da L69, com `(H^-1)_mm` independente de `r_min`:

    Var(c_m) ~ r_min^(2m+c-1)

O expoente cresce de 2 por ordem. Cada ordem adicional custa um fator
`r_min^2` (10.24 com r_min=3.2). Consequencias:

  - "quantas ordens consigo medir" NAO e' propriedade da base. Depende de
    `sigma` e de `r_min`, e o corte e' geometrico.
  - baixar `r_min` de 3.2 para 2.0 melhora a variancia da ordem 8 por 1.9e4
  - e `r_min` e' ALAVANCA LIVRE de desenho [CORRIGIDO pela L80: eu tinha
    escrito que 3.2 era ISCO fixado pela fisica. Nao e': o ISCO e' 4.36].

**Regra:** quando alguem perguntar "quantos modos esta familia separa", a
resposta certa nao e' um numero. E' `Var(c_m) ~ r_min^(2m)` mais um sigma.
Eu dei o numero 7 no #20 (de um limiar ad hoc) e estava respondendo a pergunta
errada.

## L71. Confira o OBJETO antes de comparar dois numeros de "posto"

Descobri que o `posto = 7` do #20 e o `posto = 3` do #23 nao sao versoes do
mesmo numero: sao matrixes DIFERENTES.

  #20: projecao no ortogonal de span{r^1.5, 1}, peso r^-6, grade [3.2, 200]
  #23: Gram crua, int_{r_min}^inf, sem projetor

  r_min     posto PROJETADO    posto GRAM CRUA
  2.0              9                  4
  3.2              7                  3
  5.0              6                  3

O "7" nao se transporta. E' a L63 de novo (numero sem objeto declarado), agora
em forma mais sutil: eu declarei o objeto no codigo do #20, mas o TEXTO falava
de "a familia" como se houvesse uma so.

**Regra:** toda vez que um numero aparecer duas vezes no projeto, escreva ao
lado qual matriz o produziu. Se os objetos diferem, nao compare e nao transporte.

## L72. G e' Hankel, e Hankel de lei de potencia e' Gram de monomios

Identidade exata (verificada a 0.0e+00 e 2.8e-17):

    G_mn = r^-(m+n+c-1)/(m+n+c-1) = int_{r_min}^inf r^-(m+n) r^-c dr
                                  = int_0^(1/r_min) s^(m+n+c-2) ds

Logo:
  - G_mn depende SO' de m+n  =>  G e' HANKEL
  - com c=6: H_mn = 1/(m+n+5) = int_0^1 u^(m+2)u^(n+2) du  =>  H e' a matriz
    de HILBERT (1841), a Gram dos monomios em [0,1]
  - portanto G e' a Gram dos monomios no intervalo [0, 1/r_min]
  - a congruencia D H D do #21 e' literalmente REESCALAR O INTERVALO

**Por que importa:** existe teoria espectral classica para Hilbert (Widom 1966:
`lam_n ~ pi^2 (sqrt2-1)^(4n+4)`), e ela explica o decaimento sem eu inventar
nada. Antes do #23 eu estava contando modos de um objeto projetado com limiar
ad-hoc; o objeto natural tem espectro conhecido ha 60 anos.

**Regra:** antes de inventar uma lei de decaimento, calcule a FUNCAO GERATRIZ e
veja se a matriz e' Toeplitz/Hankel. Se for, a literatura de aproximacao e
teoria do potencial ja' tem a resposta.

## L73. Decaimento governado pela CAPACIDADE do intervalo, nao pela escala de D

Medido (n=40, mpmath dps=250), razao maxima `sigma_(k+1)/sigma_k`:

    r_min     rho medido    1/(4r)     erro
    1.4571    0.185366      0.171574   8.04%
    2.0       0.129369      0.125000   3.50%
    2.5       0.101666      0.100000   1.67%
    3.2       0.078503      0.078125   0.48%
    5.0       0.049747      0.050000   0.51%
    8.0       0.030979      0.031250   0.87%
    10.0      0.024767      0.025000   0.93%

`1/(4r) = Cap([0, 1/r])`, a capacidade logaritmica do intervalo. Em r=1
(Hilbert classica) a razao CRUZA `(sqrt2-1)^2 = 0.171573` em k=19 (medido
0.170792, erro 0.46%) -- e' o assintotico de Widom, alcancado devagar.

    LEI APROXIMADA:  rho_inf ~ min(1/(4 r_min), (sqrt2-1)^2)
    CROSSOVER:       r* = 1/(4(sqrt2-1)^2) = 1.4571

**Nao e' identidade.** Acerta 0.5-0.9% em r>=3.2 e erra 3-8% perto do crossover.
Duas previsoes minhas morreram no caminho (`rho -> 1/r^2` e `rho -> C/r`).

**Regra:** quando a estrutura e' `D H D` com `D` diagonal, o decaimento NAO
vem do espectro de `H` composto com `D` (L67). Vem de reler `D H D` como o
MESMO problema num dominio reescalonado. Procure a releitura geometrica antes
de tentar algebra espectral.

## L74. A constante de Widom depende do DESLOCAMENTO dos expoentes

No #23 eu escrevi `rho_inf ~ min(1/(4r), (sqrt2-1)^2)` e o segundo termo estava
errado: `(sqrt2-1)^2 = 0.171573` e' a constante para expoentes `0..n-1`. Nossa
familia e' `2..n+1`. Medido:

    a (deslocamento)    rho em r=1
    0.0                 0.550003
    1.0                 0.424731
    2.0                 0.367333      <- o nosso caso
    3.0                 0.329840

**Regra:** antes de citar uma constante assintotica da literatura, confira que
a FAMILIA e' a mesma -- deslocamento de indice, peso, dominio. `(sqrt2-1)^n`
decorado e' uma armadilha: vale para Hilbert `1/(i+j-1)`, nao para `1/(i+j+5)`.

## L75. rho * r_min -> 1/4: a taxa e' a CAPACIDADE do intervalo

Depois de derrubar o #23, o invariante que sobrou e' mais simples:

    rho * r_min -> 1/4 = Cap([0,1])

    r_min   rho*r      desvio de 0.25
    1.00    0.3124413   +0.0624413
    2.00    0.2587383   +0.0087383
    3.20    0.2512095   +0.0012095
    10.00   0.2476685   -0.0023315
    25.00   0.2475717   -0.0024283

Desvio <=5% em r in [1,40]. Positivo para r<~3.5, negativo depois.

Caveat que impede chamar de lei: `rho*r` DEPENDE DE n (janela de ordens):
r=2.0 -> n=20: 0.2386, n=30: 0.2527, n=40: 0.2587, n=50: 0.2618. Variacao 3%.
Entao e' "valor + correcao de janela", nao limite puro.

**Regra:** antes de declarar `X -> constante`, varia TODOS os parametros que nao
estao na formula. Eu quase reportei 1/4 como limite tendo variado so' `r_min`;
ao variar `n` o valor move 3%.

## L76. Auto-corrigi uma conclusao errada DENTRO do mesmo experimento

Na primeira versao do #24 eu escrevi "n_max ~ 4 r_min log(1/tol), LINEAR em
r_min". Esta errado: como `rho = 1/(4r)`, a formula e' `n_max =
log(1/tol)/log(4 r_min)` -- `r_min` aparece no DENOMINADOR logaritmico, e
`n_max` DECRESCE com `r_min`.

A checagem que expos o erro: ir de r=2.0 para r=10.0 (fator 5 no intervalo)
muda n_max de 8.86 para 4.99 -- fator 1.8, nao 5. Se fosse linear daria 5x.

**Regra:** toda vez que eu escrever "linear em X" numa conclusao, faca uma
conta de fator com dois pontos da tabela. Linear significa que dobrar X dobra
Y. Se nao dobra, nao e' linear -- e eu tinha a tabela na frente.

## L77. Valide a identidade por uma rota que NAO a pressupoe

A identidade `G = D H D` do #21 estava "verificada" comparando `G` com `D H D`
-- mas os dois lados usam a mesma formula. Isso nao e' teste, e' tautologia.

No #25 montei `G` elemento por elemento (so' a definicao `r^-(m+n+c-1)/(m+n+c-1)`,
sem fatorar nada) e calculei `mp.det` direto. Comparei com
`r^(-2S) det H` com `det H` por Cauchy. 12/12 combinacoes com dif `0.0e+00`
em `dps=200`.

**Regra:** quando a identidade tem dois lados, o teste tem que calcular CADA
LADO por um caminho que nao passe pelo outro. Se os dois caminhos compartilham
a formula, o "dif = 0" nao prova nada.

## L78. Um teto assintotico nao e' uma media -- e o determinante acumula

O #24 achou `rho = sigma_(k+1)/sigma_k -> 1/(4r)` e eu quase usei isso para
prever o determinante: `log prod ~ N log s1 + (N(N-1)/2) log(1/(4r))`.
Erra por 6-12%.

Por que: `1/(4r)` e' o TETO assintotico. As primeiras ordens decaem MUITO
mais rapido (do #23: 0.0646 em k=4 contra 0.0785 em k=26, para r=3.2). O
determinante acumula `N(N-1)/2` passos, entao o decaimento acima do teto
domina.

Medi a taxa media implicita:
    rho_eff = exp((log prod - N ln s1)/(N(N-1)/2))
    r=3.2: N=8 -> 0.0454, N=12 -> 0.0514, N=16 -> 0.0555   (1/(4r)=0.0781)
    r=10 : N=8 -> 0.0147, N=12 -> 0.0166, N=16 -> 0.0178   (1/(4r)=0.0250)
`rho_eff < 1/(4r)` sempre, subindo com N em direcao ao teto.

**Regra:** ao usar um limite assintotico para prever uma soma/produto, cheque
se a convergencia e' rapida. Se as primeiras parcelas estao longe do limite, o
acumulado nao ve o limite.

## L79. O determinante decai como r^(-N^2), nao r^(-N)

Do #21, `det G(r,N) = r^(-2S(N)) det H_N` com
    S(N) = N(N+1)/2 + 2N + N(c-1)/2.
Logo `S ~ N^2/2` e `det G ~ r^(-N^2)`.

Consequencia de desenho que eu nao tinha visto: o CUSTO MARGINAL de
adicionar a ordem N e' `(N + 2 + (c-1)/2) log r` -- LINEAR em N. Cada ordem
nova custa mais que a anterior, nao um valor fixo.

**Regra:** quando uma soma de expoentes entra no determinante, o expoente total
cresce quadraticamente e o custo marginal linearmente. Nao extrapole "custo por
ordem" de uma tabela curta: em N=4 o marginal e' 8.5, em N=128 e' 132.5.

## L80. Nao importe uma constante sem conferir o VALOR no seu cenario

**O erro.** Escrevi nos #20-#24 que `r_min = 3.2` era o ISCO de Kerr,
"fisicamente fixo pela natureza". Repeti em 4 docs e 3 licoes. E' falso:

    M = 1.5, a = 0.8   (parametros do projeto)
    r_isco(a=0.8, M=1.5) = 4.3600
    R_MIN da grade       = 3.2     -> 26.6% ABAIXO do ISCO

`3.2` e' so' o piso da grade (`experimento_13`: `R_MIN, R_MAX = 3.2, 200.0`).
A grade entra DENTRO da regiao sem orbita circular estavel.

**Consequencia numerica.** `Var ~ r_min^(2m+c-1)`, entao usar 3.2 em vez de
4.36 divide a variancia por `(4.36/3.2)^(2m+5)` = 16x (m=2) a 662x (m=8).
Os numeros do #22 sao bons demais por esse fator. A FORMULA esta certa; o
`r_min` usado e' que nao era o que eu disse.

**O que NAO quebrou.** `G = D H D`, a congruencia, `det = r^-2S det H` e
`Var = sigma^2 r^(2m+c-1)(H^-1)` sao identidades ALGEBRICAS em `r`. Valem
para qualquer `r`. So' a INTERPRETACAO de `r` estava errada.

**Leitura correta:** `r_min` e' ALAVANCA LIVRE de desenho; a fisica impoe
PISO (o ISCO), nao o valor. Baixar abaixo do ISCO "melhora" a precisao mas
mede o vazio.

**Regra:** ao usar um parametro como "constante fisica", calcule-o a partir dos
parametros REAIS do modelo e compare com o valor que esta no codigo. 3.2 e' um
numero plausivel para um ISCO (Schwarzschild com M~0.53, ou Kerr com a~0.74 e
M=1) -- e foi por isso que passou por 5 experimentos sem ser checado.
Plausibilidade nao e' verificacao.

## L81. O ganho fisico real e' precisao por ordem, nao numero de ordens

Com a errata da L80, a alavanca fisica e' o spin: `r_min >= r_isco(a)`, e o
ISCO desce com `a`. De a=0.8 (projeto) para a=1.0:

    VARIANCIA: (4.36/1.5)^(2m+5) = 1.48e4 (m=2) a 5.39e9 (m=8)
    ORDENS:    n_max 6.44 -> 10.28  (= 2.0x, com tol=1e-8)

Duas ordens de magnitude de diferenca separam as duas leituras. Se eu tivesse
so' olhado "quantas ordens ganho", concluiria que spin quase nao ajuda (2x).
O ganho esta' na variancia POR ORDEM (1e4 a 1e9).

**Regra:** quando a lei e' `Var ~ r^(2m)`, a alavanca em `r` e' EXPONENCIAL em
`m`. Nunca meca o ganho pelo numero de ordens (que e' logaritmico); meca pelo
fator de variancia por ordem. As duas respostas diferem por ordens de grandeza
e levam a decisoes opostas.

## L82. Frisch-Waugh-Lovell: a variancia de um coeficiente e' a regressao PARCIAL

O modelo real do projeto e' `1/Omega = r^1.5/sqrt(M) + a + k a R0^2/r^2`, com
os TRES coeficientes estimados juntos. A variancia de `k_hat` NAO e' a da
Gram de `r^-2` sozinho:

    Var(k) = sigma^2 / || Proj_{span{r^1.5,1}}^perp (r^-2) ||^2_W

Verificado: razao `1.000000` com a variancia GLS real.

A versao "crua" (sem projetar) erra por `43.9x` em r_min=3.2, e o erro
cresce com r_min (33.8x em r_min=2, 53.5x em r_min=10).

**Regra:** nunca calcule a variancia de um coeficiente pela diagonal do
preditor sozinho quando ha outros regressores. O que importa e' a parte do
preditor ORTOGONAL aos demais (FWL, 1963). O #22 nao fez isso e subestimou a
variancia por 44x -- numero que teria virado uma "lei" publicada errada.

## L83. Lei de potencia com expoente que ENCOLHE com a distancia e' soma de potencias

O #22 previu `Var(k) ~ r_min^9` (expoente 2m+c-1 da versao crua). Medido na
versao PROJETADA (a fisica):

    Var(k) ~ r_min^9.7041,  R^2 = 0.999737

mas os expoentes LOCAIS crescem monotonicamente:

    2.0-3.2: 9.0905   4.4-6.0: 9.7039   8.0-15.0: 9.9276
    2.5-4.4: 9.4209   5.0-8.0: 9.7986   10.0-20.0: 9.9512

Nao e' lei de potencia pura: e' soma de potencias convergindo para 10 = 9+1
(a correcao de projecao e' de um expoente a mais).

**Sinal de alarme:** quando um ajuste `ln y = a + b ln x` da' R^2 de 0.9997 mas
os expoentes LOCAIS derivam monotonicamente, o modelo nao e' potencia pura.
O R^2 alto esconde a deriva porque o residuo e' pequeno RELATIVO a variacao
total, mas e' sistematico.

**Regra:** depois de qualquer ajuste em log-log, refaca o ajuste em janelas e
olhe o expoente local. Se ele deriva monotonicamente numa direcao, ha' um termo
subdominante e o expoente "unico" e' efetivo, nao estrutural. Reporte a faixa.

## L84. N nao pode depender do parametro que voce esta' variando

No #27 e na 1a versao do #28 eu usei `N = 60*ln(rmax/rmin)` pontos na grade.
O `N` entao DEPENDE de `rmin`. Comparar `Var(rmin=1e3)` com `Var(rmin=1e4)`
compara duas QUADRATURAS DIFERENTES, e o expoente sai com off-by-one:

    N fixo (200/1000/4000): expoente = 11.0052 / 11.0002 / 11.0000
    N = 60 ln(rmax/rmin)  : expoente = 12.0000     <- +1 artificial

**Regra:** ao varrer um parametro, TODOS os outros parametros da discretizacao
ficam FIXOS. Se `N` escala com o que voce varia, a diferenca entre duas
medidas mistura "efeito do parametro" com "efeito da resolucao".

**Efeito colateral descoberto:** os "expoentes locais subindo de 9.09 a 9.95"
que eu reportei no #27 como fenomeno fisico estavam CONTAMINADOS por isso.
A deriva pode ser real, mas parte dela e' artefato meu.

## L85. Verificar um numero contra outro experimento que calcula o MESMO objeto nao e' validacao

Na 1a versao do #28 eu montei 27 combinacoes de (c, p_max, m), todas com
"erro < 1%", e ia publicar como confirmacao da lei `beta = 2c p_max + 2m`.
Era CIRCULAR: o loop chamava a mesma funcao `var_k` que o #27 usou.

    #27 reportou   : 9.7041
    #28 recalculou : 9.7081    <- mesmo objeto, outra densidade

Concordar aqui nao prova nada. O que provou algo foi o caso PURO, onde um
lado e' quadratura e o outro e' forma fechada `(P-1) rmin^(P-1)`:
razao 0.999998 em 6/6.

**Regra:** para validar, os dois lados tem que ser derivados por caminhos
DIFERENTES. Duas execucoes do mesmo codigo com parametros diferentes nao sao
dois caminhos -- sao o mesmo caminho duas vezes. Teste: se eu apagar o codigo
de um dos lados e reescreve-lo do zero, ele ainda da' o mesmo numero? Se nao
posso responder, nao e' validacao.

## L86. Uma "lei" que nasce de tabela circular herda o erro da tabela

A lei `beta = 2c p_max + 2m` nasceu do ajuste na tabela circular do L85 e
carregava um +1 errado (o certo e' `2c p_max + 2m - 1`). Tambem escrevi que
"o +1 vem da projecao FWL", e MEDI que nao: projetado e cru dao o mesmo
expoente (dif 0.008).

**Regra:** quando um ajuste empirico produz um inteiro "quase redondo" com
desvio sistematico, desconfie do inteiro, nao do dado. O `+1` que eu queria
era artefato de quadratura (L84) e eu o reinterpretei como efeito fisico da
projecao. Duas explicacoes inventadas para o mesmo ruido numerico.

## L87. Forma fechada com termo constante: beta = 2m-1+2cp, transicao em t0=C/rmin^p

A integral `I = int r^(-2m)(r^p+C)^(-2c) dr` tem forma fechada por
`t = C/r^p`:

    I = (C^(1/p-2m/p-2c)/p) int_0^t0 t^(a+2c) (1+t)^(-2c) dt,  a=(2m-1)/p-1
    t0 = C/rmin^p

Para `t0 -> 0`:  `Var = 1/I ~ rmin^(2m-1+2cp)`.
Para o projeto (m=2,c=2,p=1.5): exponente 9.

**t0 e' o parametro de escala da transicao.** O expoente so' e' o
assintotico quando `t0 << 1`; em `t0 ~ 0.1` (regiao real do projeto,
rmin 3.2-4.36) a correcao e' grande (beta ~ 8.15).

**Regra:** quando uma lei e' assintotica, identifique o parametro
adimensional que controla a convergencia (aqui `t0 = C/rmin^p`) e reporte
o valor DELE na regiao de interesse. Sem isso, "expoente 9" sugere que 9
vale sempre, e vale so' quando `t0 << 1`.

## L88. Normalizar em rmax, quando rmax depende do parametro variado (TERCEIRA vez)

No #29 a funcao de variancia fazia `lW = lW - lW[-1]`, onde `lW[-1]` e' o
valor em `r = rmax`, e `rmax = 1000*rmin`. A escala de `W` passou a depender
de `rmin`, e como `Var ~ 1/W`, isso injetou um fator `rmin^-dependente`:
`beta` saiu `-4` em vez de `-10`.

Correcao: ancorar num `r_ref` ABSOLUTO (`W(r_ref=1)`), nunca em `rmax`.

**Isto e' o mesmo erro da L84**, onde `N = 60*ln(rmax/rmin)` dependia de
`rmin`. Duas formas do mesmo defeito: **qualquer quantidade usada para
escalar/normalizar NAO pode depender do parametro que esta' sendo variado**.

**Regra pratica:** antes de rodar uma varredura, liste tudo que entra no
calculo e marque o que depende do parametro. Se algo depende e nao deveria,
o resultado vai ter um expoente errado por um inteiro -- e o inteiro vai
parecer fisica.

## L89. O sinal de um expoente negativo pode ser a lei, nao um bug

No #29, `beta_proj = -10.0000` exato. Passei duas rodadas tentando
"consertar" antes de ver que era a resposta certa:

    Var_proj = 1/G_proj,  G_proj ~ rmin^(-10)  =>  Var_proj ~ rmin^(+10)
    d ln Var/d ln rmin = +10

`G_proj` cresce com `rmin` porque e' um QUADRADO de distancia (sempre >= 0).
A Gram crua decresce (`rmin^-9`) porque e' um produto interno de sinal livre.

**Regra:** antes de tratar um expoente inesperado como bug, pergunte se a
grandeza no numerador e' quadrado (>=0) ou produto interno (sinal livre).
Isso decide o sinal do expoente e nao ha' erro nenhum.

## L90. "Nao muda o expoente" pode depender de qual objeto voce compara

No #28 medi `Var` cru vs `Var` projetado com o MESMO N e a diferenca foi
0.008 -- conclui "projecao nao muda expoente". No #29, comparando os
objetos certos (G, nao Var) com pesos diferentes, a diferenca e' EXATAMENTE 1.

As duas coisas sao verdadeiras e nao se contradizem:

    mesmo peso      -> efeito desprezivel (0.008)
    peso diferente  -> efeito exato 1 no expoente da Gram

**Regra:** antes de afirmar "X nao afeta Y", diga em que regime, com que
peso/controle, e comparando qual objeto. "Nao afeta" sem regime e' uma
afirmacao que o proximo experimento derruba.

## L91. Busque o prior art ANTES de construir, nao depois de seis experimentos

O usuario pediu desde o inicio: "a cada descoberta busque na web algo sobre ela
para saber se ja existe". Eu obedeci caso a caso, mas sempre DEPOIS de
construir, e com buscas genericas ("GLS", "Cauchy") que voltaram genericas e eu
li como "nao existe".

No #30 fiz a busca certa -- especifica, no arXiv, com os termos do resultado --
e achei dois artigos de 2026 que cobrem os resultados centrais:

  arXiv:2609.21638 "Detectability limits of scaling laws"
    v = 1/S_1 como variancia da estimativa por sistema, com S_1 = variacao
    intra-sistema. "The prefactors eliminated". E' o meu #27 EXATO.
  arXiv:2611.13534 "Beyond the Log-Linear Frontier"
    "pre-asymptotic residue expansions", curvas que "bend away from a single
    power law". E' a mensagem do meu #29.

Custo: seis experimentos (#24-#29) construidos em cima de resultados ja'
publicados.

**Regra:** busca de prior art e' PRE-REQUISITO, nao pos-requisito. Antes do
primeiro calculo de uma linha nova:
  1. descreva o resultado esperado em 1 frase
  2. busque essa frase no arXiv com os termos tecnicos
  3. leia os 2-3 mais proximos, nao so' os titulos
Se a busca voltar generica, o problema e' a busca, nao a inexistencia.

## L92. "Clássico" e' um veredito a ser buscado, nao um selo a ser carimbado

Em cada doc #21-#29 eu escrevi uma secao "Prioridade" declarando o que era
classico e o que era nosso. Soava honesto. Mas eu estava carimbando "classico"
em coisas que nao tinha procurado, e "nosso" em coisas que eram classicas:

  escrevi "o resultado central e' FWL (1963)"     -- certo, mas entao o #27
                                                     nao devia existir como
                                                     "experimento"
  escrevi "a forma fechada e' integracao elementar" -- certo, entao o #29 nao
                                                     e' resultado
  escrevi "isto pode ser nosso" sobre a aplicacao -- nao busquei a aplicacao

**Regra:** a secao "classico vs nosso" so' vale se eu tiver LIDO o classico
que estou citando. Citar "FWL 1963" de memoria para me absolver e' pior que
nao citar -- da' aparencia de rigor sem o custo de ler.

## L93. Cinco de dez experimentos derrubaram um anterior: isso e' sinal de metodo, nao de progresso

A serie #21-#29 (9 experimentos) tem 5 que corrigem um anterior:
  #20 derruba o PR de #16/#18/#19
  #26 derruba r_min=3.2=ISCO (#20-#24)
  #27 derruba a atribuicao do #22 e a despriorizacao do #23
  #28 derruba a lei que o proprio #28 ia publicar
  #29 derruba a interpretacao do #27

Isso parece virtude (autocorrecao). Mas 5/9 significa que eu estava
publicando antes de verificar o suficiente. Autocorrecao em 55% dos casos e'
sintoma de pressa, nao de rigor.

**Regra:** se mais de ~1 em 4 experimentos precisa corrigir outro, o problema
nao e' a taxa de erro -- e' a taxa de PUBLICACAO. Espere mais antes de
commitar: em particular, procure a literatura e derive a forma fechada ANTES
de rodar o sweep.

## L94. Tres tentativas de novidade, tres prior arts: o terreno esta' cultivado

  #27 "variancia = inverso da Gram projetada"  -> arXiv:2609.21638 (2026)
  #29 "lei so' vale assintoticamente"          -> arXiv:2611.13534 (2026)
  #31 "ruido multiplicativo muda o expoente"   -> Harvey 1976, Park 1966

Cada busca certa levou UMA consulta. O custo de buscar antes era ~2 minutos;
o custo de nao buscar foi 11 experimentos (#21-#31) sobre resultados
publicados.

**O padrao nao e' azar.** Regressao com ruido heterocedastico, leis de
potencia e limites de deteccao sao areas com decadas de literatura. Trabalhar
nelas "inventando" sem ler garante redescobrir. Se o objetivo e' resultado
novo, o terreno tem que ser escolhido DEPOIS de ler, nao antes.

**Regra:** antes de escolher o proximo experimento, liste 3 termos tecnicos
que um autor da area usaria. Busque cada um. Leia o abstract dos 3 primeiros.
Se todos os 3 parecem "quase o que eu quero fazer", a area esta' cultivada --
mude de area ou mude a pergunta.

## L95. Soma nao e' integral: o expoente difere em 1 e isso vira uma "lei" errada

No #28 derivei `Var ~ (P-1) rmin^(P-1)` de uma INTEGRAL, mas o objeto e'
uma SOMA discreta sobre grade log. Medi:

  N=100:   soma 4.106158e-36
  N=1000:  soma 3.665732e-35
  N=10000: soma 3.623761e-34
  integral:        9.090909e-35   (constante)

A soma CRESCE com N e nao tem o expoente da integral. O expoente correto da
soma e' P, nao P-1. Daí `beta = 2m + 2c pmax` (sem o -1 que eu publiquei).

**Regra:** quando o objeto e' `X^T W X` numa grade finita, NAO aproxime por
`int w f^2 dr` para derivar o expoente. A soma de Riemann de uma potencia
negativa tem expoente diferente (o termo dominante da soma e' o MENOR termo,
enquanto na integral e' o maior). Ou derive a soma geometrica fechada
`(1-q^N)/(1-q)` explicitamente, ou meca sem derivar.

## L96. O placar honesto da linha: 0 resultados novos em 11 experimentos

Auditei #21-#31 com busca de prior art. O placar:

  #21 G = D H D              -> Cauchy 1841
  #22 Var ~ r^(2m+c-1)       -> caso particular de GLS/CRLB; 2609.21638
  #23 H = Hilbert, Cap       -> Hilbert; teoria do potencial (Widom-Wilf)
  #24 rho*rmin -> 1/4        -> Cap([a,b]) = (b-a)/4, elementar
  #25 determinante 2 rotas   -> Cauchy, correto mas trivial
  #26 r_min != ISCO          -> correcao minha (nao e' resultado)
  #27 Gram projetada         -> Frisch-Waugh-Lovell 1963
  #28 (P-1)rmin^(P-1)        -> ERRADA (soma != integral)
  #29 transicao t0           -> pre-assintotica; 2611.13534
  #30 auditoria              -> meta
  #31 beta = 2m+2c*pmax      -> Harvey 1976 / Park 1966

**Resultados novos: ZERO.**

Isso nao e' fracasso de execucao -- as contas passaram em verificacao cruzada
(rotas independentes, Fraction exato, mpmath dps=200). E' fracasso de
POSICIONAMENTO: eu escolhi um objeto no cruzamento de tres literaturas maduras
(econometria heterocedastica, leis de escala, aproximacao por monomios) e
trabalhei nele sem ler antes.

**Regra:** novidade nao vem de computar mais, vem de escolher onde computar. E
escolher exige ler a secao "Open problems" de papers recentes ANTES do primeiro
calculo. Nenhuma quantidade de rigor numerico compensa escolher um problema ja'
resolvido.

## L97. Autodiagnostico: 6 dos 11 experimentos derrubam um anterior

  #20 derruba #16/#18/#19    #27 derruba a atribuicao do #22
  #26 derruba #20-#24        #28 derruba a si mesmo (antes de publicar)
                             #29 derruba a interpretacao do #27
                             #31 derruba #28 e #29

**55% de taxa de autocorrecao.** Eu tratei isso como virtude ("honestidade")
nos docs. Mas a leitura correta e' outra: eu estava PUBLICANDO (commit+push) com
verificacao insuficiente, e a correcao vinha depois. Se eu tivesse feito a
busca de prior art e a derivacao analitica ANTES do primeiro commit, #28 e #31
nao teriam existido como experimentos errados.

**Regra:** taxa de autocorrecao acima de ~1 em 4 e' sintoma de publicar cedo,
nao de rigor. O custo da correcao publica (5 docs com errata) e' maior que o
custo de esperar 20 minutos antes do primeiro commit.

## L98. Encerrar uma linha e' uma decisao tecnica, nao uma desistencia

Depois de 3 tentativas de lacuna todas cobertas por prior art, o passo certo
nao foi o #33 -- foi parar e dizer isso. Continuar somando experimentos a uma
linha "intensamente cultivada" produz mais instancias de estatistica classica,
nao novidade.

O que sobra de valor real do projeto:
  - 5 licoes de metodo reutilizaveis (L84/L88, L85, L95, L91/L94, L93)
  - 1 erro factual corrigido no modelo fisico (r_min=3.2 != ISCO, #26)
  - uma cadeia de autocorrecoes documentada -- registro de COMO NAO FALAR

**Regra:** encerre uma linha quando a taxa de rebaixamento por prior art passar
de 1 em 3. Nao e' fracasso: e' o experimento dizendo onde NAO cavar. Degradar
isso em "continue cavando" e' gastar tokens para aprender o que a literatura ja'
sabe.

## L99. Look-elsewhere: merge local dentro de um grupo real para cedo

Tentei separar grupos de expoentes comparando pares com o limite de resolucao.
Falhou 0/8 com `K_limite` de 7 a 15 quando `K_true=3`. Diagnostico:

Uma SUBAMOSTRA de 10 pontos DENTRO de um grupo real, com 300 sistemas:
    se_subamostra = 0.03/sqrt(10) = 0.0095
    diferenca entre submedias por flutuacao ~ 0.013
    razao 1.4  -- vizinha do limite z=2

Logo o algoritmo para DENTRO do grupo, porque flutuacao local parece
separacao real. Com 300 sistemas ha' ~300 chances de achar um par que
"parece" separado (look-elsewhere), e a chance de nenhum parecer e' baixa.

Confirmado pelo outro lado: com K_true=1 o chi2 GLOBAL da' 306.9 contra
gl=299 (p~0.4) -- o teste global acerta, o merge LOCAL erra.

**Regra:** qualquer criterio de parada que olhe par a par precisa de correcao
para multiplas comparacoes (Bonferroni, FDR, ou um teste global). Um limite
derivado para UMA comparacao nao vale para ~N comparacoes. Esse e' o motivo
estrutural de o problema de clustering com limite derivado estar aberto.

## L100. Penalidade de BIC nao se aplica a chi2 (erro de 2 ordens de grandeza)

Tentei escolher K minimizando `chi2_dentro + k*log(n)`. Nunca acertou: K de
5 a 7 para K_true=3, e K=6 para K_true=1.

Diagnostico: `k*log(n) ~ 6*5.7 = 34` enquanto chi2 cai de 294 para 0 quando
k vai de 1 a n. A penalidade nunca compensa.

**O erro:** `-0.5*k*log(n)` e' a penalidade de BIC para a LOG-VEROSSIMILHANCA
de um modelo. chi2 nao e' -2 log-verossimilhanca de um modelo nessa
parametrizacao -- chi2 e' um estatistico de teste cuja distribuicao sob H0
tem media gl. A penalidade correta para uma sequencia de chi2 com
nao-centralidade crescente escala como ~2*gl*log(gl), e tem que ser derivada
do proprio limite de resolucao, nao importada.

**Regra:** antes de somar uma penalidade a um estatistico, confirme que a
penalidade corresponde aquele estatistico. "BIC" nao e' uma constante
universal de regularizacao; e' -0.5*k*log(n) APENAS para log-verossimilhanca.
Somar BIC a chi2 e' comparar unidades diferentes.

## L101. O limite derivado funciona; traduzir "ha estrutura" em "sao K grupos" nao

O que ficou claro no #33, medido nos dois sentidos:

  quando ha' UM grupo  : chi2 global = 306.9 vs gl=299  -> p~0.4  CORRETO
  quando ha' TRES      : chi2 global excede            -> detecta CORRETO

O limite de resolucao do 2609.21638 faz o seu trabalho. O que nao existe e'
a traducao "o teste global detectou estrutura -> os grupos sao exatamente
estes K". Essa traducao exige (a) correcao para multiplas comparacoes (L99)
e (b) uma penalidade derivada do limite (L100).

**Regra:** quando um problema aberto pede "um metodo que devolva X", os
autores normalmente ja' tem a PARTE FACIL (detectar que X existe). A parte
que falta e' a ESTIMACAO de X -- e ela costuma exigir penalidade derivada,
nao importada. Antes de atacar o problema, separe "detectar" de "estimar" e
verifique qual dos dois ja' esta' resolvido.

## L102. Teste o estatistico contra um baseline ALEATORIO antes de calibrar

Passei o #33 inteiro tentando achar a penalidade correta para `chi2_dentro`,
porque ele "quase funcionava": caia com k, dava valores plausiveis, mas nunca
acertava K. Tentei `k*log n`, `2k`, `k*log gl`, criterio de ganho -- nada.

O teste que eu devia ter feito PRIMEIRO: esse chi2 cai TAMBEM quando nao ha'
estrutura? Particao por quantis vs particao ALEATORIA (k=3):

  delta=0.000 (1 grupo real):  chi2 quantis=55.2   chi2 aleatoria=280.3  razao=0.197
  delta=0.400 (3 grupos reais): chi2 quantis=3906.5 chi2 aleatoria=33119.7 razao=0.118

A razao e' ~0.1 NOS DOIS CASOS. χ² dentro sempre melhora com mais grupos
porque agrupar vizinhos reduz variancia -- nao porque achou estrutura. O
estatistico nao carrega informacao sobre K, e nenhuma penalidade conserta um
estatistico sem informacao.

**Regra:** antes de calibrar qualquer penalidade/threshold, compare o
estatistico sob a hipotese ALTERNATIVA contra o que ele da' com uma particao
ALEATORIA do mesmo tamanho. Se as duas dao parecido, o estatistico nao mede o
que voce quer, e ajustar a penalidade e' trabalho perdido. Custa 10 linhas e
teria me poupado 2 experimentos.

## L103. Uma seed nao e' uma medida -- e o "alvo" pode estar errado

Dois erros no mesmo numero no #34:

1. O "5/8 acertos" do #34c usava UMA realizacao por delta. Com 20 replicas o
   numero real e' outro, e a variabilidade (dp=0.22 a 0.59) e' comparavel ao
   efeito que eu estava medindo. Medir K com uma seed e' sortear.

2. Eu declarei "alvo K=3 para todo delta>0". ERRADO: com delta=0.02 e
   se~0.03 por sistema, so' DOIS grupos sao resolviveis. Devolver 2 e' o
   comportamento CERTO. Eu estava medindo o metodo contra um gabarito que
   nao era o do problema.

**Regra:** quando o metodo devolve "menos que o verdadeiro", pergunte se o
verdadeiro e' RESOLVIVEL antes de contar como erro. Um gabarito que exige
distinguir o indistinguivel transforma acerto em erro. E sempre >=20 replicas
antes de reportar taxa.

## L104. O proprio codigo pode refutar o que o docstring afirma

Escrevi no docstring do #34 "cresce monotonicamente com a separacao". O script
calculou e imprimiu `monotono: False` -- a sequencia sobe ate delta=0.2 e
DEPOIS CAI (3.90 -> 3.90 -> 3.50). Mais separacao dando MENOS grupos e'
incoerente, e o defeito e' real (o scan do corte escolhe um corte que nao e' o
verdadeiro quando delta e' grande, e o Bonferroni derruba uma divisao).

**Regra:** se voce afirma uma propriedade no texto (monotonia, convergencia,
invariancia), o codigo tem que VERIFICAR essa propriedade e imprimir o
resultado. Propriedade afirmada e nao testada e' propaganda. Aqui ela era
falsa, e teria ido para o commit se o script nao checasse.

## L105. Ordenar por estatistica e cortar no meio NAO e' um teste

Escrevi um detector que ordenava as estimativas `b` e comparava as N/2 menores
com as N/2 maiores, chamando a razao de "z". Rodou com delta=0 (SEM estrutura)
e deu z~15 -- detectando 100% das vezes. Achei que fosse bug de poder; era bug
de conceito.

Medido, para calibrar:

  z em corte FIXO, sem ordenar : media -0.012  dp 1.025   -> N(0,1) correto
  z em corte FIXO, apos ordenar: media -14.966 dp 0.602   -> lixo
  max de z sobre cortes apos ordenar: ~14.93              -> lixo

A ordenacao INDUZ estrutura: por construcao, as N/2 menores sao menores que as
N/2 maiores. O "teste" mede a ordenacao, nao o dado. Corrigido usando a
particao verdadeira.

**Regra:** se o detector precisa ordenar o proprio estatistico antes de cortar,
ele esta' comparando grupos que ele mesmo criou. Um teste valido particiona por
uma variavel INDEPENDENTE do estatistico testado, ou usa uma estatistica que ja'
integra sobre todas as particoes com a distribuicao nula correta (como chi2 com
gl=n-1). Cheque sempre: com o efeito verdadeiro ZERO, a taxa de deteccao tem que
ficar perto de alpha. Se da' 100%, o "teste" e' um artefato.

## L106. Limite de informacao != limiar de deteccao cega: expoentes diferentes

O paper (2609.21638, Sec. E.2) deriva Delta_min ~ sigma_eff/sqrt(N), expoente
-1/2. Eu medi empiricamente onde cada detector cruza 50% de deteccao:

  detector CEGo (excess scatter, gl=N-1)         : expoente -0.2660
  detector que CONHECE os grupos (2 metades)     : expoente -0.4798

E a quantidade normalizada Delta_50*sqrt(N)/sigma:
  cego     : 5.71 -> 8.09 -> 7.78 -> 9.82 -> 11.65   (CRESCE)
  conhece  : 2.19 -> 2.58 -> 2.37 -> 2.47 -> 2.40    (PLANA)

O motivo: o teste cego precisa superar a CAUDA de chi2_{N-1}, cuja largura
cresce como sqrt(2N); da' lambda_50 ~ 2.33*sqrt(N) e, como lambda = N*Delta^2/
(4se^2), Delta_50 ~ N^(-1/4). O detector informado usa se_diff = 2se/sqrt(N) e
alcanca N^(-1/2) direto.

CONSEQUENCIA: -1/2 e' limite de INFORMACAO (referencial Cramer-Rao, atingivel
pelo GLS que conhece os grupos), NAO limiar de teste cego. Para reduzir a
separacao resolvivel por 2, o metodo cego precisa de 16x mais dados; o
informado precisa de 4x.

**Regra:** quando um paper da' um expoente de escala para "resolucao" ou
"detectabilidade", verifique se o estimador que ele pressupoe CONHECE a
estrutura. Todo limite tipo Cramer-Rao pressupoe isso. Um metodo automatico
que precisa DESCOBRIR a estrutura paga um expoente extra -- aqui, metade do
expoente. Nao e' contradicao do paper, e' uma distincao que ele nao faz.

## L107. Selecionar a particao com os dados e testa-la nos mesmos dados da' freq=1.0

Tentei um metodo em duas etapas: etapa 1 acha a particao por split otimo, etapa
2 testa a diferenca entre as medias dessa particao. Na MESMA amostra:

  delta=0.05, N=400 -> freq de deteccao 1.000
  delta=0.20, N=400 -> freq de deteccao 1.000
  delta=0.50, N=400 -> freq de deteccao 1.000

Nao existe limiar: detecta SEMPRE. Porque o split foi ESCOLHIDO para maximizar
o z; testar esse z depois e' ler de volta o criterio de escolha, nao testar.

Em amostra NOVA (particao pre-fixada), o mesmo procedimento da' expoente -0.28,
praticamente o cego (-0.25) e longe do informado (-0.50). Ou seja: nao havia
nada a transmitir.

**Regra:** sempre que um criterio de selecao e um teste usam os mesmos dados,
a taxa de deteccao vai a 1.0 sob H0 e o analista confunde isso com poder. A
unica medida valida e' aplicar a particao selecionada a uma amostra
INDEPENDENTE. Se o numero nao sobrevive a isso, ele era o vies.

## L108. Erro de atribuicao de rotulo: rotulo e' arbitrario, o erro nao e' 1

Bug meu no #36: calculei erro de atribuicao como `mean(rot != verdade)` e deu
1.000 para delta=1.0 -- ou seja, "100% errado" com separacao de 20 desvios,
impossivel. Causa: o split atribui 1 ao TOPO de b (maior expoente), enquanto
minha "verdade" marcava 1 no primeiro grupo. Rotulo binario e' ARBITRARIO.

Fix: erro = min(mean(rot != verdade), mean((1-rot) != verdade)).

**Regra:** com rotulo binario simetrico, qualquer metrica de concordancia tem
que ser invariante a troca de rotulo. Achar "modelo destruido" (erro ~1.0)
quando o modelo poderia estar perfeito com rotulos trocados e' um bug, nao um
resultado. Cheque `min(erro, 1-erro)` antes de se assustar.

## L109. Metrica que "depende de N" pode ser artefato da grade do sweep

No #36 o erro de atribuicao parecia crescer com N: 0.316 -> 0.406 ao longo do
sweep. Parecia um efeito -- mais sistemas, pior recuperacao.

Controle: fixei a separacao ADIMENSIONAL delta/se e variei N:
  N=100, 400, 1600 com delta/se=1 -> 0.303, 0.305, 0.302
  com delta/se=2                  -> 0.161, 0.162, 0.163
Praticamente identico. O erro depende so' de delta/se e concorda com
Phi(-delta/(2se)) na faixa <= 2.

O crescimento aparente vinha de a grade de delta ser GEOMETRICA em N no sweep
(delta_50 escala com N), entao N maior caia em delta/se menor -- e erro maior.
Era a grade, nao a fisica.

**Regra:** quando uma metrica parece depender do tamanho da amostra, fixe a
variavel ADIMENSIONAL relevante (aqui delta/se) e varie N sozinho. Se o efeito
desaparecer, ele era composicao da grade de varredura com a escala do ponto de
operacao. E' a mesma armadilha da L103 e da L84/L88: variavel de interesse
carregada junto com uma grandeza que nao devia entrar.
