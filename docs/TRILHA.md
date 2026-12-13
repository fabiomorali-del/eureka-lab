# TRILHA — comandos verificados nesta máquina

Tudo aqui foi executado. Onde não foi, está marcado **NÃO TESTADO**.

Data da verificação: 2026-12-13. Host: Linux, 36 cores, 62 GB RAM, RTX 3050 6 GB.
Ambiente: `~/eureka-lab/.venv` (Python 3.12.3, PySR 2.7.3, Julia via juliapkg).

---

## Rodar o Experimento #01

```bash
cd ~/eureka-lab && source .venv/bin/activate
python experimento_01_interestelar.py
```

Saída esperada (~22 s após o bootstrap do Julia): fronteira de Pareto com 5–8
equações, a vencedora `sqrt((r - 3.001326)/r)`, erro cego ~0.0003, e o gráfico
em `resultados/experimento_01.png`.

---

## Receitas PySR 2.x

### Determinismo real (para reprodutibilidade de artigo)

```python
PySRRegressor(
    niterations=40,
    random_state=42,
    deterministic=True,
    parallelism="serial",   # OBRIGATÓRIO com deterministic=True
    populations=20,
)
```

Custo medido: serial ≈ paralelo em qualidade (`r_s=2.998802` vs `3.001326`).
Não é mais lento de forma perceptível neste tamanho de problema.

### Ler a equação SELECIONADA (não a mais complexa)

```python
eq   = modelo.sympy()          # modelo escolhido por model_selection
pred = modelo.predict(X)       # mesma equação

# para uma candidata específica da fronteira:
pred_i = modelo.predict(X, index=<numero_do_indice>)
```

**Nunca** use `modelo.equations_.iloc[-1]` como "o resultado" — é a mais
complexa. Erra 20–85× mais na extrapolação (ver `docs/LICOES.md`, L1).

### Extrair a raiz/limite da expressão descoberta

```python
import sympy as sp
eq = modelo.sympy()
simbolo = next(iter(eq.free_symbols))          # NÃO crie sp.Symbol('r', positive=True)
raizes = sp.solve(sp.Eq(eq, 0), simbolo)
r_critico = float(sp.N(raizes[-1])) if raizes else float("nan")
```

### Restrição dimensional (usar quando as unidades diferem)

```python
modelo.fit(X, y,
    variable_names=["r", "M"],
    X_units=["km", "Constants.M_sun"],   # sintaxe de DynamicQuantities.jl
    y_units="",                          # "" = adimensional
)
```

Combine com `dimensional_constraint_penalty=1e5` no construtor. Sem esse
penalty a restrição não é aplicada.

### Impor uma forma física (template)

```python
from pysr import TemplateExpressionSpec
spec = TemplateExpressionSpec(
    expressions=["f"], variable_names=["r"], combine="sqrt(1 - f(r))"
)
modelo = PySRRegressor(expression_spec=spec, binary_operators=["+","-","*","/"],
                       unary_operators=[], maxsize=8)
modelo.fit(X, y, variable_names=["r"])
# ATENÇÃO: modelo.sympy() levanta ValueError com template.
# Leia modelo.equations_["equation"]
```

### Descobrir derivada / antiderivada (operador D)

```python
spec = TemplateExpressionSpec(
    expressions=["f"], variable_names=["x"], combine="df = D(f, 1); df(x)"
)
modelo = PySRRegressor(expression_spec=spec, unary_operators=["sqrt"],
                       binary_operators=["+","-","*","/"])
modelo.fit(x[:, None], integrando)
```

**NÃO TESTADO neste repo** — documentado em `pysr.ai/dev/examples/physics`.
É a rota para descobrir equação diferencial em vez de ajustar curva.

### Semente de hipótese

```python
PySRRegressor(guesses=["sqrt(1 - 3/r)"], fraction_replaced_guesses=0.3)
```

A constante tem de ser **literal numérica**. `"sqrt(1 - c/r)"` falha no parse
do Julia. E palpite errado ancora mal: `sqrt(1 - 1/r)` levou a erro cego 50×
pior (ver LICOES.md, L6).

---

## Dados reais de ondas gravitacionais

`gwosc` 0.8.3 está instalado. A API mudou — `run_datasets()` não existe mais:

```python
import gwosc.datasets as ds

# nome do catálogo (NÃO a lista de eventos)
eventos = ds.find_datasets('GWTC-1-confident')
print(eventos[:5])        # ['GWTC','GWTC-1-confident','GWTC-1-marginal']

# exigiria a string de select do apiv2; a assinatura antiga dá:
#   ValueError: Could not parse select string
```

**NÃO TESTADO:** a extração efetiva de strain. O caminho documentado é
`gwosc.timeline`/`gwosc.api.fetch_catalog_json` + `gwpy.timeseries.TimeSeries.fetch_open_data(...)`.
Requer `pip install gwpy` (dry-run passou sem conflito neste venv).

Conectividade confirmada: `https://gwosc.org/` responde 200.

---

## Levantar a literatura (arXiv)

```bash
# busca simples
curl -s "https://export.arxiv.org/api/query?search_query=all:symbolic+regression&max_results=5"

# respeitar rate limit: ~1 req / 3 s, senão vem vazio sem erro claro
```

O `scripts/search_arxiv.py` da skill `arxiv` faz o parse do Atom XML.

**Achado negativo útil:** `abs:"symbolic regression" AND abs:Schwarzschild`
devolve **0 resultados** no arXiv (dez/2026). `abs:"symbolic regression" AND
abs:"general relativity"` devolve só trabalhos de turbulência/RANS mal
classificados. Não há literatura aplicando SR para *descobrir métrica*.

### Semantic Scholar (citações)

```bash
curl -s "https://api.semanticscholar.org/graph/v1/paper/arXiv:2404.18400?fields=title,citationCount"
```

**Rate limit agressivo:** 8 requisições paralelas → HTTP 429 em todas. Precisa
serializar com ~3.5 s entre chamadas e backoff de 6 s. Rodar 40 IDs em paralelo
é garantia de falha.

---

## Instalar os pacotes de física

```bash
source ~/eureka-lab/.venv/bin/activate
pip install gwosc gwpy lightkurve einsteinpy pysindy   # dry-run: sem conflito
pip install gwosc                                       # instalado, 0.8.3
```

Espaço livre: 641 GB. Sem conflito de dependência detectado no dry-run para os
cinco pacotes juntos.

---

## Chamar um LLM para o papel de físico teórico

Sem Ollama nesta máquina. O caminho que funciona é `opencode`:

```bash
cd ~/eureka-lab
P="$(cat resultados/prompt_thorne.txt)"
timeout 500 opencode run -m console-cantrustai/deepseek/deepseek-v4-pro-0813 "$P" \
  > resultados/parecer_thorne.md 2>&1
```

**Regra:** prompt autocontido, com todos os números medidos embutidos. O agente
não deve ler o código nem o gabarito — senão a interpretação fica contaminada.
Tempo medido: 3m20s, ~97 tok/s, 25 linhas de saída.

Modelos `-free` respondem em segundos e servem para sondar, mas erram números
com frequência: verifique toda afirmação quantitativa contra o seu próprio
cálculo antes de aceitar.
