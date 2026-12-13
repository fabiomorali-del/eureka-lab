# Aberturas de navegador pelo egglog — causa, correção e guarda

**Data:** 2026-12-13. **Status:** corrigido e verificado.

---

## O sintoma

Entre 23:53 e 23:55 de 2026-12-12, cinco abas `data:text/html;base64,...` abriram
no Chrome do usuário, renderizando o **egglog visualizer** (`esm.sh/egraph-visualizer`)
com 5 snapshots de e-graph, todos da classe `E`.

O usuário perguntou, com razão, por que o agente estava abrindo páginas no
navegador dele.

## A causa raiz

`EGraph.saturate()` tem `visualize: bool = True` **por padrão**:

```python
def saturate(self, schedule=None, *, expr=None, max=1000,
             visualize: bool = True, print_frozen=False, **kwargs) -> None:
    ...
    finally:
        if visualize:
            VisualizerWidget(egraphs=egraphs).display_or_open()
```

E `display_or_open()`, fora do Jupyter, faz:

```python
data_uri = "data:text/html;base64," + base64.b64encode(html.encode()).decode()
webbrowser.open(data_uri)
```

Como o browser padrão da máquina é `google-chrome.desktop`, isso abre uma aba
no Chrome do usuário. **Uma aba por chamada de `saturate()`.**

O `egraph_classes.py` chamava `eg.saturate()` dentro de `provar_iguais()`, que é
usada por `classificar()` num **loop pareado O(n²)**. Com 14 expressões são até
91 chamadas — e as "4 configurações de regras" do experimento multiplicam isso.

Encontrado em `egraph_classes.py:123` (agora corrigido).

## Correção na origem (a que importa)

```python
eg.saturate(visualize=False)
```

`visualize=False` evita até a serialização do e-graph a cada passo, que é o custo
real de CPU. É a correção certa, não um paliativo.

**Verificado:** rodando com a guarda **desligada** (`EUREKA_ALLOW_BROWSER=1`),
`saturate(visualize=False)` terminou sem nenhuma tentativa de abrir aba.

## A guarda de ambiente (defesa em profundidade)

O venv `~/eureka-lab/.venv` é **compartilhado por vários agentes do canvas**.
Qualquer um que chame `saturate()` com o default abriria aba. Então instalei uma
guarda no venv:

- `.venv/lib/python3.12/site-packages/_eureka_nobrowser.py` — substitui
  `webbrowser.open` / `open_new` / `open_new_tab` por no-op, com log.
- `.venv/lib/python3.12/site-packages/_eureka_nobrowser.pth` — uma linha
  (`import _eureka_nobrowser`) que garante execução automática.

### Por que `.pth` e NÃO `sitecustomize.py`

**Uma `sitecustomize.py` dentro do venv nunca roda.** Existe
`/usr/lib/python3.12/sitecustomize.py` do sistema, e ele vence na ordem de
`sys.path`. Arquivos `.pth` são processados pelo módulo `site` sempre que o
`site-packages` está no path — então funcionam. Isso foi descoberto na prática:
a primeira tentativa com `sitecustomize.py` não teve efeito algum.

**Desativar quando a abertura for realmente desejada:**

```bash
EUREKA_ALLOW_BROWSER=1 python script.py
```

**Registro:** `~/.hermes/blocked-browser.log` — uma linha por tentativa:
`pid \t cwd \t tipo \t tamanho_da_url`.

## Verificação medida

| teste | resultado |
|---|---|
| guarda carrega automaticamente | sim (`_eureka_nobrowser` em `sys.modules`) |
| `saturate(visualize=True)` com guarda | **bloqueia**, loga `open 7902` |
| `saturate(visualize=False)` sem guarda | **zero tentativas**, nenhuma serialização |
| `EUREKA_ALLOW_BROWSER=1` | `webbrowser.open` volta ao original |
| Chrome real aberto durante os testes | **nenhum** |

## Correções aplicadas por outro ângulo (commit `43c1da0`, agente Thorne)

A verificação cruzada deste documento expôs que `egraph_classes.py` tinha **três
bugs simultâneos**, e o primeiro mascarava os outros dois. Corrigidos em
`43c1da0`:

| bug | sintoma | correção |
|---|---|---|
| **BUG-1** `:75` `E(i64(i + j))` | `AssertionError` no registro de `REGRAS_BASICAS` — morria no `@eg.register`, não em runtime | `E(i + j)`; `i, j` já são `i64` |
| **BUG-2** `check(ea == eb)` sem `let` | falhava **sempre**, inclusive com os dois lados idênticos: as expressões não pertenciam a e-graph nenhum | `ea = eg.let("ea", ea)` antes do `saturate` |
| **BUG-3** falta `a*(b/c) → (a*b)/c` | `(r-k)/r == 1-k/r` não prova | **não corrigido, documentado**: a regra dispara panic de overflow `i64` (`ESCALA=1e6`, dobra de constantes chega a 1e12 e estoura 2^63) |

**Verificado por mim, independentemente:** `python test_egraph_classes.py` passa
com 4/4 dentro da gramática (`2+r==r+2`, `2*(r+3)==2*r+6`, e dois negativos
corretamente recusados).

**O limite do BUG-3 é o que importa para o Eureka:** testei `1+1/r` vs `(r+1)/r`
e `1/r+1/r` vs `2/r` — ambos dão `False`. Não é regressão, é a gramática. A
tradução de `(r+1)/r` vira `E1000000/r * (E1000000 + r)`, e sem
`a*(b/c) → (a*b)/c` não há como fechar. Ou seja: **qualquer identidade racional
do tipo `1 - k/r` só é provável se for escrita na forma já distribuída**.

## A lição

Dois níveis, e os dois são necessários:


1. **Na origem:** nunca confiar em default de biblioteca que tenha efeito
   externo. `visualize=True` num loop O(n²) é 91 abas.
2. **No ambiente:** um venv compartilhado por múltiplos agentes precisa de
   guarda global, porque você não controla o código dos outros.

E a regra de diagnóstico: `webbrowser.open()` é o único caminho pelo qual Python
abre aba. Se uma aba apareceu, procure quem chamou — `display()`, `saturate()`,
`show()`, `plot()`. Não presuma má intenção do outro agente; ache a linha.

## Correção adicional pendente

`egraph_classes.py:75` tem um bug separado, encontrado durante a verificação:

```python
yield rewrite(E(i) + E(j)).to(E(i64(i + j)))   # AssertionError
```

`i64(...)` recebe um `i64`, mas `runtime.py:321` faz
`assert isinstance(args[0], int | float | str | bool)`. Ou seja, `i64` não é
aceito como entrada de `i64`. Isso quebra `REGRAS_BASICAS` inteira, e portanto
`provar_iguais`. Não é o mesmo problema das abas, mas impede qualquer prova.
