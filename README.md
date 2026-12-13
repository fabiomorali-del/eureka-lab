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

## Estrutura

```
experimento_01_interestelar.py   # gera telemetria, roda PySR, testa cego, plota
receitas.py                      # receitas PySR 2.x testadas (reuso entre experimentos)
docs/
  LICOES.md                      # 9 lições medidas — com os erros cometidos
  ESTADO-DA-ARTE.md              # varredura arXiv/GitHub: o que muda o roteiro
  TRILHA.md                      # comandos verificados nesta máquina
resultados/
  resultado_01.json              # fronteira de Pareto completa + erros
  experimento_01.png             # lei descoberta vs verdade oculta
  parecer_thorne.md              # parecer do físico teórico (agente LLM)
  prompt_thorne.txt              # prompt autocontido enviado ao agente
  run.log                        # saída bruta da execução
```

## Lições que este repo guarda

`docs/LICOES.md` registra nove coisas medidas aqui, incluindo um erro meu que foi
corrigido: eu havia lido `equations_.iloc[-1]` (a equação mais **complexa**) e
concluído que a forma descoberta era instável entre seeds. Lendo o modelo
**selecionado**, a forma é `sqrt(1 - C/r)` em 5 de 5 seeds e a dispersão em `r_s`
cai para 0.0027 km. Como consequência, `receitas.py` nunca expõe `iloc[-1]`.

## Roteiro (de `docs/ESTADO-DA-ARTE.md`)

- **#02 Kerr** — `dτ/dt` só sonda `g_tt` e é cego ao sinal do spin; o discriminador
  é arrasto de referenciais (Ω prógrada vs retrógrada, raio do ISCO).
- **#03 LLM no loop** — o estado da arte (LLM-SR, SR-Scientist) usa o LLM para
  propor a *forma*, não só para interpretar. Nosso #01 usou o LLM só no fim.
- **#04 Restrição estrutural** — impor `G_μν = 8πG T_μν` como restrição; sem isso
  a "métrica descoberta" é ajuste de curva.

Lacuna verificada no arXiv (dez/2026): `abs:"symbolic regression" AND
abs:Schwarzschild` devolve **0 resultados**. Não há literatura aplicando SR para
descobrir métrica — é espaço aberto.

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
