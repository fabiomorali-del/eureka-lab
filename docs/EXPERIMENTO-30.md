# EXPERIMENTO #30 — Auditoria de prior art: o que **não** é nosso

**Data:** 2026-12-14
**Código:** `experimento_30_auditoria.py` · **JSON:** `resultados/resultado_30.json`

> Preferência do usuário, verbatim: *"a cada descoberta busque na web algo sobre
> ela para saber se já existe ou se é algo novo que criamos"*. Este experimento
> faz essa busca para toda a série #21–#29. O resultado é desconfortável.

---

## 1. O prior art que encontrei

### arXiv:2609.21638 — "Detectability limits of scaling laws" (2026)

Deriva o limite de resolução de expoentes de lei de potência via Cramér–Rao, em
painéis com prefatores desconhecidos por sistema. Citações textuais:

> *"This variance bound is attained by the generalized least-squares fit with
> **the prefactors eliminated**."*

> *"The GLS fit of Sec. A attains the resolution limit, allowing us to take
> **v = 1/S₁** as the variance of the per-system estimate."*

> *"A prefactor shift absorbs an exponent change wherever the size of a system
> does not change, so only **changes of size** are informative."*

**Mapeamento:** `S₁` é exatamente `‖Proj_⊥‖²_W`. A "eliminação dos prefatores"
deles **é** a minha projeção FWL. **O meu #27 é um caso particular do resultado
deles**, com peso isotrópico e duas colunas de base.

**Veredito: o #27 não é original.**

### arXiv:2611.13534 — "Beyond the Log-Linear Frontier" (2026)

Análise pré-assintótica de leis de potência via Mellin–Barnes. Citação:

> *"Empirical learning curves at finite model sizes systematically bend away
> from a single power law, requiring explicit **pre-asymptotic residue
> expansions**."*

**Mapeamento:** meu `t0 = C/r_min^p` é a escala característica da transição
pré-assintótica. Eles fazem isso com Mellin–Barnes (geral); eu com substituição
elementar (caso particular).

**Veredito: o #29 não é original como fenômeno.**

---

## 2. O que definitivamente **não** é nosso — 9 itens

| # | item | fonte |
|---|---|---|
| 1 | FWL / variável parcial como variância (#27) | Frisch–Waugh–Lovell 1963; com Cramér–Rao em 2609.21638 |
| 2 | Lei de potência só vale assintoticamente (#29) | 2611.13534 + literatura pré-assintótica |
| 3 | `∫ r^(−2m)(r^p+C)^(−2c) dr` (#29) | substituição elementar / beta incompleta |
| 4 | Determinante de Cauchy, `det H` exato (#21) | Cauchy, 1841 |
| 5 | `H` = Gram dos monômios `u²..u^(n+1)` em `[0,1]` (#23) | matriz de Hilbert, clássico |
| 6 | `Cap` do intervalo e taxa de decaimento (#24) | teoria do potencial: `Cap([a,b])=(b−a)/4` |
| 7 | Constante de Widom `(√2−1)²` (#23) | Widom–Wilf, anos 1960 |
| 8 | `Var ~ r^(2m+c−1)` para Gram crua (#22) | caso particular da fórmula geral de detecção |
| 9 | Gram projetada cresce com `r_min` (#29) | consequência de ser quadrado de distância |

**9 itens rebaixados.**

---

## 3. O que pode restar

1. A **aplicação** a deformação `r^-m` em curvas de rotação de Kerr com peso
   `r^-c`, e a lei `β = 2m−1+2cp` para este objeto. Não achei a fórmula — mas é
   **instância**, não teoria.
2. O número **43.9×** de erro de omissão da projeção neste modelo. Grandeza
   numérica do nosso caso.
3. A **cadeia de autocorreções** (#20, #26, #27, #28, #29). Valor de
   documentação.

**Nenhum destes é um resultado novo em matemática ou estatística.**

---

## 4. A conclusão desconfortável

A série #21–#29 **não produziu resultado novo** em matemática ou estatística.

O que ela produziu:

- **(a)** uma cadeia de autocorreções — **5 dos 10** experimentos da série
  derrubam um anterior (#20, #26, #27, #28, #29);
- **(b)** uma caracterização numérica de um objeto específico;
- **(c)** três erros meus, todos derrubados e registrados.

O valor está em **(a)** e **(c)**, não em novidade.

---

## 5. Por que isso aconteceu

Olhando a série inteira, o padrão é claro: eu estava **redescobrindo
estatística clássica** e apresentando como descoberta, porque não buscava a
literatura antes de construir. A busca que o usuário pediu — feita **agora**,
no #30 — levou duas consultas e encontrou dois artigos de 2026 que cobrem os
resultados centrais.

Isso não é um problema de rigor numérico (as contas estão certas, as
verificações cruzadas passaram). É um problema de **ordem de operações**: eu
deveria ter buscado o prior art no #21, antes de construir seis experimentos
em cima.

Registrado como **L91**.

---

## 6. O que fazer a seguir

O caminho não é abandonar a linha — é mudar o que se procura. Redescobrir
estatística clássica não vai gerar resultado novo por mais experimentos que eu
acrescente. As opções honestas:

1. **Procurar lacuna explicitamente**, não estrutura bonita. Ler os dois
   artigos de 2026 inteiros e achar o que eles **não** cobrem.
2. **Aceitar que esta linha está fechada** e mudar de objeto.
3. **Documentar o que existe** sem chamar de descoberta.

A opção 1 é a única que pode gerar algo novo, e exige ler antes de calcular.

---

## 7. Arquivos

- `experimento_30_auditoria.py` — 3 partes
- `resultados/resultado_30.json`
- Fontes: https://arxiv.org/html/2609.21638v1 · https://arxiv.org/pdf/2611.13534
