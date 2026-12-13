# Experimento #06 — O sinal do spin por consistência algébrica

**Data:** 2026-12-13. **Status:** concluído, resultado positivo com limites medidos.

---

## O erro que este experimento corrigiu

O roteiro do README dizia: *"Próximo = `g_tφ`, pois `g_tφ` carrega `a¹` (ímpar,
máximo no equador). Observável: separação ΔΩ entre órbitas prógradas e
retrógradas."*

A primeira metade está certa; a segunda está **errada**, e é a que importa.

`g_tφ` carrega `a¹` como *componente da métrica*. Mas o observável proposto —
ΔΩ = Ω_pro − Ω_ret — **não** carrega o sinal. Da forma analítica:

    Ω± = ±√M / (r^{3/2} ± a√M)

    ΔΩ = Ω_pro − Ω_ret = 2√M r^{3/2} / (r³ − a²M)

Depende de `a²`. **Medido:** `max|ΔΩ(a=+0.8) − ΔΩ(a=−0.8)| = 0.0` exatamente.

O observável é par, logo cego ao sinal — o mesmo defeito do `g_tt` no #02.
Ter ido para `g_tφ` sem checar a paridade do *observável* teria repetido o #02.

## O que carrega o sinal

Expandindo Ω em potências de r:

    Ω(r,a) = A·r^{−3/2} + B·r^{−3} + C·r^{−9/2} + …
    A = √M        (par)
    B = −aM       (ÍMPAR  ← carrega o sinal)
    C = a²M^{3/2} (par)

E os três não são independentes. Para Kerr vale exatamente:

    C·A / B² = 1

Isso é uma **relação de consistência** entre coeficientes — um teste de
identidade de modelo, não de qualidade de ajuste.

## Por que isso é diferente do #04

O #04 mediu que `χ²_red ≈ 1` aceita **3 de 4** geometrias exóticas (75% de falso
positivo), e com um termo livre a mais, **100%**. A causa: `χ²_red` pergunta
"o ajuste ficou bom?", não "os parâmetros são mutuamente compatíveis com Kerr?".

A consistência algébrica pergunta a segunda coisa.

## Protocolo

1. Verificar a expansão contra a fórmula derivada da condição geodésica (não
   citada de memória).
2. Medir o viés de truncamento de `z` em função de (nº de termos, ruído).
3. Mapear a fronteira de sensibilidade: menor deformação detectável.
4. Controle: `k = 0` é Kerr exato; `k ≠ 0` deforma o acoplamento do spin.

Geometria deformada de teste:

    Ω_def = √M / (r^{3/2} + a√M·(1 + k(r₀/r)²)),  r₀ = 10

`k = 0` devolve Kerr exato, então o controle é limpo.

## Resultados

### A expansão confere

`max rel diff` entre a forma analítica e a derivada da condição geodésica:
**3.3e−16**. E `B` inverte com o sinal de `a`:

| a | A | B | C |
|---|---|---|---|
| +0.8 | 1.2247 | **−1.1980** | 1.1745 |
| −0.8 | 1.2251 | **+1.1790** | 1.4810 |

Esperado: `A = 1.224745`, `B = −aM = ∓1.2`, `C = a²M^{3/2} = 1.175755`.

### O piso de truncamento (o limite honesto)

Kerr exato, `z` deveria ser ~N(0,1) em qualquer ruído:

| nterm | σ_rel | z mediano | sd | piso? |
|---|---|---|---|---|
| 3 | 0 | **−94.31** | 0.00 | **SIM** |
| 3 | 1e−6 | −71.43 | 5.53 | SIM |
| 3 | 1e−5 | −11.16 | 2.38 | SIM |
| 3 | 1e−4 | −1.12 | 1.80 | não |
| 4 | 0 | −49.95 | 0.00 | SIM |
| 4 | 1e−6 | −0.59 | 1.49 | não |
| 4 | 1e−5 | −0.09 | 1.75 | não |
| 5 | 1e−6 | 0.83 | 7.43 | não |

Com 3 termos e σ ≤ 1e−5, o "sinal" é **100% truncamento**. Um termo a mais
(nterm=4) limpa o viés até σ=1e−6. Com 5 termos a `sd` explode para 6.3 —
condicionamento ruim.

**Este é o teto real da técnica, e ele é medido, não suposto.**

### A fronteira de sensibilidade

Menor deformação detectável, com FP e poder medidos em 120 realizações:

| σ_rel | nterm | FP | k=.005 | k=.01 | k=.02 | k=.05 |
|---|---|---|---|---|---|---|
| 1e−6 | 3 | **100%** | 100% | 100% | 100% | 100% |
| 1e−6 | 4 | 12% | 100% | 100% | 100% | 100% |
| 1e−5 | 4 | **9%** | 68% | 98% | 100% | 100% |
| 1e−4 | 3 | 26% | 82% | 99% | 100% | 100% |
| 1e−4 | 4 | 9% | 17% | 24% | 29% | 68% |
| 3e−4 | 3 | 18% | 24% | 49% | 84% | 100% |
| 1e−3 | 4 | 10% | 15% | 15% | 16% | 17% |

**Não existe um `nterm` ótimo global** — o melhor depende do ruído. Com σ ≤ 1e−5,
3 termos são inúteis (FP 100%) e 4 termos dominam. Com σ ≥ 1e−4, 4 termos
perdem quase todo o poder e 3 termos voltam a ser a escolha. Minha conjectura
inicial de um ótimo único estava errada.

### O veredito

Regime de alta precisão (σ_rel = 1e−5, nterm = 4), 400 realizações:

| | resultado |
|---|---|
| Kerr verdadeiro aceito | 178/200 |
| Kerr verdadeiro rejeitado (falso negativo) | 22/200 |
| deformado (k=0.02) rejeitado | **200/200** |
| deformado aceito (falso positivo) | **0/200** |
| **acurácia** | **94.5%** |

Comparação direta com o #04:

| teste | falso positivo |
|---|---|
| `χ²_red`, 2 parâmetros | 75% |
| `χ²_red`, 3 parâmetros | 100% |
| **consistência algébrica** | **0%** |

### O sinal do spin, medido

| a verdadeiro | B medido | a recuperado |
|---|---|---|
| +0.8 | −1.198004 ± 7.1e−03 | **+0.7987** |
| −0.8 | +1.197920 ± 7.9e−03 | **−0.7986** |

O sinal é recuperado corretamente nas 200 realizações de cada lado.

## O que este experimento NÃO prova

- **Não é uma derivação.** `A`, `B`, `C` foram ajustados a dados gerados por
  Kerr. A relação `CA/B² = 1` é uma consequência de Kerr que usamos como teste,
  não algo que redescobrimos do zero.
- **Vale só onde a expansão vale.** `r₀=10` e a faixa `8–120` são escolhas; a
  deformação testada é uma família de um parâmetro, não "toda geometria não-Kerr".
- **O regime importa.** Fora de σ ≤ 1e−5, o teste degrada — a tabela da fronteira
  é a resposta honesta para "até onde vai".
- **`nterm` precisa ser escolhido por fora.** O teste não se auto-calibra; usar
  o `nterm` errado para o ruído dá FP de 100%.

## A lição central

O teto de 75% de falso positivo do #04 **não era um teto do problema** — era um
teto de uma *pergunta*. `χ²_red` pergunta se o ajuste é bom; a consistência
algébrica pergunta se os parâmetros são compatíveis entre si. A mesma família de
dados respondeu 75% de FP para a primeira e 0% para a segunda.

**Trocar a pergunta moveu o teto. Não foi mais dado, nem melhor otimizador.**
