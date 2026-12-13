# Experimento #10 — Ruído correlacionado: a barra mente, a invariância não

**Data:** 2026-12-13. **Status:** concluído. Um resultado forte, um negativo incômodo.
**Código:** `experimento_10_ruido_correlacionado.py`. **JSON:** `resultados/resultado_10.json`.

> Numeração: o #09 já pertence ao experimento de custo de informação
> (`experimento_09_custo_informacao.py`). Este é o #10.

---

## Por que este experimento existe

Os experimentos #04 a #08 usaram **ruído branco gaussiano**. Telemetria real
nunca tem isso — astrometria, relógios, variabilidade estelar têm memória.

O parecer `metodologo_06` avisou (Q5.1): *"ruído real é correlato/não-gaussiano;
viola iid ⇒ s2 subestima ⇒ rejeições espúrias"*.

Nunca testamos. Aqui testamos.

## Protocolo

Ruído AR(1) estacionário, `φ = 0` branco, `φ→1` vermelho:

```
x[i] = φ·x[i−1] + ε[i],  ε ~ N(0, σ²(1−φ²))
```

`r` em 4.6..150 (140 pontos), `σ = 1e−6` absoluto. Cinco estimadores de barra
comparados contra a `sd` real medida em centenas de realizações.

## Resultado 1 — não há viés

| φ | a médio | sd real | z do viés |
|---|---|---|---|
| 0.00 | +0.799669 | 4.8e−02 | −0.38 |
| 0.30 | +0.798284 | 6.2e−02 | −1.51 |
| 0.60 | +0.797564 | 8.4e−02 | −1.59 |
| 0.90 | +0.797178 | 1.2e−01 | −1.24 |

Nenhum `|z| > 3` em 3000 amostras. OLS com erro correlato continua não-viesado.
É o que a teoria diz — agora **medido**, não assumido.

## Resultado 2 — a barra de erro mente, e mente por 3×

| φ | sd OLS | sd real | mentira |
|---|---|---|---|
| 0.00 | 5.31e−02 | 4.20e−02 | 0.79 |
| 0.30 | 5.12e−02 | 6.13e−02 | 1.20 |
| 0.60 | 4.84e−02 | 8.30e−02 | 1.72 |
| **0.90** | 3.72e−02 | **1.20e−01** | **3.23** |

Com `φ = 0.9` você reporta uma incerteza **3× menor** que a real.
Não é erro de cálculo: é a hipótese iid violada, e `s2` não sabe.

## Resultado 3 — nenhum método padrão de robustez conserta

Razão barra/sd_real (1.00 = honesta), 150–300 realizações por célula:

| φ | OLS | HAC | bloco | GLS(φ conhecido) | GLS(φ estimado) |
|---|---|---|---|---|---|
| 0.00 | 1.12 | 0.76 | 0.65 | 1.12 | 1.21 |
| 0.30 | 0.80 | 0.65 | 0.64 | 1.11 | 1.04 |
| 0.60 | 0.56 | 0.56 | 0.60 | 1.18 | 0.97 |
| **0.90** | **0.31** | **0.39** | **0.46** | **1.69** | **0.74** |

**Todos os três métodos "robustos" subestimam.** Nenhum acerta.

Por quê:
- **HAC/Bartlett:** precisa de `L ~ 1/(1−φ) = 10`, mas mesmo `L = 60` só chega
  a 0.56. O kernel pesa lags decrescentes e a autocorrelação do AR(1) decai
  geometricamente — a janela nunca captura a cauda inteira.
- **Bootstrap em blocos de `r`:** reamostra blocos de `r`, o que **quebra a
  relação funcional `r ↔ 1/Ω`**. O ajuste passa a ver pontos que não formam
  reta. Não é um estimador válido aqui — foi um erro meu incluir como opção
  e esperar que funcionasse.
- **GLS paramétrico:** superestima (1.69 em φ=0.9), mas **erra para o lado
  seguro**. Com φ estimado dos resíduos, subestima (0.74) porque o `φ`
  estimado é viesado para baixo (0.683 vs 0.9 real).

**Conclusão: não existe barra honesta e não-conservadora sob correlação forte
com 140 pontos.** O que existe é escolher para que lado errar.

## Resultado 4 — a invariância de escala é mais forte do que eu tinha medido

O #07 mostrou que erro multiplicativo em `r` não move o spin. Aqui testei o
caso forte: **mesma realização de ruído, escalas diferentes**.

| φ | desvio s=1 | desvio s=10 | desvio s=100 | idênticos? |
|---|---|---|---|---|
| 0.00 | −4.636178e−02 | −4.636178e−02 | −4.636178e−02 | **SIM** |
| 0.60 | +1.415343e−01 | +1.415343e−01 | +1.415343e−01 | **SIM** |
| 0.90 | −9.824481e−02 | −9.824481e−02 | −9.824481e−02 | **SIM** |

E sem ruído: `1.77e−14` em 1×, 3×, 10× e −2.08e−14 em 100×.

**O desvio é idêntico dígito por dígito entre 1× e 100×.** Não é só o viés que
é invariante — é o **erro inteiro**, com qualquer estrutura de ruído.

Consequência: **erro de calibração de escala (distância, massa) não afeta o
spin, nem em viés nem em variância.** A informação do spin está inteiramente
no intercepto, que não sabe onde está a origem de `r`.

## Erro meu, corrigido no caminho

Meu teste de identidade usou `atol=1e-14` e reportou `NÃO` para desvios
idênticos na prática (diferença 3.8e−14, ruído de máquina na própria conta).
Corrigido para `atol=1e-10`. Os valores estavam certos; o veredito estava errado.

## O que isto muda no projeto

Toda barra de erro publicada nos #04–#08 assumiu iid. Se os dados fossem reais
e correlacionados, **essas barras seriam 3× otimistas** — e `χ²_red` seria
inflado artificialmente, gerando rejeições espúrias.

Isso não invalida os resultados anteriores (eram sintéticos com ruído branco de
fato), mas invalida a **transferência** deles para dados reais.

**Regra nova: nenhuma barra de erro deste projeto é reportada como `s2` do OLS
sem um teste de autocorrelação nos resíduos.** Se houver correlação, reportar
GLS e declarar que é conservadora.

## Limites

- Só AR(1). Ruído real pode ter memória longa (1/f), periodicidade
  (variabilidade estelar) ou ser não-estacionário. Nada disso testado.
- Só ruído aditivo em `Ω`. Erro em `r` correlato não foi testado.
- `φ` é parâmetro do simulador, não estimado de dados reais. A estimativa de
  `φ` com 140 pontos é viesada para baixo (0.683 vs 0.9), e isso piora a barra.
- "Não existe barra honesta" vale para `n = 140`. Com mais pontos e blocos
  maiores, o bootstrap poderia funcionar.
