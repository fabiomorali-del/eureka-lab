# Eureka #10 — Ruído correlacionado: a barra mente 3×

## O problema

Todos os experimentos #04–#08 usaram ruído **branco**. Telemetria real tem
memória. A comissão IAS avisou (Q5.1) que `s2` subestima sob correlação.
Nunca testamos. Agora testamos.

## Resultado 1 — não há viés

| φ | a médio | z do viés |
|---|---|---|
| 0.00 | +0.799669 | −0.38 |
| 0.60 | +0.797564 | −1.59 |
| 0.90 | +0.797178 | −1.24 |

3000 amostras, nenhum |z| > 3. OLS com erro correlato segue não-viesado —
teoria confirmada por medição.

## Resultado 2 — a barra mente, e mente 3×

| φ | sd OLS | sd real | mentira |
|---|---|---|---|
| 0.00 | 5.31e−02 | 4.20e−02 | 0.79 |
| 0.60 | 4.84e−02 | 8.30e−02 | 1.72 |
| **0.90** | 3.72e−02 | **1.20e−01** | **3.23** |

Com φ=0.9 você reporta incerteza **3× menor** que a real.

## Resultado 3 — nenhum método padrão conserta

Razão barra/sd_real (1.00 = honesta):

| φ | OLS | HAC | bloco | GLS(φ) | GLS(est) |
|---|---|---|---|---|---|
| 0.00 | 1.12 | 0.76 | 0.65 | 1.12 | 1.21 |
| 0.60 | 0.56 | 0.56 | 0.60 | 1.18 | 0.97 |
| **0.90** | **0.31** | **0.39** | **0.46** | **1.69** | **0.74** |

**Os três métodos "robustos" subestimam.** Nenhum acerta.

- **HAC/Bartlett:** precisa `L ~ 1/(1−φ)`; mesmo `L=60` chega a 0.56 porque a
  cauda do AR(1) decai geometricamente e o kernel nunca a captura.
- **Bootstrap em blocos de r:** quebra a relação funcional `r ↔ 1/Ω`. O ajuste
  passa a ver pontos que não formam reta. Erro meu de desenho.
- **GLS:** superestima (1.69), mas erra para o **lado seguro**.

Não existe barra honesta e não-conservadora com n=140 e correlação forte.
Existe escolher para que lado errar.

## Resultado 4 — a invariância vale para o erro INTEIRO

O #07 mostrou que escala de r não move o spin. Testei o caso forte:
**mesma realização de ruído**, escalas 1×/10×/100×.

| φ | desvio s=1 | desvio s=10 | desvio s=100 |
|---|---|---|---|
| 0.00 | −4.636178e−02 | −4.636178e−02 | −4.636178e−02 |
| 0.90 | −9.824481e−02 | −9.824481e−02 | −9.824481e−02 |

**Idêntico dígito por dígito.** Não é só o viés — é o erro inteiro,
com qualquer estrutura de ruído.

Consequência: erro de calibração de **escala** (distância, massa) não afeta o
spin, nem em viés nem em variância. A informação do spin está inteiramente no
intercepto, que não sabe onde está a origem de r.

## Dois erros meus

1. `atol=1e-14` no teste de identidade reportou `NÃO` para diferença de
   3.8e−14 (ruído de máquina). Corrigido para 1e−10. Os valores estavam
   certos; o veredito estava errado.
2. Numerei como #09 e **sobrescrevi** `resultado_09.json` de outro agente
   (experimento de custo de informação, 172 linhas de doc). Restaurado com
   `git checkout`, renumerado para #10.

O `write_file` recusou o `.md` por conteúdo não lido — e só por isso o dano
não foi maior. **A recusa não é burocracia: foi o único guarda que funcionou.**

## O que muda

Toda barra dos #04–#08 assumiu iid. Se os dados fossem reais e correlacionados,
**seriam 3× otimistas** — e `χ²_red` inflado, gerando rejeições espúrias.

Não invalida os resultados anteriores (eram brancos de fato), mas invalida a
**transferência** para dados reais.

**Regra: nenhuma barra como `s2` do OLS sem teste de autocorrelação nos
resíduos.** Havendo correlação, reportar GLS e declarar que é conservadora.

## Limites

Só AR(1). Ruído real pode ter memória longa (1/f), periodicidade, ou ser
não-estacionário. Só ruído aditivo em Ω. `φ` é do simulador, não estimado de
dados — e a estimativa com 140 pontos é viesada para baixo (0.683 vs 0.9).
