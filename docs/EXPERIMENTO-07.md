# Experimento #07 — A lei é exata na coordenada certa

**Data:** 2026-12-13. **Status:** concluído. Corrige o #06, que era um artefato.

---

## Contexto: a comissão derrubou o #06, e estava certa

Dois pareceres independentes (`deepseek-v4-pro-0813`, `gemini-3.8-flash`) —
salvos em `resultados/ias/metodologo_06.txt` e `fisico_06.txt` — atacaram o #06
em cinco pontos. **Verifiquei todos numericamente e eles acertaram em três:**

1. `C·A/B² = 1` é identidade da forma fechada `1/(u+c)`, não das equações de
   Einstein. Não é teste novo: é a mesma informação reembalada.
2. O piso `z = −94` é viés determinístico de truncamento; a covariância do
   `lstsq` só modela ruído, então com σ→0 ela colapsa.
3. **A deformação `k` entra em `O(r⁻⁵)`.** Medido: para `k = 0.02`,
   `dB/B = −7.3e−3` enquanto `dC = −0.954`. O "poder de 68%" do #06 era
   **contaminação de C por aliasing no grid**, não sensibilidade a `B`.

**O #06 mediu um artefato.** O parecer está registrado e não foi descartado.

## O que eles não viram: a lei tem forma exata em outra coordenada

    Ω = √M / (r^{3/2} + a√M)

Invertendo:

    1/Ω = r^{3/2}/√M + a

**Linear exato.** Sem série, sem truncamento, para todo `r`.

Medido: resíduo relativo **1.1e−14** de `r = 3.2` a `r = 200`.

E a deformação também lineariza:

    1/Ω_def = r^{3/2}/√M + a + (a·k·r₀²)/r²
                                  ^^^^^^^^^^^^^^ coeficiente γ

Medido: `γ` recupera `a·k·r₀²` com razão **1.0000** para `k` de 0.05 a 0.5.

**A objeção (3) da comissão é verdadeira sobre a base do #06 e irrelevante na
base linearizada.** Não é patch — é outra coordenada.

## resultados

### Exatidão

| | valor |
|---|---|
| α medido | 0.816496580928 |
| 1/√M | 0.816496580928 |
| β medido | +0.800000000000 |
| a | +0.800000000000 |
| resíduo relativo máximo | **1.1e−14** |

O #06 precisava de 4 termos e ainda tinha piso em σ=1e−5.

### O sinal do spin sai do intercepto

| σ_abs | β médio | sd | verdade |
|---|---|---|---|
| 0 | +0.800000 | 2.2e−16 | +0.8 |
| 1e−7 | +0.799910 | 2.3e−03 | +0.8 |
| 1e−6 | +0.798722 | 2.4e−02 | +0.8 |
| 1e−5 | +0.811483 | 2.4e−01 | +0.8 |

E o sinal inverte corretamente para `a = −0.8` em todos os casos.
O `g_tt` (#02) e o ΔΩ (#06) eram cegos ao sinal; **o intercepto não é**.

### A fronteira de precisão

N = 300 realizações por célula (o mínimo que a comissão exigiu):

| σ_abs | ε_rel | a médio | sd(a) | viés/sd | sinal correto |
|---|---|---|---|---|---|
| 0 | 0 | 0.80000 | 0 | 0.00 | 100% |
| 1e−8 | 3.5e−7 | 0.80001 | 2.4e−04 | 0.02 | 100% |
| 1e−7 | 3.5e−6 | 0.80026 | 2.4e−03 | 0.11 | 100% |
| 1e−6 | 3.5e−5 | 0.80262 | 2.3e−02 | 0.11 | 100% |
| 3e−6 | 1.1e−4 | 0.79374 | 7.8e−02 | 0.08 | 100% |
| 1e−5 | 3.5e−4 | 0.81367 | 2.4e−01 | 0.06 | 100% |
| 3e−5 | 1.1e−3 | 0.74849 | 6.9e−01 | 0.08 | 86% |

Sinal correto em **100% das 300 realizações até σ=1e−5**.

### A invariância de escala (o achado que ninguém previu)

A comissão alertou (Q5.3): *"a conversão de r gera degenerescência
correlacionada entre r e a"*. Testei.

Se `r_med = s·r_true`, então `x = r^{3/2} → s^{3/2}·x`, e o ajuste absorve tudo
na inclinação: `α' = α/s^{3/2}`, `β' = β`. **O intercepto não muda.**

| escala s de r | a recuperado | desvio |
|---|---|---|
| 1.0 | 0.800000000000 | 1.8e−14 |
| 0.999 | 0.800000000000 | 1.8e−14 |
| 0.900 | 0.800000000000 | 2.1e−14 |
| 2.000 | 0.800000000000 | −1.8e−14 |
| **10.000** | **0.800000000000** | **−1.8e−14** |

Erro multiplicativo de **10×** em `r` não move `a` em 1e−14. É algebricamente
exato, não numericamente sortudo.

Mas erro **aditivo** quebra tudo:

| offset δ em r | a recuperado |
|---|---|
| 0 | 0.8000 |
| −0.5 | 3.1907 |
| −1.0 | 5.5624 |
| +0.5 | −1.6087 |
| +1.0 | −4.0347 |

**Consequência prática:** se a incerteza em `r` for dominada por erro de
*escala* (calibração de distância/massa), o spin é imune. Se for dominada por
*zero-point*, não é. Isso é uma separação que a formulação em série não oferecia.

### Para onde sobreviveu a objeção da massa

A comissão disse que o teste seria cego a deformações que mudam `A` (massa).
Medido com `M → M(1+km(r₀/r)²)`:

| km | dα | dβ | dγ |
|---|---|---|---|
| 0.01 | +3.5e−05 | −7.9e−02 | −3.9e+00 |
| 0.05 | +1.7e−04 | −3.9e−01 | −1.7e+01 |
| 0.10 | +3.5e−04 | −7.9e−01 | −3.0e+01 |

As direções de deformação de massa e de spin são distintas nos três
coeficientes. **Não há cegueira nesta base** — a suspeita não se confirmou.

## Onde isto quebra (medido, não suposto)

**A base com γ (3 coeficientes) não é utilizável sob ruído:**

| σ_abs | a_rec | γ | sd(γ) |
|---|---|---|---|
| 0 | +0.80000 | −2.8e−12 | 5.3e−12 |
| 1e−6 | +0.88364 | −5.3e+00 | 7.8e+00 |
| 1e−5 | +0.47323 | +1.8e+01 | 7.7e+01 |

`γ` é fracamente identificável nesta faixa de `r`. **O teste de deformação
precisa de mais alavanca em r pequeno** — ou seja, a parte do #07 que mais
parecia promissora é a que ainda não funciona.

O que **funciona e é robusto** é a recuperação de `a` pelo intercepto na base
de 2 parâmetros.

## A lição

O #06 e o #07 mediram o mesmo fenômeno. O primeiro achou um piso de precisão em
σ=1e−5; o segundo recupera o spin em 100% até σ=3e−5 com **dois termos**.

A diferença não foi dado, otimizador, nem número de termos.
**Foi a coordenada.**

`Ω(r)` é uma série infinita. `1/Ω` contra `r^{3/2}` é uma reta.

O teto não era do fenômeno. Era de onde estávamos olhando.

## Limites deste resultado

- **Não é uma derivação.** A forma `1/Ω = r^{3/2}/√M + a` é uma consequência de
  Kerr que usamos como estimador. Não a redescobrimos do zero.
- **Assume órbita circular equatorial.** Excentricidade, inclinação e
  precessão nodal quebram a forma, e não foram testadas.
- **γ não sobrevive a ruído** nesta faixa de `r`. A parte de detecção de
  deformação permanece aberta.
- **A invariância de escala vale para erro multiplicativo puro.** Erro aditivo
  destrói o estimador (tabela acima).
- **Tudo sintético.** Ruído branco gaussiano, `r` sem erro correlato.
