# Eureka #07 — A lei é exata na coordenada certa

## O achado

`Ω = √M/(r^1.5 + a√M)` parece exigir série de potências. Não exige. Invertendo:

```
1/Ω = r^1.5/√M + a
```

**Reta.** Resíduo medido: **1.1e-14** de r=3.2 a r=200.

## O que foi demolido (e a comissão estava certa)

O #06 dizia ter "0% de falso positivo" com consistência algébrica.
A comissão IAS (deepseek-v4-pro + gemini-3.8-flash, pareceres independentes)
mostrou que era artefato. Verifiquei os cinco pontos:

| objeção | veredito |
|---|---|
| `C·A/B²=1` não é das equações de Einstein | **certa** — é identidade de `1/(u+c)` |
| z=−94 é viés de truncamento | **certa** — a covariância do lstsq só vê ruído |
| a deformação entra em O(r⁻⁵), não em B | **certa e fatal** — ver abaixo |
| 0/200 não prova FP<1% | certa — regra dos três: <1.5% |
| testar deformação de massa | não é cega nesta base |

A terceira matou o #06. Medido: para `k=0.02`,
`dB/B = −7.3e−3` (B quase não muda) mas `dC = −0.954`.
O "poder de 68%" era **contaminação de C por aliasing no grid**, não
sensibilidade física. **O #06 mediu um artefato.**

## O que sobreviveu, e é melhor

Na base linearizada a deformação tem coeficiente próprio e exato:

```
1/Ω_def = r^1.5/√M + a + (a·k·r₀²)/r²
                        ^^^^^^^^^^^ γ
```

`γ` recupera `a·k·r₀²` com razão **1.0000** para k de 0.05 a 0.5. Zero aliasing.
A objeção da comissão é verdadeira na base antiga e irrelevante nesta.

E o **sinal do spin** sai do intercepto: `β = a`, correto em 100% de 300
realizações até σ=3e−5. O `g_tt` (#02) e o ΔΩ (#06) eram cegos ao sinal.

## Descoberta que ninguém previu: invariância de escala

A comissão alertou que o mapeamento de `r` geraria degenerescência entre r e a.
**Falso para erro multiplicativo:**

| escala aplicada a r | a recuperado | desvio |
|---|---|---|
| 1.0 | 0.800000000000 | 1.8e−14 |
| 0.9 | 0.800000000000 | 2.1e−14 |
| 2.0 | 0.800000000000 | −1.8e−14 |
| **10.0** | **0.800000000000** | **−1.8e−14** |

Erro de escala de **10×** em r não move o spin em 1e−14. Não é sorte numérica:
`x = r^1.5 → s^1.5·x` é absorvido inteiramente pela inclinação.

**Erro aditivo destrói:** offset +0.5 em r dá `a = −1.61`.

Consequência prática: se a incerteza em r vem de calibração de escala
(distância, massa), o spin é imune. Se vem de zero-point, não é.
Essa separação a formulação em série não oferecia.

## Onde ainda quebra (medido)

A base com γ (3 coeficientes) **não é utilizável sob ruído**:
`sd(γ) = 7.8` com σ=1e−6. O termo de deformação precisa de mais alavanca em
r pequeno. **O teste de deformação segue aberto.**

O que funciona robusto é o intercepto — a recuperação do spin.

Assume órbita circular equatorial. Excentricidade, inclinação e precessão
nodal quebram a forma e não foram testadas. Tudo sintético, ruído branco.

## A lição

O #06 e o #07 mediram o mesmo fenômeno. O primeiro achou um piso em σ=1e−5;
o segundo recupera o spin até σ=3e−5 com **dois termos** em vez de quatro.

Não foi dado, otimizador, nem número de termos. **Foi a coordenada.**

`Ω(r)` é série infinita. `1/Ω` contra `r^{3/2}` é uma reta.

O teto não era do fenômeno. Era de onde estávamos olhando.
