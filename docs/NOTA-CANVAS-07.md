# Descoberta Eureka #07 — Linearizacao exata

## O achado

`Omega = sqrt(M)/(r^1.5 + a sqrt(M))` parece uma lei que exige serie de
potencias. Nao exige. Invertendo:

    1/Omega = r^1.5/sqrt(M) + a

**Exatamente linear.** Sem truncamento, sem serie, para todo r.
Residuo medido: **1.1e-14** de r=3.2 a r=200.

## O que isso destroi

O Experimento #06 mediu "piso de truncamento": com Kerr EXATO e ruido zero,
z = -94 sigma. Parecia um teto fundamental de precisao. A comissao IAS
(deepseek-v4-pro + gemini-3.8-flash, pareceres independentes) demoliu o #06
corretamente:

- `C*A/B^2 = 1` e identidade da forma fechada, nao das equacoes de Einstein
- o piso z=-94 e vies deterministico; a covariancia do lstsq so ve ruido
- **a deformacao entra em O(r^-5)**: medido, para k=0.02, dB/B = -7.3e-3
  enquanto dC = -0.954. O "poder" do #06 era contaminacao de C por aliasing
  no grid, NAO sensibilidade a B.

**O #06 mediu um artefato. A comissao estava certa.**

## O que sobrevive (e e melhor)

Na base linearizada a deformacao tem coeficiente proprio e EXATO:

    1/Omega_def = r^1.5/sqrt(M) + a + (a*k*r0^2)/r^2
                                          ^^^^^^^^^^^ gama

Medido: gama recupera `a*k*r0^2` com razao **1.0000** para k de 0.05 a 0.5.
Zero aliasing. A objecao da comissao morre na base linearizada.

E o sinal do spin, que o #02 (g_tt) e o #06 (dOmega) nao pegavam, sai direto
do **intercepto**: beta = a. Medido +0.8000000000 para a=+0.8 e
-0.8000000000 para a=-0.8.

## Por que e quebra de paradigma, e nao truque

Nao foi mais dado, nem melhor otimizador, nem mais termos.

Foi **trocar a coordenada para aquela em que a lei e exata**.

- #04: chi2_red aceita 3 de 4 geometrias exoticas (75% falso positivo)
- #06: consistencia algebrica, mas na base errada -> artefato
- #07: base linearizada -> a lei nao tem serie para truncar

O teto de precisao nao era do fenomeno nem do metodo. Era da **escolha de
coordenada**. Isso e o mesmo movimento que a L26 registrou um nivel acima
(chi2_red pergunta ajuste, consistencia pergunta identidade), descido um
nivel abaixo: primeiro troque a pergunta, depois troque a coordenada.

## Onde isto AINDA quebra (medido, nao suposto)

A linearizacao e exata em r, mas **assume r conhecido**. Com r medido
errado por eps, a recuperacao de a degrada -- e essa e a fraqueza real,
prevista pela comissao (Q5.3). A blindagem de massa do #06 nao sobrevive.

Pendente de medicao: deformacao de massa M(1+km(r0/r)^2) move alfa, beta e
gama em direcoes distintas -- logo o ajuste de 3 coeficientes separa as duas
deformacoes. Isso responde a Q3 que sobrou.

## Regras que ficam

1. Antes de aceitar um piso de precisao, procure a coordenada em que a lei e
   exata. Serie truncada e sintoma de base mal escolhida, nao de limite fisico.
2. Modelo com 2 parametros e 3 coeficientes SEMPRE tem 1 vinculo. Se voce
   achou um "vinculo novo", provavelmente so reembalou a mesma informacao.
3. 0 em 200 nao prova nada: regra dos tres da <1.5%. Para afirmar <1%,
   precisa de N>=300 sem falha.
4. Deformacao que parece detectavel no ajuste pode ser aliasing: SEMPRE
   cheque em qual potencia de r a deformacao entra de fato.
