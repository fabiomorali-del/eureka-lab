# Técnica Eureka — Linha de base exata

## O procedimento, em três passos

**1. Escreva a lei como série.** Descubra em que potências ela se organiza.
`Ω = A r^{-3/2} + B r^{-3} + C r^{-9/2} + …`

**2. Procure a inversão que a torna exata.** Não é ajuste, é álgebra.
`1/Ω = r^{3/2}/√M + a` — dois termos, resíduo 1.1e−14.

**3. Leia a física nos coeficientes da forma exata.**
Intercepto = spin (com sinal). Inclinação = massa (1/√M).

## Por que funciona

Séries truncadas geram viés que *parece* sinal. A linearização remove o
truncamento porque remove a série. O que sobra é ruído puro, e ruído puro
tem estatística conhecida.

| | base em série | base exata |
|---|---|---|
| termos | 4 | **2** |
| resíduo (σ=0) | z = −94σ | **1.1e−14** |
| sinal correto até | σ=1e−5 | **σ=3e−5** |
| piso de truncamento | sim | **não existe** |

## As quatro regras

1. **Antes de aceitar um piso, procure a coordenada em que a lei é exata.**
   Série truncada é sintoma de base mal escolhida, não de limite físico.

2. **Modelo com 2 parâmetros e 3 coeficientes sempre tem 1 vínculo.**
   Se você achou um "vínculo novo", provavelmente reembalou a mesma informação.

3. **Deformação que parece detectável pode ser aliasing.** Cheque em qual
   potência de r ela entra de fato. Medido: k=0.02 muda C em −0.95 e B em
   −0.007. O sinal estava em C, não em B.

4. **0 em 200 não prova nada.** Regra dos três: <1.5%. Para afirmar <1%,
   precisa de N≥300 sem falha.

## Onde a técnica NÃO se aplica (medido)

- **Termo de deformação:** `γ` tem sd=7.8 com σ=1e−6. Fracamente identificável
  na faixa testada. Precisa de alavanca em r pequeno.
- **Erro aditivo em r:** a linearização absorve escala (10× não move o spin)
  mas offset +0.5 dá a=−1.61.
- **Órbitas não circulares:** a forma exata assume equatorial circular.
  Excentricidade e inclinação não foram testadas.

## O que isso muda no projeto

O roteiro previa "g_tφ porque carrega a¹". Errado: ΔΩ depende de a², é par,
cego ao sinal. O sinal está no intercepto de 1/Ω — e sai sem série.

Isso vale como padrão para os próximos observáveis: antes de medir, pergunte
em que coordenada a lei é exata. Depois meça lá.
