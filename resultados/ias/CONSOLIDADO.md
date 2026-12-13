# Painel IAS — Experimento #02/#03 (2026-12-13)

Consulta feita com o prompt autocontido `resultados/prompt_ias_02.txt` (todos os
números medidos embutidos, sem acesso a arquivos — restrição TEXT-ONLY do
protocolo IAS). Dois pareceres chegaram; um modelo (flint) devolveu 0 bytes.

## Convergência (o sinal forte)

**deepseek-v4-pro-0813** e **gemini-3.8-flash** responderam em paralelo, sem se
verem, e chegaram ao **mesmo mecanismo**: a degenerescência do #02 não se quebra
aumentando amostras em `r`; quebra-se no **ângulo**.

- deepseek: *"o termo degenerado é função só de r, enquanto o termo de Kerr é uma
  função específica e inseparável de r e theta. O filtro é: medir em dois ângulos
  e exigir que a diferença seja da forma `2M r a² cos²θ / (Σ(r² + a² cos²θ))`.
  Um falso positivo como o newtoniano não tem variação angular nenhuma e morre na
  primeira diferença polar."*
- gemini: *"a métrica de Kerr impõe `c₂(θ) = a² cos²θ`, que varia estritamente
  com a latitude, sendo identicamente zero no equador e máximo nos polos;
  qualquer contaminação esfericamente simétrica não apresentará essa
  modulação."*

**Esse é o achado do painel e virou o Experimento #03.** Verificado
independentemente: funciona (ΔAIC ~2×10⁴, controle negativo adversarial
correto).

## Achado do gemini verificado: o atrator 1/4 é identidade algébrica

Afirmação: o newtoniano `1 − 1.5/r` não "parece" ter `α ≈ 1/4` — ele **é**
identicamente a raiz dupla.

Verificação em SymPy:

```
(1 − 3/(2r))² = 1 − 3/r + 9/(4r²)          ← newtoniano ao quadrado
1 − 3/r + α·9/r²  com  α = 1/4              ← família com α=1/4
diferença = 0                               ← idênticos
discriminante de 1 − z + αz²  =  1 − 4α     ← zero em α = 1/4
com α=1/4 fatora como (z−2)²/4              ← raiz dupla
```

**Achado:** o limite de extremalidade `α ≤ 1/4` **não filtra nada**. Ele é a
fronteira de bifurcação da própria parametrização, e o newtoniano cai exatamente
nela por identidade. A heurística do "limite físico como filtro" (ideia nossa) foi
**descartada** por isso.

## Divergência real entre os dois

| pergunta | deepseek | gemini |
|---|---|---|
| α ≤ 1/4 é filtro legítimo? | "coincidência com cara de armadilha" — a proximidade de 1/4 não é atrator físico | "não é coincidência, é a fronteira analítica de bifurcação" |
| próximo passo | (a) g_tφ | (a) g_tφ |

Resolveram-se: gemini estava certo sobre o mecanismo (é identidade, não
coincidência estatística), deepseek estava certo sobre a **conclusão prática**
(1/4 não serve como filtro — só existe dentro da família que você já supôs). Os
dois se completam.

**Ambos recomendaram o mesmo próximo experimento:** observável que sonda `g_tφ`
(arrasto de referenciais), porque `dtau/dt` vê `a²` e `g_tφ` vê `a¹`, máximo no
equador — o oposto.

## Frase honesta (as duas, para escolher)

- deepseek: *"Medimos que `dτ/dt` em um ângulo único não distingue Kerr de uma
  família degenerada de curvaturas, e que a especificidade só é restituída por um
  observável que interroga a variação angular ou o arrasto de referenciais."*
- gemini: *"…a dilatação temporal de observadores estáticos é intrinsecamente
  incapaz de determinar o sinal do spin e apresenta degenerescência com
  curvaturas espúrias de segunda ordem."*

## Dissent registrado: `flint-v1.1-free` votou NO-GO

O terceiro consultor chegou depois (0 bytes na primeira leitura, 3591 B no fim) e
deu parecer **contrário** aos outros dois. Vale registrar porque a discordância é
estruturalmente correta e ainda assim errada na conclusão.

Argumento dele:

> *"a dependência em theta da forma exata da métrica … **não se encontra no mesmo
> espaço de dados**: estender o experimento para vários valores de theta e usar
> componentes como g_tphi seria outro alvo, não um teste desta projeção. Logo o
> eixo morre para este alvo."*

Escolha: **(d) abandonar o eixo**, apoiado em `A/σ_A = 611` (melhor caso) não
separar a família da degenerada.

**Onde ele acerta:** dentro da projeção radial (`α` único, um ângulo), ele tem
razão — nenhum critério de seleção resolve, e o Pareto nunca contém a família
correta. O raciocínio sobre a projeção colapsar a degenerescência é exato.

**Onde ele erra:** ele afirma que medir em vários θ "seria outro alvo, não um
teste". É a mesma pergunta com outro desenho. O #03 mediu em 5 ângulos e separou
Kerr de escalar com ΔAIC ~2×10⁴, incluindo um controle negativo adversarial
calibrado para ser idêntico a 40°. A premissa de que a degenerescência é
intransponível era **falsificável e foi falsificada**.

**Lição de método:** um NO-GO baseado em "isso não é testável" precisa vir com o
teste que ele consideraria decisivo. Se o teste é barato, faça o teste em vez de
aceitar o NO-GO. Este custou ~40 linhas de `curve_fit`.

---

## Falhas do painel

- `opencode/flint-v1.1-free` → **0 bytes** na primeira leitura; completou depois.
  Modelo grátis é lento neste tamanho de prompt — não ler cedo demais como
  dead-end.
- Nenhum dos três consultores apontou o viés de truncamento (`−2Ma⁴/r⁵`) que
  encontramos depois. O painel foi útil para **o mecanismo** (assinatura
  angular), não para **a calibração**.
- Placar útil: 2 convergiram no mecanismo correto e no próximo passo; 1 deu NO-GO
  com premissa refutável. Consenso não é verdade — mas convergência
  independente no mesmo mecanismo foi o melhor sinal que o painel deu.
