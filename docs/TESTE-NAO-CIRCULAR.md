# Teste NÃO-CIRCULAR — desenho (não é o #03 angular)

**Status:** desenho, não executado. Escrito depois do Exp. α (nota: o "#03"
angular, de Kerr, é outro experimento — ver `docs/EXPERIMENTO-03.md`).
**Motivação:** #01 e #02 são ambos circulares — nós geramos os dados com a
resposta. O #02 mediu o poder do desenho, não a natureza. Este documento define
o que seria preciso para sair da circularidade e ser testável com telemetria.

---

## O problema da circularidade, em uma frase

Se nós escrevemos `y = sqrt(1 - rs/r + α(rs/r)²)` para gerar os dados, então
"o PySR redescobriu a família" é uma afirmação sobre o **pipeline**, não sobre o
**espaço-tempo**. O #02 tornou isso explícito ao mostrar que a leitura de α não
é sequer específica: um newtoniano puro `1 − 1.5/r` produz α aparente = 0.25.

---

## Três rotas, ordenadas por honestidade

### Rota A — dado real, resposta desconhecida (a única que vale)

A sonda mede `(r, dτ/dt)` de uma fonte real. Nós **não** sabemos a resposta.
Critérios de aceitação:

1. O dataset existe publicamente e tem `r` e um observável de redshift/tempo
   próprio medidos, com incerteza declarada por ponto.
2. A faixa de `r` cobre onde o termo de interesse é mensurável — no #02 isso
   significou concentrar 94% do sinal em 9 pontos. Dado real frequentemente
   **não** tem essa cobertura, o que é em si um resultado.
3. O ruído é heterocedástico e sistemático, não gaussiano iid. O pipeline do #02
   assume σ constante — **todo intervalo de confiança do #02 é otimista** se
   aplicado a dados reais.

Candidatos concretos, com o que falta:

| sistema | observável de tempo próprio | o que falta |
|---|---|---|
| **S2/Sgr A\*** (GRAVITY) | precessão de Schwarzschild, não redshift | `dτ/dt` não é medido; a precessão é uma integral da órbita |
| **Pulsares binários** (PSR B1913+16, J0737−3039) | `Ṗ_b` = redshift + decaimento orbital | degenerescência com massa e EoS; precisa de timing de anos |
| **Anãs brancas em binárias** | deslocamento gravitacional de linhas | resolução espectral insuficiente para σ ~ 1e−3 |
| **Relógios ópticos em Terra** | redshift de altitude (Pound–Rebka moderno) | diferença de `r` minúscula; não é campo forte |

**Conclusão honesta da rota A:** não existe, hoje, um dataset público que
forneça `(r, dτ/dt)` com cobertura perto do horizonte. A "telemetria de sonda"
do #01/#02 é ficção científica plausível — o experimento é sobre o **método**,
e o relatório deve dizer isso na primeira linha, não na última.

### Rota B — dado sintético de uma física que NÃO está na gramática

Não quebra a circularidade, mas mede a **especificidade** — que é o que faltou
no #02. Gera-se telemetria de:

1. **Hayward/Bardeen** (regular black hole): `f = 1 − rs r²/(r³ + l³)` — não é
   potência de `1/r`, logo a família do #02 não a contém.
2. **Kerr no plano equatorial**: `g_tt` difere a O(a²) e é **cego ao sinal** do
   spin; o arrasto está em `g_tφ`. Um pipeline que só olha `g_tt` deve
   **declarar-se incapaz** — se ele reportar um bom ajuste, é falso positivo.
3. **Simpson–Visser** (bounce): `f = 1 − rs/sqrt(r² + a²)`, sem horizonte.

O critério de sucesso da rota B é **negativo**: o pipeline deve preferir a forma
certa ou **recusar** a família do #02. Um ajuste apertado da família errada é
falha, não sucesso.

### Rota C — o teste que quase ninguém faz: previsão fora da amostra

Escolher uma quantidade que o modelo ajustado **prevê mas não foi usada no
ajuste**, e medir. Exemplos:

- Ajustar só em `r > 15 km` e prever `r = 6–10 km` (onde está 94% do sinal de α).
- Ajustar `g_tt` e prever a **posição da esfera de fótons** e o **raio do ISCO**,
  que dependem de `f'` e não só de `f`.
- Ajustar numa massa e prever em outra (se houver duas).

Isso não remove a circularidade do gabarito sintético, mas **mede** o que o #02
mostrou qualitativamente: extrapolação para dentro é onde os modelos se separam.

---

## Recomendação

Executar **B primeiro**, porque é barato (mesmo arcabouço do #02, ~1 h de
máquina) e produz um resultado que o #02 não produziu: uma **taxa de falso
positivo medida**. Depois **C**, que quantifica a extrapolação para dentro.

**A não é executável com os dados que temos.** Declarar isso explicitamente é
mais valioso que rodar um quarto experimento sintético e chamá-lo de descoberta.

---

## O que mudaria o roteiro

Se em algum momento houver acesso a um dataset real com `(r, dτ/dt)` cobrindo
`r/r₊ ≲ 2`, a rota A passa na frente de tudo. Até lá, cada experimento sintético
deve carregar no título a palavra **método**, não **descoberta**.

---

## Herança do #02 que este desenho usa

- Amostragem log-espaçada (L12).
- Comparação obrigatória com `curve_fit` no mesmo dataset (L13).
- Três controles negativos antes de qualquer interpretação (L15).
- Selo real por `os.urandom` sem vazar derivadas (L16).
- BIC ao lado da escolha do PySR (L14).
