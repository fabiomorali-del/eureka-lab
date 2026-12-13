# Experimento #04 — Taxa de falso positivo

**Status:** medido. Resultado negativo contra nós mesmos.
**Data:** 2026-12-13. **Código:** `experimento_04_falsos_positivos.py`.

---

## O problema que os #01–#03 não resolvem

Todos os experimentos anteriores geraram dados de uma física que **estava na
gramática** do pipeline. Isso mede o pipeline, não a natureza. A pergunta que
falta é a mais importante para honestidade:

> Quando os dados vêm de uma física que a família **não contém**, o pipeline
> **aceita** (falso positivo) ou **recusa**?

Sucesso aqui é negativo: o pipeline deve recusar.

## Físicas fora da família (nenhuma é potência pura de 1/r)

1. **Hayward** (buraco negro regular): `f = 1 − r_s r²/(r³ + l³)`
2. **Bardeen** (núcleo de vácuo): `f = 1 − r_s r²/(r² + l²)^{3/2}`
3. **Simpson–Visser** (bounce): `f = 1 − r_s/√(r² + l²)`
4. **Exponencial**: `f = 1 − (r_s/r)·exp(−l/r)`
5. **Schwarzschild** — controle, **está** na família

Todas distinguíveis do controle: em r=3.1 km, contra Schwarzschild, as diferenças
são 49σ (Hayward), 152σ (Bardeen), 68σ (Simpson–Visser), 180σ (exponencial).

---

## Resultado: a família aceita quase tudo

### Família de 2 parâmetros — `y² = 1 − r_s/r + α/r³` (a do #02)

| física | χ²_red | p-valor | rejeita | veredito |
|---|---|---|---|---|
| Hayward (regular BH) | 1.07 ± 0.09 | 0.29 | 0/5 | **FALSO POSITIVO** |
| Bardeen (núcleo de vácuo) | 1.03 ± 0.08 | 0.41 | 0/5 | **FALSO POSITIVO** |
| Simpson–Visser (bounce) | 0.96 ± 0.08 | 0.62 | 0/5 | **FALSO POSITIVO** |
| Exponencial | 3.42 ± 0.13 | 4×10⁻⁴⁸ | 5/5 | RECUSOU OK |
| Schwarzschild (controle) | 0.96 ± 0.08 | 0.62 | 0/5 | aceitou OK |

**75% de falso positivo.**

### Família de 3 parâmetros — `+ β/r⁵`

| física | χ²_red | p-valor | rejeita | veredito |
|---|---|---|---|---|
| Hayward | 0.96 ± 0.09 | 0.61 | 0/5 | **FALSO POSITIVO** |
| Bardeen | 0.96 ± 0.08 | 0.61 | 0/5 | **FALSO POSITIVO** |
| Simpson–Visser | 0.96 ± 0.08 | 0.61 | 0/5 | **FALSO POSITIVO** |
| Exponencial | 1.37 ± 0.08 | 1.3×10⁻³ | 0/5 | **FALSO POSITIVO** |
| Schwarzschild (controle) | 0.96 ± 0.08 | 0.61 | 0/5 | aceitou OK |

**100% de falso positivo.**

---

## O achado central

Um parâmetro livre a mais levou a taxa de 75% para **100%**. O `β/r⁵` comprou
ajuste suficiente para engolir até a exponencial, que a família de 2 parâmetros
recusava com χ²_red = 3.42.

**A especificidade não é propriedade do método — é do número de graus de
liberdade concedidos.** Cada termo extra na família compra ajuste, e o ajuste é
pago com poder discriminante.

Consequência dura para os #01–#03:

- O #03 separou Kerr de escalar com ΔAIC ~2×10⁴ — mas isso testa **assinatura
  angular**, não forma radial. Uma física fora da família com a mesma dependência
  `cos²θ` passaria do mesmo jeito.
- `χ²_red ≈ 1` **não valida nada**. As três físicas radicalmente diferentes deram
  χ²_red ≈ 0.96 contra o mesmo controle. O teste de chi² só rejeita o que é
  muito diferente, e uma família flexível consegue ser "parecida o suficiente".

## O que salva o pipeline

Um único caso foi recusado: a exponencial, contra a família de 2 parâmetros
(χ²_red = 3.42, 5/5 seeds). Ela decai mais rápido que qualquer potência fixa de
`1/r`, e dois termos não bastam.

**Regra prática:** o pipeline só distingue o que está **estruturalmente** fora da
sua família. Diferentes valores de parâmetros, diferentes geometrias regulares,
diferentes truncamentos — tudo isso é absorvido. O que ele pega é a mudança de
classe funcional (potência → exponencial).

---

## Erro meu, registrado

A primeira versão deste script deu 100% de falso positivo com a família de 3
parâmetros e eu quase reportei como "bug" quando vi três χ²_red idênticos em
0.76. Investiguei: **não havia bug**. As três físicas realmente ficavam em
χ²_red ≈ 0.76 contra aquela família. O que estava errado era comparar uma
família de 3 parâmetros com o resultado do #02 de 2 parâmetros — eu tinha dado
ao modelo poder suficiente para imitar tudo e estava medindo a família errada.

**Lição:** quando dois números independentes dão idênticos, a reação correta é
investigar, não celebrar. Aqui a investigação salvou o experimento de virar um
relatório sobre o bug que não existia.

## A frase honesta para publicar

> Uma família de dois parâmetros em `1/r` e `1/r³` aceita 3 de 4 geometrias
> exóticas de buraco negro com χ²_reduzido ≈ 1; com um terceiro termo em `1/r⁵`
> aceita as 4. O que o pipeline consegue distinguir é a **classe funcional**
> (potência vs. exponencial), não a geometria.

---

## CORREÇÃO (2026-12-13, Experimento #09) — o número deste documento mede poder, não especificidade

Mantido o texto acima intacto, porque o erro é o resultado. O que foi medido aqui
não é "75-100% de falso positivo": é **poder desprezível** com o limiar usado.

O corte `χ²_red > 1.5` com N=200, 198 gl:

- fica a **4.97σ** do centro do nulo (`sd = sqrt(2/198) = 0.1005`);
- exige `e = rms(desvio sistemático)/σ > 0.7036`, **independente de N**;
- o limiar exato a 3σ seria **1.3023**, não 1.5.

Com limiar honesto a 3σ, o poder deste desenho era:

| física | e | poder @N=200 | N95 exigido |
|---|---|---|---|
| Hayward | 0.3288 | **2.8%** | 3 690 |
| Bardeen | 0.2942 | **1.7%** | 5 758 |
| Simpson–Visser | 0.0703 | **0.2%** | 1 769 705 |
| Exponencial | 1.6089 | 100% | 6 |

Aceitar 3 de 4 não era o pipeline sendo permissivo: era o pipeline **cego** por
falta de dados. Com N dado por `N = 2((z_a+z_b)/e²)²`, Hayward e Bardeen são
detectados a 94–96%. A conclusão sobre "classe funcional" segue de pé; a
atribuição a "flexibilidade da família" não.

Detalhe em `docs/EXPERIMENTO-09.md` e lições L33–L35.
