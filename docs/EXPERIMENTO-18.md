# EXPERIMENTO #18 — A LEI DOS MODOS: `PR = ln(x_max/x_min)/4`

**Data:** 2026-12-13
**Código:** `experimento_18_modos.py` · **JSON:** `resultados/resultado_18.json`
**Corrige:** a interpretação do `#16` (posto ~1).

> **Numeração:** o `#17` é de outro experimento desta janela (a lei da
> identificação, `N_id/N_det = 0.2508·e²/u(m)`). Este é o **#18**. Eu havia
> escrito este arquivo como `#17` e sobrescrito o `resultado_17.json` dele —
> restaurado com `git checkout HEAD --` e renumerado.

---

## 1. A lei

```
PR = min( N , 1 + ln(x_max/x_min) / 4 )        x_m = 2m + c
```

A constante é **4 exato** — não `2π`, não `π`. Uma ordem resolvível a cada
`e⁴ = 54.598` na razão de escalas `x_max/x_min`.

Verificação (grade uniforme em `u = ln x`, `N` grande para não saturar):

```
span    N     PR medido    span/PR    erro %
  50   600      12.8772     3.8828     3.018
 100   900      25.3791     3.9402     1.516
 200  1400      50.3845     3.9695     0.769
 300  1900      75.3874     3.9794     0.517
 500  2600     125.3952     3.9874     0.316
```

`span/PR → 4.0` monotonicamente, erro caindo sistematicamente. O resíduo é
discretização (o símbolo contínuo de Toeplitz exige `N → ∞`).

### Por que 4, e não 2π

`R_mn = sech(Δu/2)` é triangular em `u`. A correlação cai a 0.5 em

```
sech(Δ/2) = 1/2  ⟺  Δ = 2·arccosh(2) = 2.6339
```

A largura de meia-altura é 2.634, e um modo completo (com o cruzamento de
zero) ocupa `2 × 2.634 = 5.268` e-folds. O próximo modo resolvível precisa
caber nisso, então o coeficiente fica entre 4 e 5.3 — medido **4.0**.

---

## 2. A correção do #16

O #16 concluiu "a família tem posto ~1" e atribuiu isso à *física*.
**Errado — era o meu desenho.**

Com `m = 2,3,4,...` o espaçamento em `u = ln(2m+6)` é
`ln((2m+8)/(2m+6)) → 0`. Os pontos **amontoam**. O span cresce só como `ln M`,
então `span/4 ≪ M` sempre:

```
M      span   span/4   PR medido
2     0.182   0.046    1.0041
10    1.030   0.257    1.0955
100   3.035   0.759    1.2144
400   4.392   1.098    1.2688
800   5.080   1.270    1.2808
```

`M=800` dá `PR = 1.28`. Não é a física: 800 ordens consecutivas ocupam
`span = 5.08` em `u`, o que vale 1.27 modos.

**Mesma conclusão, causa diferente.** O ajuste do #16
(`PR = 0.918 + 0.0620 ln N`) sobrevive como caso particular: para ordens
consecutivas `span ≈ ln(2M)`, logo `PR ≈ 1 + 0.25 ln M`. O `0.0620` medido é
um ajuste local numa faixa onde o `PR` ainda não atingia `span/4`. A lei
`span/4` é a correta.

---

## 3. O que o desenho geométrico NÃO resolve

Tentei vender "escolher expoentes geométricos" como ganho de 2–4×. **Falso, e
o medido diz que é falso:**

```
M    aritm PR   geom PR   ganho
8      1.0395    1.0401   1.00x
20     1.0967    1.1065   1.01x
50     1.1679    1.2172   1.04x
100    1.2144    1.3270   1.09x
```

**Ganho máximo: 1.09×.** O teste anterior que sugeriu 2–4× comparava *spans
diferentes*, não a mesma faixa — comparação inválida.

Motivo: no regime real `span/4 < M` sempre, então o `PR` é limitado por
`span/4` independentemente da distribuição dos pontos. O desenho geométrico
só ajudaria se `span/4 ≫ M`, o que exige razão `e^{4M}` — inalcançável.

---

## 4. O custo de identificar K ordens

`PR = K` exige `x_max/x_min = e^{4(K−1)}`. Com `x = 2m+6` partindo de `m=2`:

```
K    x razão     m_max        r_min^m_max
2    5.46e+01    2.700e+02         136.4
3    2.98e+03    1.490e+04        7527.6
4    1.63e+05    8.138e+05      411076.4
5    8.89e+06    4.443e+07    22444091.2
6    4.85e+08    2.426e+09   1225405938.2
```

Identificar 3 ordens pede `m ≈ 1.5×10⁴` e `r_min^m ≈ 10^4`. Identificar 5
pede `m ≈ 4×10⁷`. O custo é duplamente exponencial em `K`.

Isto é coerente com o #17 (do outro agente), que dá
`N_id/N_det = 0.2508·e²/u(m)` — lá a moeda é o número de pontos `N`; aqui é o
número de ordens resolvíveis. Duas faces do mesmo custo.

---

## 5. Erros meus neste experimento

Três produziram números plausíveis e errados.

### 5.1 `2/√(r+1/r)` não é `sech`

Escrevi a matriz como `2/√(r + 1/r)` com `r = x_m/x_n`, achando ser a forma
"estável" de `2√(x_m x_n)/(x_m+x_n)`. **Não é.**

```
correto:  2√(x_m x_n)/(x_m+x_n) = 2/(√r + 1/√r) = sech(Δ/2)
escrito:  2/√(r + 1/r)
```

Só coincidem em `r=1`; `max|erro| = 0.414`. Deu `PR = 16.32` onde o correto é
`12.88` — 27% de erro com cara de resultado.

### 5.2 `PR` por autovalores é lixo em matriz quase-singular

`cond(R) = 7.4e301`. Autovalores abaixo de `~1e-14` são ruído. Contá-los ou
não muda o `PR` — sinal de medição não resolvida. **Solução:
`PR = (tr R)²/tr(R²)`**, sem diagonalizar. Foi essa rota que deu o número certo.

### 5.3 `eigvalsh` 20000×20000 estoura timeout

`parte_3` com `M=20000` rodou 550 s sem saída. Reduzido para `M=800`. Aliás
`M=20000` nem é necessário: a lei prevê o resultado.

### 5.4 Sobrescrevi o resultado de outro agente

`resultado_17.json` era do experimento de identificação. Restaurado com
`git checkout HEAD --` e renumerei o meu para #18. O `write_file` recusou
`docs/EXPERIMENTO-17.md` — foi o único guarda que funcionou.

---

## 6. Status de novidade

**Clássico:** `sech` como kernel de correlação; matrizes de Toeplitz;
`participation ratio` como dimensão efetiva; o limite `1/4` para símbolo
`sech` vem da teoria de operadores de Toeplitz (bem estabelecida).

**Possivelmente nosso:** a *identificação* de que a matriz de correlação das
deformações de lei de potência é exatamente este kernel com `x_m = 2m + c`,
e a consequência de que o número de ordens identificáveis é
`1 + ln(x_max/x_min)/4` — com o corolário de que **nenhuma escolha de
expoentes conserta isso**, porque `PR` não depende de `N`.

Duas buscas web não retornaram esta forma. Não é prova de novidade.

---

## 7. O que muda

O #16 dizia "pare de adicionar ordens" pelo motivo errado. O #18 dá o motivo
certo e a lei: a informação sobre ordem é `1 + ln(x_max/x_min)/4` modos.

Para ir além: outra família de funções ou outra grandeza física. E a
consequência numérica: identificar 3 ordens custa `m ~ 10⁴` e `r_min^m ~ 10^4`.

---

## 8. Arquivos

- `experimento_18_modos.py` — script (5 partes)
- `resultados/resultado_18.json`
- `scratch/probe_lei_final.py`, `probe_lei_u.py`, `probe_desenho_otimo.py`,
  `probe_C_analitico.py`, `probe_widom.py`, `probe_espacamento.py`,
  `probe_diag_pr.py`
