# EXPERIMENTO #27 — A álgebra encontra o modelo real: a Gram **projetada** é a física

**Data:** 2026-12-14
**Código:** `experimento_27_modelo_real.py` · **JSON:** `resultados/resultado_27.json`

> Corrige o #23. Lá eu despriorizei o objeto projetado ("o #20 mede outro
> objeto"); ele **é** o objeto físico. E a lei do #22 aplicada ao modelo real
> subestima a variância por **43.9×**.

---

## 1. O modelo real do projeto

`experimento_07` e `experimento_13` usam:

```
1/Ω = r^1.5/√M + a + k·a·R0²/r²
```

Verificado: `max|definição − álgebra| = 0.0e+00` (é exatamente isso).

Base: **`{r^1.5, 1, r^-2}`**. A deformação é `r^-2` — que é **`m = 2`** da
minha família. E os três parâmetros são estimados **juntos**.

Logo o objeto físico é a Gram de `r^-2` **projetado** no ortogonal de
`span{r^1.5, 1}` — **exatamente o objeto do #20**. O #23 estava errado em
tratá-lo como um artefato.

---

## 2. O resultado principal

```
Var(k̂) = σ² / ‖ Proj_{span{r^1.5,1}}^⊥ (r^-2) ‖²_W          EXATO
```

| quantidade | valor | razão vs real |
|---|---|---|
| Var(k) GLS real (3 parâmetros) | `1.168175e-04` | 1.0 |
| `1/Gram` **projetada** | `1.168175e-04` | **`1.000000`** ✅ |
| `1/Gram` **crua** (#22) | `2.659578e-06` | **`43.92×` ERRADO** |

**A razão da projetada é exatamente 1.000000.** A do #22 erra por 43.9×.

O motivo: a fórmula crua ignora que `r^1.5` e `1` estão no modelo e absorvem
parte da informação. A projeção remove exatamente essa parte.

**Nota metodológica:** a primeira tentativa deu razão 2.94 porque usei `N=400`
na Gram e `N=113` no GLS. Comparar duas quadraturas de grids diferentes é erro
meu, corrigido — com **o mesmo grid**, a razão é 1.000000 ao dígito.

---

## 3. O expoente **não é 9**

O #22 previu expoente `2m+c−1 = 9` (para a versão crua). Na versão **projetada**
(física), medido por regressão `ln Var` vs `ln r_min`:

```
Var(k) ~ r_min^9.7041        R² = 0.999737
```

E os **expoentes locais crescem monotonicamente**:

| faixa | expoente local |
|---|---|
| 2.0–3.2 | 9.0905 |
| 2.5–4.4 | 9.4209 |
| 3.2–5.0 | 9.5790 |
| 4.4–6.0 | 9.7039 |
| 5.0–8.0 | 9.7986 |
| 6.0–10.0 | 9.8643 |
| 8.0–15.0 | 9.9276 |
| 10.0–20.0 | 9.9512 |

**Não é lei de potência pura** — é soma de potências convergindo para `10 = 9+1`.

Leitura honesta: `9.70` é o expoente **efetivo** na faixa do ISCO; o limite `10`
só aparece em `r_min` grande. Reportar "expoente 9" (do #22) seria errado para
o modelo físico; "9.7" sem dizer que é efetivo seria incompleto.

---

## 4. Quanto a projeção descarta

| `r_min` | `Σ w·t²` (crua) | `Σ w·t_proj²` | razão | Var real |
|---|---|---|---|---|
| 2.00 | 2.0714e+07 | 6.1301e+05 | 33.79 | 1.631306e-06 |
| 3.20 | 3.7600e+05 | 8.5604e+03 | 43.92 | 1.168175e-04 |
| 4.36 | 2.1466e+04 | 4.4653e+02 | 48.07 | 2.239473e-03 |
| 6.00 | 1.0256e+03 | 2.0158e+01 | 50.88 | 4.960780e-02 |
| 10.00 | 6.9859e+00 | 1.3055e-01 | 53.51 | 7.659942e+00 |

A razão crua/projetada (34× a 53×) é a informação que os outros dois
parâmetros absorvem. **Cresce com `r_min`**.

---

## 5. O que muda no projeto

| antes (#22–#25) | agora (#27) |
|---|---|
| a lei de variância vale para a Gram crua | vale para o modelo **estilizado** de 1 deformação só |
| o objeto do #20 é "outro" | é **o físico** |
| `Var ~ r_min^9` | `Var ~ r_min^9.70` (efetivo), limite 10 |
| #23 despriorizou o projetado | o projetado é o alvo |

A álgebra dos #21/#22 **não está errada** — ela descreve a Gram crua, que é o
modelo de uma deformação isolada. O erro foi de **atribuição**: eu apliquei ao
modelo de 3 parâmetros uma lei derivada para 1.

---

## 6. Prioridade

**Clássico:** `Var(β̂) = σ²(XᵀWX)` inverso e o lema de Frisch–Waugh–Lovell (a
variância de um coeficiente na regressão múltipla é a da regressão parcial,
depois de projetar fora os outros regressores). **O resultado do #27 é FWL.**
Não é descoberta.

**O que é nosso:** a *instanciação* — reconhecer que neste modelo a variável
parcial é `Proj^⊥(r^-m)` e que a lei de potência em `r_min` sobrevive à projeção
com expoente efetivo `9.7 → 10`, não `9`. E o número 43.9× de erro de omissão.

**Honestamente:** o #27 é **a correção mais importante da série**, e a parte
central é FWL (clássico, 1963). O que ele conserta é meu erro, não descobre
física nova. Registro isso explicitamente.

---

## 7. Arquivos

- `experimento_27_modelo_real.py` — 4 partes
- `resultados/resultado_27.json`
- `scratch/probe_conexao.py` — a descoberta da razão 1.000000
- `scratch/probe_expoente_real.py` — o expoente 9.70 e os locais crescentes
