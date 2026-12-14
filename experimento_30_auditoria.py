"""Experimento #30 -- AUDITORIA DE PRIOR ART: o que NAO e' nosso.

O usuario exige, a cada descoberta, busca na literatura antes de declarar
novidade. Este experimento faz isso para a serie #21-#29.

RESULTADO DA AUDITORIA: a maior parte NAO e' nossa. Dois artigos de 2026
cobrem os resultados centrais.

--- PRIOR ART 1: arXiv:2609.21638 "Detectability limits of scaling laws" ---
Deriva o limite de resolucao para expoentes de lei de potencia via
Cramer-Rao, em paineis com prefatores desconhecidos por sistema.

Citacoes textuais do artigo:
  "This variance bound is attained by the generalized least-squares fit
   with the prefactors eliminated."
  "The GLS fit of Sec. A attains the resolution limit, allowing us to take
   v = 1/S_1 as the variance of the per-system estimate."
  "a prefactor shift absorbs an exponent change wherever the size of a
   system does not change, so only changes of size are informative"

MAPEAMENTO PARA O NOSSO TRABALHO:
  nosso #27: Var(k) = sigma^2 / ||Proj_{span{r^1.5,1}}^perp (r^-2)||^2_W
  deles   : v = 1/S_1, com S_1 = variacao intra-sistema ajustada por covariancia

S_1 e' EXATAMENTE a norma ao quadrado da parte ortogonal aos regressores.
A "eliminacao dos prefatores" deles E' a nossa projecao. O #27 e' um caso
particular do resultado deles, com peso isotropico e duas colunas de base.

VEREDITO: #27 NAO e' original. E' FWL + Cramer-Rao, e o artigo de 2026 ja'
tem a forma geral. O que fiz foi redescobrir.

--- PRIOR ART 2: arXiv:2611.13534 "Beyond the Log-Linear Frontier" ---
Analise PRE-ASSINTOTICA de leis de potencia. Usa Mellin-Barnes para obter
expansao de tres termos com "finite-scale curvature and logarithmic
transitions", e diz:

  "empirical learning curves at finite model sizes systematically bend away
   from a single power law"
  "requiring explicit pre-asymptotic residue expansions"

MAPEAMENTO:
  nosso #29: beta assintotico com transicao em t0 = C/rmin^p
  deles    : expansao pre-assintotica com transicoes em escala finita

A MENSAGEM e' a mesma: a lei de potencia so' vale assintoticamente, e a
correcao tem uma escala caracteristica. Eles fazem isso com Mellin-Barnes
(mais geral); eu fiz com substituicao elementar (mais simples).

VEREDITO: #29 NAO e' original como FENOMENO. A forma fechada para o nosso
objeto e' aritmetica, e a mensagem pre-assintotica ja' esta' publicada.

--- O QUE PODE RESTAR COMO NOSSO ---
1. A aplicacao especifica: deformacao r^-m em curvas de rotacao de Kerr
   com peso r^-c, e a lei beta = 2m-1+2cp para ESTE objeto. Nao achei a
   formula especifica; mas e' instancia, nao teoria.
2. A identidade G = D H D (#21) para este objeto -- mas e' Cauchy/Hankel
   elementar, e "G = D H D" e' a fatoracao trivial de uma matriz de Cauchy.
3. O numero 43.9x de erro de omissao da projecao no nosso caso -- e'
   grandeza numerica do nosso modelo, nao resultado geral.

--- O QUE DEFINITIVAMENTE NAO E' NOSSO ---
- FWL / variavel parcial como variancia de coeficiente (#27): 1963, e
  arXiv:2609.21638 da' a versao com Cramer-Rao.
- Forma fechada de integrais de lei de potencia: calculo elementar.
- Deteccao de que lei de potencia so' vale assintoticamente (#29):
  arXiv:2611.13534 e uma literatura inteira de analise pre-assintotica.
- Determinante de Cauchy (#21): 1841.
- Matriz de Hilbert como Gram de monomios (#23): classico.
- Capacidade do intervalo (#24): teoria do potencial elementar.
- Widom / (sqrt2-1)^2: Widom-Wilf, 1960s.

CONCLUSAO HONESTA: a serie #21-#29 nao produziu resultado novo em
matematica ou estatistica. Produziu (a) uma cadeia de autocorrecoes, (b)
uma caracterizacao numerica de um objeto especifico, e (c) tres erros meus
que eu derrubei e registrei. O valor esta' na documentacao dos erros, nao
na novidade.
"""
import json
import os

PRIOR_ART = [
    {
        "id": "arXiv:2609.21638",
        "titulo": "Detectability limits of scaling laws",
        "ano": 2026,
        "cobre": ["#27", "#13", "#14", "#22"],
        "citacao_chave": (
            "This variance bound is attained by the generalized least-squares "
            "fit with the prefactors eliminated. / The GLS fit of Sec. A "
            "attains the resolution limit, allowing us to take v = 1/S_1 as "
            "the variance of the per-system estimate."),
        "mapeamento": (
            "S_1 (variacao intra-sistema ajustada) = ||Proj_perp||^2_W. A "
            "'eliminacao dos prefatores' E' a nossa projecao FWL. O #27 e' "
            "caso particular do resultado deles."),
        "veredito": "nosso #27 NAO e' original",
    },
    {
        "id": "arXiv:2611.13534",
        "titulo": "Beyond the Log-Linear Frontier: Pre-Asymptotic Analysis of "
                 "Finite-Budget Neural Scaling Laws",
        "ano": 2026,
        "cobre": ["#29", "#24", "#28"],
        "citacao_chave": (
            "empirical learning curves at finite model sizes systematically "
            "bend away from a single power law / requiring explicit "
            "pre-asymptotic residue expansions and pole-confluence formulas "
            "with controlled remainders"),
        "mapeamento": (
            "Nosso t0 = C/rmin^p e' a escala caracteristica da transicao "
            "pre-assintotica. Eles fazem isso com Mellin-Barnes (geral); eu "
            "com substituicao elementar (caso particular)."),
        "veredito": "nosso #29 NAO e' original como fenomeno",
    },
]

NAO_NOSSO = [
    ("FWL / variavel parcial como variancia (#27)",
     "Frisch-Waugh-Lovell 1963; forma com Cramer-Rao em arXiv:2609.21638"),
    ("Lei de potencia so' vale assintoticamente (#29)",
     "arXiv:2611.13534 e a literatura de analise pre-assintotica"),
    ("Forma fechada de int r^(-2m)(r^p+C)^(-2c) dr (#29)",
     "substituicao elementar / funcao beta incompleta"),
    ("Determinante de Cauchy, det H exato (#21)",
     "Cauchy 1841"),
    ("H = Gram dos monomios u^2..u^(n+1) em [0,1] (#23)",
     "matriz de Hilbert, classico"),
    ("Cap do intervalo e taxa de decaimento (#24)",
     "teoria do potencial elementar: Cap([a,b]) = (b-a)/4"),
    ("Constante de Widom (sqrt2-1)^2 (#23)",
     "Widom-Wilf, decada de 1960"),
    ("Var ~ r^(2m+c-1) para Gram crua (#22)",
     "caso particular da formula geral de deteccao; derivavel em 3 linhas"),
    ("Gram projetada cresce com r_min(#29)",
     "consequencia de ser quadrado de distancia, trivial"),
]

NOSSO_POSSIVEL = [
    ("Aplicacao a deformacao r^-m em curvas de rotacao de Kerr com peso "
     "r^-c, e a lei beta = 2m-1+2cp para este objeto",
     "instancia especifica; nao achei a formula, mas e' instancia, nao teoria"),
    ("O numero 43.9x de erro de omissao da projecao neste modelo",
     "grandeza numerica do nosso caso, nao resultado geral"),
    ("A cadeia de autocorrecoes #20, #26, #27, #28, #29",
     "valor de documentacao, nao de novidade"),
]


def main():
    print("=" * 94)
    print("# EXPERIMENTO #30 -- AUDITORIA DE PRIOR ART")
    print("=" * 94)

    print()
    print("[1/3] PRIOR ART ENCONTRADO")
    print("=" * 94)
    for p in PRIOR_ART:
        print(f"  {p['id']} ({p['ano']}) -- {p['titulo']}")
        print(f"    cobre: {', '.join(p['cobre'])}")
        print(f"    citacao: \"{p['citacao_chave'][:110]}...\"")
        print(f"    mapeamento: {p['mapeamento']}")
        print(f"    VEREDITO: {p['veredito']}")
        print()

    print("[2/3] O QUE DEFINITIVAMENTE NAO E' NOSSO")
    print("=" * 94)
    for i, (o, fonte) in enumerate(NAO_NOSSO, 1):
        print(f"  {i}. {o}")
        print(f"     -> {fonte}")
    print()
    print(f"  Total: {len(NAO_NOSSO)} itens rebaixados.")

    print()
    print("[3/3] O QUE PODE RESTAR")
    print("=" * 94)
    for i, (o, nota) in enumerate(NOSSO_POSSIVEL, 1):
        print(f"  {i}. {o}")
        print(f"     nota: {nota}")
    print()
    print("  Nenhum destes e' um resultado novo em matematica ou estatistica.")
    print("  Sao instancias, numeros do nosso modelo, e documentacao.")

    print()
    print("=" * 94)
    print("CONCLUSAO HONESTA")
    print("=" * 94)
    print("  A serie #21-#29 NAO produziu resultado novo em matematica ou")
    print("  estatistica. Produziu:")
    print("    (a) uma cadeia de autocorrecoes -- 5 dos 9 experimentos derrubam")
    print("        um anterior (#20, #26, #27, #28, #29)")
    print("    (b) uma caracterizacao numerica de um objeto especifico")
    print("    (c) tres erros meus, todos derrubados e registrados")
    print()
    print("  O valor esta' em (a) e (c), nao em novidade.")

    tot_rebaixados = len(NAO_NOSSO)
    res = {
        "experimento": 30,
        "titulo": "Auditoria de prior art: o que nao e' nosso",
        "prior_art": PRIOR_ART,
        "nao_e_nosso": [{"item": o, "fonte": f} for o, f in NAO_NOSSO],
        "possivel_nosso": [{"item": o, "nota": n} for o, n in NOSSO_POSSIVEL],
        "conclusao": (
            "A serie #21-#29 nao produziu resultado novo em matematica ou "
            "estatistica. Produziu autocorrecoes (5 de 9 experimentos derrubam "
            "um anterior), uma caracterizacao numerica de um objeto "
            "especifico, e tres erros meus derrubados e registrados."),
        "contagem": {
            "itens_rebaixados": tot_rebaixados,
            "experimentos_que_derrubam_anterior": ["#20", "#26", "#27", "#28",
                                                   "#29"],
        },
    }
    os.makedirs("resultados", exist_ok=True)
    with open("resultados/resultado_30.json", "w") as fh:
        json.dump(res, fh, indent=2, ensure_ascii=False)
    print("\n  gravado: resultados/resultado_30.json")


if __name__ == "__main__":
    main()
