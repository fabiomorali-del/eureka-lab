"""Experimento #32 -- Encerramento honesto da linha #21-#31.

Nao e' um experimento novo: e' o placar auditado da linha, com o veredito
de que ela NAO produziu resultado novo em matematica ou estatistica.

Tres tentativas de lacuna, tres prior arts:
  1. "Fisher dependente de r"     -> Harvey 1976 (sigma^2 X^(2 lambda))
  2. "c estimado junto"           -> Harvey 1976 MLE conjunta; Greene
  3. "FWL + heterocedastico"      -> composicao de 1963 + 1976, mecanica

O QUE SOBRA: 5 licoes de metodo + 1 erro factual corrigido (r_min != ISCO).
"""
import json
import os

PLACAR = [
    {"exp": 21, "declarei": "estrutura nova G = D H D", "veredito": "classico",
     "fonte": "Cauchy 1841"},
    {"exp": 22, "declarei": "lei de precisao", "veredito": "caso particular",
     "fonte": "GLS/CRLB; arXiv:2609.21638"},
    {"exp": 23, "declarei": "H = Hilbert, Cap do intervalo",
     "veredito": "classico", "fonte": "matriz de Hilbert; teoria do potencial"},
    {"exp": 24, "declarei": "lei rho*rmin -> 1/4", "veredito": "classico",
     "fonte": "Widom-Wilf; Cap([a,b])=(b-a)/4"},
    {"exp": 25, "declarei": "determinante por duas rotas",
     "veredito": "correto, trivial", "fonte": "Cauchy"},
    {"exp": 26, "declarei": "r_min != ISCO", "veredito": "correcao minha",
     "fonte": "---"},
    {"exp": 27, "declarei": "Gram projetada e' a fisica",
     "veredito": "FWL", "fonte": "Frisch-Waugh-Lovell 1963"},
    {"exp": 28, "declarei": "forma (P-1)rmin^(P-1)",
     "veredito": "ERRADA", "fonte": "soma != integral (L95)"},
    {"exp": 29, "declarei": "transicao t0=C/rmin^p",
     "veredito": "pre-assintotica", "fonte": "arXiv:2611.13534"},
    {"exp": 30, "declarei": "auditoria de prior art",
     "veredito": "9 itens rebaixados", "fonte": "---"},
    {"exp": 31, "declarei": "beta = 2m+2c*pmax",
     "veredito": "heteroced. multiplicativa",
     "fonte": "Harvey 1976; Park 1966; Entropy 21,337 (2019)"},
]

TENTATIVAS = [
    {
        "n": 1,
        "hipotese": "o artigo usa Fisher escalar; o nosso Fisher depende de r",
        "medi": "expoente muda de 2m para 2m + 2c*pmax; 18/18 dentro de 2e-3",
        "prior_art": "Harvey 1976: sigma_i^2 = sigma^2 X_i^(2*lambda)",
        "mapeamento": "nosso sigma_u = eps u^c e' o caso lambda=c",
        "veredito": "NAO E' LACUNA",
    },
    {
        "n": 2,
        "hipotese": "o expoente c do ruido e' desconhecido e estimado junto",
        "medi": "---",
        "prior_art": ("Harvey 1976 faz MLE conjunta de (beta,lambda) e compara "
                      "com two-step; Greene cobre 'full maximum likelihood'; "
                      "HIPPO (ICML 2012) estima media e log-variancia juntas"),
        "mapeamento": "estimacao conjunta do perfil de variancia",
        "veredito": "NAO E' LACUNA",
    },
    {
        "n": 3,
        "hipotese": "o caso com projecao FWL E ruido heterocedastico",
        "medi": "---",
        "prior_art": "composicao de dois teoremas: FWL (1963) + Harvey (1976)",
        "mapeamento": "FWL com peso Omega^-1 e' GLS; composicao mecanica",
        "veredito": "NAO E' LACUNA",
    },
]

LICOES_DE_METODO = [
    ("L84/L88", "parametro de discretizacao nao pode depender do que se varia"),
    ("L85", "verificar contra o mesmo objeto nao e' validar"),
    ("L95", "soma != integral: o expoente difere em 1"),
    ("L91/L94", "buscar prior art ANTES de escolher o objeto"),
    ("L93", "autocorrecao em 55% dos experimentos e' sinal de pressa"),
]

OPCOES = [
    {"id": "A", "descricao": ("Mudar de objeto, escolhendo DEPOIS de ler a "
                              "secao 'Open problems' de 5-10 papers recentes"),
     "custo": "alto (leitura antes de calculo)", "ganho": "unico caminho para "
                                                        "resultado novo"},
    {"id": "B", "descricao": ("Aceitar que o projeto e' redescoberta didatica "
                              "e dizer isso explicitamente"),
     "custo": "baixo", "ganho": "honestidade; valor pedagogico real"},
    {"id": "C", "descricao": "Trocar de dominio para literatura esparsa",
     "custo": "alto (dados raros)", "ganho": "incerto"},
]


def main():
    print("=" * 94)
    print("# EXPERIMENTO #32 -- ENCERRAMENTO HONESTO DA LINHA")
    print("=" * 94)

    print()
    print("[1/4] O PLACAR: 11 experimentos, quantos sao nossos?")
    print("=" * 94)
    print(f"  {'exp':>4}  {'declarei':>34}  {'veredito':>26}")
    for p in PLACAR:
        print(f"  #{p['exp']:<3}  {p['declarei']:>34}  {p['veredito']:>26}")
    print()
    # "novo" = nenhum veredito da tabela. Explicitar a lista positiva evita
    # o bug da 1a versao, que contava "9 itens rebaixados" como resultado novo.
    VEREDITOS_NAO_NOVOS = {
        "classico", "caso particular", "correto, trivial", "pre-assintotica",
        "ERRADA", "9 itens rebaixados", "correcao minha",
        "heteroced. multiplicativa", "FWL",
    }
    novos = sum(1 for p in PLACAR
                if p["veredito"] not in VEREDITOS_NAO_NOVOS)
    print(f"  Resultados novos em matematica/estatistica: {novos}")

    print()
    print("[2/4] AS TRES TENTATIVAS DE LACUNA")
    print("=" * 94)
    for t in TENTATIVAS:
        print(f"  Tentativa {t['n']}: {t['hipotese']}")
        print(f"    medi:      {t['medi']}")
        print(f"    prior art: {t['prior_art']}")
        print(f"    mapeamento: {t['mapeamento']}")
        print(f"    VEREDITO:  {t['veredito']}")
        print()

    print("[3/4] O QUE SOBRA DE VALOR REAL")
    print("=" * 94)
    print("  Nao e' resultado cientifico. E':")
    print("   1. uma cadeia de autocorrecoes documentada")
    print("   2. cinco licoes de metodo:")
    for cod, txt in LICOES_DE_METODO:
        print(f"        {cod}: {txt}")
    print("   3. o erro factual r_min=3.2 != ISCO (#26), corrigido")
    print()
    print(f"  {sum(1 for p in PLACAR if p['veredito'] in ('ERRADA','correcao minha','9 itens rebaixados'))}"
          " experimentos da serie derrubam um anterior ou a si mesmos.")

    print()
    print("[4/4] AS OPCOES REAIS")
    print("=" * 94)
    for o in OPCOES:
        print(f"  {o['id']}. {o['descricao']}")
        print(f"     custo: {o['custo']}   ganho: {o['ganho']}")
    print()
    print("  RECOMENDACAO HONESTA: B, com A como proximo passo deliberado.")
    print("  O repo ja' documenta tudo com prior art declarado. Transforma-lo")
    print("  em 'laboratorio de redescoberta com auditoria de prior art' e'")
    print("  uma contribuicao real de metodo, e e' o que ele de fato e'.")

    print()
    print("=" * 94)
    print("O QUE EU NAO VOU FAZER")
    print("=" * 94)
    print("  Abrir o #33 procurando outra estrutura bonita para chamar de nova.")
    print("  Seis experimentos de autocorrecao e tres rebaixamentos sao")
    print("  evidencia suficiente de que 'calcular primeiro, buscar depois'")
    print("  nao produz novidade.")

    res = {
        "experimento": 32,
        "titulo": "Encerramento honesto da linha #21-#31",
        "placar": PLACAR,
        "resultados_novos": novos,
        "tentativas_de_lacuna": TENTATIVAS,
        "licoes_de_metodo": [{"codigo": c, "licao": t}
                             for c, t in LICOES_DE_METODO],
        "experimentos_que_derrubam": [p["exp"] for p in PLACAR
                                      if p["veredito"] in
                                      ("ERRADA", "correcao minha",
                                       "9 itens rebaixados")],
        "opcoes": OPCOES,
        "recomendacao": ("B (assumir redescoberta didatica com auditoria de "
                         "prior art), com A (ler 'open problems' antes de "
                         "escolher objeto) como proximo passo deliberado"),
        "conclusao": ("a linha #21-#31 nao produziu resultado novo em "
                      "matematica ou estatistica; tres tentativas de lacuna "
                      "foram todas cobertas por prior art (Harvey 1976, Park "
                      "1966, arXiv:2609.21638, arXiv:2611.13534)"),
    }
    os.makedirs("resultados", exist_ok=True)
    with open("resultados/resultado_32.json", "w") as fh:
        json.dump(res, fh, indent=2, ensure_ascii=False)
    print("\n  gravado: resultados/resultado_32.json")


if __name__ == "__main__":
    main()
