"""Experimento #01 - Planeta de Miller (Interestelar).

Caixa-preta: telemetria de uma sonda (distancia r e taxa de passagem do tempo
d*tau/dt) perto de um objeto compacto. O motor de regressao simbolica recebe
apenas numeros brutos e tenta redescobrir a lei fisica que os gerou.

O gabarito (sqrt(1 - r_s/r)) fica SO dentro de gerar_telemetria_sonda() e nunca
e entregue ao PySR.
"""

import json
import os

import numpy as np
from pysr import PySRRegressor

RAIO_OCULTO = 3.0  # km - raio de Schwarzschild de um buraco negro de massa solar

SAIDA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "resultados")


def gerar_telemetria_sonda():
    """Gera os dados. A formula real e usada aqui e em nenhum outro lugar."""
    rng = np.random.default_rng(42)

    # Treino: sonda ainda longe (r entre 6 e 60 km)
    r_treino = np.linspace(6.0, 60.0, 120)
    ruido = rng.normal(0, 0.0015, size=r_treino.shape)
    taxa_relogio_treino = np.sqrt(1.0 - RAIO_OCULTO / r_treino) + ruido

    # Extrapolacao: mergulho na zona nunca vista (r entre 3.1 e 5.9 km)
    r_extremo = np.linspace(3.1, 5.9, 40)
    taxa_relogio_real_extremo = np.sqrt(1.0 - RAIO_OCULTO / r_extremo)

    return (
        r_treino.reshape(-1, 1),
        taxa_relogio_treino,
        r_extremo.reshape(-1, 1),
        taxa_relogio_real_extremo,
    )


def descobrir_equacoes(X_treino, y_treino):
    print("\n[1/3] Busca evolutiva por leis matematicas nos dados brutos...")
    modelo = PySRRegressor(
        niterations=40,
        binary_operators=["+", "-", "*", "/"],
        unary_operators=["sqrt", "square"],
        maxsize=15,
        model_selection="best",
        populations=20,
        procs=8,
        random_state=42,
        verbosity=0,
    )
    modelo.fit(X_treino, y_treino, variable_names=["r"])
    return modelo


def avaliar_fronteira(modelo, X_extremo, y_extremo_real):
    """Erro de cada equacao da fronteira de Pareto nos DOIS conjuntos.

    A de menor complexidade costuma empatar no treino e desabar na extrapolacao:
    e o teste cego que separa lei fisica de ajuste de curva.
    """
    linhas = []
    for idx, linha in modelo.equations_.iterrows():
        previsoes = modelo.predict(X_extremo, index=idx)
        linhas.append(
            {
                "complexidade": int(linha["complexity"]),
                "loss_treino": float(linha["loss"]),
                "eq": linha["equation"],
                "erro_zona_cega": float(np.mean(np.abs(previsoes - y_extremo_real))),
            }
        )
    return linhas


def analisar_com_hermes(tabela_equacoes, melhor_eq, erro_extrapolacao):
    """Se houver um Hermes local (Ollama), manda o relatorio. Se nao, salva o prompt."""
    prompt = f"""Voce e o modulo de Fisica Teorica do laboratorio Eureka.
Dados brutos de uma sonda medindo a taxa de passagem do tempo y em funcao da
distancia r (km) ate uma anomalia gravitacional desconhecida. Treino apenas em
r entre 6 e 60 km, com ruido de sensor.

Fronteira de equacoes candidatas (complexidade vs erro):
{tabela_equacoes}

Equacao escolhida por parcimonia: y(r) = {melhor_eq}

Erro medio absoluto na zona nunca vista (r entre 3.1 e 5.9 km): {erro_extrapolacao:.6f}

1. Qual lei real da fisica essa equacao redescobriu e o que significa a constante?
2. O que acontece fisica e matematicamente quando a sonda chega perto dessa constante?
3. Qual o limite de validade do modelo e qual a proxima medicao para testar rotacao (Kerr)?"""

    os.makedirs(SAIDA, exist_ok=True)
    caminho_prompt = os.path.join(SAIDA, "prompt_fisica_teorica.txt")
    with open(caminho_prompt, "w", encoding="utf-8") as f:
        f.write(prompt)

    print("\n[3/3] Consultando o modulo de Fisica Teorica...")
    try:
        from openai import OpenAI

        client = OpenAI(
            base_url=os.environ.get("HERMES_URL", "http://localhost:11434/v1"),
            api_key=os.environ.get("HERMES_API_KEY", "ollama"),
            timeout=60,
        )
        resposta = client.chat.completions.create(
            model=os.environ.get("HERMES_MODEL", "hermes3:8b"),
            messages=[{"role": "user", "content": prompt}],
            temperature=0.2,
        )
        texto = resposta.choices[0].message.content
        print("================ RELATORIO DO HERMES ================")
        print(texto)
        print("=====================================================")
        with open(os.path.join(SAIDA, "relatorio_hermes.md"), "w", encoding="utf-8") as f:
            f.write(texto)
    except Exception as e:
        print(f"[!] Hermes local indisponivel ({type(e).__name__}: {e})")
        print(f"    Prompt salvo em: {caminho_prompt}")
        print("    O motor matematico ja entregou o resultado acima.")


def main():
    X_treino, y_treino, X_extremo, y_extremo_real = gerar_telemetria_sonda()
    print(f"Telemetria: {len(y_treino)} medidas de treino (r=6..60 km), "
          f"{len(y_extremo_real)} medidas de validacao cega (r=3.1..5.9 km)")

    modelo = descobrir_equacoes(X_treino, y_treino)

    melhor_eq = modelo.sympy()
    tabela = modelo.equations_[["complexity", "loss", "equation"]].to_string(index=False)

    print("\n[2/3] Equacoes candidatas descobertas a partir do ruido:")
    print(tabela)
    print(f"\n>>> Equacao vencedora: y(r) = {melhor_eq}")

    erro_treino = float(np.mean(np.abs(modelo.predict(X_treino) - y_treino)))
    previsao_extrema = modelo.predict(X_extremo)
    erro_extrapolacao = float(np.mean(np.abs(previsao_extrema - y_extremo_real)))
    print(f">>> Erro medio no treino: {erro_treino:.6f}")
    print(f">>> Erro na zona extrema (r=3.1..5.9 km): {erro_extrapolacao:.6f}")

    # Teste cego de TODAS as candidatas: separa lei fisica de ajuste de curva.
    fronteira = avaliar_fronteira(modelo, X_extremo, y_extremo_real)
    print("\n--- Teste cego da fronteira de Pareto (erro na zona nunca vista) ---")
    for linha in fronteira:
        print(f"  cx={linha['complexidade']:>2}  treino={linha['loss_treino']:.2e}  "
              f"zona_cega={linha['erro_zona_cega']:.6f}  {linha['eq']}")

    # Onde a lei vencedora diz que o tempo para: raiz exata y(r)=0 via SymPy,
    # resolvida na propria expressao descoberta (sem erro de grade).
    import sympy as sp

    simbolo_r = next(iter(melhor_eq.free_symbols))
    raizes = sp.solve(sp.Eq(melhor_eq, 0), simbolo_r)
    r_horizonte = float(sp.N(raizes[-1])) if raizes else float("nan")
    print(f"\n--- Leitura fisica ---")
    print(f"Raiz exata da lei descoberta: y(r)=0 em r = {r_horizonte:.6f} km")
    print(f"Constante critica deduzida dos dados: r ~ {r_horizonte:.4f} km "
          f"(verdade oculta: {RAIO_OCULTO} km)")
    print(f"Erro absoluto na constante: {abs(r_horizonte - RAIO_OCULTO):.6f} km "
          f"({abs(r_horizonte - RAIO_OCULTO) / RAIO_OCULTO * 100:.4f}%)")

    os.makedirs(SAIDA, exist_ok=True)
    resumo = {
        "equacao": str(melhor_eq),
        "erro_treino": erro_treino,
        "erro_extrapolacao": erro_extrapolacao,
        "raio_oculto_km": RAIO_OCULTO,
        "raio_deduzido_km": r_horizonte,
        "fronteira_pareto": fronteira,
    }
    with open(os.path.join(SAIDA, "resultado_01.json"), "w", encoding="utf-8") as f:
        json.dump(resumo, f, indent=2)

    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        rr = np.linspace(3.05, 60.0, 600).reshape(-1, 1)
        fig, ax = plt.subplots(figsize=(8, 5), dpi=130)
        ax.scatter(X_treino.ravel(), y_treino, s=10, alpha=0.5, label="telemetria (treino)")
        ax.plot(X_extremo.ravel(), y_extremo_real, "k--", lw=1.2,
                label=r"verdade oculta $\sqrt{1-3/r}$ (zona cega)")
        ax.plot(rr.ravel(), modelo.predict(rr), "r-", lw=2, label="lei descoberta pelo PySR")
        ax.axvline(RAIO_OCULTO, color="gray", ls=":", label="horizonte r=3 km")
        ax.axvspan(3.1, 5.9, color="orange", alpha=0.12)
        ax.set_xlabel("r (km)")
        ax.set_ylabel(r"$d\tau/dt$")
        ax.set_title("Experimento #01 - Planeta de Miller")
        ax.legend(fontsize=8)
        ax.grid(alpha=0.3)
        fig.tight_layout()
        fig.savefig(os.path.join(SAIDA, "experimento_01.png"))
        print(f"\nGrafico salvo em: {os.path.join(SAIDA, 'experimento_01.png')}")
    except Exception as e:
        print(f"[!] Grafico falhou: {e}")

    analisar_com_hermes(tabela, modelo.equations_.iloc[-1]["equation"], erro_extrapolacao)


if __name__ == "__main__":
    main()
