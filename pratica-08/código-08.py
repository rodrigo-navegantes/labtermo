"""Prática 8 — trocador de calor intermediário da bancada de refrigeração (R12).

Segue o exemplo 2 do roteiro das Aulas 16 e 17 (programa EES), agora com as
medições da bancada:
  a) taxas de calor cedida pelo R12 líquido e absorvida pelo R12 vapor;
  b) diferença entre elas (calor perdido para o ambiente);
  c) comprimento do trocador e temperatura da parede externa das tubulações,
     pela analogia elétrica, comparados com o comprimento medido.

Requer numpy, matplotlib e CoolProp (pip install CoolProp).
"""

import csv
import numpy as np
import matplotlib.pyplot as plt
import CoolProp.CoolProp as CP

AZUL, VERMELHO = "#1f3b73", "#b2182b"    # paleta dos gráficos (azul-marinho e vermelho-escuro)
FLUIDO = "R12"
KGF, LBM = 98.1, 0.454                   # kPa por kgf/cm², kg por lbm (roteiro)

# Medições da bancada (slide 17 do roteiro). Pressões manométricas.
DADOS = {
    "Tl1_C": 37.6,          # entrada do R12 líquido (ponto 10)
    "Tl2_C": 32.1,          # saída do R12 líquido (ponto 11)
    "Tv1_C": 9.0,           # entrada do R12 vapor (ponto 4)
    "Tv2_C": 14.9,          # saída do R12 vapor (ponto 5)
    "Pl_kgf": 8.4,          # pressão do líquido
    "Pv_kgf": 2.1,          # pressão do vapor
    "m_lbm_min": 1.3,       # vazão de R12
    "Tamb_C": 25.0,
    "Patm_kPa": 92.0,
}

# Geometria (foto do roteiro) e cobre
GEO = {"d_t": 24e-3,        # diâmetro externo do tubo central (vapor)
       "d_s": 10e-3,        # diâmetro externo da serpentina (líquido)
       "e": 0.5e-3,         # espessura das tubulações
       "p": 100.0,          # passo da serpentina: 1 volta/cm = 100 voltas/m
       "L_med": 0.19}       # comprimento medido do trocador
K_CU = 396.0                # condutividade do cobre (valor do EES no exemplo 2), W/(m K)

# Incertezas do roteiro das práticas de refrigeração (incertezas padrão; resultados com fator 2)
U_T, U_M = 1.0, 0.1
U_PB, U_PA = 0.03 * 8, 0.03 * 35          # manômetros de baixa e de alta (kgf/cm²)
U_REL_PATM = 0.01


def incertezas(d):
    return {"Tl1_C": U_T, "Tl2_C": U_T, "Tv1_C": U_T, "Tv2_C": U_T,
            "Pl_kgf": U_PA, "Pv_kgf": U_PB, "m_lbm_min": U_M,
            "Patm_kPa": U_REL_PATM * d["Patm_kPa"]}


# ---------------------------------------------------------------- propriedades
def prop_liquido(T_C):
    """R12 líquido subresfriado ~ líquido saturado na mesma temperatura."""
    a = lambda n: CP.PropsSI(n, "T", T_C + 273.15, "Q", 0, FLUIDO)
    return {"cp": a("C"), "mu": a("V"), "k": a("L"), "Pr": a("Prandtl")}


def prop_vapor(T_C, P_kPa):
    a = lambda n: CP.PropsSI(n, "T", T_C + 273.15, "P", P_kPa * 1e3, FLUIDO)
    return {"cp": a("C"), "mu": a("V"), "k": a("L"), "Pr": a("Prandtl")}


def h_conv(m, d, p, n):
    """Coeficiente convectivo no tubo de diâmetro interno d (W/(m² K)) e Reynolds."""
    Re = 4 * m / (np.pi * d * p["mu"])
    Nu = 0.023 * Re**0.8 * p["Pr"]**n if Re > 2300 else 3.657   # Dittus-Boelter / laminar
    return Nu * p["k"] / d, Re


def resistencias_por_L(hl, hv, g=GEO, k=K_CU):
    """Resistências térmicas multiplicadas por L (K m/W): lado do líquido e lado do vapor."""
    di_s, di_t = g["d_s"] - 2 * g["e"], g["d_t"] - 2 * g["e"]
    A_ext = np.pi * di_s * np.pi * g["d_t"] * g["p"]          # área externa por metro de trocador
    A_int = np.pi * di_t                                       # área interna por metro
    L_serp = np.pi * g["d_t"] * g["p"]                         # comprimento de serpentina por metro
    R = {"ext": 1 / (hl * A_ext),
         "p_ext": np.log(g["d_s"] / di_s) / (2 * np.pi * k * L_serp),
         "p_int": np.log(g["d_t"] / di_t) / (2 * np.pi * k),
         "int": 1 / (hv * A_int)}
    return R, A_ext, A_int


# ---------------------------------------------------------------- cálculo
CHAVES = ["Q_liq", "Q_vap", "Q_perda", "h_liq", "h_vap", "Re_liq", "Re_vap",
          "Tl_med", "Tv_med", "L", "Tp_ext", "dT_ml", "L_ml", "U_int"]


def calcular(d, g=GEO):
    m = d["m_lbm_min"] * LBM / 60
    Pv = d["Pv_kgf"] * KGF + d["Patm_kPa"]
    Tl = (d["Tl1_C"] + d["Tl2_C"]) / 2                         # temperaturas médias dos fluidos
    Tv = (d["Tv1_C"] + d["Tv2_C"]) / 2
    pl, pv = prop_liquido(Tl), prop_vapor(Tv, Pv)
    r = {"m": m, "cp_liq": pl["cp"], "cp_vap": pv["cp"], "Tl_med": Tl, "Tv_med": Tv}

    # a) balanços de energia
    r["Q_liq"] = m * pl["cp"] * (d["Tl1_C"] - d["Tl2_C"])     # cedido pelo líquido, W
    r["Q_vap"] = m * pv["cp"] * (d["Tv2_C"] - d["Tv1_C"])     # absorvido pelo vapor, W
    r["Q_perda"] = r["Q_liq"] - r["Q_vap"]

    # c) analogia elétrica: Q_liq passa por R_ext + R_p,ext e Q_vap por R_p,int + R_int
    r["h_liq"], r["Re_liq"] = h_conv(m, g["d_s"] - 2 * g["e"], pl, 0.3)   # líquido resfriado
    r["h_vap"], r["Re_vap"] = h_conv(m, g["d_t"] - 2 * g["e"], pv, 0.4)   # vapor aquecido
    R, A_ext, A_int = resistencias_por_L(r["h_liq"], r["h_vap"], g)
    R1, R2 = R["ext"] + R["p_ext"], R["p_int"] + R["int"]
    r["L"] = (r["Q_liq"] * R1 + r["Q_vap"] * R2) / (Tl - Tv)
    r["Tp_ext"] = Tl - r["Q_liq"] * R1 / r["L"]
    r.update({"R_" + k: v / r["L"] for k, v in R.items()})

    # conferência: método da média logarítmica (contracorrente), sem perda, com Q_vap
    dA, dB = d["Tl2_C"] - d["Tv1_C"], d["Tl1_C"] - d["Tv2_C"]
    r["dT_ml"] = (dA - dB) / np.log(dA / dB)
    r["L_ml"] = r["Q_vap"] * sum(R.values()) / r["dT_ml"]
    r["U_int"] = 1 / (A_int * sum(R.values()))                 # W/(m² K), por área interna
    return r


# ---------------------------------------------------------------- incertezas
def _termos(funcao, d, u):
    termos = {}
    for nome, ui in u.items():
        dz = max(abs(d[nome]) * 1e-6, ui * 1e-3)
        dp, dm = dict(d), dict(d)
        dp[nome] += dz
        dm[nome] -= dz
        rp, rm = funcao(dp), funcao(dm)
        termos[nome] = {k: ((rp[k] - rm[k]) / (2 * dz) * ui) ** 2 for k in rp}
    return termos


def incerteza_numerica(funcao, d, u):
    """Incerteza expandida (fator de abrangência 2), por diferenças centrais (GUM)."""
    termos = _termos(funcao, d, u)
    chaves = next(iter(termos.values())).keys()
    return {k: 2 * np.sqrt(sum(t[k] for t in termos.values())) for k in chaves}


# ---------------------------------------------------------------- conferência
def conferir_exemplo():
    """Exemplo 2 do roteiro (EES): Q = 56,58 W, T_vap,2 = 17,7 °C e L = 0,585 m."""
    m, g = 1.5 * LBM / 60, {"d_t": 0.02, "d_s": 0.01, "e": 0.5e-3, "p": 200.0}
    pl, pv = prop_vapor(40, 1000), prop_vapor(10, 300)        # propriedades nas entradas, como no EES
    Q = m * pl["cp"] * 5
    Tv2 = 10 + Q / (m * pv["cp"])
    hl, _ = h_conv(m, 0.009, pl, 0.3)
    hv, _ = h_conv(m, 0.019, pv, 0.4)
    R, _, _ = resistencias_por_L(hl, hv, g)
    dA, dB = 35 - 10, 40 - Tv2
    L = Q * sum(R.values()) / ((dA - dB) / np.log(dA / dB))
    print(f"Exemplo 2 (CoolProp): Q = {Q:.1f} W, T_vap,2 = {Tv2:.1f} °C, L = {L:.3f} m "
          f"(EES: 56,6 W; 17,7 °C; 0,585 m)")


# ---------------------------------------------------------------- saída LaTeX
def _br(valor, casas=1):
    return f"{valor:,.{casas}f}".replace(",", "X").replace(".", "{,}").replace("X", "\\,")


def _par(valor, U):
    """Arredonda U a 2 algarismos significativos e o valor na mesma casa."""
    if not U > 0:
        return _br(valor, 1), _br(0, 1)
    ordem = int(np.floor(np.log10(abs(U)))) - 1
    passo = 10.0 ** ordem
    casas = max(0, -ordem)
    return _br(round(valor / passo) * passo, casas), _br(round(U / passo) * passo, casas)


def escrever_resultados_tex(d, r, U, arquivo="resultados.tex"):
    m = {"DataPratica": "17/11/2026 e 24/11/2026"}
    nomes = {"Q_liq": "Qliq", "Q_vap": "Qvap", "Q_perda": "Qperda", "h_liq": "Hliq",
             "h_vap": "Hvap", "Re_liq": "Reliq", "Re_vap": "Revap", "Tl_med": "Tlmed",
             "Tv_med": "Tvmed", "L": "Lcalc", "Tp_ext": "Tpext", "dT_ml": "DTML",
             "L_ml": "Lml", "U_int": "Uint"}
    escala = {"L": 100, "L_ml": 100}                            # cm
    for k, nome in nomes.items():
        a, b = _par(r[k] * escala.get(k, 1), U[k] * escala.get(k, 1))
        m[nome], m["U" + nome] = a, b
    m["Reliq"], m["Revap"] = _br(r["Re_liq"], 0), _br(r["Re_vap"], 0)
    for k in ("Tl1_C", "Tl2_C", "Tv1_C", "Tv2_C", "Pl_kgf", "Pv_kgf", "m_lbm_min",
              "Tamb_C", "Patm_kPa"):
        nome = "Vazao" if k == "m_lbm_min" else k.split("_")[0].replace("1", "um").replace("2", "dois")
        m[nome] = _br(d[k], 1)
    soma_R = sum(r["R_" + k] for k in ("ext", "p_ext", "p_int", "int"))
    m.update({"CpLiq": _br(r["cp_liq"], 0), "CpVap": _br(r["cp_vap"], 0),
              "Vazaokg": _br(1e3 * r["m"], 2), "Pvabs": _br(d["Pv_kgf"] * KGF + d["Patm_kPa"], 0),
              "UPb": _br(U_PB, 2), "UPa": _br(U_PA, 2), "UPatm": _br(U_REL_PATM * d["Patm_kPa"], 2),
              "Lmed": _br(100 * GEO["L_med"], 0),
              "FracRext": _br(100 * r["R_ext"] / soma_R, 0),
              "FracRint": _br(100 * r["R_int"] / soma_R, 0),
              "FracPerda": _br(100 * r["Q_perda"] / r["Q_liq"], 0),
              "Kcu": _br(K_CU, 0)})
    with open(arquivo, "w", encoding="utf-8") as arq:
        arq.write("% Gerado automaticamente por codigo-08.py. Não editar à mão.\n")
        for nome, valor in m.items():
            arq.write(f"\\newcommand{{\\{nome}}}{{{valor}}}\n")
    print(f"\n{arquivo} gerado com {len(m)} macros.")


# ---------------------------------------------------------------- gráfico
def _txt(v, U):
    a, b = _par(v, U)
    return f"{a} ± {b}".replace("{,}", ",").replace("\\,", ".")


def grafico(d, r, U, arquivo="trocador.png"):
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(7.6, 6.2),
                                   gridspec_kw={"height_ratios": [3, 1.25]})
    Lc = 100 * GEO["L_med"]
    # (a) temperaturas ao longo do trocador (contracorrente)
    ax1.plot([0, Lc], [d["Tl2_C"], d["Tl1_C"]], "-o", color=VERMELHO, lw=2, ms=7,
             label="R12 líquido (medido)")
    ax1.plot([0, Lc], [d["Tv1_C"], d["Tv2_C"]], "-o", color=AZUL, lw=2, ms=7,
             label="R12 vapor (medido)")
    ax1.axhline(r["Tp_ext"], color="0.3", ls="--", lw=1.4,
                label=f"Parede externa, $T_{{p,ext}}$ calculada ({_txt(r['Tp_ext'], U['Tp_ext'])} °C)")
    ax1.axhline(d["Tamb_C"], color="0.6", ls=":", lw=1.2, label="Ambiente")
    ax1.annotate("", xy=(Lc * 0.3, d["Tl1_C"] + 3), xytext=(Lc * 0.7, d["Tl1_C"] + 3),
                 arrowprops=dict(arrowstyle="->", color=VERMELHO))
    ax1.annotate("", xy=(Lc * 0.7, d["Tv1_C"] - 2.5), xytext=(Lc * 0.3, d["Tv1_C"] - 2.5),
                 arrowprops=dict(arrowstyle="->", color=AZUL))
    for x, T, s in [(0, d["Tl2_C"], "$T_{11}$"), (Lc, d["Tl1_C"], "$T_{10}$"),
                    (0, d["Tv1_C"], "$T_4$"), (Lc, d["Tv2_C"], "$T_5$")]:
        ax1.annotate(f"{s} = {T:.1f} °C".replace(".", ","), (x, T), textcoords="offset points",
                     xytext=(8 if x == 0 else -8, -15 if s == "$T_{11}$" else 6),
                     ha="left" if x == 0 else "right",
                     fontsize=9)
    ax1.set_xlim(-1, Lc + 1)
    ax1.set_ylim(0, 54)
    ax1.set_xlabel("Posição ao longo do trocador (cm)")
    ax1.set_ylabel("Temperatura (°C)")
    ax1.grid(alpha=0.25)
    ax1.legend(fontsize=8, loc="upper left", ncol=2, framealpha=0.95)
    ax1.set_title("(a) Temperaturas no trocador", fontsize=10, loc="left")

    # (b) comprimento calculado x medido
    linhas = [("Medido", 100 * GEO["L_med"], 0.0, "0.35"),
              ("Calculado", 100 * r["L"], 100 * U["L"], AZUL)]
    for y, (nome, v, u, cor) in enumerate(linhas):
        if u > 0:
            ax2.barh(y, 2 * u, left=v - u, height=0.36, color=cor, alpha=0.25,
                     edgecolor=cor, lw=1)
            ax2.errorbar(v, y, xerr=u, fmt="o", color=cor, ms=7, capsize=5, lw=1.5)
            rot = f"{_txt(v, u)} cm"
        else:
            ax2.plot(v, y, "s", color=cor, ms=7)
            rot = f"{v:.0f} cm"
        ax2.text(v, y + 0.25, rot, ha="center", va="bottom", fontsize=9)
    ax2.set_yticks([0, 1])
    ax2.set_yticklabels([n for n, *_ in linhas])
    ax2.set_ylim(-0.6, 1.8)
    ax2.set_xlim(0, max(v + u for _, v, u, _ in linhas) * 1.1)
    ax2.set_xlabel("Comprimento do trocador, $L$ (cm)")
    ax2.grid(alpha=0.25, axis="x")
    ax2.set_title("(b) Comprimento do trocador", fontsize=10, loc="left")
    for ax in (ax1, ax2):
        for lado in ("top", "right"):
            ax.spines[lado].set_visible(False)
    fig.tight_layout()
    fig.savefig(arquivo, dpi=300)
    return fig


# ---------------------------------------------------------------- principal
def main():
    conferir_exemplo()
    d = DADOS
    r = calcular(d)
    U = incerteza_numerica(calcular, d, incertezas(d))
    with open("resultados_pratica8.csv", "w", newline="", encoding="utf-8") as arq:
        w = csv.writer(arq)
        w.writerow(["grandeza", "valor", "U (fator 2)"])
        w.writerows((k, round(r[k], 6), round(U[k], 6)) for k in CHAVES)
    print()
    for k in CHAVES:
        print(f"{k:8s} = {r[k]:12.5g} ± {U[k]:.2g}")
    print({k: round(r[k], 5) for k in r if k.startswith("R_") or k.startswith("cp")})
    escrever_resultados_tex(d, r, U)
    grafico(d, r, U)
    plt.show()


if __name__ == "__main__":
    main()
