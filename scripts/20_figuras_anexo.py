"""Três figuras de anexo (v3): normalização, limiar de custo e horizonte de 600 dias.
Uso: python scripts/20_figuras_anexo.py [pasta_de_saida]
Precisa de results/controlo/base.pkl (denominador total), results/controlo_idade/base.pkl (por idade),
results/controlo_idade/estrategias_pesos.csv e results/controlo_idade/trajectoria_600.npz (script 19)."""
import sys, pathlib, pickle, csv
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from seirmoz import calibration as cal
from seirmoz.paths import RESULTS

OUT = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else pathlib.Path(".")
OUT.mkdir(parents=True, exist_ok=True)
NAVY, RED, GOLD, GREY = "#1f3a68", "#8c2f3d", "#b8801f", "#7a7a7a"
plt.rcParams.update({"font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8.5, "xtick.labelsize": 7.5,
                     "ytick.labelsize": 7.5, "legend.fontsize": 7.5, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.titleweight": "normal", "savefig.dpi": 300,
                     "savefig.bbox": "tight", "legend.frameon": False})
REG = cal.regs; K, G, Nr = cal.K, cal.G, cal.N
gl = ["0–4", "5–17", "18–39", "40–59", "60+"]
fmt = lambda x, d=0: f"{x:,.{d}f}".replace(",", " ").replace(".", ",")

# ---------- A. controlos por região e idade nas duas normalizações ----------
def agrega(nome):
    x0, beta, kappa, out, J0, res = pickle.load(open(RESULTS / nome / "base.pkl", "rb"))
    v, u, X, J = out["vu"]
    ug = (u * Nr[None]).sum(0) / Nr.sum()  # não usado
    u_reg = ((u * Nr[None]).sum(2) / Nr.sum(1)[None]).mean(0)
    u_ida = ((u * Nr[None]).sum(1) / Nr.sum(0)[None]).mean(0)
    dose = X[-1][12]  # (K,G) doses acumuladas
    ad = slice(2, 5)
    cov_reg = 100 * dose[:, ad].sum(1) / Nr[:, ad].sum(1)
    cov_ida = 100 * dose.sum(0) / Nr.sum(0)
    return u_reg, u_ida, cov_reg, cov_ida

A = {"idade": agrega("controlo_idade"), "total": agrega("controlo")}
fig, axs = plt.subplots(2, 2, figsize=(7.2, 4.6))
def barras(ax, vi, vt, rot, labels, ylab, title, fm):
    x = np.arange(len(labels)); w = 0.38
    ax.bar(x - w / 2, vi, w, color=NAVY, label="Denominador $\\hat N_{mh}$ (principal)")
    ax.bar(x + w / 2, vt, w, color="#c9d2de", edgecolor=NAVY, lw=0.6, hatch="////", label="Denominador $\\hat N_{m}$ (alternativa)")
    ax.set_xticks(x); ax.set_xticklabels(labels, rotation=rot, ha="right" if rot else "center")
    ax.set_ylabel(ylab); ax.set_title(title, pad=3); ax.margins(y=0.12)
    ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda y, _: f"{y:g}".replace(".", ",")))
    for xi, a, b in zip(x, vi, vt):
        ax.text(xi - w / 2, a, fm(a), ha="center", va="bottom", fontsize=6.3)
        ax.text(xi + w / 2, b, fm(b), ha="center", va="bottom", fontsize=6.3)
f2 = lambda a: f"{a:.2f}".replace(".", ","); f1 = lambda a: f"{a:.0f}"
barras(axs[0, 0], A["idade"][0], A["total"][0], 0, REG, "$u$ médio", "Distanciamento médio por macrorregião", f2)
barras(axs[0, 1], A["idade"][1], A["total"][1], 0, gl, "$u$ médio", "Distanciamento médio por grupo etário", f2)
barras(axs[1, 0], A["idade"][2], A["total"][2], 0, REG, "% da população adulta", "Cobertura vacinal por macrorregião (adultos)", f1)
barras(axs[1, 1], A["idade"][3], A["total"][3], 0, gl, "% da população do grupo", "Cobertura vacinal por grupo etário", f1)
for ax in axs[:, 0]:
    plt.setp(ax.get_xticklabels(), fontsize=6.8)
h, l = axs[0, 0].get_legend_handles_labels()
fig.legend(h, l, loc="lower center", ncol=2, bbox_to_anchor=(0.5, -0.04))
fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig(OUT / "anexo_normalizacao_controlos.png"); plt.close(fig)
print("A idade:", [np.round(a, 3) for a in A["idade"]])
print("A total:", [np.round(a, 3) for a in A["total"]])

# ---------- B. custo a partir do qual o distanciamento deixa de superar a vacinação ----------
rows = list(csv.DictReader(open(RESULTS / "controlo_idade" / "estrategias_pesos.csv", encoding="utf8")))
dist = sorted([(float(r["eta_u"]), float(r["obitos"])) for r in rows if r["estrategia"] == "dist"])
vac = {float(r["eta_v"]): float(r["obitos"]) for r in rows if r["estrategia"] == "vac" and float(r["eta_u"]) == 0.5}
base_u = 0.5
eu = np.array([a for a, _ in dist]) / base_u; ob = np.array([b for _, b in dist])
def cruza(ref):
    i = np.where(ob > ref)[0][0]
    t = (np.log(ref) - np.log(ob[i - 1])) / (np.log(ob[i]) - np.log(ob[i - 1]))
    return float(np.exp(np.log(eu[i - 1]) + t * (np.log(eu[i]) - np.log(eu[i - 1]))))
ref_base = vac[0.1]; ref_livre = vac[0.001]
x_base, x_livre = cruza(ref_base), cruza(ref_livre)
fig, ax = plt.subplots(figsize=(4.8, 3.3))
ax.plot(eu, ob, color=NAVY, marker="o", ms=3, lw=1.2, label="Só distanciamento")
ax.axhline(ref_base, color=RED, lw=1.0, ls="--"); ax.axhline(ref_livre, color=GOLD, lw=1.0, ls=":")
ax.text(0.17, ref_base + 150, "Só vacinação, custo de base", color=RED, fontsize=7, va="bottom", bbox=dict(fc="white", ec="none", pad=0.8))
ax.text(0.17, ref_livre - 150, "Só vacinação, custo quase nulo", color="#8a5f10", fontsize=7, va="top", bbox=dict(fc="white", ec="none", pad=0.8))
ax.set_xscale("log"); ax.set_xticks([0.2, 1, 3, 10, 30, 100]); ax.set_xticklabels(["0,2", "1", "3", "10", "30", "100"])
ax.axvline(1, color=GREY, lw=0.8, ls="-."); ax.text(1.06, 9000, "caso base", color="#555", fontsize=7, rotation=90, va="bottom")
ax.axvline(x_livre, color=GREY, lw=0.8, ls="-."); ax.text(x_livre * 1.07, 6000, f"limiar (≈{fmt(x_livre)}×)", color="#555", fontsize=7, rotation=90, va="bottom")
ax.set_xlabel("Custo do distanciamento (múltiplo do caso base)"); ax.set_ylabel("Óbitos aos 120 dias")
ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda y, _: fmt(y)))
ax.set_ylim(4000, 19500); ax.legend(loc="lower right")
fig.tight_layout(); fig.savefig(OUT / "anexo_limiar_custo.png"); plt.close(fig)
print(f"B: cruzamento vs vacinação de base {x_base:.2f}x, vs vacinação quase livre {x_livre:.2f}x; óbitos de referência {ref_base}, {ref_livre}")

# ---------- C. óbitos acumulados até 600 dias ----------
f = RESULTS / "controlo_idade" / "trajectoria_600.npz"
if f.exists():
    d = np.load(f); t = np.arange(len(d["sem_T120"]))
    fig, ax = plt.subplots(figsize=(5.2, 3.4))
    ax.plot(t, d["sem_T120"], color=GREY, lw=1.4, label="Sem controlo")
    ax.plot(t, d["vu_T120"], color=NAVY, lw=1.4, label="Controlo óptimo, $T=120$")
    ax.plot(t, d["vu_T300"], color=RED, lw=1.4, ls="--", label="Controlo óptimo, $T=300$")
    for T, c in ((120, NAVY), (300, RED)):
        ax.axvline(T, color=c, lw=0.8, ls=":"); ax.text(T + 5, 24000 if T == 120 else 17000, f"fim do horizonte $T={T}$", color=c, fontsize=7, rotation=90, va="bottom")
    ax.set_xlim(0, 600); ax.set_ylim(0, None)
    ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda y, _: f"{y/1000:.0f} mil"))
    ax.set_xlabel("Dias desde 1 de Julho de 2021"); ax.set_ylabel("Óbitos acumulados")
    ax.legend(loc="lower right")
    fig.tight_layout(); fig.savefig(OUT / "anexo_horizonte_600.png"); plt.close(fig)
    print("C: óbitos aos 600 dias", {k: round(float(v[-1])) for k, v in d.items()},
          "aos 120/300:", {k: round(float(v[120 if 'T120' in k else 300])) for k, v in d.items()})
