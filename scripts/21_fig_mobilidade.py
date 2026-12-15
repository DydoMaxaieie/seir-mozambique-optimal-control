"""Figura da dose-resposta da mobilidade (óbitos por macrorregião aos 120 dias em função da intensidade dos fluxos).
Dados: results/controlo_idade/mobilidade_dose_resposta.csv (script 17). Uso: python scripts/21_fig_mobilidade.py [pasta_de_saida]"""
import sys, pathlib
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator

ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else pathlib.Path(".")
OUT.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.titleweight": "normal",
                     "savefig.dpi": 400, "savefig.bbox": "tight", "legend.frameon": False})
t = pd.read_csv(ROOT / "results" / "controlo_idade" / "mobilidade_dose_resposta.csv")
x = np.arange(len(t))
regs = [("Norte", "Norte", "#0072B2", "#0072B2", "o", 0.86), ("Centro", "Centro", "#D55E00", "#B34700", "s", 1.0),
        ("SulInt", "Sul-interior", "#009E73", "#00725A", "^", 1.0), ("SulMet", "Sul-metropolitano", "#6B6B6B", "#5A5A5A", "D", 1.12)]
fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.1), sharey=True)
fig.subplots_adjust(wspace=0.08, left=0.075, right=0.985, bottom=0.2, top=0.86)
for ax, pref, title in zip(axs, ("sem", "vu"), ("Sem controlo", "Com vacinação e distanciamento")):
    for key, name, col, tcol, mk, off in regs:
        y = t[f"{pref}_{key}"].values
        ax.plot(x, y, color=col, marker=mk, ms=4.5, lw=1.4, mfc=col, mec="white", mew=0.5, zorder=3)
        ax.text(5.15, y[-1] * off, name, color=tcol, fontsize=8, va="center", ha="left")
    ax.axvline(2, color="#B0B0B0", lw=0.8, ls=(0, (3, 3)), zorder=1)
    ax.set_xticks(x); ax.set_xticklabels(["0", "0,5", "1", "2", "5", "10"])
    ax.set_xlim(-0.35, 8.2)
    ax.set_yscale("log"); ax.set_ylim(110, 20000)
    ax.set_title(title, loc="left")
    ax.set_xlabel("Intensidade dos fluxos (× valor observado)")
axs[0].set_ylabel("Óbitos em 120 dias")
axs[0].yaxis.set_major_locator(FixedLocator([100, 300, 1000, 3000, 10000]))
axs[0].yaxis.set_major_formatter(FuncFormatter(lambda v, p: {100: "100", 300: "300", 1000: "1 mil", 3000: "3 mil", 10000: "10 mil"}.get(int(round(v)), "")))
axs[0].yaxis.set_minor_locator(NullLocator())
axs[0].text(2.08, 135, "observado", fontsize=7, color="#6B6B6B", ha="left", va="bottom")
for ax, l in zip(axs, "ab"):
    ax.text(-0.18, 1.02, l, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")
fig.savefig(OUT / "mobilidade_dose_resposta.png"); plt.close(fig)
