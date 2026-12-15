"""Figuras dos Capítulos 5 e 6 com a normalização por idade (especificação principal da v3).

Gera ajuste_calibracao.png, incidencia_controlo.png e controlos_optimos.png, e imprime
os números citados no texto (picos, intensidades médias, doses por região).
Uso: SEIRMOZ_NORM=idade python scripts/18_figuras_idade.py [pasta_de_saida]
"""
import sys, pathlib, pickle
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from seirmoz import calibration as cal, model
from seirmoz.paths import RESULTS

cal.set_norm("idade"); model.set_norm("idade")
OUT = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else pathlib.Path(".")
OUT.mkdir(parents=True, exist_ok=True)

NAVY, RED, GOLD, GREEN = "#1f3a68", "#8c2f3d", "#b8801f", "#4f7d5c"
BAR = "#c9d2de"
plt.rcParams.update({"font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8.5, "xtick.labelsize": 7.5,
                     "ytick.labelsize": 7.5, "legend.fontsize": 7.5, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.titleweight": "normal", "savefig.dpi": 300,
                     "savefig.bbox": "tight", "legend.frameon": False})
REG = cal.regs
K, G = cal.K, cal.G
Nr = cal.N

# ---------- 1. ajuste da calibração ----------
rho = 0.1
beta, a = cal.load_params(rho)
z = cal.sim(beta, rho, a)
rmse, r2 = cal.metrics(z)
import datetime as dt
d0 = dt.date.fromisoformat(cal.dates[0])
fig, axs = plt.subplots(2, 2, figsize=(7.2, 4.4), sharex=True)
tt = np.arange(cal.T)
ticks = [i for i, d in enumerate(cal.dates) if d[-2:] == "31" or d == cal.dates[-1]]
meses = {"01": "Jan", "02": "Fev", "03": "Mar", "04": "Abr", "05": "Mai", "06": "Jun", "12": "Dez"}
tl = []
for i in ticks:
    d = cal.dates[i]; tl.append(f"{int(d[-2:])} {meses[d[5:7]]}")
ticks = [i for i, d in enumerate(cal.dates) if d in ("2020-12-31", "2021-01-31", "2021-02-28", "2021-03-31", "2021-04-30", "2021-05-31", "2021-06-30")]
tl = ["31 Dez", "31 Jan", "28 Fev", "31 Mar", "30 Abr", "31 Mai", "30 Jun"]
for k, ax in enumerate(axs.ravel()):
    ax.bar(tt, cal.y[:, k], width=1.0, color=BAR, label="Casos confirmados", zorder=1)
    ax.plot(tt, cal.ys[:, k], color=NAVY, lw=1.1, label="Média móvel de 7 dias", zorder=2)
    ax.plot(tt + 0.5, z[:, k], color=RED, lw=1.5, label="Modelo", zorder=3)
    for c in cal.idx(cal.cuts[REG[k]]):
        ax.axvline(c, color="#8b8f99", lw=0.8, ls=":", zorder=0)
    ax.set_title(f"{REG[k]}  (R² = {r2[k]:.2f})", pad=3)
    ax.set_xticks(ticks); ax.set_xticklabels(tl)
    ax.margins(x=0.02)
    if k == 0:
        from matplotlib.lines import Line2D
        from matplotlib.patches import Patch
        ax.legend([Line2D([], [], color=NAVY, lw=1.1), Line2D([], [], color=RED, lw=1.5), Patch(color=BAR)],
                  ["Média móvel de 7 dias", "Modelo", "Casos confirmados"], loc="upper left")
axs[0, 0].set_ylabel("Casos diários"); axs[1, 0].set_ylabel("Casos diários")
fig.tight_layout()
fig.savefig(OUT / "ajuste_calibracao.png"); plt.close(fig)
print("R2", np.round(r2, 3), "RMSE", np.round(rmse, 1))

# ---------- 2. incidência por estratégia ----------
x0, bt, kappa, out, J0, res = pickle.load(open(RESULTS / "controlo_idade" / "base.pkl", "rb"))
h = 0.5
nt = out["sem"][2].shape[0]
td = np.arange(nt) * h
nomes = {"sem": "Sem controlo", "v": "Só vacinação", "u": "Só distanciamento", "vu": "Vacinação e distanciamento"}
est = {"sem": (RED, "-", 1.5), "v": (GOLD, "--", 1.3), "u": (GREEN, "-.", 1.3), "vu": (NAVY, "-", 2.0)}
inc = {s: np.array([X[3] / cal.TE for X in out[s][2]]).sum(2) / 1e3 for s in nomes}  # (t, K) milhares/dia
fig, axs = plt.subplots(2, 2, figsize=(7.2, 4.4), sharex=True)
for k, ax in enumerate(axs.ravel()):
    for s in ("sem", "v", "u", "vu"):
        c, ls, lw = est[s]
        ax.plot(td, inc[s][:, k], color=c, ls=ls, lw=lw, label=nomes[s])
    ax.set_title(REG[k], pad=3); ax.set_xlim(0, 120); ax.margins(y=0.05)
    ax.set_ylim(bottom=0)
    if k == 0:
        ax.legend(loc="upper left")
axs[0, 0].set_ylabel("Novas infecções por dia (milhares)"); axs[1, 0].set_ylabel("Novas infecções por dia (milhares)")
axs[1, 0].set_xlabel("Dias desde 1 de Julho de 2021"); axs[1, 1].set_xlabel("Dias desde 1 de Julho de 2021")
fig.tight_layout()
fig.savefig(OUT / "incidencia_controlo.png"); plt.close(fig)
print("\nPicos (dia, milhares/dia) por estratégia e região; valor final (dia 120):")
for s in nomes:
    pk = [(round(float(td[inc[s][:, k].argmax()]), 1), round(float(inc[s][:, k].max()), 1), round(float(inc[s][-1, k]), 1)) for k in range(K)]
    print(f"  {nomes[s]:28s}", pk)
print("  razão do valor final com distanciamento / sem controlo (Norte, Sul-int):",
      [round(float(inc['u'][-1, k] / inc['sem'][-1, k]), 2) for k in range(K)])
print("  razão dos picos u/sem (Centro, Sul-met):",
      [round(float(inc['u'][:, k].max() / inc['sem'][:, k].max()), 2) for k in range(K)])

# ---------- 3. controlos óptimos (estratégia combinada) ----------
v, u, X, J = out["vu"]
tc = np.arange(v.shape[0]) * h
Ng = Nr.sum(0)
u_reg = (u * Nr[None]).sum(2) / Nr.sum(1)[None]
u_ida = (u * Nr[None]).sum(1) / Ng[None]
ad = slice(2, 5)
v_reg = 100 * (v[:, :, ad] * Nr[None, :, ad]).sum(2) / Nr[:, ad].sum(1)[None]
dose = np.array([x[12] for x in X])  # (t, K, G) doses acumuladas
cov_reg = 100 * dose[:, :, ad].sum(2) / Nr[:, ad].sum(1)[None]
cores = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd"]
fig, axs = plt.subplots(2, 2, figsize=(7.2, 4.4))
for k in range(K):
    axs[0, 0].plot(tc, u_reg[:, k], color=cores[k], label=REG[k])
    axs[1, 0].plot(tc, v_reg[:, k], color=cores[k], label=REG[k])
    axs[1, 1].plot(td, cov_reg[:, k], color=cores[k], label=REG[k])
gl = ["0–4", "5–17", "18–39", "40–59", "60+"]
for g in range(G):
    axs[0, 1].plot(tc, u_ida[:, g], color=cores[g], label=gl[g])
axs[0, 0].set_title("Distanciamento por macrorregião"); axs[0, 1].set_title("Distanciamento por grupo etário")
axs[1, 0].set_title("Taxa de vacinação, adultos (% por dia)"); axs[1, 1].set_title("Doses acumuladas, adultos (% da população)")
axs[0, 0].set_ylabel("$u$"); axs[0, 1].set_ylabel("$u$")
axs[0, 0].legend(loc="upper right", ncol=2, columnspacing=1.0, handlelength=1.4); axs[0, 1].legend(loc="upper right", ncol=3, columnspacing=0.8, handlelength=1.4); axs[1, 0].legend(loc="upper right", ncol=2, columnspacing=1.0, handlelength=1.4)
for ax in axs.ravel():
    ax.set_xlim(0, 120); ax.set_ylim(bottom=0)
axs[0, 1].set_ylim(0, 0.45); axs[0, 0].set_ylim(0, 0.68); axs[1, 0].set_ylim(0, 0.68)
axs[1, 0].set_xlabel("Dias desde 1 de Julho de 2021"); axs[1, 1].set_xlabel("Dias desde 1 de Julho de 2021")
fig.tight_layout()
fig.savefig(OUT / "controlos_optimos.png"); plt.close(fig)
print("\nu médio por região", np.round(u_reg.mean(0), 3), "por idade", np.round(u_ida.mean(0), 3))
print("u máximo por região", np.round(u_reg.max(0), 3))
print("u por região no dia 0", np.round(u_reg[0], 3))
print("doses por região (mil)", np.round(dose[-1].sum(1) / 1e3), "total", round(dose[-1].sum() / 1e3))
print("cobertura adultos por região (%)", np.round(cov_reg[-1], 1))
print("taxa de vacinação máx. (%/dia)", np.round(v_reg.max(0), 3))
print("óbitos sem por idade", np.round(res["sem"]["obitos_idade"]), "com", np.round(res["vu"]["obitos_idade"]),
      "redução %", np.round(100 * (1 - res["vu"]["obitos_idade"] / res["sem"]["obitos_idade"]), 1))
