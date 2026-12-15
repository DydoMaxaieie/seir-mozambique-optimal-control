"""Extensão: valor da estrutura regional. Compara o modelo com mobilidade (Theta de dados) com a versão sem mobilidade (Theta = I).
Normalização por idade (N̂_mh), caso base rho = 0,1.

Uso:
  python scripts/17_sem_mobilidade.py cal    recalibra os beta com Theta = I   -> results/calibracao_idade_semmob/
  python scripts/17_sem_mobilidade.py ctl    quatro estratégias com Theta = I e a calibração própria (semmob)
  python scripts/17_sem_mobilidade.py iso    Theta = I mantendo os beta calibrados COM mobilidade (efeito isolado da mobilidade)
  python scripts/17_sem_mobilidade.py esc L  fluxos fora da diagonal x L, beta da calibração com mobilidade (dose-resposta; L=0 equivale a iso, L=1 a com)
  python scripts/17_sem_mobilidade.py com    referência com mobilidade (mesmas métricas), para comparação directa
"""
import sys, pathlib, csv, importlib.util
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
from seirmoz import inputs

modo = sys.argv[1]
LAM = float(sys.argv[2]) if modo == "esc" else None
if modo in ("cal", "ctl", "iso"):            # Theta = I: aplica-se antes de importar o modelo
    _orig = inputs.load.__wrapped__
    def _load():
        d = dict(_orig()); d["Th"] = np.eye(d["Th"].shape[0]); return d
    inputs.load = _load
elif modo == "esc":                          # fluxos fora da diagonal multiplicados por LAM, linhas com soma 1
    _orig = inputs.load.__wrapped__
    def _load():
        d = dict(_orig()); T = d["Th"]; off = T - np.diag(np.diag(T))
        d["Th"] = LAM * off + np.diag(1 - LAM * off.sum(1)); return d
    inputs.load = _load
from seirmoz import calibration as cal, model
from seirmoz.paths import CALIB, RESULTS
cal.set_norm('idade'); model.set_norm('idade')
D_COM = CALIB.parent / 'calibracao_idade'
D_SEM = CALIB.parent / 'calibracao_idade_semmob'
OUT = RESULTS / "controlo_idade"; OUT.mkdir(exist_ok=True)

if modo == 'cal':
    import time
    D_SEM.mkdir(exist_ok=True); cal.calib_dir = lambda: D_SEM
    t0 = time.time(); beta, a = cal.fit(0.1, passes=3)
    np.save(D_SEM / "beta_rho0.1.npy", beta); np.save(D_SEM / "a_rho0.1.npy", a)
    rmse, r2 = cal.metrics(cal.sim(beta, 0.1, a))
    print("tempo", round(time.time() - t0), "s\nbeta\n", np.round(beta, 4), "\nR2", np.round(r2, 4), "\nRMSE", np.round(rmse, 2), flush=True)
    sys.exit()

cal.calib_dir = (lambda: D_SEM) if modo == 'ctl' else (lambda: D_COM)
if modo == "esc":
    modo = f"esc{LAM:g}"                     # nome do ficheiro de saída
spec = importlib.util.spec_from_file_location("c3", pathlib.Path(__file__).parent / "03_controlo.py")
c3 = importlib.util.module_from_spec(spec); spec.loader.exec_module(c3)
from seirmoz.control import K, G, N
P, J0, k, out = c3.run(0.1, 0.5, 0.1)
print("modo", modo, "kappa", round(k, 3), "J0", round(J0, 1), flush=True)
rows = []
for s, nome in (("sem", "Sem controlo"), ("v", "Só vacinação"), ("u", "Só distanciamento"), ("vu", "Vacinação e distanciamento")):
    v, u, X, J = out[s]; m = c3.metrics(P, X, v, u, J)
    ur = (u.mean(0) * N).sum(1) / N.sum(1) if s in ("u", "vu") else np.zeros(K)
    ub = (u.mean(0) * N).sum(0) / N.sum(0) if s in ("u", "vu") else np.zeros(G)
    print(f"{nome:28s} óbitos {m['obitos']:9.1f} infecções {m['infeccoes']/1e6:5.2f}M doses {m['doses']/1e3:7.0f}k J/J0 {J/J0:.4f}")
    print("   óbitos região", np.round(m['obitos_regiao']), "u região", np.round(ur, 3), "u idade", np.round(ub, 3), flush=True)
    rows.append([modo, nome, round(m['obitos'], 1), round(m['infeccoes']), round(m['doses']), round(J / J0, 4), round(k, 3)]
                + [round(x) for x in m['obitos_regiao']] + [round(x, 4) for x in ur])
with open(OUT / f"mobilidade_{modo}.csv", "w", newline="", encoding="utf8") as f:
    w = csv.writer(f)
    w.writerow(["modo", "estrategia", "obitos", "infeccoes", "doses", "J_sobre_J0", "kappa", "ob_Norte", "ob_Centro", "ob_SulInt", "ob_SulMet",
                "u_Norte", "u_Centro", "u_SulInt", "u_SulMet"])
    w.writerows(rows)
