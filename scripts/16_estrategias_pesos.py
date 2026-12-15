"""Extensão: estratégias isoladas (só vacinação, só distanciamento) em função dos pesos do funcional, e limiar de custo."""
import sys, pathlib, csv, time
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
from seirmoz.control import setup, K, G, N
from seirmoz.paths import RESULTS, OUT_CONTROLO, aplicar_norm
aplicar_norm()

def metricas(P, X, J, J0):
    d0 = P.x0[10] + P.x0[11]
    ob = (X[-1][10] + X[-1][11] - d0).sum()
    doses = (X[-1][12] - P.x0[12]).sum()
    return ob, doses, J / J0

def corre(modo, eta_u, eta_v, rho=0.1):
    P, J0, k, b = setup(rho, eta_u=eta_u, eta_v=eta_v)
    z = np.zeros((P.n, K, G)); X0, _ = P.forward(z, z)
    d0 = P.x0[10] + P.x0[11]; ob0 = (X0[-1][10] + X0[-1][11] - d0).sum()
    v, u, X, J, h, it = P.solve(it=400, free_u=(modo != "vac"), free_v=(modo != "dist"))
    ob, doses, jj = metricas(P, X, J, J0)
    return ob0, ob, doses, jj, it, float(u.mean())

if __name__ == "__main__":
    plano = [("vac", 0.5, ev) for ev in (0.001, 0.05, 0.1, 0.5, 1, 2, 5)] + \
            [("dist", eu, 0.1) for eu in (0.1, 0.25, 0.5, 1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 64)]
    if len(sys.argv) > 1:
        i, n = map(int, sys.argv[1].split("/")); plano = plano[i::n]
    rows = []
    for modo, eu, ev in plano:
        t = time.time(); ob0, ob, doses, jj, it, um = corre(modo, eu, ev)
        red = 100 * (ob0 - ob) / ob0
        print(f"{modo:5s} eta_u {eu:<5} eta_v {ev:<5} obitos {ob:8.0f} red {red:5.1f}% doses {doses/1e3:7.0f}k J/J0 {jj:.4f} it {it} ({time.time()-t:.0f}s)", flush=True)
        rows.append([modo, eu, ev, round(ob0, 1), round(ob, 1), round(red, 2), round(doses), round(jj, 4), it, round(um, 4)])
    suf = "" if len(sys.argv) == 1 else "_" + sys.argv[1].replace("/", "de")
    with open(OUT_CONTROLO / f"estrategias_pesos{suf}.csv", "w", newline="", encoding="utf8") as f:
        w = csv.writer(f); w.writerow(["estrategia", "eta_u", "eta_v", "obitos_sem", "obitos", "reducao_pct", "doses", "J_sobre_J0", "iteracoes", "u_medio"]); w.writerows(rows)
