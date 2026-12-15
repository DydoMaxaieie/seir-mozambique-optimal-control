"""Óbitos acumulados diários até 600 dias: sem controlo e com controlo óptimo (distanciamento + vacinação) com T=120 e T=300.
O controlo cessa no fim do horizonte e a simulação continua sem controlo até aos 600 dias.
Guarda results/<controlo>/trajectoria_600.npz. Uso: SEIRMOZ_NORM=idade python scripts/19_trajectoria_600.py"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import numpy as np
from seirmoz.extensoes import *
from seirmoz.model import step, rhs
from seirmoz.paths import OUT_CONTROLO, aplicar_norm
aplicar_norm()

TEND = 600

def traj(P, X, T):
    """Óbitos acumulados (desde o início) em passos de 1 dia até TEND; X cobre [0,T] com passo P.h."""
    d0 = (P.x0[10] + P.x0[11]).sum()
    pts = [(X[i][10] + X[i][11]).sum() - d0 for i in range(0, len(X), int(round(1 / P.h)))]
    x = X[-1]; z = np.zeros((K, G))
    for dia in range(T + 1, TEND + 1):
        for _ in range(int(round(1 / P.h))):
            x = step(rhs, x, P.h, z, z, P.beta, P.kappa)
        pts.append((x[10] + x[11]).sum() - d0)
    return np.array(pts)

res = {}
for T in (120, 300):
    P, J0, k, b = setup(0.1, T=T); P.__class__ = ProbT; P.set_terminal(False)
    z = np.zeros((P.n, K, G)); X0, _ = P.forward(z, z)
    v, u, X, J, h, it = P.solve(it=1500, relax=0.5 if T <= 180 else 0.25)
    res[f"sem_T{T}"] = traj(P, X0, T); res[f"vu_T{T}"] = traj(P, X, T)
    print(T, "óbitos aos 600 dias: sem", round(res[f"sem_T{T}"][-1]), "com", round(res[f"vu_T{T}"][-1]), "it", it, flush=True)
np.savez(OUT_CONTROLO / "trajectoria_600.npz", **res)
