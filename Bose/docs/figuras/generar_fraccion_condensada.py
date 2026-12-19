#!/usr/bin/env python3
"""Figura del README: fracción condensada N0/N contra T/Tc en la trampa armónica 3D.

Corre bec_cli (canónico exacto) para N = 100, 1000 y 10000 y la compara con el
límite termodinámico 1 - (T/Tc)^3. La temperatura va en unidades de Tc del límite
termodinámico (columna tau_c_inf), así las curvas de N finito se acercan a la
teórica a medida que N crece.

Uso: python3 generar_fraccion_condensada.py RUTA/A/bec_cli [salida.png]
"""
import csv
import io
import subprocess
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

cli = sys.argv[1]
salida = sys.argv[2] if len(sys.argv) > 2 else "fraccion_condensada.png"


def barrido(n):
    # geometría 2 = trampa armónica, d = 3, modo 1 = canónico exacto
    texto = subprocess.run([cli, "2", "3", str(n), "1", "0.05", "1.5", "60"],
                           check=True, capture_output=True, text=True).stdout
    filas = list(csv.DictReader(io.StringIO(texto)))
    t = [float(f["tau"]) / float(f["tau_c_inf"]) for f in filas]
    return t, [float(f["eta0"]) for f in filas]


fig, ax = plt.subplots(figsize=(7, 4.2), dpi=150)
colores = {100: "#9db4d8", 1000: "#4f7cc9", 10000: "#1d3f8f"}
for n in (100, 1000, 10000):
    t, eta = barrido(n)
    ax.plot(t, eta, "o-", ms=3, lw=1.4, color=colores[n], label=f"motor, N = {n}")
x = [i / 200 for i in range(301)]
ax.plot(x, [max(0.0, 1 - v ** 3) for v in x], "--", color="#d1495b", lw=1.6,
        label=r"límite termodinámico $1-(T/T_c)^3$")
ax.set_xlabel(r"$T/T_c$  ($T_c$ del límite termodinámico)")
ax.set_ylabel(r"fracción condensada $N_0/N$")
ax.set_title("Gas ideal de Bose en una trampa armónica 3D (canónico exacto)")
ax.set_xlim(0, 1.5)
ax.set_ylim(-0.02, 1.02)
ax.grid(alpha=0.3)
ax.legend(frameon=False)
fig.tight_layout()
fig.savefig(salida)
print(salida)
