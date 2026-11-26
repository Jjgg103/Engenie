"""Genera los espectros de referencia de Nexus con los que se valida el motor Moss
(reference/cases.json, leído por engine/tests/validation.cpp).

Cada caso es una petición "spectrum" de moss_cli; aquí se traduce a Nexus y se guarda la intensidad
que calcula. La petición usa la fuente truncada como Nexus (truncation = 1e-3) y una rejilla densa
para que la convolución discreta de Nexus esté convergida; la comparación se hace en |v| ≤ compare.

    ~/anaconda3/bin/python Moss/reference/make_references.py
"""
import json
import os

import numpy as np
import nexus as nx

HERE = os.path.dirname(os.path.abspath(__file__))
NEXUS_SITE_KEYS = ("weight", "isomer", "magnetic_field", "magnetic_theta", "magnetic_phi", "quadrupole",
                   "quadrupole_alpha", "quadrupole_beta", "quadrupole_gamma", "quadrupole_asymmetry",
                   "broadening", "isotropic", "lamb_moessbauer")


def nexus_material(spec):
    if isinstance(spec, str):
        return nx.Material.Template(getattr(nx.lib.material, spec))
    if "base" in spec:
        m = nx.Material.Template(getattr(nx.lib.material, spec["base"]))
        if "abundance" in spec:
            m.abundance = spec["abundance"]
        if "density_g_cm3" in spec:
            m.density = spec["density_g_cm3"]
        if "lamb_moessbauer" in spec:
            m.lamb_moessbauer = spec["lamb_moessbauer"]
        return m
    return nx.Material(composition=spec["composition"], density=spec["density_g_cm3"],
                       isotope=getattr(nx.lib.moessbauer, spec["isotope"]),
                       abundance=spec["abundance"], lamb_moessbauer=spec.get("lamb_moessbauer"))


def nexus_site(s):
    kw = {k: s[k] for k in NEXUS_SITE_KEYS if k in s}
    for d in s.get("distributions", []):
        kw[d["parameter"] + "_dist"] = nx.lib.distribution.Gaussian(d.get("points", 31), d["fwhm"])
    return nx.Hyperfine(**kw)


def nexus_spectrum(req):
    layers = []
    for l in req["layers"]:
        m = nexus_material(l["material"])
        m.hyperfine_sites = [nexus_site(s) for s in l.get("sites", [])]
        layers.append(nx.Layer(material=m, thickness=l["thickness"]))
    exp = nx.Experiment(beam=nx.Beam(polarization=0), objects=[nx.Sample(layers=layers)],
                        isotope=getattr(nx.lib.moessbauer, req["isotope"]))
    vel = req["velocity"]
    v = np.linspace(vel["min"], vel["max"], vel["channels"])
    s = nx.MoessbauerSpectrum(experiment=exp, velocity=v)
    return np.real(np.array(s.Calculate())).flatten()


def case(name, isotope, layers, vmax=10.0, compare=None, tol=2e-5):
    # Rejilla lineal (en moss_cli, np.linspace(min, max, channels)) con paso ≤ Γ/20 para que la
    # convolución discreta de Nexus esté convergida, y 25 Γ de margen a cada lado para que su núcleo
    # truncado (±16 Γ) no se corte en los bordes
    iso = getattr(nx.lib.moessbauer, isotope)
    gamma = 299792458e3 * iso.gamma / iso.energy
    span = vmax + 25 * gamma
    points = max(4001, int(np.ceil(2 * span / (gamma / 20))) + 1)
    vel = {"min": -span, "max": span, "channels": points, "waveform": "linear"}
    req = {"command": "spectrum", "isotope": isotope, "velocity": vel,
           "source": {"fwhm": 1.0, "truncation": 1e-3}, "layers": layers}
    return {"name": name, "request": req, "compare": compare or vmax, "tolerance": tol}


def site(**kw):
    return kw


CASES = [
    # ⁵⁷Fe: línea simple, sextetes, dobletes, orientaciones y EFG girado
    case("Fe57 singlete fino", "Fe57", [{"material": "Fe", "thickness": 100, "sites": [site()]}], vmax=2),
    case("Fe57 singlete grueso", "Fe57", [{"material": "Fe", "thickness": 3000, "sites": [site()]}], vmax=2),
    case("Fe57 sextete polvo fino", "Fe57", [{"material": "Fe", "thickness": 100,
                                              "sites": [site(magnetic_field=33, isotropic=True)]}]),
    case("Fe57 sextete polvo grueso", "Fe57", [{"material": "Fe", "thickness": 5000,
                                                "sites": [site(magnetic_field=33, isotropic=True)]}]),
    case("Fe57 sextete B ⟂ haz", "Fe57", [{"material": "Fe", "thickness": 3000,
                                           "sites": [site(magnetic_field=33, magnetic_theta=90)]}]),
    case("Fe57 sextete B ∥ haz", "Fe57", [{"material": "Fe", "thickness": 3000,
                                           "sites": [site(magnetic_field=33, magnetic_theta=0)]}]),
    case("Fe57 sextete θ=50 φ=30 con IS", "Fe57", [{"material": "Fe", "thickness": 2000,
        "sites": [site(magnetic_field=20, magnetic_theta=50, magnetic_phi=30, isomer=0.3)]}]),
    case("Fe57 doblete polvo", "Fe57", [{"material": "Fe2O3", "thickness": 1000,
        "sites": [site(quadrupole=0.8, isomer=0.4, isotropic=True)]}], vmax=3),
    case("Fe57 doblete β=60", "Fe57", [{"material": "Fe2O3", "thickness": 1000,
        "sites": [site(quadrupole=0.8, quadrupole_beta=60, isomer=0.4)]}], vmax=3),
    case("Fe57 B + EFG con η y Euler", "Fe57", [{"material": "Fe", "thickness": 1500,
        "sites": [site(magnetic_field=30, magnetic_theta=70, magnetic_phi=20, quadrupole=-0.4,
                       quadrupole_alpha=30, quadrupole_beta=50, quadrupole_gamma=10, quadrupole_asymmetry=0.6)]}]),
    case("Fe57 B + EFG con η y Euler, otro", "Fe57", [{"material": "Fe", "thickness": 2500,
        "sites": [site(magnetic_field=12, magnetic_theta=35, magnetic_phi=-110, quadrupole=1.1,
                       quadrupole_alpha=-75, quadrupole_beta=120, quadrupole_gamma=40, quadrupole_asymmetry=0.3)]}]),
    case("Fe57 B + EFG polvo", "Fe57", [{"material": "Fe", "thickness": 1500,
        "sites": [site(magnetic_field=30, magnetic_theta=70, magnetic_phi=20, quadrupole=-0.4,
                       quadrupole_alpha=30, quadrupole_beta=50, quadrupole_gamma=10, quadrupole_asymmetry=0.6,
                       isotropic=True)]}]),
    case("Fe57 dos sitios con ensanchamiento", "Fe57", [{"material": "Fe2O3", "thickness": 2000,
        "sites": [site(weight=2, magnetic_field=51, isomer=0.37, quadrupole=-0.2, isotropic=True, broadening=1.5),
                  site(weight=1, quadrupole=0.7, isomer=0.35, isotropic=True)]}]),
    case("Fe57 distribución de campo", "Fe57", [{"material": "Fe", "thickness": 2000,
        "sites": [site(magnetic_field=30, isotropic=True,
                       distributions=[{"parameter": "magnetic_field", "fwhm": 4.0, "points": 31}])]}]),
    case("Fe57 distribución de QS", "Fe57", [{"material": "Fe2O3", "thickness": 1500,
        "sites": [site(quadrupole=0.9, isomer=0.3, isotropic=True,
                       distributions=[{"parameter": "quadrupole", "fwhm": 0.4, "points": 21}])]}], vmax=3),
    case("Fe57 dos capas orientadas", "Fe57", [
        {"material": "Fe2O3", "thickness": 1500, "sites": [site(magnetic_field=51, magnetic_theta=90, isomer=0.37)]},
        {"material": "Fe", "thickness": 1000, "sites": [site(magnetic_field=33, magnetic_theta=60, magnetic_phi=45)]}]),
    case("Fe57 enriquecido", "Fe57", [{"material": "Fe_enriched", "thickness": 50,
        "sites": [site(magnetic_field=33, isotropic=True)]}]),
    case("Fe57 abundancia y f cambiados", "Fe57", [{"material": {"base": "Fe2O3", "abundance": 0.5,
        "lamb_moessbauer": 0.6}, "thickness": 100, "sites": [site(quadrupole=0.5, isotropic=True)]}], vmax=3),
    case("Fe57 f propio de cada sitio", "Fe57", [{"material": {"base": "Fe", "lamb_moessbauer": None}, "thickness": 2000,
        "sites": [site(weight=1, magnetic_field=33, isotropic=True, lamb_moessbauer=0.9),
                  site(weight=1, quadrupole=0.6, isotropic=True, lamb_moessbauer=0.3)]}]),
    # Otros isótopos
    case("Sn119 doblete SnO2", "Sn119", [{"material": "SnO2", "thickness": 3000,
        "sites": [site(quadrupole=0.5, isotropic=True)]}], vmax=3),
    case("Sn119 magnético orientado", "Sn119", [{"material": "SnO2", "thickness": 3000,
        "sites": [site(magnetic_field=10, magnetic_theta=60, quadrupole=0.4, quadrupole_beta=30)]}], vmax=5),
    case("Eu151 B + EFG", "Eu151", [{"material": "Eu", "thickness": 5000,
        "sites": [site(magnetic_field=30, magnetic_theta=40, quadrupole=5, quadrupole_beta=20, isomer=-7.5)]}],
         vmax=40),
    case("Eu151 polvo", "Eu151", [{"material": "Eu", "thickness": 5000,
        "sites": [site(magnetic_field=30, quadrupole=5, isotropic=True, isomer=-7.5)]}], vmax=40),
    case("Dy161 (E1) orientado", "Dy161", [{"material": "Dy", "thickness": 3000,
        "sites": [site(magnetic_field=500, magnetic_theta=50, magnetic_phi=10, quadrupole=50)]}], vmax=800),
    case("Ir193 (M1E2) orientado", "Ir193", [{"material": "Ir", "thickness": 5000,
        "sites": [site(magnetic_field=100, magnetic_theta=50, magnetic_phi=10, quadrupole=2, quadrupole_beta=30)]}],
         vmax=10),
    case("Ir193 (M1E2) polvo", "Ir193", [{"material": "Ir", "thickness": 5000,
        "sites": [site(magnetic_field=100, quadrupole=2, isotropic=True)]}], vmax=10),
    case("Sm149 (M1E2) orientado", "Sm149", [{"material": "Sm", "thickness": 5000,
        "sites": [site(magnetic_field=300, magnetic_theta=60, quadrupole=5, quadrupole_beta=20)]}], vmax=40),
    case("Ta181 (E1) línea estrecha", "Ta181", [{"material": "Ta", "thickness": 2000,
        "sites": [site(quadrupole=0.3, isotropic=True)]}], vmax=1),
    case("Sb121 cuadrupolar", "Sb121", [{"material": "Sb", "thickness": 5000,
        "sites": [site(quadrupole=10, isomer=-8, isotropic=True)]}], vmax=30),
]


def main():
    out = []
    for c in CASES:
        c["nexus"] = [float(f"{x:.10g}") for x in nexus_spectrum(c["request"])]
        out.append(c)
        print(c["name"], f"(profundidad {1 - min(c['nexus']) / max(c['nexus']):.4f})")
    with open(os.path.join(HERE, "cases.json"), "w", encoding="utf-8") as f:
        json.dump({"_source": "Nexus " + nx.__version__ + ", reference/make_references.py", "cases": out}, f,
                  ensure_ascii=False)


if __name__ == "__main__":
    main()
