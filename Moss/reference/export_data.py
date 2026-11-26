"""Exporta de Nexus los datos que necesita el motor Moss (isótopos, materiales y secciones
eficaces electrónicas) a Moss/data/*.json.

Son datos físicos tabulados (constantes nucleares, densidades, factores atómicos del CXRO/Henke),
no código: el motor los lee y hace sus propios cálculos. Solo hace falta repetirlo para añadir
isótopos o materiales nuevos de una versión de Nexus posterior.

    ~/anaconda3/bin/python Moss/reference/export_data.py
"""
import json
import os
import subprocess
import sys

import nexus as nx

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data")
MULTIPOLARITY = {int(getattr(nx, f"Multipolarity_{k}")): k for k in ("E1", "M1", "E2", "M1E2", "M2")}
CXRO_MAX_EV = 30000.0


def isotopes():
    out = {}
    for name in dir(nx.lib.moessbauer):
        iso = getattr(nx.lib.moessbauer, name)
        if getattr(iso, "isotope", "none") in ("none", None) or not hasattr(iso, "gfactor_ground"):
            continue
        out[name] = {
            "label": iso.isotope, "element": iso.element, "mass_u": iso.mass, "energy_eV": iso.energy,
            "lifetime_s": iso.lifetime, "internal_conversion": iso.internal_conversion.value,
            "multipolarity": MULTIPOLARITY[int(iso.multipolarity)],
            "mixing_ratio_E2M1": iso.mixing_ratio_E2M1.value,
            "spin_ground": iso.spin_ground, "spin_excited": iso.spin_excited,
            "gfactor_ground": iso.gfactor_ground.value, "gfactor_excited": iso.gfactor_excited.value,
            "quadrupole_ground_barn": iso.quadrupole_ground.value,
            "quadrupole_excited_barn": iso.quadrupole_excited.value,
            "natural_abundance": iso.natural_abundance,
            "interference_term": iso.interference_term.value,
        }
    return out


def materials(isos):
    by_label = {v["label"]: k for k, v in isos.items()}
    out = {}
    for name in dir(nx.lib.material):
        m = getattr(nx.lib.material, name)
        if not isinstance(m, nx.Material):
            continue
        label = getattr(m.isotope, "isotope", "none")
        out[name] = {
            "composition": [[el, amount] for el, amount in m.composition],
            "density_g_cm3": m.density.value,
            "isotope": by_label.get(label),
            "abundance": m.abundance.value if by_label.get(label) else 0.0,
            "lamb_moessbauer": m.lamb_moessbauer.value if m.lamb_moessbauer is not None else None,
        }
    return out


def _sigma_worker(sym, energies):
    """Proceso hijo: escribe "índice valor" por cada energía. Nexus se cae (segfault) con algunas
    combinaciones de elemento y energía (p. ej. Pd a 63,9 keV): el padre las salta."""
    e = nx.Element(sym, 1.0)
    for k, energy in energies:
        b = nx.ElectronicScatteringLength(e, energy, energy <= CXRO_MAX_EV)
        print(k, repr(2.0 * 12398.419843320026e-10 / energy * b.imag), flush=True)


def _sigmas(sym, isos):
    names = list(isos)
    pending = [(k, isos[n]["energy_eV"]) for k, n in enumerate(names)]
    sigma = {}
    while pending:
        arg = json.dumps(pending)
        r = subprocess.run([sys.executable, __file__, "--worker", sym, arg], capture_output=True, text=True)
        done = {}
        for line in r.stdout.splitlines():
            k, val = line.split()
            done[int(k)] = float(val)
        for k, val in done.items():
            sigma[names[k]] = val
        pending = [p for p in pending if p[0] not in done]
        if pending and r.returncode != 0:
            sigma[names[pending[0][0]]] = None      # la que hizo caer a Nexus
            pending = pending[1:]
        elif pending:
            raise RuntimeError(f"{sym}: el proceso terminó sin calcular {pending}")
    return {n: sigma[n] for n in names}


def elements(isos, mats):
    symbols = sorted({el for m in mats.values() for el, _ in m["composition"]}
                     | {i["element"] for i in isos.values()})
    out = {}
    for sym in symbols:
        probe = nx.Material(composition=[[sym, 1.0]], density=1.0)
        # Sección eficaz de atenuación electrónica en la energía de cada isótopo: σ = 2 λ Im(b).
        # Como Nexus en sus espectros: factores del CXRO hasta 30 keV (donde acaban sus tablas) y,
        # por encima, Klein–Nishina + fotoefecto tabulado. null: Nexus no la sabe calcular.
        out[sym] = {"Z": nx.Element(sym, 1.0).atomic_number, "atomic_weight": probe.average_mole_mass,
                    "sigma_electronic_m2": _sigmas(sym, isos)}
        print(sym, end=" ", flush=True)
    print()
    # Huecos de Nexus: media geométrica de los vecinos Z − 1 y Z + 1 (la sección eficaz varía de forma
    # suave con Z lejos de los bordes de absorción), marcada en "estimated"
    by_z = {v["Z"]: v for v in out.values()}
    for sym, v in out.items():
        for iso, val in v["sigma_electronic_m2"].items():
            if val is not None:
                continue
            lo, hi = by_z.get(v["Z"] - 1), by_z.get(v["Z"] + 1)
            if lo is None or hi is None:
                # sin vecinos en la tabla: se calculan con Nexus
                lo = {"sigma_electronic_m2": {iso: _sigmas(_symbol(v["Z"] - 1), {iso: isos[iso]})[iso]}}
                hi = {"sigma_electronic_m2": {iso: _sigmas(_symbol(v["Z"] + 1), {iso: isos[iso]})[iso]}}
            a, b = lo["sigma_electronic_m2"][iso], hi["sigma_electronic_m2"][iso]
            v["sigma_electronic_m2"][iso] = (a * b) ** 0.5
            v.setdefault("estimated", []).append(iso)
    return out


SYMBOLS = ("H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr "
           "Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb "
           "Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U").split()


def _symbol(z):
    return SYMBOLS[z - 1]


def main():
    os.makedirs(DATA, exist_ok=True)
    isos = isotopes()
    mats = materials(isos)
    els = elements(isos, mats)
    note = ("Exportado de Nexus " + nx.__version__ + " con Moss/reference/export_data.py. "
            "Secciones electrónicas σ = 2λ·Im(b): factores atómicos del CXRO (Henke) hasta 30 keV; "
            "por encima, Klein–Nishina + fotoefecto tabulado.")
    for fname, data in (("isotopes.json", isos), ("materials.json", mats), ("elements.json", els)):
        with open(os.path.join(DATA, fname), "w", encoding="utf-8") as f:
            json.dump({"_source": note, "data": data}, f, indent=1, ensure_ascii=False)
        print(fname, len(data))


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "--worker":
        _sigma_worker(sys.argv[2], json.loads(sys.argv[3]))
    else:
        main()
