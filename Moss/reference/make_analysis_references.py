# Referencias del análisis de espectros experimentales: los escenarios de las pruebas de
# analisis.py de Interactive_Moss (tests/test_analisis.py), resueltos con el original (analisis.py
# y, para el refinamiento, refinar.py con Nexus). moss_validation comprueba que Moss llega a lo
# mismo.
#
#   python make_analysis_references.py [ruta de Interactive_Moss/python]
#
# Escribe analysis_cases.json. Los espectros reales (Fe221205.txt, beta-hematina-acuoso-rt.txt)
# no se guardan: si la variable MOSS_SPECTRA apunta a su carpeta, se añaden los resultados del
# original para ellos y la prueba de Moss los lee de esa carpeta.
import json
import os
import sys
import tempfile

import numpy as np

ORIGINAL = sys.argv[1] if len(sys.argv) > 1 else os.path.expanduser("~/NetBeansProjects/Interactive_Moss/python")
sys.path.insert(0, ORIGINAL)
import analisis as a  # noqa: E402

HUELLAS = [os.path.join(ORIGINAL, "HuellasMateriales.txt")]
N = 512
TMP = tempfile.mkdtemp()


def cuentas(v, componentes, total=2e6, semilla=0):
    rng = np.random.default_rng(semilla)
    absorcion = sum(a.absorcion(v, t, p) for t, p in componentes)
    return rng.poisson(total * (1 - absorcion)).astype(float)


def velocidad_transductor(vmax=6.0, no_lineal=0.12, pico=255.5):
    v, subida = a.velocidades_triangulo(N, vmax, pico)
    return v + no_lineal * ((v / vmax) ** 2 - 1), subida


ALFA_FE = ("sextete", {"is": 0.0, "qs": 0.0, "campo": 33.0, "anchura": 0.25, "profundidad": 0.08, "razon23": 2.0})
HEMATITA = ("sextete", {"is": 0.37, "qs": -0.20, "campo": 51.7, "anchura": 0.28, "profundidad": 0.05, "razon23": 2.0})


def huella(nombre):
    return next(m for m in a.leer_huellas(HUELLAS, ORIGINAL) if m["nombre"] == nombre)


def componentes_de(nombre, temperatura, anchura=0.28, profundidad=0.05):
    sitios = a.sitios_a_temperatura(huella(nombre), temperatura)
    pesos = [s["peso"] or 1.0 for s in sitios]
    return [(s["tipo"], dict(s["p"], anchura=anchura, profundidad=profundidad * w / max(pesos), razon23=2.0, razon=1.0))
            for s, w in zip(sitios, pesos)]


def espectro_nexus(capas, vmax, fwhm_campo=0.0, isotopo="Fe57"):
    import nexus as nx
    v = np.linspace(-vmax, vmax, N)
    muestra = []
    for material, sitios, espesor in capas:
        m = nx.Material.Template(getattr(nx.lib.material, material))
        m.hyperfine_sites = [nx.Hyperfine(magnetic_field=b, isotropic=True, isomer=is_, quadrupole=q, weight=w)
                             for is_, b, q, w in sitios]
        if fwhm_campo > 0:
            for h in m.hyperfine_sites:
                h.SetMagneticFieldDistribution(nx.lib.distribution.Gaussian(41, fwhm_campo))
        muestra.append(nx.Layer(material=m, thickness=espesor))
    exp = nx.Experiment(beam=nx.Beam(polarization=0), objects=[nx.Sample(layers=muestra)],
                        isotope=getattr(nx.lib.moessbauer, isotopo))
    t = np.real(np.array(nx.MoessbauerSpectrum(experiment=exp, velocity=v, id="s").Calculate())).flatten()
    return v, np.random.default_rng(1).poisson(1e6 * t / t.max()).astype(float)


def opciones(o):
    """Opciones de Moss → Opciones del original."""
    return a.Opciones(anchura_min=o.get("width_min"), pendiente=o.get("slope"),
                      referencia_is=o["is_reference"] if "is_reference" in o else 0.0,
                      escala=tuple(o.get("scale", (1.0, 1.0))),
                      elementos=a.elementos_de(o["formula"]) if "formula" in o else None,
                      temperatura=o["temperature"] if "temperature" in o else 295.0)


def resultado(m):
    _, comps = a.desempaquetar(m.x, m.tipos)
    hip = m.hipotesis[0] if m.hipotesis else None
    return {"types": [{"singlete": "singlet", "doblete": "doublet", "sextete": "sextet",
                       "doblete_dist": "doublet_dist", "sextete_dist": "sextet_dist"}[t] for t in m.tipos],
            "x": [float(x) for x in m.x], "sigma": [float(s) for s in m.sigma],
            "fractions": [float(f) for f in m.fracciones], "chi2": float(m.chi2), "bic": float(m.bic),
            "verdict": m.veredicto, "confidence": m.confianza, "discarded": m.descartados,
            "hypotheses": [{"materials": h["materiales"], "scale": h["escala"], "reference": h["referencia"],
                            "temperature": h["temperatura"], "probability": h["probabilidad"], "dof": h["gl"],
                            "verdict": h["veredicto"]} for h in m.hipotesis]}


def analizar(peticion, archivo, calibracion=None):
    o = peticion.get("options", {})
    opc = opciones(o)
    if calibracion and calibracion[0] in ("alfa_fe", "recoil"):
        opc.escala = (1.0, 1.0)
        if a.ISO.nombre == "Fe57":
            opc.referencia_is = 0.0
    v, y, s, info = a.preparar(archivo, calibracion)
    mejor, alternativas = a.descomponer(v, y, s, opc)
    salida = []
    for m in [mejor] + alternativas:
        a.incertidumbres(v, y, s, m, opc)
        a.verificar(m, a.leer_huellas(HUELLAS, ORIGINAL), opc, a.ISO.nombre)
        salida.append(resultado(m))
    extra = {}
    if info.get("metodo") == "vmax":
        extra["peak"] = info["pico"]
    return {"models": salida, "points": len(v), **extra}, (v, y, s, mejor, opc)


casos = []


def caso(nombre, v, y, opciones_=None, isotopo="Fe57", refinar=False, calibracion=None, canales=False):
    """v None: por canal (con la calibración)."""
    archivo = os.path.join(TMP, nombre + ".txt")
    np.savetxt(archivo, np.column_stack([y] if v is None else [v, y]), fmt="%.6f")
    peticion = {"isotope": isotopo, "options": opciones_ or {}}
    if v is None:
        peticion["spectrum"] = {"counts": [float(c) for c in y]}
    else:
        peticion["spectrum"] = {"velocity": [float(x) for x in v], "counts": [float(c) for c in y]}
    cal_py = None
    if calibracion is not None:
        peticion["calibration"] = calibracion
        if calibracion["type"] == "alpha_fe":
            ref = os.path.join(TMP, nombre + "_alfa.txt")
            np.savetxt(ref, np.column_stack([calibracion["counts"]]), fmt="%.6f")
            cal_py = ("alfa_fe", ref)
        else:
            cal_py = ("vmax", calibracion["vmax"], calibracion.get("peak"))
    a.usar_isotopo(a.cargar_isotopo(isotopo, ORIGINAL))
    r, (vv, yy, ss, mejor, opc) = analizar(peticion, archivo, cal_py)
    if refinar:
        import refinar as rf
        hip = mejor.hipotesis[0]
        materiales = [m for m in a.leer_huellas(HUELLAS, ORIGINAL) if m["isotopo"] == isotopo]
        ref = rf.refinar(vv, yy, ss, mejor, hip, materiales, opc)
        r["refine"] = {"fractions": [float(f) for f in ref["fracciones"]],
                       "phases": [f["nombre"] for f in ref["fases"]],
                       "chi2_reduced": float(ref["chi2_reducido"]), "chi2_fingerprint": float(ref["chi2_huella"])}
    casos.append({"name": nombre, "request": peticion, "python": r})
    print(f"{nombre}: {r['models'][0]['types']} {r['models'][0]['verdict']} "
          f"{[h['materials'] for h in r['models'][0]['hypotheses'][:1]]}")


lin10 = np.linspace(-10, 10, N)
lin4 = np.linspace(-4, 4, N)

doblete = ("doblete", {"is": 1.05, "qs": 2.6, "anchura": 0.3, "profundidad": 0.04, "razon": 1.0})
caso("doblete_incertidumbre", lin4, cuentas(lin4, [doblete], total=1e6))
caso("referencia_libre", lin10, cuentas(lin10, [("sextete", dict(HEMATITA[1], **{"is": 0.37 - 0.114}))]),
     {"is_reference": None})
caso("escala_libre", lin10 / 1.07, cuentas(lin10, [ALFA_FE, HEMATITA]), {"scale": [0.75, 1.25]})
caso("indeterminado", lin4, cuentas(lin4, [("doblete", {"is": 0.0, "qs": 0.3, "anchura": 0.25, "profundidad": 0.05,
                                                         "razon": 1.0})]), {"scale": [0.5, 2.0], "is_reference": None})
y_hem = cuentas(lin10, [HEMATITA])
caso("formula_con_oxigeno", lin10, y_hem, {"formula": "Fe2O3"})
caso("formula_sin_oxigeno", lin10, y_hem, {"formula": "Fe, Cr, Ni"})
caso("pendiente_fija", lin10, y_hem, {"slope": 0.0})
y_mag = cuentas(lin10, componentes_de("magnetita", 600.0))
caso("magnetita_600K", lin10, y_mag, {"temperature": 600.0})
caso("magnetita_600K_a_295K", lin10, y_mag, {"temperature": 295.0})
caso("magnetita_temperatura_libre", lin10, y_mag, {"temperature": None})
caso("hematita_bajo_morin", lin10, cuentas(lin10, componentes_de("hematita (bajo Morin)", 80.0)), {"temperature": 80.0})
sitios = componentes_de("magnetita", 295.0)
sitios[0][1]["profundidad"], sitios[1][1]["profundidad"] = 0.06, 0.02
caso("magnetita_imposible", lin10, cuentas(lin10, sitios))

# Calibración con α-Fe (por canal, transductor no lineal) y plegado por simetría
v, _ = velocidad_transductor(vmax=10.0)
alfa = cuentas(v, [ALFA_FE], semilla=1)
caso("calibrada_con_alfa_fe", None, cuentas(v, [HEMATITA], semilla=2),
     calibracion={"type": "alpha_fe", "counts": [float(c) for c in alfa]})
vt, _ = a.velocidades_triangulo(N, 10.0, 257.3)
caso("plegado_por_simetria", None, cuentas(vt, [HEMATITA]), calibracion={"type": "vmax", "vmax": 10.0})

# Espectros simulados con Nexus (muestras gruesas)
FE = ("Fe", [(0.0, 33.0, 0, 1)], 1500)
HEM_NX = ("Fe2O3", [(0.37, 51.7, -0.20, 1)], 3000)
DESC = ("Fe2O3", [(1.05, 0, 2.6, 1)], 2000)
for nombre, capas, vmax, ref in [("nexus_hematita", [HEM_NX], 10, False),
                                 ("nexus_magnetita", [("Fe3O4", [(0.27, 49.0, 0.0, 1), (0.67, 46.0, 0.0, 2)], 3000)], 10, True),
                                 ("nexus_alfaFe_hematita", [FE, HEM_NX], 10, True),
                                 ("nexus_acero", [("SS_enriched", [(-0.09, 0, 0, 1)], 50)], 4, False),
                                 ("nexus_desconocido", [DESC], 4, False),
                                 ("nexus_alfaFe_desconocido", [FE, DESC], 8, True)]:
    vv, yy = espectro_nexus(capas, vmax)
    caso(nombre, vv, yy, refinar=ref)
vv, yy = espectro_nexus([HEM_NX], 10, fwhm_campo=4.71)
caso("nexus_distribucion_campo", vv, yy)
vv, yy = espectro_nexus([("SnO2", [(0.0, 0, 0.55, 1)], 3000)], 4, isotopo="Sn119")
caso("nexus_SnO2", vv, yy, isotopo="Sn119", refinar=True)

# Espectros reales (opcional)
carpeta = os.environ.get("MOSS_SPECTRA")
reales = []
if carpeta:
    a.usar_isotopo(a.cargar_isotopo("Fe57", ORIGINAL))
    alfa_fe = os.path.join(carpeta, "Fe221205.txt")
    for nombre, archivo, cal, o in [
            ("real_alfa_fe", "Fe221205.txt", ("alfa_fe", alfa_fe), {}),
            ("real_alfa_fe_vmax", "Fe221205.txt", ("vmax", 4.7, None), {"scale": [0.9, 1.1], "is_reference": None}),
            ("real_beta_hematina", "beta-hematina-acuoso-rt.txt", ("alfa_fe", alfa_fe), {})]:
        r, _ = analizar({"options": o}, os.path.join(carpeta, archivo), cal)
        cal_moss = ({"type": "alpha_fe", "file": "Fe221205.txt"} if cal[0] == "alfa_fe" else {"type": "vmax", "vmax": cal[1]})
        reales.append({"name": nombre, "file": archivo, "calibration": cal_moss, "options": o, "python": r})
        print(f"{nombre}: {r['models'][0]['types']} {r['models'][0]['verdict']}")

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "analysis_cases.json"), "w") as f:
    json.dump({"_source": "make_analysis_references.py: escenarios de tests/test_analisis.py de Interactive_Moss "
                          "resueltos con analisis.py (y refinar.py con Nexus)", "cases": casos, "real": reales}, f)
