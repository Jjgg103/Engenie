# Protocolo JSON de `moss_cli`

`moss_cli` es el motor Mössbauer como ejecutable. Se comunica por JSON:

- **Modo permanente** (el que usará la interfaz en C#): el proceso se lanza una vez y lee una
  petición JSON **por línea** en stdin; responde con una línea JSON en stdout por cada petición, en
  el mismo orden. Termina con `{"command":"quit"}` o al cerrar stdin.
- **Modo archivo**: `moss_cli peticion.json` responde una petición o una lista de peticiones.

Opciones: `--data DIR` (carpeta con `isotopes.json`, `materials.json` y `elements.json`; por
defecto `$MOSS_DATA` o `data/`, `../data`, `../../data` junto al ejecutable) y `--pretty`.

## Sobre

```json
{"id": 7, "command": "spectrum", ...}
```

```json
{"id": 7, "ok": true,  "result": {...}}
{"id": 7, "ok": false, "error": "material desconocido: Fe3"}
```

`id` es opcional y se devuelve tal cual, para emparejar respuestas. El motor nunca se cae por una
petición mal formada: el error vuelve en `error`.

## Órdenes

### `version`

```json
{"command": "version"}
→ {"version": "0.1.0", "data_dir": "/…/Moss/data"}
```

### `list`

Isótopos y materiales disponibles.

```json
{"command": "list"}
→ {"isotopes": {"Fe57": {"energy_eV": 14412.497, "spin_ground": 0.5, "spin_excited": 1.5,
                         "gamma_mm_s": 0.0970, "multipolarity": "M1", "natural_abundance": 0.02119, ...}, ...},
   "materials": {"Fe2O3": {"composition": [["Fe", 2], ["O", 3]], "density_g_cm3": 5.25,
                           "isotope": "Fe57", "abundance": 0.02, "lamb_moessbauer": 0.793,
                           "room_site": {"fingerprint": "hematita", "temperature": 295, "type": "sextet",
                                         "isomer": 0.38, "quadrupole": -0.21, "magnetic_field": 51.4,
                                         "sites": 1}}, ...}}
```

`room_site` (solo si el material tiene huella en `data/fingerprints.txt`): el primer sitio de la huella
que vale a 295 K (la más cercana a 295 K si hay varias). Se busca por el nombre, sin `_enriched` y
por los nombres de Nexus de la misma fase (`hematite` → Fe2O3, `magnetite` → Fe3O4, `permalloy` →
Py, `stainless_steel` y `SS` → SS_enriched). `quadrupole` es el QS de un doblete o el 2ε de un
sextete (0 en un singlete); `sites`, cuántos sitios tiene la huella. La interfaz inicia con él IS y
QS al elegir el material.

### `spectrum`

Espectro de transmisión de una muestra de una o varias capas.

```json
{
  "command": "spectrum",
  "isotope": "Fe57",
  "velocity": {"min": -10, "max": 10, "channels": 512, "waveform": "triangular", "subsamples": 16},
  "source": {"fwhm": 1.0, "truncation": 0.0},
  "per_layer": false,
  "layers": [
    {
      "material": "Fe2O3",
      "thickness": 3000,
      "sites": [
        {"weight": 1, "isomer": 0.37, "magnetic_field": 51, "quadrupole": -0.2, "isotropic": true},
        {"weight": 0.5, "isomer": 0.35, "quadrupole": 0.7, "isotropic": true, "broadening": 1.4,
         "distributions": [{"parameter": "quadrupole", "fwhm": 0.3, "points": 21}]}
      ]
    }
  ]
}
```

| Campo | Significado |
|-------|-------------|
| `isotope` | Isótopo Mössbauer (ver `list`). Si falta, el del primer material que tenga uno. |
| `velocity` | Lista de velocidades `[v1, v2, …]` (mm/s) o un barrido `{min, max, channels, waveform}`. Formas de onda: `linear` (una velocidad por canal), `triangular` y `sinusoidal` (la fuente se mueve durante el canal: `subsamples` velocidades por canal; el resultado se pliega) y `square` (velocidad constante por paso). |
| `source.fwhm` | Anchura de la línea de la fuente en unidades de Γ (1 = natural). |
| `source.truncation` | 0 = lorentziana completa (por defecto). Nexus la corta en 10⁻³ del máximo y la renormaliza, lo que hace las líneas ~2 % más profundas; `1e-3` reproduce Nexus. |
| `per_layer` | Si es `true`, devuelve también el espectro de cada capa sola (solapamiento de fases). |
| `per_site` | Si es `true`, devuelve también la curva de cada sitio solo (las componentes del editor): el sitio en su capa con la parte del espesor que le toca por su peso, normalizada a 1 fuera de resonancia. |
| `constraints` | Restricciones entre parámetros (ver abajo). |
| `target_area` | Área de absorción pedida (mm/s, > 0). El espesor de todas las capas se multiplica por un mismo factor para que el área ∫(1 − I/I∞) dv del espectro devuelto (en su intervalo de velocidad) sea esta; la respuesta trae el factor en `thickness_scale`. El área crece con el espesor (lineal en una muestra delgada, más despacio con la saturación): secante en escala logarítmica con la solución acotada, hasta 10⁻⁹ relativo; unos 6 espectros. No puede pasar de la anchura del intervalo: un área que no se alcanza, o que haría la muestra opaca, es un error. |
| `layers[].material` | Nombre de la biblioteca, `{"base": "Fe2O3", "abundance": 0.95, "lamb_moessbauer": 0.7, "density_g_cm3": …}` para cambiar campos de uno de la biblioteca, o un material nuevo `{"composition": [["Fe",2],["O",3]], "density_g_cm3": 5.25, "isotope": "Fe57", "abundance": 0.02, "lamb_moessbauer": 0.79}`. |
| `layers[].thickness` | Espesor (nm). Las capas se atraviesan en el orden de la lista. `layers` puede estar vacía: una muestra sin capas transmite 1 (solo queda la línea base). |

**Sitio hiperfino** (mismos nombres que Nexus; ángulos en grados):

| Campo | Por defecto | Significado |
|-------|-------------|-------------|
| `weight` | 1 | Peso relativo del sitio en la capa (se normalizan). |
| `isomer` | 0 | Desplazamiento isomérico (mm/s). |
| `magnetic_field`, `magnetic_theta`, `magnetic_phi` | 0 | Campo hiperfino (T); θ desde el haz k, φ desde σ en el plano σ–π. |
| `quadrupole` | 0 | QS = eQV_zz/2 (mm/s), con signo, del estado desdoblado (si lo están los dos, el excitado; el fundamental va escalado por Q_g/Q_e). En un doblete de polvo QS y −QS dan el mismo espectro; con campo (2ε) o textura, no. |
| `quadrupole_alpha`, `_beta`, `_gamma` | 0 | Ángulos de Euler ZYZ del EFG respecto a (σ, π, k). |
| `quadrupole_asymmetry` | 0 | η. |
| `broadening` | 1 | Anchura lorentziana de las líneas en unidades de la anchura natural Γ₀ = ħ/τ (ħ CODATA, sin unidades naturales; ⁵⁷Fe: 4,66 neV = 0,0970 mm/s); conserva el área. Lo físico es ≥ 1; el ajuste no baja de 1. La fuente añade otra Γ₀ (`source.fwhm`). |
| `broadening_ratio` | 1 | Razón de ensanchamientos r (> 0). Cada línea k lleva el factor w = 1 + (r − 1)(e_k − e_min)/(e_max − e_min) en su anchura. Con campo, e_k = \|x_k − IS\|: interiores (3-4) b·Γ₀, exteriores (1-6) r·b·Γ₀. Sin campo, e_k = x_k − IS con signo: la línea de menor velocidad b·Γ₀ y la de mayor r·b·Γ₀. Conserva el área de cada línea. |
| `line_widths` | [] | Factor de anchura por nivel de líneas (> 0), que multiplica `broadening` (y `broadening_ratio`); conserva el área de cada línea. Un **nivel** son las líneas que caen en la misma posición (±10⁻⁶ mm/s); las de peso despreciable (< 10⁻⁶ de la mayor, como las Δm = ±2 que deja la mezcla M1/E2 del ⁵⁷Fe) no forman nivel y toman el factor de la línea con peso más cercana. Con campo, los niveles son pares contados desde fuera: en el sextete `[Γ₁₆, Γ₂₅, Γ₃₄]` (relativos). Sin campo, las posiciones en orden de velocidad: en el doblete `[Γ−, Γ+]`. Con un solo valor, todas las líneas. Si hay más o menos niveles que valores, se interpolan linealmente de fuera adentro (o de menor a mayor velocidad): con θ = 0 faltan las líneas 2-5 y los pares 1-6 y 3-4 toman el primer y el último valor. |
| `line_areas` | [] | Factor de área por nivel (≥ 0, no todos 0), con los mismos niveles que `line_widths`. Se renormalizan para que el área total del sitio no cambie: solo la reparten entre las líneas. En el sextete de un núcleo 1/2 → 3/2, A1/A3 = R en una muestra delgada con `[R/3, 1, 1]`. |
| `isotropic` | false | Polvo: orientaciones al azar en 3D (campo y EFG fijos entre sí). |
| `lamb_moessbauer` | — | f propio del sitio; si falta, el del material. |
| `distributions` | [] | `[{"parameter": "magnetic_field", "type": "gaussian", "fwhm": 4, "points": 31}]` (gaussiana como la de Nexus: puntos en ±3σ) o `{"parameter": …, "type": "discrete", "delta": […], "weight": […]}`. Varias distribuciones se combinan (producto). |
| `distributions[].couplings` | {} | Acoplamientos (δ₁, ε₁ del Mod Simple): `{"isomer": δ₁, "quadrupole": ε₁}`. En cada punto de la distribución, el parámetro acoplado se desplaza `factor`·(desplazamiento del distribuido): IS = IS medio + δ₁·(QS − QS medio) en un doblete con QS distribuido (δ₁ adimensional), o + δ₁·(B − B medio) con el campo distribuido (mm/s por T); ε₁ acopla igual el cuadrupolar al campo. Con factor 0 el espectro es idéntico al de sin acoplamiento. |

**Restricciones** (`constraints`, el «ligar» del Mod Simple): el parámetro de `path` vale
`factor`·(el de `reference`) + `offset`. Se aplican antes de calcular y en cada paso de un ajuste,
así que una referencia libre arrastra a su ligado.

```json
"constraints": [
  {"path": "/layers/0/sites/1/broadening", "reference": "/layers/0/sites/0/broadening"},
  {"path": "/layers/0/sites/1/isomer", "reference": "/layers/0/sites/0/isomer", "factor": 1, "offset": 0.15}
]
```

Cada parámetro tiene como mucho una regla. Un parámetro restringido no puede ser referencia de
otro, de modo que no hay cadenas ni ciclos, y tampoco se puede dejar libre en un ajuste.

**Respuesta**:

```json
{"isotope": "Fe57",
 "velocity": [...], "intensity": [...],          // espectro (plegado si la onda se pliega)
 "channels": {"velocity": [...], "intensity": [...]},   // solo triangular/sinusoidal: sin plegar
 "layer_info": [{"effective_thickness": 1.06, "electronic_thickness": 0.149, "lines": 6}],
 "area": 0.52,                                   // ∫(1 − I/I∞) dv (mm/s), con I∞ = e^(−Σ electronic_thickness)
 "thickness_scale": 3.71,                        // solo con target_area: factor aplicado a los espesores
 "layers": [{"velocity": [...], "intensity": [...]}, ...]}   // solo con per_layer
```

La intensidad es la transmitida relativa al haz incidente: incluye la atenuación electrónica
e^(−μd), así que fuera de resonancia vale e^(−electronic_thickness) y no 1.

### `temperature_scan`

Mössbauer 3D: el espectro I(v, T) de una muestra cuya física cambia con la temperatura. Es la
física de los controles físicos de la interfaz, aplicada en el motor a cada temperatura:

- f(T) de Lamb–Mössbauer en el modelo de Debye (sustituye a `lamb_moessbauer`);
- IS(T) = IS del sitio + δ_SOD(T) − δ_SOD(T_ref) (Doppler de segundo orden; el `isomer` del sitio
  es el de `reference_temperature`);
- campo interno B(T) = B(0 K)·M(T)/M(0) con la imanación de campo medio (Brillouin), 0 desde la
  temperatura de orden;
- campo externo: ferro/ferrimagnético |B_int − B_ext|, antiferromagnético ordenado
  √(B_int² + B_ext²) (spin-flop), sin orden B_ext. Si el campo externo orienta la muestra (B_ext > 0
  y no es un antiferromagnético ordenado), el sitio deja de ser polvo y θ es `external_theta`.

Todo lo demás es una petición `spectrum` (velocidad, fuente, capas, sitios, distribuciones,
restricciones). Las temperaturas se calculan en paralelo. No admite `target_area`: el espesor es
el mismo a todas las temperaturas (se puede obtener antes con un `spectrum` y su `thickness_scale`).

```json
{"command": "temperature_scan",
 "temperature": {"min": 4, "max": 1000, "steps": 100},      // o una lista [4, 77, 300]
 "reference_temperature": 300, "external_field": 0, "external_theta": 0,
 "velocity": {"min": -12, "max": 12, "channels": 512},
 "layers": [{"material": "Fe2O3", "thickness": 3000,
             "sites": [{"isomer": 0.37, "quadrupole": -0.2, "isotropic": true,
                        "thermal": {"debye": 431.6}}]}]}
```

| Campo | Por defecto | Significado |
|-------|-------------|-------------|
| `temperature` | — | Lista de temperaturas (K, ≥ 0) o `{min, max, steps}` con los extremos incluidos (1–2000). |
| `reference_temperature` | 300 | Temperatura a la que se refiere el `isomer` de los sitios (K). |
| `external_field`, `external_theta` | 0 | Campo externo (T) y su ángulo con el haz (°). |
| `threads` | núcleos | Hilos del cálculo. |
| `sites[].thermal` | {} | Física térmica del sitio. Lo que falte sale de `data/material_physics.json` con el material de la capa (su nombre o su `base`). |
| `thermal.debye` | del material | Temperatura de Debye (K). Sin ella, f e IS no cambian con T. |
| `thermal.spin`, `order_temperature`, `field_0K`, `order` | del material | Espín del ion magnético (número o "5/2"), temperatura de orden (K), campo hiperfino a 0 K (T) y `"F"` (ferro/ferri) o `"AF"`. Con los tres primeros > 0 el campo sigue a Brillouin; si no, el `magnetic_field` del sitio es fijo (más el externo). |
| `thermal.oriented_beta` | el del sitio | β del EFG (°) cuando el campo externo orienta la muestra. |

Las distribuciones no cambian con T (una de `magnetic_field` mantiene su anchura) y las
restricciones se aplican después de la física térmica.

**Respuesta**:

```json
{"isotope": "Fe57", "temperature": [...], "reference_temperature": 300,
 "velocity": [...],                         // la misma para todas las temperaturas (plegada)
 "intensity": [[...], ...],                 // una fila por temperatura
 "baseline": 0.862,                         // transmisión fuera de resonancia, e^(−Σ electronic_thickness)
 "area": [...], "depth": [...],             // ∫(1 − I/baseline) dv (mm/s) y máximo de 1 − I/baseline
 "sites": [[{"debye": 431.6, "spin": 2.5, "order_temperature": 956, "field_0K": 54.2, "order": "AF",
             "lamb_moessbauer": [...], "isomer": [...], "internal_field": [...],
             "magnetic_field": [...], "oriented": [...]}]]}   // por capa y sitio, una entrada por T
```

`lamb_moessbauer` falta si el sitio no tiene temperatura de Debye. 100 temperaturas de 512 canales
(triangular) tardan 0,1 s con la hematita y 0,2 s con la magnetita (dos sitios, uno con
distribución de campo) en 12 hilos.

### `fit`

Ajuste por mínimos cuadrados (Levenberg–Marquardt) de un espectro medido. El modelo es una
petición de `spectrum` y los parámetros libres se señalan con **rutas JSON** (RFC 6901) dentro de
ella.

```json
{
  "command": "fit",
  "model": {"isotope": "Fe57", "velocity": {"min": -10, "max": 10, "channels": 512},
            "layers": [{"material": "Fe", "thickness": 1500,
                        "sites": [{"magnetic_field": 31, "isomer": 0.05, "isotropic": true}]}]},
  "data": {"counts": [998213, 1001544, ...]},
  "parameters": [
    {"path": "/layers/0/sites/0/magnetic_field", "name": "B", "min": 0, "max": 60},
    {"path": "/layers/0/sites/0/isomer"},
    {"path": "/layers/0/sites/0/broadening", "value": 1.2},
    {"path": "/layers/0/thickness"}
  ],
  "baseline": {"fit": true, "slope": 0, "fit_slope": false, "curvature": 0, "fit_curvature": false,
               "background": 0, "fit_background": false},
  "options": {"max_iterations": 200, "tolerance": 1e-4, "errors": "scaled", "threads": 0}
}
```

**Modelo de las cuentas**: N(v) = B·(1 + s·v + c·v²)·[(1 − β)·I(v)/e^(−μd) + β], donde I es la
intensidad de `spectrum` y e^(−μd) su valor fuera de resonancia. Así B son las cuentas fuera de
resonancia aunque se ajuste el espesor. β (`background`, entre 0 y 0,99) es la fracción de cuentas
no resonantes, el `background` de Nexus. B se ajusta siempre, salvo con `baseline.fit: false`. Si falta
`baseline.counts`, su valor inicial se estima por mínimos cuadrados con el modelo de partida.

| Campo | Significado |
|-------|-------------|
| `data.counts` | Cuentas por punto: tantas como el espectro del modelo (plegado) o, con onda triangular o sinusoidal, tantas como canales sin plegar (se detecta por la longitud). |
| `data.sigma` | Incertidumbres. Si faltan, Poisson: √max(N, 1). |
| `parameters[].path` | Ruta al número que se ajusta: `/layers/0/thickness`, `/layers/0/sites/1/quadrupole`, `/layers/0/sites/0/distributions/0/fwhm`, `/source/fwhm`, `/layers/0/material/abundance`. Para ajustar un campo del material, escríbalo como `{"base": "Fe", …}`, no como cadena. Un campo que falta en un sitio toma su valor por defecto. |
| `parameters[].value` | Valor inicial (si no, el que hay en el modelo). |
| `parameters[].min`, `max` | Límites. Si faltan, los físicos: `weight`, `thickness`, `density_g_cm3` ≥ 0; `quadrupole_asymmetry`, `lamb_moessbauer`, `abundance` en [0, 1]; `broadening` ≥ 1 Γ₀ (la anchura natural), `broadening_ratio` en [0,2, 5], `source.fwhm` ≥ 0,5 Γ₀; la `fwhm` de una distribución ≥ 0. `null` = sin límite. |
| `parameters[].step` | Paso de la derivada numérica (por defecto 10⁻³ de max(\|valor\|, escala típica)). |
| `parameters[].name` | Nombre en la respuesta (por defecto la ruta). |
| `options.tolerance` | Se para cuando la distancia estimada al mínimo EDM = ½ gᵀA⁻¹g baja de este valor, en unidades de χ² (10⁻⁴: los parámetros quedan a ~0,01σ del óptimo). |
| `options.errors` | `scaled` (por defecto): errores multiplicados por √χ²_ν. `absolute`: los de las σ de los datos. |
| `options.threads` | Hilos para el jacobiano (0 = todos los núcleos). |
| `options.ftol`, `xtol` | Criterios de `scipy.optimize.least_squares` (0 por defecto: sin ellos). Paran cuando un paso bueno baja χ² menos de `ftol`·χ² o mueve los parámetros menos de `xtol`·(\|p\| + `xtol`). |
| `options.stall` | Para si diez pasos seguidos bajan χ² menos que esto en total (0,01 por defecto). Evita que el ajuste se arrastre por un valle curvo y casi degenerado, como el de espesor y fondo, donde ya no cambia nada estadísticamente. |

**Respuesta**:

```json
{"converged": true, "reason": "EDM < tolerancia", "iterations": 8, "evaluations": 104,
 "chi2": 486.9, "dof": 507, "chi2_reduced": 0.960, "edm": 2.7e-8, "errors": "scaled",
 "parameters": [{"name": "B", "path": "/layers/0/sites/0/magnetic_field", "value": 33.001,
                 "error": 0.004, "start": 31, "min": 0, "max": 60, "at_limit": false}, ...,
                {"name": "baseline.counts", "value": 1000050, "error": 53, ...}],
 "covariance": [[...]], "correlation": [[...]],       // en el orden de "parameters"
 "model": {...},                                      // la petición de spectrum con los valores ajustados
 "baseline": {"counts": 1000050, "slope": 0, "curvature": 0},
 "spectrum": {"velocity": [...], "counts": [...], "sigma": [...], "fit": [...],
              "residuals": [...], "unfolded": false},  // residuos (N − ajuste)/σ
 "warnings": []}
```

Si el modelo tiene `constraints`, la respuesta trae también `"constrained": [{"path", "reference",
"value", "error"}]`. El error es |factor| por el de la referencia si esta se ajustó, y `null` si no.

Un parámetro que queda en un límite hacia el que empuja el gradiente se congela y sale con
`"error": null` y `"at_limit": true`. Si unos parámetros son redundantes (por ejemplo, el peso del
único sitio de una capa), se avisa en `warnings` y su error no es fiable.

### Análisis de espectros experimentales

Es el port de `analisis.py` y `refinar.py` de Interactive_Moss (el botón «Verificar»). Funciona con
isótopos de transición 1/2 → 3/2 (⁵⁷Fe, ¹¹⁹Sn…). El refinamiento usa el motor propio en lugar de
Nexus.

**Espectro y calibración** (comunes a las cuatro órdenes):

| Campo | Significado |
|-------|-------------|
| `spectrum` | `{"file": ruta}`: una columna son cuentas por canal; dos, velocidad y cuentas. También `{"counts": […]}` por canal, o `{"velocity": […], "counts": […]}`. |
| `calibration` | Solo para espectros por canal. `{"type": "alpha_fe", "file"\|"counts"}`: espectro de α-Fe por canal del mismo transductor, que fija la escala y, con ⁵⁷Fe, la referencia del IS. `{"type": "recoil", "file"\|"lines": [[a, b], [a, b]]}`: archivo `.cal` de Recoil (sin su spline). `{"type": "vmax", "vmax": 10, "peak": null}`: velocidad máxima; sin `peak` se busca el punto de plegado por simetría. |
| `isotope` | `Fe57` por defecto. |
| `options` | Datos experimentales; `null` = libre (se ajusta con la biblioteca): `width_min` (mm/s), `slope` (pendiente fija de la línea base), `is_reference` (0 por defecto; `null` = libre), `scale` (`[k_min, k_max]`, velocidad real = k·medida), `formula` (elementos de la muestra: descarta materiales con otros), `temperature` (295 K por defecto; `null` = libre). |
| `fingerprints` | `{"library": true, "files": [rutas], "text": "…"}`: la biblioteca `data/fingerprints.txt` (el `HuellasMateriales.txt` del original) y las huellas del usuario, en el mismo formato. |

#### `prepare`

Lee, calibra y pliega. Devuelve `{"velocity", "counts", "sigma", "calibration"}`. Las σ son de
Poisson si los datos son cuentas, o el ruido de las diferencias entre puntos vecinos si es
transmisión normalizada.

#### `analyze`

Descompone el espectro en singletes, dobletes y sextetes, con o sin distribución gaussiana del QS o
del campo. Usa una búsqueda en haz con BIC y lorentzianas de absorbente delgado. Después compara
los componentes con las huellas (prueba χ², con k, δ y T libres si no se conocen).

```json
{"verdict": "si", "confidence": "alta", "isotope": "Fe57", "points": 512, "materials": 8,
 "discarded_formula": 0, "outer_line": 0.161, "calibration": {"method": "velocity"},
 "options": {...}, "slope": 0.0, "warnings": [],
 "prepared": {"velocity": [...], "counts": [...], "sigma": [...]},
 "models": [{"index": 1, "bic_delta": 0, "chi2_reduced": 0.99, "verdict": "si", "confidence": "alta",
             "baseline": {"value", "error"}, "slope": {...},
             "components": [{"type": "sextet", "isomer": {"value": 0.37, "error": 0.001},
                             "quadrupole": {...}, "magnetic_field": {...}, "width": {...},
                             "depth": {...}, "ratio23": {...}, "fraction": {...}}],
             "hypotheses": [{"verdict", "confidence", "probability", "dof", "chi2",
                             "scale": {"value", "error"}, "reference": {...}, "temperature",
                             "materials": ["hematita"], "explained": 1,
                             "assignment": [{"component": 0, "material": "hematita", "site": 1,
                                             "moss_material": "Fe2O3", "probability": 0.8}]}],
             "curves": {"data": [...], "fit": [...], "components": [[...]]},
             "types": [...], "x": [...], "sigma": [...], "fractions": [...], ...}]}
```

`models[0]` es la mejor descomposición. Las siguientes (como mucho dos) son alternativas con un BIC
a menos de 10, entre las que los datos no permiten decidir. Los veredictos son:
- `si`: explica todos los componentes con más del 3 % del área;
- `parcial`: explica algunos;
- `indeterminado`: es compatible, pero no hay grados de libertad para confirmarlo;
- `no`: nada encaja.

En un doblete, QS siempre es ≥ 0 y `ratio` es la profundidad de la línea derecha respecto a la
izquierda. Las curvas están normalizadas por la línea base.

#### `refine`

Ajusta un candidato (`model`, desde 1, y `hypothesis`, desde 1; 0 = ninguno) con el modelo completo:
una capa por material y otra por cada componente sin identificar. Tiene en cuenta la saturación y
el factor de Lamb-Mössbauer, la textura como orientación fija, y deja libres la escala y el fondo.
Para no repetir el análisis, `"analysis"` puede llevar la respuesta de `analyze`.

```json
{"materials": ["alfa-Fe", "hematita"], "scale": 1, "reference": 0, "temperature": 295,
 "chi2": 453.2, "chi2_reduced": 0.889, "chi2_fingerprint": 0.69, "parameters_count": 12,
 "bic": 528.8, "converged": true,
 "phases": [{"name": "alfa-Fe", "moss_material": "Fe", "fraction": {"value": 0.516, "error": 0.0025},
             "thickness": {...}, "reliable": true, "lamb_moessbauer": 0.80,
             "sites": [{"component": 1, "type": "sextet", "isomer": {...}, "quadrupole": {...},
                        "magnetic_field": {...}, "broadening": {...}, "weight": 1,
                        "path": "/layers/0/sites/0"}],
             "curve": [...]}],
 "model": {...}, "data": {"counts", "sigma"}, "baseline": {...}, "fit": {...}, "fit_details": {...}}
```

`fraction` es la parte del elemento resonante (Fe, Sn…) que hay en cada fase. Es fiable
(`reliable`) cuando la composición del material es la real. `chi2_fingerprint` es el χ² entre los
parámetros refinados y las huellas, y entra en el BIC para comparar candidatos.

#### `compare`

Refina los `candidates` (3 por defecto) más probables de `model`. Los ordena primero por cuántos
componentes explican y después por BIC, y añade a cada uno `probability`, que es exp(−ΔBIC/2)
normalizada, y `bic_delta`.

#### `identify`

El camino inverso de `analyze`: el usuario da las componentes y el motor busca el material
(«Identificar» de «Libertad total»). No lleva `spectrum` ni `calibration`; sí `isotope`, `options`
(`temperature`, `is_reference`, `formula`…) y `fingerprints`, como `analyze`.

```json
{"command": "identify", "isotope": "Fe57", "options": {"is_reference": 0},
 "components": [
   {"type": "sextet", "isomer": {"value": 0.0, "error": 0.002}, "quadrupole": 0.0,
    "magnetic_field": {"value": 33.0, "error": 0.06}, "width": 0.25, "fraction": 0.4},
   {"type": "doublet", "isomer": 0.35, "quadrupole": -0.7, "width": 0.3, "fraction": 0.6}]}
```

| Campo | Significado |
|-------|-------------|
| `type` | `singlet`, `doublet`, `sextet`, `doublet_dist`, `sextet_dist`. |
| `isomer`, `quadrupole`, `magnetic_field` | Número o `{"value", "error"}`. En un sextete `quadrupole` es 2ε. En un doblete se toma \|QS\|. Errores mínimos (si faltan o son menores): 0,02 mm/s en IS, 0,03 en QS, 0,3 T en B. |
| `sigma_quadrupole`, `sigma_field` | σ de las distribuciones (mínimos 0,02 mm/s y 0,3 T). |
| `width` | FWHM observada (mm/s): (ensanchamiento + 1)·Γ₀ con la fuente. |
| `fraction` | Fracción de área; se normalizan. Error 10 % + 0,01 si falta. |

Construye el modelo de la descomposición con esas componentes y llama a la misma verificación que
`analyze`. Devuelve `verdict` (`si`, `parcial` o `no`), `confidence`, `isotope`, `materials`,
`discarded_formula`, `fractions` y `hypotheses` (como en `analyze`).

#### `session_load`

Lleva los mismos campos que `refine`. Refina el candidato y abre con él una sesión del editor
(el «cargar» del original). Devuelve el estado de la sesión y `refinement`.

### Sesión del editor de componentes (`session_*`)

Es el equivalente al editor de Interactive_Moss (`editor.py`). El motor guarda entre peticiones el
modelo, los datos, la línea base y las restricciones, y al mover un control solo se envía lo que
cambia: unos 30 ms por petición con dos sitios. Todas las órdenes llevan `"session": id`, salvo
`session_open`.

Cada orden que cambia el estado es atómica: si el modelo resultante no se puede calcular, la
respuesta trae el error y la sesión se queda como estaba.

| Orden | Campos | Qué hace |
|-------|--------|----------|
| `session_open` | `model` (puede tener `layers: []`), `data` (opcional: `counts`, `sigma`), `baseline` (opcional: `counts`, `slope`, `curvature`) | Abre una sesión. Sin `baseline.counts`, se estima por mínimos cuadrados. |
| `session_state` | — | Devuelve el estado. |
| `session_set` | `values: {ruta: valor, …}`, `model` (lo sustituye entero; mantiene las restricciones si el nuevo no trae), `baseline` | Mueve controles. Un parámetro restringido no se puede fijar. |
| `session_constrain` | `constraints` | Sustituye las restricciones (lista vacía: ninguna). |
| `session_fit` | `parameters`, `baseline` (`fit`, `fit_slope`, `fit_curvature`), `options` (como en `fit`) | Ajusta desde el estado y guarda el resultado. La respuesta trae además `fit` con `converged`, `parameters` (con errores), `constrained`, `correlation`, `warnings`… |
| `session_add` | `layer` (una capa nueva) o `layer_index` + `site` | Añade una fase o una componente; `added` es su ruta. |
| `session_remove` | `layer_index`, `site_index` (opcional) | Quita un sitio o una capa (también la última: el modelo queda sin capas). Desaparecen las restricciones que los usaban y las de los posteriores se renumeran. |
| `session_restore` | — | Vuelve al modelo y a la línea base de la apertura, con las restricciones actuales que sigan valiendo. |
| `session_close` | — | Cierra la sesión. |

**Estado** (respuesta de todas, salvo `session_close`):

```json
{"session": 1,
 "model": {...},                 // con los valores restringidos ya calculados
 "constraints": [...], "baseline": {"counts": 1000050, "slope": 0, "curvature": 0},
 "layer_info": [...],
 "spectrum": {"velocity": [...], "intensity": [...],      // modelo, 1 fuera de resonancia
              "sites": [[[...], [...]]],                  // sites[capa][sitio]: cada componente sola
              "unfolded": false,
              "counts": [...], "data": [...],             // datos en cuentas y en la escala de intensity
              "fit": [...], "residuals": [...]},          // solo con datos
 "chi2": 507.3, "dof": 510, "chi2_reduced": 0.995}       // dof: datos − parámetros del último ajuste
```

## Uso desde C#

La forma recomendada es la biblioteca compartida `libmossengine` (`mossengine.dll` en Windows) con
el binding `sim/Moss.Interop`. Es el mismo JSON que `moss_cli`, pero en el mismo proceso y sin
copiar los datos por una tubería. El proyecto compila el motor con CMake y copia la biblioteca
nativa y `data/` junto al ejecutable.

```csharp
using Moss.Interop;
using System.Text.Json.Nodes;

using var moss = new MossEngine();                       // datos: data/ junto a la biblioteca
JsonNode r = moss.Request(new JsonObject {               // el "result"; MossException si "ok" es false
    ["command"] = "spectrum",
    ["velocity"] = new JsonObject { ["min"] = -10, ["max"] = 10, ["channels"] = 512 },
    ["layers"] = new JsonArray(new JsonObject { ["material"] = "Fe", ["thickness"] = 1500,
        ["sites"] = new JsonArray(new JsonObject { ["magnetic_field"] = 33, ["isotropic"] = true }) }) });
JsonNode a = await moss.RequestAsync(analyzeRequest);    // para no bloquear la interfaz
```

`sim/Moss.Interop.Check` recorre lo que hará la interfaz (simular, verificar, `session_load`,
`session_set`, `session_fit`) y sirve de ejemplo: `dotnet run --project sim/Moss.Interop.Check`.

API C (`engine/include/moss/moss_api.h`): `moss_create(data_dir)`, `moss_request(engine, json)`
(la respuesta hay que liberarla con `moss_free`), `moss_destroy`, `moss_version`, `moss_data_dir` y
`moss_last_error`. Un motor se puede usar desde varios hilos a la vez.

También se puede lanzar `moss_cli` como proceso permanente:

```csharp
var psi = new ProcessStartInfo("moss_cli") {
    RedirectStandardInput = true, RedirectStandardOutput = true, UseShellExecute = false,
    StandardOutputEncoding = Encoding.UTF8 };
using var p = Process.Start(psi)!;
p.StandardInput.WriteLine(JsonSerializer.Serialize(peticion));   // una línea
string respuesta = p.StandardOutput.ReadLine()!;                 // una línea
```
