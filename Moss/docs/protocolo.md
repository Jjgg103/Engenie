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
                           "isotope": "Fe57", "abundance": 0.02, "lamb_moessbauer": 0.793}, ...}}
```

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
| `layers[].material` | Nombre de la biblioteca, `{"base": "Fe2O3", "abundance": 0.95, "lamb_moessbauer": 0.7, "density_g_cm3": …}` para cambiar campos de uno de la biblioteca, o un material nuevo `{"composition": [["Fe",2],["O",3]], "density_g_cm3": 5.25, "isotope": "Fe57", "abundance": 0.02, "lamb_moessbauer": 0.79}`. |
| `layers[].thickness` | Espesor (nm). Las capas se atraviesan en el orden de la lista. |

**Sitio hiperfino** (mismos nombres que Nexus; ángulos en grados):

| Campo | Por defecto | Significado |
|-------|-------------|-------------|
| `weight` | 1 | Peso relativo del sitio en la capa (se normalizan). |
| `isomer` | 0 | Desplazamiento isomérico (mm/s). |
| `magnetic_field`, `magnetic_theta`, `magnetic_phi` | 0 | Campo hiperfino (T); θ desde el haz k, φ desde σ en el plano σ–π. |
| `quadrupole` | 0 | QS = eQV_zz/2 (mm/s) del estado desdoblado (si lo están los dos, el excitado; el fundamental va escalado por Q_g/Q_e). |
| `quadrupole_alpha`, `_beta`, `_gamma` | 0 | Ángulos de Euler ZYZ del EFG respecto a (σ, π, k). |
| `quadrupole_asymmetry` | 0 | η. |
| `broadening` | 1 | Anchura lorentziana de las líneas en unidades de Γ; conserva el área. |
| `isotropic` | false | Polvo: orientaciones al azar en 3D (campo y EFG fijos entre sí). |
| `lamb_moessbauer` | — | f propio del sitio; si falta, el del material. |
| `distributions` | [] | `[{"parameter": "magnetic_field", "type": "gaussian", "fwhm": 4, "points": 31}]` (gaussiana como la de Nexus: puntos en ±3σ) o `{"parameter": …, "type": "discrete", "delta": […], "weight": […]}`. Varias distribuciones se combinan (producto). |

**Respuesta**:

```json
{"isotope": "Fe57",
 "velocity": [...], "intensity": [...],          // espectro (plegado si la onda se pliega)
 "channels": {"velocity": [...], "intensity": [...]},   // solo triangular/sinusoidal: sin plegar
 "layer_info": [{"effective_thickness": 1.06, "electronic_thickness": 0.149, "lines": 6}],
 "layers": [{"velocity": [...], "intensity": [...]}, ...]}   // solo con per_layer
```

La intensidad es la transmitida relativa al haz incidente: incluye la atenuación electrónica
e^(−μd), así que fuera de resonancia vale e^(−electronic_thickness) y no 1.

## Uso desde C#

```csharp
var psi = new ProcessStartInfo("moss_cli") {
    RedirectStandardInput = true, RedirectStandardOutput = true, UseShellExecute = false,
    StandardOutputEncoding = Encoding.UTF8 };
using var p = Process.Start(psi)!;
p.StandardInput.WriteLine(JsonSerializer.Serialize(peticion));   // una línea
string respuesta = p.StandardOutput.ReadLine()!;                 // una línea
```
