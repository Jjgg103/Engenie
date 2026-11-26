# Moss — motor de espectroscopía Mössbauer

Autor: Juan José García Gil. Desarrollado con la ayuda de Claude (Anthropic), asistente de
inteligencia artificial, a través de Claude Code.

Motor de cálculo de Interactive_Moss, independiente de Python y de Nexus, para la nueva interfaz en
C#. Está escrito en C++17 (CMake, CLion) con física propia, y Nexus solo se usa como referencia para
validarlo.

| Carpeta | Contenido |
|---------|-----------|
| `engine/` | Motor C++ → `moss_cli` (JSON), `libmossengine.so` (API C, en preparación) y pruebas. Abrir en CLion. |
| `data/` | Isótopos, materiales y secciones eficaces electrónicas (JSON). |
| `reference/` | Scripts con Nexus: exportar los datos y generar los espectros de referencia. |
| `docs/` | `protocolo.md` (protocolo JSON de `moss_cli`) e `informe_tecnico.pdf` (decisiones, física, proceso y validación). |

## Compilar y probar

```bash
cmake -S Moss/engine -B Moss/engine/build -DCMAKE_BUILD_TYPE=Release
cmake --build Moss/engine/build -j
./Moss/engine/build/moss_validation      # 85 comprobaciones, ~3 s
echo '{"command":"spectrum","velocity":{"min":-10,"max":10,"channels":512},
       "layers":[{"material":"Fe","thickness":3000,"sites":[{"magnetic_field":33,"isotropic":true}]}]}' \
  | ./Moss/engine/build/moss_cli
```

## Física

Dispersión nuclear hacia delante con polarización, para cualquier isótopo de la biblioteca:

- **Hamiltoniano hiperfino** magnético + cuadrupolar de los dos estados, en el marco del haz
  (σ, π, k), con el campo en esféricas y el EFG con η y ángulos de Euler ZYZ. Se diagonaliza
  (Jacobi complejo) y las amplitudes de transición salen de los coeficientes de Clebsch–Gordan, en
  la base de helicidades. Multipolaridades E1, M1, E2, M2 y la mezcla M1/E2, más el término de
  interferencia β de las E1 (¹⁸¹Ta).
- **Muestra gruesa**: cada capa tiene una matriz 2×2 de dispersión F(E). El campo transmitido es
  T = ∏ exp(−F) y la intensidad de un haz no polarizado ½ Tr(T T†), multiplicada por la atenuación
  electrónica e^(−μd).
- **Polvo** (`isotropic`): promedio exacto de F sobre las orientaciones. Las **distribuciones**
  gaussianas de cualquier parámetro son iguales a las de Nexus, y el **ensanchamiento** lorentziano
  conserva el área.
- **Fuente**: convolución con una lorentziana de anchura Γ, completa por defecto, en una rejilla
  interna fina (paso ≤ Γ/6) que no depende de los canales pedidos. Para rejillas grandes se usa
  una FFT.
- **Barridos** del transductor: lineal, triangular, sinusoidal y cuadrado, con submuestras por
  canal y plegado, como en Interactive_Moss.

## Ajuste

La orden `fit` ajusta cuentas por canal con Levenberg–Marquardt. Los parámetros libres son rutas
JSON dentro de la petición de `spectrum` (`/layers/0/sites/1/quadrupole`), y la línea base son las
cuentas fuera de resonancia, con pendiente y curvatura opcionales. El jacobiano se calcula por
diferencias centradas en paralelo. Los límites se imponen proyectando el paso, con conjunto activo.
El ajuste se para cuando EDM < 10⁻⁴ (como MIGRAD) y devuelve los errores, las covarianzas y las
correlaciones, escaladas por √χ²_ν o absolutas. `src/fit.cpp` es independiente de Mössbauer.

La validación comprueba:
- la covarianza exacta de una recta;
- la recuperación sin ruido de un sextete más un doblete (7 parámetros);
- los canales sin plegar de una onda triangular;
- 24 ajustes con ruido de Poisson: los pulls (ajustado − verdadero)/error tienen media −0,10,
  desviación 0,94 y ⟨χ²_ν⟩ = 1,01;
- los límites y los mensajes de error.

## Editor de componentes

Es el Mod Simple de Interactive_Moss, sin depender de Nexus:
- **Acoplamientos**: `couplings` en cualquier distribución desplaza otros parámetros en
  proporción al distribuido (δ₁ del IS, ε₁ del cuadrupolar).
- **Restricciones**: `constraints` liga un parámetro a otro (k·x + c) con rutas JSON. Vale en
  `spectrum`, en `fit` (la referencia libre arrastra al ligado, que hereda su error) y en la sesión.
- **Sesión**: las órdenes `session_*` mantienen el modelo, los datos y las reglas en el motor.
  Permiten mover controles, ajustar, añadir y quitar componentes (renumerando las reglas) y
  restaurar. Cada orden es atómica y devuelve la curva de cada componente.

La validación comprueba:
- que una distribución acoplada coincide (10⁻¹²) con la suma de sus sitios discretos desplazados,
  en doblete y en sextete;
- que δ₁ = 0 da el mismo espectro que sin acoplamiento;
- que las reglas mal formadas dan error;
- que un ajuste con restricciones recupera los valores y que el error del parámetro ligado es el
  de su referencia;
- que δ₁ se ajusta partiendo de 0;
- el recorrido completo de una sesión.

## Validación contra Nexus 2.0

`reference/cases.json` tiene 29 espectros de Nexus:
- ⁵⁷Fe: sextetes y dobletes, orientados y en polvo, EFG girado con η, varios sitios, distribuciones,
  dos capas, enriquecido y f por sitio;
- ¹¹⁹Sn, ¹⁵¹Eu, ¹⁶¹Dy (E1), ¹⁹³Ir y ¹⁴⁹Sm (M1/E2), ¹⁸¹Ta (E1 con β) y ¹²¹Sb.

Con la fuente truncada como la de Nexus, todos coinciden en menos de 2·10⁻⁵ en intensidad (la
mayoría ~10⁻⁶).

Dos diferencias intencionadas con Nexus:

1. **Fuente completa por defecto.** Nexus corta la lorentziana de la fuente en 10⁻³ de su máximo
   (±16 Γ) y la renormaliza, y eso hace las líneas ~2 % más profundas de lo que corresponde.
   `"source": {"truncation": 1e-3}` lo reproduce.
2. **Rejilla propia.** Nexus convoluciona sobre las velocidades que se le piden: con 512 canales en
   ±10 mm/s (paso 0,4 Γ) su resultado se aparta ~2·10⁻⁴ del convergido, y con 201 canales la
   profundidad sale un 28 % mayor. Moss calcula siempre en su rejilla fina.

## Datos

`reference/export_data.py` exporta de Nexus los datos tabulados: constantes nucleares, densidades
y composiciones, y factores atómicos del CXRO (Henke) o, por encima de 30 keV, Klein–Nishina +
fotoefecto. Son datos, no código: el motor hace sus propios cálculos. Nexus no sabe calcular el
Pd por encima de 30 keV (se cae), así que ahí se usa la media geométrica de Rh y Ag, marcada como
`estimated` en `elements.json`.

## Estado

Hecho:
- el modelo directo (espectros);
- el ajuste Levenberg–Marquardt con errores;
- el editor de componentes: acoplamientos δ₁ y ε₁ en las distribuciones, restricciones entre
  parámetros y sesión con estado;
- `moss_cli` con `version`, `list`, `spectrum`, `fit` y `session_*`.

Siguiente:
1. Verificación de espectros experimentales (calibración, descomposición, huellas).
2. La biblioteca compartida con API C.
