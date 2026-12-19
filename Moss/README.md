# Moss — motor de espectroscopía Mössbauer

Autor: Juan José García Gil. Desarrollado con la ayuda de Claude (Anthropic), asistente de
inteligencia artificial, a través de Claude Code.

Motor de cálculo de Interactive_Moss, independiente de Python y de Nexus, para la nueva interfaz en
C#. Está escrito en C++17 (CMake, CLion) con física propia, y Nexus solo se usa como referencia para
validarlo.

| Carpeta | Contenido |
|---------|-----------|
| `engine/` | Motor C++ → `moss_cli` (JSON), `libmossengine.so` (API C) y pruebas. Abrir en CLion. |
| `sim/` | C#: `Moss.App` (la interfaz, Avalonia), `Moss.Interop` (binding de `libmossengine`) y `Moss.Interop.Check` (comprobación y ejemplo). Abrir `Moss.sln` en Rider. |
| `data/` | Isótopos, materiales y secciones eficaces electrónicas (JSON); huellas de los materiales (`fingerprints.txt`) y temperaturas de Debye y orden magnético (`material_physics.json`) para el análisis. |
| `reference/` | Scripts con Nexus: exportar los datos y generar los espectros de referencia; `make_analysis_references.py` resuelve con el Interactive_Moss original los casos del análisis. |
| `docs/` | `guia_tecnica.pdf` (qué significa cada parámetro, con sus unidades y rangos, y dónde está cada fórmula en el código), `protocolo.md` (protocolo JSON de `moss_cli`), `informe_tecnico.pdf` (decisiones, física, proceso y validación del motor) e `interfaz.md` (notas de trabajo de la interfaz: organización, pruebas, problemas resueltos y lo siguiente). |

## Compilar y probar

```bash
cmake -S Moss/engine -B Moss/engine/build -DCMAKE_BUILD_TYPE=Release
cmake --build Moss/engine/build -j
./Moss/engine/build/moss_validation      # 178 comprobaciones, 10-25 s (181 con MOSS_SPECTRA=carpeta de los espectros reales)
./Moss/engine/build/moss_capi_test       # la biblioteca compartida por su API C, con 8 hilos
dotnet run --project Moss/sim/Moss.Interop.Check   # el binding de C# (compila el motor él solo)
dotnet run --project Moss/sim/Moss.App -c Release  # la interfaz (--bench ARCHIVO: mide la actualización en vivo)
echo '{"command":"spectrum","velocity":{"min":-10,"max":10,"channels":512},
       "layers":[{"material":"Fe","thickness":3000,"sites":[{"magnetic_field":33,"isotropic":true}]}]}' \
  | ./Moss/engine/build/moss_cli
```

## Windows

Se compila desde Linux con MinGW-w64 (`g++-mingw-w64-x86-64`) y el SDK de .NET; el resultado es una
carpeta con `MossSim.exe` que no necesita instalar nada:

```bash
cmake -S Moss/engine -B Moss/engine/build-win -DCMAKE_TOOLCHAIN_FILE=$PWD/Moss/engine/cmake/mingw-w64.cmake
cmake --build Moss/engine/build-win -j
mkdir -p Moss/dist/native-win && cp Moss/engine/build-win/libmossengine.dll Moss/dist/native-win/mossengine.dll
dotnet publish Moss/sim/Moss.App -c Release -r win-x64 --self-contained true \
  -p:SkipNativeBuild=true -p:EngineBuildDir=$PWD/Moss/dist/native-win -o Moss/dist/MossSim-win-x64
WINEDEBUG=-all wine Moss/engine/build-win/moss_validation.exe   # las pruebas del motor de Windows
```

`MossSim.exe` necesita a su lado `mossengine.dll` y `data/`. Con wine el motor pasa toda la
validación, pero la ventana se cierra al crear la vista OpenGL: ANGLE pide a Direct3D 11 una textura
compartida que wine no implementa (`GetSharedHandle failed`). En Windows es el camino normal de
Avalonia. Para probarla con wine hay que arrancarla con OpenGL por WGL (ver `docs/interfaz.md`).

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
  conserva el área. Por par de líneas (`line_widths`, `line_areas`: sextete 1-6, 2-5, 3-4; doblete
  −, +), anchuras y un reparto del área que conserva la del sitio (A1/A3 libre). Con `target_area`,
  el espesor se ajusta para dar el área ∫(1 − I/I∞) dv pedida.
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

## Mössbauer 3D (barrido en temperatura)

La orden `temperature_scan` calcula la superficie I(v, T): una petición `spectrum` a cada
temperatura con la física de los controles físicos aplicada en el motor (f de Debye, Doppler de
segundo orden, campo hiperfino de Brillouin y campo externo), con los datos de cristal de
`data/material_physics.json` o los del bloque `thermal` de cada sitio. Devuelve también el área y la
profundidad de absorción y los parámetros de cada sitio a cada temperatura. Ver `docs/protocolo.md`.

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

## Análisis de espectros experimentales

Es el port de `analisis.py`, `fisica.py` y `refinar.py` de Interactive_Moss. Funciona sin Python,
sin scipy y sin Nexus. Hace lo siguiente:
1. **Prepara**: lee el espectro, lo calibra con α-Fe (con no linealidad cuadrática si el BIC la
   pide), con un `.cal` de Recoil o con la velocidad máxima, y lo pliega por simetría.
2. **Descompone** con una búsqueda en haz y BIC, usando singletes, dobletes y sextetes, con o sin
   distribución (perfil de Voigt).
3. **Verifica** con las huellas de `data/fingerprints.txt`. Usa una prueba χ², con la escala, la
   referencia y la temperatura libres si no se conocen. A otra temperatura aplica el Doppler de
   segundo orden de Debye y la imanación de Brillouin o de Kuz'min.
4. **Refina** el candidato con el modelo completo de Moss y **compara** candidatos por BIC.

Lo que scipy hacía en el original está en `src/analysis_math.cpp`, y coincide con scipy hasta
10⁻⁹ o mejor:
- el perfil de Voigt (función de Faddeeva de Weideman);
- `find_peaks` con prominencia;
- la χ² de supervivencia;
- Brent acotado;
- las integrales de Debye.

`least_squares` se sustituye por el Levenberg–Marquardt del motor, con:
- paso proyectado en los límites;
- los criterios `ftol` y `xtol` de scipy;
- un criterio de estancamiento para los valles casi degenerados.

Validación (`reference/analysis_cases.json`, generado con `make_analysis_references.py` a partir de
los escenarios de `tests/test_analisis.py`):
- **Análisis**: 22 espectros (sintéticos con ruido de Poisson, calibrados con α-Fe, plegados por
  simetría y muestras gruesas simuladas con Nexus, de ⁵⁷Fe y ¹¹⁹Sn) y los 3 espectros reales de las
  pruebas del original. En todos, Moss da los mismos componentes, alternativas, veredicto y
  materiales, y los parámetros quedan a menos de 0,007σ de los del original.
- **Refinamiento** frente a `refinar.py` con Nexus: las fracciones de cada fase coinciden en 0,001,
  y χ²_ν y el χ² con las huellas, en 0,004.

Tres diferencias con el original:
- **Dobletes en forma canónica (QS ≥ 0).** En el original, un doblete con QS < 0 pasaba al
  refinamiento con la textura al revés.
- **Desplazamiento de Nexus en ¹¹⁹Sn.** Con un número par de canales, Nexus desplaza los espectros
  de ¹¹⁹Sn un paso de la rejilla (+0,0155 mm/s con 512 canales en ±4 mm/s); con un número impar, o
  con ⁵⁷Fe, no. Moss da el IS correcto de esos datos, y la validación lo comprueba.
- **χ²_ν ligeramente distinto en el refinamiento** (hasta 0,004). Moss usa la fuente completa y su
  rejilla fina.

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
- el análisis de espectros experimentales: calibración, plegado, descomposición, verificación con
  las huellas, refinamiento y comparación de candidatos;
- `moss_cli` con `version`, `list`, `spectrum`, `fit`, `prepare`, `analyze`, `refine`, `compare`,
  `identify` y `session_*` (incluida `session_load`);
- la biblioteca compartida `libmossengine` con API C (las mismas órdenes en JSON) y su binding de
  C#, `sim/Moss.Interop`, comprobado con el recorrido completo de la interfaz.

En curso: la interfaz en C# (`sim/Moss.App`, Avalonia 11; detalles en `docs/interfaz.md`), con la
estructura de Bose: controles a la izquierda y espectro a la derecha. Hecha la simulación con los dos modos de controles del
original y la antigua ventana «Interactive» integrada: con «Actualización en vivo» el espectro sigue
a los deslizadores. La vista «Mössbauer 3D» (Vista → Mössbauer 3D, con los controles físicos) dibuja
en OpenGL la superficie de absorción frente a la velocidad y la temperatura (`temperature_scan`),
con el espectro de la temperatura actual en naranja y una curva frente a T (área, profundidad, f,
campo o IS).
- **Controles de Nexus**: material, isótopo, muestra, velocidad y forma de onda, y parámetros
  hiperfinos (con QS σ).
- **Controles físicos** (port de `ControlesFisicos.java` y `FisicaMossbauer.java`): temperatura,
  campo externo y su ángulo, cristal (θ Debye, spin, temperatura de orden, campo hiperfino a 0 K,
  ferro o antiferro, de `data/material_physics.json`), áreas y anchuras de los picos y
  transductor (forma de onda, frecuencia y amplitud). Los controles de áreas y anchuras se adaptan a
  la forma que dan los parámetros: sextete (polvo, A2/A3, A1/A3, Γ₁₆, Γ₂₅, Γ₃₄), doblete (polvo,
  A+/A−, Γ−, Γ+) o singlete (Γ), con las anchuras en mm/s; en todas, el área bajo la curva se puede
  fijar (el espesor se ajusta para darla). Dan f (Debye), el Doppler de segundo orden,
  el campo efectivo (Brillouin) y los ángulos del campo y del EFG. Las fórmulas coinciden con las
  del Java hasta 3·10⁻¹³, y lo que se envía al motor con `estado_fisico` del Python original.

Actualización en vivo (`--bench`, 12 núcleos, deslizador arrastrado a 120 cambios/s): 54–56
espectros/s, limitados por el refresco de la pantalla; motor 6 ms (11 ms con QS σ), dibujo 1–1,7 ms,
latencia mediana del control a la pantalla 13–21 ms (p95 18–30 ms). Tabla por caso en
`docs/interfaz.md`.

- **Verificación** (pestaña «Verificación», o `MossSim espectro.txt [--alfa-fe calibración.txt]`):
  port de la ventana «Espectro cargado» del original. Carga el espectro (una columna por canal o
  velocidad y cuentas), pide los datos experimentales (isótopo, calibración con α-Fe, `.cal` de
  Recoil o velocidad máxima con plegado, precisión de la escala, referencia del IS y fórmula) y
  con «Calibrar» muestra la descomposición, el veredicto, los candidatos de la biblioteca y la
  asignación de cada componente. «Refinar» y «Comparar» usan el modelo completo y dan la fracción
  del elemento resonante en cada fase. «Añadir a la biblioteca» guarda los componentes sin
  identificar en `~/.local/share/Moss/HuellasUsuario.txt` (mismo formato que
  `data/fingerprints.txt`), que se usa en las verificaciones siguientes.

- **Editor de componentes**, **solapamiento de fases** y **efectos experimentales** de la ventana
  Interactive, con su ajuste.
- **Libertad total** (en «Verificación»): «Proponer» abre el editor sin componentes sobre el espectro
  calibrado para ajustarlo con componentes propias, «Identificar» busca el material que les
  corresponde (orden `identify`), «Guardar ajuste…» lo exporta y «Guardar huella…» guarda las
  componentes elegidas (de la propuesta o del editor) como material nuevo de la biblioteca, en
  `HuellasUsuario.txt`. Una gráfica de residuos
  (N − ajuste)/σ sigue en tiempo real al editor, a la propuesta, al refinamiento o a la
  descomposición.
- Ensanchamiento en múltiplos de la anchura natural Γ₀ = ħ/τ (desde 1), razón de ensanchamientos
  (líneas exteriores / interiores) en el editor, anchuras y áreas por par de líneas y área fijada en
  los controles físicos, QS con signo y muestra por masa (polvo o pastilla) además de
  por espesor.

Siguiente: lo que se decida después de la vista Mössbauer 3D (ver `docs/interfaz.md`).

No hace falta para la interfaz, porque Interactive_Moss no lo usa: ensanchamiento gaussiano, textura,
factor de la fuente distinto de 1 y filtrado temporal de Nexus.
