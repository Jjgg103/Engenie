# Interfaz de Moss (`sim/Moss.App`)

Notas de trabajo de la interfaz en C# para continuar el trabajo: qué hay, cómo está organizado, cómo
se prueba, qué falta y los problemas ya resueltos que conviene no repetir. Qué significa cada control
(unidades, rangos, Γ₀ = ħ/τ, signo del QS…) está en `guia_tecnica.pdf`; el protocolo del motor, en
`protocolo.md`, y la física, en `informe_tecnico.pdf`.

## Decisiones

- **Una sola ventana**, con la estructura de Bose (`Bose/sim`): controles a la izquierda, gráfica a
  la derecha y barra de estado abajo. El original tenía un escritorio con ventanas internas
  (simulación, «Interactive», espectro cargado, refinamiento, solapamiento); aquí se cambia de
  **espacio de trabajo** con las pestañas de la barra superior y los resultados van en el panel
  derecho. No se abren ventanas extra, salvo diálogos pequeños (guardar, «Añadir a la biblioteca»).
- **Sin botón «Interactive»**: la evolución del espectro ocurre en la ventana principal. Con
  «Actualización en vivo», cada cambio de un control recalcula el espectro.
- **Mössbauer 3D**: la tercera dimensión es la temperatura. Superficie en OpenGL (como Bose) sobre
  la orden `temperature_scan` del motor, solo con los controles físicos; sus controles van en la
  sección «Mössbauer 3D» del panel izquierdo, visible solo con esa vista elegida.
- **El motor se usa en el mismo proceso** con `Moss.Interop` (`MossEngine.Request` y `RequestAsync`).
  La interfaz no reimplementa nada del motor. La única física propia es la de los controles físicos
  (`Physics/MossbauerPhysics.cs`), que en el original también estaba en la interfaz.
- Textos de la interfaz y comentarios **en español**; nombres de código en inglés, como en Bose.
- Avalonia 11.3.11, net8.0, CommunityToolkit.Mvvm 8.4, enlaces compilados
  (`AvaloniaUseCompiledBindingsByDefault`). Paquetes ya en la caché de NuGet; no hay `DataGrid`
  (las tablas son `Grid` con columnas fijas, estilos `TextBlock.th` y `TextBlock.td`).

## Compilar, ejecutar y medir

```bash
cd Moss/sim
dotnet build Moss.App -c Release          # compila también el motor (CMake) por Moss.Interop
dotnet run --project Moss.App -c Release
dotnet Moss.App/bin/Release/net8.0/MossSim.dll espectro.txt --alfa-fe calibración.txt   # abre en «Verificación»
dotnet Moss.App/bin/Release/net8.0/MossSim.dll --bench resultado.txt                     # mide la actualización en vivo
```

`--bench` arrastra un deslizador por programa a 120 cambios/s en cinco casos y escribe, por caso,
espectros/s, tiempo del motor, tiempo de dibujo, latencia del control a la pantalla y peticiones
descartadas. Resultado de referencia (12 núcleos, 4 s por caso, medido el 2026-12-09):

| Caso | Espectros/s | Motor (ms) | Dibujo (ms) | Latencia mediana / p95 (ms) | Descartados |
|------|-------------|------------|-------------|-----------------------------|-------------|
| Fe2O3 doblete, 512 canales, arrastrando QS | 55 | 6,1 | 1,66 | 15,1 / 25,9 | 13 |
| Fe2O3 sextete, 512 canales, arrastrando B | 56 | 5,6 | 1,22 | 14,3 / 19,5 | 3 |
| Sextete orientado, arrastrando θ | 54 | 6,0 | 1,06 | 12,8 / 21,6 | 13 |
| Doblete con QS σ = 0,2 (21 puntos), arrastrando QS | 55 | 10,8 | 1,05 | 21,1 / 29,6 | 124 |
| Sextete, 2048 canales triangular, arrastrando IS | 56 | 6,3 | 1,31 | 15,2 / 17,7 | 2 |

Los espectros/s están limitados por el refresco de la pantalla. Los cambios descartados son los que
llegan mientras el motor calcula (solo se hace el último): más en el caso con QS σ, que tarda el
doble. La medida anterior daba dibujo < 1 ms y latencia mediana 9–22 ms.

## Organización

| Archivo | Qué hace |
|---------|----------|
| `App.axaml`, `App.axaml.cs` | Tema oscuro y estilos de Bose (`section`, `header`, `label`, `help`, `th`, `td`, pestañas `workspace`). Argumentos: `--bench` y abrir un espectro. |
| `Views/MainWindow.axaml(.cs)` | La ventana: menú, pestañas «Simulación / Verificación», los dos paneles izquierdos y los dos derechos (visibles según `IsSimulation` / `IsVerification`). El código detrás pasa las series a las gráficas y abre diálogos y selectores de archivo. |
| `Views/Benchmark.cs` | El modo `--bench`. |
| `ViewModels/MainViewModel.cs` | Simulación: biblioteca (`list`), muestra, velocidad, hiperfinos, modo de controles (Nexus o físicos), petición `spectrum`, lecturas y exportación. Crea el motor y el `VerificationViewModel`. |
| `ViewModels/ParameterItem.cs` | Un parámetro continuo: deslizador más casilla numérica (`BoxValue` en `decimal`), `IsVisible`, `IsEnabled` y el evento `Changed`. `SetRange` cambia el intervalo, el paso y el valor por defecto (los anchos en mm/s dependen de la Γ₀ del isótopo). La plantilla está en `MainWindow.axaml` (`Window.DataTemplates`). |
| `ViewModels/PhysicalControls.cs` | Controles físicos, port de `ControlesFisicos.java`: entorno, cristal, áreas de los picos y su sincronización (A2/A3 ligado al ángulo del campo externo cuando orienta la muestra). La forma (`Shape`: singlete, doblete o sextete, con `SetQuadrupole` desde los hiperfinos) decide qué controles de áreas y anchuras se ven; `ReferenceBroadening`, `LineWidths()` y `LineAreas()` los pasan al sitio, y `FixArea`/`AreaTarget` fijan el área bajo la curva. |
| `Physics/MossbauerPhysics.cs` | Port de `FisicaMossbauer.java`: Debye (f y Doppler de 2º orden), Brillouin y razones de áreas. |
| `ViewModels/VerificationViewModel.cs` | Verificación, port de `VentanaEspectroCargado` y `PanelDatosExperimentales`: petición común de `analyze`, `refine` y `compare`, filas de las tablas, veredicto, detalle, refinamiento, comparación y «Añadir a la biblioteca». «Guardar huella…» del editor: `PendingEditorFingerprint()` (sitios, áreas y, en `Problem`, por qué no se puede) y `SaveEditorFingerprint()`; las dos comparten `SiteText()` y `AppendFingerprint()`. Abre y cierra el editor (`EditCommand`, `Editor.Close()` al cargar, calibrar, refinar, comparar o elegir otro candidato). «Libertad total»: `ProposeCommand`, `IdentifyCommand` (tabla `Identifications`) y los residuos de la gráfica de abajo (`CurrentResiduals`). |
| `ViewModels/EditorViewModel.cs` | Editor de componentes, port de `EditorComponentes.java` sobre `session_*`: componentes, modos Nexus / Físico / Simple, «libre», «Ajustar libres», «Restaurar», restricciones («Ligar»), añadir y quitar componentes, y su gráfica. También la propuesta de «Libertad total» (`OpenFree`, `IsFreeMode`, `ScaleToData`), los errores del último ajuste (`_errors`), `Residuals()`, `IdentifyComponents()` (también para «Guardar huella…», con `ComponentLabels()` y `MeasurementTemperature`) y `ExportText()` («Guardar ajuste…»). |
| `ViewModels/EditorParameter.cs` | Una fila del editor: deslizador con el intervalo alrededor del valor (`Show`), casilla que amplía el intervalo si se escribe fuera, «libre» y «ligado». Plantilla en `MainWindow.axaml`. |
| `ViewModels/OverlapViewModel.cs` | Solapamiento de fases, port de `VentanaSolapamiento`: `OverlapPhase` (la petición de la simulación al pulsar «Añadir al solapamiento»), fracciones, espesor total, intervalo, una petición `spectrum` con `per_layer`, tabla de áreas y profundidades, vistas y exportación. |
| `Simulation/SessionChannel.cs` | Peticiones a la sesión, de una en una: `Submit` (`session_set`, la última gana) y `RunAsync` (ajustar, añadir, ligar…, después del cambio pendiente). |
| `Simulation/SpectrumController.cs` | Cálculo en vivo: un cálculo a la vez en otro hilo; si llegan peticiones mientras calcula, solo se hace la última. Avisa en el hilo de la interfaz. `SpectrumResult` lleva también el área y, con el área fijada, `ThicknessScale`. |
| `Simulation/ExperimentalEffects.cs` | Efectos experimentales de la ventana «Interactive» (`calcular_espectro`): no linealidad, eficiencia por canal, deriva, efecto geométrico, cuentas de Poisson (PTRS) con fondo y ruido instrumental, con semilla fija. Los usa `MainViewModel.Displayed()` para la gráfica y para «Guardar espectro simulado». |
| `Simulation/SpectrumFile.cs` | Lectura de espectros de texto como el original (una columna por canal o velocidad y cuentas; ignora cabeceras). |
| `Controls/SpectrumView.cs` | Gráfica dibujada con `DrawingContext` (de `PlotView` de Bose): líneas, puntos (`PlotSeries.Points`), ejes X/Y fijos, cursor, leyenda y tiempo de dibujo. |
| `Controls/AxisTicks.cs` | Marcas de los ejes. |
| `ViewModels/MainViewModel.Scan3D.cs` | Mössbauer 3D (parte de `MainViewModel`): `BuildScanRequest()` (la petición `spectrum` con el IS de 300 K, sin f ni campo propios, la textura sin orientar, el bloque `thermal` de `PhysicalControls.ThermalBlock()` y el campo externo arriba), controles del barrido, `Update3D()` (solo con la vista 3D elegida; no repite una petición igual a la anterior, así mover la temperatura solo mueve el corte) y la curva frente a T (`CurrentScanCurve`). |
| `Simulation/ScanController.cs` | `temperature_scan` en otro hilo, la última petición gana; `TemperatureScan` y `ScanSite`. |
| `Layers/Moss3DLayer.cs` | Escena 3D: cámara orbital ortográfica, malla de la superficie (posición, normal, absorción normalizada), líneas (rejilla, marco, ~24 espectros en cascada, corte naranja a la T de los controles) y la proyección (`ViewProjection` para OpenGL, `Project` para las etiquetas: la misma). |
| `Controls/Moss3DGlView.cs` | `OpenGlControlBase` (estructura de `GlVolumeView` de Bose): sube malla y líneas cuando cambia su versión, dibuja con prueba de profundidad, iluminación y escala viridis. |
| `Controls/Moss3DView.cs` | Encima de la anterior: ejes con marcas y títulos, barra de color, cabecera, mensajes y el ratón (arrastrar, rueda, doble clic). |
| `Layers/*` | Vistas del panel derecho de la simulación (`SpectrumLayer`, `Moss3DLayer`), como las capas de Bose. |

Flujo de la simulación: un control cambia → `ParametersChanged` → `BuildRequest()` →
`SpectrumController.Submit` → motor en otro hilo → `Computed` en el hilo de la interfaz →
`PlotChanged` → `MainWindow.UpdatePlot` → `SpectrumView.Series`. La verificación usa
`RequestAsync` directamente y su propio `PlotChanged` → `UpdateVerifyPlot`.

Flujo del solapamiento: «Añadir al solapamiento» (Ctrl+L) en «Simulación» → `MainViewModel.AddToOverlap`
→ `OverlapViewModel.AddPhase(BuildRequest(), modo)` guarda el material y el sitio ya resueltos (en
modo Físico, con el campo, los ángulos y f calculados). Cada cambio de fracción, espesor o
intervalo → `Recalculate` → una petición `spectrum` con una capa por fase con fracción > 0
(espesor fracción × total), onda lineal y `per_layer: true` → total y cada fase sola. El fondo no
resonante de cada curva es e^(−electronic_thickness) de `layer_info` (el total, el de la suma).
Si llega una respuesta vieja, se descarta (`_sequence`).

Flujo del editor: «Editar componentes» → `session_load` (mismos campos que `refine`) →
`EditorViewModel.Load` (una `Component` por sitio de `refinement.phases`, con su capa y su sitio en el
modelo). El editor guarda su copia del modelo (`_model`): cada control la cambia (`Get`/`Set` por
clave: `is`, `qs`, `campo`, `theta`, `beta`, `iso`, `eta`, `ens`, `sigma`, `espesor`, `f`, `d1`, `e1`),
aplica la física (modo Físico) y las restricciones en local, y envía el modelo entero con
`session_set` (`model`, no `values`: `isotropic` es booleano y `values` solo admite números). Las
respuestas de `session_set` solo cambian la gráfica y el χ²; tras `session_fit`, `session_constrain`,
`session_add`, `session_remove` y `session_restore` el modelo de la sesión pasa a los controles
(`TakeModel`). La σ de las distribuciones se muestra como σ y en el modelo es `fwhm` (× 2,3548);
las restricciones de σ también van en FWHM. f es de la fase: se escribe como `lamb_moessbauer` en
todos los sitios de la capa. Las componentes añadidas van en una capa propia de material genérico
(Fe2O3 para ⁵⁷Fe, SnO2 para ¹¹⁹Sn), con un 25 % de la mediana de los espesores.

## Validación hecha

- **Controles físicos**: `MossbauerPhysics` contra el `FisicaMossbauer.java` original compilado (279
  valores, diferencia relativa máxima 3·10⁻¹³). Lo que el view model envía al motor (B efectivo, θ,
  β, f, IS, polvo) contra `estado_fisico` de `InteractiveSpectrum.py` en siete casos (Fe, Fe₂O₃
  antiferro, Fe₃O₄ sobre T_orden, SnO₂, muestra inclinada, sin polvo): diferencia máxima 7·10⁻¹⁵.
- **Verificación**, con el view model sin interfaz y espectros reales: β-hematina calibrada con α-Fe
  («no coincide»; tras añadirla a la biblioteca se reconoce), α-Fe con velocidad máxima ±10 % y
  referencia libre (α-Fe, k = 1,0018; comparar: α-Fe y permalloy empatados, como en el original),
  mezcla sintética α-Fe + hematita (las dos fases; fracción de hierro en α-Fe 37 %, real 36 %) y
  fórmula mal escrita.
- **Editor**, sin ventana, con una mezcla sintética α-Fe + hematita: abrir (χ² 0,916), campo de la
  hematita a 50 T (χ² 86) y «Ajustar libres» con el campo libre (51,70 T, el real), entrar en el
  modo Físico sin cambiar el espectro, 700 K baja el campo de la hematita a 37,6 T, añadir un
  doblete, ligar su ensanchamiento al de la componente 1 + 0,5 (sigue a la referencia), quitarlo
  (se va también la restricción) y restaurar. Y con ventana: arrastrar un deslizador recalcula en
  vivo (motor 25–30 ms con dos sitios).
- **Efectos experimentales**: el generador de Poisson da la media y la varianza de λ de 0,7 a 10⁵; sin
  efectos y con N₀ = 10¹⁴ la medida es el ideal; un fondo N₀/3 multiplica la profundidad por 0,75;
  con c = 0,002 la línea 6 de la hematita pasa de 8,59 a 7,69 mm/s (v + c·v³ = v₀ da 7,68); misma
  semilla, mismo ruido; el ruido fuera de resonancia es el de Poisson. La parte determinista
  (no linealidad, deriva, geometría, fondo) coincide con la fórmula del original en NumPy hasta
  3·10⁻⁷ (el ruido de Poisson que queda con N₀ = 10¹⁴).
- **«Realizar ajuste»** (ventana «Interactive»), sin ventana con hematita: con el espectro ideal
  devuelve los valores puestos; con la medida simulada (Poisson, fondo, efecto geométrico) quedan
  dentro de 4σ con χ² reducido 0,97; con la no linealidad 0,0002 el campo sale sesgado (51,06 ±
  0,02 T en lugar de 51,70); cambiar un control borra el ajuste. El ajuste parte de los valores
  puestos (los datos salen de los mismos controles): comprueba el mínimo y los errores, no que
  recupere los valores desde lejos.
- **Solapamiento**, sin ventana con α-Fe + hematita desde la simulación: el total y la hematita sola
  exportados coinciden con peticiones `spectrum` directas (Δ 5·10⁻⁹); el normalizado es total /
  fondo; el área total / Σ fases vale 1,000 a 0,05 µm y 0,961 a 50 µm; una fase con fracción 0 no
  entra en la muestra; «Separar» deja cada fase por debajo de la anterior; un isótopo distinto se
  rechaza. Con ventana: añadir dos fases y las vistas normal y separada.
- Capturas de cada pantalla (ver «Probar la interfaz»).

Los espectros reales de prueba están en `~/Documentos/Mössbauer/Espectros Mössbauer Hemozoina`:
`Fe221205.txt` (α-Fe por canal, sirve de calibración) y `beta-hematina-*.txt`.

## Probar la interfaz

- **Sin ventana**: un proyecto de consola en una carpeta temporal con
  `<ProjectReference Include=".../Moss.App/Moss.App.csproj" />` puede crear `MainViewModel` o
  `VerificationViewModel` (este con un `MossEngine` propio) y llamar a `BuildRequest()` o
  `await vm.AnalyzeCommand.ExecuteAsync(null)`. Para que «Añadir a la biblioteca» o «Guardar huella…» no escriban en la
  carpeta del usuario: `XDG_DATA_HOME=/carpeta/temporal`.
- **Con ventana** (X11): lanzar con `timeout`, buscar la ventana con
  `xwininfo -root -tree | grep 'Moss — Simulador'`, capturarla con `import -window <id>` (la captura
  de `-window root` sale vacía con el compositor) y pulsar con
  `xdotool mousemove --window <id> X Y click 1`. `xdotool search` puede quedarse colgado: mejor
  `xwininfo`.
- Al cerrar la aplicación desde un script: `pgrep -f 'MossSim[.]dll' | xargs -r kill`, **en una orden
  aparte**. Si va en la misma orden que otras cosas (por ejemplo, ediciones con Python en un
  heredoc), el patrón puede coincidir con la línea de comandos de la propia shell, que muere (código
  144) y deja sin hacer el resto de la orden.
- Desplazar el panel izquierdo: `xdotool mousemove --window <id> 178 500 click 5` (4 hacia arriba).
  Los combos se eligen con `click 1` y después `xdotool key Down` y `Return`.

## Windows

- Motor con MinGW-w64 (`engine/cmake/mingw-w64.cmake`, enlazado estático: solo depende de KERNEL32 y
  msvcrt) y `dotnet publish -r win-x64 --self-contained` con `-p:SkipNativeBuild=true
  -p:EngineBuildDir=<carpeta con mossengine.dll>` (MinGW la llama `libmossengine.dll`; .NET busca
  `mossengine.dll`). Pasos en el README. Los paquetes de Windows (runtime, Avalonia.Win32, ANGLE,
  SkiaSharp) ya están en la caché de NuGet.
- Con wine: `moss_validation.exe` 181/181, `moss_capi_test.exe` y `Moss.Interop.Check` publicado para
  win-x64 pasan. La ventana se cierra al crear la vista OpenGL (`Moss3DGlView`), porque ANGLE pide
  una textura D3D11 compartida y wine no implementa `GetSharedHandle`; las excepciones de WinUI y
  DirectComposition que salen antes las captura Avalonia. Para probarla con wine: un proyecto de
  consola para win-x64 que referencie `Moss.App`, llame por reflexión a `Program.BuildAvaloniaApp()`
  y añada `.With(new Win32PlatformOptions { RenderingMode = new[] { Win32RenderingMode.Wgl,
  Win32RenderingMode.Software } })` antes de `StartWithClassicDesktopLifetime` (con
  `AppDomain.FirstChanceException` a un archivo se ven las excepciones). Así, el 2026-12-10:
  espectro, OpenGL 4.6 y `--bench` 54–56 espectros/s, motor 8–14 ms, sin excepciones.
- La prueba «T: en paralelo = en un hilo» admitía solo igualdad bit a bit; con MinGW el barrido con
  todos los hilos cambió el último bit (2·10⁻¹⁶) en una temperatura, y ahora admite 10⁻¹⁵.

## Problemas ya resueltos

- **Invalidar durante el dibujo**: cambiar una propiedad enlazada desde `Render` (por ejemplo, el
  tiempo de dibujo) lanza «Visual was invalidated during the render pass». Hay que publicarlo con
  `Dispatcher.UIThread.Post` (`MainViewModel.ReportRenderTime`).
- **`ScrollViewer` con `Padding`**: mide el contenido con un ancho y lo coloca con otro, y las
  secciones con un texto largo se salen por la derecha. El margen va en el `StackPanel` interior,
  no en el `Padding` del `ScrollViewer`.
- **Enlaces compilados**: no convierten `int` en `bool` (`IsVisible="{Binding Lista.Count}"` no
  compila); se usa una propiedad `HasX`. `NumericUpDown.Value` es `decimal?`.
- **Cuentas grandes en el eje Y**: `AxisTicks.Format` las escribe sin exponente, y `SpectrumView`
  ensancha el margen izquierdo según las etiquetas.
- **Java con locale español** escribe comas decimales: para comparar con el original, ejecutar con
  `-Duser.language=en -Duser.country=US`.
- **Sincronización de A2/A3**: con la muestra orientada por el campo externo, mover A2/A3 mueve el
  ángulo del campo y al revés. En una prueba hay que fijar primero el campo externo, después
  «Polvo» y las razones, y por último el ángulo.

## Del original a la interfaz nueva

| Interactive_Moss | Moss.App | Estado |
|------------------|----------|--------|
| `VentanaSimulacion`, `HyperfineParameter`, `ControlesMuestra`, `ControlesVelocidad` | Pestaña «Simulación» | Hecho |
| `ControlesFisicos`, `FisicaMossbauer` | «Controles físicos» | Hecho |
| `InteractiveSpectrum.py` (ventana «Interactive») | «Actualización en vivo» y secciones «Efectos experimentales» y «Ajuste» | Hecho |
| `VentanaEspectroCargado`, `PanelDatosExperimentales`, `VerificarEspectro` | Pestaña «Verificación» | Hecho |
| `VentanaRefinamiento` | Sección de refinamiento y comparación de «Verificación» | Hecho |
| `EditorComponentes`, `MotorEditor`, `editor.py` | «Editar componentes» en «Verificación» | Hecho |
| «Añadir componente» de `PanelDatosExperimentales` | Sección «Añadir componente» del editor | Hecho |
| `VentanaSolapamiento`, `GraficoSolapamiento`, «Solapar espectros» | Pestaña «Solapamiento» y «Añadir al solapamiento» (Ctrl+L) | Hecho |
| Guardar el espectro | Archivo → Guardar espectro simulado | Hecho |

## Lo siguiente

### Notas del editor de componentes (hecho)

- El χ² reducido del motor usa g.l. = datos − parámetros del último ajuste: tras «Restaurar» o
  «Ajustar libres» puede diferir del «refinado» con el mismo χ².
- La tabla de refinamiento de la parte de abajo es la del candidato al abrir el editor; no sigue a
  los cambios del editor.
- Guardar el modelo editado: hecho con «Guardar ajuste…» (texto con parámetros, errores, modelo
  JSON y columnas). Como huella: «Guardar huella…» (`MainWindow.OnSaveFingerprint`), con un
  diálogo para elegir las componentes (con «Editar componentes» el modelo puede mezclar fases ya
  conocidas), nombre, fórmula, temperatura y densidad. En la propuesta solo si los IS están
  respecto al patrón y la escala es exacta (si no, un mensaje lo explica); en el editor normal
  siempre, porque el modelo del refinamiento ya lleva k·v + δ. Probado sin ventana (los dos
  modos, referencia libre y conocida; «Calibrar» e «Identificar» reconocen la huella nueva;
  «Añadir a la biblioteca» escribe la misma línea que antes de compartir el código) y en la ventana.
- Al probar con `git stash`: el proyecto de prueba vuelve a compilar `Moss.App` sin los cambios;
  recompilar después antes de lanzar la ventana.

### Notas del solapamiento (hecho)

- Solo hay una ventana de simulación: las fases se guardan una a una con «Añadir al solapamiento»
  (la configuración del momento; cambiar después la simulación no las cambia).
- El área total / Σ fases baja de 1 solo si líneas de fases distintas coinciden en velocidad y la
  muestra es gruesa: la saturación de cada fase ya está en su propia área.
- «Guardar imagen…» (`MainWindow.SavePng`): PNG de la gráfica tal como se ve, al doble de
  resolución. Se dibuja a 96 ppp con `PushTransform(escala)`: con un `RenderTargetBitmap` a 192 ppp,
  Avalonia 11.3 aplica la escala dos veces tras cerrar un `PushClip` y la leyenda sale fuera de la
  imagen. `SavePng` sirve para cualquier `SpectrumView`.

### Notas de los efectos experimentales (hecho)

- Valores por defecto y orden de los efectos, los del original (N₀ 10⁵, fondo 2000, σ canal 0,01,
  deriva 0,01, c 0,0002, g 0,0005, semilla 42). Con ellos el efecto geométrico baja un 5 % los
  extremos de ±10 mm/s, como allí.
- Diferencia a propósito: el original dibujaba I(v + c·v³) frente a v + c·v³, así que la no
  linealidad no se veía; aquí se dibuja frente a la velocidad nominal del canal.
- El generador es el de .NET: con la misma semilla, el ruido no es el de NumPy número a número.
- «Realizar ajuste» (`MainViewModel.FitSpectrum`): orden `fit` con el modelo de `BuildRequest()`
  (la velocidad, la lista de puntos que se ven), IS, B, QS y ensanchamiento libres, y los datos de
  `Displayed()` pasados a cuentas (× (N₀ + fondo)), con σ de Poisson más el ruido instrumental.
  Con la medida simulada se ajustan también el fondo no resonante y la curvatura de la línea base
  (efecto geométrico); la deriva y la dispersión entre canales no se modelan y suben el χ². A
  diferencia del original, la distribución del QS se mantiene (fija) en el modelo. El ajuste se
  guarda con la clave del espectro, la medida y la vista (`FitKey`) y desaparece si cambian.

### Notas de Libertad total, residuos y anchuras (hecho)

- «Proponer» (`VerificationViewModel.Propose`): `prepare` con el espectro y la calibración; si la
  calibración fija la referencia del IS (δ conocido), las velocidades se desplazan por δ para que el
  IS de las componentes esté en la escala de la biblioteca, y «Identificar» manda entonces
  `is_reference: 0`. Después `EditorViewModel.OpenFree` → `session_open` con `layers: []` (el motor
  admite ahora un modelo sin capas: transmite 1, y `session_remove` puede quitar la última capa).
  `PlotChanged` se llama después de `IsOpen = true`, o la gráfica no cambia a la propuesta.
- Cada componente añadida en modo libre va en su capa «propia (n)» (material genérico), con
  ensanchamiento 1,5. La primera se escala con `ScaleToData`: profundidad observada (mínimo suavizado
  con 5 puntos frente al percentil 90) entre la del modelo, limitado a 0,01–20. Sin eso salía unas
  diez veces más profunda que los datos. Las siguientes toman la mediana de los espesores.
- «Identificar» (`IdentifyComponents`): tipo según la forma actual y la distribución; valores con los
  errores del último «Ajustar libres» (`_errors`, también los de los ligados); `width` = (ens + 1)·Γ₀
  (anchura observada con la fuente, la que usa la descomposición); fracción = área de la componente.
  Sin ajuste, el motor usa los errores mínimos de la descomposición: la identificación es
  orientativa.
- Residuos (`CurrentResiduals`): del estado de la sesión (`spectrum.residuals`) con el editor o la
  propuesta abiertos; si no, `fit.residuals` del refinamiento; si no, (y − ajuste)/σ de la
  descomposición. Gráfica `ResidualPlot` entre dos divisores en el panel derecho
  (`RowDefinitions="3*,4,1.5*,4,2*"`). Título con χ²ν y % dentro de ±2σ.
- Ensanchamiento: deslizadores 1–10 «× Γ₀» y límite 1 en el motor (antes 0,1 en la interfaz y 0,5 en
  el ajuste). Razón de ensanchamientos (`broadening_ratio`) en el editor («Razón ensanch.», clave
  `rens`; no en singletes). En los controles físicos la sustituyen las anchuras por par de líneas
  (ver «Áreas, A1/A3 y anchuras según la forma»). QS de −4 a 4 con signo.
- Masa: «Forma de la muestra» (solo controles físicos) → masa (mg) y diámetro del portamuestras
  (mm); `ThicknessUm` = m/(ρ·π(D/2)²), con ρ de `list` y la fracción del elemento resonante de las
  masas atómicas de `elements.json`.
- Validación: sin ventana (proyecto de consola) y con ventana sobre la β-hematina (doblete libre con
  razón: χ²ν 31,9 → 1,088, 95 % dentro de ±2σ; «Identificar» da «ninguno encaja», como debe, porque
  no está en la biblioteca). Motor: 178 comprobaciones (181 con `MOSS_SPECTRA` apuntando a la
  carpeta de los espectros reales).

### Áreas, A1/A3 y anchuras según la forma (hecho, 2026-12-10)

«Áreas y anchuras de los picos» (controles físicos) se adapta a la forma que dan los parámetros, sin
elegirla: con campo en el núcleo (B efectivo > 10⁻⁹ T), **sextete**; sin campo y con QS (o QS σ),
**doblete**; si no, **singlete**. Es el criterio del motor para contar los pares. Al calentar por
encima de T_orden, o al poner el QS a 0, los controles cambian solos; cada forma guarda los suyos.

| Forma | Controles |
|-------|-----------|
| Sextete | Polvo (3:2:1), A2/A3, A1/A3, Γ₁₆, Γ₂₅, Γ₃₄ |
| Doblete | Polvo (1:1), A+/A−, Γ−, Γ+ |
| Singlete | Γ |
| Todas | «Fijar el área bajo la curva» y el área (mm/s) |

- **Anchuras** en mm/s, de Γ₀ a 20 Γ₀ (`ParameterItem.SetRange` al elegir el isótopo; al cambiarlo
  guardan su valor en Γ₀). Sustituyen al ensanchamiento de «Parámetros hiperfinos», que se oculta en
  modo físico, y a la razón de ensanchamientos. Al motor: `broadening` = la de referencia (Γ₃₄, Γ− o
  Γ) / Γ₀ y `line_widths` las demás respecto a ella (docs/protocolo.md). «Realizar ajuste» libera
  `broadening`, así que escala todas y deja las razones. La lectura «Anchura del absorbente Γ»
  muestra las de la forma.
- **A1/A3** (sextete; también en polvo, porque no depende de la orientación): `line_areas` =
  [A1/A3 / 3, 1, 1]. El motor reparte el área entre los pares sin cambiar la del sitio; la
  saturación de una muestra gruesa se suma después.
- **Área bajo la curva**: siempre se ve la del último espectro (también en «Información», «Área
  ∫(1 − I/I∞) dv»). Fijada, la petición lleva `target_area` y el motor ajusta el espesor (o, con la
  masa, la masa); el espesor, la masa y el portamuestras se desactivan y el texto dice cuál da el
  área. Al marcarla empieza en el área actual, así que el espectro no salta. Cuesta ~6 espectros
  (27 ms en lugar de 4,5 con Fe en modo físico): la actualización en vivo baja a ~35 espectros/s.
- Lo que no debe fijar el área recibe el espesor ya resuelto (`MainViewModel.ResolveArea`, sin
  `target_area`): el ajuste y «Añadir al solapamiento» (pidiéndolo al motor si el último espectro no
  es de estos controles) y el barrido 3D, que usa el factor del último espectro y, si aún no es de
  estos controles, espera a que llegue (`UpdateAreaInfo` vuelve a llamar a `Update3D`). En 3D, las
  anchuras y A1/A3 son los de la forma a la temperatura de los controles: por encima de T_orden, el
  sextete del barrido lleva las anchuras del doblete.
- Validación sin ventana (proyecto de consola): α-Fe a 300 K sextete con sus cinco controles; Γ₁₆
  0,25 y Γ₃₄ 0,125 dan `broadening` Γ₃₄/Γ₀ y `line_widths` [2, Γ₂₅/Γ₃₄, 1]; A1/A3 2,4 da
  `line_areas` [0,8, 1, 1]; a 1100 K singlete (solo Γ, sin «Polvo»); con QS 0,6 doblete; con QS 0 y
  σ 0,1, doblete; de vuelta a 300 K, sextete con sus anchuras; fijar el área empieza en la actual y
  bloquea el espesor, y el motor da el área pedida; con SnO2 (¹¹⁹Sn, Γ₀ 0,327 mm/s) las anchuras
  guardan su valor en Γ₀; «Restablecer» vuelve a Γ₀, A1/A3 = 3 y sin área fijada. Con ventana:
  hematita a 300 K (A1/A3 1,5 y Γ₁₆ 0,3 cambian las líneas exteriores sin cambiar el área), a
  1000 K doblete, área fijada en 0,2 mm/s (17,62 µm) y la vista 3D con ese espesor.
- Motor: 15 comprobaciones nuevas (`testLinesAndArea`): `line_widths` igual a `broadening_ratio` en
  el doblete, en el singlete y en el sextete sin las líneas 2-5; factores 1 = sin factores;
  A1/A3 = 1,5 como combinación lineal exacta de los pares en el límite delgado (el residuo, 6·10⁻⁶,
  es la saturación: baja 10 veces con 10 veces menos espesor); el área del sitio se conserva (en
  ±100 mm/s, para que no cuenten las colas que quedan fuera del intervalo); `target_area` da el área
  y el mismo espectro que el espesor × `thickness_scale`, también saturada; errores.
- Problemas resueltos: con la mezcla M1/E2 del ⁵⁷Fe, las líneas Δm = ±2 tienen un peso pequeñísimo
  pero no nulo y contaban como niveles; ahora las de peso < 10⁻⁶ de la mayor toman el factor de la
  línea con peso más cercana. Con un espesor enorme el fondo e^(−μd) es 0 y el área NaN: es un error
  («la muestra sería opaca»), no una cota. Al cambiar el intervalo de un deslizador, Avalonia recorta
  el valor que muestra y lo escribe de vuelta: `SetRange` ignora esas escrituras y avisa después.
- En las casillas numéricas el separador decimal es la coma (cultura española): «1.5» no se lee como
  1,5.

### 1. Mössbauer 3D

La tercera dimensión es la **temperatura**: la superficie I(v, T).

**Motor (hecho, 2026-12-03):** orden `temperature_scan` (`engine/src/engine_thermal.cpp`,
`docs/protocolo.md`). Es una petición `spectrum` más `temperature` (lista o `{min, max, steps}`),
`reference_temperature` (300), `external_field` y `external_theta`. A cada temperatura y sitio
aplica f(T) de Debye, IS + Doppler de 2º orden respecto a T_ref, B(T) de Brillouin y el campo
externo con la misma lógica que `PhysicalControls` (ferro |Bi − Be|, AF √(Bi² + Be²), orientado si
Be > 0 y no es AF ordenado). Datos de cristal de `material_physics.json` o del bloque `thermal` del
sitio (`debye`, `spin`, `order_temperature`, `field_0K`, `order`, `oriented_beta`). Devuelve
`intensity[T][v]`, `baseline`, `area`, `depth` y, por sitio, f, IS, B interno, B y `oriented` a cada
T. 16 comprobaciones nuevas; 100 temperaturas en 0,1–0,2 s.

**Interfaz (hecha, 2026-12-03, OpenGL):** Vista → «Mössbauer 3D (temperatura)». Panel derecho:
superficie 3D arriba (`Moss3DGlView` + `Moss3DView` encima, en la misma celda) y, abajo, la curva
elegida frente a T con el corte. Sección «Mössbauer 3D»: T mínima (4 K), máxima (1100 K),
temperaturas (100), altura, «Espectros sobre la superficie», curva (área, profundidad, f, campo
—en el núcleo e interno—, IS) y «Vista inicial».
- Solo con los controles físicos: con los de Nexus la vista lo pide con un mensaje
  (`BuildScanRequest()` da null). La superficie es la de la simulación ideal (sin efectos
  experimentales).
- Eje vertical: absorción 1 − I/I∞, normalizada a su máximo (picos hacia arriba). Color: viridis
  con la absorción normalizada elevada a 0,6 (`Moss3DView.ColorAt` repite la fórmula del shader para
  la barra).
- Validación sin ventana (proyecto de consola): cada fila del barrido es el `spectrum` de
  `BuildRequest()` con la temperatura de los controles a esa T, con diferencia máxima 1·10⁻¹⁵, en
  hematita (polvo; 5 T a 90°, que se orienta sobre T_N), α-Fe (2 T a 30°; textura A2/A3 = 3 con la
  muestra a 20°), magnetita (textura, razón de anchuras 1,4) y SnO₂. Con ventana: giro, zoom, corte
  que se mueve sin recalcular, curva del campo con el spin-flop y mensaje en modo Nexus.
- Problema resuelto: los puntos de un `LinearGradientBrush` deben ir en orden creciente de
  posición; si no, Skia pinta un solo color.
- OpenGL en esta máquina: Mesa, Intel Iris Xe, 4.6 Core (aparece en la barra de estado al iniciar).
  Si falla, `Moss3DView` muestra el error en lugar de la superficie.

### IS y QS del material (hecho, 2026-12-03)

- Problema: con los controles físicos, el IS y el QS se quedaban en los valores por defecto (0 y 0,8
  mm/s) con cualquier material, como en el original (`ControlesFisicos.java` tampoco los tocaba). El
  α-Fe salía con las líneas 1-6 desplazadas +0,4 mm/s y las 3-4, −0,4 (2ε = QS con el EFG paralelo
  al campo en polvo). El motor estaba bien.
- Solución: `list` da `room_site` por material (huella válida a 295 K, por nombre, sin `_enriched` y
  con los nombres de Nexus de la misma fase). `MainViewModel.ApplyMaterialSite()` pone IS y QS (y el
  campo con los controles de Nexus) al elegir el material, al pasar a los controles físicos y con
  «Restablecer» en modo físico; sin huella, 0 y 0. Texto bajo el isótopo (`MaterialSiteInfo`). Al
  arrancar se conservan los valores de demostración del original (Fe2O3, 10 T, QS 0,8, modo Nexus).
  El IS admite ahora −1 a 4 mm/s (β-Sn 2,48, SnO 2,70).
- Validado sin ventana: α-Fe físico con líneas ±5,435/±3,145/±0,86 (centros 0,000), hematita IS 0,38
  y QS −0,21, magnetita sitio A, Al sin huella a 0, SnO2 QS 0,55; con Nexus, α-Fe 33 T simétrico.
