# Interfaz de Moss (`sim/Moss.App`)

Guía técnica de la interfaz en C# para continuar el trabajo: qué hay, cómo está organizado, cómo se
prueba, qué falta y los problemas ya resueltos que conviene no repetir. El protocolo del motor está
en `protocolo.md` y la física, en `informe_tecnico.pdf`.

## Decisiones

- **Una sola ventana**, con la estructura de Bose (`Bose/sim`): controles a la izquierda, gráfica a
  la derecha y barra de estado abajo. El original tenía un escritorio con ventanas internas
  (simulación, «Interactive», espectro cargado, refinamiento, solapamiento); aquí se cambia de
  **espacio de trabajo** con las pestañas de la barra superior y los resultados van en el panel
  derecho. No se abren ventanas extra, salvo diálogos pequeños (guardar, «Añadir a la biblioteca»).
- **Sin botón «Interactive»**: la evolución del espectro ocurre en la ventana principal. Con
  «Actualización en vivo», cada cambio de un control recalcula el espectro.
- **Mössbauer 3D** queda reservado (`Layers/Moss3DLayer.cs`, `Controls/Moss3DView.cs` y la sección
  «Mössbauer 3D» del panel izquierdo, visible solo con esa vista elegida).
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
descartadas. Resultado de referencia (12 núcleos): ~56 espectros/s (limitado por el refresco de la
pantalla), motor 6 ms (10 ms con QS σ, 21 sitios), dibujo < 1 ms, latencia mediana 9–22 ms.

## Organización

| Archivo | Qué hace |
|---------|----------|
| `App.axaml`, `App.axaml.cs` | Tema oscuro y estilos de Bose (`section`, `header`, `label`, `help`, `th`, `td`, pestañas `workspace`). Argumentos: `--bench` y abrir un espectro. |
| `Views/MainWindow.axaml(.cs)` | La ventana: menú, pestañas «Simulación / Verificación», los dos paneles izquierdos y los dos derechos (visibles según `IsSimulation` / `IsVerification`). El código detrás pasa las series a las gráficas y abre diálogos y selectores de archivo. |
| `Views/Benchmark.cs` | El modo `--bench`. |
| `ViewModels/MainViewModel.cs` | Simulación: biblioteca (`list`), muestra, velocidad, hiperfinos, modo de controles (Nexus o físicos), petición `spectrum`, lecturas y exportación. Crea el motor y el `VerificationViewModel`. |
| `ViewModels/ParameterItem.cs` | Un parámetro continuo: deslizador más casilla numérica (`BoxValue` en `decimal`), `IsVisible`, `IsEnabled` y el evento `Changed`. La plantilla está en `MainWindow.axaml` (`Window.DataTemplates`). |
| `ViewModels/PhysicalControls.cs` | Controles físicos, port de `ControlesFisicos.java`: entorno, cristal, áreas de los picos y su sincronización (A2/A3 ligado al ángulo del campo externo cuando orienta la muestra). |
| `Physics/MossbauerPhysics.cs` | Port de `FisicaMossbauer.java`: Debye (f y Doppler de 2º orden), Brillouin y razones de áreas. |
| `ViewModels/VerificationViewModel.cs` | Verificación, port de `VentanaEspectroCargado` y `PanelDatosExperimentales`: petición común de `analyze`, `refine` y `compare`, filas de las tablas, veredicto, detalle, refinamiento, comparación y «Añadir a la biblioteca». |
| `Simulation/SpectrumController.cs` | Cálculo en vivo: un cálculo a la vez en otro hilo; si llegan peticiones mientras calcula, solo se hace la última. Avisa en el hilo de la interfaz. |
| `Simulation/SpectrumFile.cs` | Lectura de espectros de texto como el original (una columna por canal o velocidad y cuentas; ignora cabeceras). |
| `Controls/SpectrumView.cs` | Gráfica dibujada con `DrawingContext` (de `PlotView` de Bose): líneas, puntos (`PlotSeries.Points`), ejes X/Y fijos, cursor, leyenda y tiempo de dibujo. |
| `Controls/AxisTicks.cs`, `Controls/Moss3DView.cs` | Marcas de los ejes; marcador de la vista 3D. |
| `Layers/*` | Vistas del panel derecho de la simulación (`SpectrumLayer`, `Moss3DLayer`), como las capas de Bose. |

Flujo de la simulación: un control cambia → `ParametersChanged` → `BuildRequest()` →
`SpectrumController.Submit` → motor en otro hilo → `Computed` en el hilo de la interfaz →
`PlotChanged` → `MainWindow.UpdatePlot` → `SpectrumView.Series`. La verificación usa
`RequestAsync` directamente y su propio `PlotChanged` → `UpdateVerifyPlot`.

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
- Capturas de cada pantalla (ver «Probar la interfaz»).

Los espectros reales de prueba están en `~/Documentos/Mössbauer/Espectros Mössbauer Hemozoina`:
`Fe221205.txt` (α-Fe por canal, sirve de calibración) y `beta-hematina-*.txt`.

## Probar la interfaz

- **Sin ventana**: un proyecto de consola en una carpeta temporal con
  `<ProjectReference Include=".../Moss.App/Moss.App.csproj" />` puede crear `MainViewModel` o
  `VerificationViewModel` (este con un `MossEngine` propio) y llamar a `BuildRequest()` o
  `await vm.AnalyzeCommand.ExecuteAsync(null)`. Para que «Añadir a la biblioteca» no escriba en la
  carpeta del usuario: `XDG_DATA_HOME=/carpeta/temporal`.
- **Con ventana** (X11): lanzar con `timeout`, buscar la ventana con
  `xwininfo -root -tree | grep 'Moss — Simulador'`, capturarla con `import -window <id>` (la captura
  de `-window root` sale vacía con el compositor) y pulsar con
  `xdotool mousemove --window <id> X Y click 1`. `xdotool search` puede quedarse colgado: mejor
  `xwininfo`.
- Al cerrar la aplicación desde un script, `pkill -f 'net8.0/[M]ossSim.dll'` (con el corchete, para
  que el patrón no coincida con el propio comando).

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
| `InteractiveSpectrum.py` (ventana «Interactive») | «Actualización en vivo» | Hecho, salvo los efectos experimentales |
| `VentanaEspectroCargado`, `PanelDatosExperimentales`, `VerificarEspectro` | Pestaña «Verificación» | Hecho |
| `VentanaRefinamiento` | Sección de refinamiento y comparación de «Verificación» | Hecho |
| `EditorComponentes`, `MotorEditor`, `editor.py` | — | **Siguiente** |
| «Añadir componente» de `PanelDatosExperimentales` | — | Con el editor |
| `VentanaSolapamiento`, `GraficoSolapamiento` | — | Pendiente |
| Guardar el espectro | Archivo → Guardar espectro simulado | Hecho |

## Lo siguiente

### 1. Editor de componentes

En el original aparecía a la derecha del espectro cargado tras «Calibrar», con el candidato elegido
ya refinado (`EditorComponentes.java`, ~1300 líneas; motor en `editor.py`). En el motor ya está
todo (`protocolo.md`, «Sesión del editor de componentes»):

- `session_load` con los mismos campos que `refine` (y `"analysis"` para no repetir el análisis)
  abre la sesión con el candidato refinado. La respuesta trae el estado con la curva de cada
  componente (`spectrum.sites[capa][sitio]`), los datos y los residuos.
- `session_set` con `values: {ruta: valor}` al mover un control (unos 30 ms con dos sitios: sirve
  para la actualización en vivo, con un controlador «la última petición gana» como
  `SpectrumController`).
- `session_fit` («Ajustar libres»: los parámetros marcados «libre»), `session_add` y
  `session_remove` (añadir o quitar una componente o una fase), `session_constrain` («Ligar»:
  k·valor + c entre componentes), `session_restore` y `session_close` (al cargar otro espectro o
  cerrar).

Controles del original para cada componente elegida:
- comunes: IS, QS, η, ensanchamiento, σ de la distribución y espesor;
- «Mod Nexus»: campo, θ, isotrópico y f;
- «Mod Physic»: los de `PhysicalControls`. Al entrar se eligen θ_D y el campo de saturación para
  que el espectro no cambie; temperatura y campo externo son de la medida y valen para todas;
- «Mod Simple»: campo, razón de áreas, acoplamientos δ₁ y ε₁, y restricciones.

Propuesta de colocación: una sección «Editor de componentes» en «Verificación», disponible tras
«Calibrar». El panel izquierdo tendría la componente elegida y sus controles, reutilizando
`ParameterItem` y `PhysicalControls`. La gráfica derecha mostraría los datos, el modelo de la sesión
y la curva de cada componente.

### 2. Solapamiento de fases

Espectro de una aleación: varias fases en una sola muestra (una capa por fase, `per_layer: true`),
con la fracción de volumen de cada una y el espesor total, y vistas normalizada y separada. En el
original las fases eran las ventanas de simulación abiertas; aquí habría que poder guardar varias
configuraciones de la simulación como fases.

### 3. Efectos experimentales de la ventana «Interactive»

Cuentas de la fuente (10⁵), fondo (2000), ruido instrumental, dispersión entre canales, deriva, no
linealidad del transductor (v + c·v³) y efecto geométrico (1 − g·v²), con semilla fija
(`calcular_espectro` en `InteractiveSpectrum.py`). Son posprocesado del espectro, así que pueden ir
en la interfaz sin tocar el motor.

### 4. Mössbauer 3D

Sin definir todavía. Ver la documentación de `Layers/Moss3DLayer.cs`.
