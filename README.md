# Engenie — Simulador de condensación de Bose–Einstein

Autor: Juan José García Gil. Desarrollado con la ayuda de Claude (Anthropic), asistente de
inteligencia artificial, a través de Claude Code.

Base teórica: `modelo_fisico_BEC.tex` (gas ideal de Bose). Documentación en `docs/`:

- `docs/informe_tecnico.pdf` — fundamentos físicos, desarrollo, verificación y rendimiento.
- `docs/guia_tecnica.pdf` — arquitectura, recorridos por el código, API C, clases, GPU y recetas, y cómo ampliar el programa a otros usos.
- El informe incluye un apartado de usos del programa fuera de la condensación de Bose–Einstein
  (modelos de espín, Schrödinger no lineal, superconductores, gases de Fermi, láser, reacción–difusión,
  visor de volúmenes, telemetría y docencia).

El proyecto tiene dos partes:

| Carpeta   | Contenido | IDE |
|-----------|-----------|-----|
| `engine/` | Motor físico en C++17 (CMake) → `libbecengine.so` + pruebas + CLI | CLion |
| `sim/`    | Simulador en C# / .NET 8 + Avalonia (UI multiplataforma) | Rider |

## Compilar y ejecutar

```bash
# 1) Motor (CLion: abrir la carpeta engine/)
cmake -S engine -B engine/build -DCMAKE_BUILD_TYPE=Release
cmake --build engine/build -j
./engine/build/bec_validation          # V1–V8 del modelo + Gillespie, Hartree–Fock, BKT 2D, campo clásico y SGPE (158 comprobaciones, ~40 s)

# 2) Simulador (Rider: abrir sim/BecSim.sln y ejecutar BecSim.App)
dotnet run --project sim/BecSim.App
```

El `.csproj` invoca CMake antes de compilar y copia `libbecengine.so` junto al ejecutable.
Si Rider no encuentra `cmake` en el `PATH`, pase `-p:CMakeExe=/ruta/a/cmake` o compile el motor
desde CLion; `-p:SkipNativeBuild=true` omite ese paso. En tiempo de ejecución la biblioteca se
busca junto al ejecutable, en `$BEC_ENGINE_PATH` y en `engine/build`, `engine/cmake-build-*`.

## Motor C++ (`engine/`)

Unidades del modelo: energías en ε (ε_u para la caja, ħω̄ para la trampa), k_B = 1, τ = k_BT/ε.

| Módulo | Sección del modelo |
|---|---|
| `spectrum` — caja PBC, caja dura, trampa armónica (anisotropía entera), d = 2, 3. Niveles Δ_l y degeneraciones g_l por convolución; Z̃₁, Ỹ₁, X̃₁ por niveles y en forma cerrada (ϑ de Jacobi con resumación de Poisson) | §1 |
| `grand_canonical` — Newton salvaguardado por bisección en ln α; E, S, Φ, F, P, C_V, (∂μ/∂T)_N, κ_T, ⟨δN₀²⟩ | §3 |
| `canonical` — recursión de Z_N en log-espacio, U_N/W_N → C_N, ⟨n_j⟩_N, P(N₀), ciclos P_N(ℓ), Π_largo, muestreo canónico exacto | §4 |
| `metropolis` — transferencias i→j entre vecinos de ℤ^d con estimulación bosónica (n_j+1)/n_i (o MB) | §5 |
| `master_equation` — ecuación maestra con baño a T(t); factorizada O(L) e integrador exponencial; conserva N y F decrece | §6 |
| `gillespie` — Gillespie estocástico sobre enteros n_j: r = W n_i(1+n_j), Δt = −ln U/R; tasa factorizada R = γ·A·B con árboles de Fenwick (O(log M) por evento); estado estacionario canónico | §6 |
| `hartree_fock` — caja: autoconsistencia discreta en (N₀, μ) con ε̃_k = ε_k + 2gn, ε̃₀ = g(2n − n₀); trampa: Hartree–Fock–Popov semiclásico (LDA) con condensado de Thomas–Fermi, resuelto como tabla n(m) del potencial químico local m = μ − V (una ecuación escalar por nodo, ~15 ms por temperatura); reproduce μ_TF y δT_c/T_c ≈ −1.33 (a_s/a_ho) N^{1/6} | §10 |
| `bkt2d` — gas 2D con interacción: transición BKT con el punto crítico de Prokof'ev–Svistunov (n_cλ² = ln(380/g̃), μ_c = (g̃T/π) ln(13.2/g̃)); rama normal de Hartree–Fock + región de fluctuaciones, cuasi-condensado de Popov, salto n_sλ² = 4; trampa por LDA con N = τ²∫D dX y τ_BKT = √(N/P(X_c)) | §10 |
| `classical_field` + `fft` — campo complejo ψ en red (J\|ψ_i−ψ_j\|² + (V−μ)\|ψ\|² + U\|ψ\|⁴/2) con la corrección n_BE − n_RJ de los modos altos; Monte Carlo (Metropolis + racimos de Wolff, μ por realimentación) y Gross–Pitaevskii estocástica (paso partido con FFT, γ = 0: GPE pura); helicidad n_s, cuasi-condensado, condensado k = 0, vórtices | §10 |
| `thermo_limit` — g_s(z), ζ(s), T_c(∞), referencias η₀, E/N, C/N; corrección finita de la trampa 3D; T_c(N); estimadores T_c⁽¹⁻⁴⁾ y extrapolación | §7–8 |
| `simulation` + `bec_api.h` — orquestación, observables (§9), imágenes 2D y volúmenes 3D; API C para P/Invoke | §9 |

`bec_cli <geom> <dim> <N> <modo> <T0/Tc> <T1/Tc> <puntos>` imprime un barrido de equilibrio en CSV.

Modos del motor (`BecParams.mode`): 0 gran canónico, 1 canónico exacto, 2 muestreo canónico,
3 Metropolis, 4 ecuación maestra, 5 Gillespie, 6 Hartree–Fock (en 2D, modelo BKT), 7 campo clásico
(Monte Carlo), 8 Gross–Pitaevskii estocástica (`BecParams.damping` = γ). En los modos 6–8,
`BecParams.a_s` = a_s/L o a_s/a_ho; en 2D se usa el acoplamiento cuasi-2D g = √(8π) ħ²a_s/(m a_z)
con a_z = L o a_ho, y la temperatura de referencia (T/T_c) es τ_BKT.

## Simulador C# (`sim/`)

- **Barra superior:** `V-Plot` (esquina superior izquierda) abre una ventana de gráficas en tiempo
  real; por defecto muestra la temperatura y el selector permite elegir cualquier parámetro físico
  (η₀, N₀, μ, z, E, S, F, P, C_V, κ_T, ⟨δN₀²⟩, ciclos…). Eje X = tiempo o T/T_c, referencia del
  límite termodinámico, curva de equilibrio (barrido del motor), escala log, congelar y exportar CSV.
  También muestra distribuciones instantáneas: P(N₀), ocupación por nivel frente a Maxwell–Boltzmann
  y P_N(ℓ). Se pueden abrir varias ventanas a la vez.
- **Panel izquierdo:** ejecución y velocidad, temperatura (T/T_c) y rampa T(t), sistema físico,
  modo del motor, visualización y observables en vivo; estimadores de T_c.
- **Panel derecho:** la capa activa.
  - **Capa 2D** (escala de color): ocupación de estados (n_x, n_y), densidad espacial (columna ∫dz
    en 3D) o momentos / tiempo de vuelo. Escala log/lineal, zoom, corte o proyección en 3D. En los
    modos de campo (7, 8), la vista de estados muestra la fase arg ψ en la trampa y la caja dura:
    los vórtices son los puntos donde confluyen todas las fases.
  - **Capa 3D** (trazado de rayos por **GPU**, OpenGL 3.3 / GLES 3.0, con respaldo en CPU): para sistemas d = 3 muestra el volumen
    n(x, y, z) del motor (`bec_render_volume`) como *nube luminosa* (emisión–absorción), *densidad
    de columna* ∫ρ dl a lo largo de la visual o *máxima intensidad*. Para sistemas d = 2 dibuja la
    densidad como relieve 3D. Arrastrar = rotar, rueda = acercar, doble clic = restablecer cámara;
    rotación automática, opacidad y resolución del volumen (48³–128³) en el panel izquierdo.
    El volumen se sube como textura 3D RG16F y un fragment shader (`Controls/GlVolumeView.cs`) traza
    un rayo por píxel; si OpenGL no está disponible se usa automáticamente el render en CPU.
- **Color de la escala** (esquina superior derecha, «🎨 Color»): colores rápidos, selector libre
  y «Restablecer» (rojo por defecto). Se aplica a ambas capas y a la barra de color, y se recuerda
  entre sesiones en `~/.config/BecSim/ui.json`.
- **Capas:** `IVisualizationLayer` (Layers/) con `Layer2D` y `Layer3D`.
