# Engenie — simuladores físicos en C++

![Fracción condensada de un gas de Bose en una trampa armónica 3D, calculada por el motor para N = 100, 1000 y 10000 y comparada con el límite termodinámico](Bose/docs/figuras/fraccion_condensada.png)

Dos motores de simulación física escritos en C++17, cada uno con una interfaz de escritorio en C# (Avalonia):

- **Bose** simula la condensación de Bose–Einstein de un gas en una caja o en una trampa armónica: ensembles gran canónico y canónico exacto, Monte Carlo, Gillespie, ecuación maestra, Hartree–Fock y campo clásico. La figura de arriba sale del motor: con más partículas, la fracción condensada se acerca a la curva teórica 1 − (T/T<sub>c</sub>)³.
- **Moss** calcula y ajusta espectros Mössbauer de cualquier isótopo de su biblioteca, sin depender de Python ni de Nexus. Ajustando un espectro medido de α-Fe obtiene un campo hiperfino de 32,99 ± 0,06 T, frente a los ≈33 T de la literatura ([captura](Moss/docs/figuras/moss_verif_alfafe.png)).

Cada motor tiene su batería de validación: Bose pasa 158 comprobaciones, entre ellas los casos V1–V8 de su modelo físico, y Moss pasa 178, entre ellas la comparación con espectros de referencia calculados con Nexus.

> **In English:** two physics simulation engines in C++17 with C#/Avalonia desktop front ends. *Bose* simulates Bose–Einstein condensation (grand canonical, exact canonical, Monte Carlo, Gillespie, Hartree–Fock, classical field); *Moss* computes and fits Mössbauer spectra. Both ship automated validation suites (158 and 178 checks).

**Correr las validaciones** (CMake y un compilador de C++17):

```bash
cmake -S Bose/engine -B Bose/engine/build -DCMAKE_BUILD_TYPE=Release && cmake --build Bose/engine/build -j
./Bose/engine/build/bec_validation          # 158 comprobaciones, ~40 s
cmake -S Moss/engine -B Moss/engine/build -DCMAKE_BUILD_TYPE=Release && cmake --build Moss/engine/build -j
(cd Moss/engine && ./build/moss_validation) # 178 comprobaciones
```

La figura de arriba se regenera con `python3 Bose/docs/figuras/generar_fraccion_condensada.py Bose/engine/build/bec_cli`.

Estado: los dos motores pasan sus validaciones. La interfaz de Moss está en desarrollo.

---

## Detalle del proyecto

Autor: Juan José García Gil. Desarrollado con la ayuda de Claude (Anthropic), asistente de
inteligencia artificial, a través de Claude Code.

Motores de simulación física en C++ (CLion) con interfaces en C# / Avalonia (Rider).

| Carpeta | Proyecto |
|---------|----------|
| `Bose/` | Simulador de condensación de Bose–Einstein (motor `engine/` + simulador `sim/`). Ver `Bose/README.md`. |
| `Moss/` | Espectroscopía Mössbauer: motor C++ independiente de Python y de Nexus (`engine/`) e interfaz en C# que sustituye a Interactive_Moss (`sim/Moss.App`, en curso). Ver `Moss/README.md` y `Moss/docs/interfaz.md`. |

## Licencia

[MIT](LICENSE) © 2026 Juan José García Gil. Los componentes y datos de terceros conservan su propia licencia: ver [`AVISOS_TERCEROS.md`](AVISOS_TERCEROS.md).
