using BecSim.Simulation;

namespace BecSim.Layers;

/// <summary>Vista física que muestra la capa (la interpretación de cada píxel).</summary>
public enum LayerView
{
    States = 0,    // ocupación de estados (n_x, n_y)
    Spatial = 1,   // densidad espacial (columna en 3D)
    Momentum = 2,  // distribución de momentos / tiempo de vuelo
}

/// <summary>Opciones de presentación comunes a todas las capas.</summary>
public sealed record LayerViewSettings(
    LayerView View, bool Slice3D, double Zoom, bool LogScale, double Decades, bool LockScale);

/// <summary>
/// Capa de visualización del simulador. La aplicación está pensada para varias
/// capas (2D y 3D).
/// </summary>
public interface IVisualizationLayer
{
    string Name { get; }
    string Description { get; }
    bool IsAvailable { get; }

    /// <summary>Actualiza la capa con el estado actual del motor. Devuelve true si cambió.</summary>
    bool Update(SimulationController controller, LayerViewSettings settings);
}
