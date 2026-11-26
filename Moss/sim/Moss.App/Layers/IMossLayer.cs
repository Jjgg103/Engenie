using Moss.App.Simulation;

namespace Moss.App.Layers;

/// <summary>
/// Vista del panel derecho, como las capas de Bose. Cada una recibe todos los espectros que
/// calcula el motor (con la petición que los produjo) y decide qué mostrar.
/// </summary>
public interface IMossLayer
{
    string Name { get; }
    string Description { get; }

    /// <summary>false mientras la vista está en desarrollo.</summary>
    bool IsAvailable { get; }

    void Update(SpectrumResult result);
}
