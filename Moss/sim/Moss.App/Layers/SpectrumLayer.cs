using Moss.App.Simulation;

namespace Moss.App.Layers;

/// <summary>El espectro de transmisión frente a la velocidad (o por canal del multicanal).</summary>
public sealed class SpectrumLayer : IMossLayer
{
    public string Name => "Espectro";
    public string Description => "Transmisión frente a la velocidad de la fuente";
    public bool IsAvailable => true;

    public SpectrumResult? Last { get; private set; }

    public void Update(SpectrumResult result) => Last = result;
}
