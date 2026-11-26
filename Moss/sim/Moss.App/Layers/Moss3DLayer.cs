using Moss.App.Simulation;

namespace Moss.App.Layers;

/// <summary>
/// Mössbauer 3D: reservado para una versión posterior. Ya recibe cada espectro con la petición
/// completa (isótopo, capas, sitios, campo y EFG con sus ángulos), que es lo que necesitará la
/// escena 3D. Para implementarla:
/// <list type="number">
/// <item>poner <see cref="IsAvailable"/> a true y guardar aquí lo que la escena necesite;</item>
/// <item>sustituir el dibujo de <c>Controls/Moss3DView</c> (o añadir un control OpenGL como
/// <c>GlVolumeView</c> de Bose);</item>
/// <item>añadir sus controles a la sección «Mössbauer 3D» del panel izquierdo
/// (<c>Views/MainWindow.axaml</c>), que solo se ve con esta vista elegida.</item>
/// </list>
/// </summary>
public sealed class Moss3DLayer : IMossLayer
{
    public string Name => "Mössbauer 3D (en desarrollo)";
    public string Description => "Reservado para la vista 3D";
    public bool IsAvailable => false;

    public SpectrumResult? Last { get; private set; }

    public void Update(SpectrumResult result) => Last = result;
}
