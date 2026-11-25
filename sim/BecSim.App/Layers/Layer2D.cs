using Avalonia;
using Avalonia.Media.Imaging;
using Avalonia.Platform;
using BecSim.Interop;
using BecSim.Simulation;

namespace BecSim.Layers;

/// <summary>
/// Capa 2D: obtiene del motor una imagen escalar (ocupación, densidad o momentos)
/// y la mapea a la escala de rojos en un <see cref="WriteableBitmap"/>.
/// </summary>
public sealed class Layer2D : IVisualizationLayer
{
    private float[] _buffer = new float[256 * 256];
    private double _lockedMax = double.NaN;

    public string Name => "Capa 2D";
    public string Description => "Plano (x, y); en sistemas 3D se muestra la columna integrada o un corte.";
    public bool IsAvailable => true;
    public override string ToString() => Name;

    public WriteableBitmap? Bitmap { get; private set; }
    public BecImageInfo Info { get; private set; }
    public double ScaleMin { get; private set; }
    public double ScaleMax { get; private set; }
    public bool LogScale { get; private set; }

    public void UnlockScale() => _lockedMax = double.NaN;

    public bool Update(SimulationController controller, LayerViewSettings s)
    {
        if (!controller.TryRender((int)s.View, s.Slice3D, s.Zoom, ref _buffer, out var info)) return false;
        int w = info.Width, h = info.Height;
        if (w <= 0 || h <= 0) return false;
        if (Bitmap == null || Bitmap.PixelSize.Width != w || Bitmap.PixelSize.Height != h)
        {
            Bitmap?.Dispose();
            Bitmap = new WriteableBitmap(new PixelSize(w, h), new Vector(96, 96),
                                         PixelFormat.Bgra8888, AlphaFormat.Premul);
            _lockedMax = double.NaN;
        }

        if (info.Kind == 4) s = s with { LogScale = false, LockScale = false };   // fase: escala lineal [0, 2π]
        double vmax = info.VMax;
        if (s.LockScale)
        {
            if (double.IsNaN(_lockedMax)) _lockedMax = vmax;
            vmax = _lockedMax;
        }
        else _lockedMax = double.NaN;
        if (!(vmax > 0)) vmax = 1;

        double decades = Math.Clamp(s.Decades, 0.5, 12);
        double vmin = s.LogScale ? vmax * Math.Pow(10, -decades) : 0;
        double lmin = Math.Log10(vmin);
        var lut = ColorScale.Lut;

        using (var fb = Bitmap.Lock())
        {
            unsafe
            {
                for (int y = 0; y < h; y++)
                {
                    uint* row = (uint*)((byte*)fb.Address + (long)y * fb.RowBytes);
                    int off = y * w;
                    for (int x = 0; x < w; x++)
                    {
                        double v = _buffer[off + x];
                        double t;
                        if (s.LogScale) t = v > vmin ? (Math.Log10(v) - lmin) / decades : 0;
                        else t = v / vmax;
                        int idx = (int)(Math.Clamp(t, 0, 1) * 255.0 + 0.5);
                        row[x] = lut[idx];
                    }
                }
            }
        }
        Info = info;
        ScaleMin = vmin;
        ScaleMax = vmax;
        LogScale = s.LogScale;
        return true;
    }
}
