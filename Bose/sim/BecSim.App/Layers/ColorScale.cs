using Avalonia.Media;

namespace BecSim.Layers;

/// <summary>
/// Escala de color de las capas: negro → tono oscuro → tono → tono claro → blanco.
/// Por defecto es la escala de rojos; el usuario puede elegir cualquier color base.
/// </summary>
public static class ColorScale
{
    /// <summary>Color base de la escala por defecto (rojo).</summary>
    public static readonly Color DefaultColor = Color.FromRgb(0xF8, 0x34, 0x22);

    private static readonly (double t, byte r, byte g, byte b)[] DefaultStops =
    {
        (0.00,   6,   0,   0),
        (0.18,  48,   0,   2),
        (0.38, 120,   4,   6),
        (0.58, 196,  16,  12),
        (0.76, 248,  52,  34),
        (0.90, 255, 140, 110),
        (1.00, 255, 238, 228),
    };

    private static (double t, byte r, byte g, byte b)[] _stops = DefaultStops;
    private static uint[] _lut = BuildLut(DefaultStops);

    /// <summary>Tabla de 256 colores BGRA (alfa 255) de la escala activa.</summary>
    public static uint[] Lut => _lut;
    public static Color BaseColor { get; private set; } = DefaultColor;
    public static bool IsDefault => ReferenceEquals(_stops, DefaultStops);
    /// <summary>Se incrementa con cada cambio de escala.</summary>
    public static int Version { get; private set; }
    public static event Action? Changed;

    /// <summary>Restablece la escala de rojos por defecto.</summary>
    public static void Reset() => Apply(DefaultStops, DefaultColor);

    /// <summary>Construye una escala monocroma a partir del color elegido.</summary>
    public static void SetFromColor(Color c)
    {
        double r = c.R / 255.0, g = c.G / 255.0, b = c.B / 255.0;
        double m = Math.Max(r, Math.Max(g, b));
        if (m < 1e-6) { r = g = b = 1; m = 1; }
        r /= m; g /= m; b /= m;   // brillo máximo, mismo tono
        (double t, byte, byte, byte) S(double t, double k, double white)
        {
            byte Ch(double v) => (byte)Math.Round(255 * Math.Clamp(v * k * (1 - white) + white, 0, 1));
            return (t, Ch(r), Ch(g), Ch(b));
        }
        var stops = new[]
        {
            S(0.00, 0.03, 0), S(0.18, 0.20, 0), S(0.38, 0.48, 0), S(0.58, 0.78, 0),
            S(0.76, 1.00, 0), S(0.90, 1.00, 0.45), S(1.00, 1.00, 0.9),
        };
        Apply(stops, c);
    }

    private static void Apply((double, byte, byte, byte)[] stops, Color baseColor)
    {
        _stops = stops;
        _lut = BuildLut(stops);
        BaseColor = baseColor;
        Version++;
        Changed?.Invoke();
    }

    private static uint[] BuildLut((double t, byte r, byte g, byte b)[] stops)
    {
        var lut = new uint[256];
        for (int i = 0; i < 256; i++)
        {
            var c = Evaluate(stops, i / 255.0);
            lut[i] = 0xFF000000u | ((uint)c.R << 16) | ((uint)c.G << 8) | c.B;
        }
        return lut;
    }

    public static Color Evaluate(double t) => Evaluate(_stops, t);

    private static Color Evaluate((double t, byte r, byte g, byte b)[] stops, double t)
    {
        t = Math.Clamp(t, 0, 1);
        for (int k = 1; k < stops.Length; k++)
        {
            if (t <= stops[k].t)
            {
                var a = stops[k - 1];
                var b = stops[k];
                double u = (t - a.t) / (b.t - a.t);
                return Color.FromRgb((byte)Math.Round(a.r + (b.r - a.r) * u),
                                     (byte)Math.Round(a.g + (b.g - a.g) * u),
                                     (byte)Math.Round(a.b + (b.b - a.b) * u));
            }
        }
        var l = stops[^1];
        return Color.FromRgb(l.r, l.g, l.b);
    }
}
