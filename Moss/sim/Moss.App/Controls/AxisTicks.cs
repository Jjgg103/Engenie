using System.Globalization;
using Avalonia;
using Avalonia.Media;

namespace Moss.App.Controls;

internal static class AxisTicks
{
    public static readonly Typeface Face = new("Inter");

    /// <summary>Marcas "bonitas" (1, 2, 5 × 10^k) en [min, max].</summary>
    public static List<double> Nice(double min, double max, int target = 6)
    {
        var res = new List<double>();
        if (!(max > min) || !double.IsFinite(min) || !double.IsFinite(max)) return res;
        double raw = (max - min) / Math.Max(1, target);
        double mag = Math.Pow(10, Math.Floor(Math.Log10(raw)));
        double norm = raw / mag;
        double step = (norm < 1.5 ? 1 : norm < 3.5 ? 2 : norm < 7.5 ? 5 : 10) * mag;
        double start = Math.Ceiling(min / step) * step;
        for (double v = start; v <= max + step * 1e-9; v += step)
            res.Add(Math.Abs(v) < step * 1e-9 ? 0 : v);
        return res;
    }

    public static string Format(double v)
    {
        if (v == 0) return "0";
        double a = Math.Abs(v);
        if (a >= 1e5 && a < 1e9) return v.ToString("0", CultureInfo.InvariantCulture);   // cuentas: sin exponente
        if (a >= 1e9 || a < 1e-3) return v.ToString("0.##E+0", CultureInfo.InvariantCulture);
        if (a >= 100) return v.ToString("0", CultureInfo.InvariantCulture);
        if (a >= 10) return v.ToString("0.#", CultureInfo.InvariantCulture);
        if (a >= 1) return v.ToString("0.##", CultureInfo.InvariantCulture);
        return v.ToString("0.###", CultureInfo.InvariantCulture);
    }

    public static string FormatValue(double v)
    {
        if (!double.IsFinite(v)) return "—";
        double a = Math.Abs(v);
        if (a != 0 && (a >= 1e6 || a < 1e-3)) return v.ToString("0.####E+0", CultureInfo.InvariantCulture);
        return v.ToString("G6", CultureInfo.InvariantCulture);
    }

    public static FormattedText Text(string s, double size, IBrush brush, FontWeight weight = FontWeight.Normal)
        => new(s, CultureInfo.CurrentCulture, FlowDirection.LeftToRight,
               new Typeface(Face.FontFamily, FontStyle.Normal, weight), size, brush);

    public static void DrawText(DrawingContext ctx, FormattedText t, Point p) => ctx.DrawText(t, p);
}
