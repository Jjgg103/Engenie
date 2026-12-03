using System.Globalization;
using Avalonia;
using Avalonia.Controls;
using Avalonia.Input;
using Avalonia.Media;
using Moss.App.Layers;

namespace Moss.App.Controls;

/// <summary>
/// Capa de encima de <see cref="Moss3DGlView"/>: ejes con sus marcas y títulos (proyectados con la
/// misma matriz que la superficie), barra de color, textos y el ratón (arrastrar: girar; rueda: zoom;
/// doble clic: vista inicial). Sin OpenGL o sin barrido, muestra el mensaje.
/// </summary>
public sealed class Moss3DView : Control
{
    private static readonly IBrush Fg = new SolidColorBrush(Color.FromRgb(0xD8, 0xD8, 0xDC));
    private static readonly IBrush Dim = new SolidColorBrush(Color.FromRgb(0x8A, 0x8A, 0x92));
    private static readonly IBrush Slice = new SolidColorBrush(Color.FromRgb(0xFF, 0x9E, 0x2E));
    private static readonly IPen TickPen = new Pen(new SolidColorBrush(Color.FromArgb(0x90, 0xFF, 0xFF, 0xFF)), 1);
    private static readonly CultureInfo Inv = CultureInfo.InvariantCulture;

    public Moss3DLayer? Layer { get; set; }

    /// <summary>Texto de cabecera (material, tiempos), lo pone la ventana.</summary>
    public string Info { get; set; } = "";

    /// <summary>Mensaje cuando OpenGL no está disponible.</summary>
    public string? GlError { get; set; }

    /// <summary>La cámara cambió: hay que volver a dibujar la superficie.</summary>
    public event Action? CameraChanged;

    private Point? _drag;

    protected override void OnPointerPressed(PointerPressedEventArgs e)
    {
        base.OnPointerPressed(e);
        if (Layer == null) return;
        if (e.ClickCount == 2)
        {
            Layer.Camera.Reset();
            Changed();
            return;
        }
        _drag = e.GetPosition(this);
        e.Pointer.Capture(this);
    }

    protected override void OnPointerMoved(PointerEventArgs e)
    {
        base.OnPointerMoved(e);
        if (_drag is not { } p0 || Layer == null) return;
        var p = e.GetPosition(this);
        Layer.Camera.Yaw -= (p.X - p0.X) * 0.008;
        Layer.Camera.Pitch = Math.Clamp(Layer.Camera.Pitch + (p.Y - p0.Y) * 0.008, -0.2, 1.55);
        _drag = p;
        Changed();
    }

    protected override void OnPointerReleased(PointerReleasedEventArgs e)
    {
        base.OnPointerReleased(e);
        _drag = null;
        e.Pointer.Capture(null);
    }

    protected override void OnPointerWheelChanged(PointerWheelEventArgs e)
    {
        base.OnPointerWheelChanged(e);
        if (Layer == null) return;
        Layer.Camera.Zoom = Math.Clamp(Layer.Camera.Zoom * Math.Pow(1.12, e.Delta.Y), 0.4, 8);
        Changed();
        e.Handled = true;
    }

    private void Changed()
    {
        InvalidateVisual();
        CameraChanged?.Invoke();
    }

    public override void Render(DrawingContext ctx)
    {
        double w = Bounds.Width, h = Bounds.Height;
        ctx.FillRectangle(Brushes.Transparent, new Rect(Bounds.Size));   // recibe el ratón
        var layer = Layer;
        string? message = GlError ?? layer?.Message ?? (layer?.Mesh == null ? "Calculando el barrido en temperatura…" : null);
        if (message != null || layer?.Scan is not { } scan)
        {
            var t = AxisTicks.Text("Mössbauer 3D", 22, Fg, FontWeight.SemiBold);
            var s = AxisTicks.Text(message ?? "", 13, Dim);
            s.MaxTextWidth = Math.Max(100, w - 80);
            s.TextAlignment = TextAlignment.Center;
            ctx.DrawText(t, new Point((w - t.Width) / 2, h / 2 - t.Height - 10));
            ctx.DrawText(s, new Point((w - s.Width) / 2, h / 2 + 4));
            return;
        }

        (double X, double Y, double D) P(double x, double y, double z) => layer.Project(new Vec3(x, y, z), w, h);
        void Label(string text, (double X, double Y, double D) at, IBrush brush, double size = 11, FontWeight weight = FontWeight.Normal)
        {
            var ft = AxisTicks.Text(text, size, brush, weight);
            ctx.DrawText(ft, new Point(at.X - ft.Width / 2, at.Y - ft.Height / 2));
        }
        void Tick((double X, double Y, double D) a, (double X, double Y, double D) b) =>
            ctx.DrawLine(TickPen, new Point(a.X, a.Y), new Point(b.X, b.Y));

        // Eje de velocidad en el borde del suelo más cercano a la cámara (T mínima o máxima)
        double yEdge = P(0, -1, 0).D < P(0, 1, 0).D ? -1 : 1;
        foreach (double v in layer.VelocityTicks)
        {
            double x = layer.X(v);
            Tick(P(x, yEdge, 0), P(x, yEdge * 1.05, 0));
            Label(AxisTicks.Format(v), P(x, yEdge * 1.12, 0), Fg);
        }
        Label("Velocidad (mm/s)", P(0, yEdge * 1.36, 0), Dim, 12);

        // Eje de temperatura en el borde lateral más cercano
        double xEdge = P(-1, 0, 0).D < P(1, 0, 0).D ? -1 : 1;
        foreach (double T in layer.TemperatureTicks)
        {
            double y = layer.Y(T);
            Tick(P(xEdge, y, 0), P(xEdge * 1.05, y, 0));
            Label(AxisTicks.Format(T), P(xEdge * 1.13, y, 0), Fg);
        }
        Label("Temperatura (K)", P(xEdge * 1.36, 0, 0), Dim, 12);

        // Eje de absorción en la arista vertical que queda más a la izquierda en pantalla
        var corners = new[] { (-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0) };
        var (cx, cy) = corners.OrderBy(c => P(c.Item1, c.Item2, 0).X).First();
        foreach (double a in layer.AbsorptionTicks)
        {
            double z = layer.Z(a);
            var at = P(cx, cy, z);
            ctx.DrawLine(TickPen, new Point(at.X - 5, at.Y), new Point(at.X, at.Y));
            var ft = AxisTicks.Text(AxisTicks.Format(a), 11, Fg);
            ctx.DrawText(ft, new Point(at.X - 8 - ft.Width, at.Y - ft.Height / 2));
        }
        var top = P(cx, cy, layer.HeightScale);
        var axisTitle = AxisTicks.Text("Absorción 1 − I/I∞", 12, Dim);
        ctx.DrawText(axisTitle, new Point(Math.Max(4, top.X - axisTitle.Width / 2), top.Y - axisTitle.Height - 8));

        // Temperatura de los controles: etiqueta del corte
        if (double.IsFinite(layer.SliceTemperature) && layer.SliceTemperature >= layer.TMin && layer.SliceTemperature <= layer.TMax)
        {
            double y = layer.Y(layer.SliceTemperature);
            Label(layer.SliceTemperature.ToString("0", Inv) + " K", P(xEdge * 1.24, y, 0), Slice, 11, FontWeight.SemiBold);
        }

        // Cabecera, barra de color y ayuda
        var title = AxisTicks.Text("Mössbauer 3D: absorción frente a velocidad y temperatura", 14, Fg, FontWeight.SemiBold);
        ctx.DrawText(title, new Point(16, 10));
        if (Info.Length > 0) ctx.DrawText(AxisTicks.Text(Info, 11.5, Dim), new Point(16, 32));
        DrawColorBar(ctx, layer, w, h);
        var hint = AxisTicks.Text("Arrastrar: girar · rueda: zoom · doble clic: vista inicial", 11, Dim);
        ctx.DrawText(hint, new Point(16, h - hint.Height - 8));
    }

    private static void DrawColorBar(DrawingContext ctx, Moss3DLayer layer, double w, double h)
    {
        double barH = Math.Min(220, h * 0.4), x = w - 58, y = 64;
        var stops = new GradientStops();
        for (int i = 0; i <= 16; i++)
        {
            double offset = i / 16.0;   // en orden creciente (si no, Skia no lo dibuja): arriba el máximo
            stops.Add(new GradientStop(ColorAt(1 - offset), offset));
        }
        var brush = new LinearGradientBrush
        {
            StartPoint = new RelativePoint(0, 0, RelativeUnit.Relative),
            EndPoint = new RelativePoint(0, 1, RelativeUnit.Relative),
            GradientStops = stops,
        };
        ctx.FillRectangle(brush, new Rect(x, y, 12, barH));
        ctx.DrawRectangle(TickPen, new Rect(x, y, 12, barH));
        foreach (double a in layer.AbsorptionTicks)
        {
            if (layer.MaxAbsorption <= 0) break;
            double yy = y + barH * (1 - a / layer.MaxAbsorption);
            ctx.DrawLine(TickPen, new Point(x + 12, yy), new Point(x + 16, yy));
            var ft = AxisTicks.Text(AxisTicks.Format(a), 10, Fg);
            ctx.DrawText(ft, new Point(x + 18, yy - ft.Height / 2));
        }
    }

    /// <summary>El color de la superficie para una absorción normalizada f (el del shader).</summary>
    public static Color ColorAt(double f)
    {
        double t = 0.08 + 0.92 * Math.Pow(Math.Clamp(f, 0, 1), 0.6);
        double[] c0 = { 0.2777273272234177, 0.005407344544966578, 0.3340998053353061 };
        double[] c1 = { 0.1050930431085774, 1.404613529898575, 1.384590162594685 };
        double[] c2 = { -0.3308618287255563, 0.214847559468213, 0.09509516302823659 };
        double[] c3 = { -4.634230498983486, -5.799100973351585, -19.33244095627987 };
        double[] c4 = { 6.228269936347081, 14.17993336680509, 56.69055260068105 };
        double[] c5 = { 4.776384997670288, -13.74514537774601, -65.35303263337234 };
        double[] c6 = { -5.435455855934631, 4.645852612178535, 26.3124352495832 };
        byte Ch(int i)
        {
            double v = c0[i] + t * (c1[i] + t * (c2[i] + t * (c3[i] + t * (c4[i] + t * (c5[i] + t * c6[i])))));
            return (byte)Math.Round(255 * Math.Clamp(v, 0, 1));
        }
        return Color.FromRgb(Ch(0), Ch(1), Ch(2));
    }
}
