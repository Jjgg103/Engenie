using System.Diagnostics;
using Avalonia;
using Avalonia.Controls;
using Avalonia.Input;
using Avalonia.Media;

namespace Moss.App.Controls;

public sealed record PlotSeries(string Name, double[] X, double[] Y, Color Color,
                                bool Dashed = false, double Thickness = 1.8, bool Bars = false, bool Points = false);

/// <summary>
/// Gráfica del espectro (la de PlotView de Bose): se dibuja directamente con el DrawingContext de
/// Avalonia (Skia), sin elementos hijos, así que redibujar 512–2048 puntos cuesta menos de 1 ms.
/// Autoescala, o escala Y fija para que el espectro no salte mientras se mueve un control, y
/// cursor con lectura del valor. Mide lo que tarda cada dibujo (<see cref="LastRenderMs"/>).
/// </summary>
public sealed class SpectrumView : Control
{
    private static readonly IBrush Bg = new SolidColorBrush(Color.FromRgb(0x10, 0x10, 0x14));
    private static readonly IBrush Fg = new SolidColorBrush(Color.FromRgb(0xD8, 0xD8, 0xDC));
    private static readonly IBrush Dim = new SolidColorBrush(Color.FromRgb(0x8A, 0x8A, 0x92));
    private static readonly IPen GridPen = new Pen(new SolidColorBrush(Color.FromArgb(0x30, 0xFF, 0xFF, 0xFF)), 1);
    private static readonly IBrush AxisFg = Brushes.White;
    private static readonly IPen AxisPen = new Pen(Brushes.White, 1);
    private static readonly IPen CursorPen = new Pen(new SolidColorBrush(Color.FromArgb(0x90, 0xFF, 0xFF, 0xFF)), 1,
                                                     new DashStyle(new double[] { 3, 3 }, 0));

    private IReadOnlyList<PlotSeries> _series = Array.Empty<PlotSeries>();
    private Point? _pointer;

    public string Title { get; set; } = "";
    public string XLabel { get; set; } = "";
    public string YLabel { get; set; } = "";
    public bool LogY { get; set; }
    public bool LogX { get; set; }
    public string EmptyMessage { get; set; } = "Sin espectro todavía.";

    /// <summary>Si no es null, el eje Y queda fijo en este intervalo.</summary>
    public (double Min, double Max)? FixedY { get; set; }

    /// <summary>Si no es null, el eje X queda fijo en este intervalo (el de velocidades pedido).</summary>
    public (double Min, double Max)? FixedX { get; set; }

    /// <summary>Intervalo Y del último dibujo (para fijarlo).</summary>
    public (double Min, double Max) LastY { get; private set; }

    /// <summary>Tiempo del último dibujo (ms) y aviso tras cada uno.</summary>
    public double LastRenderMs { get; private set; }
    public event Action<double>? Rendered;

    public IReadOnlyList<PlotSeries> Series
    {
        get => _series;
        set { _series = value; InvalidateVisual(); }
    }

    protected override void OnPointerMoved(PointerEventArgs e)
    {
        base.OnPointerMoved(e);
        _pointer = e.GetPosition(this);
        InvalidateVisual();
    }

    protected override void OnPointerExited(PointerEventArgs e)
    {
        base.OnPointerExited(e);
        _pointer = null;
        InvalidateVisual();
    }

    private double TX(double x) => LogX ? (x > 0 ? Math.Log10(x) : double.NaN) : x;
    private double TY(double y) => LogY ? (y > 0 ? Math.Log10(y) : double.NaN) : y;

    public override void Render(DrawingContext ctx)
    {
        var sw = Stopwatch.StartNew();
        RenderPlot(ctx);
        LastRenderMs = sw.Elapsed.TotalMilliseconds;
        Rendered?.Invoke(LastRenderMs);
    }

    private void RenderPlot(DrawingContext ctx)
    {
        var b = Bounds;
        ctx.FillRectangle(Bg, new Rect(b.Size));
        const double left = 78, right = 20, top = 40, bottom = 52;
        var area = new Rect(left, top, Math.Max(10, b.Width - left - right), Math.Max(10, b.Height - top - bottom));
        ctx.DrawText(AxisTicks.Text(Title, 14, Fg, FontWeight.SemiBold), new Point(left, 12));

        // límites
        double x0 = double.PositiveInfinity, x1 = double.NegativeInfinity;
        double y0 = double.PositiveInfinity, y1 = double.NegativeInfinity;
        foreach (var s in _series)
        {
            int n = Math.Min(s.X.Length, s.Y.Length);
            for (int i = 0; i < n; i++)
            {
                double x = TX(s.X[i]), y = TY(s.Y[i]);
                if (!double.IsFinite(x) || !double.IsFinite(y)) continue;
                if (x < x0) x0 = x;
                if (x > x1) x1 = x;
                if (y < y0) y0 = y;
                if (y > y1) y1 = y;
            }
        }
        if (!double.IsFinite(x0) || !double.IsFinite(y0))
        {
            ctx.DrawRectangle(null, AxisPen, area);
            var m = AxisTicks.Text(EmptyMessage, 13, Dim);
            ctx.DrawText(m, new Point(area.X + area.Width / 2 - m.Width / 2, area.Y + area.Height / 2 - m.Height / 2));
            return;
        }
        if (FixedX is { } fx && fx.Max > fx.Min) { x0 = TX(fx.Min); x1 = TX(fx.Max); }
        bool fixedY = FixedY is { } fy0 && fy0.Max > fy0.Min;
        if (x1 <= x0) { double c = x0; x0 = c - 0.5 * Math.Max(1e-12, Math.Abs(c) * 0.05 + 1e-9); x1 = c + (c - x0); }
        if (y1 <= y0) { double c = y0; double d = Math.Max(Math.Abs(c) * 0.05, 1e-9); y0 = c - d; y1 = c + d; }
        else { double pad = (y1 - y0) * 0.06; y0 -= pad; y1 += pad; }
        if (fixedY) { y0 = TY(FixedY!.Value.Min); y1 = TY(FixedY.Value.Max); }
        LastY = (y0, y1);

        // Margen izquierdo según el ancho de las etiquetas del eje Y (cuentas de 7 cifras)
        double labelW = 0;
        foreach (var t in AxisTicks.Nice(y0, y1, Math.Max(2, (int)(area.Height / 55))))
            labelW = Math.Max(labelW, AxisTicks.Text(LogY ? AxisTicks.Format(Math.Pow(10, t)) : AxisTicks.Format(t), 11, AxisFg).Width);
        if (labelW + 36 > area.X)
            area = new Rect(labelW + 36, area.Y, Math.Max(10, b.Width - labelW - 36 - right), area.Height);

        double SX(double x) => area.X + (TX(x) - x0) / (x1 - x0) * area.Width;
        double SY(double y) => area.Bottom - (TY(y) - y0) / (y1 - y0) * area.Height;

        // rejilla y marcas
        foreach (var t in AxisTicks.Nice(x0, x1, Math.Max(2, (int)(area.Width / 90))))
        {
            double x = area.X + (t - x0) / (x1 - x0) * area.Width;
            ctx.DrawLine(GridPen, new Point(x, area.Y), new Point(x, area.Bottom));
            var ft = AxisTicks.Text(LogX ? AxisTicks.Format(Math.Pow(10, t)) : AxisTicks.Format(t), 11, AxisFg);
            ctx.DrawText(ft, new Point(x - ft.Width / 2, area.Bottom + 6));
        }
        foreach (var t in AxisTicks.Nice(y0, y1, Math.Max(2, (int)(area.Height / 55))))
        {
            double y = area.Bottom - (t - y0) / (y1 - y0) * area.Height;
            ctx.DrawLine(GridPen, new Point(area.X, y), new Point(area.Right, y));
            var ft = AxisTicks.Text(LogY ? AxisTicks.Format(Math.Pow(10, t)) : AxisTicks.Format(t), 11, AxisFg);
            ctx.DrawText(ft, new Point(area.X - 8 - ft.Width, y - ft.Height / 2));
        }
        ctx.DrawRectangle(null, AxisPen, area);
        var xl = AxisTicks.Text(XLabel, 12, Fg);
        ctx.DrawText(xl, new Point(area.X + area.Width / 2 - xl.Width / 2, area.Bottom + 26));
        var yl = AxisTicks.Text(YLabel, 12, Fg);
        using (ctx.PushTransform(Matrix.CreateRotation(-Math.PI / 2) *
                                 Matrix.CreateTranslation(10, area.Y + area.Height / 2 + yl.Width / 2)))
            ctx.DrawText(yl, new Point(0, 0));

        // series
        using (ctx.PushClip(area))
        {
            foreach (var s in _series)
            {
                int n = Math.Min(s.X.Length, s.Y.Length);
                if (n == 0) continue;
                var brush = new SolidColorBrush(s.Color);
                var pen = new Pen(brush, s.Thickness, s.Dashed ? new DashStyle(new double[] { 5, 4 }, 0) : null,
                                  lineJoin: PenLineJoin.Round);
                if (s.Points)
                {
                    // Datos medidos: un punto por canal
                    double r = s.Thickness;
                    for (int i = 0; i < n; i++)
                    {
                        double px = SX(s.X[i]), py = SY(s.Y[i]);
                        if (!double.IsFinite(px) || !double.IsFinite(py)) continue;
                        ctx.FillRectangle(brush, new Rect(px - r, py - r, 2 * r, 2 * r));
                    }
                    continue;
                }
                if (s.Bars)
                {
                    double baseY = LogY ? area.Bottom : Math.Clamp(SY(0), area.Y, area.Bottom);
                    int stride = Math.Max(1, n / (int)Math.Max(50, area.Width));
                    for (int i = 0; i < n; i += stride)
                    {
                        double px = SX(s.X[i]), py = SY(s.Y[i]);
                        if (!double.IsFinite(px) || !double.IsFinite(py)) continue;
                        ctx.DrawLine(pen, new Point(px, baseY), new Point(px, py));
                    }
                    continue;
                }
                int step = Math.Max(1, n / 6000);
                var geo = new StreamGeometry();
                using (var g = geo.Open())
                {
                    bool open = false;
                    for (int i = 0; i < n; i += step)
                    {
                        double px = SX(s.X[i]), py = SY(s.Y[i]);
                        if (!double.IsFinite(px) || !double.IsFinite(py)) { if (open) { g.EndFigure(false); open = false; } continue; }
                        var p = new Point(px, py);
                        if (!open) { g.BeginFigure(p, false); open = true; }
                        else g.LineTo(p);
                    }
                    if (open) g.EndFigure(false);
                }
                ctx.DrawGeometry(null, pen, geo);
                if (n == 1)
                    ctx.DrawEllipse(brush, null, new Point(SX(s.X[0]), SY(s.Y[0])), 3, 3);
            }
        }

        // leyenda
        double ly = area.Y + 8;
        foreach (var s in _series)
        {
            if (string.IsNullOrEmpty(s.Name)) continue;
            var ft = AxisTicks.Text(s.Name, 11, Fg);
            double lx = area.Right - ft.Width - 34;
            var pen = new Pen(new SolidColorBrush(s.Color), 2, s.Dashed ? new DashStyle(new double[] { 4, 3 }, 0) : null);
            ctx.FillRectangle(new SolidColorBrush(Color.FromArgb(0xB0, 0x10, 0x10, 0x14)),
                              new Rect(lx - 6, ly - 2, ft.Width + 38, ft.Height + 4));
            if (s.Points)
                ctx.FillRectangle(new SolidColorBrush(s.Color), new Rect(lx + 7, ly + ft.Height / 2 - 3, 6, 6));
            else
                ctx.DrawLine(pen, new Point(lx, ly + ft.Height / 2), new Point(lx + 20, ly + ft.Height / 2));
            ctx.DrawText(ft, new Point(lx + 26, ly));
            ly += ft.Height + 6;
        }

        // cursor: punto más cercano de la primera serie
        if (_pointer is { } pp && area.Contains(pp) && _series.Count > 0)
        {
            var s = _series[0];
            int n = Math.Min(s.X.Length, s.Y.Length);
            int best = -1;
            double bestD = double.MaxValue;
            for (int i = 0; i < n; i++)
            {
                double px = SX(s.X[i]), py = SY(s.Y[i]);
                if (!double.IsFinite(px) || !double.IsFinite(py)) continue;
                double d = Math.Abs(px - pp.X) + 0.1 * Math.Abs(py - pp.Y);
                if (d < bestD) { bestD = d; best = i; }
            }
            if (best >= 0)
            {
                var p = new Point(SX(s.X[best]), SY(s.Y[best]));
                ctx.DrawLine(CursorPen, new Point(p.X, area.Y), new Point(p.X, area.Bottom));
                ctx.DrawLine(CursorPen, new Point(area.X, p.Y), new Point(area.Right, p.Y));
                ctx.DrawEllipse(new SolidColorBrush(s.Color), null, p, 4, 4);
                var txt = AxisTicks.Text($"x = {AxisTicks.FormatValue(s.X[best])}\ny = {AxisTicks.FormatValue(s.Y[best])}", 11, Fg);
                double tx = p.X + 10 + txt.Width > area.Right ? p.X - 10 - txt.Width : p.X + 10;
                double ty = Math.Max(area.Y, p.Y - txt.Height - 8);
                ctx.FillRectangle(new SolidColorBrush(Color.FromArgb(0xD0, 0x20, 0x20, 0x26)),
                                  new Rect(tx - 4, ty - 2, txt.Width + 8, txt.Height + 4));
                ctx.DrawText(txt, new Point(tx, ty));
            }
        }
    }
}
