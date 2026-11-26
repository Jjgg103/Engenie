using Avalonia;
using Avalonia.Controls;
using Avalonia.Input;
using Avalonia.Media;
using Avalonia.Media.Imaging;
using BecSim.Layers;

namespace BecSim.Controls;

/// <summary>
/// Vista de la capa 3D: muestra el render de <see cref="Layer3D"/>, dibuja la caja de referencia
/// con sus ejes y gestiona la cámara (arrastrar = rotar, rueda = acercar, doble clic = restablecer).
/// </summary>
public sealed class VolumeView : Control
{
    private static readonly IBrush Fg = new SolidColorBrush(Color.FromRgb(0xD8, 0xD8, 0xDC));
    private static readonly IBrush Dim = new SolidColorBrush(Color.FromRgb(0x8A, 0x8A, 0x92));
    private static readonly IBrush Bg = new SolidColorBrush(Color.FromRgb(0x0B, 0x0B, 0x0E));
    private static readonly IPen BoxPen = new Pen(new SolidColorBrush(Color.FromArgb(0x70, 0xB0, 0xB0, 0xC0)), 1);
    private static readonly IBrush AxisFg = Brushes.White;
    private static readonly IPen AxisPen = new Pen(Brushes.White, 1);
    private Point? _drag;
    private const double Left = 20, Right = 104, Top = 54, Bottom = 34;

    public Layer3D? Layer { get; set; }
    /// <summary>Fondo, títulos, barra de color y ayuda.</summary>
    public bool ShowChrome { get; set; } = true;
    /// <summary>Imagen del render en CPU (con GPU la dibuja <see cref="GlVolumeView"/>).</summary>
    public bool ShowImage { get; set; } = true;
    /// <summary>Caja de referencia y ejes (y gestión del ratón).</summary>
    public bool ShowOverlay { get; set; } = true;
    public string Title { get; set; } = "";
    public string Subtitle { get; set; } = "";
    public string[] AxisNames { get; set; } = { "x", "y", "z" };
    /// <summary>Fracción de la resolución de pantalla usada para el trazado de rayos.</summary>
    public double RenderScale { get; set; } = 0.6;
    public event Action? CameraChanged;

    public const double MarginLeft = Left, MarginTop = Top, MarginRight = Right, MarginBottom = Bottom;

    private Rect ImageArea => new(Left, Top, Math.Max(10, Bounds.Width - Left - Right), Math.Max(10, Bounds.Height - Top - Bottom));

    protected override void OnSizeChanged(SizeChangedEventArgs e)
    {
        base.OnSizeChanged(e);
        UpdateTarget();
    }

    public void UpdateTarget()
    {
        if (Layer == null) return;
        var a = ImageArea;
        if (Layer.UseGpu)
        {
            Layer.TargetSize = new PixelSize(Math.Max(16, (int)a.Width), Math.Max(16, (int)a.Height));
            return;
        }
        double k = RenderScale;
        double max = 640;
        double s = Math.Min(k, max / Math.Max(a.Width, a.Height));
        Layer.TargetSize = new PixelSize(Math.Max(16, (int)(a.Width * s)), Math.Max(16, (int)(a.Height * s)));
    }

    protected override void OnPointerPressed(PointerPressedEventArgs e)
    {
        base.OnPointerPressed(e);
        if (e.ClickCount == 2 && Layer != null)
        {
            Layer.Camera.Reset();
            CameraChanged?.Invoke();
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
        Layer.Camera.Pitch = Math.Clamp(Layer.Camera.Pitch + (p.Y - p0.Y) * 0.008, -1.55, 1.55);
        _drag = p;
        CameraChanged?.Invoke();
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
        Layer.Camera.Zoom = Math.Clamp(Layer.Camera.Zoom * Math.Pow(1.12, e.Delta.Y), 0.3, 12);
        CameraChanged?.Invoke();
        e.Handled = true;
    }

    public override void Render(DrawingContext ctx)
    {
        var b = Bounds;
        var area = ImageArea;
        var layer = Layer;
        if (ShowChrome)
        {
            ctx.FillRectangle(Bg, new Rect(b.Size));
            ctx.DrawText(AxisTicks.Text(Title, 15, Fg, FontWeight.SemiBold), new Point(64, 10));
            ctx.DrawText(AxisTicks.Text(Subtitle, 12, Dim), new Point(64, 31));
        }
        else
        {
            ctx.FillRectangle(Brushes.Transparent, new Rect(b.Size));   // recibe el ratón
        }
        if (layer == null || !layer.HasData)
        {
            if (ShowChrome)
                ctx.DrawText(AxisTicks.Text("Esperando al motor…", 14, Dim), new Point(area.X + 40, area.Y + 20));
            return;
        }
        var bmp = layer.Bitmap;
        if (ShowImage && !layer.UseGpu && bmp != null)
        {
            using (ctx.PushRenderOptions(new RenderOptions { BitmapInterpolationMode = BitmapInterpolationMode.HighQuality }))
                ctx.DrawImage(bmp, new Rect(0, 0, bmp.PixelSize.Width, bmp.PixelSize.Height), area);
        }
        if (ShowOverlay) DrawOverlay(ctx, layer, area);
        if (ShowChrome) DrawChrome(ctx, layer, area, b);
    }

    private void DrawOverlay(DrawingContext ctx, Layer3D layer, Rect area)
    {
        double sx = area.Width / Math.Max(1, layer.RenderWidth), sy = area.Height / Math.Max(1, layer.RenderHeight);
        Point P(Vec3 v)
        {
            var q = layer.Project(v);
            return new Point(area.X + q.X * sx, area.Y + q.Y * sy);
        }
        var h = layer.HalfBox;
        var corners = new Vec3[8];
        for (int i = 0; i < 8; i++)
            corners[i] = new Vec3((i & 1) != 0 ? h.X : -h.X, (i & 2) != 0 ? h.Y : -h.Y, (i & 4) != 0 ? h.Z : -h.Z);
        using (ctx.PushClip(area))
        {
            for (int i = 0; i < 8; i++)
                for (int k = 0; k < 3; k++)
                {
                    int j = i | (1 << k);
                    if (j != i) ctx.DrawLine(BoxPen, P(corners[i]), P(corners[j]));
                }
            // ejes (en blanco) desde la esquina (−,−,−)
            var origin = corners[0];
            var ends = new[] { corners[1], corners[2], corners[4] };
            var pen = new Pen(AxisFg, 2);
            for (int k = 0; k < 3; k++)
            {
                if (layer.IsHeightfield && k == 2) continue;
                ctx.DrawLine(pen, P(origin), P(origin + (ends[k] - origin) * 0.25));
                var lbl = AxisTicks.Text(AxisNames[k], 12, AxisFg, FontWeight.SemiBold);
                var pe = P(ends[k]);
                ctx.DrawText(lbl, new Point(pe.X + 4, pe.Y - lbl.Height / 2));
            }
        }
    }

    private void DrawChrome(DrawingContext ctx, Layer3D layer, Rect area, Rect b)
    {
        string hint = "Arrastrar: rotar · Rueda: acercar · Doble clic: restablecer cámara" +
                      (layer.UseGpu ? "   ·   render: GPU" : "   ·   render: CPU");
        ctx.DrawText(AxisTicks.Text(hint, 11, Dim), new Point(area.X + 8, area.Bottom + 8));
        var cb = new Rect(area.Right + 18, area.Y, 16, area.Height);
        using (ctx.PushRenderOptions(new RenderOptions { BitmapInterpolationMode = BitmapInterpolationMode.HighQuality }))
            ctx.DrawImage(HeatmapView.ColorbarBitmap, new Rect(0, 0, 1, 256), cb);
        ctx.DrawRectangle(null, AxisPen, cb);
        if (layer.LogScale && layer.ScaleMin > 0 && layer.ScaleMax > layer.ScaleMin)
        {
            double l0 = Math.Log10(layer.ScaleMin), l1 = Math.Log10(layer.ScaleMax);
            for (int k = (int)Math.Ceiling(l0); k <= Math.Floor(l1); k++)
            {
                double y = cb.Bottom - (k - l0) / (l1 - l0) * cb.Height;
                ctx.DrawLine(AxisPen, new Point(cb.Right, y), new Point(cb.Right + 4, y));
                var ft = AxisTicks.Text(AxisTicks.Format(Math.Pow(10, k)), 10, AxisFg);
                ctx.DrawText(ft, new Point(cb.Right + 6, y - ft.Height / 2));
            }
        }
        else if (layer.ScaleMax > 0)
        {
            foreach (var t in AxisTicks.Nice(0, layer.ScaleMax, 5))
            {
                double y = cb.Bottom - t / layer.ScaleMax * cb.Height;
                ctx.DrawLine(AxisPen, new Point(cb.Right, y), new Point(cb.Right + 4, y));
                var ft = AxisTicks.Text(AxisTicks.Format(t), 10, AxisFg);
                ctx.DrawText(ft, new Point(cb.Right + 6, y - ft.Height / 2));
            }
        }
        var vl = AxisTicks.Text(layer.ScaleLabel, 11, Dim);
        ctx.DrawText(vl, new Point(Math.Min(cb.X - 4, b.Width - vl.Width - 4), cb.Y - 18));
    }
}
