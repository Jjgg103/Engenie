using Avalonia;
using Avalonia.Controls;
using Avalonia.Media;
using Avalonia.Media.Imaging;
using BecSim.Layers;

namespace BecSim.Controls;

/// <summary>
/// Muestra la capa 2D: imagen en escala de rojos con ejes físicos, barra de color y rótulos.
/// </summary>
public sealed class HeatmapView : Control
{
    private static readonly IBrush Fg = new SolidColorBrush(Color.FromRgb(0xD8, 0xD8, 0xDC));
    private static readonly IBrush Dim = new SolidColorBrush(Color.FromRgb(0x8A, 0x8A, 0x92));
    private static readonly IBrush Bg = new SolidColorBrush(Color.FromRgb(0x0B, 0x0B, 0x0E));
    private static readonly IBrush AxisFg = Brushes.White;
    private static readonly IPen AxisPen = new Pen(Brushes.White, 1);
    private static WriteableBitmap? _colorbar;
    private static int _colorbarVersion = -1;

    /// <summary>Barra de color vertical (1×256) de la escala activa.</summary>
    public static WriteableBitmap ColorbarBitmap
    {
        get
        {
            if (_colorbar == null || _colorbarVersion != ColorScale.Version)
            {
                _colorbar = BuildColorbar();
                _colorbarVersion = ColorScale.Version;
            }
            return _colorbar;
        }
    }

    public Layer2D? Layer { get; set; }
    public string Title { get; set; } = "";
    public string Subtitle { get; set; } = "";
    public string XLabel { get; set; } = "x";
    public string YLabel { get; set; } = "y";
    public string ValueLabel { get; set; } = "";
    public bool Smooth { get; set; }
    public string Message { get; set; } = "";

    private static WriteableBitmap BuildColorbar()
    {
        var bmp = new WriteableBitmap(new PixelSize(1, 256), new Vector(96, 96),
                                      Avalonia.Platform.PixelFormat.Bgra8888, Avalonia.Platform.AlphaFormat.Premul);
        using var fb = bmp.Lock();
        unsafe
        {
            for (int y = 0; y < 256; y++)
            {
                uint* row = (uint*)((byte*)fb.Address + (long)y * fb.RowBytes);
                row[0] = ColorScale.Lut[255 - y];
            }
        }
        return bmp;
    }

    public override void Render(DrawingContext ctx)
    {
        var b = Bounds;
        ctx.FillRectangle(Bg, new Rect(b.Size));
        const double left = 64, right = 104, top = 54, bottom = 50;
        var area = new Rect(left, top, Math.Max(10, b.Width - left - right), Math.Max(10, b.Height - top - bottom));

        ctx.DrawText(AxisTicks.Text(Title, 15, Fg, FontWeight.SemiBold), new Point(left, 10));
        ctx.DrawText(AxisTicks.Text(Subtitle, 12, Dim), new Point(left, 31));

        var layer = Layer;
        var bmp = layer?.Bitmap;
        if (layer == null || bmp == null)
        {
            ctx.DrawText(AxisTicks.Text(string.IsNullOrEmpty(Message) ? "Esperando al motor…" : Message, 14, Dim),
                         new Point(area.X + 20, area.Y + 20));
            return;
        }
        var info = layer.Info;
        double xr = info.XMax - info.XMin, yr = info.YMax - info.YMin;
        if (!(xr > 0) || !(yr > 0)) return;

        // conservar la relación de aspecto física
        double scale = Math.Min(area.Width / xr, area.Height / yr);
        double w = xr * scale, h = yr * scale;
        var img = new Rect(area.X + (area.Width - w) / 2, area.Y + (area.Height - h) / 2, w, h);

        using (ctx.PushRenderOptions(new RenderOptions
               {
                   BitmapInterpolationMode = Smooth ? BitmapInterpolationMode.HighQuality : BitmapInterpolationMode.None,
               }))
        {
            ctx.DrawImage(bmp, new Rect(0, 0, bmp.PixelSize.Width, bmp.PixelSize.Height), img);
        }
        ctx.DrawRectangle(null, AxisPen, img);

        // ejes
        foreach (var t in AxisTicks.Nice(info.XMin, info.XMax, Math.Max(2, (int)(w / 80))))
        {
            double x = img.X + (t - info.XMin) / xr * w;
            ctx.DrawLine(AxisPen, new Point(x, img.Bottom), new Point(x, img.Bottom + 5));
            var ft = AxisTicks.Text(AxisTicks.Format(t), 11, AxisFg);
            ctx.DrawText(ft, new Point(x - ft.Width / 2, img.Bottom + 7));
        }
        foreach (var t in AxisTicks.Nice(info.YMin, info.YMax, Math.Max(2, (int)(h / 60))))
        {
            double y = img.Bottom - (t - info.YMin) / yr * h;
            ctx.DrawLine(AxisPen, new Point(img.X - 5, y), new Point(img.X, y));
            var ft = AxisTicks.Text(AxisTicks.Format(t), 11, AxisFg);
            ctx.DrawText(ft, new Point(img.X - 8 - ft.Width, y - ft.Height / 2));
        }
        var xl = AxisTicks.Text(XLabel, 12, Fg);
        ctx.DrawText(xl, new Point(img.X + w / 2 - xl.Width / 2, img.Bottom + 26));
        var yl = AxisTicks.Text(YLabel, 12, Fg);
        using (ctx.PushTransform(Matrix.CreateRotation(-Math.PI / 2) *
                                 Matrix.CreateTranslation(12, img.Y + h / 2 + yl.Width / 2)))
            ctx.DrawText(yl, new Point(0, 0));

        // barra de color
        var cb = new Rect(img.Right + 18, img.Y, 16, h);
        using (ctx.PushRenderOptions(new RenderOptions { BitmapInterpolationMode = BitmapInterpolationMode.HighQuality }))
            ctx.DrawImage(ColorbarBitmap, new Rect(0, 0, 1, 256), cb);
        ctx.DrawRectangle(null, AxisPen, cb);
        if (layer.LogScale && layer.ScaleMin > 0)
        {
            double l0 = Math.Log10(layer.ScaleMin), l1 = Math.Log10(layer.ScaleMax);
            for (int k = (int)Math.Ceiling(l0); k <= Math.Floor(l1); k++)
            {
                double y = cb.Bottom - (k - l0) / (l1 - l0) * h;
                ctx.DrawLine(AxisPen, new Point(cb.Right, y), new Point(cb.Right + 4, y));
                var ft = AxisTicks.Text(AxisTicks.Format(Math.Pow(10, k)), 10, AxisFg);
                ctx.DrawText(ft, new Point(cb.Right + 6, y - ft.Height / 2));
            }
        }
        else
        {
            foreach (var t in AxisTicks.Nice(0, layer.ScaleMax, 5))
            {
                double y = cb.Bottom - t / layer.ScaleMax * h;
                ctx.DrawLine(AxisPen, new Point(cb.Right, y), new Point(cb.Right + 4, y));
                var ft = AxisTicks.Text(AxisTicks.Format(t), 10, AxisFg);
                ctx.DrawText(ft, new Point(cb.Right + 6, y - ft.Height / 2));
            }
        }
        var vl = AxisTicks.Text(ValueLabel, 11, Dim);
        ctx.DrawText(vl, new Point(Math.Min(cb.X - 4, b.Width - vl.Width - 4), cb.Y - 18));
    }
}
