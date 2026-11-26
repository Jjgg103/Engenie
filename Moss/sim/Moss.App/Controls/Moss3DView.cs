using Avalonia;
using Avalonia.Controls;
using Avalonia.Media;
using Moss.App.Layers;

namespace Moss.App.Controls;

/// <summary>Marcador de la vista Mössbauer 3D hasta que se implemente (ver <see cref="Moss3DLayer"/>).</summary>
public sealed class Moss3DView : Control
{
    private static readonly IBrush Bg = new SolidColorBrush(Color.FromRgb(0x10, 0x10, 0x14));
    private static readonly IBrush Fg = new SolidColorBrush(Color.FromRgb(0xD8, 0xD8, 0xDC));
    private static readonly IBrush Dim = new SolidColorBrush(Color.FromRgb(0x8A, 0x8A, 0x92));
    private static readonly IPen Frame = new Pen(new SolidColorBrush(Color.FromArgb(0x50, 0xFF, 0xFF, 0xFF)), 1,
                                                 new DashStyle(new double[] { 6, 5 }, 0));

    public Moss3DLayer? Layer { get; set; }

    public override void Render(DrawingContext ctx)
    {
        var b = new Rect(Bounds.Size);
        ctx.FillRectangle(Bg, b);
        var area = b.Deflate(40);
        if (area.Width <= 0 || area.Height <= 0) return;
        ctx.DrawRectangle(null, Frame, area, 8, 8);
        var t = AxisTicks.Text("Mössbauer 3D", 22, Fg, FontWeight.SemiBold);
        var s = AxisTicks.Text("En desarrollo: esta vista se implementará en una versión posterior.", 13, Dim);
        string model = Layer?.Last is { } r
            ? $"Último modelo recibido: {r.Request["isotope"]?.ToString() ?? "—"}, {r.Velocity.Length} puntos"
            : "Aún no ha recibido ningún modelo.";
        var m = AxisTicks.Text(model, 12, Dim);
        double cy = area.Y + area.Height / 2;
        ctx.DrawText(t, new Point(area.X + (area.Width - t.Width) / 2, cy - t.Height - 14));
        ctx.DrawText(s, new Point(area.X + (area.Width - s.Width) / 2, cy));
        ctx.DrawText(m, new Point(area.X + (area.Width - m.Width) / 2, cy + s.Height + 8));
    }
}
