using System.Runtime.InteropServices;
using Avalonia;
using Avalonia.Media.Imaging;
using Avalonia.Platform;
using BecSim.Interop;
using BecSim.Simulation;

namespace BecSim.Layers;

/// <summary>Modo de render volumétrico de la capa 3D.</summary>
public enum Render3DMode
{
    Cloud = 0,         // nube luminosa: emisión–absorción
    Column = 1,        // densidad de columna ∫ρ dl a lo largo de la visual (imagen de absorción)
    MaxIntensity = 2,  // proyección de máxima intensidad
}

/// <summary>Datos listos para subir a la GPU (textura 3D RG16F y parámetros del shader).</summary>
public sealed class GpuVolumeFrame
{
    public Half[] Texels = Array.Empty<Half>();
    public int Nx, Ny, Nz;
    public bool Nearest, LogScale;
    public int Mode;               // 0 nube, 1 columna, 2 MIP, 3 relieve
    public double Decades, ColumnMax, Phys;
    public long Version;
}

/// <summary>Cámara orbital (proyección ortográfica) alrededor del centro de la caja.</summary>
public sealed class Camera3D
{
    public const double DefaultYaw = -0.95, DefaultPitch = 0.42;
    public double Yaw { get; set; } = DefaultYaw;
    public double Pitch { get; set; } = DefaultPitch;
    public double Zoom { get; set; } = 1.0;

    public void Reset() { Yaw = DefaultYaw; Pitch = DefaultPitch; Zoom = 1.0; }

    /// <summary>Base ortonormal de la cámara: f (hacia la escena), r (derecha), u (arriba). z físico = vertical.</summary>
    public (Vec3 f, Vec3 r, Vec3 u) Basis()
    {
        double cp = Math.Cos(Pitch), sp = Math.Sin(Pitch), cy = Math.Cos(Yaw), sy = Math.Sin(Yaw);
        var f = new Vec3(-cp * cy, -cp * sy, -sp);
        var r = Vec3.Cross(f, new Vec3(0, 0, 1)).Normalized();
        var u = Vec3.Cross(r, f);
        return (f, r, u);
    }
}

public readonly record struct Vec3(double X, double Y, double Z)
{
    public static Vec3 operator +(Vec3 a, Vec3 b) => new(a.X + b.X, a.Y + b.Y, a.Z + b.Z);
    public static Vec3 operator -(Vec3 a, Vec3 b) => new(a.X - b.X, a.Y - b.Y, a.Z - b.Z);
    public static Vec3 operator *(Vec3 a, double s) => new(a.X * s, a.Y * s, a.Z * s);
    public static double Dot(Vec3 a, Vec3 b) => a.X * b.X + a.Y * b.Y + a.Z * b.Z;
    public static Vec3 Cross(Vec3 a, Vec3 b) => new(a.Y * b.Z - a.Z * b.Y, a.Z * b.X - a.X * b.Z, a.X * b.Y - a.Y * b.X);
    public double Length => Math.Sqrt(Dot(this, this));
    public Vec3 Normalized() { double l = Length; return l > 0 ? this * (1 / l) : this; }
}

/// <summary>
/// Capa 3D: volumen n(x,y,z) del motor (sistemas d = 3) trazado por rayos en CPU, o
/// relieve 3D de la densidad para sistemas d = 2. La cámara se controla con el ratón.
/// </summary>
public sealed class Layer3D : IVisualizationLayer
{
    private const uint Background = 0xFF0B0B0Eu;

    private float[] _data = new float[72 * 72 * 72];
    private float[] _norm = Array.Empty<float>();      // valor normalizado [0,1] por vóxel
    private uint[] _pixels = Array.Empty<uint>();
    private float[] _accum = Array.Empty<float>();
    private double _lockedMax = double.NaN;

    public string Name => "Capa 3D";
    public string Description => "Volumen 3D (d = 3) o relieve de la densidad (d = 2); arrastre para rotar.";
    public bool IsAvailable => true;
    public override string ToString() => Name;

    public Camera3D Camera { get; } = new();
    public Render3DMode Mode { get; set; } = Render3DMode.Cloud;
    public double HeightScale { get; set; } = 1.0;
    public double Opacity { get; set; } = 1.0;
    public bool AutoRotate { get; set; }
    /// <summary>Si es true, el trazado de rayos lo hace la GPU (<c>GlVolumeView</c>) y aquí sólo se preparan los datos.</summary>
    public bool UseGpu { get; set; }
    public GpuVolumeFrame? GpuFrame { get; private set; }
    public bool HasData { get; private set; }
    public (Vec3 f, Vec3 r, Vec3 u) CameraBasis => _basis;
    public double ScreenHalf => _screenHalf;
    public int RenderWidth => _w;
    public int RenderHeight => _h;
    private float[] _lin = Array.Empty<float>();
    private long _gpuVersion;
    public int VolumeResolution { get; set; } = 72;
    /// <summary>Tamaño de render deseado (lo fija la vista según su tamaño).</summary>
    public PixelSize TargetSize { get; set; } = new(480, 480);

    public WriteableBitmap? Bitmap { get; private set; }
    public BecVolumeInfo Info { get; private set; }
    public bool IsHeightfield => Info.Nz == 1;
    public double ScaleMin { get; private set; }
    public double ScaleMax { get; private set; }
    public bool LogScale { get; private set; }
    public string ScaleLabel { get; private set; } = "";

    // geometría normalizada de la caja (semiejes) y cámara del último render
    public Vec3 HalfBox { get; private set; } = new(1, 1, 1);
    private double _screenHalf = 1;
    private (Vec3 f, Vec3 r, Vec3 u) _basis;
    private int _w, _h;

    public void UnlockScale() => _lockedMax = double.NaN;

    /// <summary>Proyección de un punto de la caja normalizada a coordenadas de píxel del bitmap.</summary>
    public Point Project(Vec3 p)
    {
        double s = Math.Min(_w, _h) / 2.0 / _screenHalf;
        return new Point(_w / 2.0 + Vec3.Dot(p, _basis.r) * s, _h / 2.0 - Vec3.Dot(p, _basis.u) * s);
    }

    public bool Update(SimulationController controller, LayerViewSettings s)
    {
        if (AutoRotate) Camera.Yaw += 0.012;
        bool fresh = controller.TryRenderVolume((int)s.View, s.Zoom, VolumeResolution, ref _data, out var info);
        if (fresh) Info = info;
        else if (!HasData) return false;
        info = Info;
        if (info.Nx <= 0 || info.Ny <= 0 || info.Nz <= 0) return false;
        if (info.Kind == 4) s = s with { LogScale = false, LockScale = false };   // fase: escala lineal [0, 2π]

        int w = Math.Max(16, TargetSize.Width), h = Math.Max(16, TargetSize.Height);
        if (!UseGpu && (Bitmap == null || Bitmap.PixelSize.Width != w || Bitmap.PixelSize.Height != h))
        {
            Bitmap?.Dispose();
            Bitmap = new WriteableBitmap(new PixelSize(w, h), new Vector(96, 96), PixelFormat.Bgra8888, AlphaFormat.Premul);
        }
        _w = w; _h = h;
        if (!UseGpu && _pixels.Length != w * h) { _pixels = new uint[w * h]; _accum = new float[w * h]; }

        // Caja normalizada conservando las proporciones físicas
        double ex = info.XMax - info.XMin, ey = info.YMax - info.YMin, ez = info.ZMax - info.ZMin;
        double L = Math.Max(ex, Math.Max(ey, ez));
        HalfBox = IsHeightfield
            ? new Vec3(ex / Math.Max(ex, ey), ey / Math.Max(ex, ey), 0.45 * HeightScale)
            : new Vec3(ex / L, ey / L, ez / L);
        if (IsHeightfield) Camera.Pitch = Math.Max(Camera.Pitch, 0.12);   // relieve: siempre desde arriba
        _basis = Camera.Basis();
        _screenHalf = HalfBox.Length / Math.Max(0.05, Camera.Zoom);

        double decades = Math.Clamp(s.Decades, 0.5, 12);
        LogScale = s.LogScale;
        bool discrete = info.Kind is 0 or 1;
        int n = info.Nx * info.Ny * info.Nz;

        // Normalización por vóxel (relieve y nube luminosa)
        double vmax = info.VMax;
        if (s.LockScale) { if (double.IsNaN(_lockedMax)) _lockedMax = vmax; vmax = _lockedMax; }
        else _lockedMax = double.NaN;
        if (!(vmax > 0)) vmax = 1;
        if (_norm.Length < n) _norm = new float[n];
        double lmin = Math.Log10(vmax) - decades;
        for (int i = 0; i < n; i++)
        {
            double v = _data[i];
            _norm[i] = (float)(s.LogScale ? (v > 0 ? Math.Clamp((Math.Log10(v) - lmin) / decades, 0, 1) : 0)
                                           : Math.Clamp(v / vmax, 0, 1));
        }

        if (UseGpu)
        {
            PrepareGpu(info, discrete, s, decades, vmax, n);
            HasData = true;
            return true;
        }
        if (IsHeightfield) RenderHeightfield(info, discrete);
        else if (Mode == Render3DMode.Cloud) RenderCloud(info, discrete);
        else RenderProjection(info, discrete, s, decades);

        if (IsHeightfield || Mode == Render3DMode.Cloud)
        {
            ScaleMax = vmax;
            ScaleMin = s.LogScale ? vmax * Math.Pow(10, -decades) : 0;
            ScaleLabel = info.Kind is 0 or 1 ? "partículas/estado" : info.Kind == 4 ? "fase arg ψ" : "densidad";
        }

        using (var fb = Bitmap!.Lock())
        {
            for (int y = 0; y < h; y++)
                Marshal.Copy((int[])(object)_pixels, y * w, fb.Address + y * fb.RowBytes, w);
        }
        HasData = true;
        return true;
    }

    // ───────────── GPU: preparación de la textura y la normalización ─────────────

    private void PrepareGpu(BecVolumeInfo info, bool discrete, LayerViewSettings s, double decades, double vmax, int n)
    {
        var frame = GpuFrame ?? new GpuVolumeFrame();
        if (frame.Texels.Length != 2 * n) frame.Texels = new Half[2 * n];
        if (_lin.Length < n) _lin = new float[n];
        for (int i = 0; i < n; i++)
        {
            float lin = (float)Math.Min(1.0, _data[i] / vmax);
            _lin[i] = lin;
            frame.Texels[2 * i] = (Half)lin;
            frame.Texels[2 * i + 1] = (Half)_norm[i];
        }
        double ex = info.XMax - info.XMin, ey = info.YMax - info.YMin, ez = info.ZMax - info.ZMin;
        frame.Nx = info.Nx; frame.Ny = info.Ny; frame.Nz = info.Nz;
        frame.Nearest = discrete;
        frame.LogScale = s.LogScale;
        frame.Decades = decades;
        frame.Phys = Math.Max(ex, Math.Max(ey, ez)) / 2.0;
        frame.Mode = IsHeightfield ? 3 : (int)Mode;
        frame.Version = ++_gpuVersion;

        ScaleLabel = info.Kind is 0 or 1 ? "partículas/estado" : info.Kind == 4 ? "fase arg ψ" : "densidad";
        if (frame.Mode == 1)
        {
            // máximo de la densidad de columna estimado con un trazado grueso en CPU
            double cmax = EstimateColumnMax(info, discrete, frame.Phys);
            if (s.LockScale) { if (double.IsNaN(_lockedColumn)) _lockedColumn = cmax; cmax = _lockedColumn; }
            else _lockedColumn = double.NaN;
            frame.ColumnMax = cmax > 0 ? cmax : 1;
            ScaleMax = frame.ColumnMax * vmax;
            ScaleLabel = "densidad de columna";
        }
        else
        {
            frame.ColumnMax = 1;
            ScaleMax = vmax;
            if (frame.Mode == 2) ScaleLabel = "máximo de densidad";
        }
        ScaleMin = s.LogScale ? ScaleMax * Math.Pow(10, -decades) : 0;
        GpuFrame = frame;
    }

    private double _lockedColumn = double.NaN;

    private double EstimateColumnMax(BecVolumeInfo info, bool discrete, double phys)
    {
        int nx = info.Nx, ny = info.Ny, nz = info.Nz;
        var b = HalfBox;
        double ds = 2.0 * Math.Max(b.X, Math.Max(b.Y, b.Z)) / (1.6 * Math.Max(nx, Math.Max(ny, nz)));
        const int G = 56;
        double best = 0;
        var lin = _lin;
        object gate = new();
        Parallel.For(0, G, gy =>
        {
            double local = 0;
            for (int gx = 0; gx < G; gx++)
            {
                var (o, d) = Ray((int)((gx + 0.5) * _w / G), (int)((gy + 0.5) * _h / G));
                if (!Slab(o, d, b, out double t0, out double t1)) continue;
                double acc = 0;
                for (double t = t0 + 0.5 * ds; t < t1; t += ds)
                {
                    var p = o + d * t;
                    acc += Sample(lin, nx, ny, nz, (p.X + b.X) / (2 * b.X) * nx - 0.5,
                                  (p.Y + b.Y) / (2 * b.Y) * ny - 0.5, (p.Z + b.Z) / (2 * b.Z) * nz - 0.5, discrete) * ds * phys;
                }
                local = Math.Max(local, acc);
            }
            lock (gate) best = Math.Max(best, local);
        });
        return best;
    }

    // ───────────── utilidades de trazado ─────────────

    private (Vec3 o, Vec3 d) Ray(int px, int py)
    {
        double scale = _screenHalf / (Math.Min(_w, _h) / 2.0);
        double u = (px + 0.5 - _w / 2.0) * scale, v = (_h / 2.0 - py - 0.5) * scale;
        var (f, r, up) = _basis;
        var o = f * (-2.5 * HalfBox.Length) + r * u + up * v;
        return (o, f);
    }

    private static bool Slab(Vec3 o, Vec3 d, Vec3 b, out double t0, out double t1)
    {
        t0 = double.NegativeInfinity; t1 = double.PositiveInfinity;
        Span<double> oo = stackalloc double[] { o.X, o.Y, o.Z };
        Span<double> dd = stackalloc double[] { d.X, d.Y, d.Z };
        Span<double> bb = stackalloc double[] { b.X, b.Y, b.Z };
        for (int i = 0; i < 3; i++)
        {
            if (Math.Abs(dd[i]) < 1e-12)
            {
                if (oo[i] < -bb[i] || oo[i] > bb[i]) return false;
                continue;
            }
            double ta = (-bb[i] - oo[i]) / dd[i], tb = (bb[i] - oo[i]) / dd[i];
            if (ta > tb) (ta, tb) = (tb, ta);
            t0 = Math.Max(t0, ta); t1 = Math.Min(t1, tb);
        }
        return t1 > t0;
    }

    private static float Sample(float[] a, int nx, int ny, int nz, double gx, double gy, double gz, bool nearest)
    {
        if (nearest)
        {
            int ix = Math.Clamp((int)Math.Floor(gx + 0.5), 0, nx - 1);
            int iy = Math.Clamp((int)Math.Floor(gy + 0.5), 0, ny - 1);
            int iz = Math.Clamp((int)Math.Floor(gz + 0.5), 0, nz - 1);
            return a[(iz * ny + iy) * nx + ix];
        }
        gx = Math.Clamp(gx, 0, Math.Max(0, nx - 1.0001));
        gy = Math.Clamp(gy, 0, Math.Max(0, ny - 1.0001));
        gz = Math.Clamp(gz, 0, Math.Max(0, nz - 1.0001));
        int x0 = (int)gx, y0 = (int)gy, z0 = (int)gz;
        double fx = gx - x0, fy = gy - y0, fz = gz - z0;
        int x1 = Math.Min(x0 + 1, nx - 1), y1 = Math.Min(y0 + 1, ny - 1), z1 = Math.Min(z0 + 1, nz - 1);
        double c00 = a[(z0 * ny + y0) * nx + x0] * (1 - fx) + a[(z0 * ny + y0) * nx + x1] * fx;
        double c10 = a[(z0 * ny + y1) * nx + x0] * (1 - fx) + a[(z0 * ny + y1) * nx + x1] * fx;
        double c01 = a[(z1 * ny + y0) * nx + x0] * (1 - fx) + a[(z1 * ny + y0) * nx + x1] * fx;
        double c11 = a[(z1 * ny + y1) * nx + x0] * (1 - fx) + a[(z1 * ny + y1) * nx + x1] * fx;
        return (float)((c00 * (1 - fy) + c10 * fy) * (1 - fz) + (c01 * (1 - fy) + c11 * fy) * fz);
    }

    private static uint Scale(uint c, double k)
    {
        k = Math.Clamp(k, 0, 1);
        uint r = (uint)(((c >> 16) & 0xFF) * k), g = (uint)(((c >> 8) & 0xFF) * k), b = (uint)((c & 0xFF) * k);
        return 0xFF000000u | (r << 16) | (g << 8) | b;
    }

    // ───────────── volúmenes ─────────────

    /// <summary>Nube luminosa: emisión–absorción de adelante hacia atrás sobre el valor normalizado.</summary>
    private void RenderCloud(BecVolumeInfo info, bool discrete)
    {
        int nx = info.Nx, ny = info.Ny, nz = info.Nz;
        var b = HalfBox;
        var lut = ColorScale.Lut;
        double ds = 2.0 * Math.Max(b.X, Math.Max(b.Y, b.Z)) / (1.6 * Math.Max(nx, Math.Max(ny, nz)));
        double kEmit = 14.0 * Opacity, kAbs = 60.0 * Opacity;
        var norm = _norm;
        Parallel.For(0, _h, py =>
        {
            for (int px = 0; px < _w; px++)
            {
                var (o, d) = Ray(px, py);
                double cr = 0, cg = 0, cb = 0, A = 0;
                if (Slab(o, d, b, out double t0, out double t1))
                {
                    for (double t = t0 + 0.5 * ds; t < t1 && A < 0.985; t += ds)
                    {
                        var p = o + d * t;
                        double v = Sample(norm, nx, ny, nz,
                                          (p.X + b.X) / (2 * b.X) * nx - 0.5,
                                          (p.Y + b.Y) / (2 * b.Y) * ny - 0.5,
                                          (p.Z + b.Z) / (2 * b.Z) * nz - 0.5, discrete);
                        if (v <= 0.002) continue;
                        // emisión ∝ v² (la nube térmica brilla) y absorción ∝ v⁶ (sólo el núcleo ocluye)
                        double v3 = v * v * v;
                        double emit = kEmit * v * v * ds;
                        double a = 1 - Math.Exp(-kAbs * v3 * v3 * ds);
                        uint c = lut[(int)(v * 255 + 0.5)];
                        double w = (1 - A) * Math.Max(emit, a);
                        cr += w * ((c >> 16) & 0xFF); cg += w * ((c >> 8) & 0xFF); cb += w * (c & 0xFF);
                        A += (1 - A) * a;
                    }
                }
                // composición sobre el fondo
                double bgR = (Background >> 16) & 0xFF, bgG = (Background >> 8) & 0xFF, bgB = Background & 0xFF;
                uint R = (uint)Math.Min(255, cr + (1 - A) * bgR), G = (uint)Math.Min(255, cg + (1 - A) * bgG),
                     B = (uint)Math.Min(255, cb + (1 - A) * bgB);
                _pixels[py * _w + px] = 0xFF000000u | (R << 16) | (G << 8) | B;
            }
        });
    }

    /// <summary>Densidad de columna o máxima intensidad, mapeadas después con la escala de color.</summary>
    private void RenderProjection(BecVolumeInfo info, bool discrete, LayerViewSettings s, double decades)
    {
        int nx = info.Nx, ny = info.Ny, nz = info.Nz;
        var b = HalfBox;
        double ex = info.XMax - info.XMin, ey = info.YMax - info.YMin, ez = info.ZMax - info.ZMin;
        double phys = Math.Max(ex, Math.Max(ey, ez)) / 2.0;   // longitud física por unidad normalizada
        double ds = 2.0 * Math.Max(b.X, Math.Max(b.Y, b.Z)) / (1.6 * Math.Max(nx, Math.Max(ny, nz)));
        bool mip = Mode == Render3DMode.MaxIntensity;
        var data = _data;
        Parallel.For(0, _h, py =>
        {
            for (int px = 0; px < _w; px++)
            {
                var (o, d) = Ray(px, py);
                double acc = -1;   // -1 = fuera de la caja
                if (Slab(o, d, b, out double t0, out double t1))
                {
                    acc = 0;
                    for (double t = t0 + 0.5 * ds; t < t1; t += ds)
                    {
                        var p = o + d * t;
                        double v = Sample(data, nx, ny, nz,
                                          (p.X + b.X) / (2 * b.X) * nx - 0.5,
                                          (p.Y + b.Y) / (2 * b.Y) * ny - 0.5,
                                          (p.Z + b.Z) / (2 * b.Z) * nz - 0.5, discrete);
                        if (mip) { if (v > acc) acc = v; }
                        else acc += v * ds * phys;
                    }
                }
                _accum[py * _w + px] = (float)acc;
            }
        });
        double vmax = 0;
        foreach (var a in _accum) if (a > vmax) vmax = a;
        if (s.LockScale)
        {
            if (double.IsNaN(_lockedMax)) _lockedMax = vmax;
            vmax = _lockedMax;
        }
        if (!(vmax > 0)) vmax = 1;
        double vmin = s.LogScale ? vmax * Math.Pow(10, -decades) : 0, lmin = Math.Log10(vmin);
        var lut = ColorScale.Lut;
        for (int i = 0; i < _accum.Length; i++)
        {
            double v = _accum[i];
            if (v < 0) { _pixels[i] = Background; continue; }
            double t = s.LogScale ? (v > vmin ? (Math.Log10(v) - lmin) / decades : 0) : v / vmax;
            _pixels[i] = lut[(int)(Math.Clamp(t, 0, 1) * 255 + 0.5)];
        }
        ScaleMax = vmax;
        ScaleMin = vmin;
        ScaleLabel = mip ? "máximo de densidad" : "densidad de columna";
    }

    // ───────────── relieve (sistemas 2D) ─────────────

    private void RenderHeightfield(BecVolumeInfo info, bool discrete)
    {
        // reducción por máximo (conserva el pico del condensado) a ≤ 128 por eje
        int fx = Math.Max(1, (int)Math.Ceiling(info.Nx / 128.0)), fy = Math.Max(1, (int)Math.Ceiling(info.Ny / 128.0));
        int nx = (info.Nx + fx - 1) / fx, ny = (info.Ny + fy - 1) / fy;
        var hgt = new float[nx * ny];
        for (int y = 0; y < info.Ny; y++)
            for (int x = 0; x < info.Nx; x++)
            {
                int k = (y / fy) * nx + x / fx;
                hgt[k] = Math.Max(hgt[k], _norm[y * info.Nx + x]);
            }
        var b = HalfBox;
        var lut = ColorScale.Lut;
        double hz = b.Z;
        double ds = 2.0 * Math.Max(b.X, b.Y) / (2.2 * Math.Max(nx, ny));
        var light = new Vec3(0.45, -0.55, 0.75).Normalized();
        var headl = (_basis.f * -1 + _basis.u * 0.5).Normalized();

        double H(double x, double y)
        {
            double gx = (x + b.X) / (2 * b.X) * nx - 0.5, gy = (y + b.Y) / (2 * b.Y) * ny - 0.5;
            return -hz + 2 * hz * Sample(hgt, nx, ny, 1, gx, gy, 0, discrete);
        }
        double T(double x, double y)
        {
            double gx = (x + b.X) / (2 * b.X) * nx - 0.5, gy = (y + b.Y) / (2 * b.Y) * ny - 0.5;
            return Sample(hgt, nx, ny, 1, gx, gy, 0, discrete);
        }

        Parallel.For(0, _h, py =>
        {
            for (int px = 0; px < _w; px++)
            {
                var (o, d) = Ray(px, py);
                uint col = Background;
                if (Slab(o, d, b, out double t0, out double t1))
                {
                    double tPrev = t0;
                    for (double t = t0; t <= t1 + 1e-9; t += ds)
                    {
                        var p = o + d * t;
                        if (p.Z <= H(p.X, p.Y))
                        {
                            // refinamiento por bisección
                            double lo = tPrev, hi = t;
                            for (int k = 0; k < 6; k++)
                            {
                                double m = 0.5 * (lo + hi);
                                var q = o + d * m;
                                if (q.Z <= H(q.X, q.Y)) hi = m; else lo = m;
                            }
                            var hit = o + d * hi;
                            if (hit.Z < -hz + 1e-3 * hz) { col = 0xFF1E1E24u; break; }   // cara inferior: suelo liso
                            double e = 2.0 * Math.Max(b.X, b.Y) / Math.Max(nx, ny);
                            double dhx = (H(hit.X + e, hit.Y) - H(hit.X - e, hit.Y)) / (2 * e);
                            double dhy = (H(hit.X, hit.Y + e) - H(hit.X, hit.Y - e)) / (2 * e);
                            bool side = Math.Abs(hit.X) > b.X - 1e-6 || Math.Abs(hit.Y) > b.Y - 1e-6;
                            var nrm = side ? new Vec3(Math.Sign(hit.X) * (Math.Abs(hit.X) > b.X - 1e-6 ? 1 : 0),
                                                       Math.Sign(hit.Y) * (Math.Abs(hit.Y) > b.Y - 1e-6 ? 1 : 0), 0).Normalized()
                                           : new Vec3(-dhx, -dhy, 1).Normalized();
                            double shade = 0.28 + 0.52 * Math.Max(0, Vec3.Dot(nrm, light)) + 0.3 * Math.Max(0, Vec3.Dot(nrm, headl));
                            double tv = T(hit.X, hit.Y);
                            col = Scale(lut[(int)(Math.Clamp(tv, 0, 1) * 255 + 0.5)], side ? shade * 0.55 : shade);
                            if (tv < 0.01 && !side) col = Scale(0xFF2A2A30u, shade);   // suelo
                            break;
                        }
                        tPrev = t;
                    }
                }
                _pixels[py * _w + px] = col;
            }
        });
    }
}
