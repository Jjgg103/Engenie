using Moss.App.Simulation;

namespace Moss.App.Layers;

/// <summary>Cámara orbital (proyección ortográfica) alrededor del centro de la escena, como la de Bose.</summary>
public sealed class OrbitCamera
{
    public const double DefaultYaw = -1.15, DefaultPitch = 0.55;
    public double Yaw { get; set; } = DefaultYaw;
    public double Pitch { get; set; } = DefaultPitch;
    public double Zoom { get; set; } = 1.0;

    public void Reset() { Yaw = DefaultYaw; Pitch = DefaultPitch; Zoom = 1.0; }

    /// <summary>Base ortonormal: f (hacia la escena), r (derecha), u (arriba); z es la vertical.</summary>
    public (Vec3 F, Vec3 R, Vec3 U) Basis()
    {
        double cp = Math.Cos(Pitch), sp = Math.Sin(Pitch), cy = Math.Cos(Yaw), sy = Math.Sin(Yaw);
        var f = new Vec3(-cp * cy, -cp * sy, -sp);
        var r = Vec3.Cross(f, new Vec3(0, 0, 1)).Normalized();
        return (f, r, Vec3.Cross(r, f));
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
/// Malla de la superficie para OpenGL: 7 floats por vértice (posición, normal, valor 0–1 para el
/// color) y los índices de los triángulos.
/// </summary>
public sealed record SurfaceMesh(float[] Vertices, uint[] Indices, long Version);

/// <summary>Segmentos (GL_LINES): 7 floats por vértice (posición, color, sin usar).</summary>
public sealed record LineSet(float[] Vertices, long Version);

/// <summary>
/// Mössbauer 3D: la superficie de absorción 1 − I/I∞ frente a la velocidad y la temperatura, de la
/// orden <c>temperature_scan</c> del motor. Escena: x = velocidad (−1 a 1), y = temperatura (−1 a 1,
/// de la mínima a la máxima), z = absorción (0 a <see cref="HeightScale"/>, normalizada a su máximo).
/// La dibujan <c>Controls/Moss3DGlView</c> (OpenGL) y, encima, <c>Controls/Moss3DView</c> (ejes,
/// etiquetas, ratón).
/// </summary>
public sealed class Moss3DLayer : IMossLayer
{
    public string Name => "Mössbauer 3D (temperatura)";
    public string Description => "Absorción frente a la velocidad y la temperatura";
    public bool IsAvailable => true;

    public OrbitCamera Camera { get; } = new();

    /// <summary>El último espectro 2D (no lo usa la vista 3D, que tiene su propio barrido).</summary>
    public SpectrumResult? Last { get; private set; }
    public void Update(SpectrumResult result) => Last = result;

    public TemperatureScan? Scan { get; private set; }
    public double MaxAbsorption { get; private set; }
    public SurfaceMesh? Mesh { get; private set; }
    public LineSet? Lines { get; private set; }

    /// <summary>Mensaje en lugar de la superficie (modo Nexus, error, calculando…).</summary>
    public string? Message { get; set; }

    private double _height = 0.8;
    public double HeightScale
    {
        get => _height;
        set { if (value == _height) return; _height = value; Rebuild(); }
    }

    private bool _showSpectra = true;
    public bool ShowSpectra
    {
        get => _showSpectra;
        set { if (value == _showSpectra) return; _showSpectra = value; RebuildLines(); }
    }

    private double _slice = double.NaN;
    /// <summary>La temperatura de los controles físicos: su espectro se resalta sobre la superficie.</summary>
    public double SliceTemperature
    {
        get => _slice;
        set { if (value.Equals(_slice)) return; _slice = value; RebuildLines(); }
    }

    private long _version;

    public void SetScan(TemperatureScan scan)
    {
        Scan = scan;
        double max = 0;
        for (int t = 0; t < scan.Temperature.Length; t++)
            for (int v = 0; v < scan.Velocity.Length; v++) max = Math.Max(max, scan.Absorption(t, v));
        MaxAbsorption = max;
        Rebuild();
    }

    public double TMin => Scan?.Temperature[0] ?? 0;
    public double TMax => Scan?.Temperature[^1] ?? 1;
    public double VMin => Scan?.Velocity[0] ?? -1;
    public double VMax => Scan?.Velocity[^1] ?? 1;

    // ───── Coordenadas de la escena ─────
    public double X(double v) => VMax > VMin ? -1 + 2 * (v - VMin) / (VMax - VMin) : 0;
    public double Y(double t) => TMax > TMin ? -1 + 2 * (t - TMin) / (TMax - TMin) : 0;
    public double Z(double absorption) => MaxAbsorption > 0 ? _height * Math.Max(0, absorption) / MaxAbsorption : 0;

    private void Rebuild()
    {
        BuildMesh();
        RebuildLines();
    }

    private void BuildMesh()
    {
        if (Scan is not { } s || s.Temperature.Length < 2 || s.Velocity.Length < 2) { Mesh = null; return; }
        int nt = s.Temperature.Length, nv = s.Velocity.Length;
        var z = new double[nt, nv];
        var x = s.Velocity.Select(X).ToArray();
        var y = s.Temperature.Select(Y).ToArray();
        for (int t = 0; t < nt; t++)
            for (int v = 0; v < nv; v++) z[t, v] = Z(s.Absorption(t, v));

        var vert = new float[nt * nv * 7];
        for (int t = 0; t < nt; t++)
        {
            int t0 = Math.Max(0, t - 1), t1 = Math.Min(nt - 1, t + 1);
            for (int v = 0; v < nv; v++)
            {
                int v0 = Math.Max(0, v - 1), v1 = Math.Min(nv - 1, v + 1);
                double dzdx = (z[t, v1] - z[t, v0]) / (x[v1] - x[v0]);
                double dzdy = (z[t1, v] - z[t0, v]) / (y[t1] - y[t0]);
                var n = new Vec3(-dzdx, -dzdy, 1).Normalized();
                int k = (t * nv + v) * 7;
                vert[k] = (float)x[v]; vert[k + 1] = (float)y[t]; vert[k + 2] = (float)z[t, v];
                vert[k + 3] = (float)n.X; vert[k + 4] = (float)n.Y; vert[k + 5] = (float)n.Z;
                vert[k + 6] = (float)(_height > 0 ? z[t, v] / _height : 0);
            }
        }
        var idx = new uint[(nt - 1) * (nv - 1) * 6];
        int m = 0;
        for (int t = 0; t < nt - 1; t++)
            for (int v = 0; v < nv - 1; v++)
            {
                uint a = (uint)(t * nv + v), b = a + 1, c = a + (uint)nv, d = c + 1;
                idx[m++] = a; idx[m++] = b; idx[m++] = d;
                idx[m++] = a; idx[m++] = d; idx[m++] = c;
            }
        Mesh = new SurfaceMesh(vert, idx, ++_version);
    }

    private static readonly (float R, float G, float B) FrameColor = (0.55f, 0.55f, 0.60f);
    private static readonly (float R, float G, float B) GridColor = (0.22f, 0.22f, 0.26f);
    private static readonly (float R, float G, float B) SpectrumColor = (0.05f, 0.05f, 0.07f);
    private static readonly (float R, float G, float B) SliceColor = (1.0f, 0.62f, 0.18f);

    /// <summary>Marcas de los ejes (las usan las líneas de la rejilla y las etiquetas).</summary>
    public List<double> VelocityTicks => Controls.AxisTicks.Nice(VMin, VMax, 8);
    public List<double> TemperatureTicks => Controls.AxisTicks.Nice(TMin, TMax, 6);
    public List<double> AbsorptionTicks => Controls.AxisTicks.Nice(0, MaxAbsorption, 4);

    private void RebuildLines()
    {
        if (Scan is not { } s || Mesh == null) { Lines = null; return; }
        var list = new List<float>();
        void Seg(Vec3 a, Vec3 b, (float R, float G, float B) c)
        {
            list.AddRange(new[] { (float)a.X, (float)a.Y, (float)a.Z, c.R, c.G, c.B, 0f });
            list.AddRange(new[] { (float)b.X, (float)b.Y, (float)b.Z, c.R, c.G, c.B, 0f });
        }
        double h = _height;
        // Suelo: rejilla de las marcas y marco
        foreach (double v in VelocityTicks) Seg(new(X(v), -1, 0), new(X(v), 1, 0), GridColor);
        foreach (double t in TemperatureTicks) Seg(new(-1, Y(t), 0), new(1, Y(t), 0), GridColor);
        foreach (double a in AbsorptionTicks.Where(a => a > 0))
        {
            Seg(new(-1, 1, Z(a)), new(1, 1, Z(a)), GridColor);    // pared del fondo (T máxima)
            Seg(new(-1, -1, Z(a)), new(-1, 1, Z(a)), GridColor);  // pared izquierda (v mínima)
        }
        var corners = new[] { new Vec3(-1, -1, 0), new Vec3(1, -1, 0), new Vec3(1, 1, 0), new Vec3(-1, 1, 0) };
        for (int i = 0; i < 4; i++) Seg(corners[i], corners[(i + 1) % 4], FrameColor);
        Seg(new(-1, 1, 0), new(-1, 1, h), FrameColor);
        Seg(new(-1, -1, 0), new(-1, -1, h), FrameColor);
        Seg(new(1, 1, 0), new(1, 1, h), FrameColor);

        // Espectros sobre la superficie (cascada): unos 24
        int nt = s.Temperature.Length, nv = s.Velocity.Length;
        const float lift = 0.004f;
        if (_showSpectra)
        {
            int step = Math.Max(1, (int)Math.Round((nt - 1) / 24.0));
            for (int t = 0; t < nt; t += step) Row(t, SpectrumColor);
            if ((nt - 1) % step != 0) Row(nt - 1, SpectrumColor);
        }
        // La temperatura de los controles físicos, interpolada entre filas
        if (double.IsFinite(_slice) && _slice >= TMin && _slice <= TMax)
        {
            int found = Array.BinarySearch(s.Temperature, _slice);
            int j = Math.Clamp(found >= 0 ? found : ~found - 1, 0, nt - 2);
            double w = (_slice - s.Temperature[j]) / (s.Temperature[j + 1] - s.Temperature[j]);
            double y = Y(_slice);
            for (int v = 0; v < nv - 1; v++)
            {
                double z0 = Z((1 - w) * s.Absorption(j, v) + w * s.Absorption(j + 1, v)) + 2 * lift;
                double z1 = Z((1 - w) * s.Absorption(j, v + 1) + w * s.Absorption(j + 1, v + 1)) + 2 * lift;
                Seg(new(X(s.Velocity[v]), y, z0), new(X(s.Velocity[v + 1]), y, z1), SliceColor);
            }
            Seg(new(-1, y, 0), new(1, y, 0), SliceColor);
        }
        Lines = new LineSet(list.ToArray(), ++_version);

        void Row(int t, (float R, float G, float B) c)
        {
            double y = Y(s.Temperature[t]);
            for (int v = 0; v < nv - 1; v++)
                Seg(new(X(s.Velocity[v]), y, Z(s.Absorption(t, v)) + lift),
                    new(X(s.Velocity[v + 1]), y, Z(s.Absorption(t, v + 1)) + lift), c);
        }
    }

    // ───── Proyección (la misma para OpenGL y para las etiquetas) ─────
    public Vec3 Center => new(0, 0, _height / 2);
    public double Radius => Math.Sqrt(2 + _height * _height / 4);

    /// <summary>Semiancho y semialto visibles (unidades de la escena) para un área de w × h.</summary>
    public (double HalfW, double HalfH) Extent(double w, double h)
    {
        double half = 1.02 * Radius / Math.Max(0.05, Camera.Zoom);
        double aspect = Math.Max(1e-3, w) / Math.Max(1e-3, h);
        return aspect >= 1 ? (half * aspect, half) : (half, half / aspect);
    }

    /// <summary>Matriz de proyección por columnas (glUniformMatrix4fv sin transponer).</summary>
    public float[] ViewProjection(double w, double h)
    {
        var (f, r, u) = Camera.Basis();
        var (hw, hh) = Extent(w, h);
        var c = Center;
        double depth = Radius * 1.05;
        double[,] m =
        {
            { r.X / hw, r.Y / hw, r.Z / hw, -Vec3.Dot(c, r) / hw },
            { u.X / hh, u.Y / hh, u.Z / hh, -Vec3.Dot(c, u) / hh },
            { f.X / depth, f.Y / depth, f.Z / depth, -Vec3.Dot(c, f) / depth },
            { 0, 0, 0, 1 },
        };
        var o = new float[16];
        for (int col = 0; col < 4; col++)
            for (int row = 0; row < 4; row++) o[col * 4 + row] = (float)m[row, col];
        return o;
    }

    /// <summary>Punto de la escena en el área de dibujo (píxeles lógicos, y hacia abajo) y su profundidad.</summary>
    public (double X, double Y, double Depth) Project(Vec3 p, double w, double h)
    {
        var (f, r, u) = Camera.Basis();
        var (hw, hh) = Extent(w, h);
        var d = p - Center;
        double cx = Vec3.Dot(d, r) / hw, cy = Vec3.Dot(d, u) / hh;
        return ((cx + 1) / 2 * w, (1 - cy) / 2 * h, Vec3.Dot(d, f));
    }
}
