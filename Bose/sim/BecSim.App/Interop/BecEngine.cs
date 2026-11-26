namespace BecSim.Interop;

/// <summary>
/// Envoltorio administrado del motor C++. No es seguro entre hilos: el
/// <see cref="Simulation.SimulationController"/> serializa el acceso.
/// </summary>
public sealed class BecEngine : IDisposable
{
    private IntPtr _h;
    private readonly double[] _obs = new double[(int)Obs.Count];

    public BecEngine(BecParams p)
    {
        BecNative.EnsureLoaded();
        _h = BecNative.bec_create(ref p);
        if (_h == IntPtr.Zero)
            throw new InvalidOperationException("No se pudo crear el motor: " + BecNative.Str(BecNative.bec_last_error()));
    }

    public static string Version => BecNative.Str(BecNative.bec_version());

    /// <returns>true si el estado se reinició.</returns>
    public bool SetParams(BecParams p) => BecNative.bec_set_params(_h, ref p) == 1;
    public void SetTemperature(double tau) => BecNative.bec_set_temperature(_h, tau);
    public void Reset() => BecNative.bec_reset(_h);
    public void Step(double dt, long budget) => BecNative.bec_step(_h, dt, budget);
    public double CriticalTau => BecNative.bec_critical_tau(_h);

    public double[] GetObservables()
    {
        BecNative.bec_get_observables(_h, _obs, _obs.Length);
        return (double[])_obs.Clone();
    }

    public int Render(int view, bool slice3d, double zoom, float[]? buffer, out BecImageInfo info)
        => BecNative.bec_render(_h, view, slice3d ? 1 : 0, zoom, buffer, buffer?.Length ?? 0, out info);

    public int RenderVolume(int view, double zoom, int maxRes, float[]? buffer, out BecVolumeInfo info)
        => BecNative.bec_render_volume(_h, view, zoom, maxRes, buffer, buffer?.Length ?? 0, out info);

    public (double[] x, double[] y) GetDistribution(DistributionKind kind, int capacity)
    {
        var x = new double[capacity];
        var y = new double[capacity];
        int n = BecNative.bec_get_distribution(_h, (int)kind, x, y, capacity);
        Array.Resize(ref x, n);
        Array.Resize(ref y, n);
        return (x, y);
    }

    /// <summary>Curva de equilibrio: devuelve n vectores de observables.</summary>
    public static double[][] Sweep(BecParams p, double tauMin, double tauMax, int n)
    {
        int m = (int)Obs.Count;
        var flat = new double[n * m];
        BecNative.bec_sweep(ref p, tauMin, tauMax, n, flat);
        var res = new double[n][];
        for (int i = 0; i < n; i++) res[i] = flat.AsSpan(i * m, m).ToArray();
        return res;
    }

    public static double[] EstimateTc(BecParams p, double cstar, int npts)
    {
        var o = new double[6];
        BecNative.bec_estimate_tc(ref p, cstar, npts, o);
        return o;
    }

    public void Dispose()
    {
        if (_h != IntPtr.Zero) { BecNative.bec_destroy(_h); _h = IntPtr.Zero; }
    }
}
