using System.Diagnostics;
using BecSim.Interop;

namespace BecSim.Simulation;

public enum EngineMode
{
    GrandCanonical = 0, Canonical = 1, CanonicalSampling = 2, Metropolis = 3, MasterEquation = 4,
    Gillespie = 5, HartreeFock = 6, ClassicalField = 7, GrossPitaevskii = 8,
}
public enum GeometryKind { BoxPeriodic = 0, BoxHard = 1, Harmonic = 2 }

/// <summary>Parámetros estructurales (su cambio reinicia el motor).</summary>
public sealed record SimSettings(
    GeometryKind Geometry, int Dim, int AnisoX, int AnisoY, int AnisoZ,
    EngineMode Mode, double N, double Tol, double Gamma, bool Bosonic, ulong Seed, double A_s = 0.005,
    double Damping = 0.05)
{
    public BecParams ToParams(double tau) => new()
    {
        Geometry = (int)Geometry, Dim = Dim, AnisoX = AnisoX, AnisoY = AnisoY, AnisoZ = AnisoZ,
        Mode = (int)Mode, N = N, Tau = tau, Gamma = Gamma, Tol = Tol, Seed = Seed, Bosonic = Bosonic ? 1 : 0, A_s = A_s,
        Damping = Damping,
    };

    /// <summary>Modos de campo clásico (Monte Carlo o SGPE).</summary>
    public bool IsField => Mode is EngineMode.ClassicalField or EngineMode.GrossPitaevskii;

    public static SimSettings Default => new(GeometryKind.Harmonic, 2, 1, 1, 1, EngineMode.MasterEquation,
                                             5000, 1e-14, 1.0, true, 20261124);
}

/// <summary>
/// Ejecuta el motor en un hilo de fondo: aplica parámetros, la temperatura (con rampa
/// opcional), avanza la simulación y registra el historial de observables.
/// </summary>
public sealed class SimulationController : IDisposable
{
    public const int MaxCanonicalN = 30000;

    private readonly object _engineGate = new();
    private readonly object _stateGate = new();
    private readonly Thread _worker;
    private volatile bool _alive = true;
    private volatile bool _running;
    private BecEngine? _engine;

    private SimSettings _settings;
    private SimSettings? _pending;
    private bool _resetRequested;

    private double _ratio = 0.7;           // T/T_c(N) objetivo
    private double _speed = 20.0;          // unidades de t por segundo
    private bool _rampActive;
    private double _rampFrom, _rampTo, _rampDuration, _rampT0 = double.NaN;

    public History History { get; } = new();
    public double[]? Latest { get; private set; }
    public double TauC { get; private set; } = 1;
    public bool Busy { get; private set; }
    public string Status { get; private set; } = "Iniciando…";
    public string? LastError { get; private set; }

    public SimulationController(SimSettings settings)
    {
        _settings = settings;
        _pending = settings;
        _worker = new Thread(Loop) { IsBackground = true, Name = "BEC engine" };
        _worker.Start();
    }

    public SimSettings Settings { get { lock (_stateGate) return _pending ?? _settings; } }
    public bool Running { get => _running; set => _running = value; }

    public double Speed
    {
        get { lock (_stateGate) return _speed; }
        set { lock (_stateGate) _speed = Math.Max(1e-3, value); }
    }

    /// <summary>T/T_c(N) actual (sigue a la rampa si está activa).</summary>
    public double Ratio
    {
        get { lock (_stateGate) return _ratio; }
        set { lock (_stateGate) { _ratio = Math.Clamp(value, 1e-3, 10); _rampActive = false; } }
    }

    public bool RampActive { get { lock (_stateGate) return _rampActive; } }

    public void StartRamp(double from, double to, double duration)
    {
        lock (_stateGate)
        {
            _rampFrom = from; _rampTo = to; _rampDuration = Math.Max(1e-6, duration);
            _rampT0 = double.NaN;  // se fija con el tiempo de simulación actual
            _rampActive = true;
            _ratio = from;
        }
        _running = true;
    }

    public void StopRamp() { lock (_stateGate) _rampActive = false; }

    public void Apply(SimSettings s) { lock (_stateGate) _pending = s; }

    public void RequestReset() { lock (_stateGate) _resetRequested = true; }

    public void ClearHistory() => History.Clear();

    /// <summary>Render no bloqueante de la capa 2D: devuelve false si el motor está ocupado.</summary>
    public bool TryRender(int view, bool slice3d, double zoom, ref float[] buffer, out BecImageInfo info)
    {
        info = default;
        if (!Monitor.TryEnter(_engineGate, 3)) return false;
        try
        {
            if (_engine == null) return false;
            int need = _engine.Render(view, slice3d, zoom, null, out info);
            if (need > buffer.Length) buffer = new float[need];
            _engine.Render(view, slice3d, zoom, buffer, out info);
            return true;
        }
        finally { Monitor.Exit(_engineGate); }
    }

    /// <summary>Volumen 3D no bloqueante (o campo 2D con Nz = 1 en sistemas d = 2).</summary>
    public bool TryRenderVolume(int view, double zoom, int maxRes, ref float[] buffer, out BecVolumeInfo info)
    {
        info = default;
        if (!Monitor.TryEnter(_engineGate, 3)) return false;
        try
        {
            if (_engine == null) return false;
            int need = _engine.RenderVolume(view, zoom, maxRes, null, out info);
            if (need > buffer.Length) buffer = new float[need];
            _engine.RenderVolume(view, zoom, maxRes, buffer, out info);
            return true;
        }
        finally { Monitor.Exit(_engineGate); }
    }

    public bool TryGetDistribution(DistributionKind kind, out double[] x, out double[] y)
    {
        x = y = Array.Empty<double>();
        if (!Monitor.TryEnter(_engineGate, 3)) return false;
        try
        {
            if (_engine == null) return false;
            int cap = (int)Math.Min(2_000_000, Math.Max(4096, Settings.N + 2));
            (x, y) = _engine.GetDistribution(kind, cap);
            return true;
        }
        finally { Monitor.Exit(_engineGate); }
    }

    private void Loop()
    {
        var sw = Stopwatch.StartNew();
        var last = sw.Elapsed;
        double lastTau = double.NaN;
        while (_alive)
        {
            try
            {
                ApplyPending();
                var now = sw.Elapsed;
                double wall = Math.Min(0.1, (now - last).TotalSeconds);
                last = now;
                if (_engine == null) { Thread.Sleep(20); continue; }

                double simTime = Latest?[(int)Obs.Time] ?? 0.0;
                double ratio, speed;
                lock (_stateGate)
                {
                    if (_rampActive)
                    {
                        if (double.IsNaN(_rampT0)) _rampT0 = simTime;
                        double u = Math.Clamp((simTime - _rampT0) / _rampDuration, 0, 1);
                        _ratio = _rampFrom + (_rampTo - _rampFrom) * u;
                        if (u >= 1) _rampActive = false;
                    }
                    ratio = _ratio;
                    speed = _speed;
                }
                double tau = ratio * TauC;
                bool running = _running;
                bool tauChanged = tau != lastTau;
                if (running || tauChanged)
                {
                    double dt = running ? speed * wall : 0.0;
                    long budget = _settings.Mode switch
                    {
                        EngineMode.Metropolis => 3_000_000,
                        EngineMode.MasterEquation => 20_000,
                        EngineMode.Gillespie => 3_000_000,
                        // modos de campo: ~50 ms por paso para que el render alcance el cerrojo
                        EngineMode.ClassicalField => 600_000,      // actualizaciones de sitio por paso
                        EngineMode.GrossPitaevskii => 1_000_000,   // subpasos × sitios por paso
                        _ => 0,
                    };
                    double[] obs;
                    lock (_engineGate)
                    {
                        Busy = true;
                        _engine.SetTemperature(tau);
                        _engine.Step(dt, budget);
                        obs = _engine.GetObservables();
                        Busy = false;
                    }
                    lastTau = tau;
                    Latest = obs;
                    if (running) History.Add(obs);
                }
                Thread.Sleep(running ? 8 : 20);
            }
            catch (Exception ex)
            {
                LastError = ex.Message;
                Status = "Error: " + ex.Message;
                Busy = false;
                Thread.Sleep(200);
            }
        }
    }

    private void ApplyPending()
    {
        SimSettings? s;
        bool reset;
        lock (_stateGate)
        {
            s = _pending; _pending = null;
            reset = _resetRequested; _resetRequested = false;
        }
        if (s == null && !reset) return;
        Busy = true;
        Status = "Calculando…";
        lock (_engineGate)
        {
            if (s != null)
            {
                if ((s.Mode is EngineMode.Canonical or EngineMode.CanonicalSampling) && s.N > MaxCanonicalN)
                    s = s with { N = MaxCanonicalN };
                double tauGuess = Ratio * TauC;
                bool structural;
                if (_engine == null)
                {
                    _engine = new BecEngine(s.ToParams(tauGuess));
                    structural = true;
                }
                else
                {
                    structural = _engine.SetParams(s.ToParams(tauGuess));
                }
                _settings = s;
                if (structural)
                {
                    TauC = _engine.CriticalTau;
                    // reinicia el estado inicial a la temperatura correcta T = (T/T_c)·T_c(N)
                    _engine.SetTemperature(Ratio * TauC);
                    if (s.Mode is EngineMode.Metropolis or EngineMode.MasterEquation or EngineMode.CanonicalSampling
                        or EngineMode.Gillespie or EngineMode.ClassicalField or EngineMode.GrossPitaevskii)
                        _engine.Reset();
                    History.Clear();
                }
            }
            if (reset)
            {
                _engine!.SetTemperature(Ratio * TauC);
                _engine.Reset();
                History.Clear();
            }
            _engine!.Step(0, 0);
            Latest = _engine.GetObservables();
        }
        Busy = false;
        Status = $"Listo · {BecEngine.Version}";
    }

    public void Dispose()
    {
        _alive = false;
        _worker.Join(2000);
        lock (_engineGate) { _engine?.Dispose(); _engine = null; }
    }
}
