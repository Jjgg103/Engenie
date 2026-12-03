using System.Diagnostics;
using System.Text.Json;
using System.Text.Json.Nodes;
using Avalonia.Threading;
using Moss.Interop;

namespace Moss.App.Simulation;

/// <summary>Parámetros de un sitio a cada temperatura (de <c>temperature_scan</c>).</summary>
public sealed record ScanSite(double[]? Lamb, double[] Isomer, double[] InternalField, double[] Field, bool[] Oriented);

/// <summary>
/// Superficie I(v, T) de <c>temperature_scan</c>: una fila de <see cref="Intensity"/> por temperatura.
/// <see cref="Absorption"/> es 1 − I/I∞ (I∞ la transmisión fuera de resonancia).
/// </summary>
public sealed record TemperatureScan(
    JsonObject Request, double[] Temperature, double[] Velocity, double[][] Intensity, double Baseline,
    double[] Area, double[] Depth, ScanSite? Site, double EngineMs, long Sequence)
{
    public double Absorption(int t, int v) => 1.0 - Intensity[t][v] / Baseline;
}

/// <summary>
/// Barrido en temperatura en segundo plano, como <see cref="SpectrumController"/>: un cálculo a la
/// vez y, si llegan peticiones mientras calcula, solo la última.
/// </summary>
public sealed class ScanController : IDisposable
{
    private readonly MossEngine _engine;
    private readonly object _lock = new();
    private JsonObject? _pending;
    private bool _busy, _disposed;
    private long _sequence;

    public ScanController(MossEngine engine) => _engine = engine;

    /// <summary>En el hilo de la interfaz.</summary>
    public event Action<TemperatureScan>? Computed;
    public event Action<string>? Failed;

    public bool IsBusy { get { lock (_lock) return _busy; } }

    public void Submit(JsonObject request)
    {
        lock (_lock)
        {
            if (_disposed) return;
            _pending = request;
            if (_busy) return;
            _busy = true;
        }
        _ = Task.Run(Loop);
    }

    private void Loop()
    {
        while (true)
        {
            JsonObject request;
            lock (_lock)
            {
                if (_pending == null || _disposed) { _busy = false; return; }
                request = _pending;
                _pending = null;
            }
            long seq = Interlocked.Increment(ref _sequence);
            var sw = Stopwatch.StartNew();
            try
            {
                var r = _engine.Request(request);
                var scan = Parse(request, r, sw.Elapsed.TotalMilliseconds, seq);
                Dispatcher.UIThread.Post(() => Computed?.Invoke(scan));
            }
            catch (Exception ex)
            {
                string msg = ex is MossException ? ex.Message : ex.GetBaseException().Message;
                Dispatcher.UIThread.Post(() => Failed?.Invoke(msg));
            }
        }
    }

    public static TemperatureScan Parse(JsonObject request, JsonNode r, double ms, long seq)
    {
        double[] Arr(JsonNode? n) => n?.Deserialize<double[]>() ?? Array.Empty<double>();
        var rows = r["intensity"]!.AsArray().Select(Arr).ToArray();
        ScanSite? site = null;
        if (r["sites"] is JsonArray { Count: > 0 } layers && layers[0] is JsonArray { Count: > 0 } sites && sites[0] is JsonObject s)
            site = new ScanSite(s["lamb_moessbauer"] is { } f ? Arr(f) : null, Arr(s["isomer"]), Arr(s["internal_field"]),
                                Arr(s["magnetic_field"]), s["oriented"]?.Deserialize<bool[]>() ?? Array.Empty<bool>());
        return new TemperatureScan(request, Arr(r["temperature"]), Arr(r["velocity"]), rows,
                                   r["baseline"]?.GetValue<double>() ?? 1.0, Arr(r["area"]), Arr(r["depth"]), site, ms, seq);
    }

    public void Dispose()
    {
        lock (_lock) { _disposed = true; _pending = null; }
    }
}
