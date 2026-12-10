using System.Diagnostics;
using System.Text.Json;
using System.Text.Json.Nodes;
using Avalonia.Threading;
using Moss.Interop;

namespace Moss.App.Simulation;

/// <summary>Espectro calculado por el motor, listo para dibujar.</summary>
public sealed record SpectrumResult(
    JsonObject Request,
    double[] Velocity, double[] Intensity,
    double[]? ChannelVelocity, double[]? ChannelIntensity,
    double OffResonance, double EffectiveThickness, int Lines,
    double EngineMs, long Sequence, long SubmittedTicks,
    double Area = double.NaN, double? ThicknessScale = null);

/// <summary>
/// Cálculo del espectro en vivo. Cada cambio de un control envía la petición completa con
/// <see cref="Submit"/>. Solo hay un cálculo a la vez, en un hilo aparte: si llegan peticiones
/// mientras calcula, se queda con la última y descarta las intermedias. Así el espectro sigue al
/// control a la velocidad del motor y nunca se acumula retraso.
/// </summary>
public sealed class SpectrumController : IDisposable
{
    private readonly MossEngine _engine;
    private readonly object _lock = new();
    private JsonObject? _pending;
    private long _pendingTicks;
    private bool _busy;
    private long _sequence;
    private bool _disposed;

    public SpectrumController(MossEngine engine) => _engine = engine;

    /// <summary>En el hilo de la interfaz, con cada espectro calculado.</summary>
    public event Action<SpectrumResult>? Computed;

    /// <summary>En el hilo de la interfaz, con el mensaje de error del motor.</summary>
    public event Action<string>? Failed;

    /// <summary>Peticiones descartadas porque llegó otra más nueva antes de calcularlas.</summary>
    public long Skipped { get; private set; }

    public bool IsBusy { get { lock (_lock) return _busy; } }

    public void Submit(JsonObject request)
    {
        lock (_lock)
        {
            if (_disposed) return;
            if (_pending != null) Skipped++;
            _pending = request;
            _pendingTicks = Stopwatch.GetTimestamp();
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
            long ticks;
            lock (_lock)
            {
                if (_pending == null || _disposed) { _busy = false; return; }
                request = _pending;
                ticks = _pendingTicks;
                _pending = null;
            }
            long seq = Interlocked.Increment(ref _sequence);
            var sw = Stopwatch.StartNew();
            try
            {
                var r = _engine.Request(request);
                double ms = sw.Elapsed.TotalMilliseconds;
                var result = Parse(request, r, ms, seq, ticks);
                Dispatcher.UIThread.Post(() => Computed?.Invoke(result));
            }
            catch (Exception ex)
            {
                string msg = ex is MossException ? ex.Message : ex.GetBaseException().Message;
                Dispatcher.UIThread.Post(() => Failed?.Invoke(msg));
            }
        }
    }

    private static SpectrumResult Parse(JsonObject request, JsonNode r, double ms, long seq, long ticks)
    {
        double[] v = r["velocity"]!.Deserialize<double[]>()!;
        double[] y = r["intensity"]!.Deserialize<double[]>()!;
        double[]? cv = null, cy = null;
        if (r["channels"] is JsonObject ch)
        {
            cv = ch["velocity"]!.Deserialize<double[]>();
            cy = ch["intensity"]!.Deserialize<double[]>();
        }
        double off = 1, teff = 0;
        int lines = 0;
        if (r["layer_info"] is JsonArray { Count: > 0 } info)
        {
            // Una sola capa: fuera de resonancia la intensidad es e^(−μd)
            off = Math.Exp(-(info[0]!["electronic_thickness"]?.GetValue<double>() ?? 0));
            teff = info[0]!["effective_thickness"]?.GetValue<double>() ?? 0;
            lines = info[0]!["lines"]?.GetValue<int>() ?? 0;
        }
        // Área ∫(1 − I/I∞) dv y, con target_area, el factor del espesor que la da
        double area = r["area"]?.GetValue<double>() ?? double.NaN;
        double? scale = r["thickness_scale"]?.GetValue<double>();
        return new SpectrumResult(request, v, y, cv, cy, off, teff, lines, ms, seq, ticks, area, scale);
    }

    public void Dispose()
    {
        lock (_lock) { _disposed = true; _pending = null; }
    }
}
