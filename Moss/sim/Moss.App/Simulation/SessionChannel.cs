using System.Text.Json.Nodes;
using Avalonia.Threading;
using Moss.Interop;

namespace Moss.App.Simulation;

/// <summary>
/// Peticiones a una sesión del editor de componentes (<c>session_*</c>), en orden y de una en una.
/// <list type="bullet">
/// <item><see cref="Submit"/>: un cambio de un control (<c>session_set</c>). Como en
/// <see cref="SpectrumController"/>, si llegan varios mientras el motor calcula, solo se envía el
/// último.</item>
/// <item><see cref="RunAsync"/>: una orden que no se puede descartar (ajustar, añadir, quitar, ligar,
/// restaurar). Antes se envía el cambio pendiente, para que la orden parta del estado de los
/// controles.</item>
/// </list>
/// </summary>
public sealed class SessionChannel : IDisposable
{
    private readonly MossEngine _engine;
    private readonly SemaphoreSlim _gate = new(1, 1);
    private readonly object _lock = new();
    private JsonObject? _pending;
    private bool _looping;
    private bool _disposed;

    public SessionChannel(MossEngine engine) => _engine = engine;

    /// <summary>En el hilo de la interfaz, con el estado tras cada <see cref="Submit"/>.</summary>
    public event Action<JsonNode, double>? Computed;

    /// <summary>En el hilo de la interfaz, con el error del motor de un <see cref="Submit"/>.</summary>
    public event Action<string>? Failed;

    public void Submit(JsonObject request)
    {
        lock (_lock)
        {
            if (_disposed) return;
            _pending = request;
            if (_looping) return;
            _looping = true;
        }
        _ = Task.Run(Loop);
    }

    /// <summary>Quita el cambio pendiente sin enviarlo (al cerrar o cambiar de sesión).</summary>
    public void Discard()
    {
        lock (_lock) _pending = null;
    }

    private async Task Loop()
    {
        while (true)
        {
            await _gate.WaitAsync();
            try
            {
                JsonObject? req;
                lock (_lock)
                {
                    req = _disposed ? null : _pending;
                    _pending = null;
                    if (req == null) { _looping = false; return; }
                }
                Send(req);
            }
            finally { _gate.Release(); }
        }
    }

    // Un session_set; el resultado o el error, en el hilo de la interfaz
    private void Send(JsonObject req)
    {
        var sw = System.Diagnostics.Stopwatch.StartNew();
        try
        {
            var r = _engine.Request(req);
            double ms = sw.Elapsed.TotalMilliseconds;
            Dispatcher.UIThread.Post(() => Computed?.Invoke(r, ms));
        }
        catch (Exception ex)
        {
            string msg = ex is MossException ? ex.Message : ex.GetBaseException().Message;
            Dispatcher.UIThread.Post(() => Failed?.Invoke(msg));
        }
    }

    /// <summary>Envía antes el cambio pendiente; lanza <see cref="MossException"/> si el motor rechaza la orden.</summary>
    public async Task<JsonNode> RunAsync(JsonObject request)
    {
        await _gate.WaitAsync();
        try
        {
            return await Task.Run(() =>
            {
                JsonObject? pending;
                lock (_lock) { pending = _pending; _pending = null; }
                if (pending != null) Send(pending);
                return _engine.Request(request);
            });
        }
        finally { _gate.Release(); }
    }

    public void Dispose()
    {
        lock (_lock) { _disposed = true; _pending = null; }
    }
}
