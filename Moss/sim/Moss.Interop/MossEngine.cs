using System.Text.Json;
using System.Text.Json.Nodes;

namespace Moss.Interop;

/// <summary>Error que devuelve el motor (<c>"ok": false</c>) o que impide crearlo.</summary>
public sealed class MossException : Exception
{
    public MossException(string message) : base(message) { }
}

/// <summary>
/// El motor Mössbauer en el mismo proceso. Cada petición es un objeto JSON con <c>"command"</c>
/// (docs/protocolo.md): <c>spectrum</c>, <c>fit</c>, <c>prepare</c>, <c>analyze</c>, <c>refine</c>,
/// <c>compare</c> y las de la sesión del editor (<c>session_*</c>). Se puede usar desde varios hilos.
/// </summary>
/// <example>
/// <code>
/// using var moss = new MossEngine();
/// var r = moss.Request(new JsonObject { ["command"] = "spectrum", ["velocity"] = ..., ["layers"] = ... });
/// double[] intensity = r["intensity"]!.Deserialize&lt;double[]&gt;()!;
/// </code>
/// </example>
public sealed class MossEngine : IDisposable
{
    private IntPtr _handle;

    /// <param name="dataDir">Carpeta con los datos; <c>null</c>: <c>$MOSS_DATA</c> o <c>data/</c> junto a la biblioteca.</param>
    public MossEngine(string? dataDir = null)
    {
        MossNative.EnsureLoaded();
        _handle = MossNative.moss_create(dataDir);
        if (_handle == IntPtr.Zero)
            throw new MossException("no se pudo crear el motor Mössbauer: " + MossNative.Utf8(MossNative.moss_last_error()));
    }

    public static string Version
    {
        get { MossNative.EnsureLoaded(); return MossNative.Utf8(MossNative.moss_version()); }
    }

    public string DataDirectory => MossNative.Utf8(MossNative.moss_data_dir(Handle));

    /// <summary>La respuesta completa (<c>{"id", "ok", "result"|"error"}</c>) a una petición en texto JSON.</summary>
    public string RequestJson(string request)
    {
        IntPtr p = MossNative.moss_request(Handle, request);
        if (p == IntPtr.Zero) throw new MossException("el motor no devolvió respuesta");
        try { return MossNative.Utf8(p); }
        finally { MossNative.moss_free(p); }
    }

    /// <summary>El <c>"result"</c> de una petición; lanza <see cref="MossException"/> si el motor da un error.</summary>
    public JsonNode Request(JsonNode request)
    {
        var response = JsonNode.Parse(RequestJson(request.ToJsonString()))!.AsObject();
        if (response["ok"]?.GetValue<bool>() != true)
            throw new MossException(response["error"]?.GetValue<string>() ?? "error desconocido del motor");
        return response["result"]!;
    }

    /// <summary><see cref="Request(JsonNode)"/> en un hilo del grupo, para no bloquear la interfaz (los ajustes y análisis tardan hasta unos segundos).</summary>
    public Task<JsonNode> RequestAsync(JsonNode request, CancellationToken cancel = default)
        => Task.Run(() => Request(request), cancel);

    /// <summary>Petición a partir de un objeto anónimo o un registro (serializado con System.Text.Json).</summary>
    public JsonNode Request(object request) => Request(JsonSerializer.SerializeToNode(request)!);

    private IntPtr Handle => _handle != IntPtr.Zero ? _handle : throw new ObjectDisposedException(nameof(MossEngine));

    public void Dispose()
    {
        if (_handle != IntPtr.Zero)
        {
            MossNative.moss_destroy(_handle);
            _handle = IntPtr.Zero;
        }
        GC.SuppressFinalize(this);
    }

    ~MossEngine() { if (_handle != IntPtr.Zero) MossNative.moss_destroy(_handle); }
}
