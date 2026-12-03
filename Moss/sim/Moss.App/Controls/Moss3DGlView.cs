using System.Runtime.InteropServices;
using System.Text;
using Avalonia.OpenGL;
using Avalonia.OpenGL.Controls;
using Moss.App.Layers;

namespace Moss.App.Controls;

/// <summary>
/// Superficie de Mössbauer 3D en GPU (OpenGL 3.3 / GLES 3.0), con la estructura de
/// <c>GlVolumeView</c> de Bose: funciones cargadas con GetProcAddress, un programa con dos modos
/// (superficie iluminada con la escala de color, o líneas de color fijo) y prueba de profundidad.
/// La malla y las líneas las prepara <see cref="Moss3DLayer"/>; aquí solo se suben cuando cambian.
/// Encima va <see cref="Moss3DView"/> con los ejes, las etiquetas y el ratón.
/// </summary>
public sealed unsafe class Moss3DGlView : OpenGlControlBase
{
    private const uint GL_ARRAY_BUFFER = 0x8892, GL_ELEMENT_ARRAY_BUFFER = 0x8893, GL_STATIC_DRAW = 0x88E4;
    private const uint GL_TRIANGLES = 4, GL_LINES = 1, GL_UNSIGNED_INT = 0x1405, GL_FLOAT = 0x1406;
    private const uint GL_COMPILE_STATUS = 0x8B81, GL_LINK_STATUS = 0x8B82;
    private const uint GL_FRAGMENT_SHADER = 0x8B30, GL_VERTEX_SHADER = 0x8B31;
    private const uint GL_COLOR_BUFFER_BIT = 0x4000, GL_DEPTH_BUFFER_BIT = 0x0100, GL_FRAMEBUFFER = 0x8D40;
    private const uint GL_DEPTH_TEST = 0x0B71, GL_BLEND = 0x0BE2, GL_CULL_FACE = 0x0B44, GL_POLYGON_OFFSET_FILL = 0x8037;
    private const uint GL_LEQUAL = 0x0203, GL_RENDERER = 0x1F01, GL_VERSION = 0x1F02, GL_DEPTH_BITS = 0x0D56;

    private delegate* unmanaged<int, int, int, int, void> _viewport;
    private delegate* unmanaged<float, float, float, float, void> _clearColor;
    private delegate* unmanaged<uint, void> _clear, _enable, _disable, _depthFunc;
    private delegate* unmanaged<byte, void> _depthMask;
    private delegate* unmanaged<float, float, void> _polygonOffset;
    private delegate* unmanaged<uint, uint> _createShader;
    private delegate* unmanaged<uint, int, byte**, int*, void> _shaderSource;
    private delegate* unmanaged<uint, void> _compileShader, _linkProgram, _useProgram, _deleteProgram, _deleteShader;
    private delegate* unmanaged<uint, uint, int*, void> _getShaderiv, _getProgramiv;
    private delegate* unmanaged<uint, int, int*, byte*, void> _getShaderInfoLog, _getProgramInfoLog;
    private delegate* unmanaged<uint> _createProgram;
    private delegate* unmanaged<uint, uint, void> _attachShader, _bindBuffer, _bindFramebuffer;
    private delegate* unmanaged<uint, byte*, int> _getUniformLocation;
    private delegate* unmanaged<int, int, void> _uniform1i;
    private delegate* unmanaged<int, float, float, float, void> _uniform3f;
    private delegate* unmanaged<int, int, byte, float*, void> _uniformMatrix4fv;
    private delegate* unmanaged<int, uint*, void> _genVertexArrays, _genBuffers, _deleteVertexArrays, _deleteBuffers;
    private delegate* unmanaged<uint, void> _bindVertexArray, _enableVertexAttribArray;
    private delegate* unmanaged<uint, nint, void*, uint, void> _bufferData;
    private delegate* unmanaged<uint, int, uint, byte, int, void*, void> _vertexAttribPointer;
    private delegate* unmanaged<uint, int, int, void> _drawArrays;
    private delegate* unmanaged<uint, int, uint, void*, void> _drawElements;
    private delegate* unmanaged<uint, int*, void> _getIntegerv;
    private delegate* unmanaged<uint, byte*> _getString;

    private uint _prog, _surfVao, _surfVbo, _surfEbo, _lineVao, _lineVbo;
    private long _meshVersion = -1, _lineVersion = -1;
    private int _indexCount, _lineCount;
    private readonly Dictionary<string, int> _loc = new();

    public Moss3DLayer? Layer { get; set; }
    public bool IsReady { get; private set; }
    public string Renderer { get; private set; } = "";
    /// <summary>Tras inicializar OpenGL: (éxito, descripción o error).</summary>
    public event Action<bool, string>? GlInitialized;

    private static nint Load(GlInterface gl, string name)
    {
        var p = gl.GetProcAddress(name);
        if (p == IntPtr.Zero) throw new InvalidOperationException($"OpenGL: falta {name}");
        return p;
    }

    protected override void OnOpenGlInit(GlInterface gl)
    {
        try
        {
            _viewport = (delegate* unmanaged<int, int, int, int, void>)Load(gl, "glViewport");
            _clearColor = (delegate* unmanaged<float, float, float, float, void>)Load(gl, "glClearColor");
            _clear = (delegate* unmanaged<uint, void>)Load(gl, "glClear");
            _enable = (delegate* unmanaged<uint, void>)Load(gl, "glEnable");
            _disable = (delegate* unmanaged<uint, void>)Load(gl, "glDisable");
            _depthFunc = (delegate* unmanaged<uint, void>)Load(gl, "glDepthFunc");
            _depthMask = (delegate* unmanaged<byte, void>)Load(gl, "glDepthMask");
            _polygonOffset = (delegate* unmanaged<float, float, void>)Load(gl, "glPolygonOffset");
            _createShader = (delegate* unmanaged<uint, uint>)Load(gl, "glCreateShader");
            _shaderSource = (delegate* unmanaged<uint, int, byte**, int*, void>)Load(gl, "glShaderSource");
            _compileShader = (delegate* unmanaged<uint, void>)Load(gl, "glCompileShader");
            _linkProgram = (delegate* unmanaged<uint, void>)Load(gl, "glLinkProgram");
            _useProgram = (delegate* unmanaged<uint, void>)Load(gl, "glUseProgram");
            _deleteProgram = (delegate* unmanaged<uint, void>)Load(gl, "glDeleteProgram");
            _deleteShader = (delegate* unmanaged<uint, void>)Load(gl, "glDeleteShader");
            _getShaderiv = (delegate* unmanaged<uint, uint, int*, void>)Load(gl, "glGetShaderiv");
            _getProgramiv = (delegate* unmanaged<uint, uint, int*, void>)Load(gl, "glGetProgramiv");
            _getShaderInfoLog = (delegate* unmanaged<uint, int, int*, byte*, void>)Load(gl, "glGetShaderInfoLog");
            _getProgramInfoLog = (delegate* unmanaged<uint, int, int*, byte*, void>)Load(gl, "glGetProgramInfoLog");
            _createProgram = (delegate* unmanaged<uint>)Load(gl, "glCreateProgram");
            _attachShader = (delegate* unmanaged<uint, uint, void>)Load(gl, "glAttachShader");
            _bindBuffer = (delegate* unmanaged<uint, uint, void>)Load(gl, "glBindBuffer");
            _bindFramebuffer = (delegate* unmanaged<uint, uint, void>)Load(gl, "glBindFramebuffer");
            _getUniformLocation = (delegate* unmanaged<uint, byte*, int>)Load(gl, "glGetUniformLocation");
            _uniform1i = (delegate* unmanaged<int, int, void>)Load(gl, "glUniform1i");
            _uniform3f = (delegate* unmanaged<int, float, float, float, void>)Load(gl, "glUniform3f");
            _uniformMatrix4fv = (delegate* unmanaged<int, int, byte, float*, void>)Load(gl, "glUniformMatrix4fv");
            _genVertexArrays = (delegate* unmanaged<int, uint*, void>)Load(gl, "glGenVertexArrays");
            _genBuffers = (delegate* unmanaged<int, uint*, void>)Load(gl, "glGenBuffers");
            _deleteVertexArrays = (delegate* unmanaged<int, uint*, void>)Load(gl, "glDeleteVertexArrays");
            _deleteBuffers = (delegate* unmanaged<int, uint*, void>)Load(gl, "glDeleteBuffers");
            _bindVertexArray = (delegate* unmanaged<uint, void>)Load(gl, "glBindVertexArray");
            _enableVertexAttribArray = (delegate* unmanaged<uint, void>)Load(gl, "glEnableVertexAttribArray");
            _bufferData = (delegate* unmanaged<uint, nint, void*, uint, void>)Load(gl, "glBufferData");
            _vertexAttribPointer = (delegate* unmanaged<uint, int, uint, byte, int, void*, void>)Load(gl, "glVertexAttribPointer");
            _drawArrays = (delegate* unmanaged<uint, int, int, void>)Load(gl, "glDrawArrays");
            _drawElements = (delegate* unmanaged<uint, int, uint, void*, void>)Load(gl, "glDrawElements");
            _getIntegerv = (delegate* unmanaged<uint, int*, void>)Load(gl, "glGetIntegerv");
            _getString = (delegate* unmanaged<uint, byte*>)Load(gl, "glGetString");

            bool es = gl.ContextInfo.Version.Type == GlProfileType.OpenGLES;
            string header = es ? "#version 300 es\nprecision highp float;\n" : "#version 330 core\n";
            _prog = BuildProgram(header + VertexSrc, header + FragmentSrc);

            uint v;
            _genVertexArrays(1, &v); _surfVao = v;
            _genBuffers(1, &v); _surfVbo = v;
            _genBuffers(1, &v); _surfEbo = v;
            _bindVertexArray(_surfVao);
            _bindBuffer(GL_ARRAY_BUFFER, _surfVbo);
            _bindBuffer(GL_ELEMENT_ARRAY_BUFFER, _surfEbo);
            Attributes();
            _genVertexArrays(1, &v); _lineVao = v;
            _genBuffers(1, &v); _lineVbo = v;
            _bindVertexArray(_lineVao);
            _bindBuffer(GL_ARRAY_BUFFER, _lineVbo);
            Attributes();
            _bindVertexArray(0);

            Renderer = $"{Str(_getString(GL_RENDERER))} · {Str(_getString(GL_VERSION))}";
            IsReady = true;
            GlInitialized?.Invoke(true, Renderer);
        }
        catch (Exception ex)
        {
            IsReady = false;
            GlInitialized?.Invoke(false, ex.Message);
        }
    }

    // posición (0), normal o color (1), valor (2): 7 floats por vértice
    private void Attributes()
    {
        const int stride = 7 * sizeof(float);
        _enableVertexAttribArray(0);
        _vertexAttribPointer(0, 3, GL_FLOAT, 0, stride, null);
        _enableVertexAttribArray(1);
        _vertexAttribPointer(1, 3, GL_FLOAT, 0, stride, (void*)(3 * sizeof(float)));
        _enableVertexAttribArray(2);
        _vertexAttribPointer(2, 1, GL_FLOAT, 0, stride, (void*)(6 * sizeof(float)));
    }

    private static string Str(byte* p) => p == null ? "" : Marshal.PtrToStringUTF8((IntPtr)p) ?? "";

    private uint Compile(uint type, string src)
    {
        uint sh = _createShader(type);
        var bytes = Encoding.UTF8.GetBytes(src);
        fixed (byte* b = bytes)
        {
            byte* pb = b;
            int len = bytes.Length;
            _shaderSource(sh, 1, &pb, &len);
        }
        _compileShader(sh);
        int ok;
        _getShaderiv(sh, GL_COMPILE_STATUS, &ok);
        if (ok == 0)
        {
            var log = new byte[4096];
            int n;
            fixed (byte* l = log) _getShaderInfoLog(sh, log.Length, &n, l);
            throw new InvalidOperationException("Shader: " + Encoding.UTF8.GetString(log, 0, Math.Max(0, n)));
        }
        return sh;
    }

    private uint BuildProgram(string vs, string fs)
    {
        uint v = Compile(GL_VERTEX_SHADER, vs), f = Compile(GL_FRAGMENT_SHADER, fs);
        uint p = _createProgram();
        _attachShader(p, v);
        _attachShader(p, f);
        _linkProgram(p);
        int ok;
        _getProgramiv(p, GL_LINK_STATUS, &ok);
        if (ok == 0)
        {
            var log = new byte[4096];
            int n;
            fixed (byte* l = log) _getProgramInfoLog(p, log.Length, &n, l);
            throw new InvalidOperationException("Programa: " + Encoding.UTF8.GetString(log, 0, Math.Max(0, n)));
        }
        _deleteShader(v);
        _deleteShader(f);
        return p;
    }

    private int Loc(string name)
    {
        if (_loc.TryGetValue(name, out var l)) return l;
        var b = Encoding.ASCII.GetBytes(name + "\0");
        fixed (byte* pb = b) l = _getUniformLocation(_prog, pb);
        _loc[name] = l;
        return l;
    }

    protected override void OnOpenGlDeinit(GlInterface gl)
    {
        if (!IsReady) return;
        uint t = _surfVbo; _deleteBuffers(1, &t);
        t = _surfEbo; _deleteBuffers(1, &t);
        t = _lineVbo; _deleteBuffers(1, &t);
        t = _surfVao; _deleteVertexArrays(1, &t);
        t = _lineVao; _deleteVertexArrays(1, &t);
        _deleteProgram(_prog);
        IsReady = false;
        _meshVersion = _lineVersion = -1;
        _loc.Clear();
    }

    /// <summary>Bits del búfer de profundidad del último cuadro (0: sin prueba de profundidad).</summary>
    public int DepthBits { get; private set; } = -1;

    protected override void OnOpenGlRender(GlInterface gl, int fb)
    {
        if (!IsReady) return;
        double scaling = VisualRoot?.RenderScaling ?? 1.0;
        int w = Math.Max(1, (int)(Bounds.Width * scaling)), h = Math.Max(1, (int)(Bounds.Height * scaling));
        _bindFramebuffer(GL_FRAMEBUFFER, (uint)fb);
        _viewport(0, 0, w, h);
        _clearColor(0x10 / 255f, 0x10 / 255f, 0x14 / 255f, 1);
        _depthMask(1);
        _clear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);
        if (DepthBits < 0) { int bits; _getIntegerv(GL_DEPTH_BITS, &bits); DepthBits = bits; }
        var layer = Layer;
        if (layer?.Mesh is not { } mesh || layer.Message != null) return;

        if (mesh.Version != _meshVersion)
        {
            _bindVertexArray(_surfVao);
            _bindBuffer(GL_ARRAY_BUFFER, _surfVbo);
            fixed (float* p = mesh.Vertices) _bufferData(GL_ARRAY_BUFFER, mesh.Vertices.Length * sizeof(float), p, GL_STATIC_DRAW);
            fixed (uint* p = mesh.Indices) _bufferData(GL_ELEMENT_ARRAY_BUFFER, mesh.Indices.Length * sizeof(uint), p, GL_STATIC_DRAW);
            _indexCount = mesh.Indices.Length;
            _meshVersion = mesh.Version;
        }
        if (layer.Lines is { } lines && lines.Version != _lineVersion)
        {
            _bindVertexArray(_lineVao);
            _bindBuffer(GL_ARRAY_BUFFER, _lineVbo);
            fixed (float* p = lines.Vertices) _bufferData(GL_ARRAY_BUFFER, lines.Vertices.Length * sizeof(float), p, GL_STATIC_DRAW);
            _lineCount = lines.Vertices.Length / 7;
            _lineVersion = lines.Version;
        }

        _enable(GL_DEPTH_TEST);
        _depthFunc(GL_LEQUAL);
        _disable(GL_BLEND);
        _disable(GL_CULL_FACE);
        _useProgram(_prog);
        var m = layer.ViewProjection(Bounds.Width, Bounds.Height);
        fixed (float* pm = m) _uniformMatrix4fv(Loc("uMvp"), 1, 0, pm);
        var (f, _, _) = layer.Camera.Basis();
        _uniform3f(Loc("uF"), (float)f.X, (float)f.Y, (float)f.Z);

        // La superficie un poco más atrás, para que las líneas sobre ella no parpadeen
        _enable(GL_POLYGON_OFFSET_FILL);
        _polygonOffset(1.0f, 2.0f);
        _uniform1i(Loc("uMode"), 0);
        _bindVertexArray(_surfVao);
        _drawElements(GL_TRIANGLES, _indexCount, GL_UNSIGNED_INT, null);
        _disable(GL_POLYGON_OFFSET_FILL);

        if (_lineCount > 0)
        {
            _uniform1i(Loc("uMode"), 1);
            _bindVertexArray(_lineVao);
            _drawArrays(GL_LINES, 0, _lineCount);
        }
        _bindVertexArray(0);
        _useProgram(0);
        _disable(GL_DEPTH_TEST);
    }

    private const string VertexSrc = @"
layout(location = 0) in vec3 aPos;
layout(location = 1) in vec3 aAux;     // normal (superficie) o color (líneas)
layout(location = 2) in float aValue;  // absorción normalizada 0–1
uniform mat4 uMvp;
out vec3 vAux;
out float vValue;
void main() {
    vAux = aAux;
    vValue = aValue;
    gl_Position = uMvp * vec4(aPos, 1.0);
}
";

    private const string FragmentSrc = @"
in vec3 vAux;
in float vValue;
uniform int uMode;   // 0 superficie, 1 líneas
uniform vec3 uF;     // dirección de la cámara (hacia la escena)
out vec4 fragColor;

// Escala viridis (ajuste polinómico)
vec3 viridis(float t) {
    t = clamp(t, 0.0, 1.0);
    const vec3 c0 = vec3(0.2777273272234177, 0.005407344544966578, 0.3340998053353061);
    const vec3 c1 = vec3(0.1050930431085774, 1.404613529898575, 1.384590162594685);
    const vec3 c2 = vec3(-0.3308618287255563, 0.214847559468213, 0.09509516302823659);
    const vec3 c3 = vec3(-4.634230498983486, -5.799100973351585, -19.33244095627987);
    const vec3 c4 = vec3(6.228269936347081, 14.17993336680509, 56.69055260068105);
    const vec3 c5 = vec3(4.776384997670288, -13.74514537774601, -65.35303263337234);
    const vec3 c6 = vec3(-5.435455855934631, 4.645852612178535, 26.3124352495832);
    return c0 + t * (c1 + t * (c2 + t * (c3 + t * (c4 + t * (c5 + t * c6)))));
}

void main() {
    if (uMode == 1) { fragColor = vec4(vAux, 1.0); return; }
    vec3 n = normalize(vAux);
    if (dot(n, uF) > 0.0) n = -n;                 // cara de abajo: se ilumina igual
    vec3 L = normalize(vec3(-0.35, -0.55, 0.85));
    float shade = 0.35 + 0.5 * max(0.0, dot(n, L)) + 0.25 * max(0.0, dot(n, -uF));
    vec3 col = viridis(0.08 + 0.92 * pow(clamp(vValue, 0.0, 1.0), 0.6));
    fragColor = vec4(min(col * shade, vec3(1.0)), 1.0);
}
";
}
