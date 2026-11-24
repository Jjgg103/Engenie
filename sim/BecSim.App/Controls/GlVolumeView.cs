using System.Runtime.InteropServices;
using System.Text;
using Avalonia;
using Avalonia.OpenGL;
using Avalonia.OpenGL.Controls;
using BecSim.Layers;

namespace BecSim.Controls;

/// <summary>
/// Render de la capa 3D en GPU (OpenGL 3.3 / GLES 3.0): el volumen se sube como textura 3D
/// RG16F (R = densidad lineal normalizada, G = valor de la escala log/lineal) y un fragment
/// shader traza un rayo por píxel (nube luminosa, densidad de columna, MIP o relieve).
/// </summary>
public sealed unsafe class GlVolumeView : OpenGlControlBase
{
    // ───── constantes GL ─────
    private const uint GL_TEXTURE_2D = 0x0DE1, GL_TEXTURE_3D = 0x806F, GL_TEXTURE0 = 0x84C0;
    private const uint GL_RG16F = 0x822F, GL_RG = 0x8227, GL_HALF_FLOAT = 0x140B;
    private const uint GL_RGBA8 = 0x8058, GL_RGBA = 0x1908, GL_UNSIGNED_BYTE = 0x1401, GL_FLOAT = 0x1406;
    private const uint GL_TEXTURE_MIN_FILTER = 0x2801, GL_TEXTURE_MAG_FILTER = 0x2800;
    private const uint GL_TEXTURE_WRAP_S = 0x2802, GL_TEXTURE_WRAP_T = 0x2803, GL_TEXTURE_WRAP_R = 0x8072;
    private const int GL_LINEAR = 0x2601, GL_NEAREST = 0x2600, GL_CLAMP_TO_EDGE = 0x812F;
    private const uint GL_ARRAY_BUFFER = 0x8892, GL_STATIC_DRAW = 0x88E4, GL_TRIANGLE_STRIP = 5;
    private const uint GL_COMPILE_STATUS = 0x8B81, GL_LINK_STATUS = 0x8B82;
    private const uint GL_FRAGMENT_SHADER = 0x8B30, GL_VERTEX_SHADER = 0x8B31;
    private const uint GL_COLOR_BUFFER_BIT = 0x4000, GL_FRAMEBUFFER = 0x8D40;
    private const uint GL_UNPACK_ALIGNMENT = 0x0CF5, GL_DEPTH_TEST = 0x0B71, GL_BLEND = 0x0BE2;
    private const uint GL_RENDERER = 0x1F01, GL_VERSION = 0x1F02;

    // ───── funciones GL (cargadas con GetProcAddress) ─────
    private delegate* unmanaged<int, int, int, int, void> _viewport;
    private delegate* unmanaged<float, float, float, float, void> _clearColor;
    private delegate* unmanaged<uint, void> _clear, _disable, _activeTexture;
    private delegate* unmanaged<uint, uint> _createShader;
    private delegate* unmanaged<uint, int, byte**, int*, void> _shaderSource;
    private delegate* unmanaged<uint, void> _compileShader, _linkProgram, _useProgram, _deleteProgram, _deleteShader;
    private delegate* unmanaged<uint, uint, int*, void> _getShaderiv, _getProgramiv;
    private delegate* unmanaged<uint, int, int*, byte*, void> _getShaderInfoLog, _getProgramInfoLog;
    private delegate* unmanaged<uint> _createProgram;
    private delegate* unmanaged<uint, uint, void> _attachShader, _bindTexture, _bindBuffer, _bindFramebuffer;
    private delegate* unmanaged<uint, byte*, int> _getUniformLocation;
    private delegate* unmanaged<int, int, void> _uniform1i;
    private delegate* unmanaged<int, float, void> _uniform1f;
    private delegate* unmanaged<int, float, float, void> _uniform2f;
    private delegate* unmanaged<int, float, float, float, void> _uniform3f;
    private delegate* unmanaged<int, uint*, void> _genVertexArrays, _genBuffers, _genTextures;
    private delegate* unmanaged<int, uint*, void> _deleteVertexArrays, _deleteBuffers, _deleteTextures;
    private delegate* unmanaged<uint, void> _bindVertexArray, _enableVertexAttribArray;
    private delegate* unmanaged<uint, nint, void*, uint, void> _bufferData;
    private delegate* unmanaged<uint, int, uint, byte, int, void*, void> _vertexAttribPointer;
    private delegate* unmanaged<uint, int, int, void> _drawArrays;
    private delegate* unmanaged<uint, uint, int, void> _texParameteri;
    private delegate* unmanaged<uint, int, void> _pixelStorei;
    private delegate* unmanaged<uint, int, int, int, int, int, uint, uint, void*, void> _texImage2D;
    private delegate* unmanaged<uint, int, int, int, int, int, int, uint, uint, void*, void> _texImage3D;
    private delegate* unmanaged<uint, byte*> _getString;

    private uint _prog, _vao, _vbo, _texVol, _texLut;
    private long _uploadedVersion = -1;
    private int _lutVersion = -1;
    private readonly Dictionary<string, int> _loc = new();

    public Layer3D? Layer { get; set; }
    public bool IsReady { get; private set; }
    public string Renderer { get; private set; } = "";
    /// <summary>Se invoca tras inicializar OpenGL: (éxito, descripción o error).</summary>
    public event Action<bool, string>? GlInitialized;

    private static nint Load<T>(GlInterface gl, string name)
    {
        var p = gl.GetProcAddress(name);
        if (p == IntPtr.Zero) throw new InvalidOperationException($"OpenGL: falta {name}");
        return p;
    }

    protected override void OnOpenGlInit(GlInterface gl)
    {
        try
        {
            _viewport = (delegate* unmanaged<int, int, int, int, void>)Load<nint>(gl, "glViewport");
            _clearColor = (delegate* unmanaged<float, float, float, float, void>)Load<nint>(gl, "glClearColor");
            _clear = (delegate* unmanaged<uint, void>)Load<nint>(gl, "glClear");
            _disable = (delegate* unmanaged<uint, void>)Load<nint>(gl, "glDisable");
            _activeTexture = (delegate* unmanaged<uint, void>)Load<nint>(gl, "glActiveTexture");
            _createShader = (delegate* unmanaged<uint, uint>)Load<nint>(gl, "glCreateShader");
            _shaderSource = (delegate* unmanaged<uint, int, byte**, int*, void>)Load<nint>(gl, "glShaderSource");
            _compileShader = (delegate* unmanaged<uint, void>)Load<nint>(gl, "glCompileShader");
            _linkProgram = (delegate* unmanaged<uint, void>)Load<nint>(gl, "glLinkProgram");
            _useProgram = (delegate* unmanaged<uint, void>)Load<nint>(gl, "glUseProgram");
            _deleteProgram = (delegate* unmanaged<uint, void>)Load<nint>(gl, "glDeleteProgram");
            _deleteShader = (delegate* unmanaged<uint, void>)Load<nint>(gl, "glDeleteShader");
            _getShaderiv = (delegate* unmanaged<uint, uint, int*, void>)Load<nint>(gl, "glGetShaderiv");
            _getProgramiv = (delegate* unmanaged<uint, uint, int*, void>)Load<nint>(gl, "glGetProgramiv");
            _getShaderInfoLog = (delegate* unmanaged<uint, int, int*, byte*, void>)Load<nint>(gl, "glGetShaderInfoLog");
            _getProgramInfoLog = (delegate* unmanaged<uint, int, int*, byte*, void>)Load<nint>(gl, "glGetProgramInfoLog");
            _createProgram = (delegate* unmanaged<uint>)Load<nint>(gl, "glCreateProgram");
            _attachShader = (delegate* unmanaged<uint, uint, void>)Load<nint>(gl, "glAttachShader");
            _bindTexture = (delegate* unmanaged<uint, uint, void>)Load<nint>(gl, "glBindTexture");
            _bindBuffer = (delegate* unmanaged<uint, uint, void>)Load<nint>(gl, "glBindBuffer");
            _bindFramebuffer = (delegate* unmanaged<uint, uint, void>)Load<nint>(gl, "glBindFramebuffer");
            _getUniformLocation = (delegate* unmanaged<uint, byte*, int>)Load<nint>(gl, "glGetUniformLocation");
            _uniform1i = (delegate* unmanaged<int, int, void>)Load<nint>(gl, "glUniform1i");
            _uniform1f = (delegate* unmanaged<int, float, void>)Load<nint>(gl, "glUniform1f");
            _uniform2f = (delegate* unmanaged<int, float, float, void>)Load<nint>(gl, "glUniform2f");
            _uniform3f = (delegate* unmanaged<int, float, float, float, void>)Load<nint>(gl, "glUniform3f");
            _genVertexArrays = (delegate* unmanaged<int, uint*, void>)Load<nint>(gl, "glGenVertexArrays");
            _genBuffers = (delegate* unmanaged<int, uint*, void>)Load<nint>(gl, "glGenBuffers");
            _genTextures = (delegate* unmanaged<int, uint*, void>)Load<nint>(gl, "glGenTextures");
            _deleteVertexArrays = (delegate* unmanaged<int, uint*, void>)Load<nint>(gl, "glDeleteVertexArrays");
            _deleteBuffers = (delegate* unmanaged<int, uint*, void>)Load<nint>(gl, "glDeleteBuffers");
            _deleteTextures = (delegate* unmanaged<int, uint*, void>)Load<nint>(gl, "glDeleteTextures");
            _bindVertexArray = (delegate* unmanaged<uint, void>)Load<nint>(gl, "glBindVertexArray");
            _enableVertexAttribArray = (delegate* unmanaged<uint, void>)Load<nint>(gl, "glEnableVertexAttribArray");
            _bufferData = (delegate* unmanaged<uint, nint, void*, uint, void>)Load<nint>(gl, "glBufferData");
            _vertexAttribPointer = (delegate* unmanaged<uint, int, uint, byte, int, void*, void>)Load<nint>(gl, "glVertexAttribPointer");
            _drawArrays = (delegate* unmanaged<uint, int, int, void>)Load<nint>(gl, "glDrawArrays");
            _texParameteri = (delegate* unmanaged<uint, uint, int, void>)Load<nint>(gl, "glTexParameteri");
            _pixelStorei = (delegate* unmanaged<uint, int, void>)Load<nint>(gl, "glPixelStorei");
            _texImage2D = (delegate* unmanaged<uint, int, int, int, int, int, uint, uint, void*, void>)Load<nint>(gl, "glTexImage2D");
            _texImage3D = (delegate* unmanaged<uint, int, int, int, int, int, int, uint, uint, void*, void>)Load<nint>(gl, "glTexImage3D");
            _getString = (delegate* unmanaged<uint, byte*>)Load<nint>(gl, "glGetString");

            bool es = gl.ContextInfo.Version.Type == GlProfileType.OpenGLES;
            string header = es
                ? "#version 300 es\nprecision highp float;\nprecision highp sampler3D;\nprecision highp sampler2D;\n"
                : "#version 330 core\n";
            _prog = BuildProgram(header + VertexSrc, header + FragmentSrc);

            uint v;
            _genVertexArrays(1, &v); _vao = v;
            _bindVertexArray(_vao);
            _genBuffers(1, &v); _vbo = v;
            _bindBuffer(GL_ARRAY_BUFFER, _vbo);
            float* quad = stackalloc float[] { -1, -1, 1, -1, -1, 1, 1, 1 };
            _bufferData(GL_ARRAY_BUFFER, 8 * sizeof(float), quad, GL_STATIC_DRAW);
            _enableVertexAttribArray(0);
            _vertexAttribPointer(0, 2, GL_FLOAT, 0, 2 * sizeof(float), null);
            _bindVertexArray(0);
            _genTextures(1, &v); _texVol = v;
            _genTextures(1, &v); _texLut = v;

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
        uint t = _texVol; _deleteTextures(1, &t);
        t = _texLut; _deleteTextures(1, &t);
        t = _vbo; _deleteBuffers(1, &t);
        t = _vao; _deleteVertexArrays(1, &t);
        _deleteProgram(_prog);
        IsReady = false;
        _uploadedVersion = -1;
        _lutVersion = -1;
        _loc.Clear();
    }

    protected override void OnOpenGlRender(GlInterface gl, int fb)
    {
        if (!IsReady) return;
        double scaling = VisualRoot?.RenderScaling ?? 1.0;
        int w = Math.Max(1, (int)(Bounds.Width * scaling)), h = Math.Max(1, (int)(Bounds.Height * scaling));
        _bindFramebuffer(GL_FRAMEBUFFER, (uint)fb);
        _viewport(0, 0, w, h);
        _disable(GL_DEPTH_TEST);
        _disable(GL_BLEND);
        _clearColor(11 / 255f, 11 / 255f, 14 / 255f, 1);
        _clear(GL_COLOR_BUFFER_BIT);
        var layer = Layer;
        var frame = layer?.GpuFrame;
        if (layer == null || frame == null) return;

        // textura del volumen
        if (frame.Version != _uploadedVersion)
        {
            _activeTexture(GL_TEXTURE0);
            _bindTexture(GL_TEXTURE_3D, _texVol);
            _pixelStorei(GL_UNPACK_ALIGNMENT, 2);
            fixed (Half* p = frame.Texels)
                _texImage3D(GL_TEXTURE_3D, 0, (int)GL_RG16F, frame.Nx, frame.Ny, frame.Nz, 0, GL_RG, GL_HALF_FLOAT, p);
            int filter = frame.Nearest ? GL_NEAREST : GL_LINEAR;
            _texParameteri(GL_TEXTURE_3D, GL_TEXTURE_MIN_FILTER, filter);
            _texParameteri(GL_TEXTURE_3D, GL_TEXTURE_MAG_FILTER, filter);
            _texParameteri(GL_TEXTURE_3D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
            _texParameteri(GL_TEXTURE_3D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);
            _texParameteri(GL_TEXTURE_3D, GL_TEXTURE_WRAP_R, GL_CLAMP_TO_EDGE);
            _uploadedVersion = frame.Version;
        }
        // tabla de color
        if (ColorScale.Version != _lutVersion)
        {
            var lut = ColorScale.Lut;
            var bytes = new byte[256 * 4];
            for (int i = 0; i < 256; i++)
            {
                uint c = lut[i];
                bytes[4 * i] = (byte)(c >> 16); bytes[4 * i + 1] = (byte)(c >> 8);
                bytes[4 * i + 2] = (byte)c; bytes[4 * i + 3] = 255;
            }
            _activeTexture(GL_TEXTURE0 + 1);
            _bindTexture(GL_TEXTURE_2D, _texLut);
            _pixelStorei(GL_UNPACK_ALIGNMENT, 4);
            fixed (byte* p = bytes)
                _texImage2D(GL_TEXTURE_2D, 0, (int)GL_RGBA8, 256, 1, 0, GL_RGBA, GL_UNSIGNED_BYTE, p);
            _texParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_LINEAR);
            _texParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_LINEAR);
            _texParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
            _texParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);
            _lutVersion = ColorScale.Version;
        }

        _useProgram(_prog);
        _activeTexture(GL_TEXTURE0);
        _bindTexture(GL_TEXTURE_3D, _texVol);
        _activeTexture(GL_TEXTURE0 + 1);
        _bindTexture(GL_TEXTURE_2D, _texLut);
        _uniform1i(Loc("uVol"), 0);
        _uniform1i(Loc("uLut"), 1);
        var (f, r, u) = layer.CameraBasis;
        var b = layer.HalfBox;
        _uniform1i(Loc("uMode"), frame.Mode);
        _uniform3f(Loc("uBox"), (float)b.X, (float)b.Y, (float)b.Z);
        _uniform3f(Loc("uF"), (float)f.X, (float)f.Y, (float)f.Z);
        _uniform3f(Loc("uR"), (float)r.X, (float)r.Y, (float)r.Z);
        _uniform3f(Loc("uU"), (float)u.X, (float)u.Y, (float)u.Z);
        _uniform1f(Loc("uScreenHalf"), (float)layer.ScreenHalf);
        _uniform2f(Loc("uViewport"), w, h);
        _uniform3f(Loc("uDims"), frame.Nx, frame.Ny, frame.Nz);
        _uniform1f(Loc("uOpacity"), (float)layer.Opacity);
        _uniform1f(Loc("uDecades"), (float)frame.Decades);
        _uniform1i(Loc("uLog"), frame.LogScale ? 1 : 0);
        _uniform1f(Loc("uColMax"), (float)frame.ColumnMax);
        _uniform1f(Loc("uPhys"), (float)frame.Phys);
        _bindVertexArray(_vao);
        _drawArrays(GL_TRIANGLE_STRIP, 0, 4);
        _bindVertexArray(0);
        _useProgram(0);
    }

    private const string VertexSrc = @"
layout(location = 0) in vec2 aPos;
void main() { gl_Position = vec4(aPos, 0.0, 1.0); }
";

    private const string FragmentSrc = @"
uniform sampler3D uVol;   // r = densidad lineal / vmax, g = valor de la escala (log o lineal)
uniform sampler2D uLut;
uniform int uMode;        // 0 nube, 1 columna, 2 MIP, 3 relieve
uniform vec3 uBox, uF, uR, uU, uDims;
uniform float uScreenHalf, uOpacity, uDecades, uColMax, uPhys;
uniform vec2 uViewport;
uniform int uLog;
out vec4 fragColor;

const vec3 BG = vec3(11.0, 11.0, 14.0) / 255.0;

vec3 lut(float t) { return texture(uLut, vec2(clamp(t, 0.0, 1.0) * (255.0 / 256.0) + 0.5 / 256.0, 0.5)).rgb; }

bool slab(vec3 o, vec3 d, vec3 b, out float t0, out float t1) {
    vec3 dd = vec3(abs(d.x) < 1e-9 ? 1e-9 : d.x, abs(d.y) < 1e-9 ? 1e-9 : d.y, abs(d.z) < 1e-9 ? 1e-9 : d.z);
    vec3 ta = (-b - o) / dd, tb = (b - o) / dd;
    vec3 mn = min(ta, tb), mx = max(ta, tb);
    t0 = max(max(mn.x, mn.y), mn.z);
    t1 = min(min(mx.x, mx.y), mx.z);
    return t1 > t0;
}

vec2 vol(vec3 p) { return texture(uVol, (p + uBox) / (2.0 * uBox)).rg; }

float mapScale(float v) {   // v normalizado a [0,1] respecto del máximo
    if (uLog == 1) return v > 0.0 ? (log(v) / log(10.0) + uDecades) / uDecades : 0.0;
    return v;
}

float heightAt(vec2 xy) {
    vec3 tc = vec3((xy + uBox.xy) / (2.0 * uBox.xy), 0.5);
    return -uBox.z + 2.0 * uBox.z * texture(uVol, tc).g;
}
float valueAt(vec2 xy) { return texture(uVol, vec3((xy + uBox.xy) / (2.0 * uBox.xy), 0.5)).g; }

void main() {
    float scale = uScreenHalf / (0.5 * min(uViewport.x, uViewport.y));
    vec2 uv = (gl_FragCoord.xy - 0.5 * uViewport) * scale;
    float R = length(uBox);
    vec3 o = uF * (-2.5 * R) + uR * uv.x + uU * uv.y;
    vec3 d = uF;
    float t0, t1;
    if (!slab(o, d, uBox, t0, t1)) { fragColor = vec4(BG, 1.0); return; }
    float maxb = max(max(uBox.x, uBox.y), uBox.z);
    float maxn = max(max(uDims.x, uDims.y), uDims.z);

    if (uMode == 0) {             // nube luminosa: emisión ∝ v², absorción ∝ v⁶
        float ds = 2.0 * maxb / (1.6 * maxn);
        float kEmit = 14.0 * uOpacity, kAbs = 60.0 * uOpacity;
        vec3 C = vec3(0.0);
        float A = 0.0;
        for (int i = 0; i < 4096; ++i) {
            float t = t0 + (float(i) + 0.5) * ds;
            if (t >= t1 || A > 0.985) break;
            float v = vol(o + d * t).g;
            if (v <= 0.002) continue;
            float v3 = v * v * v;
            float a = 1.0 - exp(-kAbs * v3 * v3 * ds);
            float w = (1.0 - A) * max(kEmit * v * v * ds, a);
            C += w * lut(v);
            A += (1.0 - A) * a;
        }
        fragColor = vec4(min(C + (1.0 - A) * BG, vec3(1.0)), 1.0);
        return;
    }
    if (uMode == 1 || uMode == 2) {   // densidad de columna o máxima intensidad
        float ds = 2.0 * maxb / (1.6 * maxn);
        float acc = 0.0;
        for (int i = 0; i < 4096; ++i) {
            float t = t0 + (float(i) + 0.5) * ds;
            if (t >= t1) break;
            float v = vol(o + d * t).r;
            if (uMode == 2) acc = max(acc, v); else acc += v * ds * uPhys;
        }
        float norm = uMode == 1 ? acc / max(uColMax, 1e-30) : acc;
        fragColor = vec4(lut(mapScale(norm)), 1.0);
        return;
    }
    // relieve (sistemas 2D): primera intersección del rayo con la superficie z = h(x, y)
    float n2 = max(uDims.x, uDims.y);
    float ds = 2.0 * max(uBox.x, uBox.y) / (2.2 * n2);
    float tPrev = t0;
    vec3 L = normalize(vec3(0.45, -0.55, 0.75));
    vec3 head = normalize(-uF + 0.5 * uU);
    for (int i = 0; i < 8192; ++i) {
        float t = t0 + float(i) * ds;
        if (t > t1 + 1e-6) break;
        vec3 p = o + d * t;
        if (p.z <= heightAt(p.xy)) {
            float lo = tPrev, hi = t;
            for (int k = 0; k < 8; ++k) {
                float m = 0.5 * (lo + hi);
                vec3 q = o + d * m;
                if (q.z <= heightAt(q.xy)) hi = m; else lo = m;
            }
            vec3 hp = o + d * hi;
            float e = 2.0 * max(uBox.x, uBox.y) / n2;
            float dhx = (heightAt(hp.xy + vec2(e, 0.0)) - heightAt(hp.xy - vec2(e, 0.0))) / (2.0 * e);
            float dhy = (heightAt(hp.xy + vec2(0.0, e)) - heightAt(hp.xy - vec2(0.0, e))) / (2.0 * e);
            if (hp.z < -uBox.z + 1e-3 * uBox.z) {   // cara inferior (cámara bajo el suelo): suelo liso
                fragColor = vec4(vec3(30.0, 30.0, 36.0) / 255.0, 1.0);
                return;
            }
            bool sx = abs(hp.x) > uBox.x - 1e-4, sy = abs(hp.y) > uBox.y - 1e-4;
            vec3 nrm = (sx || sy) ? normalize(vec3(sx ? sign(hp.x) : 0.0, sy ? sign(hp.y) : 0.0, 0.0))
                                  : normalize(vec3(-dhx, -dhy, 1.0));
            float shade = 0.28 + 0.52 * max(0.0, dot(nrm, L)) + 0.3 * max(0.0, dot(nrm, head));
            float tv = valueAt(hp.xy);
            vec3 col = lut(tv);
            if (tv < 0.01 && !(sx || sy)) col = vec3(42.0, 42.0, 48.0) / 255.0;
            fragColor = vec4(min(col * ((sx || sy) ? shade * 0.55 : shade), vec3(1.0)), 1.0);
            return;
        }
        tPrev = t;
    }
    fragColor = vec4(BG, 1.0);
}
";
}
