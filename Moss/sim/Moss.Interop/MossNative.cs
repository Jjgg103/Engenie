using System.Reflection;
using System.Runtime.InteropServices;

namespace Moss.Interop;

/// <summary>P/Invoke de la API C del motor (engine/include/moss/moss_api.h).</summary>
internal static class MossNative
{
    private const string Lib = "mossengine";

    static MossNative()
    {
        NativeLibrary.SetDllImportResolver(typeof(MossNative).Assembly, Resolve);
    }

    /// Busca la biblioteca junto al ejecutable, en MOSS_ENGINE_PATH o en engine/build del repositorio.
    private static IntPtr Resolve(string name, Assembly asm, DllImportSearchPath? path)
    {
        if (name != Lib) return IntPtr.Zero;
        if (NativeLibrary.TryLoad(name, asm, path, out var h)) return h;
        string file = OperatingSystem.IsWindows() ? "mossengine.dll"
                    : OperatingSystem.IsMacOS() ? "libmossengine.dylib" : "libmossengine.so";
        var candidates = new List<string>();
        var env = Environment.GetEnvironmentVariable("MOSS_ENGINE_PATH");
        if (!string.IsNullOrEmpty(env)) candidates.Add(Path.Combine(env, file));
        candidates.Add(Path.Combine(AppContext.BaseDirectory, file));
        var dir = new DirectoryInfo(AppContext.BaseDirectory);
        for (int i = 0; i < 8 && dir != null; i++, dir = dir.Parent)
        {
            candidates.Add(Path.Combine(dir.FullName, "engine", "build", file));
            candidates.Add(Path.Combine(dir.FullName, "engine", "build", "Release", file));
            candidates.Add(Path.Combine(dir.FullName, "engine", "cmake-build-release", file));
            candidates.Add(Path.Combine(dir.FullName, "engine", "cmake-build-debug", file));
        }
        foreach (var c in candidates)
            if (File.Exists(c) && NativeLibrary.TryLoad(c, out h)) return h;
        return IntPtr.Zero;
    }

    public static void EnsureLoaded() { /* dispara el constructor estático */ }

    [DllImport(Lib)] public static extern IntPtr moss_version();
    [DllImport(Lib)] public static extern IntPtr moss_last_error();
    [DllImport(Lib)] public static extern IntPtr moss_create([MarshalAs(UnmanagedType.LPUTF8Str)] string? dataDir);
    [DllImport(Lib)] public static extern void moss_destroy(IntPtr engine);
    [DllImport(Lib)] public static extern IntPtr moss_request(IntPtr engine, [MarshalAs(UnmanagedType.LPUTF8Str)] string request);
    [DllImport(Lib)] public static extern void moss_free(IntPtr text);
    [DllImport(Lib)] public static extern IntPtr moss_data_dir(IntPtr engine);

    public static string Utf8(IntPtr p) => p == IntPtr.Zero ? "" : Marshal.PtrToStringUTF8(p) ?? "";
}
