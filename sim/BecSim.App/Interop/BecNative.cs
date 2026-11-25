using System.Reflection;
using System.Runtime.InteropServices;

namespace BecSim.Interop;

/// <summary>Espejo de <c>BecParams</c> (bec_api.h).</summary>
[StructLayout(LayoutKind.Sequential)]
public struct BecParams
{
    public int Geometry;
    public int Dim;
    public int AnisoX;
    public int AnisoY;
    public int AnisoZ;
    public int Mode;
    public double N;
    public double Tau;
    public double Gamma;
    public double Tol;
    public ulong Seed;
    public int Bosonic;
    public int Reserved;
    public double A_s;
    public double Damping;
}

/// <summary>Espejo de <c>BecImageInfo</c> (bec_api.h).</summary>
[StructLayout(LayoutKind.Sequential)]
public struct BecImageInfo
{
    public int Width;
    public int Height;
    public int Kind;
    public int Projected;
    public double XMin, XMax, YMin, YMax;
    public double VMin, VMax, Total;
}

/// <summary>Espejo de <c>BecVolumeInfo</c> (bec_api.h).</summary>
[StructLayout(LayoutKind.Sequential)]
public struct BecVolumeInfo
{
    public int Nx, Ny, Nz;
    public int Kind;
    public double XMin, XMax, YMin, YMax, ZMin, ZMax;
    public double VMin, VMax, Total;
}

/// <summary>Índices de observables (enum de bec_api.h).</summary>
public enum Obs
{
    Time = 0, Tau, TOverTc, Mu, Alpha, Z, N0, Nex, Eta0, E, EPerN, S, SPerN, F, P, Cv, CvPerN,
    KappaT, DmuDT, VarN0, DN0, DN0Rel, MeanCycle, PiLong, Eta0TL, EPerNTL, CPerNTL, TauC, TauCInf,
    Acceptance, SumCheck, ChiMB0, Levels, NsFrac, Nk0, Psd, PsdC, TauBKT, Vortices, Count
}

public enum DistributionKind { N0 = 0, Levels = 1, Cycles = 2, LevelsMB = 3 }

internal static class BecNative
{
    private const string Lib = "becengine";

    static BecNative()
    {
        NativeLibrary.SetDllImportResolver(typeof(BecNative).Assembly, Resolve);
    }

    /// Busca la biblioteca junto al ejecutable, en BEC_ENGINE_PATH o en engine/build del repositorio.
    private static IntPtr Resolve(string name, Assembly asm, DllImportSearchPath? path)
    {
        if (name != Lib) return IntPtr.Zero;
        if (NativeLibrary.TryLoad(name, asm, path, out var h)) return h;
        string file = OperatingSystem.IsWindows() ? "becengine.dll"
                    : OperatingSystem.IsMacOS() ? "libbecengine.dylib" : "libbecengine.so";
        var candidates = new List<string>();
        var env = Environment.GetEnvironmentVariable("BEC_ENGINE_PATH");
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

    [DllImport(Lib)] public static extern IntPtr bec_version();
    [DllImport(Lib)] public static extern int bec_observable_count();
    [DllImport(Lib)] public static extern IntPtr bec_observable_key(int i);
    [DllImport(Lib)] public static extern IntPtr bec_observable_name(int i);
    [DllImport(Lib)] public static extern IntPtr bec_observable_unit(int i);
    [DllImport(Lib)] public static extern IntPtr bec_last_error();

    [DllImport(Lib)] public static extern IntPtr bec_create(ref BecParams p);
    [DllImport(Lib)] public static extern void bec_destroy(IntPtr h);
    [DllImport(Lib)] public static extern int bec_set_params(IntPtr h, ref BecParams p);
    [DllImport(Lib)] public static extern void bec_set_temperature(IntPtr h, double tau);
    [DllImport(Lib)] public static extern void bec_reset(IntPtr h);
    [DllImport(Lib)] public static extern void bec_step(IntPtr h, double dt, long budget);
    [DllImport(Lib)] public static extern int bec_get_observables(IntPtr h, [Out] double[] o, int n);
    [DllImport(Lib)] public static extern double bec_critical_tau(IntPtr h);

    [DllImport(Lib)]
    public static extern int bec_render(IntPtr h, int view, int slice3d, double zoom,
                                        [Out] float[]? buffer, int capacity, out BecImageInfo info);

    [DllImport(Lib)]
    public static extern int bec_render_volume(IntPtr h, int view, double zoom, int maxRes,
                                               [Out] float[]? buffer, int capacity, out BecVolumeInfo info);

    [DllImport(Lib)]
    public static extern int bec_get_distribution(IntPtr h, int which, [Out] double[] x, [Out] double[] y, int capacity);

    [DllImport(Lib)]
    public static extern int bec_sweep(ref BecParams p, double tauMin, double tauMax, int n, [Out] double[] o);

    [DllImport(Lib)]
    public static extern int bec_estimate_tc(ref BecParams p, double cstar, int npts, [Out] double[] o);

    public static string Str(IntPtr p) => Marshal.PtrToStringUTF8(p) ?? string.Empty;
}
