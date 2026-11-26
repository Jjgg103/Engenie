using System.Collections.ObjectModel;
using System.Globalization;
using System.Text.Json;
using Avalonia.Media;
using BecSim.Controls;
using BecSim.Interop;
using BecSim.Layers;
using BecSim.Simulation;
using CommunityToolkit.Mvvm.ComponentModel;
using CommunityToolkit.Mvvm.Input;

namespace BecSim.ViewModels;

public sealed partial class ReadoutItem : ObservableObject
{
    public ReadoutItem(Obs index, string name) { Index = index; Name = name; }
    public Obs Index { get; }
    public string Name { get; }
    [ObservableProperty] private string _value = "—";
}

public sealed partial class MainViewModel : ObservableObject, IDisposable
{
    public SimulationController Controller { get; }
    private bool _suppress;

    public MainViewModel()
    {
        var d = SimSettings.Default;
        _geometryIndex = (int)d.Geometry;
        _dimIndex = d.Dim == 3 ? 1 : 0;
        _modeIndex = (int)d.Mode;
        _n = (decimal)d.N;
        Controller = new SimulationController(d) { Speed = 20, Ratio = 0.7 };
        Layers = new ObservableCollection<IVisualizationLayer> { Layer2D, Layer3D };
        LoadColor();
        _selectedLayer = Layer2D;
        foreach (var o in new[]
                 {
                     Obs.Tau, Obs.TOverTc, Obs.Eta0, Obs.N0, Obs.Mu, Obs.EPerN, Obs.SPerN, Obs.CvPerN,
                     Obs.DN0Rel, Obs.MeanCycle, Obs.NsFrac, Obs.Vortices, Obs.Acceptance, Obs.Time,
                 })
            Readouts.Add(new ReadoutItem(o, ShortName(o)));
        UpdateModeHelp();
        OnSpeedLogChanged(_speedLog);
    }

    public Layer2D Layer2D { get; } = new();
    public Layer3D Layer3D { get; } = new();
    public ObservableCollection<IVisualizationLayer> Layers { get; }
    public ObservableCollection<ReadoutItem> Readouts { get; } = new();

    public string[] GeometryOptions { get; } = { "Caja periódica (PBC)", "Caja de paredes duras", "Trampa armónica" };
    public string[] DimOptions { get; } = { "2D", "3D" };
    public string[] ModeOptions { get; } =
    {
        "Gran canónico (equilibrio)",
        "Canónico exacto (recursión)",
        "Muestreo canónico exacto",
        "Metropolis MC (bosónico)",
        "Ecuación maestra (dinámica)",
        "Gillespie estocástico (dinámica)",
        "Hartree–Fock / BKT 2D (interacción débil)",
        "Campo clásico (Monte Carlo, BKT)",
        "Gross–Pitaevskii estocástica (dinámica)",
    };
    public string[] TolOptions { get; } = { "1e-10", "1e-12", "1e-14", "1e-16" };
    public string[] ViewOptions { get; } = { "Ocupación de estados (n_x, n_y)", "Densidad espacial", "Momentos / tiempo de vuelo" };

    // ───── Sistema físico ─────
    [ObservableProperty] private int _geometryIndex;
    [ObservableProperty] private int _dimIndex;
    [ObservableProperty] private decimal? _anisoX = 1;
    [ObservableProperty] private decimal? _anisoY = 1;
    [ObservableProperty] private decimal? _anisoZ = 1;
    [ObservableProperty] private decimal? _n;

    // ───── Motor ─────
    [ObservableProperty] private int _modeIndex;
    [ObservableProperty] private decimal? _gamma = 1;
    [ObservableProperty] private decimal? _scatteringLength = 0.005m;
    [ObservableProperty] private decimal? _damping = 0.05m;
    [ObservableProperty] private int _tolIndex = 2;
    [ObservableProperty] private bool _bosonic = true;
    [ObservableProperty] private decimal? _seed = 20261124;
    [ObservableProperty] private string _modeHelp = "";

    // ───── Temperatura y rampa ─────
    [ObservableProperty] private double _tRatio = 0.7;
    [ObservableProperty] private string _temperatureText = "";
    [ObservableProperty] private decimal? _rampFrom = 1.5m;
    [ObservableProperty] private decimal? _rampTo = 0.2m;
    [ObservableProperty] private decimal? _rampDuration = 200m;
    [ObservableProperty] private bool _rampActive;

    // ───── Ejecución ─────
    [ObservableProperty] private bool _running;
    [ObservableProperty] private double _speedLog = Math.Log10(20);
    [ObservableProperty] private string _speedText = "";

    // ───── Visualización ─────
    [ObservableProperty] private IVisualizationLayer _selectedLayer;
    [ObservableProperty] private int _viewIndex = 1;
    [ObservableProperty] private bool _logScale = true;
    [ObservableProperty] private double _decades = 4;
    [ObservableProperty] private double _zoom = 1;
    [ObservableProperty] private bool _slice3D;
    [ObservableProperty] private bool _lockScale;

    // ───── Capa 3D ─────
    public string[] Render3DOptions { get; } =
    {
        "Nube luminosa (emisión–absorción)",
        "Densidad de columna ∫ρ dl",
        "Máxima intensidad (MIP)",
    };
    public string[] VolumeResOptions { get; } = { "48³ (rápido)", "72³", "96³", "128³ (detallado)" };
    private static readonly int[] VolumeRes = { 48, 72, 96, 128 };
    [ObservableProperty] private int _render3DIndex;
    [ObservableProperty] private int _volumeResIndex = 1;
    [ObservableProperty] private double _heightScale = 1.0;
    [ObservableProperty] private double _cloudOpacity = 1.0;
    [ObservableProperty] private bool _autoRotate;
    [ObservableProperty] private bool _useGpu = true;
    [ObservableProperty] private string _gpuStatus = "GPU: inicializando OpenGL…";

    public bool Is3DLayer => SelectedLayer is Layer3D;
    public bool Is2DLayer => SelectedLayer is Layer2D;
    public bool ShowSliceOption => Is3D && Is2DLayer;

    partial void OnSelectedLayerChanged(IVisualizationLayer value)
    {
        OnPropertyChanged(nameof(Is3DLayer));
        OnPropertyChanged(nameof(Is2DLayer));
        OnPropertyChanged(nameof(ShowSliceOption));
    }
    partial void OnRender3DIndexChanged(int value) { Layer3D.Mode = (Render3DMode)value; Layer3D.UnlockScale(); }
    partial void OnVolumeResIndexChanged(int value) => Layer3D.VolumeResolution = VolumeRes[Math.Clamp(value, 0, 3)];
    partial void OnHeightScaleChanged(double value) => Layer3D.HeightScale = value;
    partial void OnCloudOpacityChanged(double value) => Layer3D.Opacity = value;
    partial void OnAutoRotateChanged(bool value) => Layer3D.AutoRotate = value;

    [RelayCommand]
    private void ResetCamera() => Layer3D.Camera.Reset();

    // ───── Color de la escala ─────
    public sealed record PresetColor(string Hex, IBrush Brush);
    public PresetColor[] PresetColors { get; } = new[]
    {
        "#F83422", "#FF7A1A", "#FFC21A", "#B6F01E", "#2EE66B", "#1AD8C8",
        "#1AB8FF", "#2F6BFF", "#7A5CFF", "#C14BFF", "#FF3FC8", "#FFFFFF",
    }.Select(h => new PresetColor(h, new SolidColorBrush(Color.Parse(h)))).ToArray();
    [ObservableProperty] private Color _scaleColor = ColorScale.DefaultColor;
    [ObservableProperty] private IBrush _scaleBrush = BuildScaleBrush();
    private bool _suppressColor;

    partial void OnScaleColorChanged(Color value)
    {
        if (_suppressColor) return;
        if (value == ColorScale.DefaultColor) ColorScale.Reset();
        else ColorScale.SetFromColor(value);
        ScaleBrush = BuildScaleBrush();
        SaveColor();
    }

    [RelayCommand]
    private void SetPresetColor(string hex) => ScaleColor = Color.Parse(hex);

    /// <summary>Restablece la escala de rojos por defecto.</summary>
    [RelayCommand]
    private void ResetColor()
    {
        _suppressColor = true;
        ScaleColor = ColorScale.DefaultColor;
        _suppressColor = false;
        ColorScale.Reset();
        ScaleBrush = BuildScaleBrush();
        SaveColor();
    }

    private static IBrush BuildScaleBrush()
    {
        var g = new LinearGradientBrush
        {
            StartPoint = new Avalonia.RelativePoint(0, 0.5, Avalonia.RelativeUnit.Relative),
            EndPoint = new Avalonia.RelativePoint(1, 0.5, Avalonia.RelativeUnit.Relative),
        };
        for (int i = 0; i <= 8; i++) g.GradientStops.Add(new GradientStop(ColorScale.Evaluate(i / 8.0), i / 8.0));
        return g;
    }

    private static string SettingsPath =>
        Path.Combine(Environment.GetFolderPath(Environment.SpecialFolder.ApplicationData), "BecSim", "ui.json");

    private sealed record UiSettings(string? ScaleColor);

    private void LoadColor()
    {
        try
        {
            if (!File.Exists(SettingsPath)) return;
            var ui = JsonSerializer.Deserialize<UiSettings>(File.ReadAllText(SettingsPath));
            if (ui?.ScaleColor is { } hex && Color.TryParse(hex, out var c)) ScaleColor = c;
        }
        catch (Exception) { /* preferencia opcional */ }
    }

    private void SaveColor()
    {
        try
        {
            Directory.CreateDirectory(Path.GetDirectoryName(SettingsPath)!);
            var hex = ColorScale.IsDefault ? null : $"#{ScaleColor.R:X2}{ScaleColor.G:X2}{ScaleColor.B:X2}";
            File.WriteAllText(SettingsPath, JsonSerializer.Serialize(new UiSettings(hex)));
        }
        catch (Exception) { /* preferencia opcional */ }
    }

    // ───── Estado ─────
    [ObservableProperty] private string _statusText = "Iniciando…";
    [ObservableProperty] private string _tcEstimates = "";
    [ObservableProperty] private bool _estimatingTc;

    public bool IsTrap => GeometryIndex == (int)GeometryKind.Harmonic;
    public bool Is3D => DimIndex == 1;
    public bool IsMetropolis => ModeIndex == (int)EngineMode.Metropolis;
    public bool IsMasterEquation => ModeIndex == (int)EngineMode.MasterEquation;
    public bool UsesGamma => ModeIndex is (int)EngineMode.MasterEquation or (int)EngineMode.Gillespie;
    public bool IsHartreeFock => ModeIndex == (int)EngineMode.HartreeFock;
    /// <summary>Modos con interacción (a_s): Hartree–Fock/BKT, campo clásico y SGPE.</summary>
    public bool UsesScattering => ModeIndex >= (int)EngineMode.HartreeFock;
    public bool IsGrossPitaevskii => ModeIndex == (int)EngineMode.GrossPitaevskii;
    /// <summary>En 2D con interacción la temperatura de referencia es τ_BKT.</summary>
    public bool UsesBKT => UsesScattering && DimIndex == 0;
    public string ScatteringLabel => GeometryIndex == (int)GeometryKind.Harmonic
        ? "Longitud de dispersión a_s / a_ho" : "Longitud de dispersión a_s / L";
    public string PlayLabel => Running ? "⏸  Pausar" : "▶  Iniciar";
    public string TimeUnit => (EngineMode)ModeIndex switch
    {
        EngineMode.Metropolis => "barridos MC",
        EngineMode.MasterEquation or EngineMode.Gillespie => "1/Γ",
        EngineMode.ClassicalField => "barridos MC",
        EngineMode.GrossPitaevskii => IsTrap ? "1/ω̄" : "ħ/ε_u",
        _ => "pasos",
    };

    public LayerViewSettings ViewSettings => new((LayerView)ViewIndex, Slice3D, Zoom, LogScale, Decades, LockScale);

    partial void OnGeometryIndexChanged(int value)
    {
        OnPropertyChanged(nameof(IsTrap)); OnPropertyChanged(nameof(ScatteringLabel)); OnPropertyChanged(nameof(TimeUnit));
        if ((EngineMode)ModeIndex == EngineMode.GrossPitaevskii) SpeedLog = DefaultSpeedLog(EngineMode.GrossPitaevskii);
        ApplySettings();
    }
    partial void OnDimIndexChanged(int value)
    {
        OnPropertyChanged(nameof(Is3D)); OnPropertyChanged(nameof(ShowSliceOption)); OnPropertyChanged(nameof(UsesBKT));
        UpdateModeHelp();
        ApplySettings();
    }
    partial void OnAnisoXChanged(decimal? value) => ApplySettings();
    partial void OnAnisoYChanged(decimal? value) => ApplySettings();
    partial void OnAnisoZChanged(decimal? value) => ApplySettings();
    partial void OnNChanged(decimal? value) => ApplySettings();
    partial void OnModeIndexChanged(int value)
    {
        OnPropertyChanged(nameof(IsMetropolis));
        OnPropertyChanged(nameof(IsMasterEquation));
        OnPropertyChanged(nameof(UsesGamma));
        OnPropertyChanged(nameof(IsHartreeFock));
        OnPropertyChanged(nameof(UsesScattering));
        OnPropertyChanged(nameof(IsGrossPitaevskii));
        OnPropertyChanged(nameof(UsesBKT));
        OnPropertyChanged(nameof(TimeUnit));
        UpdateModeHelp();
        SpeedLog = DefaultSpeedLog((EngineMode)value);
        ApplySettings();
    }

    /// <summary>Velocidad típica por modo (log₁₀ de unidades de t por segundo).</summary>
    private double DefaultSpeedLog(EngineMode m) => m switch
    {
        EngineMode.Metropolis => Math.Log10(200),
        EngineMode.MasterEquation => Math.Log10(20),
        EngineMode.Gillespie => Math.Log10(5),
        EngineMode.ClassicalField => Math.Log10(30),
        EngineMode.GrossPitaevskii => IsTrap ? Math.Log10(2) : Math.Log10(0.02),
        _ => Math.Log10(10),
    };
    partial void OnGammaChanged(decimal? value) => ApplySettings();
    partial void OnScatteringLengthChanged(decimal? value) => ApplySettings();
    partial void OnDampingChanged(decimal? value) => ApplySettings();
    partial void OnTolIndexChanged(int value) => ApplySettings();
    partial void OnBosonicChanged(bool value) => ApplySettings();
    partial void OnSeedChanged(decimal? value) => ApplySettings();
    partial void OnTRatioChanged(double value)
    {
        if (!_suppress) Controller.Ratio = value;
        UpdateTemperatureText();
    }
    partial void OnRunningChanged(bool value)
    {
        Controller.Running = value;
        OnPropertyChanged(nameof(PlayLabel));
    }
    partial void OnSpeedLogChanged(double value)
    {
        Controller.Speed = Math.Pow(10, value);
        SpeedText = $"{AxisTicks.FormatValue(Math.Round(Controller.Speed, 3))} {TimeUnit}/s";
    }
    partial void OnLockScaleChanged(bool value) { if (!value) { Layer2D.UnlockScale(); Layer3D.UnlockScale(); } }

    private void UpdateModeHelp()
    {
        ModeHelp = (EngineMode)ModeIndex switch
        {
            EngineMode.GrandCanonical => "f_j = 1/(e^{α+βΔ_j}−1) con α resuelto por Newton salvaguardado. Equilibrio instantáneo; ⟨δN₀²⟩ muestra la catástrofe gran canónica.",
            EngineMode.Canonical => "Z_N por recursión exacta en log-espacio (O(N²)). ⟨n_j⟩_N, C_N, P(N₀) y ciclos de permutación exactos.",
            EngineMode.CanonicalSampling => "Cada paso es una configuración {n_j} independiente y exacta ∼ e^{−βE}/Z_N (sin cadena de Markov): se ven las fluctuaciones.",
            EngineMode.Metropolis => "Transferencias i→j entre vecinos con A = min[1,(n_j+1)/n_i·e^{−βΔε}]. Parte de un estado clásico y condensa por estimulación bosónica.",
            EngineMode.MasterEquation => "df_i/dt con baño a T(t): relajación hacia Bose–Einstein. Use la rampa de enfriamiento para ver formarse el condensado.",
            EngineMode.Gillespie => "Saltos i→j exactos con tasas r = W n_i(1+n_j) y Δt = −ln U/R sobre enteros n_j: la ecuación maestra con su ruido. Estado estacionario canónico.",
            EngineMode.HartreeFock when DimIndex == 0 => "2D: transición BKT. Rama normal de Hartree–Fock + punto crítico de Prokof'ev–Svistunov n_cλ² = ln(380/g̃), μ_c = (g̃T/π) ln(13.2/g̃); cuasi-condensado de Popov y salto n_sλ² = 4. N₀ = átomos superfluidos; T/T_c se mide respecto de T_BKT.",
            EngineMode.HartreeFock => "Campo medio autoconsistente. Caja: ε̃_k = ε_k + 2gn, ε̃₀ = g(2n−n₀). Trampa: condensado de Thomas–Fermi + nube térmica (LDA); T_c baja ≈ 1.33 (a_s/a_ho) N^{1/6}.",
            EngineMode.ClassicalField => "Campo complejo ψ en red con H = Σ J|ψ_i−ψ_j|² + (V−μ)|ψ|² + (U/2)|ψ|⁴, muestreado por Metropolis + racimos de Wolff; los modos sobre el corte se añaden con la corrección de Prokof'ev–Svistunov. μ se ajusta solo para que ⟨N⟩ = N. Muestra vórtices (vista «estados» = fase) y la fracción superfluida.",
            EngineMode.GrossPitaevskii => "SGPE: dψ = −(i+γ)(L−μ)ψ dt + ruido térmico, paso partido con FFT. Parte del equilibrio a la T actual; enfríe con la rampa para ver crecer el condensado con vórtices (Kibble–Zurek). γ = 0: Gross–Pitaevskii pura (conserva N y E).",
            _ => "",
        };
    }

    private void ApplySettings()
    {
        if (_suppress) return;
        double[] tol = { 1e-10, 1e-12, 1e-14, 1e-16 };
        var s = new SimSettings(
            (GeometryKind)GeometryIndex, DimIndex == 1 ? 3 : 2,
            (int)(AnisoX ?? 1), (int)(AnisoY ?? 1), (int)(AnisoZ ?? 1),
            (EngineMode)ModeIndex, (double)Math.Max(1, N ?? 1000), tol[Math.Clamp(TolIndex, 0, 3)],
            (double)(Gamma ?? 1), Bosonic, (ulong)(Seed ?? 1), (double)(ScatteringLength ?? 0), (double)(Damping ?? 0));
        if (s.Mode is EngineMode.Canonical or EngineMode.CanonicalSampling && s.N > SimulationController.MaxCanonicalN)
            StatusText = $"Modo canónico: N se limita a {SimulationController.MaxCanonicalN} (coste O(N²)).";
        Controller.Apply(s);
    }

    [RelayCommand]
    private void PlayPause() => Running = !Running;

    [RelayCommand]
    private void Reset()
    {
        Controller.StopRamp();
        Controller.RequestReset();
    }

    [RelayCommand]
    private void StartRamp()
    {
        Controller.StartRamp((double)(RampFrom ?? 1.5m), (double)(RampTo ?? 0.2m), (double)(RampDuration ?? 100m));
        Running = true;
    }

    [RelayCommand]
    private void StopRamp() => Controller.StopRamp();

    [RelayCommand]
    private void ClearHistory() => Controller.ClearHistory();

    [RelayCommand]
    private async Task EstimateTc()
    {
        if (EstimatingTc) return;
        EstimatingTc = true;
        TcEstimates = "Calculando barrido canónico…";
        var s = Controller.Settings;
        int n = (int)Math.Min(s.N, 4000);
        var p = (s with { N = n }).ToParams(1.0);
        try
        {
            var r = await Task.Run(() => BecEngine.EstimateTc(p, 0.1, 121));
            var ci = CultureInfo.InvariantCulture;
            string f(double v) => double.IsFinite(v) ? v.ToString("0.####", ci) : "—";
            TcEstimates =
                $"N = {n}\n" +
                $"τ_c(N) [Σ excitados = N]: {f(r[4])}\n" +
                $"τ_c(∞) [límite termod.]:  {f(r[5])}\n" +
                $"T_c⁽¹⁾ máx|d²η₀/dT²|: {f(r[0])}\n" +
                $"T_c⁽²⁾ máx C_N:        {f(r[1])}\n" +
                $"T_c⁽³⁾ máx ⟨δN₀²⟩:     {f(r[2])}\n" +
                $"T_c⁽⁴⁾ η₀ = 0.1:       {f(r[3])}";
        }
        catch (Exception ex) { TcEstimates = "Error: " + ex.Message; }
        finally { EstimatingTc = false; }
    }

    /// <summary>Llamado por el temporizador de la UI.</summary>
    public void Tick()
    {
        // seguimiento de la rampa (el controlador mueve T/T_c)
        bool ramp = Controller.RampActive;
        if (ramp != RampActive) RampActive = ramp;
        double r = Controller.Ratio;
        if (Math.Abs(r - TRatio) > 1e-9)
        {
            _suppress = true;
            TRatio = r;
            _suppress = false;
        }
        var obs = Controller.Latest;
        if (obs != null)
        {
            foreach (var item in Readouts) item.Value = AxisTicks.FormatValue(obs[(int)item.Index]);
        }
        UpdateTemperatureText();
        var st = Controller.Busy ? "Calculando…" : Controller.Status;
        if (Controller.LastError != null) st = "Error: " + Controller.LastError;
        StatusText = $"{st}   ·   puntos en historial: {Controller.History.Count}   ·   modo: {ModeOptions[ModeIndex]}";
    }

    private void UpdateTemperatureText()
    {
        double tc = Controller.TauC;
        TemperatureText = string.Create(CultureInfo.InvariantCulture,
            $"T/T_c = {TRatio:0.000}    τ = {TRatio * tc:0.###}    ({(UsesBKT ? "τ_BKT" : "τ_c(N)")} = {tc:0.###})");
    }

    private static string ShortName(Obs o) => o switch
    {
        Obs.Tau => "τ = k_BT/ε",
        Obs.TOverTc => "T/T_c(N)",
        Obs.Eta0 => "η₀ = N₀/N",
        Obs.N0 => "N₀",
        Obs.Mu => "μ",
        Obs.EPerN => "E/N",
        Obs.SPerN => "S/N",
        Obs.CvPerN => "C_V/N",
        Obs.DN0Rel => "ΔN₀/N",
        Obs.MeanCycle => "⟨ℓ⟩ ciclos",
        Obs.Acceptance => "Aceptación MC",
        Obs.NsFrac => "n_s/n superfluido",
        Obs.Vortices => "Vórtices",
        Obs.Time => "t",
        _ => o.ToString(),
    };

    public void Dispose() => Controller.Dispose();
}
