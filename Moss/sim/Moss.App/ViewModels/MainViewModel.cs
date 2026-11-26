using System.Collections.ObjectModel;
using System.ComponentModel;
using System.Diagnostics;
using System.Globalization;
using System.Text;
using System.Text.Json.Nodes;
using Avalonia.Media;
using CommunityToolkit.Mvvm.ComponentModel;
using CommunityToolkit.Mvvm.Input;
using Moss.App.Controls;
using Moss.App.Layers;
using Moss.App.Simulation;
using Moss.Interop;

namespace Moss.App.ViewModels;

public sealed partial class ReadoutItem : ObservableObject
{
    public ReadoutItem(string name) => Name = name;
    public string Name { get; }
    [ObservableProperty] private string _value = "—";
}

/// <summary>
/// La ventana de simulación de Interactive_Moss (controles de Nexus) con la ventana «Interactive»
/// integrada: con «Actualización en vivo» cada cambio de un control recalcula el espectro en el
/// panel derecho, sin ventanas aparte.
/// </summary>
public sealed partial class MainViewModel : ObservableObject, IDisposable
{
    private static readonly CultureInfo Inv = CultureInfo.InvariantCulture;
    private static readonly Color SpectrumColor = Color.FromRgb(0xFF, 0x6A, 0x5C);

    private readonly MossEngine? _engine;
    private readonly SpectrumController? _controller;
    private readonly Dictionary<string, string?> _materialIsotope = new();
    private readonly Queue<long> _updateTimes = new();
    private readonly Stopwatch _clock = Stopwatch.StartNew();
    private bool _suppress;

    public MainViewModel()
    {
        Thickness = new ParameterItem("thickness", "Espesor", "µm", 0.1, 100, 5, 0.1, "0.0",
            "Más espesor, más saturación: las áreas de las líneas se igualan");
        SampleAngle = new ParameterItem("angle", "Ángulo de la muestra", "°", 0, 80, 0, 0.1, "0.0",
            "Inclinación: ángulo entre la normal de la muestra y el haz (espesor efectivo d / cos ψ)");
        SampleParameters = new[] { Thickness, SampleAngle };

        Field = new ParameterItem("magnetic_field", "Campo magnético", "T", 0, 55, 10, 0.1, "0.0");
        Lamb = new ParameterItem("lamb_moessbauer", "Lamb–Mössbauer f", "", 0, 1, 0.75, 0.01);
        Theta = new ParameterItem("magnetic_theta", "Campo θ", "°", 0, 180, 0, 0.1, "0.0",
            "Ángulo del campo con el haz");
        Isomer = new ParameterItem("isomer", "Isomer shift", "mm/s", -1, 2, 0, 0.01);
        Quadrupole = new ParameterItem("quadrupole", "Quadrupole", "mm/s", 0, 4, 0.8, 0.01);
        QsSigma = new ParameterItem("qs_sigma", "QS σ", "mm/s", 0, 0.5, 0, 0.01, "0.00",
            "Distribución gaussiana del desdoblamiento cuadrupolar (la de la ventana Interactive)");
        Alpha = new ParameterItem("quadrupole_alpha", "Quadrupole α", "°", 0, 360, 0, 0.1, "0.0");
        Beta = new ParameterItem("quadrupole_beta", "Quadrupole β", "°", 0, 180, 0, 0.1, "0.0");
        Gamma = new ParameterItem("quadrupole_gamma", "Quadrupole γ", "°", 0, 360, 0, 0.1, "0.0");
        Asymmetry = new ParameterItem("quadrupole_asymmetry", "Asimetría η", "", 0, 1, 0, 0.01);
        Broadening = new ParameterItem("broadening", "Ensanchamiento", "Γ", 1, 5, 1, 0.01);
        HyperfineParameters = new[] { Field, Lamb, Theta, Isomer, Quadrupole, QsSigma, Alpha, Beta, Gamma, Asymmetry, Broadening };

        foreach (var p in SampleParameters.Concat(HyperfineParameters))
            p.Changed += _ => ParametersChanged();

        Layers = new ObservableCollection<IMossLayer> { SpectrumLayer, Moss3DLayer };
        _selectedLayer = SpectrumLayer;
        foreach (var name in new[] { "Isótopo", "Líneas", "Espesor efectivo tₐ", "Fuera de resonancia e^(−μd)",
                                     "Motor (último)", "Motor (medio)", "Dibujo", "Latencia control → pantalla",
                                     "Espectros / s", "Descartados" })
            Readouts.Add(new ReadoutItem(name));

        try
        {
            _engine = new MossEngine();
            _controller = new SpectrumController(_engine);
            _controller.Computed += OnComputed;
            _controller.Failed += msg => StatusText = "Error del motor: " + msg;
            LoadLibrary();
            StatusText = $"Motor Moss {MossEngine.Version} · datos en {_engine.DataDirectory}";
        }
        catch (Exception ex)
        {
            StatusText = "No se pudo cargar el motor (libmossengine): " + ex.GetBaseException().Message;
        }
        Recalculate();
    }

    // ───── Biblioteca ─────
    public ObservableCollection<string> Materials { get; } = new();
    public ObservableCollection<string> Isotopes { get; } = new();
    [ObservableProperty] private string? _selectedMaterial;
    [ObservableProperty] private string? _selectedIsotope;
    [ObservableProperty] private string _materialInfo = "";

    private void LoadLibrary()
    {
        var list = _engine!.Request(new JsonObject { ["command"] = "list" });
        foreach (var kv in list["isotopes"]!.AsObject()) Isotopes.Add(kv.Key);
        foreach (var kv in list["materials"]!.AsObject())
        {
            Materials.Add(kv.Key);
            _materialIsotope[kv.Key] = kv.Value?["isotope"]?.GetValue<string>();
        }
        _suppress = true;
        SelectedMaterial = Materials.Contains("Fe2O3") ? "Fe2O3" : Materials.FirstOrDefault();
        SelectedIsotope = Isotopes.Contains("Fe57") ? "Fe57" : Isotopes.FirstOrDefault();
        _suppress = false;
        UpdateMaterialInfo();
    }

    partial void OnSelectedMaterialChanged(string? value)
    {
        // Como «Ajustar isótopo» del original, pero al elegir el material
        if (value != null && _materialIsotope.TryGetValue(value, out var iso) && iso != null && Isotopes.Contains(iso))
        {
            bool s = _suppress;
            _suppress = true;
            SelectedIsotope = iso;
            _suppress = s;
        }
        UpdateMaterialInfo();
        ParametersChanged();
    }

    partial void OnSelectedIsotopeChanged(string? value)
    {
        UpdateMaterialInfo();
        ParametersChanged();
    }

    private void UpdateMaterialInfo()
    {
        if (SelectedMaterial == null) { MaterialInfo = ""; return; }
        _materialIsotope.TryGetValue(SelectedMaterial, out var iso);
        MaterialInfo = iso == null
            ? $"{SelectedMaterial} no tiene isótopo Mössbauer: no habrá absorción resonante."
            : iso == SelectedIsotope ? $"Isótopo de {SelectedMaterial}: {iso}"
            : $"Aviso: el isótopo de {SelectedMaterial} es {iso}, no {SelectedIsotope}.";
    }

    // ───── Muestra e hiperfinos ─────
    public ParameterItem Thickness { get; }
    public ParameterItem SampleAngle { get; }
    public ParameterItem[] SampleParameters { get; }
    public ParameterItem Field { get; }
    public ParameterItem Lamb { get; }
    public ParameterItem Theta { get; }
    public ParameterItem Isomer { get; }
    public ParameterItem Quadrupole { get; }
    public ParameterItem QsSigma { get; }
    public ParameterItem Alpha { get; }
    public ParameterItem Beta { get; }
    public ParameterItem Gamma { get; }
    public ParameterItem Asymmetry { get; }
    public ParameterItem Broadening { get; }
    public ParameterItem[] HyperfineParameters { get; }

    [ObservableProperty] private bool _isotropic = true;
    partial void OnIsotropicChanged(bool value) => ParametersChanged();

    [RelayCommand]
    private void ResetHyperfine()
    {
        _suppress = true;
        foreach (var p in HyperfineParameters) p.Reset();
        Isotropic = true;
        _suppress = false;
        ParametersChanged();
    }

    // ───── Velocidad ─────
    public int[] ChannelOptions { get; } = { 128, 256, 512, 1024, 2048 };
    public string[] WaveformOptions { get; } =
    {
        "Lineal (una velocidad por canal)",
        "Triangular (aceleración constante)",
        "Sinusoidal",
        "Cuadrada (velocidad constante por pasos)",
    };
    private static readonly string[] WaveformCodes = { "linear", "triangular", "sinusoidal", "square" };

    [ObservableProperty] private decimal? _velocityMin = -10;
    [ObservableProperty] private decimal? _velocityMax = 10;
    [ObservableProperty] private int _channelIndex = 2;
    [ObservableProperty] private int _waveformIndex;
    partial void OnVelocityMinChanged(decimal? value) => ParametersChanged();
    partial void OnVelocityMaxChanged(decimal? value) => ParametersChanged();
    partial void OnChannelIndexChanged(int value) => ParametersChanged();
    partial void OnWaveformIndexChanged(int value) => ParametersChanged();

    // ───── Ejecución ─────
    [ObservableProperty] private bool _liveUpdate = true;
    [ObservableProperty] private string _statusText = "";

    partial void OnLiveUpdateChanged(bool value)
    {
        if (value) Recalculate();
    }

    [RelayCommand]
    private void Generate() => Recalculate();

    private void ParametersChanged()
    {
        if (_suppress) return;
        if (LiveUpdate) Recalculate();
        else StatusText = "Controles cambiados: pulse «Generar espectro».";
    }

    private void Recalculate()
    {
        if (_controller == null || SelectedMaterial == null) return;
        if (!(VelocityMax > VelocityMin))
        {
            StatusText = "La velocidad máxima debe ser mayor que la mínima.";
            return;
        }
        _controller.Submit(BuildRequest());
    }

    /// <summary>La petición <c>spectrum</c> de los controles actuales (docs/protocolo.md).</summary>
    public JsonObject BuildRequest()
    {
        var site = new JsonObject
        {
            ["isomer"] = Isomer.Value,
            ["magnetic_field"] = Field.Value,
            ["magnetic_theta"] = Theta.Value,
            ["quadrupole"] = Quadrupole.Value,
            ["quadrupole_alpha"] = Alpha.Value,
            ["quadrupole_beta"] = Beta.Value,
            ["quadrupole_gamma"] = Gamma.Value,
            ["quadrupole_asymmetry"] = Asymmetry.Value,
            ["broadening"] = Broadening.Value,
            ["lamb_moessbauer"] = Lamb.Value,
            ["isotropic"] = Isotropic,
        };
        if (QsSigma.Value >= 0.001)
            site["distributions"] = new JsonArray(new JsonObject
            {
                ["parameter"] = "quadrupole",
                ["fwhm"] = QsSigma.Value * 2 * Math.Sqrt(2 * Math.Log(2)),
                ["points"] = 21,
            });
        // Muestra inclinada: el haz la atraviesa en d / cos ψ
        double thicknessNm = Thickness.Value * 1000 / Math.Cos(SampleAngle.Value * Math.PI / 180);
        var velocity = new JsonObject
        {
            ["min"] = (double)(VelocityMin ?? -10),
            ["max"] = (double)(VelocityMax ?? 10),
            ["channels"] = ChannelOptions[Math.Clamp(ChannelIndex, 0, ChannelOptions.Length - 1)],
            ["waveform"] = WaveformCodes[Math.Clamp(WaveformIndex, 0, WaveformCodes.Length - 1)],
        };
        var req = new JsonObject
        {
            ["command"] = "spectrum",
            ["velocity"] = velocity,
            ["layers"] = new JsonArray(new JsonObject
            {
                ["material"] = SelectedMaterial,
                ["thickness"] = thicknessNm,
                ["sites"] = new JsonArray(site),
            }),
        };
        if (SelectedIsotope != null) req["isotope"] = SelectedIsotope;
        return req;
    }

    // ───── Vista ─────
    public SpectrumLayer SpectrumLayer { get; } = new();
    public Moss3DLayer Moss3DLayer { get; } = new();
    public ObservableCollection<IMossLayer> Layers { get; }
    public ObservableCollection<ReadoutItem> Readouts { get; } = new();
    public string[] ViewOptions { get; } = { "Plegado (velocidad)", "Por canal (multicanal)" };

    [ObservableProperty] private IMossLayer _selectedLayer;
    [ObservableProperty] private int _viewIndex;
    [ObservableProperty] private bool _hasChannels;
    [ObservableProperty] private bool _normalize;
    [ObservableProperty] private bool _lockY;

    public bool IsSpectrumLayer => SelectedLayer is SpectrumLayer;
    public bool Is3DLayer => SelectedLayer is Moss3DLayer;

    partial void OnSelectedLayerChanged(IMossLayer value)
    {
        OnPropertyChanged(nameof(IsSpectrumLayer));
        OnPropertyChanged(nameof(Is3DLayer));
        PlotChanged?.Invoke();
    }

    partial void OnViewIndexChanged(int value) => PlotChanged?.Invoke();
    partial void OnNormalizeChanged(bool value) { LockY = false; PlotChanged?.Invoke(); }

    /// <summary>El espectro que hay que dibujar cambió (lo atiende la ventana).</summary>
    public event Action? PlotChanged;

    public bool ShowChannels => HasChannels && ViewIndex == 1;

    /// <summary>Series para la gráfica, eje X y su intervalo, a partir del último espectro.</summary>
    public (PlotSeries[] Series, string XLabel, (double, double)? XRange) CurrentPlot()
    {
        if (SpectrumLayer.Last is not { } r) return (Array.Empty<PlotSeries>(), "Velocidad (mm/s)", null);
        double k = Normalize && r.OffResonance > 0 ? 1 / r.OffResonance : 1;
        double[] Scale(double[] y) => k == 1 ? y : y.Select(v => v * k).ToArray();
        if (ShowChannels && r.ChannelIntensity is { } cy)
        {
            var x = Enumerable.Range(0, cy.Length).Select(i => (double)i).ToArray();
            return (new[] { new PlotSeries("", x, Scale(cy), SpectrumColor) }, "Canal", (0, cy.Length - 1));
        }
        var vel = r.Request["velocity"]!;
        (double, double) range = (vel["min"]!.GetValue<double>(), vel["max"]!.GetValue<double>());
        return (new[] { new PlotSeries("", r.Velocity, Scale(r.Intensity), SpectrumColor) }, "Velocidad (mm/s)", range);
    }

    // ───── Resultados ─────
    private double _engineMsAvg;

    private void OnComputed(SpectrumResult r)
    {
        SpectrumLayer.Update(r);
        Moss3DLayer.Update(r);
        HasChannels = r.ChannelIntensity != null;
        OnPropertyChanged(nameof(ShowChannels));

        long now = _clock.ElapsedMilliseconds;
        _updateTimes.Enqueue(now);
        while (_updateTimes.Count > 0 && now - _updateTimes.Peek() > 1000) _updateTimes.Dequeue();
        _engineMsAvg = _engineMsAvg == 0 ? r.EngineMs : 0.9 * _engineMsAvg + 0.1 * r.EngineMs;

        Readouts[0].Value = r.Request["isotope"]?.ToString() ?? "—";
        Readouts[1].Value = r.Lines.ToString(Inv);
        Readouts[2].Value = r.EffectiveThickness.ToString("0.###", Inv);
        Readouts[3].Value = r.OffResonance.ToString("0.####", Inv);
        Readouts[4].Value = r.EngineMs.ToString("0.0", Inv) + " ms";
        Readouts[5].Value = _engineMsAvg.ToString("0.0", Inv) + " ms";
        Readouts[8].Value = _updateTimes.Count.ToString(Inv);
        Readouts[9].Value = (_controller?.Skipped ?? 0).ToString(Inv);
        StatusText = $"Espectro #{r.Sequence}: {r.Velocity.Length} puntos en {r.EngineMs:0.0} ms" +
                     (LiveUpdate ? " · actualización en vivo" : "");
        PlotChanged?.Invoke();
    }

    public long SkippedRequests => _controller?.Skipped ?? 0;

    private long _drawnSequence;

    /// <summary>Medidas de cada espectro dibujado (para el modo --bench).</summary>
    public List<(double EngineMs, double RenderMs, double LatencyMs)> Measurements { get; } = new();

    /// <summary>
    /// Lo llama la gráfica al terminar cada dibujo, dentro del paso de render de Avalonia: los
    /// textos se actualizan después, porque en ese paso no se puede invalidar otro control.
    /// </summary>
    public void ReportRenderTime(double ms)
    {
        long now = Stopwatch.GetTimestamp();
        var last = SpectrumLayer.Last;
        double latency = double.NaN;
        if (last != null && last.Sequence != _drawnSequence && SelectedLayer is SpectrumLayer)
        {
            _drawnSequence = last.Sequence;
            latency = Stopwatch.GetElapsedTime(last.SubmittedTicks, now).TotalMilliseconds;
            Measurements.Add((last.EngineMs, ms, latency));
        }
        Avalonia.Threading.Dispatcher.UIThread.Post(() =>
        {
            Readouts[6].Value = ms.ToString("0.00", Inv) + " ms";
            if (double.IsFinite(latency)) Readouts[7].Value = latency.ToString("0.0", Inv) + " ms";
        });
    }

    /// <summary>El espectro que se ve, como texto (mismas columnas que guardaba Interactive_Moss).</summary>
    public string? ExportText()
    {
        if (SpectrumLayer.Last is not { } r) return null;
        double k = Normalize && r.OffResonance > 0 ? 1 / r.OffResonance : 1;
        var sb = new StringBuilder();
        if (ShowChannels && r.ChannelIntensity is { } cy && r.ChannelVelocity is { } cv)
        {
            sb.AppendLine("Canal, Velocidad (mm/s), Intensidad");
            for (int i = 0; i < cy.Length; i++)
                sb.AppendLine(string.Create(Inv, $"{i} {cv[i]:F6} {cy[i] * k:F6}"));
        }
        else
        {
            sb.AppendLine("Velocidad (mm/s), Intensidad");
            for (int i = 0; i < r.Velocity.Length; i++)
                sb.AppendLine(string.Create(Inv, $"{r.Velocity[i]:F6} {r.Intensity[i] * k:F6}"));
        }
        return sb.ToString();
    }

    public void Dispose()
    {
        _controller?.Dispose();
        // El motor puede estar calculando en otro hilo: se deja que el proceso lo libere al salir
    }
}
