using System.Collections.ObjectModel;
using System.Globalization;
using System.Text;
using System.Text.Json;
using System.Text.Json.Nodes;
using Avalonia.Media;
using CommunityToolkit.Mvvm.ComponentModel;
using CommunityToolkit.Mvvm.Input;
using Moss.App.Controls;
using Moss.Interop;

namespace Moss.App.ViewModels;

/// <summary>
/// Una fase del solapamiento: la configuración de la simulación cuando se añadió (material, sitio
/// hiperfino ya resuelto, isótopo), con su fracción de volumen y su visibilidad en la gráfica.
/// </summary>
public sealed partial class OverlapPhase : ObservableObject
{
    public OverlapPhase(int number, string name, string isotope, JsonNode material, JsonObject site, string mode,
                        double thicknessNm, double velocityMin, double velocityMax)
    {
        Number = number;
        _name = name;
        Isotope = isotope;
        Material = material;
        Site = site;
        Mode = mode;
        ThicknessNm = thicknessNm;
        VelocityMin = velocityMin;
        VelocityMax = velocityMax;
        Color = OverlapViewModel.PhaseColor(number);
        Brush = new SolidColorBrush(Color);
    }

    public int Number { get; }
    public string Isotope { get; }
    public JsonNode Material { get; }
    public JsonObject Site { get; }
    public string Mode { get; }
    public double ThicknessNm { get; }
    public double VelocityMin { get; }
    public double VelocityMax { get; }
    public Color Color { get; }
    public IBrush Brush { get; }

    [ObservableProperty] private string _name;
    [ObservableProperty] private decimal? _fraction = 50;
    [ObservableProperty] private bool _visible = true;

    public event Action? Changed;
    partial void OnNameChanged(string value) => Changed?.Invoke();
    partial void OnFractionChanged(decimal? value) => Changed?.Invoke();
    partial void OnVisibleChanged(bool value) => Changed?.Invoke();

    private static double Num(JsonNode? n, double def = 0) => n is JsonValue v && v.TryGetValue<double>(out var d) ? d : def;
    public double Field => Num(Site["magnetic_field"]);
    public double Theta => Num(Site["magnetic_theta"]);
    public bool Isotropic => Site["isotropic"] is JsonValue v && v.TryGetValue<bool>(out var b) && b;
    public double IsomerShift => Num(Site["isomer"]);
    public double Quadrupole => Num(Site["quadrupole"]);
    public double Broadening => Num(Site["broadening"], 1);
    public double Lamb => Num(Site["lamb_moessbauer"], double.NaN);
    public string MaterialName => Material is JsonValue mv && mv.TryGetValue<string>(out var s) ? s : "material propio";
}

/// <summary>Una fila de la tabla del solapamiento (una fase o el total).</summary>
public sealed record OverlapRow(IBrush Color, string Name, string Mode, string Field, string Theta, string Isomer,
                                string Quadrupole, string Broadening, string Lamb, string Fraction, string Area,
                                string RelativeArea, string Depth);

/// <summary>
/// Solapamiento de fases (el port de <c>VentanaSolapamiento</c> de Interactive_Moss): el espectro de
/// una aleación o mezcla, con todas las fases en una sola muestra, y el de cada fase sola en su
/// parte de la muestra. Cada fase es una capa de espesor fracción × espesor total; en transmisión
/// el orden de las capas no importa, y el motor tiene en cuenta la saturación y la forma real de
/// las líneas, que una suma de espectros no recoge. Una sola petición <c>spectrum</c> con
/// <c>per_layer</c> da el total y cada fase. Las fases son configuraciones de la simulación
/// guardadas con «Añadir al solapamiento»; aquí solo se eligen la fracción de volumen de cada una,
/// el espesor total y el intervalo de velocidades.
/// </summary>
public sealed partial class OverlapViewModel : ObservableObject
{
    private static readonly CultureInfo Inv = CultureInfo.InvariantCulture;
    private static readonly Color TotalColor = Color.FromRgb(0xF2, 0xF2, 0xF4);
    private static readonly Color[] Colors =
    {
        Color.FromRgb(0x4C, 0xA3, 0xFF), Color.FromRgb(0xFF, 0x6A, 0x5C), Color.FromRgb(0x3D, 0xD6, 0x8C),
        Color.FromRgb(0xFF, 0xB0, 0x3B), Color.FromRgb(0xC0, 0x7C, 0xFF), Color.FromRgb(0x2E, 0xD3, 0xD3),
        Color.FromRgb(0xFF, 0x7A, 0xB8), Color.FromRgb(0xA8, 0xD8, 0x4E),
    };
    public static Color PhaseColor(int number) => Colors[(number - 1) % Colors.Length];

    private readonly MossEngine? _engine;
    private readonly Action<string> _status;
    private int _next = 1;
    private long _sequence;
    private bool _suppress;

    public OverlapViewModel(MossEngine? engine, Action<string> status)
    {
        _engine = engine;
        _status = status;
        Phases.CollectionChanged += (_, _) =>
        {
            OnPropertyChanged(nameof(HasPhases));
            OnPropertyChanged(nameof(CountText));
        };
    }

    public ObservableCollection<OverlapPhase> Phases { get; } = new();
    public ObservableCollection<OverlapRow> Rows { get; } = new();
    public bool HasPhases => Phases.Count > 0;
    public string CountText => Phases.Count switch
    {
        0 => "Ninguna fase. En «Simulación», ajuste un material y pulse «Añadir al solapamiento» (Ctrl+L).",
        1 => "1 fase: añada al menos otra desde «Simulación».",
        var n => $"{n} fases",
    };

    [ObservableProperty] private decimal? _thicknessUm = 10;
    [ObservableProperty] private decimal? _velocityMin = -10;
    [ObservableProperty] private decimal? _velocityMax = 10;
    public string[] ChannelOptions { get; } = { "256", "512", "1024", "2048" };
    [ObservableProperty] private int _channelIndex = 1;
    [ObservableProperty] private bool _normalize = true;
    [ObservableProperty] private bool _separate;
    [ObservableProperty] private bool _showTotal = true;
    [ObservableProperty] private string _sumText = "";
    [ObservableProperty] private string _resultText = "";
    [ObservableProperty] private string _error = "";

    partial void OnThicknessUmChanged(decimal? value) => Recalculate();
    partial void OnVelocityMinChanged(decimal? value) => Recalculate();
    partial void OnVelocityMaxChanged(decimal? value) => Recalculate();
    partial void OnChannelIndexChanged(int value) => Recalculate();
    partial void OnNormalizeChanged(bool value) => PlotChanged?.Invoke();
    partial void OnSeparateChanged(bool value) => PlotChanged?.Invoke();
    partial void OnShowTotalChanged(bool value) => PlotChanged?.Invoke();

    public event Action? PlotChanged;

    /// <summary>
    /// Añade la configuración actual de la simulación (su petición <c>spectrum</c>) como una fase.
    /// Devuelve un mensaje de error, o null.
    /// </summary>
    public string? AddPhase(JsonObject simulation, string mode)
    {
        string isotope = simulation["isotope"]?.ToString() ?? "";
        if (Phases.Count > 0 && Phases[0].Isotope != isotope)
            return $"Todas las fases deben ser del mismo isótopo: las del solapamiento son de {Phases[0].Isotope} y esta de {isotope}.";
        var layer = simulation["layers"]![0]!;
        var velocity = simulation["velocity"]!;
        double vmin = velocity["min"]!.GetValue<double>(), vmax = velocity["max"]!.GetValue<double>();
        int number = _next++;
        var material = layer["material"]!.DeepClone();
        string name = (material is JsonValue mv && mv.TryGetValue<string>(out var s) ? s : "Fase") + $" ({number})";
        var phase = new OverlapPhase(number, name, isotope, material, layer["sites"]![0]!.DeepClone().AsObject(), mode,
                                     layer["thickness"]!.GetValue<double>(), vmin, vmax);
        _suppress = true;
        Phases.Add(phase);
        phase.Changed += OnPhaseChanged;
        // Fracciones iguales, espesor total la media de los de las fases e intervalo que las abarca a todas
        decimal equal = Math.Round(100m / Phases.Count, 1);
        foreach (var p in Phases) p.Fraction = equal;
        ThicknessUm = (decimal)Math.Round(Phases.Average(p => p.ThicknessNm) / 1000.0, 1);
        VelocityMin = (decimal)Math.Round(Phases.Min(p => p.VelocityMin), 2);
        VelocityMax = (decimal)Math.Round(Phases.Max(p => p.VelocityMax), 2);
        _suppress = false;
        Recalculate();
        return null;
    }

    [RelayCommand]
    private void RemovePhase(OverlapPhase? phase)
    {
        if (phase == null) return;
        phase.Changed -= OnPhaseChanged;
        Phases.Remove(phase);
        Recalculate();
    }

    [RelayCommand]
    private void Clear()
    {
        foreach (var p in Phases) p.Changed -= OnPhaseChanged;
        Phases.Clear();
        _next = 1;
        Recalculate();
    }

    [RelayCommand]
    private void EqualFractions()
    {
        if (Phases.Count == 0) return;
        _suppress = true;
        decimal equal = Math.Round(100m / Phases.Count, 1);
        foreach (var p in Phases) p.Fraction = equal;
        _suppress = false;
        Recalculate();
    }

    private void OnPhaseChanged() => Recalculate();

    // ───── Cálculo ─────
    private double[] _velocity = Array.Empty<double>();
    private double[] _total = Array.Empty<double>();
    private double _totalBackground = 1;
    private readonly Dictionary<OverlapPhase, (double[] T, double Background, double Fraction)> _phaseResults = new();
    private double _usedThicknessNm;

    private double[] Fractions()
    {
        var f = Phases.Select(p => Math.Max(0, (double)(p.Fraction ?? 0))).ToArray();
        double sum = f.Sum();
        return sum > 0 ? f.Select(x => x / sum).ToArray() : f;
    }

    /// <summary>Recalcula el total y cada fase con las fracciones, el espesor y el intervalo actuales.</summary>
    public async void Recalculate()
    {
        if (_suppress) return;
        double sum = Phases.Sum(p => Math.Max(0, (double)(p.Fraction ?? 0)));
        SumText = Phases.Count == 0 ? "" : Math.Abs(sum - 100) < 0.05
            ? "Suma: 100 %" : string.Create(Inv, $"Suma: {sum:0.0} % (se normaliza a 100 %)");
        Error = "";
        if (_engine == null || Phases.Count == 0 || sum <= 0)
        {
            if (Phases.Count > 0 && sum <= 0) Error = "Al menos una fase debe tener una fracción mayor que 0.";
            _velocity = _total = Array.Empty<double>();
            _phaseResults.Clear();
            Rows.Clear();
            ResultText = "";
            OnPropertyChanged(nameof(HasResult));
            PlotChanged?.Invoke();
            return;
        }
        double vmin = (double)(VelocityMin ?? -10), vmax = (double)(VelocityMax ?? 10);
        double thickness = (double)(ThicknessUm ?? 0) * 1000;
        if (!(vmax > vmin)) { Error = "La velocidad máxima debe ser mayor que la mínima."; return; }
        if (!(thickness > 0)) { Error = "El espesor total debe ser positivo."; return; }

        // Una capa por fase con fracción > 0 (una fase con fracción 0 no está en la muestra)
        var fractions = Fractions();
        var included = new List<(OverlapPhase Phase, double Fraction)>();
        var layers = new JsonArray();
        for (int i = 0; i < Phases.Count; i++)
        {
            if (fractions[i] <= 0) continue;
            var p = Phases[i];
            included.Add((p, fractions[i]));
            layers.Add(new JsonObject
            {
                ["material"] = p.Material.DeepClone(), ["thickness"] = thickness * fractions[i],
                ["sites"] = new JsonArray(p.Site.DeepClone()),
            });
        }
        var req = new JsonObject
        {
            ["command"] = "spectrum", ["isotope"] = Phases[0].Isotope, ["per_layer"] = true,
            ["velocity"] = new JsonObject
            {
                ["min"] = vmin, ["max"] = vmax, ["channels"] = int.Parse(ChannelOptions[Math.Clamp(ChannelIndex, 0, 3)]),
                ["waveform"] = "linear",
            },
            ["layers"] = layers,
        };
        long seq = ++_sequence;
        var sw = System.Diagnostics.Stopwatch.StartNew();
        JsonNode r;
        try { r = await _engine.RequestAsync(req); }
        catch (Exception ex)
        {
            if (seq == _sequence) Error = (ex is MossException ? "" : "Error: ") + ex.GetBaseException().Message;
            return;
        }
        if (seq != _sequence) return;   // llegó otra petición más nueva
        double ms = sw.Elapsed.TotalMilliseconds;

        _velocity = Arr(r["velocity"]);
        _total = Arr(r["intensity"]);
        var info = r["layer_info"]!.AsArray();
        var each = r["layers"]!.AsArray();
        double electronic = 0;
        _phaseResults.Clear();
        for (int k = 0; k < included.Count; k++)
        {
            double e = info[k]!["electronic_thickness"]!.GetValue<double>();
            electronic += e;
            _phaseResults[included[k].Phase] = (Arr(each[k]!["intensity"]), Math.Exp(-e), included[k].Fraction);
        }
        _totalBackground = Math.Exp(-electronic);
        _usedThicknessNm = thickness;
        FillTable(fractions, ms);
        OnPropertyChanged(nameof(HasResult));
        _status(string.Create(Inv, $"Solapamiento: {included.Count} fases, {_velocity.Length} canales en {ms:0} ms"));
        PlotChanged?.Invoke();
    }

    // ∫ (1 − T/T_fondo) dv por trapecios (mm/s)
    private double Area(double[] t, double background)
    {
        double a = 0;
        for (int i = 1; i < _velocity.Length; i++)
            a += 0.5 * ((1 - t[i] / background) + (1 - t[i - 1] / background)) * (_velocity[i] - _velocity[i - 1]);
        return a;
    }

    // Mayor absorción normalizada, 1 − T/T_fondo
    private static double Depth(double[] t, double background) => t.Length == 0 ? 0 : t.Max(x => 1 - x / background);

    private void FillTable(double[] fractions, double ms)
    {
        Rows.Clear();
        var areas = Phases.Select(p => _phaseResults.TryGetValue(p, out var res) ? Area(res.T, res.Background) : 0).ToArray();
        double sumAreas = areas.Sum();
        for (int i = 0; i < Phases.Count; i++)
        {
            var p = Phases[i];
            bool has = _phaseResults.TryGetValue(p, out var res);
            Rows.Add(new OverlapRow(p.Brush, p.Name, p.Mode, F(p.Field, 2), p.Isotropic ? "polvo" : F(p.Theta, 1),
                F(p.IsomerShift, 3), F(p.Quadrupole, 3), F(p.Broadening, 2), double.IsNaN(p.Lamb) ? "material" : F(p.Lamb, 3),
                F(100 * fractions[i], 1), has ? F(areas[i], 4) : "—",
                has && sumAreas > 0 ? F(100 * areas[i] / sumAreas, 1) : "—",
                has ? F(100 * Depth(res.T, res.Background), 2) : "—"));
        }
        double totalArea = Area(_total, _totalBackground);
        Rows.Add(new OverlapRow(new SolidColorBrush(TotalColor), "Total (aleación)", "", "", "", "", "", "", "",
                                F(100, 1), F(totalArea, 4), "", F(100 * Depth(_total, _totalBackground), 2)));
        var lines = new List<string>
        {
            string.Create(Inv, $"Isótopo {Phases[0].Isotope} · {Phases.Count} fase{(Phases.Count == 1 ? "" : "s")} · espesor total {_usedThicknessNm / 1000:0.0} µm · {_velocity.Length} canales"),
            string.Create(Inv, $"v de {_velocity.First():0.00} a {_velocity.Last():0.00} mm/s · calculado en {ms:0} ms"),
        };
        // Cada fase ya lleva su propia saturación: el cociente baja de 1 cuando líneas de fases
        // distintas coinciden en velocidad y la muestra es gruesa (se saturan entre sí)
        if (sumAreas > 0) lines.Add(string.Create(Inv, $"Área total / Σ fases = {totalArea / sumAreas:0.000} (1 si la muestra es delgada o las líneas de las fases no coinciden; baja cuando se saturan entre sí)"));
        ResultText = string.Join("\n", lines);
    }

    private static string F(double x, int decimals) => double.IsNaN(x) ? "—" : x.ToString("F" + decimals, Inv);

    // ───── Gráfica ─────

    /// <summary>
    /// El total y las fases visibles; normalizadas, cada una dividida por su fondo no resonante. Con
    /// «Separar», las fases van escalonadas debajo del total, cada una con su línea base.
    /// </summary>
    public (PlotSeries[] Series, string YLabel) CurrentPlot()
    {
        if (_velocity.Length == 0) return (Array.Empty<PlotSeries>(), "");
        var list = new List<PlotSeries>();
        double[] Curve(double[] t, double background) => Normalize ? t.Select(x => x / background).ToArray() : t;
        var visible = Phases.Where(p => p.Visible && _phaseResults.ContainsKey(p)).ToList();
        // Paso entre curvas al separar: la mayor profundidad, con un margen
        double step = 0;
        if (Separate)
        {
            double depth = Depth(_total, _totalBackground);
            foreach (var p in visible) depth = Math.Max(depth, Depth(_phaseResults[p].T, _phaseResults[p].Background));
            step = 1.15 * Math.Max(depth, 1e-3);
        }
        int row = 0;
        if (ShowTotal)
        {
            list.Add(new PlotSeries("Total (aleación)", _velocity, Curve(_total, _totalBackground), TotalColor, Thickness: 2.2));
            row++;
        }
        foreach (var p in visible)
        {
            var (t, bg, f) = _phaseResults[p];
            double offset = step * row++;
            var y = Curve(t, bg).Select(x => x - offset).ToArray();
            list.Add(new PlotSeries(string.Create(Inv, $"{p.Name} · {100 * f:0.0} %"), _velocity, y, p.Color, Thickness: 1.6));
        }
        string yLabel = Normalize ? "Transmisión (normalizada al fondo no resonante)" : "Intensidad transmitida";
        if (Separate) yLabel += ", fases desplazadas";
        return (list.ToArray(), yLabel);
    }

    // ───── Exportar ─────
    public bool HasResult => _velocity.Length > 0;

    /// <summary>Velocidad, total y fases (absolutas y normalizadas), con la composición en líneas con #.</summary>
    public string? ExportText()
    {
        if (_velocity.Length == 0) return null;
        var fractions = Fractions();
        var sb = new StringBuilder();
        sb.AppendLine(string.Create(Inv, $"# Solapamiento: isótopo {Phases[0].Isotope}, espesor total {_usedThicknessNm / 1000:0.####} µm, {_velocity.Length} canales"));
        sb.AppendLine("# Cada fase se calcula sola en su parte de la muestra (fracción × espesor total).");
        sb.AppendLine("# Normalizado: dividido por la transmisión sin absorción resonante (fondo).");
        var header = new StringBuilder("velocidad total total_normalizado");
        var exported = Phases.Where(p => _phaseResults.ContainsKey(p)).ToList();
        for (int i = 0; i < exported.Count; i++)
        {
            var p = exported[i];
            sb.AppendLine(string.Create(Inv,
                $"# fase{i + 1}: {p.Name} ({p.MaterialName}, {p.Isotope}), {p.Mode}, fracción {100 * _phaseResults[p].Fraction:0.00} %, B {p.Field:0.###} T, IS {p.IsomerShift:0.####} mm/s, QS {p.Quadrupole:0.####} mm/s, f {(double.IsNaN(p.Lamb) ? "del material" : p.Lamb.ToString("0.####", Inv))}"));
            header.Append($" fase{i + 1} fase{i + 1}_normalizada");
        }
        sb.AppendLine(header.ToString());
        for (int k = 0; k < _velocity.Length; k++)
        {
            sb.Append(string.Create(Inv, $"{_velocity[k]:F6} {_total[k]:F8} {_total[k] / _totalBackground:F8}"));
            foreach (var p in exported)
            {
                var (t, bg, _) = _phaseResults[p];
                sb.Append(string.Create(Inv, $" {t[k]:F8} {t[k] / bg:F8}"));
            }
            sb.AppendLine();
        }
        return sb.ToString();
    }

    private static double[] Arr(JsonNode? n) => n?.Deserialize<double[]>() ?? Array.Empty<double>();
}
