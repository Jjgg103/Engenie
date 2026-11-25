using System.Globalization;
using System.Text;
using Avalonia.Media;
using BecSim.Controls;
using BecSim.Interop;
using BecSim.Simulation;
using CommunityToolkit.Mvvm.ComponentModel;
using CommunityToolkit.Mvvm.Input;

namespace BecSim.ViewModels;

/// <summary>Ventana V-Plot: un parámetro físico elegido por el usuario en tiempo real.</summary>
public sealed partial class VPlotViewModel : ObservableObject
{
    private static readonly Color Main = Color.FromRgb(0xFF, 0x4A, 0x3A);
    private static readonly Color Ref = Color.FromRgb(0x7F, 0xC8, 0xFF);
    private static readonly Color Eq = Color.FromRgb(0xF5, 0xC2, 0x6B);

    private readonly SimulationController _c;
    private long _lastVersion = -1;
    private double[][]? _equilibrium;
    private SimSettings? _equilibriumFor;
    private bool _computingEq;

    public VPlotViewModel(SimulationController controller)
    {
        _c = controller;
        _selectedChoice = Choices[0];   // temperatura por defecto
    }

    public IReadOnlyList<PlotChoice> Choices => ObservableCatalog.PlotChoices;
    public string[] XAxisOptions { get; } = { "Tiempo t", "Temperatura T/T_c" };
    public string[] WindowOptions { get; } = { "Todo el historial", "Últimas 50 u. de t", "Últimas 500 u. de t" };

    [ObservableProperty] private PlotChoice _selectedChoice;
    [ObservableProperty] private int _xAxisIndex;
    [ObservableProperty] private int _windowIndex;
    [ObservableProperty] private bool _showReference = true;
    [ObservableProperty] private bool _showEquilibrium;
    [ObservableProperty] private bool _logY;
    [ObservableProperty] private bool _frozen;
    [ObservableProperty] private string _readout = "";

    public bool IsTimeSeries => SelectedChoice.Observable != null;
    public bool CanShowEquilibrium => IsTimeSeries && XAxisIndex == 1;
    public bool HasReference => SelectedChoice.Observable?.Reference != null;

    partial void OnSelectedChoiceChanged(PlotChoice value)
    {
        OnPropertyChanged(nameof(IsTimeSeries));
        OnPropertyChanged(nameof(CanShowEquilibrium));
        OnPropertyChanged(nameof(HasReference));
        OnPropertyChanged(nameof(Title));
        if (value.Distribution is DistributionKind.Levels or DistributionKind.Cycles) LogY = true;
        else if (value.Distribution == DistributionKind.N0) LogY = false;
        _lastVersion = -1;
    }
    partial void OnXAxisIndexChanged(int value) { OnPropertyChanged(nameof(CanShowEquilibrium)); _lastVersion = -1; }
    partial void OnWindowIndexChanged(int value) => _lastVersion = -1;
    partial void OnShowReferenceChanged(bool value) => _lastVersion = -1;
    partial void OnShowEquilibriumChanged(bool value) => _lastVersion = -1;
    partial void OnLogYChanged(bool value) => _lastVersion = -1;

    public string Title => SelectedChoice.Observable is { } o ? $"V-Plot · {o.Name}" : $"V-Plot · {SelectedChoice.Title}";

    [RelayCommand] private void Clear() => _c.ClearHistory();
    [RelayCommand] private void ToggleFreeze() => Frozen = !Frozen;

    /// <summary>Recalcula las series si hay datos nuevos. Devuelve null si no hay cambios.</summary>
    public (IReadOnlyList<PlotSeries> series, string title, string xLabel, string yLabel, bool logY)? Refresh()
    {
        if (Frozen) return null;
        var choice = SelectedChoice;
        if (choice.Distribution is { } dk) return RefreshDistribution(dk);

        var o = choice.Observable!;
        long v = _c.History.Version;
        if (v == _lastVersion) return null;
        _lastVersion = v;

        int xi = XAxisIndex == 0 ? (int)Obs.Time : (int)Obs.TOverTc;
        double? from = null;
        if (XAxisIndex == 0 && WindowIndex > 0)
        {
            var last = _c.History.Last;
            if (last != null) from = last[(int)Obs.Time] - (WindowIndex == 1 ? 50 : 500);
        }
        var (x, y) = _c.History.Columns(xi, (int)o.Index, from);
        var list = new List<PlotSeries> { new(o.Name, x, y, Main) };

        if (ShowReference && o.Reference is { } r)
        {
            var (xr, yr) = _c.History.Columns(xi, (int)r, from);
            list.Add(new PlotSeries(ObservableCatalog.Get(r).Name, xr, yr, Ref, Dashed: true, Thickness: 1.4));
        }
        if (ShowEquilibrium && XAxisIndex == 1)
        {
            EnsureEquilibrium();
            if (_equilibrium is { } eq)
            {
                var ex = eq.Select(row => row[(int)Obs.TOverTc]).ToArray();
                var ey = eq.Select(row => row[(int)o.Index]).ToArray();
                var st = _c.Settings;
                bool can = st.N <= 20000 && (st.Mode is EngineMode.Canonical or EngineMode.CanonicalSampling ||
                                             (st.Mode is EngineMode.Metropolis or EngineMode.Gillespie && st.N <= 3000));
                string kind = st.Mode >= EngineMode.HartreeFock ? (st.Dim == 2 ? "modelo BKT (LDA)" : "Hartree–Fock")
                            : can ? "canónico exacto" : "gran canónico";
                list.Add(new PlotSeries($"Equilibrio ({kind})", ex, ey, Eq, Thickness: 1.4));
            }
        }

        Readout = y.Length > 0
            ? $"actual: {AxisTicks.FormatValue(y[^1])}    mín: {AxisTicks.FormatValue(y.Min())}    máx: {AxisTicks.FormatValue(y.Max())}    puntos: {y.Length}"
            : "sin datos";
        string xLabel = XAxisIndex == 0 ? $"t  [{TimeUnit()}]" : "T / T_c(N)";
        return (list, Title, xLabel, o.Label, LogY);
    }

    private (IReadOnlyList<PlotSeries>, string, string, string, bool)? RefreshDistribution(DistributionKind dk)
    {
        if (!_c.TryGetDistribution(dk, out var x, out var y)) return null;
        var list = new List<PlotSeries>();
        string xl, yl;
        switch (dk)
        {
            case DistributionKind.N0:
            {
                // recorta a la región con probabilidad apreciable
                double pmax = y.Length > 0 ? y.Max() : 0;
                int a = 0, b = y.Length - 1;
                while (a < b && y[a] < 1e-6 * pmax) a++;
                while (b > a && y[b] < 1e-6 * pmax) b--;
                list.Add(new PlotSeries("P(N₀)", x[a..(b + 1)], y[a..(b + 1)], Main, Bars: true, Thickness: 2));
                xl = "N₀"; yl = "P(N₀)";
                break;
            }
            case DistributionKind.Levels:
            {
                list.Add(new PlotSeries("𝒩(ε) = g·⟨n⟩  (Bose–Einstein)", x, y, Main));
                if (_c.TryGetDistribution(DistributionKind.LevelsMB, out var xm, out var ym))
                    list.Add(new PlotSeries("Maxwell–Boltzmann", xm, ym, Ref, Dashed: true, Thickness: 1.4));
                xl = "ε  [ε]"; yl = "partículas por nivel";
                break;
            }
            default:
            {
                list.Add(new PlotSeries("P_N(ℓ)", x, y, Main));
                xl = "longitud de ciclo ℓ"; yl = "P_N(ℓ)";
                break;
            }
        }
        if (list[0].Y.Length == 0)
            Readout = "Distribución no disponible en este modo del motor.";
        else
            Readout = $"puntos: {list[0].Y.Length}    Σ = {AxisTicks.FormatValue(list[0].Y.Sum())}";
        return (list, Title, xl, yl, LogY);
    }

    private string TimeUnit() => _c.Settings.Mode switch
    {
        EngineMode.Metropolis => "barridos MC",
        EngineMode.MasterEquation or EngineMode.Gillespie => "1/Γ",
        EngineMode.ClassicalField => "barridos MC",
        EngineMode.GrossPitaevskii => _c.Settings.Geometry == GeometryKind.Harmonic ? "1/ω̄" : "ħ/ε_u",
        _ => "pasos",
    };

    private void EnsureEquilibrium()
    {
        var s = _c.Settings;
        if (_equilibriumFor == s || _computingEq) return;
        _computingEq = true;
        double tc = _c.TauC;
        var p = s.ToParams(tc);
        Task.Run(() =>
        {
            try
            {
                var data = BecEngine.Sweep(p, 0.02 * tc, 2.5 * tc, 120);
                _equilibrium = data;
                _equilibriumFor = s;
            }
            finally
            {
                _computingEq = false;
                _lastVersion = -1;
            }
        });
    }

    [RelayCommand]
    private async Task ExportCsv(Avalonia.Controls.TopLevel? top)
    {
        if (top?.StorageProvider is not { } sp) return;
        var file = await sp.SaveFilePickerAsync(new Avalonia.Platform.Storage.FilePickerSaveOptions
        {
            Title = "Exportar historial", SuggestedFileName = "bec_historial.csv", DefaultExtension = "csv",
        });
        if (file == null) return;
        var sb = new StringBuilder();
        var all = ObservableCatalog.All.OrderBy(d => (int)d.Index).ToList();
        sb.AppendLine(string.Join(",", all.Select(d => d.Index.ToString())));
        var (tx, _) = _c.History.Columns((int)Obs.Time, (int)Obs.Time);
        var cols = all.Select(d => _c.History.Columns((int)Obs.Time, (int)d.Index)).ToList();
        // filas por índice de tiempo (columnas pueden omitir NaN → se rellenan por búsqueda)
        var maps = cols.Select(c => c.x.Zip(c.y).GroupBy(p => p.First).ToDictionary(g => g.Key, g => g.Last().Second)).ToList();
        foreach (var t in tx.Distinct())
            sb.AppendLine(string.Join(",", maps.Select(m => m.TryGetValue(t, out var val)
                ? val.ToString("R", CultureInfo.InvariantCulture) : "")));
        await using var st = await file.OpenWriteAsync();
        await using var w = new StreamWriter(st);
        await w.WriteAsync(sb.ToString());
    }
}
