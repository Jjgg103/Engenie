using System.Collections.ObjectModel;
using System.Globalization;
using System.Text.Json;
using System.Text.Json.Nodes;
using Avalonia.Media;
using CommunityToolkit.Mvvm.ComponentModel;
using CommunityToolkit.Mvvm.Input;
using Moss.App.Controls;
using Moss.App.Physics;
using Moss.App.Simulation;
using Moss.Interop;

namespace Moss.App.ViewModels;

/// <summary>Datos de la biblioteca que usan los controles físicos del editor.</summary>
public sealed record EditorContext(
    IReadOnlyDictionary<string, IsotopeData> Isotopes,
    IReadOnlyDictionary<string, MaterialPhysics> Physics,
    IReadOnlyDictionary<string, double> MaterialLamb)
{
    public static readonly EditorContext Empty = new(new Dictionary<string, IsotopeData>(),
        new Dictionary<string, MaterialPhysics>(), new Dictionary<string, double>());
}

/// <summary>Una componente en el desplegable del editor.</summary>
public sealed record EditorComponentItem(IBrush Color, string Name);

/// <summary>Una restricción entre componentes, con su texto («QS de 2 = QS de 1 + 0.1»).</summary>
public sealed record ConstraintRow(string Text, int Index);

/// <summary>
/// Editor de las componentes de un espectro calibrado, port de <c>EditorComponentes.java</c> de
/// Interactive_Moss sobre la sesión del motor (<c>session_*</c>, docs/protocolo.md). Parte del
/// candidato elegido refinado con el modelo completo; se elige una componente y se modifica:
/// <list type="bullet">
/// <item>«Nexus»: los parámetros del motor en bruto (campo, ángulos, isotropía, Lamb–Mössbauer).</item>
/// <item>«Físico»: la temperatura y el campo externo (de la medida: valen para todas), el cristal y
/// las áreas de los picos. Al entrar se eligen θ Debye y el campo de saturación que reproducen los
/// valores actuales, así que el espectro no cambia.</item>
/// <item>«Simple»: como en Recoil, el campo, la razón de áreas, los acoplamientos δ₁ y ε₁ y las
/// restricciones entre componentes (k·valor + c). Las restricciones valen en los tres modos.</item>
/// </list>
/// IS, QS, η, ensanchamiento, distribución y espesor son comunes. Cada cambio se envía al motor
/// (<c>session_set</c>) y el espectro se recalcula al momento. Los parámetros marcados «libre» se
/// ajustan con «Ajustar libres» desde los valores puestos a mano.
/// </summary>
public sealed partial class EditorViewModel : ObservableObject, IDisposable
{
    private static readonly CultureInfo Inv = CultureInfo.InvariantCulture;
    private const double FwhmPerSigma = 2.3548200450309493;   // 2√(2 ln 2)
    private static readonly Color DataColor = Color.FromRgb(0xD8, 0xD8, 0xDC);
    private static readonly Color FitColor = Color.FromRgb(0xFF, 0x6A, 0x5C);

    // Un sextete de un material sin datos magnéticos: Fe³⁺ de alto spin con una temperatura de orden supuesta
    private const double AssumedSpin = 2.5;
    private const double AssumedOrder = 950.0;
    // Componentes añadidas: espesor respecto a la mediana de las demás y σ de la distribución
    private const double AddedThickness = 0.25;

    /// <summary>Parámetros que se pueden ligar entre componentes (Simple), con su nombre.</summary>
    private static readonly (string Key, string Name)[] Linkable =
    {
        ("is", "IS"), ("qs", "QS / 2ε"), ("campo", "Campo B"), ("eta", "η"), ("ens", "Ensanch."),
        ("rens", "Razón ensanch."), ("sigma", "σ distrib."), ("d1", "δ₁"), ("e1", "ε₁"),
    };

    /// <summary>Una componente: dónde está en el modelo y su estado en los controles físicos.</summary>
    private sealed class Component
    {
        public int Layer, Site;
        public string Type = "singlet";   // singlet, doublet, sextet, doublet_dist, sextet_dist
        public string Phase = "", MossMaterial = "-";
        public bool Added;
        public readonly HashSet<string> Free = new();
        // Controles físicos
        public double Is0, Debye = 300, OrderTemperature, SaturationField, SextetRatio = 2, DoubletRatio = 1, Spin;
        public bool Antiferro, Powder = true, Assumed;

        public string Base => Type.Replace("_dist", "");
        public string Path => $"/layers/{Layer}/sites/{Site}";
    }

    private readonly MossEngine? _engine;
    private readonly SessionChannel? _channel;
    private readonly EditorContext _context;
    private readonly Action<string> _status;
    private readonly List<Component> _components = new();
    private int _originalCount;
    private int? _session;
    private JsonObject? _model;
    private JsonNode? _state;
    private double _initialChi2 = double.NaN;
    private double _referenceTemperature = 295;
    private IsotopeData? _isotope;
    private readonly Dictionary<int, double> _phaseLamb = new();
    private bool _loading;
    private bool _changingComponents;
    private string _ratioShape = "";
    // Errores del último ajuste, por ruta del modelo (para identificar y para guardar el ajuste)
    private readonly Dictionary<string, double> _errors = new();

    /// <summary>
    /// «Libertad total»: el editor parte de una propuesta vacía (sin candidato) y todas las
    /// componentes las pone el usuario.
    /// </summary>
    [ObservableProperty] private bool _isFreeMode;
    public bool HasComponents => _components.Count > 0;
    public string Title => IsFreeMode ? "Libertad total: componentes propias" : "Editor de componentes";
    public string RestoreTip => IsFreeMode ? "Quita todas las componentes y vuelve a la propuesta vacía"
                                           : "Vuelve al candidato refinado (sin las componentes añadidas)";
    partial void OnIsFreeModeChanged(bool value)
    {
        OnPropertyChanged(nameof(Title));
        OnPropertyChanged(nameof(RestoreTip));
    }

    /// <summary>Anchura natural Γ₀ (mm/s) del isótopo del modelo.</summary>
    private double Gamma0 => _isotope?.GammaMmS is { } g && !double.IsNaN(g) ? g : 0.097;
    [ObservableProperty] private string _widthText = "";

    public EditorViewModel(MossEngine? engine, EditorContext? context, Action<string> status)
    {
        _engine = engine;
        _context = context ?? EditorContext.Empty;
        _status = status;
        if (engine != null)
        {
            _channel = new SessionChannel(engine);
            _channel.Computed += OnComputed;
            _channel.Failed += msg => StatusText = "Error del motor: " + msg;
        }

        Isomer = Param("is", "IS", "mm/s", "0.000", 0.001);
        Quadrupole = Param("qs", "QS", "mm/s", "0.000", 0.001, "Desdoblamiento cuadrupolar");
        Asymmetry = Param("eta", "Asimetría η", "", "0.00", 0.01);
        Broadening = Param("ens", "Ensanch.", "× Γ₀", "0.00", 0.01,
            "Anchura de las líneas del absorbente en múltiplos de la natural Γ₀ = ħ/τ (vida media τ del estado excitado; " +
            "0.097 mm/s en ⁵⁷Fe). No baja de 1: por debajo de Γ₀ no hay líneas físicas");
        BroadeningRatio = Param("rens", "Razón ensanch.", "", "0.00", 0.01,
            "Anchura de las líneas exteriores entre la de las interiores (Γ₁₆/Γ₃₄ del sextete) o, sin campo, de la línea de " +
            "mayor velocidad entre la de menor (Γ+/Γ− del doblete). 1 = todas iguales; conserva el área de cada línea");
        Sigma = Param("sigma", "σ distrib.", "mm/s", "0.000", 0.001, "Anchura (σ) de la distribución gaussiana");
        Thickness = Param("espesor", "Espesor", "nm", "0", 1, "Espesor de la capa de la fase (nm): lo comparten todas sus componentes");
        Common = new[] { Isomer, Quadrupole, Asymmetry, Broadening, BroadeningRatio, Sigma, Thickness };

        Field = Param("campo", "Campo B", "T", "0.00", 0.01, "Campo hiperfino efectivo");
        Theta = Param(null, "Campo θ", "°", "0.0", 0.1, "Ángulo del campo hiperfino con el haz; solo sin «Isotrópico»");
        Beta = Param(null, "EFG β", "°", "0.0", 0.1, "Ángulo del eje principal del gradiente con el haz; solo sin «Isotrópico»");
        Lamb = Param(null, "f (Lamb-M.)", "", "0.000", 0.001, "Factor de Lamb–Mössbauer de la fase");
        NexusAngles = new[] { Field, Theta, Beta };

        Temperature = Param(null, "Temperatura", "K", "0", 1, "Temperatura de la medida: vale para todas las componentes");
        ExternalField = Param(null, "B externo", "T", "0.00", 0.01, "Campo externo aplicado: vale para todas las componentes");
        ExternalAngle = Param(null, "θ B externo", "°", "0.0", 0.1, "Ángulo del campo externo con el haz");
        Measurement = new[] { Temperature, ExternalField, ExternalAngle };
        Debye = Param(null, "θ Debye", "K", "0", 1, "Temperatura de Debye de la fase: da el factor f y el Doppler de segundo orden");
        Crystal = new[] { Debye };
        OrderTemperature = Param(null, "T orden", "K", "0", 1, "Temperatura de Curie o de Néel");
        SaturationField = Param(null, "B hf a 0 K", "T", "0.00", 0.01, "Campo hiperfino de saturación: el interno es este por la imanación de Brillouin");
        Magnetism = new[] { OrderTemperature, SaturationField };
        SextetRatio = Param(null, "A2/A3", "", "0.00", 0.01, "Razón entre las áreas de las líneas 2 y 3 del sextete (3 : x : 1)");
        DoubletRatio = Param(null, "A+/A−", "", "0.00", 0.01, "Razón entre las áreas de la línea de mayor y de menor velocidad del doblete");
        Areas = new[] { SextetRatio, DoubletRatio };

        SimpleField = Param("campo", "Campo H", "T", "0.00", 0.01, "Campo hiperfino (T)");
        SimpleRatio = Param(null, "A2/A3", "", "0.00", 0.01);
        Delta1 = Param("d1", "δ₁", "", "0.0000", 0.0001,
            "Acoplamiento del IS al parámetro distribuido: IS = IS medio + δ₁·(QS − QS medio), o + δ₁·(H − H medio) con distribución de campo");
        Epsilon1 = Param("e1", "ε₁", "mm/s/T", "0.0000", 0.0001, "Acoplamiento de ε al campo distribuido: ε = ε medio + ε₁·(H − H medio)");
        SimpleParameters = new[] { SimpleField, SimpleRatio, Delta1, Epsilon1 };

        Wire();
    }

    private EditorParameter Param(string? key, string label, string unit, string format, double step, string? help = null)
    {
        var p = new EditorParameter(key, label, unit, format, step, help);
        p.FreeChanged += free =>
        {
            if (Current is not { } c || key == null) return;
            if (free) c.Free.Add(key); else c.Free.Remove(key);
        };
        return p;
    }

    // ───── Controles ─────
    public EditorParameter Isomer { get; }
    public EditorParameter Quadrupole { get; }
    public EditorParameter Asymmetry { get; }
    public EditorParameter Broadening { get; }
    public EditorParameter BroadeningRatio { get; }
    public EditorParameter Sigma { get; }
    public EditorParameter Thickness { get; }
    public EditorParameter[] Common { get; }
    public EditorParameter Field { get; }
    public EditorParameter Theta { get; }
    public EditorParameter Beta { get; }
    public EditorParameter Lamb { get; }
    public EditorParameter[] NexusAngles { get; }
    public EditorParameter Temperature { get; }
    public EditorParameter ExternalField { get; }
    public EditorParameter ExternalAngle { get; }
    public EditorParameter[] Measurement { get; }
    public EditorParameter Debye { get; }
    public EditorParameter[] Crystal { get; }
    public EditorParameter OrderTemperature { get; }
    public EditorParameter SaturationField { get; }
    public EditorParameter[] Magnetism { get; }
    public EditorParameter SextetRatio { get; }
    public EditorParameter DoubletRatio { get; }
    public EditorParameter[] Areas { get; }
    public EditorParameter SimpleField { get; }
    public EditorParameter SimpleRatio { get; }
    public EditorParameter Delta1 { get; }
    public EditorParameter Epsilon1 { get; }
    public EditorParameter[] SimpleParameters { get; }

    public string[] Modes { get; } = { "Nexus", "Físico", "Simple" };
    [ObservableProperty] private int _modeIndex;
    public bool IsNexusMode => ModeIndex == 0;
    public bool IsPhysicalMode => ModeIndex == 1;
    public bool IsSimpleMode => ModeIndex == 2;
    // Las secciones de cada modo, solo con alguna componente (una propuesta empieza vacía)
    public bool ShowNexusSection => IsNexusMode && HasComponents;
    public bool ShowPhysicalSection => IsPhysicalMode && HasComponents;
    public bool ShowSimpleSection => IsSimpleMode && HasComponents;

    private void NotifySections()
    {
        OnPropertyChanged(nameof(HasComponents));
        OnPropertyChanged(nameof(ShowNexusSection));
        OnPropertyChanged(nameof(ShowPhysicalSection));
        OnPropertyChanged(nameof(ShowSimpleSection));
    }

    public string[] SpinOptions { get; } = { "0", "1/2", "1", "3/2", "2", "5/2", "3", "7/2" };
    public string[] OrderOptions { get; } = { "Ferro/ferri", "Antiferro" };
    [ObservableProperty] private int _spinIndex;
    [ObservableProperty] private int _orderIndex;
    [ObservableProperty] private bool _isotropic;
    [ObservableProperty] private bool _powder;
    [ObservableProperty] private bool _simplePowder;
    [ObservableProperty] private bool _canRemove;
    [ObservableProperty] private string _phaseText = "";
    [ObservableProperty] private string _shapeText = "";
    [ObservableProperty] private string _physicalText = "";
    [ObservableProperty] private string _assumedText = "";
    [ObservableProperty] private bool _showTheta = true;
    [ObservableProperty] private bool _showRatio = true;

    public ObservableCollection<EditorComponentItem> ComponentItems { get; } = new();
    [ObservableProperty] private int _componentIndex = -1;

    // ───── Estado ─────
    [ObservableProperty] private bool _isOpen;
    [ObservableProperty] private bool _isBusy;
    [ObservableProperty] private string _statusText = "";
    [ObservableProperty] private string _fitText = "";
    [ObservableProperty] private string _chi2Text = "";
    public event Action? PlotChanged;

    private Component? Current =>
        ComponentIndex >= 0 && ComponentIndex < _components.Count ? _components[ComponentIndex] : null;

    // ───── Abrir y cerrar ─────

    /// <summary>
    /// Abre la sesión con <c>session_load</c> (la petición la arma la verificación: mismos campos que
    /// <c>refine</c>). Devuelve la respuesta, que trae también <c>refinement</c>, o null si falló.
    /// </summary>
    public async Task<JsonNode?> Open(JsonObject loadRequest)
    {
        if (_channel == null) { StatusText = "El motor no está cargado."; return null; }
        await CloseSession();
        IsBusy = true;
        StatusText = "Refinando el candidato y abriendo el editor…";
        FitText = "";
        try
        {
            var r = await _channel.RunAsync(loadRequest);
            _session = r["session"]!.GetValue<int>();
            IsFreeMode = false;
            Load(r);
            IsOpen = true;
            return r;
        }
        catch (Exception ex)
        {
            StatusText = "No se puede editar: " + (ex is MossException ? ex.Message : ex.GetBaseException().Message);
            IsOpen = false;
            return null;
        }
        finally { IsBusy = false; }
    }

    /// <summary>
    /// «Proponer» (libertad total): abre una sesión con los datos calibrados y ninguna componente
    /// (<c>session_open</c> con <c>layers</c> vacío). El usuario añade las que quiera.
    /// </summary>
    public async Task<bool> OpenFree(JsonObject openRequest, double temperature)
    {
        if (_channel == null) { StatusText = "El motor no está cargado."; return false; }
        await CloseSession();
        IsBusy = true;
        FitText = "";
        try
        {
            var r = await _channel.RunAsync(openRequest);
            _session = r["session"]!.GetValue<int>();
            IsFreeMode = true;
            _referenceTemperature = temperature;
            _components.Clear();
            _phaseLamb.Clear();
            _errors.Clear();
            _originalCount = 0;
            _model = r["model"]!.DeepClone().AsObject();
            string isotope = _model["isotope"]?.ToString() ?? "Fe57";
            _isotope = _context.Isotopes.TryGetValue(isotope, out var iso) ? iso : null;
            _state = r;
            _initialChi2 = double.NaN;
            Temperature.Show(_referenceTemperature, 1, 1500);
            ExternalField.Show(0, 0, 15);
            ExternalAngle.Show(0, 0, 180);
            FillComponents(0);
            ShowState(r);
            PhaseText = ShapeText = WidthText = "";
            FitText = "Propuesta vacía: añada componentes en «Añadir componente», muévalas y ajústelas.";
            StatusText = "";
            IsOpen = true;
            PlotChanged?.Invoke();   // la gráfica pasa a la propuesta ahora que el editor está abierto
            return true;
        }
        catch (Exception ex)
        {
            StatusText = "No se pudo abrir la propuesta: " + (ex is MossException ? ex.Message : ex.GetBaseException().Message);
            IsOpen = false;
            return false;
        }
        finally { IsBusy = false; }
    }

    /// <summary>Cierra la sesión (al cargar otro espectro, volver a calibrar o elegir otro candidato).</summary>
    public void Close()
    {
        if (!IsOpen && _session == null) return;
        _ = CloseSession();
        IsOpen = false;
        _state = null;
        _model = null;
        _components.Clear();
        _errors.Clear();
        ComponentItems.Clear();
        NotifySections();
        IsFreeMode = false;
        StatusText = FitText = Chi2Text = "";
        PlotChanged?.Invoke();
    }

    private async Task CloseSession()
    {
        if (_session is not { } id || _channel == null) return;
        _session = null;
        _channel.Discard();
        try { await _channel.RunAsync(new JsonObject { ["command"] = "session_close", ["session"] = id }); }
        catch (Exception) { /* ya estaba cerrada */ }
    }

    public void Dispose()
    {
        Close();
        _channel?.Dispose();
    }

    // Componentes, fases y controles físicos a partir de la respuesta de session_load
    private void Load(JsonNode r)
    {
        var refinement = r["refinement"]!;
        _referenceTemperature = refinement["temperature"] is JsonValue t && t.TryGetValue<double>(out var tv) ? tv : 295;
        _components.Clear();
        _phaseLamb.Clear();
        _model = r["model"]!.DeepClone().AsObject();
        string isotope = _model["isotope"]?.ToString() ?? "Fe57";
        _isotope = _context.Isotopes.TryGetValue(isotope, out var iso) ? iso : null;
        var phases = refinement["phases"]?.AsArray() ?? new JsonArray();
        for (int l = 0; l < phases.Count; l++)
        {
            var p = phases[l]!;
            _phaseLamb[l] = Num(p["lamb_moessbauer"]);
            var sites = p["sites"]?.AsArray() ?? new JsonArray();
            for (int s = 0; s < sites.Count; s++)
            {
                var site = sites[s]!;
                var (layer, index) = ParseSitePath(site["path"]?.ToString()) ?? (l, s);
                _components.Add(new Component
                {
                    Layer = layer, Site = index, Type = site["type"]?.ToString() ?? "singlet",
                    Phase = p["name"]?.ToString() ?? $"Fase {l + 1}", MossMaterial = p["moss_material"]?.ToString() ?? "-",
                });
            }
        }
        _originalCount = _components.Count;
        _errors.Clear();
        foreach (var c in _components) EnsureCouplings(c);
        _state = r;
        _initialChi2 = Num(r["chi2_reduced"]);
        Temperature.Show(_referenceTemperature, 1, 1500);
        ExternalField.Show(0, 0, 15);
        ExternalAngle.Show(0, 0, 180);
        if (IsPhysicalMode) foreach (var c in _components) Derive(c);
        FillComponents(0);
        ShowState(r);
        StatusText = "";
    }

    private static (int, int)? ParseSitePath(string? path)
    {
        var parts = path?.Trim('/').Split('/');
        if (parts is not { Length: 4 } || parts[0] != "layers" || parts[2] != "sites") return null;
        return int.TryParse(parts[1], out var l) && int.TryParse(parts[3], out var s) ? (l, s) : null;
    }

    private void FillComponents(int select)
    {
        _loading = true;
        ComponentItems.Clear();
        for (int i = 0; i < _components.Count; i++)
        {
            var c = _components[i];
            string type = TypeName(c.Type) + (c.Type.EndsWith("_dist") ? " (distrib.)" : "");
            ComponentItems.Add(new EditorComponentItem(new SolidColorBrush(VerificationViewModel.Palette[i % VerificationViewModel.Palette.Length]),
                                                       $"{i + 1} · {type} — {c.Phase}"));
        }
        ComponentIndex = -1;
        _loading = false;
        ComponentIndex = _components.Count == 0 ? -1 : Math.Clamp(select, 0, _components.Count - 1);
        NotifySections();
    }

    private static string TypeName(string type) => type.Replace("_dist", "") switch
    {
        "singlet" => "singlete", "doublet" => "doblete", "sextet" => "sextete", var t => t,
    };

    partial void OnComponentIndexChanged(int value)
    {
        if (_loading || Current == null) return;
        ShowComponent();
        PlotChanged?.Invoke();
    }

    partial void OnModeIndexChanged(int value)
    {
        OnPropertyChanged(nameof(IsNexusMode));
        OnPropertyChanged(nameof(IsPhysicalMode));
        OnPropertyChanged(nameof(IsSimpleMode));
        NotifySections();
        if (_model == null) return;
        if (value == 1)
        {
            // Al entrar en el modo físico, unos controles que reproducen los valores actuales
            ExternalField.Show(0, 0, 15);
            ExternalAngle.Show(0, 0, 180);
            foreach (var c in _components) Derive(c);
        }
        ShowComponent();
        Submit();
    }

    // ───── Valores en el modelo ─────

    private JsonObject LayerOf(Component c) => _model!["layers"]![c.Layer]!.AsObject();
    private JsonObject SiteOf(Component c) => LayerOf(c)["sites"]![c.Site]!.AsObject();

    private static JsonObject? Distribution(JsonObject site) =>
        site["distributions"] is JsonArray { Count: > 0 } d ? d[0] as JsonObject : null;

    // Los acoplamientos existen en el modelo para poder ajustarlos y ligarlos
    private void EnsureCouplings(Component c)
    {
        if (!c.Type.EndsWith("_dist") || Distribution(SiteOf(c)) is not { } d) return;
        var cp = d["couplings"] as JsonObject ?? new JsonObject();
        if (cp["isomer"] == null) cp["isomer"] = 0.0;
        if (c.Type == "sextet_dist" && cp["quadrupole"] == null) cp["quadrupole"] = 0.0;
        d["couplings"] = cp;
    }

    private double Get(Component c, string key)
    {
        var site = SiteOf(c);
        double N(string k, double def = 0) => site[k] is JsonValue v && v.TryGetValue<double>(out var x) ? x : def;
        return key switch
        {
            "is" => N("isomer"),
            "qs" => N("quadrupole"),
            "campo" => N("magnetic_field"),
            "theta" => N("magnetic_theta"),
            "beta" => N("quadrupole_beta"),
            "eta" => N("quadrupole_asymmetry"),
            "ens" => N("broadening", 1),
            "rens" => N("broadening_ratio", 1),
            "iso" => site["isotropic"] is JsonValue b && b.TryGetValue<bool>(out var iso) && iso ? 1 : 0,
            "sigma" => Num(Distribution(site)?["fwhm"]) / FwhmPerSigma,
            "espesor" => Num(LayerOf(c)["thickness"]),
            "f" => site["lamb_moessbauer"] != null ? N("lamb_moessbauer")
                   : _phaseLamb.TryGetValue(c.Layer, out var f) ? f : 0.8,
            "d1" => Num(Distribution(site)?["couplings"]?["isomer"]) is var d1 && !double.IsNaN(d1) ? d1 : 0,
            "e1" => Num(Distribution(site)?["couplings"]?["quadrupole"]) is var e1 && !double.IsNaN(e1) ? e1 : 0,
            _ => throw new ArgumentException(key),
        };
    }

    private void Set(Component c, string key, double value)
    {
        var site = SiteOf(c);
        switch (key)
        {
            case "is": site["isomer"] = value; break;
            case "qs": site["quadrupole"] = value; break;
            case "campo": site["magnetic_field"] = value; break;
            case "theta": site["magnetic_theta"] = value; break;
            case "beta": site["quadrupole_beta"] = value; break;
            case "eta": site["quadrupole_asymmetry"] = value; break;
            case "ens": site["broadening"] = value; break;
            case "rens": site["broadening_ratio"] = value; break;
            case "iso": site["isotropic"] = value > 0.5; break;
            case "sigma": if (Distribution(site) is { } d) d["fwhm"] = value * FwhmPerSigma; break;
            case "espesor": LayerOf(c)["thickness"] = value; break;
            case "f":
                // f es de la fase: igual en todos sus sitios
                foreach (var s in LayerOf(c)["sites"]!.AsArray()) s!["lamb_moessbauer"] = value;
                _phaseLamb[c.Layer] = value;
                break;
            case "d1": if (Distribution(site)?["couplings"] is JsonObject c1) c1["isomer"] = value; break;
            case "e1": if (Distribution(site)?["couplings"] is JsonObject c2) c2["quadrupole"] = value; break;
            default: throw new ArgumentException(key);
        }
    }

    /// <summary>Ruta del parámetro en el modelo, para ajustar y ligar.</summary>
    private static string PathOf(Component c, string key) => key switch
    {
        "is" => c.Path + "/isomer",
        "qs" => c.Path + "/quadrupole",
        "campo" => c.Path + "/magnetic_field",
        "eta" => c.Path + "/quadrupole_asymmetry",
        "ens" => c.Path + "/broadening",
        "rens" => c.Path + "/broadening_ratio",
        "sigma" => c.Path + "/distributions/0/fwhm",
        "espesor" => $"/layers/{c.Layer}/thickness",
        "d1" => c.Path + "/distributions/0/couplings/isomer",
        "e1" => c.Path + "/distributions/0/couplings/quadrupole",
        _ => throw new ArgumentException(key),
    };

    /// <summary>La componente y la clave de una ruta del modelo (null si no es de ninguna).</summary>
    private (int Index, string Key)? FromPath(string path)
    {
        for (int i = 0; i < _components.Count; i++)
            foreach (var key in new[] { "is", "qs", "campo", "eta", "ens", "rens", "sigma", "d1", "e1", "espesor" })
                if (PathOf(_components[i], key) == path) return (i, key);
        return null;
    }

    /// <summary>Si una componente del tipo dado tiene el parámetro (como <c>editor.admite</c>).</summary>
    private static bool Admits(string type, string key) => key switch
    {
        "qs" or "rens" => !type.StartsWith("singlet"),
        "campo" => type.StartsWith("sextet"),
        "sigma" or "d1" => type.EndsWith("_dist"),
        "e1" => type == "sextet_dist",
        _ => true,
    };

    /// <summary>Forma actual según los valores: con campo, sextete; con QS, doblete.</summary>
    private string Shape(Component c) =>
        Get(c, "campo") > 0.05 ? "sextet" : Math.Abs(Get(c, "qs")) > 0.005 ? "doublet" : "singlet";

    /// <summary>El gradiente va con el campo (β = θ, el QS es 2ε) si hay campo, salvo en los dobletes del ajuste.</summary>
    private bool GradientWithField(Component c) => Get(c, "campo") > 0.05 && c.Base != "doublet";

    // ───── Física (modo «Físico») ─────

    private double DopplerShift(Component c) => _isotope is { } i
        ? MossbauerPhysics.SecondOrderDoppler(Temperature.Value, c.Debye, i.MassU)
          - MossbauerPhysics.SecondOrderDoppler(_referenceTemperature, c.Debye, i.MassU)
        : 0.0;

    private double Magnetization(Component c) =>
        MossbauerPhysics.ReducedMagnetization(Temperature.Value, c.OrderTemperature, c.Spin);

    /// <summary>Controles físicos que reproducen los valores actuales (sin campo externo).</summary>
    private void Derive(Component c)
    {
        c.Debye = DebyeFor(Get(c, "f"));
        c.Is0 = Get(c, "is") - DopplerShift(c);
        c.Assumed = false;
        if (_context.Physics.TryGetValue(c.MossMaterial, out var m) && m.OrderTemperature > 0)
        {
            c.Spin = m.Spin;
            c.OrderTemperature = m.OrderTemperature;
            c.Antiferro = m.Antiferro;
            c.SaturationField = m.Field0K;
        }
        else
        {
            c.Spin = 0;
            c.OrderTemperature = 0;
            c.Antiferro = false;
            c.SaturationField = 0;
        }
        double field = Get(c, "campo");
        if (field > 0.5)
        {
            if (Magnetization(c) <= 0)
            {
                // Sin datos magnéticos (o incompatibles con el campo medido): unos supuestos
                c.Spin = AssumedSpin;
                c.OrderTemperature = Math.Max(AssumedOrder, 1.5 * Temperature.Value);
                c.Antiferro = false;
                c.Assumed = true;
            }
            c.SaturationField = field / Magnetization(c);
        }
        else if (Magnetization(c) > 0)
        {
            c.SaturationField = 0;   // el material está ordenado pero la componente no tiene campo
        }
        c.Powder = Get(c, "iso") > 0.5;
        c.SextetRatio = c.Powder ? 2.0 : MossbauerPhysics.SextetRatio(Get(c, "theta"));
        c.DoubletRatio = c.Powder ? 1.0 : MossbauerPhysics.DoubletRatio(Get(c, "beta"));
    }

    /// <summary>θ Debye que da el factor f a la temperatura actual (f crece con θ).</summary>
    private double DebyeFor(double f)
    {
        if (_isotope is not { } i) return 300.0;
        double F(double debye) => MossbauerPhysics.LambMoessbauer(Temperature.Value, debye, i.EnergyEv, i.MassU);
        double lo = 5, hi = 5000;
        if (f <= F(lo)) return lo;
        if (f >= F(hi)) return hi;
        for (int k = 0; k < 60; k++)
        {
            double mid = Math.Sqrt(lo * hi);
            if (F(mid) < f) lo = mid; else hi = mid;
        }
        return Math.Sqrt(lo * hi);
    }

    /// <summary>Valores del motor a partir de los controles físicos (como <c>PhysicalControls</c>).</summary>
    private void ApplyPhysics(Component c)
    {
        Set(c, "is", c.Is0 + DopplerShift(c));
        if (_isotope is { } i) SetLayerLamb(c, MossbauerPhysics.LambMoessbauer(Temperature.Value, c.Debye, i.EnergyEv, i.MassU));
        double ext = ExternalField.Value;
        double internalField = c.SaturationField * Magnetization(c);
        Set(c, "campo", internalField == 0 ? ext : c.Antiferro ? Math.Sqrt(internalField * internalField + ext * ext) : Math.Abs(internalField - ext));
        bool oriented = ext > 0 && !(c.Antiferro && internalField > 0);
        bool iso = c.Powder && !oriented;
        double theta = oriented ? ExternalAngle.Value : iso ? 0.0 : MossbauerPhysics.SextetAngle(c.SextetRatio);
        Set(c, "theta", theta);
        // En el sextete el gradiente va con el campo (el QS es 2ε); en el doblete, según A+/A−
        Set(c, "beta", iso ? 0.0 : GradientWithField(c) ? theta : MossbauerPhysics.DoubletAngle(c.DoubletRatio));
        Set(c, "iso", iso ? 1 : 0);
    }

    private void SetLayerLamb(Component c, double f) => Set(c, "f", Math.Clamp(f, 0.001, 1));

    // Lo que es de la fase (espesor, f, θ Debye) es igual en todas sus componentes
    private void PropagatePhase(Component origin)
    {
        foreach (var c in _components)
            if (c != origin && c.Layer == origin.Layer) c.Debye = origin.Debye;
    }

    // ───── Cambios ─────

    private void Wire()
    {
        Isomer.Changed += x => Change(c => { if (IsPhysicalMode) c.Is0 = x; else Set(c, "is", x); });
        Quadrupole.Changed += x => Change(c => Set(c, "qs", x));
        Asymmetry.Changed += x => Change(c => Set(c, "eta", Math.Clamp(x, 0, 1)));
        Broadening.Changed += x => Change(c => Set(c, "ens", Math.Max(1.0, x)));
        BroadeningRatio.Changed += x => Change(c => Set(c, "rens", Math.Clamp(x, 0.2, 5)));
        Sigma.Changed += x => Change(c => Set(c, "sigma", Math.Max(0, x)));
        Thickness.Changed += x => Change(c => Set(c, "espesor", Math.Max(0.1, x)));
        Action<double> field = x => Change(c =>
        {
            Set(c, "campo", Math.Max(0, x));
            if (GradientWithField(c)) Set(c, "beta", Get(c, "theta"));
        });
        Field.Changed += field;
        SimpleField.Changed += field;
        Theta.Changed += x => Change(c =>
        {
            Set(c, "theta", x);
            if (GradientWithField(c)) Set(c, "beta", x);
        });
        Beta.Changed += x => Change(c => Set(c, "beta", x));
        Lamb.Changed += x => Change(c => SetLayerLamb(c, x));

        Temperature.Changed += _ => Change(_ => { });
        ExternalField.Changed += _ => Change(_ => { });
        ExternalAngle.Changed += _ => Change(_ => { });
        Debye.Changed += x => Change(c => c.Debye = Math.Max(5, x));
        OrderTemperature.Changed += x => Change(c => c.OrderTemperature = Math.Max(0, x));
        SaturationField.Changed += x => Change(c => c.SaturationField = Math.Max(0, x));
        SextetRatio.Changed += x => Change(c => c.SextetRatio = Math.Clamp(x, 0, 4));
        DoubletRatio.Changed += x => Change(c => c.DoubletRatio = Math.Clamp(x, 0.6, 3));

        SimpleRatio.Changed += x => Change(c => SetRatio(c, x));
        Delta1.Changed += x => Change(c => Set(c, "d1", x));
        Epsilon1.Changed += x => Change(c => Set(c, "e1", x));
    }

    partial void OnIsotropicChanged(bool value) => Change(c => Set(c, "iso", value ? 1 : 0));
    partial void OnPowderChanged(bool value) => Change(c => c.Powder = value);
    partial void OnSimplePowderChanged(bool value) => Change(c => Set(c, "iso", value ? 1 : 0), refreshRatio: true);
    partial void OnSpinIndexChanged(int value) => Change(c => c.Spin = SpinValue(value));
    partial void OnOrderIndexChanged(int value) => Change(c => c.Antiferro = value == 1);

    private static double SpinValue(int index) => Math.Clamp(index, 0, 7) / 2.0;

    /// <summary>Tras un cambio en un control: recalcula lo que depende de él y pide el espectro.</summary>
    private void Change(Action<Component> action, bool refreshRatio = false)
    {
        if (_loading || _model == null || Current is not { } c) return;
        action(c);
        PropagatePhase(c);
        if (IsPhysicalMode) foreach (var k in _components) ApplyPhysics(k);
        ApplyConstraints();
        ShowDerived(c, refreshRatio);
        Submit();
    }

    // Simple: razón de áreas → ángulos (como en los controles físicos), sin polvo
    private void SetRatio(Component c, double r)
    {
        Set(c, "iso", 0);
        if (Get(c, "campo") > 0.05)
        {
            c.SextetRatio = Math.Clamp(r, 0, 4);
            Set(c, "theta", MossbauerPhysics.SextetAngle(c.SextetRatio));
            if (GradientWithField(c)) Set(c, "beta", Get(c, "theta"));
        }
        else
        {
            c.DoubletRatio = Math.Clamp(r, 0.6, 3);
            Set(c, "beta", MossbauerPhysics.DoubletAngle(c.DoubletRatio));
        }
        _loading = true;
        SimplePowder = false;
        _loading = false;
    }

    private void Submit()
    {
        if (_session is not { } id || _model == null || _channel == null || _changingComponents) return;
        _channel.Submit(new JsonObject { ["command"] = "session_set", ["session"] = id, ["model"] = _model.DeepClone() });
    }

    private void OnComputed(JsonNode state, double ms)
    {
        if (_session is not { } id || state["session"]?.GetValue<int>() != id) return;   // de una sesión ya cerrada
        _state = state;
        ShowState(state);
        _status(string.Create(Inv, $"Editor: χ² reducido {Num(state["chi2_reduced"]):0.000} · motor {ms:0} ms"));
    }

    // ───── Restricciones ─────

    private List<JsonObject> Constraints() =>
        _model?["constraints"] is JsonArray a ? a.OfType<JsonObject>().ToList() : new List<JsonObject>();

    // Los valores de los parámetros ligados, a partir de los de su referencia (como en el motor)
    private void ApplyConstraints()
    {
        foreach (var r in Constraints())
        {
            if (FromPath(r["path"]!.ToString()) is not { } t || FromPath(r["reference"]!.ToString()) is not { } s) continue;
            double k = Num(r["factor"]) is var f && !double.IsNaN(f) ? f : 1;
            double o = Num(r["offset"]) is var off && !double.IsNaN(off) ? off : 0;
            // σ: la regla está en FWHM; el desplazamiento, también
            double refValue = Get(_components[s.Index], s.Key) * (s.Key == "sigma" ? FwhmPerSigma : 1);
            double v = k * refValue + o;
            Set(_components[t.Index], t.Key, t.Key == "sigma" ? v / FwhmPerSigma : v);
        }
    }

    private (JsonObject Rule, int Reference)? RuleOf(int index, string key)
    {
        if (index < 0 || index >= _components.Count) return null;
        string path = PathOf(_components[index], key);
        foreach (var r in Constraints())
            if (r["path"]?.ToString() == path && FromPath(r["reference"]!.ToString()) is { } s) return (r, s.Index);
        return null;
    }

    private string Describe(JsonObject r)
    {
        var t = FromPath(r["path"]!.ToString());
        var s = FromPath(r["reference"]!.ToString());
        if (t == null || s == null) return $"{r["path"]} = k · {r["reference"]} + c";
        string name = Linkable.FirstOrDefault(l => l.Key == t.Value.Key).Name ?? t.Value.Key;
        double k = Num(r["factor"]) is var f && !double.IsNaN(f) ? f : 1;
        double c = Num(r["offset"]) is var o && !double.IsNaN(o) ? o : 0;
        if (t.Value.Key == "sigma") c /= FwhmPerSigma;
        string ks = Math.Abs(k - 1) < 1e-12 ? "" : Short(k) + " × ";
        string cs = Math.Abs(c) < 1e-12 ? "" : (c < 0 ? " − " : " + ") + Short(Math.Abs(c));
        return $"{name} de {t.Value.Index + 1} = {ks}{name} de {s.Value.Index + 1}{cs}";
    }

    // Con 4 cifras significativas y sin ceros de más: 0.1, 1.25, 2
    private static string Short(double x) => x.ToString("G4", Inv);

    public ObservableCollection<ConstraintRow> ConstraintRows { get; } = new();
    public ObservableCollection<string> LinkParameters { get; } = new();
    public ObservableCollection<string> LinkReferences { get; } = new();
    private readonly List<string> _linkKeys = new();
    private readonly List<int> _linkIndices = new();
    [ObservableProperty] private int _linkParameterIndex = -1;
    [ObservableProperty] private int _linkReferenceIndex = -1;
    [ObservableProperty] private decimal? _linkFactor = 1;
    [ObservableProperty] private decimal? _linkOffset = 0;
    [ObservableProperty] private bool _canLink;
    public bool HasConstraints => ConstraintRows.Count > 0;

    private void FillConstraints()
    {
        ConstraintRows.Clear();
        var rules = Constraints();
        for (int i = 0; i < rules.Count; i++) ConstraintRows.Add(new ConstraintRow(Describe(rules[i]), i));
        OnPropertyChanged(nameof(HasConstraints));
        bool was = _loading;
        _loading = true;
        LinkParameters.Clear();
        _linkKeys.Clear();
        if (Current is { } c)
            foreach (var (key, name) in Linkable)
                // Ni uno ya ligado ni uno que es referencia de otro (no hay cadenas)
                if (Admits(c.Type, key) && RuleOf(ComponentIndex, key) == null
                    && rules.All(r => r["reference"]?.ToString() != PathOf(c, key)))
                {
                    _linkKeys.Add(key);
                    LinkParameters.Add(name);
                }
        LinkParameterIndex = _linkKeys.Count > 0 ? 0 : -1;
        _loading = was;
        FillReferences();
    }

    partial void OnLinkParameterIndexChanged(int value)
    {
        if (!_loading) FillReferences();
    }

    private void FillReferences()
    {
        LinkReferences.Clear();
        _linkIndices.Clear();
        if (LinkParameterIndex >= 0 && LinkParameterIndex < _linkKeys.Count)
        {
            string key = _linkKeys[LinkParameterIndex];
            for (int i = 0; i < _components.Count; i++)
            {
                // Ni ella misma ni una cuyo parámetro ya está ligado (no hay cadenas)
                if (i == ComponentIndex || !Admits(_components[i].Type, key) || RuleOf(i, key) != null) continue;
                _linkIndices.Add(i);
                LinkReferences.Add($"componente {i + 1}");
            }
        }
        LinkReferenceIndex = _linkIndices.Count > 0 ? 0 : -1;
        CanLink = _linkIndices.Count > 0 && !IsBusy;
    }

    [RelayCommand]
    private async Task Link()
    {
        if (Current is not { } c || LinkParameterIndex < 0 || LinkReferenceIndex < 0) return;
        string key = _linkKeys[LinkParameterIndex];
        var reference = _components[_linkIndices[LinkReferenceIndex]];
        double k = (double)(LinkFactor ?? 1), off = (double)(LinkOffset ?? 0);
        var rules = Constraints().Select(r => (JsonNode)r.DeepClone()).ToList();
        rules.Add(new JsonObject
        {
            ["path"] = PathOf(c, key), ["reference"] = PathOf(reference, key),
            ["factor"] = k, ["offset"] = key == "sigma" ? off * FwhmPerSigma : off,
        });
        await SendConstraints(rules, "No se pudo ligar");
    }

    [RelayCommand]
    private async Task Unlink(ConstraintRow? row)
    {
        if (row == null) return;
        var rules = Constraints().Select(r => (JsonNode)r.DeepClone()).ToList();
        if (row.Index < 0 || row.Index >= rules.Count) return;
        rules.RemoveAt(row.Index);
        await SendConstraints(rules, "No se pudo quitar la restricción");
    }

    private async Task SendConstraints(List<JsonNode> rules, string failure)
    {
        var r = await Exclusive(id => new JsonObject
        {
            ["command"] = "session_constrain", ["session"] = id, ["constraints"] = new JsonArray(rules.ToArray()),
        }, failure);
        if (r == null) return;
        TakeModel(r);
        // Un parámetro ligado ya no se ajusta por sí solo
        foreach (var rule in Constraints())
            if (FromPath(rule["path"]!.ToString()) is { } t) _components[t.Index].Free.Remove(t.Key);
        FitText = "";
        ShowComponent();
        ShowState(r);
    }

    // ───── Órdenes ─────

    /// <summary>
    /// Una orden que cambia la sesión, después del cambio pendiente de los controles. null si
    /// falló (el mensaje queda en <see cref="FitText"/>).
    /// </summary>
    private async Task<JsonNode?> Exclusive(Func<int, JsonObject> build, string failure, string? busy = null)
    {
        if (_session is not { } id || _channel == null || IsBusy) return null;
        IsBusy = true;
        CanLink = false;
        if (busy != null) FitText = busy;
        try
        {
            // El modelo de los controles primero: la orden parte de él
            _channel.Submit(new JsonObject { ["command"] = "session_set", ["session"] = id, ["model"] = _model!.DeepClone() });
            var r = await _channel.RunAsync(build(id));
            if (_session != id) return null;
            return r;
        }
        catch (Exception ex)
        {
            FitText = failure + ": " + (ex is MossException ? ex.Message : ex.GetBaseException().Message);
            return null;
        }
        finally
        {
            IsBusy = false;
            FillReferences();
        }
    }

    // El modelo de la sesión pasa a los controles (tras ajustar, ligar, añadir o restaurar)
    private void TakeModel(JsonNode state)
    {
        _model = state["model"]!.DeepClone().AsObject();
        foreach (var c in _components) EnsureCouplings(c);
        _state = state;
    }

    [RelayCommand]
    private async Task Fit()
    {
        var paths = new List<string>();
        var labels = new Dictionary<string, string>();
        for (int i = 0; i < _components.Count; i++)
        {
            var c = _components[i];
            foreach (var key in c.Free)
            {
                if (IsPhysicalMode && key == "campo") continue;      // sale de los controles físicos
                if (RuleOf(i, key) != null) continue;                // sigue a su referencia
                if (!Admits(c.Type, key)) continue;
                string path = PathOf(c, key);
                if (paths.Contains(path)) continue;                  // el espesor es de la fase
                paths.Add(path);
                labels[path] = $"{i + 1}·{Linkable.FirstOrDefault(l => l.Key == key).Name ?? (key == "espesor" ? "espesor" : key)}";
            }
        }
        if (paths.Count == 0) { FitText = "Marque como «libre» algún parámetro."; return; }
        var r = await Exclusive(id => new JsonObject
        {
            ["command"] = "session_fit", ["session"] = id,
            ["parameters"] = new JsonArray(paths.Select(p => (JsonNode)new JsonObject { ["path"] = p }).ToArray()),
            ["baseline"] = new JsonObject { ["fit"] = true },
        }, "No se pudo ajustar", "Ajustando los parámetros libres…");
        if (r == null) return;
        TakeModel(r);
        if (IsPhysicalMode) foreach (var c in _components) c.Is0 = Get(c, "is") - DopplerShift(c);
        var fit = r["fit"]!;
        var parts = new List<string>();
        _errors.Clear();
        foreach (var p in fit["parameters"]?.AsArray() ?? new JsonArray())
            if (p?["path"]?.ToString() is { } ep && Num(p["error"]) is var ev && !double.IsNaN(ev)) _errors[ep] = ev;
        foreach (var c in fit["constrained"]?.AsArray() ?? new JsonArray())
            if (c?["path"]?.ToString() is { } cp && Num(c["error"]) is var cv && !double.IsNaN(cv)) _errors[cp] = cv;
        foreach (var p in fit["parameters"]?.AsArray() ?? new JsonArray())
        {
            string path = p!["path"]?.ToString() ?? "";
            if (!labels.TryGetValue(path, out var label)) continue;
            double value = Num(p["value"]), error = Num(p["error"]);
            if (path.EndsWith("/fwhm")) { value /= FwhmPerSigma; error /= FwhmPerSigma; }
            parts.Add($"{label} {WithError(value, error)}" + (p["at_limit"]?.GetValue<bool>() == true ? " (en el límite)" : ""));
        }
        var warnings = fit["warnings"]?.AsArray().Select(w => "⚠ " + w).ToList() ?? new();
        FitText = string.Create(Inv, $"Ajustado: χ² reducido {Num(r["chi2_reduced"]):0.000}") +
                  (fit["converged"]?.GetValue<bool>() == true ? "" : " (no convergió)") + "\n" +
                  string.Join(" · ", parts) + (warnings.Count > 0 ? "\n" + string.Join("\n", warnings) : "");
        ShowComponent();
        ShowState(r);
    }

    [RelayCommand]
    private async Task Restore()
    {
        int select = ComponentIndex;
        var r = await Exclusive(id => new JsonObject { ["command"] = "session_restore", ["session"] = id }, "No se pudo restaurar");
        if (r == null) return;
        // Vuelve el modelo del refinamiento: sin las componentes añadidas, con las casillas «libre»
        _components.RemoveRange(_originalCount, _components.Count - _originalCount);
        _errors.Clear();
        TakeModel(r);
        if (IsPhysicalMode)
        {
            Temperature.Show(_referenceTemperature, 1, 1500);
            ExternalField.Show(0, 0, 15);
            ExternalAngle.Show(0, 0, 180);
            foreach (var c in _components) Derive(c);
        }
        FitText = IsFreeMode ? "Propuesta vacía de nuevo." : "Restaurado el candidato refinado (escala y fondo incluidos).";
        FillComponents(select);
        ShowState(r);
    }

    // ───── Añadir y quitar componentes ─────
    public string[] AddTypes { get; } =
        { "Singlete", "Doblete", "Sextete", "Doblete (distribución de QS)", "Sextete (distribución de campo)" };
    private static readonly string[] AddKeys = { "singlet", "doublet", "sextet", "doublet_dist", "sextet_dist" };
    [ObservableProperty] private int _addTypeIndex = 1;
    [ObservableProperty] private decimal? _addIsomer = 0.3m;
    [ObservableProperty] private decimal? _addQuadrupole = 0.7m;
    [ObservableProperty] private decimal? _addField = 33m;
    public bool AddHasQuadrupole => AddTypeIndex != 0;
    public bool AddHasField => AddTypeIndex is 2 or 4;
    public string AddQuadrupoleLabel => AddHasField ? "2ε (mm/s)" : "QS (mm/s)";

    partial void OnAddTypeIndexChanged(int value)
    {
        OnPropertyChanged(nameof(AddHasQuadrupole));
        OnPropertyChanged(nameof(AddHasField));
        OnPropertyChanged(nameof(AddQuadrupoleLabel));
        if (AddHasField && AddQuadrupole == 0.7m) AddQuadrupole = 0;
        else if (!AddHasField && AddQuadrupole == 0) AddQuadrupole = 0.7m;
    }

    /// <summary>
    /// Añade una componente que no estaba en el ajuste, en una fase propia de material genérico
    /// (como las sin identificar del refinamiento): su cantidad sale de su espesor y no cambia los
    /// pesos de las demás.
    /// </summary>
    [RelayCommand]
    private async Task AddComponent()
    {
        if (_model == null) return;
        string type = AddKeys[Math.Clamp(AddTypeIndex, 0, AddKeys.Length - 1)];
        string b = type.Replace("_dist", "");
        double isomer = (double)(AddIsomer ?? 0), qs = b == "singlet" ? 0 : (double)(AddQuadrupole ?? 0);
        double field = b == "sextet" ? (double)(AddField ?? 0) : 0;
        if (b == "sextet" && !(field > 0)) { FitText = "El campo de un sextete debe ser positivo."; return; }

        string isotope = _model["isotope"]?.ToString() ?? "Fe57";
        string material = isotope == "Fe57" ? "Fe2O3" : isotope == "Sn119" ? "SnO2"
            : LayerMaterialName(0) ?? "Fe2O3";
        var thicknesses = _components.Select(c => Get(c, "espesor")).OrderBy(x => x).ToList();
        var widths = _components.Select(c => Get(c, "ens")).OrderBy(x => x).ToList();
        // En una propuesta propia, el espesor de las demás (o 5 µm, tₐ ≈ 1 en Fe₂O₃ natural)
        double thickness = thicknesses.Count > 0 ? (IsFreeMode ? 1.0 : AddedThickness) * thicknesses[thicknesses.Count / 2]
                         : IsFreeMode ? 5000 : 100;
        var site = new JsonObject
        {
            ["weight"] = 1.0, ["isomer"] = isomer, ["quadrupole"] = qs, ["magnetic_field"] = field,
            ["isotropic"] = true, ["broadening"] = widths.Count > 0 ? widths[widths.Count / 2] : IsFreeMode ? 1.5 : 1.0,
        };
        if (_context.MaterialLamb.TryGetValue(material, out var f)) site["lamb_moessbauer"] = f;
        if (type.EndsWith("_dist"))
        {
            var d = new JsonObject
            {
                ["parameter"] = type == "sextet_dist" ? "magnetic_field" : "quadrupole",
                ["fwhm"] = (type == "sextet_dist" ? 2.0 : 0.2) * FwhmPerSigma, ["points"] = 31,
                ["couplings"] = type == "sextet_dist" ? new JsonObject { ["isomer"] = 0.0, ["quadrupole"] = 0.0 }
                                                      : new JsonObject { ["isomer"] = 0.0 },
            };
            site["distributions"] = new JsonArray(d);
        }
        var layer = new JsonObject { ["material"] = material, ["thickness"] = thickness, ["sites"] = new JsonArray(site) };

        _changingComponents = true;
        var r = await Exclusive(id => new JsonObject { ["command"] = "session_add", ["session"] = id, ["layer"] = layer },
                                "No se pudo añadir la componente", "Añadiendo la componente…");
        _changingComponents = false;
        if (r == null) return;
        int layerIndex = r["model"]!["layers"]!.AsArray().Count - 1;
        int number = _components.Count - _originalCount + 1;
        var c = new Component
        {
            Layer = layerIndex, Site = 0, Type = type, Phase = IsFreeMode ? $"propia ({number})" : $"añadida ({number})",
            MossMaterial = "-", Added = true,
        };
        _components.Add(c);
        if (f > 0) _phaseLamb[layerIndex] = f;
        TakeModel(r);
        bool rescaled = IsFreeMode && _components.Count == 1 && ScaleToData(c, r);
        if (IsPhysicalMode) { Derive(c); ApplyPhysics(c); }
        FitText = "";
        FillComponents(_components.Count - 1);
        ShowState(r);
        if (IsPhysicalMode || rescaled) Submit();
    }

    /// <summary>
    /// La primera componente de una propuesta: su espesor se escala para que la absorción más honda
    /// del modelo sea la de los datos (aproximación de absorbente fino, profundidad ∝ espesor), así
    /// que no aparece ni diez veces más honda ni invisible. True si lo cambió.
    /// </summary>
    private bool ScaleToData(Component c, JsonNode state)
    {
        if (state["spectrum"] is not JsonObject sp || sp["data"] is not JsonArray d) return false;
        var data = Arr(d);
        var model = Arr(sp["intensity"]);
        if (data.Length < 5 || model.Length == 0) return false;
        // Media de cinco puntos: el mínimo de los datos sin que lo decida un solo punto con ruido
        double minData = double.PositiveInfinity;
        for (int i = 2; i + 2 < data.Length; i++) minData = Math.Min(minData, (data[i - 2] + data[i - 1] + data[i] + data[i + 1] + data[i + 2]) / 5);
        var sorted = data.OrderBy(x => x).ToArray();
        double top = sorted[(int)(0.9 * (sorted.Length - 1))];
        double observed = 1 - minData / top, calculated = 1 - model.Min();
        if (!(observed > 0) || !(calculated > 0)) return false;
        double factor = Math.Clamp(observed / calculated, 0.01, 20);
        if (Math.Abs(factor - 1) < 0.05) return false;
        Set(c, "espesor", Get(c, "espesor") * factor);
        return true;
    }

    private string? LayerMaterialName(int layer) =>
        _model?["layers"]?[layer]?["material"] is JsonValue v && v.TryGetValue<string>(out var s) ? s : null;

    /// <summary>Quita una componente añadida (las del refinamiento se quedan).</summary>
    [RelayCommand]
    private async Task RemoveComponent()
    {
        if (Current is not { Added: true } c) return;
        int index = ComponentIndex, layer = c.Layer;
        _changingComponents = true;
        var r = await Exclusive(id => new JsonObject { ["command"] = "session_remove", ["session"] = id, ["layer_index"] = layer },
                                "No se pudo quitar la componente", "Quitando la componente…");
        _changingComponents = false;
        if (r == null) return;
        _components.RemoveAt(index);
        _errors.Clear();   // las rutas de las fases posteriores cambian
        foreach (var k in _components) if (k.Layer > layer) k.Layer--;
        var lambs = _phaseLamb.Where(kv => kv.Key != layer).ToDictionary(kv => kv.Key > layer ? kv.Key - 1 : kv.Key, kv => kv.Value);
        _phaseLamb.Clear();
        foreach (var kv in lambs) _phaseLamb[kv.Key] = kv.Value;
        TakeModel(r);
        FitText = "";
        FillComponents(Math.Min(index, _components.Count - 1));
        ShowState(r);
    }

    // ───── Mostrar ─────

    /// <summary>Pone en los controles los valores de la componente elegida, con intervalos alrededor de ellos.</summary>
    private void ShowComponent()
    {
        if (Current is not { } c || _model == null) return;
        _loading = true;
        bool fieldDist = c.Type == "sextet_dist";
        int sisters = _components.Count(k => k.Layer == c.Layer);
        double weight = Num(SiteOf(c)["weight"]);
        PhaseText = $"Fase: {c.Phase}" + (c.MossMaterial == "-" ? " (material genérico)" : $" ({c.MossMaterial})") +
                    (sisters > 1 && !double.IsNaN(weight) ? string.Create(Inv, $" · peso en la fase {weight:0.00}") : "");
        CanRemove = c.Added;

        double isv = IsPhysicalMode ? c.Is0 : Get(c, "is");
        Isomer.Label = IsPhysicalMode ? string.Create(Inv, $"IS a {_referenceTemperature:0} K") : "IS";
        Isomer.Show(isv, isv - 1.5, isv + 1.5);
        double qs = Get(c, "qs");
        Quadrupole.Show(qs, qs - 2, qs + 2);
        Asymmetry.Show(Get(c, "eta"), 0, 1);
        double ens = Get(c, "ens");
        Broadening.Show(ens, 1.0, Math.Max(10, 3 * ens));
        BroadeningRatio.Show(Get(c, "rens"), 0.2, 5);
        BroadeningRatio.IsVisible = Admits(c.Type, "rens") || Shape(c) != "singlet";
        double sigma = c.Type.EndsWith("_dist") ? Get(c, "sigma") : 0;
        Sigma.Unit = fieldDist ? "T" : "mm/s";
        Sigma.Show(sigma, 0, Math.Max(fieldDist ? 5 : 0.5, 3 * sigma));
        Sigma.IsVisible = c.Type.EndsWith("_dist");
        double t = Get(c, "espesor");
        Thickness.Show(t, 0, Math.Max(1000, 3 * t));

        double field = Get(c, "campo");
        Field.Show(field, 0, Math.Max(60, 1.5 * field));
        Field.ShowFree = !IsPhysicalMode;
        Theta.Show(Get(c, "theta"), 0, 180);
        Beta.Show(Get(c, "beta"), 0, 180);
        Isotropic = Get(c, "iso") > 0.5;
        Lamb.Show(Get(c, "f"), 0, 1);

        SimpleField.Show(field, 0, Math.Max(60, 1.5 * field));
        SimplePowder = Get(c, "iso") > 0.5;
        Delta1.Label = fieldDist ? "δ₁ (mm/s/T)" : "δ₁";
        double rng = fieldDist ? 0.05 : 1.0, d1 = Get(c, "d1"), e1 = Get(c, "e1");
        Delta1.Show(d1, d1 - rng, d1 + rng);
        Delta1.IsVisible = c.Type.EndsWith("_dist");
        Epsilon1.Show(e1, e1 - 0.05, e1 + 0.05);
        Epsilon1.IsVisible = fieldDist;

        Debye.Show(c.Debye, 50, Math.Max(1000, 1.5 * c.Debye));
        SpinIndex = Math.Clamp((int)Math.Round(2 * c.Spin), 0, SpinOptions.Length - 1);
        OrderIndex = c.Antiferro ? 1 : 0;
        OrderTemperature.Show(c.OrderTemperature, 0, Math.Max(1500, 1.2 * c.OrderTemperature));
        SaturationField.Show(c.SaturationField, 0, Math.Max(70, 1.2 * c.SaturationField));
        Powder = c.Powder;
        SextetRatio.Show(c.SextetRatio, 0, 4);
        DoubletRatio.Show(c.DoubletRatio, 0.6, 3);
        AssumedText = c.Assumed ? "⚠ Sin datos magnéticos del material: spin y T de orden supuestos (edítelos)." : "";

        foreach (var p in Common.Concat(NexusAngles).Concat(SimpleParameters))
        {
            if (p.Key == null) continue;
            p.ShowFreeState(c.Free.Contains(p.Key));
            var rule = RuleOf(ComponentIndex, p.Key);
            p.LinkedText = rule == null ? null : "Ligado: " + Describe(rule.Value.Rule) + " (se quita en el modo Simple)";
        }
        _loading = false;
        FillConstraints();
        ShowDerived(c, refreshRatio: true);
    }

    // Lo que depende de los valores (una componente puede pasar de singlete a doblete o a sextete
    // al darle QS o campo): el nombre del QS, los ángulos que se pueden mover y la razón de áreas
    private void ShowDerived(Component c, bool refreshRatio)
    {
        bool was = _loading;
        _loading = true;
        double field = Get(c, "campo");
        Quadrupole.Label = field > 0.05 ? "QS / 2ε" : "QS";
        double ens = Get(c, "ens"), rens = Get(c, "rens");
        WidthText = string.Create(Inv, $"Γ absorbente = {ens:0.00} Γ₀ = {ens * Gamma0:0.000} mm/s") +
                    (Math.Abs(rens - 1) > 1e-6 && Shape(c) != "singlet"
                        ? string.Create(Inv, $" → {ens * rens * Gamma0:0.000} mm/s en {(field > 0.05 ? "las exteriores" : "la de mayor velocidad")}") : "") +
                    string.Create(Inv, $" (Γ₀ = ħ/τ = {Gamma0:0.0000} mm/s; la fuente añade otra Γ₀)");
        Quadrupole.Help = field > 0.05 ? "Con campo y el gradiente paralelo a él, el parámetro es 2ε" : "Desdoblamiento cuadrupolar";
        string shape = Shape(c);
        ShapeText = shape == c.Base ? "" : $"Ahora es un {TypeName(shape)} (en el ajuste, {TypeName(c.Base)})";

        bool iso = Get(c, "iso") > 0.5;
        Theta.Enabled = !iso && field > 0.05;
        Beta.Enabled = !iso && !GradientWithField(c);
        SextetRatio.Enabled = DoubletRatio.Enabled = !c.Powder;

        // Simple: la razón de áreas de la forma actual
        ShowRatio = shape != "singlet";
        if (refreshRatio || shape != _ratioShape)
        {
            _ratioShape = shape;
            if (shape == "sextet")
            {
                SimpleRatio.Label = "A2/A3";
                SimpleRatio.Help = "Razón entre las áreas de las líneas 2 y 3 del sextete (3 : x : 1); al cambiarla, la componente deja de ser de polvo";
                SimpleRatio.Show(iso ? 2.0 : MossbauerPhysics.SextetRatio(Get(c, "theta")), 0, 4);
            }
            else if (shape == "doublet")
            {
                SimpleRatio.Label = "A+/A−";
                SimpleRatio.Help = "Razón entre las áreas de la línea de mayor y de menor velocidad del doblete; al cambiarla, la componente deja de ser de polvo";
                SimpleRatio.Show(iso ? 1.0 : MossbauerPhysics.DoubletRatio(Get(c, "beta")), 0.6, 3);
            }
        }
        SimpleRatio.IsVisible = ShowRatio;

        // Valores que cambian por las restricciones o por la física
        if (IsPhysicalMode)
        {
            Field.ShowValue(field);
            double internalField = c.SaturationField * Magnetization(c);
            var parts = new List<string>
            {
                string.Create(Inv, $"f = {Get(c, "f"):0.000} · IS = {Get(c, "is"):0.000} mm/s (Doppler 2º orden {DopplerShift(c):+0.000;-0.000})"),
                string.Create(Inv, $"B interno {internalField:0.00} T · B efectivo {field:0.00} T") +
                (!iso && field > 0 ? string.Create(Inv, $" · θ {Get(c, "theta"):0.0}°") : "") +
                (!iso && Math.Abs(Get(c, "qs")) > 0.005 && !GradientWithField(c) ? string.Create(Inv, $" · β {Get(c, "beta"):0.0}°") : ""),
            };
            if (_isotope == null) parts.Add("⚠ Sin datos del isótopo: f y el Doppler de segundo orden no cambian con la temperatura.");
            PhysicalText = string.Join("\n", parts);
        }
        foreach (var p in Common.Concat(SimpleParameters).Append(Field))
            if (p.Key != null && p.Key != "espesor" && RuleOf(ComponentIndex, p.Key) != null)
                p.ShowValue(p.Key == "is" && IsPhysicalMode ? c.Is0 : Get(c, p.Key));
        _loading = was;
    }

    private void ShowState(JsonNode state)
    {
        double chi2 = Num(state["chi2_reduced"]);
        Chi2Text = string.Create(Inv, $"χ² reducido {chi2:0.000}") +
                   (double.IsNaN(_initialChi2) ? "" : string.Create(Inv, $" (refinado {_initialChi2:0.000})"));
        PlotChanged?.Invoke();
    }

    // ───── Gráfica ─────

    /// <summary>Datos, modelo y cada componente sola, en la escala de los datos normalizados a la línea base.</summary>
    public PlotSeries[] CurrentPlot()
    {
        if (_state?["spectrum"] is not JsonObject sp) return Array.Empty<PlotSeries>();
        double beta = Num(_state["baseline"]?["background"]);
        if (double.IsNaN(beta)) beta = 0;
        double Scale(double x) => (1 - beta) * x + beta;
        var v = Arr(sp["velocity"]);
        var list = new List<PlotSeries>();
        if (sp["data"] is JsonArray data) list.Add(new PlotSeries("Datos", v, Arr(data), DataColor, Thickness: 1.6, Points: true));
        list.Add(new PlotSeries("Modelo", v, Arr(sp["intensity"]).Select(Scale).ToArray(), FitColor, Thickness: 2));
        var sites = sp["sites"]?.AsArray();
        for (int i = 0; i < _components.Count && sites != null; i++)
        {
            var c = _components[i];
            if (c.Layer >= sites.Count || sites[c.Layer] is not JsonArray layer || c.Site >= layer.Count) continue;
            bool selected = i == ComponentIndex;
            list.Add(new PlotSeries($"{i + 1} · {TypeName(c.Type)}", v, Arr(layer[c.Site]).Select(Scale).ToArray(),
                                    VerificationViewModel.Palette[i % VerificationViewModel.Palette.Length],
                                    Thickness: selected ? 2.4 : 1.2, Dashed: !selected && ComponentIndex >= 0));
        }
        return list.ToArray();
    }

    // ───── Residuos ─────

    /// <summary>
    /// Residuos normalizados (N − modelo)/σ de la sesión, punto a punto: se recalculan con cada
    /// cambio de un control, así que siguen al ajuste en tiempo real. Null si no hay datos.
    /// </summary>
    public (double[] V, double[] R, double Chi2Reduced)? Residuals()
    {
        if (_state?["spectrum"] is not JsonObject sp || sp["residuals"] is not JsonArray res) return null;
        var v = Arr(sp["velocity"]);
        var r = Arr(res);
        return v.Length == r.Length ? (v, r, Num(_state["chi2_reduced"])) : null;
    }

    // ───── Identificar y guardar ─────

    /// <summary>Área de cada componente (absorción integrada en velocidad, curva sola normalizada a 1).</summary>
    private double[] ComponentAreas()
    {
        var areas = new double[_components.Count];
        if (_state?["spectrum"] is not JsonObject sp || sp["sites"] is not JsonArray sites) return areas;
        var v = Arr(sp["velocity"]);
        for (int i = 0; i < _components.Count; i++)
        {
            var c = _components[i];
            if (c.Layer >= sites.Count || sites[c.Layer] is not JsonArray layer || c.Site >= layer.Count) continue;
            var y = Arr(layer[c.Site]);
            double a = 0;
            for (int k = 1; k < Math.Min(v.Length, y.Length); k++)
                a += 0.5 * Math.Abs(v[k] - v[k - 1]) * ((1 - y[k]) + (1 - y[k - 1]));
            areas[i] = Math.Max(a, 0);
        }
        return areas;
    }

    private JsonObject ValueError(Component c, string key)
    {
        double value = Get(c, key);
        if (key == "qs" && Shape(c) == "doublet") value = Math.Abs(value);
        var o = new JsonObject { ["value"] = value };
        if (_errors.TryGetValue(PathOf(c, key), out var e))
            o["error"] = key == "sigma" ? e / FwhmPerSigma : e;
        return o;
    }

    /// <summary>
    /// Las componentes como las espera la orden <c>identify</c> (docs/protocolo.md): tipo según los
    /// valores actuales, IS, QS (2ε en un sextete con el gradiente a lo largo del campo), campo,
    /// σ de la distribución, con los errores del último ajuste si los hay, y la fracción de área.
    /// </summary>
    public JsonArray IdentifyComponents()
    {
        var list = new JsonArray();
        var areas = ComponentAreas();
        double total = areas.Sum();
        for (int i = 0; i < _components.Count; i++)
        {
            var c = _components[i];
            string shape = Shape(c);
            bool dist = c.Type.EndsWith("_dist") && Get(c, "sigma") > 1e-6 && shape != "singlet";
            var o = new JsonObject
            {
                ["type"] = shape + (dist ? "_dist" : ""),
                ["isomer"] = ValueError(c, "is"),
                ["fraction"] = total > 0 ? areas[i] / total : 1.0 / _components.Count,
            };
            if (shape != "singlet") o["quadrupole"] = ValueError(c, "qs");
            if (shape == "sextet") o["magnetic_field"] = ValueError(c, "campo");
            if (dist) o[shape == "sextet" ? "sigma_field" : "sigma_quadrupole"] = ValueError(c, "sigma");
            o["width"] = (Get(c, "ens") + 1) * Gamma0;   // absorbente + fuente, como las lorentzianas del análisis
            list.Add(o);
        }
        return list;
    }

    /// <summary>Temperatura de la medida (la del control «Temperatura»): la de los valores de una huella.</summary>
    public double MeasurementTemperature => Temperature.Value;

    /// <summary>Una etiqueta por componente, en el orden de <see cref="IdentifyComponents"/>.</summary>
    public string[] ComponentLabels() =>
        _components.Select((c, i) => $"{i + 1} · {TypeName(Shape(c))} — {c.Phase}").ToArray();

    /// <summary>
    /// El ajuste como texto: las componentes con sus parámetros (y errores del último ajuste), las
    /// restricciones, la línea base y χ², y las columnas velocidad, datos, modelo, residuos y cada
    /// componente sola. Null si no hay nada abierto.
    /// </summary>
    public string? ExportText(string source)
    {
        if (_state?["spectrum"] is not JsonObject sp || _model == null) return null;
        var sb = new System.Text.StringBuilder();
        sb.AppendLine($"# Moss — {(IsFreeMode ? "ajuste propio (libertad total)" : "editor de componentes")}: {source}");
        sb.AppendLine(string.Create(Inv, $"# χ² {Num(_state["chi2"]):0.###} · g.l. {Num(_state["dof"]):0} · χ² reducido {Num(_state["chi2_reduced"]):0.0000}"));
        var b = _state["baseline"];
        sb.AppendLine(string.Create(Inv, $"# Línea base: {Num(b?["counts"]):0.#} cuentas, pendiente {Num(b?["slope"]):0.######}, curvatura {Num(b?["curvature"]):0.######}") +
                      (Num(b?["background"]) is var bg && !double.IsNaN(bg) ? string.Create(Inv, $", fondo {bg:0.####}") : ""));
        sb.AppendLine(string.Create(Inv, $"# Γ₀ = ħ/τ = {Gamma0:0.00000} mm/s; ensanchamiento en múltiplos de Γ₀; la fuente es una lorentziana de Γ₀"));
        var areas = ComponentAreas();
        double total = areas.Sum();
        string Ve(Component c, string key, int decimals)
        {
            double v = Get(c, key);
            string f = "F" + decimals;
            return _errors.TryGetValue(PathOf(c, key), out var e)
                ? $"{v.ToString(f, Inv)} ± {(key == "sigma" ? e / FwhmPerSigma : e).ToString(f, Inv)}" : v.ToString(f, Inv);
        }
        for (int i = 0; i < _components.Count; i++)
        {
            var c = _components[i];
            string shape = Shape(c);
            var parts = new List<string> { $"IS {Ve(c, "is", 4)} mm/s" };
            if (shape != "singlet") parts.Add($"{(shape == "sextet" ? "QS/2ε" : "QS")} {Ve(c, "qs", 4)} mm/s");
            if (shape == "sextet") parts.Add($"B {Ve(c, "campo", 3)} T");
            if (Get(c, "eta") > 0) parts.Add($"η {Ve(c, "eta", 3)}");
            parts.Add($"ensanch. {Ve(c, "ens", 3)} Γ₀");
            if (Math.Abs(Get(c, "rens") - 1) > 1e-9) parts.Add($"razón ensanch. {Ve(c, "rens", 3)}");
            if (c.Type.EndsWith("_dist")) parts.Add($"σ {Ve(c, "sigma", 4)} {(c.Type == "sextet_dist" ? "T" : "mm/s")}");
            if (c.Type.EndsWith("_dist")) parts.Add($"δ₁ {Ve(c, "d1", 4)}");
            if (c.Type == "sextet_dist") parts.Add($"ε₁ {Ve(c, "e1", 4)}");
            parts.Add($"espesor {Ve(c, "espesor", 1)} nm");
            parts.Add(string.Create(Inv, $"f {Get(c, "f"):0.000}"));
            parts.Add(Get(c, "iso") > 0.5 ? "polvo" : string.Create(Inv, $"θ {Get(c, "theta"):0.0}°, β {Get(c, "beta"):0.0}°"));
            parts.Add(string.Create(Inv, $"área {(total > 0 ? 100 * areas[i] / total : 0):0.0} %"));
            sb.AppendLine($"# {i + 1} · {TypeName(shape)}{(c.Type.EndsWith("_dist") ? " (distribución)" : "")} — {c.Phase}: {string.Join(" · ", parts)}");
        }
        foreach (var r in Constraints()) sb.AppendLine("# Restricción: " + Describe(r));
        sb.AppendLine("# Modelo del motor (JSON): " + _model.ToJsonString());

        var v = Arr(sp["velocity"]);
        var data = Arr(sp["data"]);
        double beta = Num(b?["background"]);
        if (double.IsNaN(beta)) beta = 0;
        var model = Arr(sp["intensity"]).Select(x => (1 - beta) * x + beta).ToArray();
        var res = Arr(sp["residuals"]);
        var curves = new List<double[]>();
        var siteCurves = sp["sites"]?.AsArray();
        foreach (var c in _components)
            curves.Add(siteCurves != null && c.Layer < siteCurves.Count && siteCurves[c.Layer] is JsonArray l && c.Site < l.Count
                ? Arr(l[c.Site]).Select(x => (1 - beta) * x + beta).ToArray() : new double[v.Length]);
        sb.AppendLine("# Velocidad (mm/s), Datos, Modelo, Residuo (N − modelo)/σ" +
                      string.Concat(_components.Select((c, i) => $", Componente {i + 1}")) + "  (datos y curvas normalizados a la línea base)");
        for (int k = 0; k < v.Length; k++)
        {
            sb.Append(string.Create(Inv, $"{v[k]:F6} {(k < data.Length ? data[k] : double.NaN):F6} {model[k]:F6} {(k < res.Length ? res[k] : double.NaN):F4}"));
            foreach (var cv in curves) sb.Append(string.Create(Inv, $" {(k < cv.Length ? cv[k] : double.NaN):F6}"));
            sb.AppendLine();
        }
        return sb.ToString();
    }

    // ───── Utilidades ─────
    private static double Num(JsonNode? n) => n is JsonValue v && v.TryGetValue<double>(out var d) ? d : double.NaN;
    private static double[] Arr(JsonNode? n) => n?.Deserialize<double[]>() ?? Array.Empty<double>();

    private static string WithError(double value, double error)
    {
        int decimals = double.IsNaN(error) || error <= 0 ? 3 : Math.Clamp(1 - (int)Math.Floor(Math.Log10(error)), 0, 4);
        string f = "F" + decimals;
        return double.IsNaN(error) ? value.ToString(f, Inv) : $"{value.ToString(f, Inv)} ± {error.ToString(f, Inv)}";
    }
}
