using System.Collections.ObjectModel;
using System.ComponentModel;
using System.Diagnostics;
using System.Globalization;
using System.Text;
using System.Text.Json;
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
    private static readonly Color IdealColor = Color.FromRgb(0x9A, 0x9A, 0xA4);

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
        Mass = new ParameterItem("mass", "Masa de la muestra", "mg", 0.1, 2000, 50, 0.1, "0.0",
            "Masa del polvo o de la pastilla repartida en el portamuestras: espesor equivalente = m / (ρ · área)");
        HolderDiameter = new ParameterItem("holder", "Diámetro del portamuestras", "mm", 1, 50, 13, 0.1, "0.0",
            "Diámetro de la zona que cubre la muestra (área π·D²/4)");
        Mass.IsVisible = HolderDiameter.IsVisible = false;
        SampleParameters = new[] { Thickness, Mass, HolderDiameter, SampleAngle };

        Field = new ParameterItem("magnetic_field", "Campo magnético", "T", 0, 55, 10, 0.1, "0.0");
        Lamb = new ParameterItem("lamb_moessbauer", "Lamb–Mössbauer f", "", 0, 1, 0.75, 0.01);
        Theta = new ParameterItem("magnetic_theta", "Campo θ", "°", 0, 180, 0, 0.1, "0.0",
            "Ángulo del campo con el haz");
        Isomer = new ParameterItem("isomer", "Isomer shift", "mm/s", -1, 4, 0, 0.01);
        Quadrupole = new ParameterItem("quadrupole", "Cuadrupolar QS = eQV_zz/2", "mm/s", -4, 4, 0.8, 0.01, "0.00",
            "Desdoblamiento cuadrupolar con signo: el de V_zz, la componente principal del gradiente de campo eléctrico. " +
            "En un doblete de polvo el signo no se ve (las dos líneas son iguales); se ve con campo magnético (2ε), " +
            "con textura o en un monocristal, y con η > 0 depende también de los ángulos");
        QsSigma = new ParameterItem("qs_sigma", "QS σ", "mm/s", 0, 0.5, 0, 0.01, "0.00",
            "Distribución gaussiana del desdoblamiento cuadrupolar (la de la ventana Interactive)");
        Alpha = new ParameterItem("quadrupole_alpha", "Quadrupole α", "°", 0, 360, 0, 0.1, "0.0");
        Beta = new ParameterItem("quadrupole_beta", "Quadrupole β", "°", 0, 180, 0, 0.1, "0.0");
        Gamma = new ParameterItem("quadrupole_gamma", "Quadrupole γ", "°", 0, 360, 0, 0.1, "0.0");
        Asymmetry = new ParameterItem("quadrupole_asymmetry", "Asimetría η", "", 0, 1, 0, 0.01);
        Broadening = new ParameterItem("broadening", "Ensanchamiento", "× Γ₀", 1, 10, 1, 0.01, "0.00",
            "Anchura de las líneas del absorbente en múltiplos de la natural Γ₀ = ħ/τ (principio de incertidumbre, con la " +
            "vida media τ del estado excitado; 0.097 mm/s = 4.66 neV en ⁵⁷Fe). 1 es el mínimo físico; más de 1 recoge " +
            "inhomogeneidades, relajación, vibraciones… La fuente añade su propia anchura (otra Γ₀).");
        HyperfineParameters = new[] { Field, Lamb, Theta, Isomer, Quadrupole, QsSigma, Alpha, Beta, Gamma, Asymmetry, Broadening };

        foreach (var p in SampleParameters.Concat(HyperfineParameters))
            p.Changed += _ => ParametersChanged();
        Broadening.Changed += _ => UpdateWidthReadout();
        // El QS decide entre doblete y singlete en los controles físicos
        Quadrupole.Changed += _ => UpdateLineShape();
        QsSigma.Changed += _ => UpdateLineShape();
        SampleAngle.Changed += p => Physical.SampleAngle = p.Value;

        Frequency = new ParameterItem("frequency", "Frecuencia", "Hz", 1, 100, 25, 1, "0",
            "Frecuencia de oscilación del transductor");
        Amplitude = new ParameterItem("amplitude", "Amplitud", "µm", 1, 1000, 50, 1, "0",
            "Amplitud del desplazamiento de la fuente: de −A a +A");
        TransducerParameters = new[] { Frequency, Amplitude };
        foreach (var p in TransducerParameters) p.Changed += _ => ParametersChanged();
        Physical.Changed += ParametersChanged;
        Physical.Changed += UpdateWidthReadout;
        Physical.PropertyChanged += (_, e) => { if (e.PropertyName == nameof(PhysicalControls.FixArea)) UpdateSampleControls(); };
        UpdateLineShape();

        SourceCounts = new ParameterItem("source_counts", "Cuentas de la fuente N₀", "", 1000, 1e6, 1e5, 1000, "0",
            "Cuentas por canal fuera de resonancia: con menos cuentas, más ruido de Poisson");
        Background = new ParameterItem("background", "Fondo", "cuentas", 0, 20000, 2000, 100, "0",
            "Cuentas no resonantes por canal (radiación de fondo, rayos X): las líneas pierden profundidad");
        InstrumentNoise = new ParameterItem("inst_noise", "Ruido instrumental", "", 0, 0.05, 0, 0.001, "0.000",
            "Ruido gaussiano añadido a la transmisión");
        ChannelSigma = new ParameterItem("channel_sigma", "Dispersión entre canales σ", "", 0, 0.05, 0.01, 0.001, "0.000",
            "Diferencias de eficiencia entre los canales del multicanal");
        Drift = new ParameterItem("drift", "Deriva", "", 0, 0.05, 0.01, 0.001, "0.000",
            "Deriva lenta de la eficiencia: un periodo a lo largo del espectro");
        Nonlinearity = new ParameterItem("nonlinearity", "No linealidad c", "(mm/s)⁻²", 0, 0.002, 0.0002, 0.0001, "0.0000",
            "Transductor no lineal: en el canal de velocidad v la fuente va a v + c·v³");
        Geometric = new ParameterItem("geometric", "Efecto geométrico g", "(mm/s)⁻²", 0, 0.005, 0.0005, 0.0001, "0.0000",
            "Ángulo sólido que cambia con la posición de la fuente: factor 1 − g·v²");
        EffectParameters = new[] { SourceCounts, Background, InstrumentNoise, ChannelSigma, Drift, Nonlinearity, Geometric };
        // Posprocesado del espectro ya calculado: no hace falta el motor
        foreach (var p in EffectParameters) p.Changed += _ => { if (SimulateMeasurement) PlotChanged?.Invoke(); };

        Layers = new ObservableCollection<IMossLayer> { SpectrumLayer, Moss3DLayer };
        _selectedLayer = SpectrumLayer;
        foreach (var name in new[] { "Isótopo", "Anchura natural Γ₀ = ħ/τ", "Anchura del absorbente Γ", "Líneas",
                                     "Espesor efectivo tₐ", "Fuera de resonancia e^(−μd)", "Área ∫(1 − I/I∞) dv",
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
            // Analizables: ⁵⁷Fe y los isótopos con transición 1/2 → 3/2 (como ¹¹⁹Sn)
            var analyzable = new[] { "Fe57" }.Concat(_isotopeData.Where(kv => kv.Value.IsDipolar && kv.Key != "Fe57").Select(kv => kv.Key));
            var context = new EditorContext(_isotopeData, _materialPhysics, _materialLamb);
            Verification = new VerificationViewModel(_engine, analyzable, msg => StatusText = msg, context);
        }
        catch (Exception ex)
        {
            StatusText = "No se pudo cargar el motor (libmossengine): " + ex.GetBaseException().Message;
        }
        Verification ??= new VerificationViewModel(_engine, new[] { "Fe57" }, msg => StatusText = msg);
        Overlap = new OverlapViewModel(_engine, msg => StatusText = msg);
        InitScan();
        Recalculate();
    }

    // ───── Espacio de trabajo: simulación o verificación de un espectro experimental ─────
    public VerificationViewModel Verification { get; private set; } = null!;
    public OverlapViewModel Overlap { get; private set; } = null!;
    public string[] Workspaces { get; } = { "Simulación", "Verificación", "Solapamiento" };
    [ObservableProperty] private int _workspaceIndex;
    public bool IsSimulation => WorkspaceIndex == 0;
    public bool IsVerification => WorkspaceIndex == 1;
    public bool IsOverlap => WorkspaceIndex == 2;

    partial void OnWorkspaceIndexChanged(int value)
    {
        OnPropertyChanged(nameof(IsSimulation));
        OnPropertyChanged(nameof(IsVerification));
        OnPropertyChanged(nameof(IsOverlap));
    }

    /// <summary>
    /// «Añadir al solapamiento» (el «Solapar espectros» del original): la configuración actual de la
    /// simulación pasa a ser una fase del solapamiento.
    /// </summary>
    [RelayCommand]
    private void AddToOverlap()
    {
        if (ResolveArea(BuildRequest(), useEngine: true) is not { } request) return;
        string? error = Overlap.AddPhase(request, IsPhysical ? "Físico" : "Nexus");
        StatusText = error ?? $"Añadida al solapamiento: {Overlap.Phases[^1].Name} ({Overlap.Phases.Count} fases). Véalo en la pestaña «Solapamiento».";
    }

    // ───── Biblioteca ─────
    public ObservableCollection<string> Materials { get; } = new();
    public ObservableCollection<string> Isotopes { get; } = new();
    [ObservableProperty] private string? _selectedMaterial;
    [ObservableProperty] private string? _selectedIsotope;
    [ObservableProperty] private string _materialInfo = "";
    [ObservableProperty] private string _sampleInfo = "";

    /// <summary>Ángulo del campo con la muestra (el externo en modo físico) y espesor atravesado.</summary>
    private void UpdateSampleInfo()
    {
        double field = IsPhysical ? Physical.FieldAngle.Value : Theta.Value;
        double normal = Math.Abs(field - SampleAngle.Value);
        double plane = 90.0 - Math.Min(normal, 180.0 - normal);
        double crossed = ThicknessUm / Math.Cos(SampleAngle.Value * Math.PI / 180);
        var text = string.Create(Inv, $"Campo–muestra {normal:0.0}° (normal), {plane:0.0}° (plano)\nEspesor atravesado {crossed:0.00} µm");
        if (IsMassSample)
        {
            if (Density is not { } rho) text += "\nSin densidad del material: se usa el espesor.";
            else
            {
                double areal = Mass.Value / HolderArea;   // mg/cm²
                text += string.Create(Inv, $"\n{areal:0.00} mg/cm² (ρ = {rho:0.###} g/cm³) → espesor equivalente {ThicknessUm:0.00} µm");
                if (ResonantMassFraction() is { } w && SelectedIsotope != null && _isotopeElement.TryGetValue(SelectedIsotope, out var el))
                    text += string.Create(Inv, $"\n{areal * w:0.00} mg de {el}/cm²");
            }
        }
        SampleInfo = text;
    }

    // ───── Forma de la muestra: lámina (espesor) o polvo/pastilla (masa) ─────
    public ParameterItem Mass { get; }
    public ParameterItem HolderDiameter { get; }
    public string[] SampleForms { get; } = { "Lámina (espesor)", "Polvo o pastilla (masa)" };
    [ObservableProperty] private int _sampleFormIndex;

    /// <summary>Con controles físicos, la muestra se puede dar por su masa en lugar de su espesor.</summary>
    public bool IsMassSample => IsPhysical && SampleFormIndex == 1;

    partial void OnSampleFormIndexChanged(int value)
    {
        UpdateSampleControls();
        ParametersChanged();
    }

    private void UpdateLineShape() => Physical.SetQuadrupole(Quadrupole.Value, QsSigma.Value >= 0.001);

    private void UpdateSampleControls()
    {
        // Con el área fijada, el espesor lo pone el motor
        Thickness.IsEnabled = Mass.IsEnabled = HolderDiameter.IsEnabled = !(IsPhysical && Physical.FixArea);
        Thickness.IsVisible = !IsMassSample;
        Mass.IsVisible = HolderDiameter.IsVisible = IsMassSample;
        OnPropertyChanged(nameof(IsMassSample));
    }

    private double? Density => SelectedMaterial != null && _materialDensity.TryGetValue(SelectedMaterial, out var d) && d > 0 ? d : null;
    private double HolderArea => Math.PI * Math.Pow(HolderDiameter.Value / 20.0, 2);   // cm²

    /// <summary>
    /// Espesor de material compacto (µm): el del control o, con la masa, m / (ρ · área). Un polvo
    /// suelto ocupa más, pero lo que absorbe es la masa por unidad de área, que es la misma.
    /// </summary>
    public double ThicknessUm => IsMassSample && Density is { } rho
        ? Mass.Value / 1000.0 / (rho * HolderArea) * 1e4
        : Thickness.Value;

    /// <summary>Fracción en masa del elemento resonante en el material (null si faltan datos).</summary>
    private double? ResonantMassFraction()
    {
        if (SelectedMaterial == null || SelectedIsotope == null || !_materialComposition.TryGetValue(SelectedMaterial, out var comp)
            || !_isotopeElement.TryGetValue(SelectedIsotope, out var element)) return null;
        double total = 0, resonant = 0;
        foreach (var (el, n) in comp)
        {
            if (!_atomicWeight.TryGetValue(el, out var w)) return null;
            total += n * w;
            if (el == element) resonant += n * w;
        }
        return total > 0 ? resonant / total : null;
    }

    private void LoadLibrary()
    {
        var list = _engine!.Request(new JsonObject { ["command"] = "list" });
        foreach (var kv in list["isotopes"]!.AsObject())
        {
            Isotopes.Add(kv.Key);
            var i = kv.Value!;
            _isotopeData[kv.Key] = new IsotopeData(Num(i["energy_eV"]), Num(i["mass_u"]),
                                                   Num(i["spin_ground"]), Num(i["spin_excited"]), Num(i["gamma_mm_s"]));
            _isotopeElement[kv.Key] = i["element"]?.GetValue<string>() ?? "";
        }
        LoadMaterialPhysics(Path.Combine(_engine.DataDirectory, "material_physics.json"));
        LoadAtomicWeights(Path.Combine(_engine.DataDirectory, "elements.json"));
        foreach (var kv in list["materials"]!.AsObject())
        {
            Materials.Add(kv.Key);
            _materialIsotope[kv.Key] = kv.Value?["isotope"]?.GetValue<string>();
            if (kv.Value?["lamb_moessbauer"] is JsonValue lm && lm.TryGetValue<double>(out var f)) _materialLamb[kv.Key] = f;
            if (kv.Value?["density_g_cm3"] is JsonValue dn && dn.TryGetValue<double>(out var rho)) _materialDensity[kv.Key] = rho;
            if (kv.Value?["room_site"] is JsonObject rs)
                _materialRoomSite[kv.Key] = new RoomSite(Num(rs["isomer"]), Num(rs["quadrupole"]), Num(rs["magnetic_field"]),
                                                         rs["fingerprint"]?.GetValue<string>() ?? "", (int)Num(rs["sites"]));
            if (kv.Value?["composition"] is JsonArray comp)
                _materialComposition[kv.Key] = comp.Select(e => (e![0]!.GetValue<string>(), e[1]!.GetValue<double>())).ToArray();
        }
        _suppress = true;
        SelectedMaterial = Materials.Contains("Fe2O3") ? "Fe2O3" : Materials.FirstOrDefault();
        SelectedIsotope = Isotopes.Contains("Fe57") ? "Fe57" : Isotopes.FirstOrDefault();
        _suppress = false;
        UpdateMaterialInfo();
        LoadPhysicsOfSelection();
    }

    private readonly Dictionary<string, IsotopeData> _isotopeData = new();
    private readonly Dictionary<string, MaterialPhysics> _materialPhysics = new();
    private readonly Dictionary<string, double> _materialLamb = new();
    /// <summary>Sitio a temperatura ambiente de la huella del material («list», room_site).</summary>
    private sealed record RoomSite(double Isomer, double Quadrupole, double Field, string Fingerprint, int Sites);
    private readonly Dictionary<string, RoomSite> _materialRoomSite = new();

    /// <summary>
    /// IS y QS (= 2ε en un sextete) del material elegido, de su huella a temperatura ambiente
    /// (data/fingerprints.txt); sin huella, 0 y 0. Con los controles de Nexus también el campo (con
    /// los físicos lo calculan Brillouin y el campo externo). Sin esto, IS y QS se quedaban en los
    /// valores por defecto (0 y 0,8 mm/s) con cualquier material, como en el original, y el α-Fe
    /// salía con las líneas 1-6 y 3-4 separadas 2ε = 0,8 mm/s.
    /// </summary>
    private void ApplyMaterialSite()
    {
        if (SelectedMaterial == null) return;
        bool s = _suppress;
        _suppress = true;
        if (_materialRoomSite.TryGetValue(SelectedMaterial, out var r))
        {
            Isomer.Value = Math.Clamp(r.Isomer, Isomer.Minimum, Isomer.Maximum);
            Quadrupole.Value = Math.Clamp(r.Quadrupole, Quadrupole.Minimum, Quadrupole.Maximum);
            if (!IsPhysical) Field.Value = Math.Clamp(r.Field, Field.Minimum, Field.Maximum);
            MaterialSiteInfo = r.Sites > 1
                ? $"IS y QS de la huella «{r.Fingerprint}» (295 K, sitio 1 de {r.Sites})"
                : $"IS y QS de la huella «{r.Fingerprint}» (295 K)";
        }
        else
        {
            Isomer.Value = 0;
            Quadrupole.Value = 0;
            MaterialSiteInfo = "Sin huella en la biblioteca: IS y QS a 0";
        }
        _suppress = s;
    }

    [ObservableProperty] private string _materialSiteInfo = "";
    private readonly Dictionary<string, double> _materialDensity = new();
    private readonly Dictionary<string, (string Element, double Count)[]> _materialComposition = new();
    private readonly Dictionary<string, double> _atomicWeight = new();
    private readonly Dictionary<string, string> _isotopeElement = new();

    private void LoadAtomicWeights(string path)
    {
        if (!File.Exists(path)) return;
        foreach (var kv in JsonNode.Parse(File.ReadAllText(path))!["data"]!.AsObject())
            if (kv.Value?["atomic_weight"] is JsonValue w && w.TryGetValue<double>(out var x)) _atomicWeight[kv.Key] = x;
    }

    /// <summary>Γ₀ = ħ/τ del isótopo elegido y la anchura del absorbente (ensanchamiento × Γ₀).</summary>
    private void UpdateWidthReadout()
    {
        if (Readouts.Count < 3) return;
        if (SelectedIsotope == null || !_isotopeData.TryGetValue(SelectedIsotope, out var i) || double.IsNaN(i.GammaMmS))
        {
            Readouts[1].Value = Readouts[2].Value = "—";
            return;
        }
        Readouts[1].Value = string.Create(Inv, $"{i.GammaMmS:0.0000} mm/s = {i.GammaNeV:0.00} neV");
        Readouts[2].Value = !IsPhysical ? string.Create(Inv, $"{Broadening.Value * i.GammaMmS:0.0000} mm/s")
            : Physical.Shape switch
            {
                PhysicalControls.LineShape.Sextet => string.Create(Inv,
                    $"{Physical.Width16.Value:0.000} / {Physical.Width25.Value:0.000} / {Physical.Width34.Value:0.000} mm/s"),
                PhysicalControls.LineShape.Doublet => string.Create(Inv, $"{Physical.WidthMinus.Value:0.000} / {Physical.WidthPlus.Value:0.000} mm/s"),
                _ => string.Create(Inv, $"{Physical.WidthSinglet.Value:0.0000} mm/s"),
            };
    }

    private static double Num(JsonNode? n) => n?.GetValue<double>() ?? double.NaN;

    /// <summary>Temperatura de Debye y magnetismo de cada material (los usan los controles físicos).</summary>
    private void LoadMaterialPhysics(string path)
    {
        if (!File.Exists(path)) return;
        var doc = JsonNode.Parse(File.ReadAllText(path))!;
        var debye = doc["debye"]?.AsObject();
        var magnetism = doc["magnetism"]?.AsObject();
        var names = new HashSet<string>();
        if (debye != null) foreach (var kv in debye) names.Add(kv.Key);
        if (magnetism != null) foreach (var kv in magnetism) names.Add(kv.Key);
        foreach (var name in names)
        {
            double? d = debye?[name] is { } dn ? dn.GetValue<double>() : null;
            var m = magnetism?[name];
            _materialPhysics[name] = m == null
                ? new MaterialPhysics(d, 0, 0, 0, false)
                : new MaterialPhysics(d, Num(m["spin"]), Num(m["order"]),
                                      m["field_0K"]?.GetValue<double>() ?? 0,
                                      m["type"]?.GetValue<string>() == "AF");
        }
    }

    private void LoadPhysicsOfSelection()
    {
        bool s = _suppress;
        _suppress = true;
        Physical.LoadMaterial(SelectedMaterial != null && _materialPhysics.TryGetValue(SelectedMaterial, out var m) ? m : null);
        Physical.SetIsotope(SelectedIsotope ?? "", SelectedIsotope != null && _isotopeData.TryGetValue(SelectedIsotope, out var i) ? i : null);
        _suppress = s;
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
        LoadPhysicsOfSelection();
        if (!_suppress) ApplyMaterialSite();
        ParametersChanged();
    }

    partial void OnSelectedIsotopeChanged(string? value)
    {
        UpdateMaterialInfo();
        LoadPhysicsOfSelection();
        UpdateWidthReadout();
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

    // ───── Modo de controles ─────
    public PhysicalControls Physical { get; } = new();
    public string[] ControlModes { get; } = { "Controles de Nexus", "Controles físicos" };
    [ObservableProperty] private int _controlModeIndex;
    public bool IsPhysical => ControlModeIndex == 1;
    public bool IsNexus => !IsPhysical;

    /// <summary>
    /// En modo físico, el campo, f, θ, «Isotrópico» y los ángulos de Euler salen de los controles
    /// físicos y se ocultan; el resto de hiperfinos es común a los dos modos.
    /// </summary>
    partial void OnControlModeIndexChanged(int value)
    {
        // El ensanchamiento también: en modo físico van las anchuras por par de líneas
        foreach (var p in new[] { Field, Lamb, Theta, Alpha, Beta, Gamma, Broadening }) p.IsVisible = !IsPhysical;
        OnPropertyChanged(nameof(IsPhysical));
        OnPropertyChanged(nameof(IsNexus));
        UpdateSampleControls();
        LockY = false;
        if (IsPhysical) ApplyMaterialSite();
        ParametersChanged();
    }

    [RelayCommand]
    private void ResetHyperfine()
    {
        _suppress = true;
        foreach (var p in HyperfineParameters) p.Reset();
        Isotropic = true;
        if (IsPhysical) Physical.Reset();
        _suppress = false;
        if (IsPhysical) ApplyMaterialSite();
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

    // Transductor (controles físicos): v_max = factor · A · f
    public string[] TransducerWaveforms { get; } =
    {
        "Triangular (aceleración constante)",
        "Sinusoidal",
        "Cuadrada (velocidad constante por pasos)",
    };
    private static readonly string[] TransducerCodes = { "triangular", "sinusoidal", "square" };
    // Triangular: x va de −A a A en T/4 con v lineal; sinusoidal: 2πAf; cuadrada: 2A en T/2
    private static readonly double[] TransducerFactors = { 8.0, 2.0 * Math.PI, 4.0 };

    public ParameterItem Frequency { get; }
    public ParameterItem Amplitude { get; }
    public ParameterItem[] TransducerParameters { get; }
    [ObservableProperty] private int _transducerIndex;
    [ObservableProperty] private string _velocityInfo = "";
    partial void OnTransducerIndexChanged(int value) => ParametersChanged();

    private int Channels => ChannelOptions[Math.Clamp(ChannelIndex, 0, ChannelOptions.Length - 1)];
    private double TransducerVmax =>
        TransducerFactors[Math.Clamp(TransducerIndex, 0, 2)] * Amplitude.Value / 1000.0 * Frequency.Value;

    private void UpdateVelocityInfo()
    {
        int n = Channels;
        if (!IsPhysical)
        {
            VelocityInfo = string.Create(Inv, $"Δv entre canales: {((double)((VelocityMax ?? 10) - (VelocityMin ?? -10))) / (n - 1):0.0000} mm/s");
            return;
        }
        double v = TransducerVmax, f = Frequency.Value;
        VelocityInfo = Math.Clamp(TransducerIndex, 0, 2) switch
        {
            0 => string.Create(Inv, $"v máx = ±{v:0.00} mm/s\nΔv por canal {4 * v / n:0.0000} mm/s · {1e6 / (f * n):0} µs por canal\nEspectro en espejo: {n / 2} velocidades"),
            1 => string.Create(Inv, $"v máx = ±{v:0.00} mm/s\nΔv por canal de {v * (1 - Math.Cos(2 * Math.PI / n)):0.0000} (extremos) a {2 * Math.PI * v / n:0.0000} mm/s (centro)\n{1e6 / (f * n):0} µs por canal · espejo: {n / 2} velocidades"),
            _ => string.Create(Inv, $"v máx = ±{v:0.00} mm/s\n±v constante en cada semiperiodo ({500.0 / f:0.0} ms)\n{n} pasos de {2 * v / n:0.0000} mm/s, de −v máx a +v máx"),
        };
    }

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
        UpdateVelocityInfo();
        UpdateSampleInfo();
        if (IsNexus && !(VelocityMax > VelocityMin))
        {
            StatusText = "La velocidad máxima debe ser mayor que la mínima.";
            return;
        }
        _controller.Submit(BuildRequest());
        Update3D();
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
        if (IsPhysical)
        {
            // El isomer shift del control es el de 300 K: se le suma el Doppler de segundo orden.
            // Solo el ángulo β del EFG (α = γ = 0), como en el original.
            var st = Physical.State();
            site["isomer"] = Isomer.Value + (double.IsNaN(st.DopplerShift) ? 0 : st.DopplerShift);
            site["magnetic_field"] = st.EffectiveField;
            site["magnetic_theta"] = st.Theta;
            site["quadrupole_alpha"] = 0.0;
            site["quadrupole_beta"] = st.Beta;
            site["quadrupole_gamma"] = 0.0;
            site["isotropic"] = st.Isotropic;
            if (double.IsNaN(st.Lamb)) site.Remove("lamb_moessbauer");   // el del material
            else site["lamb_moessbauer"] = st.Lamb;
            // Anchuras por par: la de referencia (Γ₃₄, Γ− o Γ) es el ensanchamiento y las demás van en line_widths
            site["broadening"] = Physical.ReferenceBroadening;
            if (Physical.LineWidths() is { } widths) site["line_widths"] = widths;
            if (Physical.LineAreas() is { } areas) site["line_areas"] = areas;
        }
        if (QsSigma.Value >= 0.001)
            site["distributions"] = new JsonArray(new JsonObject
            {
                ["parameter"] = "quadrupole",
                ["fwhm"] = QsSigma.Value * 2 * Math.Sqrt(2 * Math.Log(2)),
                ["points"] = 21,
            });
        // Muestra inclinada: el haz la atraviesa en d / cos ψ
        double thicknessNm = ThicknessUm * 1000 / Math.Cos(SampleAngle.Value * Math.PI / 180);
        var velocity = IsPhysical
            ? new JsonObject
            {
                ["min"] = -TransducerVmax,
                ["max"] = TransducerVmax,
                ["channels"] = Channels,
                ["waveform"] = TransducerCodes[Math.Clamp(TransducerIndex, 0, 2)],
            }
            : new JsonObject
            {
                ["min"] = (double)(VelocityMin ?? -10),
                ["max"] = (double)(VelocityMax ?? 10),
                ["channels"] = Channels,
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
        // Área fijada: el motor ajusta el espesor (devuelve thickness_scale)
        if (IsPhysical && Physical.FixArea) req["target_area"] = Physical.AreaTarget.Value;
        return req;
    }

    /// <summary>
    /// La petición con el área fijada ya resuelta en un espesor, sin <c>target_area</c>: para el
    /// barrido en temperatura (un mismo espesor a todas), el ajuste y el solapamiento. El factor del
    /// espesor es el del último espectro si es de esta misma petición; si no, con
    /// <paramref name="useEngine"/>, se pide al motor. Null si no se tiene.
    /// </summary>
    private JsonObject? ResolveArea(JsonObject req, bool useEngine)
    {
        if (!req.ContainsKey("target_area")) return req;
        double? scale = null;
        if (SpectrumLayer.Last is { ThicknessScale: { } s } r && JsonNode.DeepEquals(r.Request, req)) scale = s;
        else if (useEngine && _engine != null)
        {
            try { scale = _engine.Request(req)["thickness_scale"]?.GetValue<double>(); }
            catch (MossException ex) { StatusText = ex.Message; return null; }
        }
        if (scale is not { } k) return null;
        req.Remove("target_area");
        foreach (var layer in req["layers"]!.AsArray())
            layer!["thickness"] = layer["thickness"]!.GetValue<double>() * k;
        return req;
    }

    // ───── Efectos experimentales (la ventana «Interactive» del original) ─────
    public ParameterItem SourceCounts { get; }
    public ParameterItem Background { get; }
    public ParameterItem InstrumentNoise { get; }
    public ParameterItem ChannelSigma { get; }
    public ParameterItem Drift { get; }
    public ParameterItem Nonlinearity { get; }
    public ParameterItem Geometric { get; }
    public ParameterItem[] EffectParameters { get; }
    [ObservableProperty] private bool _simulateMeasurement;
    [ObservableProperty] private bool _showIdeal = true;
    [ObservableProperty] private decimal? _seed = 42;

    partial void OnSimulateMeasurementChanged(bool value) { LockY = false; PlotChanged?.Invoke(); }
    partial void OnShowIdealChanged(bool value) => PlotChanged?.Invoke();
    partial void OnSeedChanged(decimal? value) { if (SimulateMeasurement) PlotChanged?.Invoke(); }

    [RelayCommand]
    private void NewSeed() => Seed = Random.Shared.Next(1, 1_000_000);

    [RelayCommand]
    private void ResetEffects()
    {
        foreach (var p in EffectParameters) p.Reset();
    }

    public EffectParameters CurrentEffects() => new(SourceCounts.Value, Background.Value, InstrumentNoise.Value,
        ChannelSigma.Value, Drift.Value, Nonlinearity.Value, Geometric.Value, (int)(Seed ?? 42));

    /// <summary>
    /// Lo que se ve: eje X (velocidad o canal), el espectro ideal (normalizado si se pidió) y, con
    /// «Simular la medida», el medido con los efectos experimentales.
    /// </summary>
    private (double[] X, double[] Ideal, double[]? Measured, double[]? ChannelVelocity, bool Channels)? Displayed()
    {
        if (SpectrumLayer.Last is not { } r) return null;
        double k = Normalize && r.OffResonance > 0 ? 1 / r.OffResonance : 1;
        double[] Scale(double[] y) => k == 1 ? y : y.Select(v => v * k).ToArray();
        if (ShowChannels && r.ChannelIntensity is { } cy && r.ChannelVelocity is { } cv)
        {
            var x = Enumerable.Range(0, cy.Length).Select(i => (double)i).ToArray();
            var ideal = Scale(cy);
            return (x, ideal, SimulateMeasurement ? ExperimentalEffects.Apply(cv, ideal, CurrentEffects()) : null, cv, true);
        }
        var y0 = Scale(r.Intensity);
        return (r.Velocity, y0, SimulateMeasurement ? ExperimentalEffects.Apply(r.Velocity, y0, CurrentEffects()) : null, null, false);
    }

    // ───── Ajuste (el «Realizar ajuste» de la ventana «Interactive») ─────
    private static readonly Color FitColor = Color.FromRgb(0x4C, 0xA3, 0xFF);
    private static readonly (string Key, string Name, string Unit, int Decimals)[] FitParameters =
    {
        ("isomer", "IS", "mm/s", 3), ("magnetic_field", "B", "T", 2), ("quadrupole", "QS", "mm/s", 3),
        ("broadening", "Ensanch.", "× Γ₀", 3),
    };
    [ObservableProperty] private bool _isFitting;
    [ObservableProperty] private string _fitText = "";

    /// <summary>Lo que se ajustó: el espectro, la medida simulada y la vista de entonces.</summary>
    private sealed record FitKey(long Sequence, EffectParameters? Effects, bool Normalize, bool Channels);
    private (FitKey Key, double[] X, double[] Y)? _fit;

    private FitKey? CurrentFitKey() => SpectrumLayer.Last is { } r
        ? new FitKey(r.Sequence, SimulateMeasurement ? CurrentEffects() : null, Normalize, ShowChannels) : null;

    /// <summary>La curva ajustada, si sigue correspondiendo a lo que se ve.</summary>
    private (double[] X, double[] Y)? CurrentFit() =>
        _fit is { } f && f.Key == CurrentFitKey() ? (f.X, f.Y) : null;

    /// <summary>
    /// Ajusta IS, B, QS y ensanchamiento a lo que se ve (la medida simulada o el espectro ideal)
    /// con la orden <c>fit</c>, desde los valores actuales (en modo físico, ya traducidos: IS con el
    /// Doppler de segundo orden y B efectivo). El resto del modelo queda fijo, también la
    /// distribución del QS. Con la medida simulada se ajustan además el fondo no resonante y una
    /// curvatura de la línea base (el efecto geométrico), y las σ son las de Poisson de las cuentas
    /// más el ruido instrumental.
    /// </summary>
    [RelayCommand]
    private async Task FitSpectrum()
    {
        if (_engine == null || IsFitting || Displayed() is not { } d || CurrentFitKey() is not { } key) return;
        double[] velocity = d.Channels ? d.ChannelVelocity! : d.X;
        double[] y = d.Measured ?? d.Ideal;
        var e = CurrentEffects();
        bool measured = d.Measured != null;
        // Los datos en cuentas: con la medida, transmisión × (N₀ + fondo); sin ella, una escala cualquiera
        double scale = measured ? e.SourceCounts + e.Background : 1e6 / Math.Max(y.Max(), 1e-12);
        var counts = y.Select(t => t * scale).ToArray();
        var sigma = counts.Select(c => measured
            ? Math.Sqrt(Math.Max(c, 1) + Math.Pow(e.InstrumentNoise * scale, 2)) : Math.Sqrt(Math.Max(c, 1))).ToArray();

        if (ResolveArea(BuildRequest(), useEngine: true) is not { } model) return;
        model.Remove("command");
        model["velocity"] = JsonSerializer.SerializeToNode(velocity);
        var site = model["layers"]![0]!["sites"]![0]!;
        var start = FitParameters.ToDictionary(p => p.Key, p => site[p.Key] is JsonValue v && v.TryGetValue<double>(out var x) ? x : double.NaN);
        var parameters = new JsonArray(FitParameters.Select(p =>
        {
            var o = new JsonObject { ["path"] = "/layers/0/sites/0/" + p.Key, ["name"] = p.Key };
            if (p.Key == "magnetic_field") o["min"] = 0.0;
            return (JsonNode)o;
        }).ToArray());
        var req = new JsonObject
        {
            ["command"] = "fit", ["model"] = model, ["parameters"] = parameters,
            ["data"] = new JsonObject { ["counts"] = JsonSerializer.SerializeToNode(counts), ["sigma"] = JsonSerializer.SerializeToNode(sigma) },
            ["baseline"] = new JsonObject { ["fit"] = true, ["fit_background"] = measured, ["fit_curvature"] = measured },
        };

        IsFitting = true;
        FitText = "Ajustando…";
        var sw = Stopwatch.StartNew();
        try
        {
            var r = await _engine.RequestAsync(req);
            if (CurrentFitKey() != key)
            {
                FitText = "El espectro cambió durante el ajuste: vuelva a ajustar.";
                return;
            }
            var fitted = r["spectrum"]!["fit"]!.Deserialize<double[]>()!.Select(c => c / scale).ToArray();
            _fit = (key, d.X, fitted);
            string isName = IsPhysical ? "IS (con Doppler 2º orden)" : "IS", bName = IsPhysical ? "B efectivo" : "B";
            var parts = new List<string>();
            foreach (var p in r["parameters"]!.AsArray())
            {
                string k = p!["name"]!.ToString();
                if (FitParameters.FirstOrDefault(f => f.Key == k) is not { Key: not null } f) continue;
                string name = k == "isomer" ? isName : k == "magnetic_field" ? bName : f.Name;
                double v = p["value"]!.GetValue<double>();
                double err = p["error"] is JsonValue ev && ev.TryGetValue<double>(out var x) ? x : double.NaN;
                string fmt = "F" + f.Decimals;
                parts.Add($"{name} {v.ToString(fmt, Inv)}" + (double.IsNaN(err) ? "" : $" ± {err.ToString(fmt, Inv)}") +
                          $" {f.Unit} (puesto {start[k].ToString(fmt, Inv)})");
            }
            bool converged = r["converged"]?.GetValue<bool>() == true;
            FitText = string.Create(Inv, $"χ² reducido {r["chi2_reduced"]!.GetValue<double>():0.000}") +
                      (converged ? "" : " · NO CONVERGIÓ") + string.Create(Inv, $" · {sw.ElapsedMilliseconds} ms\n") +
                      string.Join("\n", parts) +
                      (measured ? "" : "\nSin «Simular la medida» se ajusta el espectro ideal: los valores deben ser los puestos.");
            PlotChanged?.Invoke();
        }
        catch (Exception ex)
        {
            FitText = "El ajuste falló: " + (ex is MossException ? ex.Message : ex.GetBaseException().Message);
        }
        finally { IsFitting = false; }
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
        Update3D();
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
        if (Displayed() is not { } d || SpectrumLayer.Last is not { } r) return (Array.Empty<PlotSeries>(), "Velocidad (mm/s)", null);
        var list = new List<PlotSeries>();
        if (d.Measured is { } m)
        {
            list.Add(new PlotSeries("Medida simulada", d.X, m, SpectrumColor, Thickness: 1.6, Points: true));
            if (ShowIdeal) list.Add(new PlotSeries("Ideal", d.X, d.Ideal, IdealColor, Thickness: 1.4));
        }
        else list.Add(new PlotSeries(CurrentFit() != null ? "Espectro" : "", d.X, d.Ideal, SpectrumColor));
        if (CurrentFit() is { } fit) list.Add(new PlotSeries("Ajuste", fit.X, fit.Y, FitColor, Thickness: 1.8, Dashed: d.Measured == null));
        var series = list.ToArray();
        if (d.Channels) return (series, "Canal", (0, d.X.Length - 1));
        var vel = r.Request["velocity"]!;
        (double, double) range = (vel["min"]!.GetValue<double>(), vel["max"]!.GetValue<double>());
        return (series, "Velocidad (mm/s)", range);
    }

    // ───── Resultados ─────
    private double _engineMsAvg;

    /// <summary>El área del espectro y, fijada, el espesor que la da (en la sección de áreas de los controles físicos).</summary>
    private void UpdateAreaInfo(SpectrumResult r)
    {
        Physical.CurrentArea = r.Area;
        string text = string.Create(Inv, $"Área bajo la curva {r.Area:0.000} mm/s");
        if (r.ThicknessScale is { } k)
            text += IsMassSample && Density is { } rho
                ? string.Create(Inv, $"\nLa da una masa de {Mass.Value * k:0.0} mg (espesor equivalente {ThicknessUm * k:0.00} µm)")
                : string.Create(Inv, $"\nLa da un espesor de {ThicknessUm * k:0.00} µm");
        Physical.AreaText = text;
        // El barrido 3D espera al espesor que da el área
        if (r.ThicknessScale != null) Update3D();
    }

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
        UpdateWidthReadout();
        Readouts[3].Value = r.Lines.ToString(Inv);
        Readouts[4].Value = r.EffectiveThickness.ToString("0.###", Inv);
        Readouts[5].Value = r.OffResonance.ToString("0.####", Inv);
        Readouts[6].Value = r.Area.ToString("0.0000", Inv) + " mm/s";
        Readouts[7].Value = r.EngineMs.ToString("0.0", Inv) + " ms";
        Readouts[8].Value = _engineMsAvg.ToString("0.0", Inv) + " ms";
        Readouts[11].Value = _updateTimes.Count.ToString(Inv);
        Readouts[12].Value = (_controller?.Skipped ?? 0).ToString(Inv);
        UpdateAreaInfo(r);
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
            Readouts[9].Value = ms.ToString("0.00", Inv) + " ms";
            if (double.IsFinite(latency)) Readouts[10].Value = latency.ToString("0.0", Inv) + " ms";
        });
    }

    /// <summary>El espectro que se ve, como texto (mismas columnas que guardaba Interactive_Moss).</summary>
    public string? ExportText()
    {
        if (Displayed() is not { } d) return null;
        var sb = new StringBuilder();
        if (d.Measured != null)
        {
            var e = CurrentEffects();
            sb.AppendLine(string.Create(Inv, $"# Medida simulada: N0 {e.SourceCounts:0}, fondo {e.Background:0}, ruido {e.InstrumentNoise}, σ canal {e.ChannelSigma}, deriva {e.Drift}, no linealidad {e.Nonlinearity}, geométrico {e.Geometric}, semilla {e.Seed}"));
        }
        var fitY = CurrentFit()?.Y;
        string extra = (d.Measured != null ? ", Ideal" : "") + (fitY != null ? ", Ajuste" : "");
        var y = d.Measured ?? d.Ideal;
        string Tail(int i) => (d.Measured != null ? string.Create(Inv, $" {d.Ideal[i]:F6}") : "") + (fitY != null ? string.Create(Inv, $" {fitY[i]:F6}") : "");
        if (d.Channels && d.ChannelVelocity is { } cv)
        {
            sb.AppendLine("Canal, Velocidad (mm/s), Intensidad" + extra);
            for (int i = 0; i < y.Length; i++)
                sb.AppendLine(string.Create(Inv, $"{i} {cv[i]:F6} {y[i]:F6}") + Tail(i));
        }
        else
        {
            sb.AppendLine("Velocidad (mm/s), Intensidad" + extra);
            for (int i = 0; i < y.Length; i++)
                sb.AppendLine(string.Create(Inv, $"{d.X[i]:F6} {y[i]:F6}") + Tail(i));
        }
        return sb.ToString();
    }

    public void Dispose()
    {
        _controller?.Dispose();
        _scanController?.Dispose();
        Verification?.Editor.Dispose();
        // El motor puede estar calculando en otro hilo: se deja que el proceso lo libere al salir
    }
}
