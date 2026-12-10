using System.Globalization;
using CommunityToolkit.Mvvm.ComponentModel;
using Moss.App.Physics;

namespace Moss.App.ViewModels;

/// <summary>Propiedades del cristal de un material (data/material_physics.json).</summary>
public sealed record MaterialPhysics(double? Debye, double Spin, double OrderTemperature, double Field0K, bool Antiferro);

/// <summary>
/// Datos del isótopo que usan los modelos (de la orden <c>list</c>). <see cref="GammaMmS"/> es la
/// anchura natural Γ₀ = ħ/τ del estado excitado expresada como velocidad Doppler (Γ₀·c/E_γ).
/// </summary>
public sealed record IsotopeData(double EnergyEv, double MassU, double SpinGround, double SpinExcited, double GammaMmS = double.NaN)
{
    public bool IsDipolar => SpinGround == 0.5 && SpinExcited == 1.5;

    /// <summary>Γ₀ en energía (neV): Γ₀ (mm/s) · E_γ / c.</summary>
    public double GammaNeV => GammaMmS * EnergyEv / 2.99792458e11 * 1e9;
}

/// <summary>Lo que los controles físicos pasan al motor en lugar de los parámetros de Nexus.</summary>
public sealed record PhysicalState(
    double InternalField, double EffectiveField, bool Oriented, bool Isotropic,
    double Theta, double Beta, double Lamb, double DopplerShift);

/// <summary>
/// Controles físicos, port de <c>ControlesFisicos.java</c>: en lugar del factor de Lamb–Mössbauer,
/// el campo y los ángulos de Nexus, se dan la temperatura, el cristal y un campo externo.
/// <list type="bullet">
/// <item>Lamb–Mössbauer: modelo de Debye con la temperatura de Debye del material.</item>
/// <item>Campo interno: campo hiperfino de saturación por la imanación de campo medio (Brillouin).</item>
/// <item>Doppler de segundo orden: se suma al isomer shift, referido a 300 K.</item>
/// <item>Áreas de los picos, como en Recoil: «Polvo», A2/A3 del sextete y A+/A− del doblete en lugar
/// de «Isotrópico» y de los ángulos de Euler. Sin campo externo que la oriente, las razones son las
/// de la muestra a incidencia normal: al inclinarla, los ángulos giran con ella.</item>
/// </list>
/// </summary>
public sealed partial class PhysicalControls : ObservableObject
{
    private const double ReferenceTemperature = 300.0;
    private const double DefaultDebye = 300.0;
    private static readonly CultureInfo Inv = CultureInfo.InvariantCulture;
    private bool _updating;
    private bool _loading;

    public PhysicalControls()
    {
        Temperature = new ParameterItem("temperature", "Temperatura", "K", 1, 1500, 300, 1, "0");
        ExternalField = new ParameterItem("external_field", "Campo externo", "T", 0, 15, 0, 0.1, "0.0");
        FieldAngle = new ParameterItem("field_angle", "Ángulo del campo", "°", 0, 180, 0, 0.1, "0.0",
            "Ángulo entre el campo externo y el haz (0° = paralelo, 90° = perpendicular)");
        Environment = new[] { Temperature, ExternalField, FieldAngle };
        SextetRatio = new ParameterItem("sextet_ratio", "A2/A3 (sextete)", "", 0, 4, 2, 0.01, "0.00",
            "Razón entre las áreas de las líneas 2 y 3 del sextete (3 : x : 1)");
        DoubletRatio = new ParameterItem("doublet_ratio", "A+/A− (doblete)", "", 0.6, 3, 1, 0.01, "0.00",
            "Razón entre las áreas de la línea de mayor y de menor velocidad del doblete");
        A13Ratio = new ParameterItem("a13_ratio", "A1/A3 (sextete)", "", 0, 6, 3, 0.01, "0.00",
            "Razón entre las áreas de las líneas 1 y 3 del sextete en una muestra delgada: 3 en un núcleo 1/2 → 3/2 con " +
            "cualquier orientación. Otro valor reparte el área entre los pares 1-6 y 3-4 sin cambiar la del sitio, como un " +
            "efecto Goldanskii–Karyagin o el parámetro libre de Recoil. La saturación de una muestra gruesa se suma después.");
        Ratios = new[] { SextetRatio, A13Ratio, DoubletRatio };

        // Anchuras por par de líneas en mm/s; el intervalo se fija con la Γ₀ del isótopo (SetIsotope)
        const string widthHelp = " Anchura del absorbente (sin la fuente), de Γ₀ = ħ/τ, el mínimo físico, a 20 Γ₀. Conserva el área de cada línea.";
        Width16 = WidthItem("width_16", "Γ₁₆ (exteriores)", "Anchura de las líneas 1 y 6 del sextete." + widthHelp);
        Width25 = WidthItem("width_25", "Γ₂₅ (intermedias)", "Anchura de las líneas 2 y 5 del sextete." + widthHelp);
        Width34 = WidthItem("width_34", "Γ₃₄ (interiores)", "Anchura de las líneas 3 y 4 del sextete." + widthHelp);
        WidthMinus = WidthItem("width_minus", "Γ− (menor velocidad)", "Anchura de la línea de menor velocidad del doblete." + widthHelp);
        WidthPlus = WidthItem("width_plus", "Γ+ (mayor velocidad)", "Anchura de la línea de mayor velocidad del doblete." + widthHelp);
        WidthSinglet = WidthItem("width_singlet", "Γ (singlete)", "Anchura del singlete." + widthHelp);
        Widths = new[] { Width16, Width25, Width34, WidthMinus, WidthPlus, WidthSinglet };

        AreaTarget = new ParameterItem("target_area", "Área bajo la curva", "mm/s", 0.001, 10, 0.5, 0.001, "0.000",
            "Área de absorción ∫(1 − I/I∞) dv del espectro en el intervalo de velocidad. Fijada, el espesor de la muestra " +
            "se ajusta para darla (la forma sigue cambiando con la saturación); el área máxima es la anchura del intervalo.");
        AreaTarget.IsVisible = false;
        foreach (var p in Environment.Concat(Ratios).Concat(Widths).Append(AreaTarget)) p.Changed += OnItemChanged;
        SetIsotope("", null);
    }

    /// <summary>Cualquier cambio que altere el espectro.</summary>
    public event Action? Changed;

    public ParameterItem Temperature { get; }
    public ParameterItem ExternalField { get; }
    public ParameterItem FieldAngle { get; }
    public ParameterItem[] Environment { get; }
    public ParameterItem SextetRatio { get; }
    public ParameterItem DoubletRatio { get; }
    public ParameterItem A13Ratio { get; }
    public ParameterItem[] Ratios { get; }
    public ParameterItem Width16 { get; }
    public ParameterItem Width25 { get; }
    public ParameterItem Width34 { get; }
    public ParameterItem WidthMinus { get; }
    public ParameterItem WidthPlus { get; }
    public ParameterItem WidthSinglet { get; }
    public ParameterItem[] Widths { get; }
    public ParameterItem AreaTarget { get; }

    private static ParameterItem WidthItem(string key, string label, string help) =>
        new(key, label, "mm/s", 0.097, 1.94, 0.097, 0.001, "0.0000", help);

    // ───── Forma del espectro: los controles de áreas y anchuras se adaptan a ella ─────
    public enum LineShape { Singlet, Doublet, Sextet }

    private double _quadrupole;
    private bool _quadrupoleDistributed;

    /// <summary>
    /// Sextete con campo en el núcleo; doblete sin campo y con QS (o su distribución); si no,
    /// singlete. Es el criterio del motor para contar los pares de líneas (docs/protocolo.md).
    /// </summary>
    public LineShape Shape => EffectiveField > 1e-9 ? LineShape.Sextet
        : Math.Abs(_quadrupole) > 1e-9 || _quadrupoleDistributed ? LineShape.Doublet : LineShape.Singlet;

    public bool IsSextet => Shape == LineShape.Sextet;
    public bool IsDoublet => Shape == LineShape.Doublet;
    public bool HasOrientation => Shape != LineShape.Singlet;

    public string ShapeText => Shape switch
    {
        LineShape.Sextet => "Sextete: hay campo en el núcleo",
        LineShape.Doublet => "Doblete: sin campo y con desdoblamiento cuadrupolar",
        _ => "Singlete: sin campo ni desdoblamiento cuadrupolar",
    };

    /// <summary>El QS de «Parámetros hiperfinos» decide entre doblete y singlete.</summary>
    public void SetQuadrupole(double qs, bool distributed)
    {
        var before = Shape;
        _quadrupole = qs;
        _quadrupoleDistributed = distributed;
        if (Shape == before) return;
        UpdateShape();
        UpdateTexts();   // sin Changed: el cambio del QS ya recalcula el espectro
    }

    private void UpdateShape()
    {
        var shape = Shape;
        SextetRatio.IsVisible = A13Ratio.IsVisible = shape == LineShape.Sextet;
        DoubletRatio.IsVisible = shape == LineShape.Doublet;
        Width16.IsVisible = Width25.IsVisible = Width34.IsVisible = shape == LineShape.Sextet;
        WidthMinus.IsVisible = WidthPlus.IsVisible = shape == LineShape.Doublet;
        WidthSinglet.IsVisible = shape == LineShape.Singlet;
        OnPropertyChanged(nameof(Shape));
        OnPropertyChanged(nameof(IsSextet));
        OnPropertyChanged(nameof(IsDoublet));
        OnPropertyChanged(nameof(HasOrientation));
        OnPropertyChanged(nameof(ShapeText));
        OnPropertyChanged(nameof(PowderLabel));
    }

    // ───── Anchuras y áreas para el motor ─────
    private double _gamma0 = 0.097;

    /// <summary>Anchura de referencia de la forma (Γ₃₄, Γ− o Γ), en Γ₀: el <c>broadening</c> del sitio.</summary>
    public double ReferenceBroadening => Shape switch
    {
        LineShape.Sextet => Width34.Value,
        LineShape.Doublet => WidthMinus.Value,
        _ => WidthSinglet.Value,
    } / _gamma0;

    /// <summary>
    /// <c>line_widths</c> del sitio respecto a la referencia: sextete de fuera adentro, doblete de menor
    /// a mayor velocidad. Null si todas son iguales.
    /// </summary>
    public System.Text.Json.Nodes.JsonArray? LineWidths()
    {
        double[] w = Shape switch
        {
            LineShape.Sextet => new[] { Width16.Value / Width34.Value, Width25.Value / Width34.Value, 1.0 },
            LineShape.Doublet => new[] { 1.0, WidthPlus.Value / WidthMinus.Value },
            _ => new[] { 1.0 },
        };
        return w.All(x => Math.Abs(x - 1) < 1e-12) ? null : new System.Text.Json.Nodes.JsonArray(w.Select(x => (System.Text.Json.Nodes.JsonNode)x).ToArray());
    }

    /// <summary><c>line_areas</c> del sitio (A1/A3 en el sextete: el par 1-6 respecto al 3-4); null con 3.</summary>
    public System.Text.Json.Nodes.JsonArray? LineAreas() =>
        Shape == LineShape.Sextet && Math.Abs(A13Ratio.Value - 3) > 1e-9
            ? new System.Text.Json.Nodes.JsonArray(A13Ratio.Value / 3, 1.0, 1.0)
            : null;

    // ───── Área bajo la curva ─────
    [ObservableProperty] private bool _fixArea;
    [ObservableProperty] private string _areaText = "";

    /// <summary>El área del último espectro (mm/s), para empezar desde ella al fijarla.</summary>
    public double CurrentArea { get; set; } = double.NaN;

    partial void OnFixAreaChanged(bool value)
    {
        AreaTarget.IsVisible = value;
        if (value && CurrentArea > 0)
        {
            _loading = true;   // sin recalcular dos veces: Refresh avisa
            AreaTarget.Value = Math.Clamp(Math.Round(CurrentArea, 3), AreaTarget.Minimum, AreaTarget.Maximum);
            _loading = false;
        }
        Refresh();
    }

    // ───── Cristal (se rellena al elegir el material y se puede editar) ─────
    public string[] SpinOptions { get; } = { "0", "1/2", "1", "3/2", "2", "5/2", "3", "7/2" };
    public string[] OrderOptions { get; } = { "Ferro/ferri", "Antiferro" };

    [ObservableProperty] private decimal? _debye = (decimal)DefaultDebye;
    [ObservableProperty] private int _spinIndex;
    [ObservableProperty] private decimal? _orderTemperature = 0;
    [ObservableProperty] private decimal? _field0K = 0;
    [ObservableProperty] private int _orderIndex;
    [ObservableProperty] private string _resultText = "";
    [ObservableProperty] private string _areasText = "";

    partial void OnDebyeChanged(decimal? value) => Refresh();
    partial void OnSpinIndexChanged(int value) => Refresh();
    partial void OnOrderTemperatureChanged(decimal? value) => Refresh();
    partial void OnField0KChanged(decimal? value) => Refresh();
    partial void OnOrderIndexChanged(int value) => Refresh();

    /// <summary>Lo que marcó el usuario; el campo externo puede anularlo (<see cref="PowderChecked"/>).</summary>
    private bool _powderChosen = true;

    public bool PowderChecked
    {
        get => !IsOriented && _powderChosen;
        set
        {
            if (IsOriented || value == _powderChosen) return;
            _powderChosen = value;
            Refresh();
        }
    }

    public bool PowderEnabled => !IsOriented;
    public bool RatiosEnabled => !IsIsotropic;
    public string PowderLabel => IsDoublet ? "Polvo (orientaciones al azar: 1:1)" : "Polvo (orientaciones al azar: 3:2:1)";
    public string PowderTip => IsOriented ? "El campo externo orienta la muestra" : "Orientaciones al azar: sextete 3 : 2 : 1";

    private IsotopeData? _isotope;
    private string _isotopeName = "";
    private double _sampleAngle;

    public void SetIsotope(string name, IsotopeData? data)
    {
        _isotopeName = name;
        _isotope = data;
        // Las anchuras guardan su valor en Γ₀ al cambiar de isótopo (si no hay Γ₀, la del ⁵⁷Fe)
        double gamma = data is { GammaMmS: > 0 } ? data.GammaMmS : 0.097;
        double step = Math.Pow(10, Math.Floor(Math.Log10(gamma / 20)));
        _loading = true;
        foreach (var w in Widths) w.SetRange(gamma, 20 * gamma, step, gamma, w.Value / _gamma0 * gamma);
        _gamma0 = gamma;
        _loading = false;
        Refresh();
    }

    /// <summary>Inclinación de la muestra (grados), del panel «Muestra».</summary>
    public double SampleAngle
    {
        get => _sampleAngle;
        set { _sampleAngle = value; Refresh(); }
    }

    /// <summary>Rellena el cristal con los datos del material (sin datos: no magnético, θ_D = 300 K).</summary>
    public void LoadMaterial(MaterialPhysics? m)
    {
        _loading = true;
        Debye = (decimal)(m?.Debye ?? DefaultDebye);
        SpinIndex = Math.Max(0, Array.IndexOf(SpinOptions, FormatSpin(m?.Spin ?? 0)));
        OrderTemperature = (decimal)(m?.OrderTemperature ?? 0);
        Field0K = (decimal)(m?.Field0K ?? 0);
        OrderIndex = m?.Antiferro == true ? 1 : 0;
        _loading = false;
        Refresh();
    }

    public void Reset()
    {
        _loading = true;
        foreach (var p in Environment.Concat(Ratios).Concat(Widths)) p.Reset();
        _powderChosen = true;
        FixArea = false;
        _loading = false;
        Refresh();
    }

    // ───── Modelo ─────
    private double DebyeValue => Debye is > 0 ? (double)Debye.Value : DefaultDebye;
    private double OrderValue => OrderTemperature is >= 0 ? (double)OrderTemperature.Value : 0;
    private double Field0KValue => Field0K is >= 0 ? (double)Field0K.Value : 0;
    private double Spin => ParseSpin(SpinOptions[Math.Clamp(SpinIndex, 0, SpinOptions.Length - 1)]);
    private bool Antiferro => OrderIndex == 1;

    public double InternalField =>
        Field0KValue * MossbauerPhysics.ReducedMagnetization(Temperature.Value, OrderValue, Spin);

    /// <summary>
    /// Campo en el núcleo. Ferro/ferrimagnético: el externo alinea la imanación y el hiperfino es
    /// antiparalelo a ella, así que se restan. Antiferromagnético: spin-flop, en cuadratura. Sin
    /// orden: solo el externo.
    /// </summary>
    public double EffectiveField
    {
        get
        {
            double bi = InternalField, be = ExternalField.Value;
            if (bi == 0) return be;
            return Antiferro ? Math.Sqrt(bi * bi + be * be) : Math.Abs(bi - be);
        }
    }

    /// <summary>El campo externo fija la dirección del campo (no en un antiferromagnético ordenado).</summary>
    public bool IsOriented => ExternalField.Value > 0 && !(Antiferro && InternalField > 0);

    public bool IsIsotropic => _powderChosen && !IsOriented;

    /// <summary>Ángulo del campo hiperfino con el haz: el externo si orienta; si no, el de A2/A3 con la normal, girado con la muestra.</summary>
    public double Theta => IsOriented ? FieldAngle.Value
        : IsIsotropic ? 0.0 : MossbauerPhysics.SextetAngle(SextetRatio.Value) + _sampleAngle;

    /// <summary>Ángulo β del EFG con el haz (α = γ = 0): el de A+/A− con la normal, girado con la muestra.</summary>
    public double Beta => IsIsotropic ? 0.0 : MossbauerPhysics.DoubletAngle(DoubletRatio.Value) + _sampleAngle;

    public double Lamb => _isotope is { } i
        ? MossbauerPhysics.LambMoessbauer(Temperature.Value, DebyeValue, i.EnergyEv, i.MassU) : double.NaN;

    /// <summary>Doppler de segundo orden respecto a 300 K (mm/s).</summary>
    public double DopplerShift => _isotope is { } i
        ? MossbauerPhysics.SecondOrderDoppler(Temperature.Value, DebyeValue, i.MassU)
          - MossbauerPhysics.SecondOrderDoppler(ReferenceTemperature, DebyeValue, i.MassU)
        : double.NaN;

    public PhysicalState State() =>
        new(InternalField, EffectiveField, IsOriented, IsIsotropic, Theta, Beta, Lamb, DopplerShift);

    /// <summary>
    /// Bloque <c>thermal</c> de <c>temperature_scan</c> (Mössbauer 3D): el cristal de estos controles,
    /// para que el motor calcule f, el Doppler de segundo orden y el campo interno a cada temperatura
    /// con las mismas fórmulas que <see cref="State"/>. <c>oriented_beta</c> es la β del EFG que se usa
    /// cuando el campo externo orienta la muestra.
    /// </summary>
    public System.Text.Json.Nodes.JsonObject ThermalBlock() => new()
    {
        ["debye"] = DebyeValue,
        ["spin"] = Spin,
        ["order_temperature"] = OrderValue,
        ["field_0K"] = Field0KValue,
        ["order"] = Antiferro ? "AF" : "F",
        ["oriented_beta"] = MossbauerPhysics.DoubletAngle(DoubletRatio.Value) + _sampleAngle,
    };

    /// <summary>La orientación del sitio sin campo externo que la oriente: polvo o la textura de A2/A3 y A+/A−.</summary>
    public (bool Isotropic, double Theta, double Beta) UnorientedTexture() => _powderChosen
        ? (true, 0.0, 0.0)
        : (false, MossbauerPhysics.SextetAngle(SextetRatio.Value) + _sampleAngle,
           MossbauerPhysics.DoubletAngle(DoubletRatio.Value) + _sampleAngle);

    public double ReferenceTemperatureK => ReferenceTemperature;

    private void OnItemChanged(ParameterItem item)
    {
        if (_updating || _loading) return;
        // Con la muestra orientada, A2/A3 y el ángulo del campo externo son lo mismo
        // (en el mismo lado de 90° en que estaba el campo)
        if (item == SextetRatio && IsOriented)
        {
            _updating = true;
            double angle = MossbauerPhysics.SextetAngle(SextetRatio.Value);
            if (FieldAngle.Value > 90) angle = 180 - angle;
            FieldAngle.Value = Math.Round(angle, 1);
            _updating = false;
        }
        Refresh();
    }

    private void Refresh()
    {
        if (_loading || _updating) return;
        _updating = true;
        if (IsOriented)
        {
            double r = Math.Round(MossbauerPhysics.SextetRatio(FieldAngle.Value), 2);
            if (Math.Abs(SextetRatio.Value - r) > 0.005) SextetRatio.Value = r;
        }
        // A1/A3 no depende de la orientación: también en polvo
        SextetRatio.IsEnabled = DoubletRatio.IsEnabled = RatiosEnabled;
        _updating = false;
        UpdateShape();

        OnPropertyChanged(nameof(PowderChecked));
        OnPropertyChanged(nameof(PowderEnabled));
        OnPropertyChanged(nameof(RatiosEnabled));
        OnPropertyChanged(nameof(PowderTip));
        UpdateTexts();
        Changed?.Invoke();
    }

    private void UpdateTexts()
    {
        var s = State();
        string f = double.IsNaN(s.Lamb) ? "f sin datos del isótopo" : $"f = {s.Lamb.ToString("0.000", Inv)}";
        string sod = double.IsNaN(s.DopplerShift) ? "" : $" · IS Doppler 2º orden {s.DopplerShift.ToString("+0.000;-0.000", Inv)} mm/s";
        ResultText = $"{f}{sod}\nB interno {s.InternalField.ToString("0.0", Inv)} T · B efectivo {s.EffectiveField.ToString("0.0", Inv)} T" +
                     (s.Oriented ? " · orientado" : "");

        string areas;
        if (s.Isotropic) areas = "Polvo: sextete 3 : 2 : 1, doblete 1 : 1";
        else if (s.Oriented)
            areas = $"Sextete 3 : {SextetRatio.Value.ToString("0.00", Inv)} : 1 → θ campo {s.Theta.ToString("0.0", Inv)}° · " +
                    $"β EFG {s.Beta.ToString("0.0", Inv)}°\nA2/A3 ligado al ángulo del campo externo";
        else
        {
            areas = $"Con la normal: θ campo {MossbauerPhysics.SextetAngle(SextetRatio.Value).ToString("0.0", Inv)}° · " +
                    $"β EFG {MossbauerPhysics.DoubletAngle(DoubletRatio.Value).ToString("0.0", Inv)}°";
            if (_sampleAngle > 0)
                areas += $"\nMuestra a {_sampleAngle.ToString("0.0", Inv)}°: A2/A3 = " +
                         $"{MossbauerPhysics.SextetRatio(s.Theta).ToString("0.00", Inv)} (θ {s.Theta.ToString("0.0", Inv)}° · " +
                         $"β {s.Beta.ToString("0.0", Inv)}° con el haz)";
        }
        if (Shape == LineShape.Singlet) areas = "Un singlete no depende de la orientación";
        else if (Shape == LineShape.Doublet && s.Isotropic) areas = "Polvo: doblete 1 : 1";
        else if (Shape == LineShape.Sextet && s.Isotropic) areas = "Polvo: sextete 3 : 2 : 1";
        if (Shape == LineShape.Sextet && Math.Abs(A13Ratio.Value - 3) > 1e-9)
            areas += $"\nA1/A3 = {A13Ratio.Value.ToString("0.00", Inv)}: sextete " +
                     $"{A13Ratio.Value.ToString("0.00", Inv)} : {SextetRatio.Value.ToString("0.00", Inv)} : 1 (delgado)";
        if (_isotope is { IsDipolar: false })
            areas += $"\n{_isotopeName} no es 1/2 → 3/2: las razones son orientativas y las anchuras van por pares de fuera adentro";
        AreasText = areas;
    }

    private static double ParseSpin(string s)
    {
        var parts = s.Split('/');
        return parts.Length == 2
            ? double.Parse(parts[0], Inv) / double.Parse(parts[1], Inv)
            : double.Parse(s, Inv);
    }

    private static string FormatSpin(double s) =>
        Math.Abs(s - Math.Round(s)) < 1e-9 ? ((int)Math.Round(s)).ToString(Inv) : $"{(int)Math.Round(2 * s)}/2";
}
