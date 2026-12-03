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
        Ratios = new[] { SextetRatio, DoubletRatio };
        WidthRatio = new ParameterItem("broadening_ratio", "Razón de ensanchamientos", "", 0.2, 5, 1, 0.01, "0.00",
            "Anchura de las líneas exteriores entre la de las interiores (Γ₁₆/Γ₃₄ del sextete, como en Recoil) o, sin campo, " +
            "de la línea de mayor velocidad entre la de menor (Γ+/Γ− del doblete). Con 1 todas tienen el ensanchamiento " +
            "de «Parámetros hiperfinos»; las demás líneas se interpolan según su distancia al centro. El área de cada línea no cambia.");
        Widths = new[] { WidthRatio };
        foreach (var p in Environment.Concat(Ratios).Concat(Widths)) p.Changed += OnItemChanged;
        Refresh();
    }

    /// <summary>Cualquier cambio que altere el espectro.</summary>
    public event Action? Changed;

    public ParameterItem Temperature { get; }
    public ParameterItem ExternalField { get; }
    public ParameterItem FieldAngle { get; }
    public ParameterItem[] Environment { get; }
    public ParameterItem SextetRatio { get; }
    public ParameterItem DoubletRatio { get; }
    public ParameterItem[] Ratios { get; }
    public ParameterItem WidthRatio { get; }
    public ParameterItem[] Widths { get; }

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
    public string PowderTip => IsOriented ? "El campo externo orienta la muestra" : "Orientaciones al azar: sextete 3 : 2 : 1";

    private IsotopeData? _isotope;
    private string _isotopeName = "";
    private double _sampleAngle;

    public void SetIsotope(string name, IsotopeData? data)
    {
        _isotopeName = name;
        _isotope = data;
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
        foreach (var p in Ratios) p.IsEnabled = RatiosEnabled;
        _updating = false;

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
        if (_isotope is { IsDipolar: false })
            areas += $"\n{_isotopeName} no es 1/2 → 3/2: las razones son orientativas";
        if (Math.Abs(WidthRatio.Value - 1) > 1e-9)
            areas += $"\nAnchuras: exteriores (o Γ+) = {WidthRatio.Value.ToString("0.00", Inv)} × interiores (o Γ−)";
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
