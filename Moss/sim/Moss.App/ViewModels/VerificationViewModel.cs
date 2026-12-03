using System.Collections.ObjectModel;
using System.Globalization;
using System.Text;
using System.Text.Json;
using System.Text.Json.Nodes;
using System.Text.RegularExpressions;
using Avalonia.Media;
using CommunityToolkit.Mvvm.ComponentModel;
using CommunityToolkit.Mvvm.Input;
using Moss.App.Controls;
using Moss.App.Simulation;
using Moss.Interop;

namespace Moss.App.ViewModels;

public sealed record CandidateRow(int Number, string Materials, string Probability, string Dof, string Scale,
                                  string Reference, string Temperature, string Confidence);

public sealed record ComponentRow(IBrush Color, string Type, string Isomer, string Quadrupole, string Field,
                                  string Width, string Area, string Material, string Probability);

public sealed record PhaseRow(IBrush Color, string Name, string MossMaterial, string Fraction, string Thickness,
                              string Lamb, string Sites);

public sealed record ComparisonRow(int Number, string Materials, string Probability, string BicDelta,
                                   string Chi2Reduced, string Chi2Fingerprint, string Explained);

public sealed record IdentificationRow(int Number, string Materials, string Probability, string Confidence, string Assignment);

/// <summary>
/// Verificación de un espectro experimental: el port de la ventana «Espectro cargado» de
/// Interactive_Moss (datos experimentales, «Calibrar», candidatos de la biblioteca, refinamiento y
/// comparación con el modelo completo, y «Añadir a la biblioteca»), en el panel derecho de la
/// ventana principal. Usa las órdenes <c>analyze</c>, <c>refine</c> y <c>compare</c> del motor.
/// </summary>
public sealed partial class VerificationViewModel : ObservableObject
{
    private static readonly CultureInfo Inv = CultureInfo.InvariantCulture;
    private const int CompareCandidates = 3;

    /// <summary>Colores de los componentes (y de las fases del refinamiento).</summary>
    public static readonly Color[] Palette =
    {
        Color.FromRgb(0x4C, 0xA3, 0xFF), Color.FromRgb(0x3D, 0xD6, 0x8C), Color.FromRgb(0xFF, 0xB0, 0x3B),
        Color.FromRgb(0xC0, 0x7C, 0xFF), Color.FromRgb(0x2E, 0xD3, 0xD3), Color.FromRgb(0xFF, 0x7A, 0xB8),
        Color.FromRgb(0xA8, 0xD8, 0x4E), Color.FromRgb(0xE8, 0xC8, 0x7A),
    };
    private static readonly Color DataColor = Color.FromRgb(0xD8, 0xD8, 0xDC);
    private static readonly Color FitColor = Color.FromRgb(0xFF, 0x6A, 0x5C);

    private readonly MossEngine? _engine;
    private readonly Action<string> _status;

    public VerificationViewModel(MossEngine? engine, IEnumerable<string> analyzableIsotopes, Action<string> status,
                                 EditorContext? editorContext = null)
    {
        _engine = engine;
        _status = status;
        Editor = new EditorViewModel(engine, editorContext, status);
        Editor.PlotChanged += () => PlotChanged?.Invoke();
        Editor.PropertyChanged += (_, e) =>
        {
            if (e.PropertyName is nameof(EditorViewModel.IsOpen) or nameof(EditorViewModel.IsFreeMode) or nameof(EditorViewModel.HasComponents))
            {
                OnPropertyChanged(nameof(CanIdentify));
                OnPropertyChanged(nameof(CanSaveFit));
                OnPropertyChanged(nameof(CanSaveFingerprint));
                if (!Editor.IsOpen || !Editor.IsFreeMode) ClearIdentification();
            }
        };
        foreach (var i in analyzableIsotopes) Isotopes.Add(i);
        _isotope = Isotopes.Contains("Fe57") ? "Fe57" : Isotopes.FirstOrDefault() ?? "Fe57";
        UpdateReferenceOptions();
    }

    // ───── Archivo ─────
    [ObservableProperty] private SpectrumFile? _file;
    public bool HasFile => File != null;
    public bool PerChannel => File?.PerChannel == true;
    public string FileName => File == null ? "Ningún espectro cargado" : System.IO.Path.GetFileName(File.Path);
    public string FileInfo => File == null ? "Archivo → Cargar espectro experimental… (Ctrl+O)"
        : File.PerChannel ? $"{File.X.Length} canales (una columna de cuentas)"
        : string.Create(Inv, $"{File.X.Length} puntos, velocidad de {File.X.Min():0.##} a {File.X.Max():0.##}");

    public void Load(string path)
    {
        File = SpectrumFile.Load(path);
        Editor.Close();
        _analysis = null;
        _refinement = null;
        _comparison = null;
        ClearResults();
        OnPropertyChanged(nameof(HasFile));
        OnPropertyChanged(nameof(PerChannel));
        OnPropertyChanged(nameof(FileName));
        OnPropertyChanged(nameof(FileInfo));
        OnPropertyChanged(nameof(ShowScale));
        OnPropertyChanged(nameof(ShowReference));
        _status($"Cargado {FileName}: {FileInfo}");
        PlotChanged?.Invoke();
    }

    // ───── Datos experimentales (PanelDatosExperimentales) ─────
    public ObservableCollection<string> Isotopes { get; } = new();
    [ObservableProperty] private string _isotope;
    public string AnalyzeLabel => $"✔  Calibrar ({Isotope})";

    partial void OnIsotopeChanged(string value)
    {
        UpdateReferenceOptions();
        OnPropertyChanged(nameof(AnalyzeLabel));
        OnPropertyChanged(nameof(ShowReference));
    }

    public string[] CalibrationOptions { get; } =
    {
        "Espectro de α-Fe",
        "Calibración de Recoil (.cal)",
        "Sin calibración: velocidad máxima",
    };
    [ObservableProperty] private int _calibrationIndex;
    [ObservableProperty] private string? _alphaFeFile;
    [ObservableProperty] private string? _recoilFile;
    [ObservableProperty] private decimal? _vmax = 10;
    [ObservableProperty] private bool _peakFree = true;
    [ObservableProperty] private decimal? _peak = 255.5m;

    public bool IsAlphaFe => CalibrationIndex == 0;
    public bool IsRecoil => CalibrationIndex == 1;
    public bool IsVmax => CalibrationIndex == 2;
    public string AlphaFeName => AlphaFeFile == null ? "(sin elegir)" : System.IO.Path.GetFileName(AlphaFeFile);
    public string RecoilName => RecoilFile == null ? "(sin elegir)" : System.IO.Path.GetFileName(RecoilFile);

    partial void OnCalibrationIndexChanged(int value)
    {
        OnPropertyChanged(nameof(IsAlphaFe));
        OnPropertyChanged(nameof(IsRecoil));
        OnPropertyChanged(nameof(IsVmax));
        OnPropertyChanged(nameof(ShowScale));
        OnPropertyChanged(nameof(ShowReference));
    }
    partial void OnAlphaFeFileChanged(string? value) => OnPropertyChanged(nameof(AlphaFeName));
    partial void OnRecoilFileChanged(string? value) => OnPropertyChanged(nameof(RecoilName));

    /// <summary>Precisión de la escala de velocidad: intervalo de k (velocidad real = k · nominal).</summary>
    public string[] ScaleOptions { get; } =
        { "exacta", "aproximada (± 5 %)", "aproximada (± 10 %)", "aproximada (± 25 %)", "desconocida" };
    private static readonly double[] ScaleMargins = { 0, 0.05, 0.10, 0.25, double.NaN };
    [ObservableProperty] private int _scaleIndex;

    /// <summary>Con la calibración de α-Fe o de Recoil la escala es exacta.</summary>
    public bool ShowScale => HasFile && (!PerChannel || IsVmax);

    // Referencia del IS: lo que hay que sumar al IS medido para tenerlo respecto al α-Fe (mm/s)
    private static readonly (string Name, double Value)[] FeReferences =
    {
        ("α-Fe", 0.0), ("Fuente ⁵⁷Co en Rh (+0.114)", 0.114), ("Fuente ⁵⁷Co en Pd (+0.185)", 0.185),
        ("Fuente ⁵⁷Co en Cu (+0.226)", 0.226), ("Otra (valor)", double.NaN),
    };
    private static readonly (string Name, double Value)[] OtherReferences =
    {
        ("Patrón del isótopo (CaSnO₃ en ¹¹⁹Sn)", 0.0), ("Otra (valor)", double.NaN),
    };
    private (string Name, double Value)[] _references = FeReferences;
    public ObservableCollection<string> ReferenceOptions { get; } = new();
    [ObservableProperty] private int _referenceIndex;
    [ObservableProperty] private decimal? _referenceValue = 0;
    [ObservableProperty] private bool _referenceFree;
    [ObservableProperty] private string _referenceUsed = "";
    public bool IsOtherReference => double.IsNaN(_references[Math.Clamp(ReferenceIndex, 0, _references.Length - 1)].Value);
    public string ReferenceNote => Isotope == "Fe57" ? ""
        : "IS respecto al patrón del isótopo. Con calibración de α-Fe, el cero es el del α-Fe medido con la fuente de ⁵⁷Co: indique el desplazamiento o déjelo libre.";

    /// <summary>Con ⁵⁷Fe, la calibración de α-Fe o de Recoil fija también la referencia del IS.</summary>
    private bool ReferenceByCalibration => PerChannel && !IsVmax && Isotope == "Fe57";
    public bool ShowReference => HasFile && !ReferenceByCalibration;

    partial void OnReferenceIndexChanged(int value)
    {
        var r = _references[Math.Clamp(value, 0, _references.Length - 1)];
        if (!double.IsNaN(r.Value)) ReferenceValue = (decimal)r.Value;
        OnPropertyChanged(nameof(IsOtherReference));
    }

    private void UpdateReferenceOptions()
    {
        _references = Isotope == "Fe57" ? FeReferences : OtherReferences;
        ReferenceOptions.Clear();
        foreach (var r in _references) ReferenceOptions.Add(r.Name);
        ReferenceIndex = 0;
        ReferenceValue = 0;
        OnPropertyChanged(nameof(ReferenceNote));
    }

    [ObservableProperty] private string _formula = "";

    private static readonly HashSet<string> Elements = new((
        "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr " +
        "Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W " +
        "Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu").Split(' '));

    /// <summary>Huellas que añade el usuario (el HuellasUsuario.txt del original).</summary>
    public static string UserFingerprints =>
        System.IO.Path.Combine(Environment.GetFolderPath(Environment.SpecialFolder.LocalApplicationData), "Moss", "HuellasUsuario.txt");

    /// <summary>
    /// Campos comunes de <c>analyze</c>, <c>refine</c> y <c>compare</c> (docs/protocolo.md). Lanza
    /// <see cref="ArgumentException"/> con un mensaje para el usuario si falta un dato.
    /// </summary>
    private JsonObject BaseRequest(string command)
    {
        if (File == null) throw new ArgumentException("Cargue primero un espectro (Archivo → Cargar espectro experimental…).");
        var req = new JsonObject
        {
            ["command"] = command,
            ["isotope"] = Isotope,
            ["spectrum"] = new JsonObject { ["file"] = File.Path },
        };
        var options = new JsonObject();
        if (PerChannel)
        {
            if (IsAlphaFe)
            {
                if (AlphaFeFile == null) throw new ArgumentException("Elija el espectro de α-Fe.");
                req["calibration"] = new JsonObject { ["type"] = "alpha_fe", ["file"] = AlphaFeFile };
            }
            else if (IsRecoil)
            {
                if (RecoilFile == null) throw new ArgumentException("Elija el archivo .cal de Recoil.");
                req["calibration"] = new JsonObject { ["type"] = "recoil", ["file"] = RecoilFile };
            }
            else
            {
                // Con la velocidad máxima desconocida se toma 10 mm/s como nominal: la real, entre 1 y 16 mm/s
                bool unknown = double.IsNaN(ScaleMargins[ScaleIndex]);
                double vmax = unknown ? 10.0 : (double)(Vmax ?? 0);
                if (!(vmax > 0)) throw new ArgumentException("La velocidad máxima debe ser positiva.");
                req["calibration"] = new JsonObject
                {
                    ["type"] = "vmax", ["vmax"] = vmax,
                    ["peak"] = PeakFree || Peak == null ? null : (double)Peak.Value,
                };
                AddScale(options, 0.1, 1.6);
            }
        }
        else AddScale(options, 0.2, 5.0);

        if (!ReferenceByCalibration)
            options["is_reference"] = ReferenceFree ? null : (double)(ReferenceValue ?? 0);

        string formula = Formula.Trim();
        if (formula.Length > 0)
        {
            var symbols = Regex.Matches(formula, "[A-Z][a-z]?").Select(m => m.Value).ToList();
            var unknown = symbols.Where(s => !Elements.Contains(s)).Distinct().OrderBy(s => s).ToList();
            if (symbols.Count == 0 || unknown.Count > 0)
                throw new ArgumentException("Fórmula química: no se reconocen los elementos" +
                    (unknown.Count > 0 ? " " + string.Join(", ", unknown) : "") +
                    ". Escriba los símbolos con mayúscula inicial (Fe, O, C...).");
            options["formula"] = formula;
        }
        req["options"] = options;

        var fp = new JsonObject { ["library"] = true };
        if (System.IO.File.Exists(UserFingerprints)) fp["files"] = new JsonArray(UserFingerprints);
        req["fingerprints"] = fp;
        return req;
    }

    private void AddScale(JsonObject options, double unknownMin, double unknownMax)
    {
        double m = ScaleMargins[Math.Clamp(ScaleIndex, 0, ScaleMargins.Length - 1)];
        if (m == 0) return;
        options["scale"] = double.IsNaN(m) ? new JsonArray(unknownMin, unknownMax) : new JsonArray(1 - m, 1 + m);
    }

    // ───── Ejecución ─────
    [ObservableProperty] private bool _isBusy;
    [ObservableProperty] private string _busyText = "";
    [ObservableProperty] private string _message = "";

    private async Task<JsonNode?> Run(string text, Func<JsonObject> build)
    {
        if (_engine == null) { Message = "El motor no está cargado."; return null; }
        JsonObject req;
        try { req = build(); }
        catch (ArgumentException ex) { Message = ex.Message; return null; }
        IsBusy = true;
        BusyText = text;
        Message = "";
        var sw = System.Diagnostics.Stopwatch.StartNew();
        try
        {
            var r = await _engine.RequestAsync(req);
            _status($"{text.TrimEnd('.', '…')}: {sw.ElapsedMilliseconds} ms");
            return r;
        }
        catch (Exception ex)
        {
            Message = (ex is MossException ? "" : "Error: ") + ex.GetBaseException().Message;
            _status(Message);
            return null;
        }
        finally { IsBusy = false; BusyText = ""; }
    }

    private JsonNode? _analysis;
    private JsonNode? _refinement;
    private JsonNode? _comparison;

    [RelayCommand]
    private async Task Analyze()
    {
        var r = await Run("Calibrando…", () => BaseRequest("analyze"));
        if (r == null) return;
        Editor.Close();
        _analysis = r;
        _refinement = null;
        _comparison = null;
        ShowAnalysis();
    }

    [RelayCommand]
    private async Task Refine()
    {
        if (_analysis == null) return;
        int model = ModelIndex + 1;
        int hyp = SelectedHypothesis() is null ? 0 : CandidateIndex + 1;
        var r = await Run("Refinando con el modelo completo…", () =>
        {
            var req = BaseRequest("refine");
            req["analysis"] = _analysis.DeepClone();
            req["model"] = model;
            req["hypothesis"] = hyp;
            return req;
        });
        if (r == null) return;
        Editor.Close();
        _comparison = null;
        Comparisons.Clear();
        ShowRefinement(r);
    }

    // ───── Editor de componentes ─────
    public EditorViewModel Editor { get; }

    /// <summary>
    /// Abre el editor con el candidato elegido refinado con el modelo completo (<c>session_load</c>,
    /// el «cargar» del original): cada componente se puede mover a mano, ajustar, ligar a otra, y
    /// se pueden añadir componentes que no estaban en el ajuste.
    /// </summary>
    [RelayCommand]
    private async Task Edit()
    {
        if (_analysis == null || IsBusy) return;
        JsonObject req;
        try
        {
            req = BaseRequest("session_load");
            req["analysis"] = _analysis.DeepClone();
            req["model"] = ModelIndex + 1;
            req["hypothesis"] = SelectedHypothesis() is null ? 0 : CandidateIndex + 1;
        }
        catch (ArgumentException ex) { Message = ex.Message; return; }
        IsBusy = true;
        BusyText = "Refinando el candidato y abriendo el editor…";
        Message = "";
        var sw = System.Diagnostics.Stopwatch.StartNew();
        try
        {
            var r = await Editor.Open(req);
            if (r == null) { Message = Editor.StatusText; return; }
            _status($"Editor de componentes abierto: {sw.ElapsedMilliseconds} ms");
            _comparison = null;
            Comparisons.Clear();
            OnPropertyChanged(nameof(HasComparison));
            if (r["refinement"] is JsonObject refinement) ShowRefinement(refinement);
        }
        finally { IsBusy = false; BusyText = ""; }
    }

    [RelayCommand]
    private void CloseEditor() => Editor.Close();

    [RelayCommand]
    private async Task Compare()
    {
        if (_analysis == null) return;
        int model = ModelIndex + 1;
        var r = await Run("Comparando candidatos con el modelo completo…", () =>
        {
            var req = BaseRequest("compare");
            req["analysis"] = _analysis.DeepClone();
            req["model"] = model;
            req["candidates"] = CompareCandidates;
            return req;
        });
        if (r == null) return;
        Editor.Close();
        _comparison = r;
        Comparisons.Clear();
        var cands = r["candidates"]?.AsArray() ?? new JsonArray();
        for (int i = 0; i < cands.Count; i++)
        {
            var c = cands[i]!;
            double? dBic = c["bic_delta"] is JsonValue v && v.TryGetValue<double>(out var d) ? d : null;
            Comparisons.Add(new ComparisonRow(i + 1, string.Join(" + ", Strings(c["materials"])),
                Fmt(100 * Num(c["probability"]), "0") + " %",
                dBic is { } db ? Fmt(db, "0.0") : "(explica menos)",
                Fmt(Num(c["chi2_reduced"]), "0.000"), Fmt(Num(c["chi2_fingerprint"]), "0.0"),
                $"{(int)Num(c["explained"])} comp."));
        }
        var failures = r["failures"]?.AsArray().Select(f => f?.ToString() ?? "").Where(s => s.Length > 0).ToList() ?? new();
        ComparisonNote = "Cada candidato refinado con el modelo completo. Primero los que explican más componentes; entre ellos, " +
                         "el BIC del ajuste completo (χ² de los datos, distancia a las huellas y número de parámetros). " +
                         "Probabilidad relativa: exp(−ΔBIC/2), normalizada." +
                         (failures.Count > 0 ? "\nNo se pudieron refinar: " + string.Join("; ", failures) : "");
        OnPropertyChanged(nameof(HasComparison));
        if (cands.Count > 0) { ComparisonIndex = -1; ComparisonIndex = 0; }
    }

    // ───── Libertad total: componentes propias ─────
    public ObservableCollection<IdentificationRow> Identifications { get; } = new();
    [ObservableProperty] private string _identificationTitle = "";
    [ObservableProperty] private string _identificationText = "";
    [ObservableProperty] private IBrush _identificationColor = Brushes.White;
    public bool HasIdentification => IdentificationTitle.Length > 0;
    public bool HasIdentificationRows => Identifications.Count > 0;
    public bool CanIdentify => Editor.IsOpen && Editor.IsFreeMode && Editor.HasComponents && !IsBusy;
    public bool CanSaveFit => Editor.IsOpen;
    partial void OnIdentificationTitleChanged(string value)
    {
        OnPropertyChanged(nameof(HasIdentification));
        OnPropertyChanged(nameof(HasIdentificationRows));
    }
    partial void OnIsBusyChanged(bool value)
    {
        OnPropertyChanged(nameof(CanIdentify));
        OnPropertyChanged(nameof(CanSaveFingerprint));
    }

    /// <summary>Desplazamiento δ que se sumó a las velocidades de la propuesta (NaN: la referencia es libre).</summary>
    private double _freeShift = double.NaN;

    private void ClearIdentification()
    {
        Identifications.Clear();
        IdentificationTitle = IdentificationText = "";
    }

    /// <summary>
    /// «Proponer»: el espectro calibrado (orden <c>prepare</c>) en una sesión del editor sin ninguna
    /// componente. El usuario añade las que quiera, las mueve y ajusta; no hace falta calibrar
    /// (descomponer) antes. Con la referencia del IS conocida, las velocidades se desplazan para que
    /// los IS salgan respecto a ella.
    /// </summary>
    [RelayCommand]
    private async Task Propose()
    {
        if (IsBusy) return;
        var prepared = await Run("Preparando el espectro para la propuesta…", () => BaseRequest("prepare"));
        if (prepared == null) return;
        var v = Arr(prepared["velocity"]);
        double shift = ReferenceByCalibration ? 0.0 : ReferenceFree ? double.NaN : (double)(ReferenceValue ?? 0);
        _freeShift = shift;
        var velocity = v.Select(x => x + (double.IsNaN(shift) ? 0 : shift)).ToArray();
        var open = new JsonObject
        {
            ["command"] = "session_open",
            ["model"] = new JsonObject
            {
                ["isotope"] = Isotope,
                ["velocity"] = JsonSerializer.SerializeToNode(velocity),
                ["layers"] = new JsonArray(),
            },
            ["data"] = new JsonObject { ["counts"] = prepared["counts"]!.DeepClone(), ["sigma"] = prepared["sigma"]!.DeepClone() },
        };
        IsBusy = true;
        BusyText = "Abriendo la propuesta…";
        try
        {
            if (!await Editor.OpenFree(open, 295)) { Message = Editor.StatusText; return; }
            _refinement = null;
            _comparison = null;
            Comparisons.Clear();
            OnPropertyChanged(nameof(HasRefinement));
            OnPropertyChanged(nameof(HasComparison));
            ClearIdentification();
            bool scaleExact = !PerChannel ? ScaleIndex == 0 : !IsVmax || ScaleIndex == 0;
            _status($"Propuesta abierta: {v.Length} puntos" +
                    (scaleExact ? "" : " · escala de velocidad no exacta: IS, QS y B en unidades medidas") +
                    (double.IsNaN(shift) ? " · referencia del IS libre: IS sin desplazar" : ""));
        }
        finally { IsBusy = false; BusyText = ""; }
    }

    /// <summary>
    /// «Identificar»: compara las componentes propuestas con las huellas de la biblioteca (orden
    /// <c>identify</c>), con la misma prueba χ² que «Calibrar». Usa los errores del último
    /// «Ajustar libres»; sin ajuste, unos mínimos (0.02 mm/s en IS, 0.03 en QS, 0.3 T en B).
    /// </summary>
    [RelayCommand]
    private async Task Identify()
    {
        if (!CanIdentify) return;
        var components = Editor.IdentifyComponents();
        var r = await Run("Buscando materiales para las componentes propuestas…", () =>
        {
            var req = BaseRequest("identify");
            req.Remove("spectrum");
            req.Remove("calibration");
            // Las velocidades de la propuesta ya llevan la referencia: los IS están respecto a ella
            if (!double.IsNaN(_freeShift)) req["options"]!["is_reference"] = 0.0;
            req["components"] = components;
            return req;
        });
        if (r == null) return;
        Identifications.Clear();
        var hs = r["hypotheses"]?.AsArray() ?? new JsonArray();
        for (int h = 0; h < hs.Count; h++)
        {
            var hyp = hs[h]!;
            double p = Num(hyp["probability"]);
            var assign = (hyp["assignment"]?.AsArray() ?? new JsonArray())
                .Select(a => $"{(int)Num(a!["component"]) + 1} → {a["material"]} (sitio {(int)Num(a["site"])}, {Fmt(100 * Num(a["probability"]), "0")} %)");
            string extra = "";
            if (r["options"] == null)
            {
                double k = Num(hyp["scale"]?["value"]), d = Num(hyp["reference"]?["value"]);
                if (!double.IsNaN(k) && Math.Abs(k - 1) > 1e-6) extra += string.Create(Inv, $" · k {k:0.0000}");
                if (!double.IsNaN(d) && Math.Abs(d) > 1e-6) extra += string.Create(Inv, $" · δ {d:+0.000;-0.000}");
            }
            Identifications.Add(new IdentificationRow(h + 1, string.Join(" + ", Strings(hyp["materials"])),
                double.IsNaN(p) ? "—" : Fmt(100 * p, "0") + " %", hyp["confidence"]?.ToString() ?? "",
                string.Join(" · ", assign) + extra));
        }
        string verdict = r["verdict"]?.ToString() ?? "no";
        int n = components.Count;
        int discarded = (int)Num(r["discarded_formula"]);
        (IdentificationTitle, IdentificationColor) = verdict switch
        {
            "si" => ("✔ Las componentes propuestas corresponden a: " + Identifications[0].Materials,
                     (IBrush)new SolidColorBrush(Color.FromRgb(0x3D, 0xD6, 0x8C))),
            "parcial" => ("◐ Coincidencia parcial: " + Identifications[0].Materials + " (alguna componente queda sin explicar)",
                          new SolidColorBrush(Color.FromRgb(0xFF, 0xB0, 0x3B))),
            "indeterminado" => ($"? Compatible con {Identifications[0].Materials}, pero sin datos para confirmarlo",
                                new SolidColorBrush(Color.FromRgb(0x9A, 0x9A, 0xA4))),
            _ => ($"✘ Ninguno de los {(int)Num(r["materials"])} materiales de {r["isotope"]} de la biblioteca encaja" +
                  (discarded > 0 ? $" ({discarded} descartados por la fórmula)" : ""),
                  new SolidColorBrush(Color.FromRgb(0xFF, 0x5C, 0x5C))),
        };
        var fr = r["fractions"]?.AsArray() ?? new JsonArray();
        IdentificationText = $"{n} componente(s) propuestas; áreas " +
            string.Join(", ", fr.Select((f, i) => $"{i + 1}: {Fmt(100 * Num(f!["value"]), "0.0")} %")) +
            ". Prueba χ² con las huellas (IS, QS/2ε, B y razón de áreas), como «Calibrar»; " +
            (Editor.FitText.StartsWith("Ajustado") ? "errores del último ajuste." : "sin ajuste: errores mínimos supuestos (ajuste los libres para afinarla).");
    }

    // ───── Residuos ─────
    private static readonly Color ResidualColor = Color.FromRgb(0x4C, 0xA3, 0xFF);
    private static readonly Color GuideColor = Color.FromRgb(0x8A, 0x8A, 0x92);

    /// <summary>
    /// Residuos (N − ajuste)/σ del ajuste que se ve: el del editor o la propuesta (en tiempo real),
    /// el del refinamiento o el de la descomposición. Con ±2σ como guía: un buen ajuste deja ~95 %
    /// de los puntos dentro, sin tramos de un mismo signo.
    /// </summary>
    public (PlotSeries[] Series, string Title) CurrentResiduals()
    {
        double[]? v = null, r = null;
        double chi2 = double.NaN;
        string what = "";
        if (Editor.IsOpen && Editor.Residuals() is { } e)
        {
            (v, r, chi2) = e;
            what = Editor.IsFreeMode ? "de la propuesta" : "del editor";
        }
        else if (_refinement is { } rf && rf["fit"] is JsonObject fit && fit["residuals"] is JsonArray res)
        {
            v = Arr(fit["velocity"]);
            r = Arr(res);
            chi2 = Num(rf["chi2_reduced"]);
            what = "del refinamiento";
        }
        else if (_analysis != null && SelectedModel() is { } m)
        {
            var (k, _) = ScaleAndReference(SelectedHypothesis());
            if (double.IsNaN(k)) k = 1;
            var vm = Arr(_analysis["prepared"]!["velocity"]);
            var y = Arr(_analysis["prepared"]!["counts"]);
            var sg = Arr(_analysis["prepared"]!["sigma"]);
            var fitN = Arr(m["curves"]!["fit"]);
            double b0 = Num(m["baseline"]?["value"]), s0 = Num(m["slope"]?["value"]);
            if (double.IsNaN(s0)) s0 = 0;
            if (vm.Length == y.Length && y.Length == fitN.Length && sg.Length == y.Length && b0 > 0)
            {
                v = vm.Select(x => k * x).ToArray();
                r = new double[y.Length];
                for (int i = 0; i < y.Length; i++)
                    r[i] = sg[i] > 0 ? (y[i] - fitN[i] * b0 * (1 + s0 * vm[i])) / sg[i] : 0;
                chi2 = Num(m["chi2_reduced"]);
                what = "de la descomposición";
            }
        }
        if (v == null || r == null || v.Length == 0) return (Array.Empty<PlotSeries>(), "Residuos");
        double lo = v.Min(), hi = v.Max();
        int inside = r.Count(x => Math.Abs(x) <= 2);
        var list = new List<PlotSeries>
        {
            new("Residuo", v, r, ResidualColor, Thickness: 1.4, Points: true),
            new("", new[] { lo, hi }, new[] { 0.0, 0.0 }, GuideColor, Thickness: 1),
            new("±2σ", new[] { lo, hi }, new[] { 2.0, 2.0 }, GuideColor, Dashed: true, Thickness: 1),
            new("", new[] { lo, hi }, new[] { -2.0, -2.0 }, GuideColor, Dashed: true, Thickness: 1),
        };
        string title = string.Create(Inv, $"Residuos (N − ajuste)/σ {what} · χ² reducido {chi2:0.000} · {100.0 * inside / r.Length:0} % dentro de ±2σ");
        return (list.ToArray(), title);
    }

    // ───── Resultado del análisis ─────
    public ObservableCollection<string> Models { get; } = new();
    public ObservableCollection<CandidateRow> Candidates { get; } = new();
    public ObservableCollection<ComponentRow> Components { get; } = new();
    [ObservableProperty] private int _modelIndex = -1;
    [ObservableProperty] private int _candidateIndex = -1;
    [ObservableProperty] private string _verdict = "";
    [ObservableProperty] private IBrush _verdictColor = Brushes.White;
    [ObservableProperty] private string _detail = "";
    [ObservableProperty] private string _candidatesTitle = "";
    [ObservableProperty] private bool _canRefine;
    [ObservableProperty] private bool _canCompare;
    [ObservableProperty] private bool _canAddToLibrary;
    [ObservableProperty] private string _refineTip = "";
    [ObservableProperty] private string _addTip = "";

    public bool HasAnalysis => _analysis != null;
    public bool HasCandidates => Candidates.Count > 0;
    public bool HasAlternatives => Models.Count > 1;

    private void ClearResults()
    {
        Models.Clear();
        Candidates.Clear();
        Components.Clear();
        Phases.Clear();
        Comparisons.Clear();
        Verdict = Detail = CandidatesTitle = RefinementSummary = ReferenceUsed = "";
        CanRefine = CanCompare = CanAddToLibrary = false;
        OnPropertyChanged(nameof(HasAnalysis));
        OnPropertyChanged(nameof(HasAlternatives));
        OnPropertyChanged(nameof(HasRefinement));
        OnPropertyChanged(nameof(HasComparison));
    }

    private void ShowAnalysis()
    {
        ClearResults();
        var models = _analysis!["models"]!.AsArray();
        for (int k = 0; k < models.Count; k++)
        {
            var m = models[k]!;
            int n = m["components"]!.AsArray().Count;
            Models.Add(k == 0 ? $"La mejor ({n} comp.)"
                : string.Create(Inv, $"Alternativa {k} ({n} comp., ΔBIC {Num(m["bic_delta"]):0.0})"));
        }
        OnPropertyChanged(nameof(HasAnalysis));
        OnPropertyChanged(nameof(HasAlternatives));
        ModelIndex = -1;
        ModelIndex = 0;
    }

    private JsonNode? SelectedModel() =>
        _analysis?["models"] is JsonArray ms && ModelIndex >= 0 && ModelIndex < ms.Count ? ms[ModelIndex] : null;

    private JsonNode? SelectedHypothesis()
    {
        var hs = SelectedModel()?["hypotheses"]?.AsArray();
        if (hs == null || hs.Count == 0) return null;
        return hs[CandidateIndex < 0 || CandidateIndex >= hs.Count ? 0 : CandidateIndex];
    }

    partial void OnModelIndexChanged(int value)
    {
        var m = SelectedModel();
        if (m == null) return;
        Candidates.Clear();
        var hs = m["hypotheses"]!.AsArray();
        var opt = _analysis!["options"]!;
        bool scaleKnown = ScaleKnown, refKnown = opt["is_reference"] != null, tempKnown = opt["temperature"] != null;
        for (int h = 0; h < hs.Count; h++)
        {
            var hyp = hs[h]!;
            double p = Num(hyp["probability"]);
            Candidates.Add(new CandidateRow(h + 1, string.Join(" + ", Strings(hyp["materials"])),
                double.IsNaN(p) ? "—" : Fmt(100 * p, "0") + " %",
                ((int)Num(hyp["dof"])).ToString(Inv),
                scaleKnown ? "conocida" : WithError(hyp["scale"], 4),
                refKnown ? "conocida" : WithError(hyp["reference"], 3),
                tempKnown ? "conocida" : Fmt(Num(hyp["temperature"]), "0"),
                hyp["confidence"]?.ToString() ?? ""));
        }
        OnPropertyChanged(nameof(HasCandidates));
        CandidatesTitle = hs.Count == 0 ? "Candidatos: ninguno de la biblioteca encaja"
            : "Candidatos (elija uno para ver su asignación)";
        CandidateIndex = -1;
        CandidateIndex = hs.Count > 0 ? 0 : -1;
        if (hs.Count == 0) ShowHypothesis();
    }

    partial void OnCandidateIndexChanged(int value)
    {
        if (value >= 0 || Candidates.Count == 0) ShowHypothesis();
    }

    private bool ScaleKnown => _analysis?["options"]?["scale"] is JsonArray s && s.Count == 2 && Num(s[0]) == Num(s[1]);

    private double KnownReference =>
        _analysis?["options"]?["is_reference"] is JsonValue v && v.TryGetValue<double>(out var d) ? d : double.NaN;

    /// <summary>Escala k y referencia δ con las que mostrar los valores: los del candidato o los conocidos.</summary>
    private (double K, double Delta) ScaleAndReference(JsonNode? hyp) =>
        (hyp != null ? Num(hyp["scale"]?["value"]) : ScaleKnown ? 1.0 : double.NaN,
         hyp != null ? Num(hyp["reference"]?["value"]) : KnownReference);

    private void ShowHypothesis()
    {
        var m = SelectedModel();
        if (m == null) return;
        Editor.Close();
        _refinement = null;
        Phases.Clear();
        RefinementSummary = "";
        OnPropertyChanged(nameof(HasRefinement));

        var hyp = SelectedHypothesis();
        var (k, delta) = ScaleAndReference(hyp);
        double kk = double.IsNaN(k) ? 1.0 : k, dd = double.IsNaN(delta) ? 0.0 : delta;

        double known = KnownReference;
        ReferenceUsed = !double.IsNaN(known) ? string.Create(Inv, $"Usada: δ = {known:+0.000;-0.000} mm/s.")
            : hyp != null ? $"Libre: el candidato elegido la ajusta a δ = {WithError(hyp["reference"], 3)} mm/s."
            : "Libre: ningún candidato la fijó.";

        var assign = new Dictionary<int, JsonNode>();
        if (hyp?["assignment"] is JsonArray asg)
            foreach (var a in asg) assign[(int)Num(a!["component"])] = a;

        Components.Clear();
        var comps = m["components"]!.AsArray();
        int unidentified = 0;
        for (int i = 0; i < comps.Count; i++)
        {
            var c = comps[i]!;
            string type = c["type"]!.ToString();
            string material;
            string prob = "";
            if (assign.TryGetValue(i, out var a))
            {
                string name = a["material"]!.ToString();
                int sites = assign.Values.Count(o => o["material"]!.ToString() == name);
                material = name + (sites > 1 ? $" (sitio {(int)Num(a["site"])})" : "");
                prob = Fmt(100 * Num(a["probability"]), "0") + " %";
            }
            else { unidentified++; material = "— sin identificar —"; }
            Components.Add(new ComponentRow(
                new SolidColorBrush(Palette[i % Palette.Length]), Describe(type, c, kk),
                Scaled(c["isomer"], kk, dd, 3), Scaled(c["quadrupole"], kk, 0, 3), Scaled(c["magnetic_field"], kk, 0, 2),
                Scaled(c["width"], kk, 0, 3),
                c["fraction"] is { } f ? $"{Fmt(100 * Num(f["value"]), "0.0")} ± {Fmt(100 * Num(f["error"]), "0.0")}" : "",
                material, prob));
        }

        string mats = hyp == null ? "" : string.Join(", ", Strings(hyp["materials"]));
        string verdict = hyp?["verdict"]?.ToString() ?? "no";
        string conf = hyp == null ? "" : $" (confianza {hyp["confidence"]})";
        switch (verdict)
        {
            case "si":
                VerdictColor = new SolidColorBrush(Color.FromRgb(0x3D, 0xD6, 0x8C));
                Verdict = hyp!["confidence"]?.ToString() == "alta"
                    ? "✔ Se puede simular con la biblioteca: " + mats : "✔ Compatible con: " + mats + conf;
                break;
            case "parcial":
                VerdictColor = new SolidColorBrush(Color.FromRgb(0xFF, 0xB0, 0x3B));
                Verdict = $"◐ Coincidencia parcial: {mats} y {unidentified} componente(s) sin identificar{conf}";
                break;
            case "indeterminado":
                VerdictColor = new SolidColorBrush(Color.FromRgb(0x9A, 0x9A, 0xA4));
                Verdict = $"? Compatible con {mats}, pero sin datos para confirmarlo (lo que se ajustó consume toda la información del espectro)";
                break;
            default:
                VerdictColor = new SolidColorBrush(Color.FromRgb(0xFF, 0x5C, 0x5C));
                int discarded = (int)Num(_analysis!["discarded_formula"]);
                Verdict = $"✘ No coincide con ninguno de los {(int)Num(_analysis!["materials"])} materiales de {_analysis!["isotope"]} de la biblioteca" +
                          (discarded > 0 ? $" ({discarded} descartados por la fórmula)" : "");
                break;
        }

        var lines = DetailLines(m, hyp);
        if (double.IsNaN(k))
            lines.Insert(0, "⚠ Escala de velocidad desconocida y sin candidatos que la fijen: IS, QS, B y Γ están en unidades medidas, no en mm/s ni T.");
        Detail = string.Join("\n", lines);

        string? reason = NoScaleReason(hyp);
        CanAddToLibrary = unidentified > 0 && reason == null;
        CanRefine = reason == null && comps.Count > 0;
        CanCompare = m["hypotheses"]!.AsArray().Count > 1;
        RefineTip = reason != null ? "No disponible: " + reason
            : $"Ajusta {(hyp != null ? "el candidato elegido" : "los componentes")} con el modelo completo (saturación, forma real de las líneas) y da la fracción del elemento resonante en cada fase";
        AddTip = reason != null ? "No disponible: " + reason
            : "Guarda los componentes sin identificar como un material nuevo de la biblioteca";
        PlotChanged?.Invoke();
    }

    private List<string> DetailLines(JsonNode m, JsonNode? hyp)
    {
        var a = _analysis!;
        var lines = new List<string>
        {
            string.Create(Inv, $"{m["components"]!.AsArray().Count} componente(s), χ² reducido {Num(m["chi2_reduced"]):0.00}, velocidad medida de {Num(a["velocity_min"]):0.00} a {Num(a["velocity_max"]):0.00}."),
            "Calibración: " + CalibrationText(a["calibration"]) + ".",
        };
        if (Formula.Trim().Length > 0)
            lines.Add($"Fórmula de la muestra: {Formula.Trim()} ({(int)Num(a["discarded_formula"])} material(es) descartado(s)).");

        // Varios candidatos casi igual de probables: los datos no permiten elegir
        var hs = m["hypotheses"]!.AsArray();
        if (hs.Count > 1)
        {
            double p0 = Num(hs[0]!["probability"]), p1 = Num(hs[1]!["probability"]);
            if (!double.IsNaN(p0) && !double.IsNaN(p1) && hs[1]!["assignment"]!.AsArray().Count == hs[0]!["assignment"]!.AsArray().Count
                && p1 >= 0.5 * p0)
                lines.Add("⚠ Varios candidatos son casi igual de probables: los datos conocidos no permiten elegir entre ellos.");
        }

        // Campo a partir del cual las líneas exteriores del sextete quedan fuera del intervalo
        double k = hyp != null ? Num(hyp["scale"]?["value"]) : 1.0;
        double vmax = k * Math.Min(-Num(a["velocity_min"]), Num(a["velocity_max"]));
        double outer = Num(a["outer_line"]);
        if (outer > 0 && (ScaleKnown || hyp != null) && vmax / outer < 55)
            lines.Add(string.Create(Inv, $"Sextetes con B > {vmax / outer:0} T: líneas exteriores fuera del intervalo (IS y 2ε menos precisos)."));
        foreach (var w in a["warnings"]?.AsArray() ?? new JsonArray()) lines.Add("⚠ " + w);
        return lines;
    }

    private string CalibrationText(JsonNode? cal)
    {
        string method = cal?["method"]?.ToString() ?? "";
        switch (method)
        {
            case "alpha_fe":
            {
                string t = "espectro de α-Fe" + (AlphaFeFile != null ? $" ({System.IO.Path.GetFileName(AlphaFeFile)})" : "");
                var quad = cal!["quadratic"]?.AsArray().Select(q => q?.GetValue<bool>() == true).ToArray() ?? Array.Empty<bool>();
                var dev = cal["deviation"]?.AsArray().Select(Num).ToArray() ?? Array.Empty<double>();
                var width = cal["width"]?.AsArray().Select(Num).ToArray() ?? Array.Empty<double>();
                if (quad.Any(q => q) && dev.Length > 0) t += string.Create(Inv, $", no linealidad corregida ≤ {dev.Max():0.000} mm/s");
                if (width.Length > 0) t += string.Create(Inv, $", Γ del α-Fe {width.Average():0.000} mm/s");
                return t;
            }
            case "recoil":
                return "archivo .cal de Recoil" + (RecoilFile != null ? $" ({System.IO.Path.GetFileName(RecoilFile)})" : "");
            case "vmax":
            {
                string t = string.Create(Inv, $"velocidad máxima {(double.IsNaN(ScaleMargins[ScaleIndex]) ? 10 : (double)(Vmax ?? 0)):0.###} mm/s ({ScaleOptions[ScaleIndex]})");
                if (cal!["peak"] is { } p)
                    t += string.Create(Inv, $", plegado en el canal {Num(p):0.#}") + (cal["peak_free"]?.GetValue<bool>() == true ? " (ajustado)" : "");
                return t;
            }
            default:
                return $"velocidades del archivo ({ScaleOptions[ScaleIndex]})";
        }
    }

    /// <summary>
    /// Por qué no se puede guardar una huella o refinar con el candidato elegido (null si se puede):
    /// la escala o la referencia no se conocen y ningún material de la biblioteca las fijó.
    /// </summary>
    private string? NoScaleReason(JsonNode? hyp)
    {
        bool fixedByHyp = hyp != null && Num(hyp["dof"]) > 0;
        if (!ScaleKnown && !fixedByHyp)
            return "la escala de velocidad no se conoce y ningún material de la biblioteca permitió fijarla. Calibre el espectro (α-Fe o .cal) o indique la velocidad máxima exacta.";
        if (double.IsNaN(KnownReference) && !fixedByHyp)
            return "la referencia del IS no se conoce y ningún material de la biblioteca permitió fijarla. Indique la fuente o la referencia.";
        return null;
    }

    private static string Describe(string type, JsonNode c, double k) => type switch
    {
        "singlet" => "singlete",
        "doublet" => "doblete",
        "sextet" => "sextete",
        "doublet_dist" => string.Create(Inv, $"doblete (σQS {k * Num(c["sigma_quadrupole"]?["value"]):0.00})"),
        "sextet_dist" => string.Create(Inv, $"sextete (σB {k * Num(c["sigma_field"]?["value"]):0.0} T)"),
        _ => type,
    };

    // ───── Refinamiento y comparación ─────
    public ObservableCollection<PhaseRow> Phases { get; } = new();
    public ObservableCollection<ComparisonRow> Comparisons { get; } = new();
    [ObservableProperty] private string _refinementSummary = "";
    [ObservableProperty] private string _comparisonNote = "";
    [ObservableProperty] private int _comparisonIndex = -1;
    public bool HasRefinement => _refinement != null;
    public bool HasComparison => _comparison != null && Comparisons.Count > 0;

    partial void OnComparisonIndexChanged(int value)
    {
        if (_comparison?["candidates"] is JsonArray cs && value >= 0 && value < cs.Count) ShowRefinement(cs[value]!);
    }

    private void ShowRefinement(JsonNode r)
    {
        _refinement = r;
        Phases.Clear();
        var phases = r["phases"]?.AsArray() ?? new JsonArray();
        for (int i = 0; i < phases.Count; i++)
        {
            var p = phases[i]!;
            var sites = new List<string>();
            foreach (var s in p["sites"]?.AsArray() ?? new JsonArray())
            {
                string t = s!["type"]?.ToString() ?? "";
                var parts = new List<string> { $"IS {WithError(s["isomer"], 3)}" };
                if (s["quadrupole"] != null && t != "singlet") parts.Add($"{(t.StartsWith("sextet") ? "2ε" : "QS")} {WithError(s["quadrupole"], 3)}");
                if (s["magnetic_field"] != null && t.StartsWith("sextet")) parts.Add($"B {WithError(s["magnetic_field"], 2)} T");
                if (s["broadening"] != null) parts.Add($"Γ/Γ₀ {WithError(s["broadening"], 2)}");
                sites.Add(string.Join(" · ", parts));
            }
            bool reliable = p["reliable"]?.GetValue<bool>() == true;
            Phases.Add(new PhaseRow(new SolidColorBrush(Palette[i % Palette.Length]),
                p["name"]?.ToString() ?? "", p["moss_material"]?.ToString() ?? "",
                $"{Fmt(100 * Num(p["fraction"]?["value"]), "0.0")} ± {Fmt(100 * Num(p["fraction"]?["error"]), "0.0")} %" + (reliable ? "" : " (orientativa)"),
                $"{Fmt(Num(p["thickness"]?["value"]), "0")} ± {Fmt(Num(p["thickness"]?["error"]), "0")} nm",
                Fmt(Num(p["lamb_moessbauer"]), "0.000"),
                string.Join("\n", sites)));
        }
        var warnings = r["fit_details"]?["warnings"]?.AsArray().Select(w => "⚠ " + w).ToList() ?? new();
        RefinementSummary =
            string.Create(Inv, $"Refinamiento: {string.Join(" + ", Strings(r["materials"]).DefaultIfEmpty("componentes sin identificar"))}\n") +
            string.Create(Inv, $"χ² reducido {Num(r["chi2_reduced"]):0.000} · χ² con las huellas {Num(r["chi2_fingerprint"]):0.00} · BIC {Num(r["bic"]):0.0} · {(int)Num(r["parameters_count"])} parámetros") +
            (r["converged"]?.GetValue<bool>() == true ? "" : " · NO CONVERGIÓ") + "\n" +
            string.Create(Inv, $"Escala k {Num(r["scale"]):0.0000} · referencia δ {Num(r["reference"]):+0.000;-0.000} mm/s · T {Num(r["temperature"]):0} K") +
            (warnings.Count > 0 ? "\n" + string.Join("\n", warnings) : "") +
            "\nFracción: parte del elemento resonante que hay en cada fase (fiable si la composición del material es la real).";
        OnPropertyChanged(nameof(HasRefinement));
        PlotChanged?.Invoke();
    }

    // ───── Añadir a la biblioteca ─────
    public sealed record NewFingerprint(int Sites, string Description, string SuggestedName, string Formula);

    /// <summary>Lo que se propone guardar (null si no hay componentes sin identificar o falta la escala).</summary>
    public NewFingerprint? PendingFingerprint()
    {
        var m = SelectedModel();
        var hyp = SelectedHypothesis();
        if (m == null || NoScaleReason(hyp) != null) return null;
        var sites = UnidentifiedSites(m, hyp);
        if (sites.Count == 0) return null;
        return new NewFingerprint(sites.Count, string.Join(" | ", sites.Select(s => s.Text)),
            System.IO.Path.GetFileNameWithoutExtension(File!.Path), Formula.Trim());
    }

    private List<(string Text, double Fraction)> UnidentifiedSites(JsonNode m, JsonNode? hyp)
    {
        var (k, delta) = ScaleAndReference(hyp);
        if (double.IsNaN(k)) k = 1;
        if (double.IsNaN(delta)) delta = 0;
        var assigned = new HashSet<int>();
        if (hyp?["assignment"] is JsonArray asg) foreach (var a in asg) assigned.Add((int)Num(a!["component"]));
        var list = new List<(string, double)>();
        var comps = m["components"]!.AsArray();
        for (int i = 0; i < comps.Count; i++)
            if (!assigned.Contains(i)) list.Add((SiteText(comps[i]!, k, delta), Num(comps[i]!["fraction"]?["value"])));
        return list;
    }

    /// <summary>
    /// Un sitio de huella («singlete IS», «doblete IS QS», «sextete IS 2ε B») de una componente como
    /// las de <c>analyze</c> o <c>identify</c>, con la escala k y la referencia δ aplicadas.
    /// </summary>
    private static string SiteText(JsonNode c, double k, double delta)
    {
        // La incertidumbre de una huella nueva no baja de la mínima (la variación entre muestras)
        static double E(JsonNode? n) => Num(n?["error"]) is var e && !double.IsNaN(e) ? e : 0;
        string isS = WithUncertainty(k * Num(c["isomer"]?["value"]) + delta, Math.Max(k * E(c["isomer"]), 0.04), 2);
        string qS = WithUncertainty(k * Num(c["quadrupole"]?["value"]), Math.Max(k * E(c["quadrupole"]), 0.06), 2);
        return c["type"]!.ToString() switch
        {
            "singlet" => "singlete " + isS,
            "doublet" or "doublet_dist" => "doblete " + isS + " " + qS,
            _ => "sextete " + isS + " " + qS + " " +
                 WithUncertainty(k * Num(c["magnetic_field"]?["value"]), Math.Max(k * E(c["magnetic_field"]), 0.6), 1),
        };
    }

    /// <summary>
    /// Escribe una huella en <see cref="UserFingerprints"/> (mismo formato que data/fingerprints.txt)
    /// y devuelve la línea. Con varios sitios, @peso es la fracción de área de cada uno.
    /// </summary>
    private static async Task<string> AppendFingerprint(string name, string isotope, IList<(string Text, double Fraction)> sites,
                                                        string formula, double temperature, double? density)
    {
        var line = new StringBuilder($"{name} = - ; {isotope} ; ");
        double total = sites.Sum(s => double.IsNaN(s.Fraction) ? 0 : s.Fraction);
        for (int i = 0; i < sites.Count; i++)
        {
            if (i > 0) line.Append(" | ");
            line.Append(sites[i].Text);
            if (sites.Count > 1 && total > 0) line.Append(string.Create(Inv, $" @{sites[i].Fraction / total:0.00}"));
        }
        var options = new List<string>();
        if (!double.IsNaN(temperature)) options.Add(string.Create(Inv, $"T={temperature:0.0}"));
        if (density is { } d) options.Add(string.Create(Inv, $"densidad={d:0.000}"));
        if (formula.Length > 0 || options.Count > 0) line.Append(" ; ").Append(formula);
        if (options.Count > 0) line.Append(" ; ").Append(string.Join(" ", options));

        Directory.CreateDirectory(System.IO.Path.GetDirectoryName(UserFingerprints)!);
        if (!System.IO.File.Exists(UserFingerprints))
            await System.IO.File.WriteAllTextAsync(UserFingerprints, "# Huellas añadidas desde Moss (mismo formato que data/fingerprints.txt)\n");
        await System.IO.File.AppendAllTextAsync(UserFingerprints, line + "\n");
        return line.ToString();
    }

    /// <summary>
    /// Añade los componentes sin identificar a <see cref="UserFingerprints"/> (mismo formato que
    /// data/fingerprints.txt) y vuelve a calibrar. Devuelve la línea escrita.
    /// </summary>
    public async Task<string> AddToLibrary(string name, string formula, double? density)
    {
        var m = SelectedModel()!;
        var hyp = SelectedHypothesis();
        // La temperatura de la medida: la conocida o la que fijó el candidato
        var opt = _analysis!["options"]!;
        double temperature = opt["temperature"] != null ? Num(opt["temperature"])
            : hyp != null && Num(hyp["dof"]) > 0 ? Num(hyp["temperature"]) : double.NaN;
        string line = await AppendFingerprint(name, _analysis!["isotope"]!.ToString(), UnidentifiedSites(m, hyp), formula, temperature, density);
        await Analyze();   // ahora debería coincidir
        return line;
    }

    /// <summary>
    /// Lo que «Guardar como huella…» guardaría del editor o de la propuesta: un sitio por componente
    /// (con sus errores del último ajuste) y, en <c>Problem</c>, por qué no se puede si los IS no
    /// están respecto al patrón del isótopo o la escala de velocidad no es exacta.
    /// </summary>
    public sealed record EditorFingerprint(string[] Labels, string[] Sites, double[] Fractions, string? Problem,
                                           string SuggestedName, string Formula, double Temperature);

    public bool CanSaveFingerprint => Editor.IsOpen && Editor.HasComponents && !IsBusy;

    public EditorFingerprint? PendingEditorFingerprint()
    {
        if (!Editor.IsOpen || !Editor.HasComponents || File == null) return null;
        var comps = Editor.IdentifyComponents();
        string? problem = null;
        if (Editor.IsFreeMode)
        {
            // «Editar componentes» parte del refinamiento, con la escala y la referencia ya fijadas;
            // la propuesta, solo si se conocían al abrirla
            bool scaleExact = !PerChannel ? ScaleIndex == 0 : !IsVmax || ScaleIndex == 0;
            if (double.IsNaN(_freeShift))
                problem = "La referencia del IS es libre: los IS de la propuesta no están respecto al patrón del isótopo. Indique la fuente o la referencia y vuelva a «Proponer».";
            else if (!scaleExact)
                problem = "La escala de velocidad no es exacta: IS, QS y B están en unidades medidas. Calibre el espectro (α-Fe o .cal) o indique la velocidad máxima exacta y vuelva a «Proponer».";
        }
        return new EditorFingerprint(Editor.ComponentLabels(), comps.Select(c => SiteText(c!, 1, 0)).ToArray(),
            comps.Select(c => Num(c!["fraction"])).ToArray(), problem,
            System.IO.Path.GetFileNameWithoutExtension(File.Path), Formula.Trim(), Editor.MeasurementTemperature);
    }

    /// <summary>
    /// «Guardar como huella…»: las componentes elegidas del editor como un material nuevo de
    /// <see cref="UserFingerprints"/>. En la propuesta, vuelve a identificar (ahora debería coincidir).
    /// </summary>
    public async Task<string> SaveEditorFingerprint(string name, string formula, double temperature, double? density,
                                                    IReadOnlyList<int> selected)
    {
        var p = PendingEditorFingerprint() ?? throw new InvalidOperationException("No hay componentes abiertas.");
        if (p.Problem != null) throw new InvalidOperationException(p.Problem);
        var sites = selected.Select(i => (p.Sites[i], p.Fractions[i])).ToList();
        if (sites.Count == 0) throw new InvalidOperationException("Elija al menos una componente.");
        string line = await AppendFingerprint(name, Isotope, sites, formula, temperature, density);
        if (CanIdentify) await Identify();
        return line;
    }

    // ───── Gráfica ─────
    private const string Normalized = "Transmisión (normalizada a la línea base)";
    public event Action? PlotChanged;

    /// <summary>Series, título y eje X de la gráfica: los datos, el ajuste del análisis o el del refinamiento.</summary>
    public (PlotSeries[] Series, string Title, string XLabel, string YLabel) CurrentPlot()
    {
        if (File == null) return (Array.Empty<PlotSeries>(), "Verificación de un espectro experimental", "Velocidad (mm/s)", "");
        string name = System.IO.Path.GetFileName(File.Path);
        var list = new List<PlotSeries>();
        if (Editor.IsOpen)
            return (Editor.CurrentPlot(), $"{(Editor.IsFreeMode ? "Libertad total" : "Editor de componentes")}: {name}", "Velocidad (mm/s)", Normalized);
        if (_refinement is { } r && r["fit"] is JsonObject fit)
        {
            double b = Num(r["baseline"]?["counts"]);
            if (!(b > 0)) b = 1;
            var v = Arr(fit["velocity"]);
            list.Add(new PlotSeries("Datos", v, Arr(fit["counts"]).Select(c => c / b).ToArray(), DataColor, Thickness: 1.6, Points: true));
            list.Add(new PlotSeries("Ajuste completo", v, Arr(fit["fit"]).Select(c => c / b).ToArray(), FitColor, Thickness: 2));
            var phases = r["phases"]?.AsArray() ?? new JsonArray();
            for (int i = 0; i < phases.Count; i++)
                list.Add(new PlotSeries(phases[i]!["name"]?.ToString() ?? $"Fase {i + 1}", v, Arr(phases[i]!["curve"]),
                                        Palette[i % Palette.Length], Thickness: 1.4));
            return (list.ToArray(), $"Refinamiento: {name}", "Velocidad (mm/s)", Normalized);
        }
        if (_analysis != null && SelectedModel() is { } m)
        {
            var (k, _) = ScaleAndReference(SelectedHypothesis());
            if (double.IsNaN(k)) k = 1;
            var v = Arr(_analysis["prepared"]!["velocity"]).Select(x => k * x).ToArray();
            var curves = m["curves"]!;
            list.Add(new PlotSeries("Datos", v, Arr(curves["data"]), DataColor, Thickness: 1.6, Points: true));
            list.Add(new PlotSeries("Ajuste", v, Arr(curves["fit"]), FitColor, Thickness: 2));
            var cc = curves["components"]!.AsArray();
            for (int i = 0; i < cc.Count; i++)
                list.Add(new PlotSeries(Components.Count > i ? Components[i].Type : $"Componente {i + 1}", v, Arr(cc[i]),
                                        Palette[i % Palette.Length], Thickness: 1.4));
            bool known = ScaleKnown || SelectedHypothesis() != null;
            return (list.ToArray(), $"Descomposición: {name}", known ? "Velocidad (mm/s)" : "Velocidad medida (escala desconocida)", Normalized);
        }
        list.Add(new PlotSeries("Datos", File.X, File.Y, DataColor, Thickness: 1.6, Points: true));
        return (list.ToArray(), $"Espectro cargado: {name}", File.PerChannel ? "Canal" : "Velocidad (mm/s)", "Cuentas");
    }

    // ───── Utilidades ─────
    private static double Num(JsonNode? n) =>
        n is JsonValue v && v.TryGetValue<double>(out var d) ? d : double.NaN;

    private static double[] Arr(JsonNode? n) => n?.Deserialize<double[]>() ?? Array.Empty<double>();

    private static IEnumerable<string> Strings(JsonNode? n) =>
        n?.AsArray().Select(x => x?.ToString() ?? "") ?? Enumerable.Empty<string>();

    private static string Fmt(double v, string format) => double.IsNaN(v) ? "—" : v.ToString(format, Inv);

    private static string WithError(JsonNode? ve, int decimals)
    {
        double v = Num(ve?["value"]), e = Num(ve?["error"]);
        if (double.IsNaN(v)) return "";
        string f = "0." + new string('0', decimals);
        return double.IsNaN(e) ? v.ToString(f, Inv) : $"{v.ToString(f, Inv)} ± {e.ToString(f, Inv)}";
    }

    /// <summary>Valor real con la escala k y la referencia δ: IS → k·IS + δ; QS, B, Γ → k·valor.</summary>
    private static string Scaled(JsonNode? ve, double k, double delta, int decimals)
    {
        double v = Num(ve?["value"]);
        if (double.IsNaN(v)) return "";
        string f = "0." + new string('0', decimals);
        return $"{(k * v + delta).ToString(f, Inv)} ± {(k * Num(ve!["error"])).ToString(f, Inv)}";
    }

    /// <summary>"0.25(1)": el valor con la incertidumbre en unidades del último decimal (al menos 1).</summary>
    private static string WithUncertainty(double value, double sigma, int decimals)
    {
        long digits = Math.Max(1, (long)Math.Round(sigma * Math.Pow(10, decimals)));
        return value.ToString("F" + decimals, Inv) + $"({digits})";
    }
}
