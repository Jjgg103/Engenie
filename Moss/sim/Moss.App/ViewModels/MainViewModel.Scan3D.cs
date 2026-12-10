using System.Globalization;
using System.Text.Json.Nodes;
using Avalonia.Media;
using CommunityToolkit.Mvvm.ComponentModel;
using CommunityToolkit.Mvvm.Input;
using Moss.App.Controls;
using Moss.App.Simulation;

namespace Moss.App.ViewModels;

/// <summary>
/// Mössbauer 3D: el barrido en temperatura (orden <c>temperature_scan</c>) de la simulación actual.
/// La física térmica es la de los controles físicos: el IS del control es el de 300 K, y el cristal
/// (Debye, espín, temperatura de orden, campo a 0 K, F/AF), el campo externo y la textura van al
/// motor, que calcula f, el IS y el campo a cada temperatura con las mismas fórmulas.
/// </summary>
public sealed partial class MainViewModel
{
    private ScanController? _scanController;
    private string? _lastScanRequest;
    private static readonly Color CurveColor = Color.FromRgb(0x5C, 0xC8, 0xFF);
    private static readonly Color CurveColor2 = Color.FromRgb(0x9A, 0x9A, 0xA4);
    private static readonly Color SliceColor = Color.FromRgb(0xFF, 0x9E, 0x2E);

    public ParameterItem ScanTMin { get; private set; } = null!;
    public ParameterItem ScanTMax { get; private set; } = null!;
    public ParameterItem ScanSteps { get; private set; } = null!;
    public ParameterItem ScanHeight { get; private set; } = null!;
    public ParameterItem[] ScanParameters { get; private set; } = Array.Empty<ParameterItem>();

    public string[] ScanCurveOptions { get; } =
    {
        "Área de absorción", "Profundidad máxima", "Lamb–Mössbauer f", "Campo hiperfino", "Isomer shift",
    };

    [ObservableProperty] private int _scanCurveIndex;
    [ObservableProperty] private bool _showScanSpectra = true;
    [ObservableProperty] private string _scanInfo = "";
    [ObservableProperty] private bool _isScanning;

    partial void OnScanCurveIndexChanged(int value) => PlotChanged?.Invoke();
    partial void OnShowScanSpectraChanged(bool value)
    {
        Moss3DLayer.ShowSpectra = value;
        PlotChanged?.Invoke();
    }

    private void InitScan()
    {
        ScanTMin = new ParameterItem("scan_tmin", "Temperatura mínima", "K", 0, 3000, 4, 1, "0");
        ScanTMax = new ParameterItem("scan_tmax", "Temperatura máxima", "K", 1, 3000, 1100, 1, "0",
            "Por encima de la temperatura de orden el campo hiperfino desaparece");
        ScanSteps = new ParameterItem("scan_steps", "Temperaturas", "", 2, 400, 100, 1, "0",
            "Número de espectros del barrido, con los extremos incluidos");
        ScanHeight = new ParameterItem("scan_height", "Altura", "", 0.2, 2, 0.8, 0.01, "0.00",
            "Altura de la superficie (la absorción máxima) respecto al lado del suelo");
        ScanParameters = new[] { ScanTMin, ScanTMax, ScanSteps, ScanHeight };
        foreach (var p in new[] { ScanTMin, ScanTMax, ScanSteps }) p.Changed += _ => Update3D();
        ScanHeight.Changed += p =>
        {
            Moss3DLayer.HeightScale = p.Value;
            PlotChanged?.Invoke();
        };
        Moss3DLayer.HeightScale = ScanHeight.Value;
        if (_engine == null) return;
        _scanController = new ScanController(_engine);
        _scanController.Computed += OnScanComputed;
        _scanController.Failed += msg =>
        {
            IsScanning = false;
            Moss3DLayer.Message = "Error del motor: " + msg;
            PlotChanged?.Invoke();
        };
    }

    /// <summary>
    /// La petición <c>temperature_scan</c> de los controles actuales, o null si no hay controles
    /// físicos (con los de Nexus no hay física térmica). Es <see cref="BuildRequest"/> con el IS de
    /// 300 K, sin f ni campo propios (los da el bloque <c>thermal</c>) y con la orientación sin campo
    /// externo; el campo externo y su ángulo van fuera, para que el motor decida a cada T si orienta.
    /// </summary>
    public JsonObject? BuildScanRequest()
    {
        if (!IsPhysical) return null;
        // Con el área fijada, el espesor del último espectro (si aún no es de estos controles, null)
        if (ResolveArea(BuildRequest(), useEngine: false) is not { } req) return null;
        var site = req["layers"]![0]!["sites"]![0]!.AsObject();
        var (iso, theta, beta) = Physical.UnorientedTexture();
        site["isomer"] = Isomer.Value;
        site["magnetic_field"] = 0.0;
        site.Remove("lamb_moessbauer");
        site["isotropic"] = iso;
        site["magnetic_theta"] = theta;
        site["quadrupole_beta"] = beta;
        site["thermal"] = Physical.ThermalBlock();
        req["command"] = "temperature_scan";
        req["temperature"] = new JsonObject
        {
            ["min"] = Math.Min(ScanTMin.Value, ScanTMax.Value),
            ["max"] = Math.Max(ScanTMin.Value, ScanTMax.Value),
            ["steps"] = (int)Math.Round(ScanSteps.Value),
        };
        req["reference_temperature"] = Physical.ReferenceTemperatureK;
        req["external_field"] = Physical.ExternalField.Value;
        req["external_theta"] = Physical.FieldAngle.Value;
        return req;
    }

    /// <summary>Con la vista 3D elegida, recalcula el barrido si cambió la petición y mueve el corte.</summary>
    private void Update3D()
    {
        Moss3DLayer.SliceTemperature = IsPhysical ? Physical.Temperature.Value : double.NaN;
        if (!Is3DLayer) return;
        if (_scanController == null || SelectedMaterial == null)
        {
            Moss3DLayer.Message = "El motor no está disponible.";
        }
        else if (BuildScanRequest() is not { } req)
        {
            // Con el área fijada, espera al espectro que da su espesor (UpdateAreaInfo vuelve aquí)
            if (IsPhysical) return;
            Moss3DLayer.Message = "La vista 3D sigue a la temperatura: use los controles físicos (Modo de control → " +
                                  "«Controles físicos»), que dan el cristal (Debye, orden magnético) y el campo externo.";
            _lastScanRequest = null;
        }
        else if (Math.Abs(ScanTMax.Value - ScanTMin.Value) < 1)
        {
            Moss3DLayer.Message = "La temperatura máxima debe ser mayor que la mínima.";
            _lastScanRequest = null;
        }
        else
        {
            string json = req.ToJsonString();
            if (json != _lastScanRequest)
            {
                _lastScanRequest = json;
                IsScanning = true;
                _scanController.Submit(req);
            }
            if (Moss3DLayer.Scan != null) Moss3DLayer.Message = null;
        }
        PlotChanged?.Invoke();
    }

    private void OnScanComputed(TemperatureScan scan)
    {
        IsScanning = _scanController?.IsBusy ?? false;
        Moss3DLayer.Message = null;
        Moss3DLayer.SetScan(scan);
        string material = scan.Request["layers"]?[0]?["material"]?.ToString() ?? "";
        ScanInfo = string.Create(CultureInfo.InvariantCulture,
            $"{material} · {scan.Temperature.Length} temperaturas de {scan.Temperature[0]:0} a {scan.Temperature[^1]:0} K × " +
            $"{scan.Velocity.Length} velocidades · motor {scan.EngineMs:0} ms");
        StatusText = $"Barrido en temperatura #{scan.Sequence}: {ScanInfo}";
        PlotChanged?.Invoke();
    }

    [RelayCommand]
    private void ResetCamera()
    {
        Moss3DLayer.Camera.Reset();
        PlotChanged?.Invoke();
    }

    /// <summary>La curva elegida frente a la temperatura, con el corte de la temperatura actual.</summary>
    public (PlotSeries[] Series, string YLabel) CurrentScanCurve()
    {
        if (Moss3DLayer.Scan is not { } s || Moss3DLayer.Message != null) return (Array.Empty<PlotSeries>(), "");
        var T = s.Temperature;
        var list = new List<PlotSeries>();
        string label;
        switch (ScanCurveIndex)
        {
            case 1:
                list.Add(new PlotSeries("Profundidad", T, s.Depth, CurveColor));
                label = "1 − I/I∞ máxima";
                break;
            case 2 when s.Site?.Lamb is { } f:
                list.Add(new PlotSeries("f", T, f, CurveColor));
                label = "f de Lamb–Mössbauer";
                break;
            case 3 when s.Site is { } site:
                list.Add(new PlotSeries("B en el núcleo", T, site.Field, CurveColor));
                list.Add(new PlotSeries("B interno", T, site.InternalField, CurveColor2, Dashed: true));
                label = "Campo (T)";
                break;
            case 4 when s.Site is { } site:
                list.Add(new PlotSeries("IS con Doppler 2º orden", T, site.Isomer, CurveColor));
                label = "Isomer shift (mm/s)";
                break;
            default:
                list.Add(new PlotSeries("Área", T, s.Area, CurveColor));
                label = "Área ∫(1 − I/I∞) dv (mm/s)";
                break;
        }
        double tc = Moss3DLayer.SliceTemperature;
        if (double.IsFinite(tc) && tc >= T[0] && tc <= T[^1])
        {
            var y = list.SelectMany(p => p.Y).Where(double.IsFinite).ToArray();
            if (y.Length > 0)
                list.Add(new PlotSeries(string.Create(CultureInfo.InvariantCulture, $"{tc:0} K"), new[] { tc, tc },
                                        new[] { y.Min(), y.Max() }, SliceColor, Dashed: true, Thickness: 1.2));
        }
        return (list.ToArray(), label);
    }
}
