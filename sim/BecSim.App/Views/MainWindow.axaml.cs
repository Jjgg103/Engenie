using System.Globalization;
using Avalonia.Controls;
using Avalonia.Interactivity;
using Avalonia.Threading;
using BecSim.Interop;
using BecSim.Layers;
using BecSim.Simulation;
using BecSim.ViewModels;

namespace BecSim.Views;

public partial class MainWindow : Window
{
    private readonly DispatcherTimer _timer;

    public MainWindow()
    {
        InitializeComponent();
        _timer = new DispatcherTimer(TimeSpan.FromMilliseconds(33), DispatcherPriority.Render, OnTick);
        Opened += (_, _) =>
        {
            Volume.Layer = VolumeOverlay.Layer = GlVolume.Layer = Vm?.Layer3D;
            Volume.UpdateTarget();
            _timer.Start();
        };
        GlVolume.GlInitialized += (ok, info) =>
        {
            if (Vm == null) return;
            Vm.GpuStatus = ok ? "GPU: " + info : "OpenGL no disponible (" + info + "); se usa la CPU.";
            if (!ok) Vm.UseGpu = false;
        };
        Closed += (_, _) => _timer.Stop();
    }

    private MainViewModel? Vm => DataContext as MainViewModel;

    private void OnTick(object? sender, EventArgs e)
    {
        var vm = Vm;
        if (vm == null) return;
        vm.Tick();
        if (vm.SelectedLayer is Layer3D layer3)
        {
            layer3.UseGpu = vm.UseGpu && GlVolume.IsReady;
            Volume.Layer = VolumeOverlay.Layer = GlVolume.Layer = layer3;
            Volume.UpdateTarget();
            bool ok3;
            try { ok3 = layer3.Update(vm.Controller, vm.ViewSettings); }
            catch (Exception ex) { vm.StatusText = "Error en la capa 3D: " + ex.GetBaseException().Message; return; }
            if (!ok3) return;
            UpdateLabels3D(vm, layer3);
            Volume.InvalidateVisual();
            VolumeOverlay.InvalidateVisual();
            if (layer3.UseGpu) GlVolume.RequestNextFrameRendering();
            return;
        }
        Heatmap.Layer = vm.Layer2D;
        if (!vm.Layer2D.Update(vm.Controller, vm.ViewSettings)) return;
        UpdateLabels(vm, vm.Layer2D);
        Heatmap.InvalidateVisual();
    }

    private void UpdateLabels3D(MainViewModel vm, Layer3D layer)
    {
        var info = layer.Info;
        bool trap = vm.GeometryIndex == (int)GeometryKind.Harmonic;
        var ci = CultureInfo.InvariantCulture;
        string title, unit;
        switch (info.Kind)
        {
            case 0:
                title = "Ocupación por estado ⟨n(n_x, n_y, n_z)⟩"; unit = "";
                Volume.AxisNames = new[] { "n_x", "n_y", "n_z" };
                break;
            case 1:
                title = "Distribución de momentos n(k)"; unit = "1/L";
                Volume.AxisNames = new[] { "k_x", "k_y", "k_z" };
                break;
            case 2:
                title = "Densidad espacial n(x, y, z)" + (trap || vm.Controller.Settings.IsField ? "" : vm.GeometryIndex == 0 ? "  ·  PBC: uniforme" : "");
                unit = trap ? "a_ho" : "L";
                Volume.AxisNames = new[] { "x", "y", "z" };
                break;
            case 4:
                title = "Fase del campo arg ψ(x, y)"; unit = trap ? "a_ho" : "L";
                Volume.AxisNames = new[] { "x", "y", "fase" };
                break;
            default:
                title = "Momentos / tiempo de vuelo n(p)"; unit = "√(mħω̄)";
                Volume.AxisNames = new[] { "p_x", "p_y", "p_z" };
                break;
        }
        string mode;
        if (layer.IsHeightfield)
        {
            title = "Relieve 3D · " + title.Replace("(x, y, z)", "(x, y)").Replace("(n_x, n_y, n_z)", "(n_x, n_y)");
            mode = "altura y color = " + (vm.LogScale ? "log " : "") + "valor";
        }
        else mode = vm.Render3DOptions[vm.Render3DIndex];
        Volume.Title = title;
        var o = vm.Controller.Latest;
        string phys = o == null ? "" : string.Create(ci,
            $"η₀ = {o[(int)Obs.Eta0]:0.0000}    T/T_c = {o[(int)Obs.TOverTc]:0.000}    t = {o[(int)Obs.Time]:0.##}    ·  ");
        string range = string.Create(ci, $"x ∈ [{info.XMin:0.#}, {info.XMax:0.#}] {unit}");
        Volume.Subtitle = phys + mode + "    ·  " + range;
    }

    private void UpdateLabels(MainViewModel vm, Layer2D layer)
    {
        var info = layer.Info;
        bool trap = vm.GeometryIndex == (int)GeometryKind.Harmonic;
        bool proj = info.Projected == 1;
        bool field = vm.Controller.Settings.IsField;
        switch (info.Kind)
        {
            case 0:
                Heatmap.Title = "Ocupación por estado ⟨n(n_x, n_y)⟩" + (proj ? "  ·  Σ sobre n_z" : "");
                Heatmap.XLabel = "n_x"; Heatmap.YLabel = "n_y"; Heatmap.ValueLabel = "partículas/estado";
                Heatmap.Smooth = false;
                break;
            case 1:
                Heatmap.Title = "Distribución de momentos n(k)" + (proj ? "  ·  Σ sobre k_z" : "");
                Heatmap.XLabel = "k_x · L"; Heatmap.YLabel = "k_y · L"; Heatmap.ValueLabel = "partículas/estado";
                Heatmap.Smooth = false;
                break;
            case 2:
                Heatmap.Title = "Densidad espacial n(x, y)" + (proj ? "  ·  columna ∫dz" : "") +
                                (trap || field ? "" : vm.GeometryIndex == 0 ? "  ·  PBC: uniforme" : "  ·  nube térmica aprox. MB");
                Heatmap.XLabel = trap ? "x / a_ho" : "x / L"; Heatmap.YLabel = trap ? "y / a_ho" : "y / L";
                Heatmap.ValueLabel = "densidad";
                Heatmap.Smooth = true;
                break;
            case 4:
                Heatmap.Title = "Fase del campo arg ψ(x, y)" + (Vm!.Is3D ? "  ·  corte z = 0" : "") + "  ·  vórtice = punto donde confluyen todas las fases";
                Heatmap.XLabel = trap ? "x / a_ho" : "x / L"; Heatmap.YLabel = trap ? "y / a_ho" : "y / L";
                Heatmap.ValueLabel = "fase [rad]";
                Heatmap.Smooth = false;
                break;
            default:
                Heatmap.Title = "Momentos / tiempo de vuelo n(p)" + (proj ? "  ·  columna ∫dp_z" : "");
                Heatmap.XLabel = "p_x / √(mħω̄)"; Heatmap.YLabel = "p_y / √(mħω̄)"; Heatmap.ValueLabel = "densidad";
                Heatmap.Smooth = true;
                break;
        }
        var o = vm.Controller.Latest;
        if (o != null)
        {
            var ci = CultureInfo.InvariantCulture;
            Heatmap.Subtitle = string.Create(ci,
                $"η₀ = {o[(int)Obs.Eta0]:0.0000}    N₀ = {o[(int)Obs.N0]:0.#}    T/T_c = {o[(int)Obs.TOverTc]:0.000}    τ = {o[(int)Obs.Tau]:0.###}    t = {o[(int)Obs.Time]:0.##}    ·  {vm.ModeOptions[vm.ModeIndex]}");
        }
    }

    private void OnOpenVPlot(object? sender, RoutedEventArgs e)
    {
        if (Vm == null) return;
        var w = new VPlotWindow { DataContext = new VPlotViewModel(Vm.Controller) };
        w.Show(this);
    }

    private void OnLayer2D(object? sender, RoutedEventArgs e) { if (Vm != null) Vm.SelectedLayer = Vm.Layer2D; }
    private void OnLayer3D(object? sender, RoutedEventArgs e) { if (Vm != null) Vm.SelectedLayer = Vm.Layer3D; }

    private void OnExit(object? sender, RoutedEventArgs e) => Close();
    private void OnViewStates(object? sender, RoutedEventArgs e) { if (Vm != null) Vm.ViewIndex = 0; }
    private void OnViewSpatial(object? sender, RoutedEventArgs e) { if (Vm != null) Vm.ViewIndex = 1; }
    private void OnViewMomentum(object? sender, RoutedEventArgs e) { if (Vm != null) Vm.ViewIndex = 2; }

    private async void OnAbout(object? sender, RoutedEventArgs e)
    {
        var dlg = new Window
        {
            Title = "Acerca del modelo",
            Width = 560, Height = 360,
            WindowStartupLocation = WindowStartupLocation.CenterOwner,
            Content = new TextBlock
            {
                Margin = new Avalonia.Thickness(20),
                TextWrapping = Avalonia.Media.TextWrapping.Wrap,
                Text = "Gas ideal de Bose (modelo_fisico_BEC.tex).\n\n" +
                       "Motor C++: espectros de caja periódica, caja dura y trampa armónica (2D/3D); " +
                       "ensamble gran canónico, canónico exacto por recursión, muestreo canónico exacto por ciclos " +
                       "de permutación, Metropolis bosónico, ecuación maestra y Gillespie con baño térmico; con interacción, " +
                       "Hartree–Fock (3D), modelo BKT de Prokof'ev–Svistunov (2D), Monte Carlo de campo clásico y " +
                       "Gross–Pitaevskii estocástica.\n\n" +
                       "Unidades: energías en ε (ε_u para la caja, ħω̄ para la trampa), k_B = 1, τ = k_BT/ε.\n\n" +
                       "La capa 2D usa una escala de rojos: más brillante = mayor ocupación/densidad. " +
                       "V-Plot abre gráficas en tiempo real; puede abrir varias a la vez.\n\n" + BecEngine.Version,
            },
        };
        await dlg.ShowDialog(this);
    }
}
