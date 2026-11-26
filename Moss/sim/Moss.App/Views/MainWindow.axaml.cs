using System.ComponentModel;
using Avalonia.Controls;
using Avalonia.Input;
using Avalonia.Interactivity;
using Avalonia.Platform.Storage;
using Moss.App.ViewModels;

namespace Moss.App.Views;

public partial class MainWindow : Window
{
    private MainViewModel? _vm;

    public MainWindow()
    {
        InitializeComponent();
        Spectrum.Rendered += ms => _vm?.ReportRenderTime(ms);
        KeyBindings.Add(new KeyBinding { Gesture = new KeyGesture(Key.F5), Command = new Relay(() => _vm?.GenerateCommand.Execute(null)) });
        KeyBindings.Add(new KeyBinding { Gesture = new KeyGesture(Key.S, KeyModifiers.Control), Command = new Relay(() => OnSave(null, null!)) });
    }

    protected override void OnDataContextChanged(EventArgs e)
    {
        base.OnDataContextChanged(e);
        if (_vm != null) { _vm.PlotChanged -= UpdatePlot; _vm.PropertyChanged -= OnVmChanged; }
        _vm = DataContext as MainViewModel;
        if (_vm == null) return;
        _vm.PlotChanged += UpdatePlot;
        _vm.PropertyChanged += OnVmChanged;
        View3D.Layer = _vm.Moss3DLayer;
        UpdatePlot();
    }

    private void OnVmChanged(object? sender, PropertyChangedEventArgs e)
    {
        if (e.PropertyName == nameof(MainViewModel.LockY) && _vm != null)
        {
            Spectrum.FixedY = _vm.LockY ? Spectrum.LastY : null;
            Spectrum.InvalidateVisual();
        }
    }

    private void UpdatePlot()
    {
        if (_vm == null) return;
        if (_vm.Is3DLayer) { View3D.InvalidateVisual(); return; }
        var (series, xLabel, range) = _vm.CurrentPlot();
        Spectrum.XLabel = xLabel;
        Spectrum.FixedX = range;
        if (!_vm.LockY) Spectrum.FixedY = null;
        Spectrum.Series = series;   // InvalidateVisual: Avalonia dibuja en el siguiente cuadro
    }

    private async void OnSave(object? sender, RoutedEventArgs e)
    {
        string? text = _vm?.ExportText();
        if (text == null) return;
        var file = await StorageProvider.SaveFilePickerAsync(new FilePickerSaveOptions
        {
            Title = "Guardar espectro Mössbauer",
            SuggestedFileName = "Spectrum.txt",
            DefaultExtension = "txt",
            FileTypeChoices = new[] { new FilePickerFileType("Texto") { Patterns = new[] { "*.txt", "*.csv", "*.dat" } } },
        });
        if (file == null) return;
        await using var stream = await file.OpenWriteAsync();
        await using var writer = new StreamWriter(stream);
        await writer.WriteAsync(text);
        _vm!.StatusText = "Espectro guardado en " + (file.TryGetLocalPath() ?? file.Name);
    }

    private void OnExit(object? sender, RoutedEventArgs e) => Close();

    private void OnViewSpectrum(object? sender, RoutedEventArgs e)
    {
        if (_vm != null) _vm.SelectedLayer = _vm.SpectrumLayer;
    }

    private void OnView3D(object? sender, RoutedEventArgs e)
    {
        if (_vm != null) _vm.SelectedLayer = _vm.Moss3DLayer;
    }

    private void OnAbout(object? sender, RoutedEventArgs e)
    {
        var w = new Window
        {
            Title = "Acerca de Moss", Width = 520, Height = 260, CanResize = false,
            WindowStartupLocation = WindowStartupLocation.CenterOwner,
            Background = Background,
            Content = new TextBlock
            {
                Margin = new Avalonia.Thickness(20), TextWrapping = Avalonia.Media.TextWrapping.Wrap,
                Text = "Moss — simulador de espectroscopía Mössbauer.\n\n" +
                       "Interfaz de Interactive_Moss sobre el motor Moss (C++, libmossengine), sin Python ni Nexus. " +
                       "Dispersión nuclear hacia delante con polarización, hamiltoniano hiperfino magnético y cuadrupolar, " +
                       "muestra gruesa y convolución con la fuente.\n\n" +
                       "Autor: Juan José García Gil. Desarrollado con la ayuda de Claude (Anthropic).",
            },
        };
        w.ShowDialog(this);
    }

    private sealed class Relay(Action action) : System.Windows.Input.ICommand
    {
        public event EventHandler? CanExecuteChanged { add { } remove { } }
        public bool CanExecute(object? parameter) => true;
        public void Execute(object? parameter) => action();
    }
}
