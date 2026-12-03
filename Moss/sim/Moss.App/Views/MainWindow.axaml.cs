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
        View3D.CameraChanged += () => Gl3D.RequestNextFrameRendering();
        Gl3D.GlInitialized += (ok, info) => Avalonia.Threading.Dispatcher.UIThread.Post(() =>
        {
            View3D.GlError = ok ? null : "OpenGL no está disponible: " + info;
            if (_vm != null) _vm.StatusText = ok ? "OpenGL: " + info : "OpenGL no está disponible: " + info;
            View3D.InvalidateVisual();
        });
        KeyBindings.Add(new KeyBinding { Gesture = new KeyGesture(Key.F5), Command = new Relay(() => _vm?.GenerateCommand.Execute(null)) });
        KeyBindings.Add(new KeyBinding { Gesture = new KeyGesture(Key.S, KeyModifiers.Control), Command = new Relay(() => OnSave(null, null!)) });
        KeyBindings.Add(new KeyBinding { Gesture = new KeyGesture(Key.O, KeyModifiers.Control), Command = new Relay(() => OnLoadExperimental(null, null!)) });
        KeyBindings.Add(new KeyBinding { Gesture = new KeyGesture(Key.L, KeyModifiers.Control), Command = new Relay(() => _vm?.AddToOverlapCommand.Execute(null)) });
    }

    protected override void OnDataContextChanged(EventArgs e)
    {
        base.OnDataContextChanged(e);
        if (_vm != null)
        {
            _vm.PlotChanged -= UpdatePlot;
            _vm.PropertyChanged -= OnVmChanged;
            _vm.Verification.PlotChanged -= UpdateVerifyPlot;
            _vm.Overlap.PlotChanged -= UpdateOverlapPlot;
        }
        _vm = DataContext as MainViewModel;
        if (_vm == null) return;
        _vm.PlotChanged += UpdatePlot;
        _vm.PropertyChanged += OnVmChanged;
        View3D.Layer = _vm.Moss3DLayer;
        Gl3D.Layer = _vm.Moss3DLayer;
        _vm.Verification.PlotChanged += UpdateVerifyPlot;
        _vm.Overlap.PlotChanged += UpdateOverlapPlot;
        UpdatePlot();
        UpdateVerifyPlot();
        UpdateOverlapPlot();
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
        if (_vm.Is3DLayer) { Update3DView(); return; }
        var (series, xLabel, range) = _vm.CurrentPlot();
        Spectrum.XLabel = xLabel;
        Spectrum.FixedX = range;
        if (!_vm.LockY) Spectrum.FixedY = null;
        Spectrum.Series = series;   // InvalidateVisual: Avalonia dibuja en el siguiente cuadro
    }

    private void Update3DView()
    {
        if (_vm == null) return;
        View3D.Info = _vm.ScanInfo;
        View3D.InvalidateVisual();
        Gl3D.RequestNextFrameRendering();
        var (series, yLabel) = _vm.CurrentScanCurve();
        ScanCurve.YLabel = yLabel;
        ScanCurve.Series = series;
    }

    private void UpdateVerifyPlot()
    {
        if (_vm == null) return;
        var (series, title, xLabel, yLabel) = _vm.Verification.CurrentPlot();
        VerifyPlot.Title = title;
        VerifyPlot.XLabel = xLabel;
        VerifyPlot.YLabel = yLabel;
        VerifyPlot.Series = series;
        var (residuals, rTitle) = _vm.Verification.CurrentResiduals();
        ResidualPlot.Title = rTitle;
        ResidualPlot.XLabel = xLabel;
        ResidualPlot.Series = residuals;
    }

    /// <summary>«Guardar ajuste…»: el del editor o el de la propuesta (libertad total), como texto.</summary>
    private async void OnSaveFit(object? sender, RoutedEventArgs e)
    {
        var v = _vm?.Verification;
        string source = v?.File is { } f ? Path.GetFileName(f.Path) : "";
        string? text = v?.Editor.ExportText(source);
        if (text == null)
        {
            await Message("Guardar ajuste", "No hay ajuste abierto: pulse «Proponer» o «Editar componentes».");
            return;
        }
        var file = await StorageProvider.SaveFilePickerAsync(new FilePickerSaveOptions
        {
            Title = "Guardar el ajuste",
            SuggestedFileName = Path.GetFileNameWithoutExtension(source) + (v!.Editor.IsFreeMode ? "_propuesta" : "_ajuste") + ".txt",
            DefaultExtension = "txt",
            FileTypeChoices = new[] { new FilePickerFileType("Texto") { Patterns = new[] { "*.txt", "*.dat" } } },
            SuggestedStartLocation = _lastFolder,
        });
        if (file == null) return;
        try
        {
            await using var stream = await file.OpenWriteAsync();
            await using var writer = new StreamWriter(stream);
            await writer.WriteAsync(text);
            _vm!.StatusText = "Ajuste guardado en " + (file.TryGetLocalPath() ?? file.Name);
        }
        catch (Exception ex)
        {
            await Message("Guardar ajuste", "No se pudo guardar: " + ex.Message);
        }
    }

    private void UpdateOverlapPlot()
    {
        if (_vm == null) return;
        var (series, yLabel) = _vm.Overlap.CurrentPlot();
        OverlapPlot.YLabel = yLabel;
        OverlapPlot.Series = series;
    }

    private async void OnExportOverlap(object? sender, RoutedEventArgs e)
    {
        string? text = _vm?.Overlap.ExportText();
        if (text == null)
        {
            await Message("Exportar el solapamiento", "No hay solapamiento calculado: añada fases desde «Simulación».");
            return;
        }
        var file = await StorageProvider.SaveFilePickerAsync(new FilePickerSaveOptions
        {
            Title = "Exportar el solapamiento",
            SuggestedFileName = "solapamiento.txt",
            DefaultExtension = "txt",
            FileTypeChoices = new[] { new FilePickerFileType("Texto") { Patterns = new[] { "*.txt", "*.dat" } } },
        });
        if (file == null) return;
        await using var stream = await file.OpenWriteAsync();
        await using var writer = new StreamWriter(stream);
        await writer.WriteAsync(text);
        _vm!.StatusText = "Solapamiento guardado en " + (file.TryGetLocalPath() ?? file.Name);
    }

    private async void OnSaveOverlapImage(object? sender, RoutedEventArgs e)
    {
        if (_vm?.Overlap.HasResult != true) return;
        var file = await StorageProvider.SaveFilePickerAsync(new FilePickerSaveOptions
        {
            Title = "Guardar la gráfica del solapamiento",
            SuggestedFileName = "solapamiento.png",
            DefaultExtension = "png",
            FileTypeChoices = new[] { new FilePickerFileType("Imagen PNG") { Patterns = new[] { "*.png" } } },
        });
        if (file == null) return;
        try
        {
            await using var stream = await file.OpenWriteAsync();
            SavePng(OverlapPlot, stream);
            _vm.StatusText = "Imagen guardada en " + (file.TryGetLocalPath() ?? file.Name);
        }
        catch (Exception ex)
        {
            await Message("Guardar imagen", "No se pudo guardar: " + ex.Message);
        }
    }

    /// <summary>
    /// La gráfica tal como se ve, al doble de resolución, como PNG. Se dibuja a 96 ppp con una
    /// escala explícita: con un RenderTargetBitmap a 192 ppp, Avalonia 11.3 aplica la escala dos
    /// veces tras cerrar un PushClip y lo que va después (la leyenda) sale fuera de la imagen.
    /// </summary>
    public static void SavePng(Control control, Stream stream, double scale = 2)
    {
        var size = control.Bounds.Size;
        var pixels = new Avalonia.PixelSize(Math.Max(1, (int)Math.Ceiling(size.Width * scale)),
                                            Math.Max(1, (int)Math.Ceiling(size.Height * scale)));
        using var bitmap = new Avalonia.Media.Imaging.RenderTargetBitmap(pixels);
        using (var ctx = bitmap.CreateDrawingContext())
        using (ctx.PushTransform(Avalonia.Matrix.CreateScale(scale, scale)))
            control.Render(ctx);
        bitmap.Save(stream);
    }

    // ───── Verificación ─────
    private static readonly FilePickerFileType SpectrumFiles =
        new("Espectros") { Patterns = Simulation.SpectrumFile.Extensions.Select(x => "*." + x).ToArray() };
    private static readonly FilePickerFileType AllFiles = new("Todos los archivos") { Patterns = new[] { "*" } };
    private IStorageFolder? _lastFolder;

    private async Task<string?> PickFile(string title, params FilePickerFileType[] types)
    {
        var files = await StorageProvider.OpenFilePickerAsync(new FilePickerOpenOptions
        {
            Title = title, AllowMultiple = false, FileTypeFilter = types, SuggestedStartLocation = _lastFolder,
        });
        if (files.Count == 0) return null;
        _lastFolder = await files[0].GetParentAsync() ?? _lastFolder;
        return files[0].TryGetLocalPath();
    }

    private async void OnLoadExperimental(object? sender, RoutedEventArgs e)
    {
        if (_vm == null) return;
        string? path = await PickFile("Cargar espectro experimental", SpectrumFiles, AllFiles);
        if (path == null) return;
        try
        {
            _vm.Verification.Load(path);
            _vm.WorkspaceIndex = 1;
        }
        catch (Exception ex)
        {
            await Message("Cargar espectro", $"No se pudo cargar «{Path.GetFileName(path)}»:\n{ex.Message}");
        }
    }

    private async void OnChooseAlphaFe(object? sender, RoutedEventArgs e)
    {
        string? path = await PickFile("Espectro de α-Fe (por canal)", SpectrumFiles, AllFiles);
        if (path != null && _vm != null) _vm.Verification.AlphaFeFile = path;
    }

    private async void OnChooseRecoil(object? sender, RoutedEventArgs e)
    {
        string? path = await PickFile("Calibración de Recoil", new FilePickerFileType("Calibración de Recoil") { Patterns = new[] { "*.cal" } }, AllFiles);
        if (path != null && _vm != null) _vm.Verification.RecoilFile = path;
    }

    /// <summary>«Añadir a la biblioteca»: nombre, fórmula y densidad del material nuevo.</summary>
    private async void OnAddToLibrary(object? sender, RoutedEventArgs e)
    {
        var v = _vm?.Verification;
        var pending = v?.PendingFingerprint();
        if (v == null || pending == null) return;
        var name = new TextBox { Text = pending.SuggestedName };
        var formula = new TextBox { Text = pending.Formula, Watermark = "opcional, para descartarlo por elementos" };
        var density = new TextBox { Watermark = "g/cm³, opcional, para refinarlo con el modelo completo" };
        var error = new TextBlock { Foreground = Avalonia.Media.Brushes.Salmon, TextWrapping = Avalonia.Media.TextWrapping.Wrap };
        var ok = new Button { Content = "Añadir", IsDefault = true };
        var cancel = new Button { Content = "Cancelar", IsCancel = true };
        var dialog = new Window
        {
            Title = "Añadir a la biblioteca", Width = 560, SizeToContent = SizeToContent.Height, CanResize = false,
            WindowStartupLocation = WindowStartupLocation.CenterOwner, Background = Background,
            Content = new StackPanel
            {
                Margin = new Avalonia.Thickness(18), Spacing = 6,
                Children =
                {
                    new TextBlock { Text = $"{pending.Sites} sitio(s): {pending.Description}", TextWrapping = Avalonia.Media.TextWrapping.Wrap },
                    new TextBlock { Text = "Nombre del material nuevo", Margin = new Avalonia.Thickness(0, 8, 0, 0) }, name,
                    new TextBlock { Text = "Fórmula química" }, formula,
                    new TextBlock { Text = "Densidad" }, density,
                    error,
                    new StackPanel { Orientation = Avalonia.Layout.Orientation.Horizontal, Spacing = 8,
                                     HorizontalAlignment = Avalonia.Layout.HorizontalAlignment.Right, Children = { cancel, ok } },
                },
            },
        };
        bool accepted = false;
        double? dens = null;
        cancel.Click += (_, _) => dialog.Close();
        ok.Click += (_, _) =>
        {
            string n = name.Text?.Trim() ?? "", f = formula.Text?.Trim() ?? "";
            if (n.Length == 0 || n.IndexOfAny("=;|#+".ToCharArray()) >= 0 || f.IndexOfAny("=;|#".ToCharArray()) >= 0)
            {
                error.Text = "El nombre no puede estar vacío ni contener = ; | # +, ni la fórmula = ; | #";
                return;
            }
            dens = null;
            if (!string.IsNullOrWhiteSpace(density.Text))
            {
                if (!double.TryParse(density.Text.Trim().Replace(',', '.'), System.Globalization.NumberStyles.Float,
                                     System.Globalization.CultureInfo.InvariantCulture, out var d) || !(d > 0))
                {
                    error.Text = "La densidad debe ser un número positivo (g/cm³).";
                    return;
                }
                dens = d;
            }
            accepted = true;
            dialog.Close();
        };
        await dialog.ShowDialog(this);
        if (!accepted) return;
        try
        {
            string line = await v.AddToLibrary(name.Text!.Trim(), formula.Text?.Trim() ?? "", dens);
            await Message("Añadir a la biblioteca", $"Añadido a {VerificationViewModel.UserFingerprints}:\n{line}");
        }
        catch (Exception ex)
        {
            await Message("Añadir a la biblioteca", "No se pudo guardar: " + ex.Message);
        }
    }

    /// <summary>
    /// «Guardar como huella…» del editor o de la propuesta: qué componentes, nombre, fórmula,
    /// temperatura de los valores y densidad del material nuevo.
    /// </summary>
    private async void OnSaveFingerprint(object? sender, RoutedEventArgs e)
    {
        const string title = "Guardar como huella";
        var v = _vm?.Verification;
        var pending = v?.PendingEditorFingerprint();
        if (v == null || pending == null) return;
        if (pending.Problem != null)
        {
            await Message(title, "No se puede guardar como huella: " + pending.Problem);
            return;
        }
        var wrap = Avalonia.Media.TextWrapping.Wrap;
        var checks = pending.Labels.Select((l, i) => new CheckBox
        {
            IsChecked = true,
            Content = new TextBlock { Text = $"{l}: {pending.Sites[i]}", TextWrapping = wrap },
        }).ToArray();
        var name = new TextBox { Text = pending.SuggestedName };
        var formula = new TextBox { Text = pending.Formula, Watermark = "opcional, para descartarlo por elementos" };
        var temperature = new TextBox { Text = pending.Temperature.ToString("0.#", System.Globalization.CultureInfo.InvariantCulture) };
        var density = new TextBox { Watermark = "g/cm³, opcional, para refinarlo con el modelo completo" };
        var error = new TextBlock { Foreground = Avalonia.Media.Brushes.Salmon, TextWrapping = wrap };
        var ok = new Button { Content = "Guardar", IsDefault = true };
        var cancel = new Button { Content = "Cancelar", IsCancel = true };
        var panel = new StackPanel { Margin = new Avalonia.Thickness(18), Spacing = 6 };
        panel.Children.Add(new TextBlock { Text = "Componentes del material (con varias, @peso es su razón de áreas)", TextWrapping = wrap });
        foreach (var c in checks) panel.Children.Add(c);
        panel.Children.Add(new TextBlock { Text = "Nombre del material nuevo", Margin = new Avalonia.Thickness(0, 8, 0, 0) });
        panel.Children.Add(name);
        panel.Children.Add(new TextBlock { Text = "Fórmula química" });
        panel.Children.Add(formula);
        panel.Children.Add(new TextBlock { Text = "Temperatura de los valores (K)" });
        panel.Children.Add(temperature);
        panel.Children.Add(new TextBlock { Text = "Densidad" });
        panel.Children.Add(density);
        panel.Children.Add(error);
        panel.Children.Add(new StackPanel { Orientation = Avalonia.Layout.Orientation.Horizontal, Spacing = 8,
                                            HorizontalAlignment = Avalonia.Layout.HorizontalAlignment.Right, Children = { cancel, ok } });
        var dialog = new Window
        {
            Title = title, Width = 620, SizeToContent = SizeToContent.Height, CanResize = false,
            WindowStartupLocation = WindowStartupLocation.CenterOwner, Background = Background, Content = panel,
        };
        static bool Number(string? text, out double x) =>
            double.TryParse((text ?? "").Trim().Replace(',', '.'), System.Globalization.NumberStyles.Float,
                            System.Globalization.CultureInfo.InvariantCulture, out x);
        bool accepted = false;
        double t = double.NaN;
        double? dens = null;
        int[] selected = Array.Empty<int>();
        cancel.Click += (_, _) => dialog.Close();
        ok.Click += (_, _) =>
        {
            selected = checks.Select((c, i) => (c, i)).Where(x => x.c.IsChecked == true).Select(x => x.i).ToArray();
            string n = name.Text?.Trim() ?? "", f = formula.Text?.Trim() ?? "";
            if (selected.Length == 0) { error.Text = "Elija al menos una componente."; return; }
            if (n.Length == 0 || n.IndexOfAny("=;|#+".ToCharArray()) >= 0 || f.IndexOfAny("=;|#".ToCharArray()) >= 0)
            {
                error.Text = "El nombre no puede estar vacío ni contener = ; | # +, ni la fórmula = ; | #";
                return;
            }
            if (!Number(temperature.Text, out t) || !(t > 0))
            {
                error.Text = "La temperatura debe ser un número positivo (K).";
                return;
            }
            dens = null;
            if (!string.IsNullOrWhiteSpace(density.Text))
            {
                if (!Number(density.Text, out var d) || !(d > 0)) { error.Text = "La densidad debe ser un número positivo (g/cm³)."; return; }
                dens = d;
            }
            accepted = true;
            dialog.Close();
        };
        await dialog.ShowDialog(this);
        if (!accepted) return;
        try
        {
            string line = await v.SaveEditorFingerprint(name.Text!.Trim(), formula.Text?.Trim() ?? "", t, dens, selected);
            await Message(title, $"Añadido a {VerificationViewModel.UserFingerprints}:\n{line}");
        }
        catch (Exception ex)
        {
            await Message(title, "No se pudo guardar: " + ex.Message);
        }
    }

    private Task Message(string title, string text)
    {
        var close = new Button { Content = "Aceptar", IsDefault = true, HorizontalAlignment = Avalonia.Layout.HorizontalAlignment.Right };
        var w = new Window
        {
            Title = title, Width = 520, SizeToContent = SizeToContent.Height, CanResize = false,
            WindowStartupLocation = WindowStartupLocation.CenterOwner, Background = Background,
            Content = new StackPanel
            {
                Margin = new Avalonia.Thickness(18), Spacing = 12,
                Children = { new TextBlock { Text = text, TextWrapping = Avalonia.Media.TextWrapping.Wrap }, close },
            },
        };
        close.Click += (_, _) => w.Close();
        return w.ShowDialog(this);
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
