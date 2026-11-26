using Avalonia;
using Avalonia.Controls.ApplicationLifetimes;
using Avalonia.Markup.Xaml;
using Moss.App.ViewModels;
using Moss.App.Views;

namespace Moss.App;

public partial class App : Application
{
    public override void Initialize() => AvaloniaXamlLoader.Load(this);

    public override void OnFrameworkInitializationCompleted()
    {
        if (ApplicationLifetime is IClassicDesktopStyleApplicationLifetime desktop)
        {
            var vm = new MainViewModel();
            var window = new MainWindow { DataContext = vm };
            desktop.MainWindow = window;
            // --bench ARCHIVO: mueve los deslizadores por programa, mide y sale (Views/Benchmark.cs)
            int b = Array.IndexOf(desktop.Args ?? Array.Empty<string>(), "--bench");
            if (b >= 0) window.Opened += async (_, _) => await Views.Benchmark.Run(window, vm,
                b + 1 < desktop.Args!.Length ? desktop.Args[b + 1] : "moss_bench.txt");
            else OpenFromArguments(vm, desktop.Args ?? Array.Empty<string>());
            desktop.ShutdownRequested += (_, _) => vm.Dispose();
        }
        base.OnFrameworkInitializationCompleted();
    }

    /// <summary>
    /// <c>MossSim espectro.txt [--alfa-fe calibracion.txt]</c>: abre el espectro en la verificación
    /// (para abrirlo desde el explorador de archivos o un script).
    /// </summary>
    private static void OpenFromArguments(MainViewModel vm, string[] args)
    {
        string? spectrum = null, alphaFe = null;
        for (int i = 0; i < args.Length; i++)
        {
            if (args[i] == "--alfa-fe" && i + 1 < args.Length) alphaFe = args[++i];
            else if (!args[i].StartsWith("--") && File.Exists(args[i])) spectrum = args[i];
        }
        if (spectrum == null) return;
        try
        {
            vm.Verification.Load(Path.GetFullPath(spectrum));
            if (alphaFe != null && File.Exists(alphaFe)) vm.Verification.AlphaFeFile = Path.GetFullPath(alphaFe);
            vm.WorkspaceIndex = 1;
        }
        catch (Exception ex) { vm.StatusText = $"No se pudo cargar {spectrum}: {ex.Message}"; }
    }
}
