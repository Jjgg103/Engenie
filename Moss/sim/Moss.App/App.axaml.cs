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
            desktop.ShutdownRequested += (_, _) => vm.Dispose();
        }
        base.OnFrameworkInitializationCompleted();
    }
}
