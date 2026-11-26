using System.Globalization;
using System.Text;
using Moss.App.ViewModels;

namespace Moss.App.Views;

/// <summary>
/// Modo <c>--bench</c>: arrastra un deslizador por programa a 120 cambios por segundo (lo que
/// envía un ratón al arrastrar) en varios casos, y mide para cada espectro dibujado el tiempo
/// del motor, el del dibujo y la latencia desde el cambio del control hasta la pantalla.
/// </summary>
internal static class Benchmark
{
    private const double EventHz = 120;
    private const double Seconds = 4;

    public static async Task Run(MainWindow window, MainViewModel vm, string path)
    {
        var inv = CultureInfo.InvariantCulture;
        var sb = new StringBuilder();
        sb.AppendLine($"Moss --bench · {Environment.ProcessorCount} núcleos · {EventHz} cambios/s durante {Seconds} s por caso");
        sb.AppendLine("caso | espectros/s | motor mediana (ms) | dibujo mediana (ms) | latencia mediana / p95 (ms) | cambios descartados");
        await Task.Delay(1500);

        var cases = new (string Name, Action Setup, ParameterItem Drag)[]
        {
            ("Fe2O3 doblete, 512 canales, arrastrando QS", () => { vm.Field.Value = 0; vm.QsSigma.Value = 0; vm.ChannelIndex = 2; }, vm.Quadrupole),
            ("Fe2O3 sextete, 512 canales, arrastrando B", () => { vm.Field.Value = 33; vm.ChannelIndex = 2; }, vm.Field),
            ("Sextete orientado, arrastrando θ", () => { vm.Isotropic = false; vm.Field.Value = 33; }, vm.Theta),
            ("Doblete con QS σ = 0,2 (21 puntos), arrastrando QS", () => { vm.Isotropic = true; vm.Field.Value = 0; vm.QsSigma.Value = 0.2; }, vm.Quadrupole),
            ("Sextete, 2048 canales triangular, arrastrando IS", () => { vm.QsSigma.Value = 0; vm.Field.Value = 33; vm.ChannelIndex = 4; vm.WaveformIndex = 1; }, vm.Isomer),
        };
        foreach (var (name, setup, drag) in cases)
        {
            setup();
            await Task.Delay(500);
            vm.Measurements.Clear();
            int events = (int)(EventHz * Seconds);
            long skipped0 = SkippedCount(vm);
            var start = DateTime.UtcNow;
            for (int i = 0; i <= events; i++)
            {
                // Ida y vuelta por todo el intervalo del deslizador
                double t = (double)i / events * 2;
                double u = t <= 1 ? t : 2 - t;
                drag.Value = drag.Minimum + u * (drag.Maximum - drag.Minimum);
                var next = start.AddSeconds((i + 1) / EventHz);
                var wait = next - DateTime.UtcNow;
                if (wait > TimeSpan.Zero) await Task.Delay(wait); else await Task.Yield();
            }
            await Task.Delay(300);
            double elapsed = (DateTime.UtcNow - start).TotalSeconds;
            var m = vm.Measurements.ToArray();
            double Med(IEnumerable<double> x) => Pct(x, 0.5);
            sb.AppendLine(string.Create(inv,
                $"{name} | {m.Length / elapsed:0} | {Med(m.Select(a => a.EngineMs)):0.0} | {Med(m.Select(a => a.RenderMs)):0.00} | " +
                $"{Med(m.Select(a => a.LatencyMs)):0.0} / {Pct(m.Select(a => a.LatencyMs), 0.95):0.0} | {SkippedCount(vm) - skipped0}"));
        }
        await File.WriteAllTextAsync(path, sb.ToString());
        window.Close();
    }

    private static long SkippedCount(MainViewModel vm) => vm.SkippedRequests;

    private static double Pct(IEnumerable<double> values, double p)
    {
        var a = values.Where(double.IsFinite).OrderBy(v => v).ToArray();
        return a.Length == 0 ? double.NaN : a[Math.Min(a.Length - 1, (int)(p * a.Length))];
    }
}
