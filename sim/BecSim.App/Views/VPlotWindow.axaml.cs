using Avalonia.Controls;
using Avalonia.Threading;
using BecSim.ViewModels;

namespace BecSim.Views;

public partial class VPlotWindow : Window
{
    private readonly DispatcherTimer _timer;

    public VPlotWindow()
    {
        InitializeComponent();
        _timer = new DispatcherTimer(TimeSpan.FromMilliseconds(66), DispatcherPriority.Background, OnTick);
        Opened += (_, _) => _timer.Start();
        Closed += (_, _) => _timer.Stop();
    }

    private void OnTick(object? sender, EventArgs e)
    {
        if (DataContext is not VPlotViewModel vm) return;
        var r = vm.Refresh();
        if (r is not { } data) return;
        Plot.Title = data.title;
        Plot.XLabel = data.xLabel;
        Plot.YLabel = data.yLabel;
        Plot.LogY = data.logY;
        Plot.Series = data.series;
    }
}
