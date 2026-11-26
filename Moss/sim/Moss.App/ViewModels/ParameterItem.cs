using System.Globalization;
using CommunityToolkit.Mvvm.ComponentModel;

namespace Moss.App.ViewModels;

/// <summary>
/// Un parámetro continuo con su deslizador y su casilla numérica (para escribir el valor exacto,
/// como el «Set HF (Manual)» del original). Cualquier cambio avisa con <see cref="Changed"/>.
/// </summary>
public sealed partial class ParameterItem : ObservableObject
{
    public ParameterItem(string key, string label, string unit, double min, double max, double value,
                         double step, string format = "0.00", string? help = null)
    {
        Key = key; Label = label; Unit = unit; Minimum = min; Maximum = max;
        Step = step; Format = format; Help = help;
        _value = value;
        Default = value;
    }

    public string Key { get; }
    public string Label { get; }
    public string Unit { get; }
    public double Minimum { get; }
    public double Maximum { get; }
    public double Step { get; }
    public string Format { get; }
    public string? Help { get; }
    public double Default { get; }

    public decimal MinimumBox => (decimal)Minimum;
    public decimal MaximumBox => (decimal)Maximum;
    public decimal StepBox => (decimal)Step;

    public event Action<ParameterItem>? Changed;

    [ObservableProperty] private double _value;
    [ObservableProperty] private bool _isEnabled = true;
    [ObservableProperty] private bool _isVisible = true;

    /// <summary>El valor para la casilla numérica (NumericUpDown trabaja con decimal).</summary>
    public decimal? BoxValue
    {
        get => (decimal)Math.Round(Value, 6);
        set { if (value.HasValue) Value = Math.Clamp((double)value.Value, Minimum, Maximum); }
    }

    public string Title => string.IsNullOrEmpty(Unit) ? Label : $"{Label} ({Unit})";

    public string ValueText => Value.ToString(Format, CultureInfo.InvariantCulture);

    partial void OnValueChanged(double value)
    {
        OnPropertyChanged(nameof(BoxValue));
        OnPropertyChanged(nameof(ValueText));
        Changed?.Invoke(this);
    }

    public void Reset() => Value = Default;
}
