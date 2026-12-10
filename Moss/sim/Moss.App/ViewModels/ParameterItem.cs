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
        Key = key; Label = label; Unit = unit; _minimum = min; _maximum = max;
        _step = step; Format = format; Help = help;
        _value = value;
        Default = value;
    }

    public string Key { get; }
    public string Label { get; }
    public string Unit { get; }
    public string Format { get; }
    public string? Help { get; }
    public double Default { get; private set; }

    private double _minimum, _maximum, _step;
    public double Minimum => _minimum;
    public double Maximum => _maximum;
    public double Step => _step;

    /// <summary>
    /// Cambia el intervalo, el paso, el valor por defecto y el valor (los anchos en mm/s dependen de
    /// la Γ₀ del isótopo). Avisa con <see cref="Changed"/> una sola vez, si cambia el valor.
    /// </summary>
    public void SetRange(double min, double max, double step, double defaultValue, double value)
    {
        double v = Math.Clamp(value, min, max);
        bool changed = v != _value;
        _value = v;
        _minimum = min; _maximum = max; _step = step;
        Default = defaultValue;
        // Al recibir el intervalo, el deslizador recorta el valor que muestra y lo escribe de vuelta:
        // esas escrituras se ignoran, y luego se avisa del valor nuevo
        _settingRange = true;
        foreach (var name in new[] { nameof(Minimum), nameof(Maximum), nameof(Step), nameof(MinimumBox), nameof(MaximumBox), nameof(StepBox) })
            OnPropertyChanged(name);
        _settingRange = false;
        foreach (var name in new[] { nameof(Value), nameof(BoxValue), nameof(ValueText) }) OnPropertyChanged(name);
        if (changed) Changed?.Invoke(this);
    }

    public decimal MinimumBox => (decimal)Minimum;
    public decimal MaximumBox => (decimal)Maximum;
    public decimal StepBox => (decimal)Step;

    public event Action<ParameterItem>? Changed;

    private double _value;
    private bool _settingRange;

    public double Value
    {
        get => _value;
        set
        {
            if (_settingRange || value.Equals(_value)) return;
            _value = value;
            OnPropertyChanged();
            OnValueChanged(value);
        }
    }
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

    private void OnValueChanged(double value)
    {
        OnPropertyChanged(nameof(BoxValue));
        OnPropertyChanged(nameof(ValueText));
        Changed?.Invoke(this);
    }

    public void Reset() => Value = Default;
}
