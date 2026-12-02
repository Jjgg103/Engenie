using System.Globalization;
using CommunityToolkit.Mvvm.ComponentModel;

namespace Moss.App.ViewModels;

/// <summary>
/// Una fila del editor de componentes (la <c>Fila</c> de <c>EditorComponentes.java</c>): nombre,
/// deslizador, valor y, si se puede ajustar, la casilla «libre». El deslizador recorre un intervalo
/// alrededor del valor de la componente elegida; en la casilla numérica se puede escribir cualquier
/// valor, y el intervalo se amplía. Un parámetro ligado a otra componente queda desactivado.
/// </summary>
public sealed partial class EditorParameter : ObservableObject
{
    private static readonly CultureInfo Inv = CultureInfo.InvariantCulture;
    private bool _showing;

    public EditorParameter(string? key, string label, string unit, string format, double step, string? help = null)
    {
        Key = key;
        _label = label;
        _unit = unit;
        Format = format;
        Step = step;
        _help = help;
    }

    /// <summary>Clave del parámetro para «libre» y «Ligar» (null si no se ajusta).</summary>
    public string? Key { get; }
    public string Format { get; }
    public double Step { get; }
    public decimal StepBox => (decimal)Step;

    [ObservableProperty] private string _label;
    [ObservableProperty] private string _unit;
    [ObservableProperty] private string? _help;
    [ObservableProperty] private double _minimum;
    [ObservableProperty] private double _maximum = 1;
    [ObservableProperty] private double _value;
    [ObservableProperty] private bool _isVisible = true;
    [ObservableProperty] private bool _enabled = true;
    [ObservableProperty] private bool _isFree;
    [ObservableProperty] private string? _linkedText;
    [ObservableProperty] private bool _showFree = true;

    public bool CanFree => Key != null && ShowFree;
    public bool IsLinked => LinkedText != null;
    public bool IsEnabled => Enabled && !IsLinked;
    public string Title => string.IsNullOrEmpty(Unit) ? Label : $"{Label} ({Unit})";
    public string? Tip => LinkedText ?? Help;

    /// <summary>Un cambio hecho por el usuario (no por <see cref="Show"/>).</summary>
    public event Action<double>? Changed;

    /// <summary>El usuario marcó o desmarcó «libre».</summary>
    public event Action<bool>? FreeChanged;

    public decimal? BoxValue
    {
        get => (decimal)Math.Round(Value, 6);
        set
        {
            if (value is not { } d) return;
            double x = (double)d;
            if (Math.Abs(x - Value) < 1e-12 * Math.Max(1, Math.Abs(x))) return;
            if (x < Minimum || x > Maximum)
            {
                // Fuera del intervalo: se amplía un 25 % más allá del valor escrito, como en el original
                double width = Maximum - Minimum;
                _showing = true;
                if (x < Minimum) Minimum = x - 0.25 * width;
                if (x > Maximum) Maximum = x + 0.25 * width;
                _showing = false;
            }
            Value = x;
        }
    }

    /// <summary>Pone el valor y el intervalo del deslizador sin avisar del cambio.</summary>
    public void Show(double value, double from, double to)
    {
        if (double.IsNaN(value)) value = 0;
        double min = Math.Min(from, value), max = Math.Max(to, value);
        if (max <= min) max = min + 1;
        _showing = true;
        // Primero se ensancha y después se estrecha: el deslizador nunca recorta el valor
        Minimum = Math.Min(Minimum, min);
        Maximum = Math.Max(Maximum, max);
        Value = value;
        Minimum = min;
        Maximum = max;
        _showing = false;
        OnPropertyChanged(nameof(BoxValue));
    }

    /// <summary>Pone el valor sin cambiar el intervalo (salvo para que quepa) y sin avisar.</summary>
    public void ShowValue(double value) => Show(value, Minimum, Maximum);

    /// <summary>Marca «libre» sin avisar.</summary>
    public void ShowFreeState(bool free)
    {
        _showing = true;
        IsFree = free;
        _showing = false;
    }

    public string ValueText => Value.ToString(Format, Inv);

    partial void OnValueChanged(double value)
    {
        OnPropertyChanged(nameof(BoxValue));
        OnPropertyChanged(nameof(ValueText));
        if (!_showing) Changed?.Invoke(value);
    }

    partial void OnIsFreeChanged(bool value)
    {
        if (!_showing) FreeChanged?.Invoke(value);
    }

    partial void OnLabelChanged(string value) => OnPropertyChanged(nameof(Title));
    partial void OnUnitChanged(string value) => OnPropertyChanged(nameof(Title));
    partial void OnHelpChanged(string? value) => OnPropertyChanged(nameof(Tip));
    partial void OnShowFreeChanged(bool value) => OnPropertyChanged(nameof(CanFree));
    partial void OnEnabledChanged(bool value) => OnPropertyChanged(nameof(IsEnabled));

    partial void OnLinkedTextChanged(string? value)
    {
        OnPropertyChanged(nameof(IsLinked));
        OnPropertyChanged(nameof(IsEnabled));
        OnPropertyChanged(nameof(Tip));
    }
}
