using System.Globalization;
using Avalonia.Data.Converters;

namespace Moss.App.Controls;

/// <summary>Opacidad de un texto según esté activo (1) o no (0,45), para los nombres de los parámetros.</summary>
public sealed class BoolOpacity : IValueConverter
{
    public static readonly BoolOpacity Instance = new();

    public object Convert(object? value, Type targetType, object? parameter, CultureInfo culture) =>
        value is true ? 1.0 : 0.45;

    public object ConvertBack(object? value, Type targetType, object? parameter, CultureInfo culture) =>
        throw new NotSupportedException();
}
