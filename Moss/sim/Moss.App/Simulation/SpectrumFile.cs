using System.Globalization;
using System.Text;

namespace Moss.App.Simulation;

/// <summary>
/// Un espectro de un archivo de texto, como lo leía Interactive_Moss: dos columnas o más (velocidad
/// y cuentas; el resto se ignora) o una sola (cuentas por canal). Las líneas que no son números
/// (cabeceras, comentarios) se ignoran.
/// </summary>
public sealed record SpectrumFile(string Path, double[] X, double[] Y, bool PerChannel)
{
    /// <summary>Extensiones de texto con columnas (el diálogo deja elegir también cualquier archivo).</summary>
    public static readonly string[] Extensions = { "txt", "dat", "csv", "tsv", "asc", "prn", "xy", "out", "mos", "moss", "exp" };

    private static readonly char[] Separators = { ' ', '\t', ',', ';' };

    public static SpectrumFile Load(string path)
    {
        // ISO-8859-1 acepta cualquier byte: las cabeceras con tildes de otros programas no fallan
        var lines = File.ReadAllLines(path, Encoding.Latin1);
        var x = new List<double>();
        var y = new List<double>();
        int columns = 0;   // las de la primera línea con datos: el resto debe tener al menos esas
        foreach (var line in lines)
        {
            var values = Numbers(line);
            if (values == null) continue;
            if (columns == 0) columns = Math.Min(values.Length, 2);
            if (values.Length < columns) continue;
            if (columns == 1) { x.Add(x.Count + 1); y.Add(values[0]); }   // canales desde 1
            else { x.Add(values[0]); y.Add(values[1]); }
        }
        if (x.Count < 2)
            throw new InvalidDataException("No se encontraron datos numéricos (hacen falta al menos dos puntos).");
        return new SpectrumFile(path, x.ToArray(), y.ToArray(), columns == 1);
    }

    private static double[]? Numbers(string line)
    {
        var parts = line.Trim().Split(Separators, StringSplitOptions.RemoveEmptyEntries);
        if (parts.Length == 0) return null;
        var v = new double[parts.Length];
        for (int i = 0; i < parts.Length; i++)
            if (!double.TryParse(parts[i], NumberStyles.Float, CultureInfo.InvariantCulture, out v[i])) return null;
        return v;
    }
}
