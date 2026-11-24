namespace BecSim.Simulation;

/// <summary>Historial de vectores de observables (seguro entre hilos).</summary>
public sealed class History
{
    private readonly object _gate = new();
    private readonly List<double[]> _rows = new();
    private readonly int _capacity;
    private long _version;

    public History(int capacity = 60000) => _capacity = capacity;

    /// <summary>Incrementa cada vez que cambia el contenido (para refresco de gráficas).</summary>
    public long Version => Interlocked.Read(ref _version);

    public void Add(double[] row)
    {
        lock (_gate)
        {
            if (_rows.Count >= _capacity)
            {
                // diezmado: conserva una de cada dos muestras antiguas
                var kept = new List<double[]>(_capacity / 2 + 1);
                for (int i = 0; i < _rows.Count; i += 2) kept.Add(_rows[i]);
                _rows.Clear();
                _rows.AddRange(kept);
            }
            _rows.Add(row);
        }
        Interlocked.Increment(ref _version);
    }

    public void Clear()
    {
        lock (_gate) _rows.Clear();
        Interlocked.Increment(ref _version);
    }

    public int Count { get { lock (_gate) return _rows.Count; } }

    /// <summary>Extrae dos columnas (x, y) omitiendo valores no finitos.</summary>
    public (double[] x, double[] y) Columns(int xi, int yi, double? xMinWindow = null)
    {
        lock (_gate)
        {
            var xs = new List<double>(_rows.Count);
            var ys = new List<double>(_rows.Count);
            foreach (var r in _rows)
            {
                double x = r[xi], y = r[yi];
                if (!double.IsFinite(x) || !double.IsFinite(y)) continue;
                if (xMinWindow.HasValue && x < xMinWindow.Value) continue;
                xs.Add(x);
                ys.Add(y);
            }
            return (xs.ToArray(), ys.ToArray());
        }
    }

    public double[]? Last { get { lock (_gate) return _rows.Count > 0 ? _rows[^1] : null; } }
}
