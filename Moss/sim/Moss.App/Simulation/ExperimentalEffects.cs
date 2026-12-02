namespace Moss.App.Simulation;

/// <summary>Parámetros de la medida simulada (los de la ventana «Interactive» del original).</summary>
public sealed record EffectParameters(
    double SourceCounts = 1e5,      // cuentas por canal fuera de resonancia, N₀
    double Background = 2000,       // cuentas de fondo por canal, B
    double InstrumentNoise = 0,     // ruido gaussiano añadido a la transmisión
    double ChannelSigma = 0.01,     // dispersión de la eficiencia entre canales
    double Drift = 0.01,            // amplitud de la deriva (un periodo a lo largo del espectro)
    double Nonlinearity = 0.0002,   // c en v_real = v + c·v³ (mm/s)⁻²
    double Geometric = 0.0005,      // g en el factor 1 − g·v_real² (mm/s)⁻²
    int Seed = 42);

/// <summary>
/// Efectos experimentales de la ventana «Interactive» de Interactive_Moss
/// (<c>calcular_espectro</c> de <c>InteractiveSpectrum.py</c>): un posprocesado del espectro ideal
/// que lo convierte en una medida.
/// <list type="number">
/// <item>No linealidad del transductor: en el canal de velocidad nominal v la fuente se mueve a
/// v_real = v + c·v³, así que se mide I(v_real).</item>
/// <item>Eficiencia de cada canal: 1 + σ·N(0, 1).</item>
/// <item>Deriva: 1 + a·sin(2π k / n), un periodo a lo largo de los n canales.</item>
/// <item>Efecto geométrico (ángulo sólido): 1 − g·v_real².</item>
/// <item>Cuentas: Poisson de N₀·I·(geometría)·(canal)·(deriva) + B; transmisión = cuentas / (N₀ + B),
/// más un ruido instrumental gaussiano.</item>
/// </list>
/// Con la semilla fija, mover un control no cambia el ruido, solo el espectro. Diferencia con el
/// original: allí la curva se dibujaba frente a v_real, con lo que la no linealidad no se veía; aquí
/// se dibuja frente a la velocidad nominal, como la registra el multicanal. El generador es el de
/// .NET, no el de NumPy: con la misma semilla el ruido no es el mismo número a número.
/// </summary>
public static class ExperimentalEffects
{
    public static double[] Apply(double[] velocity, double[] intensity, EffectParameters p)
    {
        int n = intensity.Length;
        var rng = new Random(p.Seed);
        var result = new double[n];
        double norm = p.SourceCounts + p.Background;
        // Las velocidades pueden no estar ordenadas (canales de una onda triangular): se interpola
        // sobre una copia ordenada
        var (vs, ys) = Sorted(velocity, intensity);
        for (int k = 0; k < n; k++)
        {
            double v = velocity[k];
            double vReal = v + p.Nonlinearity * v * v * v;
            double ideal = Interpolate(vs, ys, vReal);
            double channel = 1 + p.ChannelSigma * Gaussian(rng);
            double drift = 1 + p.Drift * Math.Sin(2 * Math.PI * k / n);
            double geometric = 1 - p.Geometric * vReal * vReal;
            double expected = Math.Max(0, p.SourceCounts * ideal * geometric * channel * drift + p.Background);
            double counts = Poisson(rng, expected);
            result[k] = (norm > 0 ? counts / norm : 0) + p.InstrumentNoise * Gaussian(rng);
        }
        return result;
    }

    private static (double[] V, double[] Y) Sorted(double[] v, double[] y)
    {
        bool ascending = true;
        for (int i = 1; i < v.Length && ascending; i++) ascending = v[i] >= v[i - 1];
        if (ascending) return (v, y);
        var idx = Enumerable.Range(0, v.Length).OrderBy(i => v[i]).ToArray();
        return (idx.Select(i => v[i]).ToArray(), idx.Select(i => y[i]).ToArray());
    }

    /// <summary>Interpolación lineal; fuera del intervalo, el valor del extremo (como np.interp).</summary>
    public static double Interpolate(double[] x, double[] y, double at)
    {
        if (x.Length == 0) return double.NaN;
        if (at <= x[0]) return y[0];
        if (at >= x[^1]) return y[^1];
        int lo = 0, hi = x.Length - 1;
        while (hi - lo > 1)
        {
            int mid = (lo + hi) / 2;
            if (x[mid] <= at) lo = mid; else hi = mid;
        }
        double t = x[hi] > x[lo] ? (at - x[lo]) / (x[hi] - x[lo]) : 0;
        return y[lo] + t * (y[hi] - y[lo]);
    }

    private static double Gaussian(Random rng)
    {
        double u1 = 1.0 - rng.NextDouble(), u2 = rng.NextDouble();
        return Math.Sqrt(-2 * Math.Log(u1)) * Math.Cos(2 * Math.PI * u2);
    }

    /// <summary>
    /// Número de Poisson de media λ: por productos de uniformes si λ &lt; 10 y, si no, por rechazo
    /// transformado (PTRS, Hörmann 1993), exacto para cualquier λ.
    /// </summary>
    public static double Poisson(Random rng, double lambda)
    {
        if (lambda <= 0) return 0;
        if (lambda < 10)
        {
            double limit = Math.Exp(-lambda), prod = rng.NextDouble();
            int k = 0;
            while (prod > limit) { k++; prod *= rng.NextDouble(); }
            return k;
        }
        double slam = Math.Sqrt(lambda), loglam = Math.Log(lambda);
        double b = 0.931 + 2.53 * slam, a = -0.059 + 0.02483 * b;
        double invalpha = 1.1239 + 1.1328 / (b - 3.4), vr = 0.9277 - 3.6224 / (b - 2);
        while (true)
        {
            double u = rng.NextDouble() - 0.5, v = rng.NextDouble();
            double us = 0.5 - Math.Abs(u);
            double k = Math.Floor((2 * a / us + b) * u + lambda + 0.43);
            if (us >= 0.07 && v <= vr) return k;
            if (k < 0 || (us < 0.013 && v > us)) continue;
            if (Math.Log(v) + Math.Log(invalpha) - Math.Log(a / (us * us) + b)
                <= -lambda + k * loglam - LogFactorial(k))
                return k;
        }
    }

    private static double LogFactorial(double k)
    {
        if (k < 2) return 0;
        // Stirling con corrección: error < 1e-10 a partir de k = 10
        if (k >= 10)
            return (k + 0.5) * Math.Log(k) - k + 0.5 * Math.Log(2 * Math.PI) + 1 / (12 * k) - 1 / (360 * k * k * k);
        double s = 0;
        for (int i = 2; i <= (int)k; i++) s += Math.Log(i);
        return s;
    }
}
