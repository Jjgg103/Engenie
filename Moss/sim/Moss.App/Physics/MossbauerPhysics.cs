namespace Moss.App.Physics;

/// <summary>
/// Modelos de los controles físicos, port de <c>FisicaMossbauer.java</c> de Interactive_Moss (mismas
/// fórmulas que <c>nexus.theory</c>): factor de Lamb–Mössbauer y desplazamiento Doppler de segundo
/// orden en el modelo de Debye, imanación de campo medio (Brillouin) y relación entre las áreas de
/// los picos y la orientación respecto al haz.
/// </summary>
public static class MossbauerPhysics
{
    private const double C = 299792458.0;            // m/s
    private const double KbEv = 8.617333262e-5;      // eV/K
    private const double KbJ = 1.380649e-23;         // J/K
    private const double UEv = 931.49410242e6;       // energía en reposo de 1 u (eV)
    private const double UKg = 1.66053906660e-27;    // kg

    /// <summary>
    /// Factor de Lamb–Mössbauer en el modelo de Debye:
    /// f = exp(−(6 E_R / k θ) [1/4 + (T/θ)² ∫₀^{θ/T} x/(eˣ−1) dx]), con E_R = E² / 2Mc².
    /// </summary>
    public static double LambMoessbauer(double temperature, double debye, double energyEv, double massU)
    {
        double recoil = energyEv * energyEv / (2.0 * massU * UEv);
        double r = temperature / debye;
        double term = 0.25;
        if (r > 0) term += r * r * Integral(1, 1.0 / r);
        return Math.Exp(-6.0 * recoil / (KbEv * debye) * term);
    }

    /// <summary>
    /// Desplazamiento Doppler de segundo orden en el modelo de Debye (mm/s):
    /// δ = −(9 k θ / 16 M c) [1 + 8 (T/θ)⁴ ∫₀^{θ/T} x³/(eˣ−1) dx].
    /// </summary>
    public static double SecondOrderDoppler(double temperature, double debye, double massU)
    {
        double r = temperature / debye;
        double term = 1.0;
        if (r > 0) term += 8.0 * Math.Pow(r, 4) * Integral(3, 1.0 / r);
        return -9.0 * KbJ * debye / (16.0 * massU * UKg * C) * term * 1000.0;
    }

    /// <summary>
    /// Imanación reducida M(T)/M(0) de campo medio: solución de m = B_S(3S/(S+1) · T_c/T · m).
    /// Vale 1 a 0 K y 0 a partir de la temperatura de orden.
    /// </summary>
    public static double ReducedMagnetization(double temperature, double orderTemperature, double spin)
    {
        if (spin <= 0 || temperature >= orderTemperature) return 0.0;
        if (temperature <= 0) return 1.0;
        double a = 3.0 * spin / (spin + 1.0) * orderTemperature / temperature;
        // g(m) = B_S(a m) − m es positiva cerca de 0 y negativa en 1: bisección
        double lo = 1e-12, hi = 1.0;
        for (int i = 0; i < 100; i++)
        {
            double m = 0.5 * (lo + hi);
            if (Brillouin(spin, a * m) > m) lo = m; else hi = m;
        }
        return 0.5 * (lo + hi);
    }

    // ───── Áreas de los picos (transición dipolar 1/2 → 3/2, como en ⁵⁷Fe, en muestra delgada) ─────

    /// <summary>
    /// Razón A2/A3 del sextete con el campo hiperfino a θ grados del haz: x = 4 sin²θ / (1 + cos²θ).
    /// Vale 0 a 0°, 2 a 54,7° (como un polvo) y 4 a 90°.
    /// </summary>
    public static double SextetRatio(double thetaDeg)
    {
        double c2 = Math.Pow(Math.Cos(thetaDeg * Math.PI / 180), 2);
        return 4.0 * (1.0 - c2) / (1.0 + c2);
    }

    /// <summary>Ángulo (0 a 90°) que da la razón A2/A3 x: cos²θ = (4 − x) / (4 + x).</summary>
    public static double SextetAngle(double ratio)
    {
        double x = Math.Clamp(ratio, 0.0, 4.0);
        return Math.Acos(Math.Sqrt((4.0 - x) / (4.0 + x))) * 180 / Math.PI;
    }

    /// <summary>
    /// Ángulo β (0 a 90°) entre el eje principal del EFG (η = 0) y el haz que da la razón A+/A− del
    /// doblete, con A+ la línea ±3/2: r = 3 (1 + cos²β) / (5 − 3 cos²β), de 0,6 a 90° a 3 a 0°.
    /// </summary>
    public static double DoubletAngle(double ratio)
    {
        double r = Math.Clamp(ratio, 0.6, 3.0);
        double c2 = (5.0 * r - 3.0) / (3.0 * (1.0 + r));
        return Math.Acos(Math.Sqrt(Math.Clamp(c2, 0.0, 1.0))) * 180 / Math.PI;
    }

    /// <summary>Razón A+/A− del doblete con el EFG a β grados del haz (inversa de <see cref="DoubletAngle"/>).</summary>
    public static double DoubletRatio(double betaDeg)
    {
        double c2 = Math.Pow(Math.Cos(betaDeg * Math.PI / 180), 2);
        return 3.0 * (1.0 + c2) / (5.0 - 3.0 * c2);
    }

    private static double Brillouin(double s, double x)
    {
        double c1 = (2 * s + 1) / (2 * s);
        double c2 = 1 / (2 * s);
        return c1 * Coth(c1 * x) - c2 * Coth(c2 * x);
    }

    // Para x pequeño, coth(x) ≈ 1/x + x/3 evita la cancelación numérica
    private static double Coth(double x) => Math.Abs(x) < 1e-6 ? 1 / x + x / 3 : 1 / Math.Tanh(x);

    // ∫₀^límite xⁿ/(eˣ−1) dx por Simpson. Por encima de x = 60 el integrando es despreciable.
    private static double Integral(int n, double limit)
    {
        double b = Math.Min(limit, 60.0);
        const int steps = 2000;
        double h = b / steps;
        double sum = Integrand(n, 0) + Integrand(n, b);
        for (int i = 1; i < steps; i++) sum += Integrand(n, i * h) * (i % 2 == 0 ? 2 : 4);
        return sum * h / 3;
    }

    private static double Integrand(int n, double x)
    {
        if (x == 0) return n == 1 ? 1.0 : 0.0;   // límite de xⁿ/(eˣ−1) en 0
        return Math.Pow(x, n) / double.ExpM1(x);
    }
}
