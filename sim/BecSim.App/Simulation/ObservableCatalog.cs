using BecSim.Interop;

namespace BecSim.Simulation;

/// <summary>Descripción de un parámetro físico graficable.</summary>
public sealed record ObservableDescriptor(Obs Index, string Name, string Unit, Obs? Reference = null)
{
    public string Label => string.IsNullOrEmpty(Unit) ? Name : $"{Name}  [{Unit}]";
    public override string ToString() => Name;
}

/// <summary>Entradas del selector de V-Plot: series temporales o distribuciones instantáneas.</summary>
public sealed record PlotChoice(string Title, ObservableDescriptor? Observable, DistributionKind? Distribution)
{
    public override string ToString() => Title;
}

public static class ObservableCatalog
{
    /// <summary>Observables en el orden en que aparecen en V-Plot (la temperatura primero).</summary>
    public static IReadOnlyList<ObservableDescriptor> All { get; } = Build();

    private static List<ObservableDescriptor> Build()
    {
        // Nombres y unidades vienen del motor; se añaden referencias del límite termodinámico.
        var refs = new Dictionary<Obs, Obs>
        {
            [Obs.Eta0] = Obs.Eta0TL,
            [Obs.EPerN] = Obs.EPerNTL,
            [Obs.CvPerN] = Obs.CPerNTL,
            [Obs.Psd] = Obs.PsdC,
        };
        var order = new[]
        {
            Obs.Tau, Obs.TOverTc, Obs.Eta0, Obs.N0, Obs.Nex, Obs.Mu, Obs.Alpha, Obs.Z,
            Obs.E, Obs.EPerN, Obs.S, Obs.SPerN, Obs.F, Obs.P, Obs.Cv, Obs.CvPerN,
            Obs.KappaT, Obs.DmuDT, Obs.VarN0, Obs.DN0, Obs.DN0Rel, Obs.NsFrac, Obs.Nk0, Obs.Psd, Obs.PsdC,
            Obs.Vortices, Obs.TauBKT, Obs.MeanCycle, Obs.PiLong,
            Obs.ChiMB0, Obs.Acceptance, Obs.SumCheck, Obs.Eta0TL, Obs.EPerNTL, Obs.CPerNTL,
            Obs.TauC, Obs.TauCInf, Obs.Levels, Obs.Time,
        };
        var list = new List<ObservableDescriptor>();
        foreach (var o in order)
        {
            string name, unit;
            try
            {
                BecNative.EnsureLoaded();
                name = BecNative.Str(BecNative.bec_observable_name((int)o));
                unit = BecNative.Str(BecNative.bec_observable_unit((int)o));
            }
            catch (Exception)
            {
                name = o.ToString(); unit = "";
            }
            list.Add(new ObservableDescriptor(o, name, unit, refs.TryGetValue(o, out var r) ? r : null));
        }
        return list;
    }

    public static ObservableDescriptor Get(Obs o) => All.First(d => d.Index == o);

    public static IReadOnlyList<PlotChoice> PlotChoices { get; } =
        All.Select(d => new PlotChoice(d.Name, d, null))
           .Concat(new[]
           {
               new PlotChoice("Distribución P(N₀) (instantánea)", null, DistributionKind.N0),
               new PlotChoice("Ocupación por nivel 𝒩(ε) vs Maxwell–Boltzmann", null, DistributionKind.Levels),
               new PlotChoice("Ciclos de permutación P_N(ℓ)", null, DistributionKind.Cycles),
           }).ToList();
}
