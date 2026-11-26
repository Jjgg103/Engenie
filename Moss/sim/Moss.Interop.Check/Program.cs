// Comprobación del binding de C# con el recorrido que hará la interfaz: simular un espectro,
// analizarlo (verificar), cargar el mejor candidato en el editor, mover un control, ajustar y
// cerrar. Termina con código 1 si algo falla.
using System.Diagnostics;
using System.Text.Json;
using System.Text.Json.Nodes;
using Moss.Interop;

int failures = 0;
void Check(bool ok, string name)
{
    Console.WriteLine($"[{(ok ? " OK " : "FAIL")}] {name}");
    if (!ok) failures++;
}

Console.WriteLine($"Motor Mössbauer {MossEngine.Version}");
using var moss = new MossEngine();
Console.WriteLine($"     datos: {moss.DataDirectory}");

var list = moss.Request(new JsonObject { ["command"] = "list" });
Check(list["isotopes"]!.AsObject().ContainsKey("Fe57") && list["materials"]!.AsObject().ContainsKey("Fe2O3"), "list: isótopos y materiales");

// Muestra de α-Fe + hematita (capas gruesas) con ruido de Poisson
JsonNode Layer(string material, double thickness, double isomer, double field, double quadrupole) => new JsonObject
{
    ["material"] = material, ["thickness"] = thickness,
    ["sites"] = new JsonArray(new JsonObject
    {
        ["isomer"] = isomer, ["magnetic_field"] = field, ["quadrupole"] = quadrupole, ["isotropic"] = true,
    }),
};
var spectrum = moss.Request(new JsonObject
{
    ["command"] = "spectrum", ["isotope"] = "Fe57",
    ["velocity"] = new JsonObject { ["min"] = -10, ["max"] = 10, ["channels"] = 512 },
    ["layers"] = new JsonArray(Layer("Fe", 1500, 0.0, 33.0, 0.0), Layer("Fe2O3", 3000, 0.37, 51.7, -0.2)),
});
double[] v = spectrum["velocity"].Deserialize<double[]>()!;
double[] intensity = spectrum["intensity"].Deserialize<double[]>()!;
Check(v.Length == 512 && intensity.Max() < 1.0, "spectrum: 512 canales");
var rng = new Random(7);
double top = intensity.Max();
double[] counts = intensity.Select(x =>
{
    double mean = 1e6 * x / top;   // Poisson con 10⁶ cuentas: gaussiana con la misma media y varianza
    double u1 = 1.0 - rng.NextDouble(), u2 = rng.NextDouble();
    return Math.Round(mean + Math.Sqrt(mean) * Math.Sqrt(-2 * Math.Log(u1)) * Math.Cos(2 * Math.PI * u2));
}).ToArray();

// Verificar (asíncrono, como lo llamará la interfaz)
var sw = Stopwatch.StartNew();
var analysis = await moss.RequestAsync(new JsonObject
{
    ["command"] = "analyze", ["isotope"] = "Fe57",
    ["spectrum"] = new JsonObject { ["velocity"] = JsonSerializer.SerializeToNode(v), ["counts"] = JsonSerializer.SerializeToNode(counts) },
});
var best = analysis["models"]![0]!;
var materials = best["hypotheses"]![0]!["materials"]!.AsArray().Select(m => m!.GetValue<string>()).OrderBy(s => s).ToArray();
Check(analysis["verdict"]!.GetValue<string>() == "si" && materials.SequenceEqual(new[] { "alfa-Fe", "hematita" }),
      $"analyze: {string.Join(" + ", materials)}, veredicto {analysis["verdict"]} ({sw.ElapsedMilliseconds} ms)");

// Cargar el mejor candidato en el editor (refinamiento con el modelo completo)
sw.Restart();
var state = moss.Request(new JsonObject { ["command"] = "session_load", ["analysis"] = analysis.DeepClone(), ["model"] = 1, ["hypothesis"] = 1 });
int session = state["session"]!.GetValue<int>();
var phases = state["refinement"]!["phases"]!.AsArray();
double fractionFe = phases.First(p => p!["name"]!.GetValue<string>() == "alfa-Fe")!["fraction"]!["value"]!.GetValue<double>();
Check(phases.Count == 2 && state["chi2_reduced"]!.GetValue<double>() < 1.2,
      $"session_load: 2 fases, χ²ν {state["chi2_reduced"]!.GetValue<double>():F3}, α-Fe {fractionFe:P1} del hierro ({sw.ElapsedMilliseconds} ms)");

// Mover un control y ajustar
string fieldPath = "/layers/1/sites/0/magnetic_field";
var moved = moss.Request(new JsonObject { ["command"] = "session_set", ["session"] = session, ["values"] = new JsonObject { [fieldPath] = 50.0 } });
Check(moved["chi2_reduced"]!.GetValue<double>() > 5, "session_set: el campo de la hematita a 50 T empeora el ajuste");
var fitted = moss.Request(new JsonObject
{
    ["command"] = "session_fit", ["session"] = session,
    ["parameters"] = new JsonArray(new JsonObject { ["path"] = fieldPath }),
});
double field = fitted["fit"]!["parameters"]![0]!["value"]!.GetValue<double>();
Check(Math.Abs(field - 51.7) < 0.05 && fitted["fit"]!["converged"]!.GetValue<bool>(), $"session_fit: el campo vuelve a {field:F3} T");
moss.Request(new JsonObject { ["command"] = "session_close", ["session"] = session });

// Errores del motor como excepciones
try
{
    moss.Request(new JsonObject { ["command"] = "spectrum", ["layers"] = new JsonArray(new JsonObject { ["material"] = "NoExiste", ["thickness"] = 1 }) });
    Check(false, "error del motor como MossException");
}
catch (MossException e)
{
    Check(e.Message.Contains("NoExiste"), "error del motor como MossException: " + e.Message);
}

Console.WriteLine(failures == 0 ? "\nBinding de C# correcto" : $"\n{failures} fallo(s)");
return failures == 0 ? 0 : 1;
