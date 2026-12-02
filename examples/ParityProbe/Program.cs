using System.Text.Json;
using Chevie;

var results = new List<object>();
foreach (var n in new[] { 1, 2, 3, 4, 5, 6, 7, 8, 10, 12 })
{
    var root = Cyclotomic.RootOfUnity(n);
    for (var k = -n; k <= n; k++)
    {
        var value = root.Pow(k);
        results.Add(new { n, k, conductor = value.Conductor, coefficients = value.Coefficients.Select(c => c.ToString()) });
    }
}
Console.WriteLine(JsonSerializer.Serialize(results));
