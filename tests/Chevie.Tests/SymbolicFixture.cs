using System.Text.Json;

namespace Chevie.Tests;

// Keep input labels and expected values in the reference order. The JSON
// contains coefficients from the constant term upwards, including zeros.
internal static class SymbolicFixture
{
    private static readonly JsonSerializerOptions Options = new() { PropertyNamingPolicy = JsonNamingPolicy.CamelCase };

    internal static T[] Read<T>(string file)
    {
        using var input = File.OpenRead(Path.Combine(AppContext.BaseDirectory, "Fixtures", file));
        var cases = JsonSerializer.Deserialize<T[]>(input, Options);
        return cases is { Length: > 0 } ? cases : throw new InvalidDataException($"No cases in {file}.");
    }

    internal static LaurentPolynomial Polynomial(string[] coefficients) => new(coefficients.Select(Rational.Parse));

    internal sealed record Exact(int Order, string[] Coefficients)
    {
        internal Cyclotomic Number() => new(Order, Coefficients.Select(Rational.Parse));
    }

    internal static int SpRoot(string root) => root switch
    {
        "plus" => 1,
        "minus" => -1,
        _ => throw new InvalidDataException($"Unknown symplectic root '{root}'.")
    };
}
