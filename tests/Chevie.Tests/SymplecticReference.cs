using System.Text.Json;

namespace Chevie.Tests;

internal static class SymplecticReference
{
    internal sealed record Green(int Dimension, string[] RowNames, string[] ColumnNames, int[][] RowPartitions,
        int[][][] RowBipartitions, int[][] ColumnPartitions, int[][] Classes, JsonElement[] ClassSizes,
        JsonElement[][] Values, int[][]? EpsilonZeroParts = null);

    internal sealed record Characters(int Dimension, string[] RowNames, int[][] RowPartitions,
        int[][][] RowSymbols, JsonElement[][] Values);

    internal static readonly Green[] Tables = Load<Green>("sp-green.json");
    internal static readonly Green[] Similitudes = Load<Green>("gsp-green.json");
    internal static readonly Green[] CharacteristicTwo = Load<Green>("sp-green-p2.json");
    internal static readonly Characters[] Restrictions = Load<Characters>("sp-unipotent.json");
    internal static readonly Characters[] SimilitudeRestrictions = Load<Characters>("gsp-unipotent.json");
    internal static readonly Characters[] CharacteristicTwoRestrictions = Load<Characters>("sp-unipotent-p2.json");

    private static T[] Load<T>(string file) => JsonSerializer.Deserialize<T[]>(
        File.ReadAllText(Path.Combine(AppContext.BaseDirectory, "Fixtures", file)),
        new JsonSerializerOptions { PropertyNamingPolicy = JsonNamingPolicy.CamelCase })!;

    internal static LaurentPolynomial Decode(JsonElement terms)
    {
        var n = terms.GetArrayLength();
        if (n == 0) return LaurentPolynomial.Zero;
        var coefficients = new Rational[terms[n - 1][0].GetInt32() + 1];
        foreach (var term in terms.EnumerateArray())
            coefficients[term[0].GetInt32()] = Rational.Parse(term[1].GetString()!);
        return new LaurentPolynomial(coefficients);
    }
}
