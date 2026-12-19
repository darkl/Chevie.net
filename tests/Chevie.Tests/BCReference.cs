using System.Text.Json;

namespace Chevie.Tests;

internal static class BCReference
{
    internal sealed record Green(int Dimension, string[] RowNames, string[] ColumnNames, int[][] RowPartitions,
        int[][][] RowBipartitions, int[][] ColumnPartitions, int[][] Classes, JsonElement[] ClassSizes,
        JsonElement[][] Values, int[][]? EpsilonZeroParts = null, int?[]? RowDegeneracies = null);

    internal sealed record Characters(int Dimension, string[] RowNames, int[][] RowPartitions,
        int[][][] RowSymbols, JsonElement[][] Values, int?[]? RowDegeneracies = null);

    internal static readonly Green[] NonsplitOrthogonal = Load<Green>("so-minus-green.json");
    internal static readonly Green[] EvenOrthogonal = Load<Green>("so-plus-green.json");
    internal static readonly Green[] EvenOrthogonalCharacteristicTwo = Load<Green>("so-plus-green-p2.json");
    internal static readonly Green[] OddOrthogonal = Load<Green>("so-odd-green.json");
    internal static readonly Green[] SpinOdd = Load<Green>("spin-odd-green.json");
    internal static readonly Green[] Tables = Load<Green>("sp-green.json");
    internal static readonly Green[] Similitudes = Load<Green>("gsp-green.json");
    internal static readonly Green[] CharacteristicTwo = Load<Green>("sp-green-p2.json");
    internal static readonly Characters[] NonsplitOrthogonalRestrictions = Load<Characters>("so-minus-unipotent.json");
    internal static readonly Characters[] EvenOrthogonalRestrictions = Load<Characters>("so-plus-unipotent.json");
    internal static readonly Characters[] EvenOrthogonalCharacteristicTwoRestrictions = Load<Characters>("so-plus-unipotent-p2.json");
    internal static readonly Characters[] OddOrthogonalRestrictions = Load<Characters>("so-odd-unipotent.json");
    internal static readonly Characters[] SpinOddRestrictions = Load<Characters>("spin-odd-unipotent.json");
    internal static readonly Characters[] Restrictions = Load<Characters>("sp-unipotent.json");
    internal static readonly Characters[] SimilitudeRestrictions = Load<Characters>("gsp-unipotent.json");
    internal static readonly Characters[] CharacteristicTwoRestrictions = Load<Characters>("sp-unipotent-p2.json");

    private static T[] Load<T>(string file) => JsonSerializer.Deserialize<T[]>(
        File.ReadAllText(Path.Combine(AppContext.BaseDirectory, "Fixtures", file)),
        new JsonSerializerOptions { PropertyNamingPolicy = JsonNamingPolicy.CamelCase })!;

    // Both kinds of table use the rational columns recorded in the Green fixture.
    internal static void CheckColumns(Green expected, IReadOnlyList<string> names,
        IReadOnlyList<IReadOnlyList<int>> partitions, IReadOnlyList<(int Geometric, int Component)> classes,
        IReadOnlyList<LaurentPolynomial> sizes, IReadOnlyList<IReadOnlyList<int>>? epsilonZeroParts = null,
        int? positiveRoots = null)
    {
        Assert.Equal(expected.ColumnNames, names);
        Assert.Equal(expected.ClassSizes.Select(Decode), sizes);
        Assert.Equal(expected.Classes.Length, classes.Count);
        Assert.Equal(expected.ColumnPartitions.Length, partitions.Count);
        Assert.Equal(expected.EpsilonZeroParts?.Length ?? 0, epsilonZeroParts?.Count ?? 0);
        for (var j = 0; j < expected.Classes.Length; j++)
        {
            var pair = expected.Classes[j];
            Assert.Equal((pair[0], pair[1]), classes[j]);
            Assert.Equal(expected.ColumnPartitions[j], partitions[j]);
            if (expected.EpsilonZeroParts is not null)
                Assert.Equal(expected.EpsilonZeroParts[j], epsilonZeroParts![j]);
        }
        var rank = expected.Dimension / 2;
        Assert.Equal(LaurentPolynomial.Variable.Pow(2 * (positiveRoots ?? rank * rank)),
            sizes.Aggregate(LaurentPolynomial.Zero, (sum, p) => sum + p));
    }

    internal static void CheckGreenRows(Green expected, IReadOnlyList<string> names,
        IReadOnlyList<IReadOnlyList<int>> partitions,
        IReadOnlyList<(IReadOnlyList<int> Positive, IReadOnlyList<int> Negative)> bipartitions,
        Func<int, int, LaurentPolynomial> value)
    {
        Assert.Equal(expected.RowNames, names);
        Assert.Equal(expected.RowPartitions.Length, partitions.Count);
        Assert.Equal(expected.RowBipartitions.Length, bipartitions.Count);
        for (var i = 0; i < names.Count; i++)
        {
            Assert.Equal(expected.RowPartitions[i], partitions[i]);
            if (expected.RowBipartitions.Length == 0) continue;
            Assert.Equal(expected.RowBipartitions[i][0], bipartitions[i].Positive);
            Assert.Equal(expected.RowBipartitions[i][1], bipartitions[i].Negative);
        }
        CheckValues(expected, names, expected.Values, value);
    }

    internal static void CheckCharacterRows(Characters rows, Green columns, IReadOnlyList<string> names,
        IReadOnlyList<IReadOnlyList<int>> partitions,
        IReadOnlyList<(IReadOnlyList<int> Upper, IReadOnlyList<int> Lower)> symbols,
        Func<int, int, LaurentPolynomial> value)
    {
        Assert.Equal(rows.RowNames, names);
        Assert.Equal(rows.RowSymbols.Length, symbols.Count);
        Assert.Equal(rows.RowPartitions.Length, partitions.Count);
        for (var i = 0; i < names.Count; i++)
        {
            Assert.Equal(rows.RowPartitions[i], partitions[i]);
            if (rows.RowSymbols.Length == 0) continue;
            Assert.Equal(rows.RowSymbols[i][0], symbols[i].Upper);
            Assert.Equal(rows.RowSymbols[i][1], symbols[i].Lower);
        }
        CheckValues(columns, names, rows.Values, value);
    }

    // The caller selects InV for odd-characteristic Sp and Spin Green values and q everywhere else.
    internal static void CheckValues(Green columns, IReadOnlyList<string> names, JsonElement[][] values,
        Func<int, int, LaurentPolynomial> value)
    {
        Assert.Equal(names.Count, values.Length);
        for (var i = 0; i < names.Count; i++)
        {
            Assert.Equal(columns.ColumnNames.Length, values[i].Length);
            for (var j = 0; j < values[i].Length; j++)
            {
                var expected = Decode(values[i][j]);
                var actual = value(i, j);
                Assert.True(expected == actual,
                    $"Dimension {columns.Dimension}, {names[i]} on {columns.ColumnNames[j]} expected {expected}, got {actual}");
            }
        }
    }

    private static LaurentPolynomial Decode(JsonElement terms)
    {
        var n = terms.GetArrayLength();
        if (n == 0) return LaurentPolynomial.Zero;
        var coefficients = new Rational[terms[n - 1][0].GetInt32() + 1];
        foreach (var term in terms.EnumerateArray())
            coefficients[term[0].GetInt32()] = Rational.Parse(term[1].GetString()!);
        return new LaurentPolynomial(coefficients);
    }
}
