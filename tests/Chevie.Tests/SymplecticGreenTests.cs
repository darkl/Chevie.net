using System.Text.Json;
using Chevie;

namespace Chevie.Tests;

public class SymplecticGreenTests
{
    private sealed record Reference(int Dimension, string[] RowNames, string[] ColumnNames, int[][] RowPartitions,
        int[][][] RowBipartitions, int[][] ColumnPartitions, int[][] Classes, JsonElement[] ClassSizes,
        JsonElement[][] Values);

    private static readonly Reference[] Tables = JsonSerializer.Deserialize<Reference[]>(
        File.ReadAllText(Path.Combine(AppContext.BaseDirectory, "Fixtures", "sp-green.json")),
        new JsonSerializerOptions { PropertyNamingPolicy = JsonNamingPolicy.CamelCase })!;

    private static LaurentPolynomial Decode(JsonElement terms)
    {
        var n = terms.GetArrayLength();
        if (n == 0) return LaurentPolynomial.Zero;
        var coefficients = new Rational[terms[n - 1][0].GetInt32() + 1];
        foreach (var term in terms.EnumerateArray())
            coefficients[term[0].GetInt32()] = Rational.Parse(term[1].GetString()!);
        return new LaurentPolynomial(coefficients);
    }

    [Theory]
    [InlineData(2)] [InlineData(4)] [InlineData(6)] [InlineData(8)] [InlineData(10)] [InlineData(12)]
    public void MatchesEveryGeneralizedRowAndRationalClass(int dimension)
    {
        var reference = Tables.Single(t => t.Dimension == dimension);
        var table = GreenTable.Sp(dimension);
        Assert.Equal(reference.RowNames, table.RowNames);
        Assert.Equal(reference.ColumnNames, table.ColumnNames);
        Assert.Equal(reference.RowBipartitions.Length, table.RowBipartitions.Count);
        Assert.Equal(reference.ClassSizes.Select(Decode), table.ClassSizes);
        for (var j = 0; j < reference.Classes.Length; j++)
        {
            var pair = reference.Classes[j];
            Assert.Equal((pair[0], pair[1]), table.Classes[j]);
            Assert.Equal(reference.ColumnPartitions[j], table.ColumnPartitions[j]);
        }
        for (var i = 0; i < reference.Values.Length; i++)
        {
            Assert.Equal(reference.RowPartitions[i], table.RowPartitions[i]);
            if (dimension > 2)
            {
                Assert.Equal(reference.RowBipartitions[i][0], table.RowBipartitions[i].Positive);
                Assert.Equal(reference.RowBipartitions[i][1], table.RowBipartitions[i].Negative);
            }
            for (var j = 0; j < reference.Values[i].Length; j++)
            {
                var expected = Decode(reference.Values[i][j]);
                var actual = table[i, j].InV;
                Assert.True(expected == actual, $"Sp({dimension}) [{i},{j}] expected {expected}, got {actual}");
            }
        }
        Assert.Equal(LaurentPolynomial.Variable.Pow(dimension * (dimension / 2)),
            table.ClassSizes.Aggregate(LaurentPolynomial.Zero, (sum, p) => sum + p));
    }

    [Fact]
    public void ComponentCharactersSeparateClassesAndGiveOppositeHalfPowers()
    {
        var table = GreenTable.Sp(4);
        Assert.Equal("22(11)", table.ColumnNames[0]);
        Assert.Equal("22(2)", table.ColumnNames[1]);
        Assert.NotEqual(table.ClassSizes[0], table.ClassSizes[1]);
        Assert.Equal(new Rational(1, 2), table.ClassSizes[0][5]);
        Assert.Equal(new Rational(-1, 2), table.ClassSizes[1][5]);
        Assert.Equal("v", table[5, 5].ToString());
        Assert.Equal("-v", table[5, 6].ToString());
        Assert.Equal(new Rational(3), table[5, 5].InV.Evaluate(3));
        Assert.Equal("v^5 + v^3", table[5, 3].ToString());
    }

    [Theory]
    [InlineData(-2)] [InlineData(0)] [InlineData(1)] [InlineData(5)]
    public void RequiresPositiveEvenDimension(int dimension) =>
        Assert.Throws<ArgumentOutOfRangeException>(() => GreenTable.Sp(dimension));
}
