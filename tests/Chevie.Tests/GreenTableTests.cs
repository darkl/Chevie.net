using System.Text.Json;
using Chevie;

namespace Chevie.Tests;

public class GreenTableTests
{
    private sealed record Reference(int N, string[] RowNames, string[] ColumnNames,
        int[][] RowPartitions, int[][] ColumnPartitions, string[][] ClassSizes, string[][][] Values);

    private static readonly Reference[] Tables = JsonSerializer.Deserialize<Reference[]>(
        File.ReadAllText(Path.Combine(AppContext.BaseDirectory, "Fixtures", "gl-green.json")),
        new JsonSerializerOptions { PropertyNamingPolicy = JsonNamingPolicy.CamelCase })!;

    private static LaurentPolynomial Polynomial(string[] coefficients) =>
        new(coefficients.Select(Rational.Parse));

    [Theory]
    [InlineData(1)] [InlineData(2)] [InlineData(3)] [InlineData(4)] [InlineData(5)]
    [InlineData(6)] [InlineData(7)] [InlineData(8)] [InlineData(9)] [InlineData(10)]
    public void MatchesEverySymbolicCoefficientAndAxis(int n)
    {
        var expected = Tables.Single(t => t.N == n);
        var actual = GreenTable.GL(n);
        Assert.Equal(expected.RowNames, actual.RowNames);
        Assert.Equal(expected.ColumnNames, actual.ColumnNames);
        Assert.Equal(expected.RowPartitions.Length, actual.RowPartitions.Count);
        Assert.Equal(expected.ColumnPartitions.Length, actual.ColumnPartitions.Count);
        Assert.Equal(expected.ClassSizes.Select(Polynomial), actual.ClassSizes);
        for (var i = 0; i < expected.Values.Length; i++)
        {
            Assert.Equal(expected.RowPartitions[i], actual.RowPartitions[i]);
            Assert.Equal(expected.ColumnPartitions[i], actual.ColumnPartitions[i]);
            for (var j = 0; j < expected.Values[i].Length; j++)
            {
                var value = Polynomial(expected.Values[i][j]);
                Assert.True(value == actual[i, j], $"GL({n}) [{i}, {j}] expected {value}, got {actual[i, j]}");
            }
        }
    }

    [Fact]
    public void BeyondFixturesMatchesFlagCountAndTotalUnipotentCount()
    {
        var table = GreenTable.GL(11);
        var weyl = CoxeterGroup.A(10);
        Assert.Equal(56, table.RowPartitions.Count);
        Assert.Equal(weyl.PoincarePolynomial, table[0, 0]);
        Assert.Equal(LaurentPolynomial.Variable.Pow(2 * weyl.PositiveRootCount),
            table.ClassSizes.Aggregate(LaurentPolynomial.Zero, (sum, size) => sum + size));
        for (var i = 0; i < table.RowPartitions.Count; i++)
            Assert.Equal(LaurentPolynomial.One, table[i, table.ColumnPartitions.Count - 1]);
    }

    [Theory]
    [InlineData(0)] [InlineData(-1)]
    public void RequiresPositiveDimension(int n) =>
        Assert.Throws<ArgumentOutOfRangeException>(() => GreenTable.GL(n));

    [Fact]
    public void SpecializesSignedValuesAndProtectsAxisLabels()
    {
        var table = GreenTable.GL(3);
        Assert.Equal(new Rational(-7), table[1, 0].Evaluate(2));
        Assert.Throws<NotSupportedException>(() => ((IList<int>)table.RowPartitions[0])[0] = 9);
        Assert.Throws<NotSupportedException>(() => ((IList<string>)table.ColumnNames)[0] = "invalid");
    }
}
