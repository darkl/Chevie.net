using System.Text.Json;
using Chevie;

namespace Chevie.Tests;

public class GreenTableTests
{
    private sealed record Reference(int N, string[] RowNames, string[] ColumnNames,
        int[][] RowPartitions, int[][] ColumnPartitions, string[][] ClassSizes, string[][][] Values);

    private static Reference[] Load(string file) => JsonSerializer.Deserialize<Reference[]>(
        File.ReadAllText(Path.Combine(AppContext.BaseDirectory, "Fixtures", file)),
        new JsonSerializerOptions { PropertyNamingPolicy = JsonNamingPolicy.CamelCase })!;

    private static readonly Reference[] SplitTables = Load("gl-green.json");
    private static readonly Reference[] UnitaryTables = Load("gu-green.json");

    private static LaurentPolynomial Polynomial(string[] coefficients) =>
        new(coefficients.Select(Rational.Parse));

    [Theory]
    [InlineData(1)] [InlineData(2)] [InlineData(3)] [InlineData(4)] [InlineData(5)]
    [InlineData(6)] [InlineData(7)] [InlineData(8)] [InlineData(9)] [InlineData(10)]
    public void MatchesEverySymbolicCoefficientAndAxis(int n)
        => CheckTable("GL", SplitTables.Single(t => t.N == n), GreenTable.GL(n));

    [Theory]
    [InlineData(1)] [InlineData(2)] [InlineData(3)] [InlineData(4)] [InlineData(5)]
    [InlineData(6)] [InlineData(7)] [InlineData(8)] [InlineData(9)] [InlineData(10)]
    public void UnitaryMatchesEverySymbolicCoefficientAndAxis(int n)
        => CheckTable("GU", UnitaryTables.Single(t => t.N == n), GreenTable.GU(n));

    private static void CheckTable(string family, Reference expected, GreenTable actual)
    {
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
                Assert.True(value == actual[i, j], $"{family}({expected.N}) [{i}, {j}] expected {value}, got {actual[i, j]}");
            }
        }
    }

    [Fact]
    public void UnitaryRankOneRetainsSplitRowSigns()
    {
        var table = GreenTable.GU(2);
        var q = LaurentPolynomial.Variable;
        Assert.Equal(1 + q, table[0, 0]);
        Assert.Equal(1 - q, table[1, 0]);
        Assert.Equal(q.Pow(2) - 1, table.ClassSizes[1]);
    }

    [Fact]
    public void UnitarySignsUseAbsoluteExponentsIncludingClassSizeValuations()
    {
        var table = GreenTable.GU(3);
        var q = LaurentPolynomial.Variable;
        Assert.Equal(1 + q.Pow(3), table[1, 0]);
        Assert.Equal(1 - 2 * q, table[0, 1]);
        Assert.Equal(q.Pow(6) - q.Pow(4) + q.Pow(3) - q, table.ClassSizes[2]);
        Assert.Equal(new Rational(54), table.ClassSizes[2].Evaluate(2));
    }

    [Fact]
    public void UnitaryBeyondFixturesKeepsDistinctTorusAndClassLabels()
    {
        var table = GreenTable.GU(11);
        Assert.Equal("101", table.RowNames[^2]);
        Assert.Equal("(10,1)", table.ColumnNames[^2]);
        Assert.Equal(new[] { 10, 1 }, table.ColumnPartitions[^2]);
        Assert.Equal(LaurentPolynomial.Variable.Pow(110),
            table.ClassSizes.Aggregate(LaurentPolynomial.Zero, (sum, size) => sum + size));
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
    public void RequiresPositiveDimension(int n)
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => GreenTable.GL(n));
        Assert.Throws<ArgumentOutOfRangeException>(() => GreenTable.GU(n));
    }

    [Fact]
    public void SpecializesSignedValuesAndProtectsAxisLabels()
    {
        var table = GreenTable.GL(3);
        Assert.Equal(new Rational(-7), table[1, 0].Evaluate(2));
        Assert.Throws<NotSupportedException>(() => ((IList<int>)table.RowPartitions[0])[0] = 9);
        Assert.Throws<NotSupportedException>(() => ((IList<string>)table.ColumnNames)[0] = "invalid");
    }
}
