using static Chevie.Tests.BCReference;

namespace Chevie.Tests;

public class OddOrthogonalGreenTests
{
    [Theory]
    [InlineData(3)] [InlineData(5)] [InlineData(7)] [InlineData(9)] [InlineData(11)] [InlineData(13)]
    public void MatchesEverySeriesAndRationalClass(int dimension)
    {
        var table = GreenTable.SO(dimension);
        Assert.Empty(table.EpsilonZeroParts);
        var reference = OddOrthogonal.Single(t => t.Dimension == dimension);
        CheckColumns(reference, table.ColumnNames, table.ColumnPartitions, table.Classes, table.ClassSizes);
        CheckGreenRows(reference, table.RowNames, table.RowPartitions, table.RowBipartitions,
            (i, j) => table[i, j]);
    }

    [Fact]
    public void RankOneUsesTypeAPartitionsOnBothAxes()
    {
        var table = GreenTable.SO(3);
        Assert.Equal(new[] { "11", "2" }, table.RowNames);
        Assert.Equal(table.RowNames, table.ColumnNames);
        Assert.Empty(table.RowBipartitions);
        Assert.Equal(new[] { 1, 1 }, table.ColumnPartitions[0]);
        Assert.Equal(new[] { 2 }, table.ColumnPartitions[1]);
        Assert.Equal(LaurentPolynomial.Variable.Pow(2) - 1, table.ClassSizes[1]);
    }

    [Fact]
    public void FormsOfThreeOneOneHaveDifferentCentralizerOrders()
    {
        var table = GreenTable.SO(5);
        Assert.Equal(new[] { "11111", "311(11)", "311(2)", "221", "5" }, table.ColumnNames);
        var q = LaurentPolynomial.Variable;
        var scale = new Rational(1, 2) * q * (q.Pow(4) - 1);
        Assert.Equal(scale * (q + 1), table.ClassSizes[1]);
        Assert.Equal(scale * (q - 1), table.ClassSizes[2]);
        Assert.Equal(new Rational[] { 160, 10, 4, 16, 1 },
            Enumerable.Range(0, 5).Select(j => table[0, j].Evaluate(3)));
    }

    [Fact]
    public void CuspidalRowUsesTheOrderedComponentGenerators()
    {
        var table = GreenTable.SO(9);
        Assert.Equal("B0:|", table.RowNames[^1]);
        Assert.Equal(new[] { "531(11,11)", "531(11,2)", "531(2,11)", "531(2,2)" },
            table.ColumnNames.Skip(12).Take(4));
        var q4 = LaurentPolynomial.Variable.Pow(4);
        Assert.Equal(new[] { q4, q4, -q4, -q4 },
            Enumerable.Range(12, 4).Select(j => table[table.RowNames.Count - 1, j]));
    }

    [Theory]
    [InlineData(-3)] [InlineData(0)] [InlineData(1)] [InlineData(2)] [InlineData(4)]
    public void RequiresOddDimensionAtLeastThree(int dimension) =>
        Assert.Throws<ArgumentOutOfRangeException>(() => GreenTable.SO(dimension));
}
