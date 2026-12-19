using static Chevie.Tests.BCReference;

namespace Chevie.Tests;

public class EvenOrthogonalGreenTests
{
    [Theory]
    [InlineData(4)] [InlineData(6)] [InlineData(8)] [InlineData(10)] [InlineData(12)]
    public void MatchesEveryOrderedRowAndRationalClass(int dimension)
    {
        var table = GreenTable.SOPlus(dimension);
        Assert.Empty(table.EpsilonZeroParts);
        var expected = EvenOrthogonal.Single(t => t.Dimension == dimension);
        var rank = dimension / 2;
        CheckColumns(expected, table.ColumnNames, table.ColumnPartitions, table.Classes, table.ClassSizes,
            positiveRoots: rank * (rank - 1));
        Assert.Equal(expected.RowDegeneracies!, table.RowDegeneracies);
        CheckGreenRows(expected, table.RowNames, table.RowPartitions, table.RowBipartitions,
            (i, j) => table[i, j]);
    }

    [Fact]
    public void RankTwoUsesProductLabelsAndKeepsBothRegularClasses()
    {
        var table = GreenTable.SOPlus(4);
        Assert.Equal(new[] { "11,11", "11,2", "2,11", "2,2", "cuspidal" }, table.RowNames);
        Assert.Equal(new[] { "11,11", "11,2", "2,11", "2,2(11)", "2,2(2)" }, table.ColumnNames);
        var q = LaurentPolynomial.Variable;
        Assert.Equal(q + 1, table[1, 1]);
        Assert.Equal(-q + 1, table[1, 2]);
        Assert.Equal(q, table[4, 3]);
        Assert.Equal(-q, table[4, 4]);
        Assert.Equal(q.Pow(2) - 1, table.ClassSizes[1]);
    }

    [Fact]
    public void RankThreeUsesTypeAPartitionsAndOrderTwoSeries()
    {
        var table = GreenTable.SOPlus(6);
        Assert.Empty(table.RowBipartitions);
        Assert.Empty(table.RowDegeneracies);
        Assert.Equal(new[] { "1111", "211", "22", "31", "4", "order2^1:11", "order2^1:2" }, table.RowNames);
        Assert.Equal(new[] { "1111", "211", "22(11)", "22(2)", "31", "4(11)", "4(2)" }, table.ColumnNames);
        var q = LaurentPolynomial.Variable;
        Assert.Equal(q.Pow(3) + q.Pow(2), table[5, 2]);
        Assert.Equal(-table[5, 2], table[5, 3]);
    }

    [Fact]
    public void RankFourSeparatesBothVeryEvenPairsAndBothSplitRows()
    {
        var table = GreenTable.SOPlus(8);
        Assert.Equal(new[] { "2222+", "2222-", "44+", "44-" }, table.ColumnNames.Skip(14));
        Assert.Equal(new[] { (8, 0), (9, 0), (10, 0), (11, 0) }, table.Classes.Skip(14));
        Assert.Equal("D4:4|#0", table.RowNames[11]);
        Assert.Equal("D4:4|#1", table.RowNames[12]);
        var q = LaurentPolynomial.Variable;
        Assert.Equal(q.Pow(6) - q.Pow(4) - q.Pow(2) + 1, table[11, 14]);
        Assert.Equal(-q.Pow(6) + q.Pow(4) - q.Pow(2) + 1, table[11, 15]);
        Assert.Equal(-q.Pow(2) + 1, table[11, 16]);
        Assert.Equal(q.Pow(2) + 1, table[11, 17]);
        Assert.Equal(q.Pow(2) + 1, table[12, 16]);
        Assert.Equal(-q.Pow(2) + 1, table[12, 17]);
    }

    [Fact]
    public void RankSixReversesTheConstituentForThePlusClass()
    {
        var table = GreenTable.SOPlus(12);
        Assert.Equal("D6:6|#0", table.RowNames[35]);
        Assert.Equal("D6:6|#1", table.RowNames[36]);
        Assert.Equal(new[] { "66+", "66-" }, table.ColumnNames.TakeLast(2));
        var cube = LaurentPolynomial.Variable.Pow(3);
        Assert.Equal(cube + 1, table[35, 55]);
        Assert.Equal(-cube + 1, table[35, 56]);
        Assert.Equal(-cube + 1, table[36, 55]);
        Assert.Equal(cube + 1, table[36, 56]);
    }

    [Theory]
    [InlineData(-4)] [InlineData(0)] [InlineData(2)] [InlineData(3)] [InlineData(5)]
    public void RequiresEvenDimensionAtLeastFour(int dimension) =>
        Assert.Throws<ArgumentOutOfRangeException>(() => GreenTable.SOPlus(dimension));
}
