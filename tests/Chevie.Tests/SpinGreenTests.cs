using static Chevie.Tests.BCReference;

namespace Chevie.Tests;

public class SpinGreenTests
{
    [Theory]
    [InlineData(3)] [InlineData(5)] [InlineData(7)] [InlineData(9)]
    [InlineData(11)] [InlineData(13)] [InlineData(15)]
    public void MatchesAllOrderedQuotientAndFaithfulSeries(int dimension)
    {
        var table = GreenTable.Spin(dimension);
        var reference = SpinOdd.Single(t => t.Dimension == dimension);
        CheckColumns(reference, table.ColumnNames, table.ColumnPartitions, table.Classes, table.ClassSizes);
        CheckGreenRows(reference, table.RowNames, table.RowPartitions, table.RowBipartitions,
            (i, j) => table[i, j].InV);

        // Rank seven is the first rank with two faithful Springer series.
        if (dimension == 15)
        {
            var last = table.RowNames.Count - 1;
            Assert.Equal("spin[-1]:B3:|3", table.RowNames[last - 1]);
            Assert.Equal("spin[-1]:B0:|", table.RowNames[last]);
            var central = table.ColumnNames.ToList().IndexOf("951(1)");
            Assert.Equal("951(z)", table.ColumnNames[central + 1]);
            var value = 2 * LaurentPolynomial.Variable.Pow(13);
            Assert.Equal(value, table[last, central].InV);
            Assert.Equal(-value, table[last, central + 1].InV);
        }
    }

    [Fact]
    public void SpinThreeUsesTheSimplyConnectedRankOneLabels()
    {
        var table = GreenTable.Spin(3);
        Assert.Equal(new[] { "11", "2", "cuspidal" }, table.RowNames);
        Assert.Empty(table.RowBipartitions);
        Assert.Equal(new[] { "11", "2(11)", "2(2)" }, table.ColumnNames);
        Assert.Equal(LaurentPolynomial.Variable, table[2, 1].InV);
        Assert.Equal(-LaurentPolynomial.Variable, table[2, 2].InV);
    }

    [Fact]
    public void OnlyDistinctOddBlocksRetainTheCoveringInvolution()
    {
        var table = GreenTable.Spin(5);
        Assert.Equal(new[] { "11111", "311(11)", "311(2)", "221(1)", "221(z)", "5(1)", "5(z)" },
            table.ColumnNames);
        Assert.Equal("spin[-1]:B1:1|", table.RowNames[5]);
        var v = LaurentPolynomial.Variable;
        Assert.Equal(LaurentPolynomial.Zero, table[5, 1].InV);
        Assert.Equal(v.Pow(5) + v.Pow(3), table[5, 3].InV);
        Assert.Equal(-table[5, 3].InV, table[5, 4].InV);
        Assert.Equal(v, table[5, 5].InV);
        Assert.Equal(-v, table[5, 6].InV);
    }

    [Fact]
    public void CliffordCoverSplitsTheCentralClassAndPreservesNoncentralSizes()
    {
        var table = GreenTable.Spin(9);
        var quotient = GreenTable.SO(9);
        Assert.Equal(quotient.RowNames, table.RowNames.Take(21));
        Assert.Equal(new[] { "531(1)", "531(z)", "531(lift(11,2))", "531(lift(2,11))", "531(lift(2,2))" },
            table.ColumnNames.Skip(12).Take(5));
        Assert.Equal(quotient.ClassSizes[12], table.ClassSizes[12] + table.ClassSizes[13]);
        Assert.Equal(table.ClassSizes[12], table.ClassSizes[13]);
        Assert.Equal(quotient.ClassSizes.Skip(13).Take(3), table.ClassSizes.Skip(14).Take(3));
        for (var i = 0; i < quotient.RowNames.Count; i++)
            Assert.Equal(table[i, 12], table[i, 13]);
        Assert.Equal(2 * LaurentPolynomial.Variable.Pow(4), table[22, 12].InV);
        Assert.Equal(-table[22, 12].InV, table[22, 13].InV);
        for (var i = 21; i < table.RowNames.Count; i++)
            for (var j = 14; j <= 16; j++)
                Assert.True(table[i, j].InV.IsZero);
    }

    [Theory]
    [InlineData(-3)] [InlineData(0)] [InlineData(1)] [InlineData(2)] [InlineData(4)]
    public void RequiresOddDimensionAtLeastThree(int dimension) =>
        Assert.Throws<ArgumentOutOfRangeException>("dimension", () => GreenTable.Spin(dimension));
}
