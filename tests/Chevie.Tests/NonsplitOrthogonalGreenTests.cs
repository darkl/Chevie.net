using static Chevie.Tests.BCReference;

namespace Chevie.Tests;

public class NonsplitOrthogonalGreenTests
{
    [Theory]
    [InlineData(4)] [InlineData(6)] [InlineData(8)] [InlineData(10)] [InlineData(12)]
    public void MatchesOrderedFrobeniusClassesAndGreenPolynomials(int dimension)
    {
        var table = GreenTable.SOMinus(dimension);
        var expected = NonsplitOrthogonal.Single(t => t.Dimension == dimension);
        var rank = dimension / 2;
        CheckColumns(expected, table.ColumnNames, table.ColumnPartitions, table.Classes, table.ClassSizes,
            positiveRoots: rank * (rank - 1));
        CheckGreenRows(expected, table.RowNames, table.RowPartitions, table.RowBipartitions,
            (i, j) => table[i, j]);
        Assert.Empty(table.RowDegeneracies);
        // In rank three these are unitary partitions of four, including 22 and 4.
        if (rank != 3)
            Assert.DoesNotContain(table.ColumnPartitions, parts => parts.All(x => x % 2 == 0));
    }

    [Fact]
    public void RankTwoExchangesTheTwoA1Factors()
    {
        var table = GreenTable.SOMinus(4);
        Assert.Equal(new[] { "11", "2", "cuspidal" }, table.RowNames);
        Assert.Equal(new[] { "11,11", "2,2(11)", "2,2(2)" }, table.ColumnNames);
        Assert.Equal(new[] { (0, 0), (1, 0), (1, 1) }, table.Classes);
        var q = LaurentPolynomial.Variable;
        Assert.Equal(q.Pow(2) + 1, table[0, 0]);
        Assert.Equal(-q.Pow(2) + 1, table[1, 0]);
        Assert.Equal(q, table[2, 1]);
        Assert.Equal(-q, table[2, 2]);
        Assert.Equal(new Rational(1, 2) * (q.Pow(4) - 1), table.ClassSizes[1]);
        Assert.Equal(table.ClassSizes[1], table.ClassSizes[2]);
    }

    [Fact]
    public void RankThreeUsesUnitaryPartitionsAndKeepsTheOrderTwoSeries()
    {
        var table = GreenTable.SOMinus(6);
        Assert.Equal(new[] { "1111", "211", "22", "31", "4", "order2^1:11", "order2^1:2" }, table.RowNames);
        Assert.Equal(new[] { "1111", "211", "22(11)", "22(2)", "31", "4(11)", "4(2)" }, table.ColumnNames);
        var q = LaurentPolynomial.Variable;
        Assert.Equal(1 - 3 * q, table[0, 4]);
        Assert.Equal(q.Pow(3) + q.Pow(2), table[5, 2]);
        Assert.Equal(-table[5, 2], table[5, 3]);
        Assert.Equal(q, table[6, 5]);
        Assert.Equal(-q, table[6, 6]);
    }

    [Theory]
    [InlineData(4)] [InlineData(5)] [InlineData(6)]
    public void PrincipalRowsUseOddSignedCyclesAndCountRationalFlags(int rank)
    {
        var table = GreenTable.SOMinus(2 * rank);
        var q = LaurentPolynomial.Variable;
        var flags = q.Pow(rank) + 1;
        for (var i = 2; i < rank; i++)
            flags *= (q.Pow(2 * i) - 1).DivideExact(q - 1);
        Assert.Equal(flags, table[0, 0]);
        for (var i = 0; i < table.RowNames.Count; i++)
        {
            var (positive, negative) = table.RowBipartitions[i];
            if (positive.Sum() + negative.Sum() == rank)
            {
                Assert.StartsWith($"2D{rank}:", table.RowNames[i]);
                Assert.Equal(1, negative.Count % 2);
            }
            else Assert.StartsWith("B", table.RowNames[i]);
        }
    }

    [Fact]
    public void RankFourDistinguishesRationalFormsInBothSeries()
    {
        var table = GreenTable.SOMinus(8);
        Assert.Equal("2D4:1,1,1|1", table.RowNames[0]);
        Assert.Equal("B2:1,1|", table.RowNames[9]);
        Assert.Equal(new[] { "3311(11)", "3311(2)" }, table.ColumnNames.Skip(6).Take(2));
        var q = LaurentPolynomial.Variable;
        Assert.Equal(4 * q.Pow(2), table[0, 7] - table[0, 6]);
        Assert.Equal(new[] { "71(11)", "71(2)" }, table.ColumnNames.Skip(10).Take(2));
        Assert.Equal(q, table[9, 10]);
        Assert.Equal(-q, table[9, 11]);
    }

    [Theory]
    [InlineData(-4)] [InlineData(0)] [InlineData(2)] [InlineData(3)] [InlineData(5)]
    public void RequiresEvenDimensionAtLeastFour(int dimension) =>
        Assert.Throws<ArgumentOutOfRangeException>(() => GreenTable.SOMinus(dimension));
}
