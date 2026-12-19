using static Chevie.Tests.BCReference;

namespace Chevie.Tests;

public class SpinUnipotentTests
{
    [Theory]
    [InlineData(3)] [InlineData(5)] [InlineData(7)] [InlineData(9)]
    [InlineData(11)] [InlineData(13)] [InlineData(15)]
    public void MatchesAllOrderedSymbolsAndRationalClasses(int dimension)
    {
        var table = UnipotentValues.Spin(dimension);
        var rows = SpinOddRestrictions.Single(t => t.Dimension == dimension);
        var columns = SpinOdd.Single(t => t.Dimension == dimension);
        CheckColumns(columns, table.ColumnNames, table.ColumnPartitions, table.Classes, table.ClassSizes);
        CheckCharacterRows(rows, columns, table.RowNames, table.RowPartitions, table.RowSymbols,
            (i, j) => table[i, j]);
    }

    [Fact]
    public void RankOneKeepsBothRegularClassesAndOnlyTwoCharacters()
    {
        var table = UnipotentValues.Spin(3);
        Assert.Equal(new[] { "11", "2" }, table.RowNames);
        Assert.Empty(table.RowSymbols);
        Assert.Equal(new[] { "11", "2(11)", "2(2)" }, table.ColumnNames);
        Assert.Equal(LaurentPolynomial.Variable, table[0, 0]);
        Assert.Equal(LaurentPolynomial.Zero, table[0, 1]);
        Assert.Equal(LaurentPolynomial.Zero, table[0, 2]);
        Assert.Equal(LaurentPolynomial.One, table[1, 2]);
    }

    [Fact]
    public void CuspidalCharacterAgreesOnLiftsWhereTheFaithfulGreenRowChangesSign()
    {
        var table = UnipotentValues.Spin(5);
        var green = GreenTable.Spin(5);
        Assert.Equal(green.ColumnNames, table.ColumnNames);
        Assert.Equal(green.Classes, table.Classes);
        Assert.Equal(green.ClassSizes, table.ClassSizes);
        Assert.Equal(6, table.RowNames.Count);
        Assert.Equal("(0,1,2|)", table.RowNames[5]);
        Assert.Equal(new[] { "221(1)", "221(z)" }, table.ColumnNames.Skip(3).Take(2));
        var q = LaurentPolynomial.Variable;
        Assert.Equal(new Rational(1, 2) * (q - q.Pow(2)), table[5, 3]);
        Assert.Equal(table[5, 3], table[5, 4]);
        Assert.Equal("spin[-1]:B1:1|", green.RowNames[5]);
        var v = LaurentPolynomial.Variable;
        Assert.Equal(v.Pow(5) + v.Pow(3), green[5, 3].InV);
        Assert.Equal(-green[5, 3].InV, green[5, 4].InV);
    }

    [Fact]
    public void EverySymbolDescendsAlongTheFiveCliffordClassesOfFiveThreeOne()
    {
        var table = UnipotentValues.Spin(9);
        var so = UnipotentValues.SO(9);
        Assert.Equal(so.RowNames, table.RowNames);
        Assert.Equal(new[] { "531(1)", "531(z)", "531(lift(11,2))", "531(lift(2,11))", "531(lift(2,2))" },
            table.ColumnNames.Skip(12).Take(5));
        int[] source = [12, 12, 13, 14, 15];
        for (var i = 0; i < table.RowNames.Count; i++)
            for (var j = 0; j < source.Length; j++)
                Assert.Equal(so[i, source[j]], table[i, 12 + j]);
        Assert.Equal(so.ClassSizes[12], table.ClassSizes[12] + table.ClassSizes[13]);
        Assert.Equal(so.ClassSizes.Skip(13).Take(3), table.ClassSizes.Skip(14).Take(3));
    }

    [Theory]
    [InlineData(-3)] [InlineData(0)] [InlineData(1)] [InlineData(2)] [InlineData(4)]
    public void RequiresOddDimensionAtLeastThree(int dimension) =>
        Assert.Throws<ArgumentOutOfRangeException>("dimension", () => UnipotentValues.Spin(dimension));
}
