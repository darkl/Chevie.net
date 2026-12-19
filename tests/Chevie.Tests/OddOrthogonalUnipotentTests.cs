using static Chevie.Tests.BCReference;

namespace Chevie.Tests;

public class OddOrthogonalUnipotentTests
{
    [Theory]
    [InlineData(3)] [InlineData(5)] [InlineData(7)] [InlineData(9)] [InlineData(11)] [InlineData(13)]
    public void MatchesEveryCharacterAndRationalClass(int dimension)
    {
        var table = UnipotentValues.SO(dimension);
        Assert.Empty(table.EpsilonZeroParts);
        var columns = OddOrthogonal.Single(t => t.Dimension == dimension);
        var rows = OddOrthogonalRestrictions.Single(t => t.Dimension == dimension);
        CheckColumns(columns, table.ColumnNames, table.ColumnPartitions, table.Classes, table.ClassSizes);
        CheckCharacterRows(rows, columns, table.RowNames, table.RowPartitions, table.RowSymbols,
            (i, j) => table[i, j]);
    }

    [Theory]
    [InlineData(false)] [InlineData(true)]
    public void RankOneUsesTypeAPartitionsWithSteinbergFirst(bool characteristicTwo)
    {
        var table = characteristicTwo ? UnipotentValues.SOCharacteristicTwo(3) : UnipotentValues.SO(3);
        Assert.Equal(new[] { "11", "2" }, table.RowNames);
        Assert.Equal(table.RowNames, table.ColumnNames);
        Assert.Empty(table.RowSymbols);
        Assert.Equal(new[] { 1, 1 }, table.ColumnPartitions[0]);
        Assert.Equal(new[] { 2 }, table.ColumnPartitions[1]);
        Assert.Equal(LaurentPolynomial.Variable, table[0, 0]);
        Assert.Equal(LaurentPolynomial.Zero, table[0, 1]);
        Assert.Equal(LaurentPolynomial.One, table[1, 0]);
        Assert.Equal(LaurentPolynomial.One, table[1, 1]);
    }

    [Fact]
    public void CuspidalCharacterDistinguishesTheTwoFormsOfThreeOneOne()
    {
        var table = UnipotentValues.SO(5);
        var q = LaurentPolynomial.Variable;
        var half = new Rational(1, 2);
        Assert.Equal("(0,1,2|)", table.RowNames[5]);
        Assert.Equal(new[] { "11111", "311(11)", "311(2)", "221", "5" }, table.ColumnNames);
        Assert.Equal(half * q * (q - 1).Pow(2), table[5, 0]);
        Assert.Equal(LaurentPolynomial.Zero, table[5, 1]);
        Assert.Equal(q, table[5, 2]);
        Assert.Equal(half * (q - q.Pow(2)), table[5, 3]);
    }

    [Fact]
    public void DefectThreeRowsUseOnlyThePrincipalSpringerSeries()
    {
        var green = GreenTable.SO(9);
        var table = UnipotentValues.SO(9);
        Assert.Equal(green.ColumnNames, table.ColumnNames);
        Assert.Equal(green.Classes, table.Classes);
        Assert.Equal(green.ClassSizes, table.ClassSizes);
        Assert.Equal("B0:|", green.RowNames[^1]);
        Assert.Equal(new[] { "531(11,11)", "531(11,2)", "531(2,11)", "531(2,2)" },
            table.ColumnNames.Skip(12).Take(4));

        // The cuspidal Green row has signs +,+,-,- on these four equal-size classes.
        for (var i = 0; i < table.RowNames.Count; i++)
            Assert.Equal(table[i, 12] + table[i, 13], table[i, 14] + table[i, 15]);
        var q = LaurentPolynomial.Variable;
        var half = new Rational(1, 2);
        Assert.Equal("(0,1,4|)", table.RowNames[23]);
        Assert.Equal(half * (q - q.Pow(2)), table[23, 12]);
        Assert.Equal(half * (q + q.Pow(2)), table[23, 13]);
    }

    [Fact]
    public void DefectFiveCuspidalDegreeHasQuarterCoefficients()
    {
        var table = UnipotentValues.SO(13);
        Assert.Equal("(0,1,2,3,4|)", table.RowNames[85]);
        Assert.Equal(new Rational(1, 4), table[85, 0][7]);
        Assert.Equal(new Rational(1, 4), table[85, 0][29]);
    }

    [Theory]
    [InlineData(-3)] [InlineData(0)] [InlineData(1)] [InlineData(2)] [InlineData(4)]
    public void RequiresOddDimensionAtLeastThree(int dimension) =>
        Assert.Throws<ArgumentOutOfRangeException>(() => UnipotentValues.SO(dimension));
}
