using static Chevie.Tests.BCReference;

namespace Chevie.Tests;

public class EvenOrthogonalUnipotentTests
{
    [Theory]
    [InlineData(4)] [InlineData(6)] [InlineData(8)] [InlineData(10)] [InlineData(12)]
    public void MatchesEveryCharacterAndRationalClass(int dimension)
    {
        var table = UnipotentValues.SOPlus(dimension);
        Assert.Empty(table.EpsilonZeroParts);
        var columns = EvenOrthogonal.Single(t => t.Dimension == dimension);
        var rows = EvenOrthogonalRestrictions.Single(t => t.Dimension == dimension);
        var rank = dimension / 2;
        CheckColumns(columns, table.ColumnNames, table.ColumnPartitions, table.Classes, table.ClassSizes,
            positiveRoots: rank * (rank - 1));
        Assert.Equal(rows.RowDegeneracies!, table.RowDegeneracies);
        CheckCharacterRows(rows, columns, table.RowNames, table.RowPartitions, table.RowSymbols,
            (i, j) => table[i, j]);
    }

    [Fact]
    public void RankTwoUsesProductOrderWithDistinctMiddleConstituents()
    {
        var table = UnipotentValues.SOPlus(4);
        Assert.Equal(new[] { @"11\otimes 11", @"11\otimes 2", @"2\otimes 11", @"2\otimes 2" }, table.RowNames);
        Assert.Equal(new int?[] { null, 0, 1, null }, table.RowDegeneracies);
        Assert.Equal(new[] { "11,11", "11,2", "2,11", "2,2(11)", "2,2(2)" }, table.ColumnNames);
        var q = LaurentPolynomial.Variable;
        Assert.Equal(q.Pow(2), table[0, 0]);
        Assert.Equal(q, table[1, 1]);
        Assert.Equal(LaurentPolynomial.Zero, table[1, 2]);
        Assert.Equal(LaurentPolynomial.Zero, table[2, 1]);
        Assert.Equal(q, table[2, 2]);
        Assert.Equal(LaurentPolynomial.One, table[3, 4]);
    }

    [Fact]
    public void RankThreeUsesPartitionsOfFourOnBothAxes()
    {
        var table = UnipotentValues.SOPlus(6);
        Assert.Equal(new[] { "1111", "211", "22", "31", "4" }, table.RowNames);
        Assert.Empty(table.RowSymbols);
        Assert.Empty(table.RowDegeneracies);
        Assert.Equal(new[] { "1111", "211", "22(11)", "22(2)", "31", "4(11)", "4(2)" }, table.ColumnNames);
        var q = LaurentPolynomial.Variable;
        Assert.Equal(q.Pow(6), table[0, 0]);
        Assert.Equal(q.Pow(2), table[2, 2]);
        Assert.Equal(q.Pow(2), table[2, 3]);
    }

    [Fact]
    public void RankFourSeparatesVeryEvenClassesAndIncludesTheCuspidalCharacter()
    {
        var table = UnipotentValues.SOPlus(8);
        var green = GreenTable.SOPlus(8);
        Assert.Equal(green.Classes, table.Classes);
        Assert.Equal(green.ClassSizes, table.ClassSizes);
        Assert.Equal(green.ColumnNames, table.ColumnNames);
        Assert.Equal(new[] { "2222+", "2222-", "44+", "44-" }, table.ColumnNames.Skip(14));
        Assert.Equal(new[] { "(2|2)#0", "(2|2)#1" }, table.RowNames.Skip(7).Take(2));
        var q = LaurentPolynomial.Variable;
        Assert.Equal(LaurentPolynomial.Zero, table[7, 16]);
        Assert.Equal(q.Pow(2), table[7, 17]);
        Assert.Equal(q.Pow(2), table[8, 16]);
        Assert.Equal(LaurentPolynomial.Zero, table[8, 17]);
        Assert.Equal("(0,1,2,3|)", table.RowNames[13]);
        var value = new Rational(1, 2) * q.Pow(3) * (q - 1).Pow(2);
        Assert.Equal(value, table[13, 14]);
        Assert.Equal(value, table[13, 15]);
    }

    [Fact]
    public void RankSixReversesTheConstituentOnThePlusClass()
    {
        var table = UnipotentValues.SOPlus(12);
        Assert.Equal(new[] { "(3|3)#0", "(3|3)#1" }, table.RowNames.Skip(26).Take(2));
        Assert.Equal(new[] { "66+", "66-" }, table.ColumnNames.TakeLast(2));
        var cube = LaurentPolynomial.Variable.Pow(3);
        Assert.Equal(cube, table[26, 55]);
        Assert.Equal(LaurentPolynomial.Zero, table[26, 56]);
        Assert.Equal(LaurentPolynomial.Zero, table[27, 55]);
        Assert.Equal(cube, table[27, 56]);
    }

    [Theory]
    [InlineData(-4)] [InlineData(0)] [InlineData(2)] [InlineData(3)] [InlineData(5)]
    public void RequiresEvenDimensionAtLeastFour(int dimension) =>
        Assert.Throws<ArgumentOutOfRangeException>(() => UnipotentValues.SOPlus(dimension));
}
