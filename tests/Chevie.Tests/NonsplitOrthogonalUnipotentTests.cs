using static Chevie.Tests.BCReference;

namespace Chevie.Tests;

public class NonsplitOrthogonalUnipotentTests
{
    [Theory]
    [InlineData(4)] [InlineData(6)] [InlineData(8)] [InlineData(10)] [InlineData(12)]
    public void MatchesOrderedCharactersAndRationalClasses(int dimension)
    {
        var table = UnipotentValues.SOMinus(dimension);
        var columns = NonsplitOrthogonal.Single(t => t.Dimension == dimension);
        var rows = NonsplitOrthogonalRestrictions.Single(t => t.Dimension == dimension);
        var rank = dimension / 2;
        CheckColumns(columns, table.ColumnNames, table.ColumnPartitions, table.Classes, table.ClassSizes,
            positiveRoots: rank * (rank - 1));
        Assert.Empty(table.RowDegeneracies);
        CheckCharacterRows(rows, columns, table.RowNames, table.RowPartitions, table.RowSymbols,
            (i, j) => table[i, j]);
    }

    [Fact]
    public void RankTwoHasSteinbergAndTrivialCharactersOnThreeClasses()
    {
        var table = UnipotentValues.SOMinus(4);
        Assert.Equal(new[] { "11", "2" }, table.RowNames);
        Assert.Empty(table.RowSymbols);
        Assert.Equal(new[] { "11,11", "2,2(11)", "2,2(2)" }, table.ColumnNames);
        Assert.Equal(LaurentPolynomial.Variable.Pow(2), table[0, 0]);
        Assert.Equal(LaurentPolynomial.Zero, table[0, 1]);
        Assert.Equal(LaurentPolynomial.Zero, table[0, 2]);
        Assert.Equal(LaurentPolynomial.One, table[1, 2]);
    }

    [Fact]
    public void RankThreeUsesUnitaryNamesAndPartitionsOfFour()
    {
        var table = UnipotentValues.SOMinus(6);
        Assert.Equal(new[] { ".11", ".2", "1.1", "11.", "2." }, table.RowNames);
        Assert.Empty(table.RowSymbols);
        Assert.Equal(new[] { 3, 1 }, table.RowPartitions[3]);
        var q = LaurentPolynomial.Variable;
        Assert.Equal(q.Pow(5) - q.Pow(4) + q.Pow(3), table[1, 0]);
        Assert.Equal(q - q.Pow(2), table[3, 1]);
        Assert.Equal(q, table[3, 2]);
        Assert.Equal(q, table[3, 3]);
    }

    [Fact]
    public void RankFourSeparatesRationalFormsInTheSameFourierFamily()
    {
        var table = UnipotentValues.SOMinus(8);
        var green = GreenTable.SOMinus(8);
        Assert.Equal(green.Classes, table.Classes);
        Assert.Equal(green.ClassSizes, table.ClassSizes);
        Assert.Equal(green.ColumnNames, table.ColumnNames);
        Assert.Equal(new[] { "3311(11)", "3311(2)" }, table.ColumnNames.Skip(6).Take(2));
        Assert.Equal("(1,2,3|0)", table.RowNames[0]);
        Assert.Equal("(0,1,2|3)", table.RowNames[9]);
        var q = LaurentPolynomial.Variable;
        Assert.Equal(LaurentPolynomial.Zero, table[0, 6]);
        Assert.Equal(q.Pow(3), table[0, 7]);
        Assert.Equal(q.Pow(3), table[9, 6]);
        Assert.Equal(LaurentPolynomial.Zero, table[9, 7]);
        Assert.Equal(new Rational(1, 2) * q.Pow(3) * (q - 1).Pow(2), table[9, 1]);
    }

    [Fact]
    public void RankNineCuspidalCharacterUsesTheDefectSixSymbol()
    {
        // This first nonprincipal character belongs to a nonsymmetric Fourier block.
        var table = UnipotentValues.SOMinus(18);
        Assert.Equal(186, table.RowNames.Count);
        Assert.Equal(262, table.ColumnNames.Count);
        Assert.Equal("(0,1,2,3,4,5|)", table.RowNames[185]);
        Assert.Equal("544221(11)", table.ColumnNames[216]);
        Assert.Equal("552222", table.ColumnNames[248]);
        var q = LaurentPolynomial.Variable;
        var value = new Rational(1, 4) * q.Pow(13) * (q - 1).Pow(2);
        Assert.Equal(value, table[185, 216]);
        Assert.Equal(2 * value, table[185, 248]);
        Assert.Equal(new Rational(-529, 4), table[185, 0][38]);
    }

    [Theory]
    [InlineData(-4)] [InlineData(0)] [InlineData(2)] [InlineData(3)] [InlineData(5)]
    public void RequiresEvenDimensionAtLeastFour(int dimension) =>
        Assert.Throws<ArgumentOutOfRangeException>(() => UnipotentValues.SOMinus(dimension));
}
