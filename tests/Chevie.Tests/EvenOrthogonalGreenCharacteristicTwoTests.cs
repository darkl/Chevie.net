using static Chevie.Tests.BCReference;

namespace Chevie.Tests;

public class EvenOrthogonalGreenCharacteristicTwoTests
{
    [Theory]
    [InlineData(4)] [InlineData(6)] [InlineData(8)] [InlineData(10)] [InlineData(12)]
    public void MatchesEveryOrderedRowAndMarkedClass(int dimension)
    {
        var table = GreenTable.SOPlusCharacteristicTwo(dimension);
        var expected = EvenOrthogonalCharacteristicTwo.Single(t => t.Dimension == dimension);
        var rank = dimension / 2;
        CheckColumns(expected, table.ColumnNames, table.ColumnPartitions, table.Classes, table.ClassSizes,
            table.EpsilonZeroParts, positiveRoots: rank * (rank - 1));
        Assert.Equal(expected.RowDegeneracies!, table.RowDegeneracies);
        CheckGreenRows(expected, table.RowNames, table.RowPartitions, table.RowBipartitions,
            (i, j) => table[i, j]);
    }

    [Fact]
    public void RankTwoUsesProductOrderAndMarksOnlyTheMiddleClasses()
    {
        var table = GreenTable.SOPlusCharacteristicTwo(4);
        Assert.Equal(new[] { "11,11", "11,2", "2,11", "2,2" }, table.RowNames);
        Assert.Equal(table.RowNames, table.ColumnNames);
        Assert.Equal(new int?[] { null, 0, 1, null }, table.RowDegeneracies);
        Assert.Equal(new[] { 2 }, table.EpsilonZeroParts[1]);
        Assert.Equal(new[] { 2 }, table.EpsilonZeroParts[2]);
        Assert.Empty(table.EpsilonZeroParts[3]);
        Assert.Equal(table.ColumnPartitions[1], table.ColumnPartitions[3]);
        Assert.Equal(1 + LaurentPolynomial.Variable, table[1, 1]);
        Assert.Equal(1 - LaurentPolynomial.Variable, table[1, 2]);
    }

    [Fact]
    public void RankThreeUsesTypeAPartitionsOnBothAxes()
    {
        var table = GreenTable.SOPlusCharacteristicTwo(6);
        Assert.Equal(new[] { "1111", "211", "22", "31", "4" }, table.RowNames);
        Assert.Equal(table.RowNames, table.ColumnNames);
        Assert.Empty(table.RowBipartitions);
        Assert.Empty(table.RowDegeneracies);
        Assert.All(table.EpsilonZeroParts, parts => Assert.Empty(parts));
        Assert.Equal(new[] { 2, 1, 1 }, table.ColumnPartitions[1]);
    }

    [Fact]
    public void RankFourSeparatesMarkedPairsAndTheTwoRegularForms()
    {
        var table = GreenTable.SOPlusCharacteristicTwo(8);
        Assert.Equal(new[] { "44", "(2222)+", "(2222)-", "(44)+", "(44)-" }, table.ColumnNames.Skip(9));
        Assert.Equal(new[] { 2, 2 }, table.EpsilonZeroParts[10]);
        Assert.Equal(new[] { 4 }, table.EpsilonZeroParts[12]);
        Assert.Empty(table.EpsilonZeroParts[9]);
        Assert.Equal(table.ColumnPartitions[9], table.ColumnPartitions[12]);
        Assert.Equal("D4:4|#0", table.RowNames[11]);
        Assert.Equal(new Rational(-3), table[11, 12].Evaluate(2));
        Assert.Equal(new Rational(5), table[11, 13].Evaluate(2));
        Assert.Equal(new Rational(907200), table.ClassSizes[12].Evaluate(2));
        Assert.Equal(table.ClassSizes[12], table.ClassSizes[13]);
        Assert.Equal("B0:|", table.RowNames[13]);
        Assert.Equal(new[] { "62(11)", "62(2)" }, table.ColumnNames.Skip(7).Take(2));
        var q2 = LaurentPolynomial.Variable.Pow(2);
        Assert.Equal(q2, table[13, 7]);
        Assert.Equal(-q2, table[13, 8]);
    }

    [Fact]
    public void RankSixKeepsMultipleMarksAndBracketedParts()
    {
        var table = GreenTable.SOPlusCharacteristicTwo(12);
        Assert.Equal("[10]2(11)", table.ColumnNames[29]);
        Assert.Equal("(44)(22)+", table.ColumnNames[37]);
        Assert.Equal(new[] { 2, 4 }, table.EpsilonZeroParts[37]);
        Assert.Equal("D6:6|#0", table.RowNames[35]);
        Assert.Equal(new Rational(9), table[35, 40].Evaluate(2));
        Assert.Equal(new Rational(-7), table[35, 41].Evaluate(2));
    }

    [Theory]
    [InlineData(-4)] [InlineData(0)] [InlineData(2)] [InlineData(3)] [InlineData(5)]
    public void RequiresEvenDimensionAtLeastFour(int dimension) =>
        Assert.Throws<ArgumentOutOfRangeException>("dimension", () => GreenTable.SOPlusCharacteristicTwo(dimension));
}
