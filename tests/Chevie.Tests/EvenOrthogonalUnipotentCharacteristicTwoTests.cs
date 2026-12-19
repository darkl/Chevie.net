using static Chevie.Tests.BCReference;

namespace Chevie.Tests;

public class EvenOrthogonalUnipotentCharacteristicTwoTests
{
    [Theory]
    [InlineData(4)] [InlineData(6)] [InlineData(8)] [InlineData(10)] [InlineData(12)]
    public void MatchesEveryOrderedCharacterAndMarkedClass(int dimension)
    {
        var table = UnipotentValues.SOPlusCharacteristicTwo(dimension);
        var columns = EvenOrthogonalCharacteristicTwo.Single(t => t.Dimension == dimension);
        var rows = EvenOrthogonalCharacteristicTwoRestrictions.Single(t => t.Dimension == dimension);
        var rank = dimension / 2;
        CheckColumns(columns, table.ColumnNames, table.ColumnPartitions, table.Classes, table.ClassSizes,
            table.EpsilonZeroParts, positiveRoots: rank * (rank - 1));
        Assert.Equal(rows.RowDegeneracies!, table.RowDegeneracies);
        CheckCharacterRows(rows, columns, table.RowNames, table.RowPartitions, table.RowSymbols,
            (i, j) => table[i, j]);
    }

    [Fact]
    public void RankTwoMatchesTheTwoProductFactorsToTheMarkedClasses()
    {
        var table = UnipotentValues.SOPlusCharacteristicTwo(4);
        Assert.Equal(new[] { @"11\otimes 11", @"11\otimes 2", @"2\otimes 11", @"2\otimes 2" }, table.RowNames);
        Assert.Equal(new int?[] { null, 0, 1, null }, table.RowDegeneracies);
        Assert.Equal(new[] { "11,11", "11,2", "2,11", "2,2" }, table.ColumnNames);
        Assert.Equal(new[] { 2 }, table.EpsilonZeroParts[1]);
        Assert.Equal(new[] { 2 }, table.EpsilonZeroParts[2]);
        Assert.Empty(table.EpsilonZeroParts[3]);
        Assert.Equal(LaurentPolynomial.Variable, table[1, 1]);
        Assert.Equal(LaurentPolynomial.Zero, table[1, 2]);
        Assert.Equal(LaurentPolynomial.Zero, table[2, 1]);
        Assert.Equal(LaurentPolynomial.Variable, table[2, 2]);
    }

    [Fact]
    public void RankThreeKeepsTheTypeAPartitionOrder()
    {
        var table = UnipotentValues.SOPlusCharacteristicTwo(6);
        Assert.Equal(new[] { "1111", "211", "22", "31", "4" }, table.RowNames);
        Assert.Equal(table.RowNames, table.ColumnNames);
        Assert.Empty(table.RowSymbols);
        Assert.Empty(table.RowDegeneracies);
        Assert.All(table.EpsilonZeroParts, parts => Assert.Empty(parts));
        Assert.Equal(LaurentPolynomial.Variable.Pow(6), table[0, 0]);
        Assert.Equal(LaurentPolynomial.Variable.Pow(2), table[2, 2]);
    }

    [Fact]
    public void RankFourDistinguishesSplitPairsAndTheTwoRegularForms()
    {
        var table = UnipotentValues.SOPlusCharacteristicTwo(8);
        var green = GreenTable.SOPlusCharacteristicTwo(8);
        Assert.Equal(green.ColumnNames, table.ColumnNames);
        Assert.Equal(green.Classes, table.Classes);
        Assert.Equal(green.ClassSizes, table.ClassSizes);
        Assert.Equal(new[] { "(2|2)#0", "(2|2)#1" }, table.RowNames.Skip(7).Take(2));
        Assert.Equal(new[] { "44", "(2222)+", "(2222)-", "(44)+", "(44)-" }, table.ColumnNames.Skip(9));
        var q2 = LaurentPolynomial.Variable.Pow(2);
        Assert.Equal(LaurentPolynomial.Zero, table[7, 12]);
        Assert.Equal(q2, table[7, 13]);
        Assert.Equal(q2, table[8, 12]);
        Assert.Equal(LaurentPolynomial.Zero, table[8, 13]);
        Assert.Equal("(0,1,2,3|)", table.RowNames[13]);
        Assert.Equal(new[] { "62(11)", "62(2)" }, table.ColumnNames.Skip(7).Take(2));
        Assert.Equal(new Rational(1, 2) * q2, table[13, 7]);
        Assert.Equal(new Rational(-1, 2) * q2, table[13, 8]);
    }

    [Fact]
    public void RankSixReversesTheConstituentOnThePlusClass()
    {
        var table = UnipotentValues.SOPlusCharacteristicTwo(12);
        Assert.Equal(new[] { "(3|3)#0", "(3|3)#1" }, table.RowNames.Skip(26).Take(2));
        Assert.Equal(new[] { "(66)+", "(66)-" }, table.ColumnNames.TakeLast(2));
        var q3 = LaurentPolynomial.Variable.Pow(3);
        Assert.Equal(q3, table[26, 40]);
        Assert.Equal(LaurentPolynomial.Zero, table[26, 41]);
        Assert.Equal(LaurentPolynomial.Zero, table[27, 40]);
        Assert.Equal(q3, table[27, 41]);
    }

    [Theory]
    [InlineData(-4)] [InlineData(0)] [InlineData(2)] [InlineData(3)] [InlineData(5)]
    public void RequiresEvenDimensionAtLeastFour(int dimension) =>
        Assert.Throws<ArgumentOutOfRangeException>("dimension", () => UnipotentValues.SOPlusCharacteristicTwo(dimension));
}
