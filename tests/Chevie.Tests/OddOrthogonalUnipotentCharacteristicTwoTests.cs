using static Chevie.Tests.BCReference;

namespace Chevie.Tests;

public class OddOrthogonalUnipotentCharacteristicTwoTests
{
    [Theory]
    [InlineData(3)] [InlineData(5)] [InlineData(7)] [InlineData(9)] [InlineData(11)] [InlineData(13)]
    public void MatchesEveryCharacterAndMarkedPolarQuotientClass(int dimension)
    {
        var table = UnipotentValues.SOCharacteristicTwo(dimension);
        // The generator verifies the SO and Sp tables agree in this order.
        var columns = CharacteristicTwo.Single(t => t.Dimension == dimension - 1);
        var rows = CharacteristicTwoRestrictions.Single(t => t.Dimension == dimension - 1);
        CheckColumns(columns, table.ColumnNames, table.ColumnPartitions, table.Classes, table.ClassSizes,
            table.EpsilonZeroParts);
        CheckCharacterRows(rows, columns, table.RowNames, table.RowPartitions, table.RowSymbols,
            (i, j) => table[i, j]);
    }

    [Fact]
    public void CuspidalCharacterDistinguishesEpsilonMarksAndRegularForms()
    {
        var table = UnipotentValues.SOCharacteristicTwo(5);
        var green = GreenTable.SOCharacteristicTwo(5);
        Assert.Equal(green.ColumnNames, table.ColumnNames);
        Assert.Equal(green.Classes, table.Classes);
        Assert.Equal(green.ClassSizes, table.ClassSizes);
        Assert.Equal(new[] { "1111", "22", "(22)", "211", "4(11)", "4(2)" }, table.ColumnNames);
        Assert.Equal(table.ColumnPartitions[1], table.ColumnPartitions[2]);
        Assert.Empty(table.EpsilonZeroParts[1]);
        Assert.Equal(new[] { 2 }, table.EpsilonZeroParts[2]);
        Assert.Equal("(0,1,2|)", table.RowNames[5]);
        var q = LaurentPolynomial.Variable;
        var half = new Rational(1, 2);
        Assert.Equal(half * q * (q - 1).Pow(2), table[5, 0]);
        Assert.Equal(half * q, table[5, 1]);
        Assert.Equal(half * (q - q.Pow(2)), table[5, 2]);
        Assert.Equal(half * q, table[5, 4]);
        Assert.Equal(-half * q, table[5, 5]);
    }

    [Theory]
    [InlineData(int.MinValue)] [InlineData(-1)] [InlineData(0)] [InlineData(1)] [InlineData(2)] [InlineData(4)]
    public void RequiresOddDimensionAtLeastThree(int dimension) =>
        Assert.Throws<ArgumentOutOfRangeException>("dimension", () => UnipotentValues.SOCharacteristicTwo(dimension));
}
