using static Chevie.Tests.BCReference;

namespace Chevie.Tests;

public class OddOrthogonalGreenCharacteristicTwoTests
{
    [Theory]
    [InlineData(3)] [InlineData(5)] [InlineData(7)] [InlineData(9)] [InlineData(11)] [InlineData(13)]
    public void MatchesEverySeriesAndMarkedPolarQuotientClass(int dimension)
    {
        var table = GreenTable.SOCharacteristicTwo(dimension);
        // The generator compares both root data before sharing the quotient fixture.
        var quotient = CharacteristicTwo.Single(t => t.Dimension == dimension - 1);
        var reference = quotient with
        {
            Dimension = dimension,
            RowNames = quotient.RowNames.Select(name => name.StartsWith('C') ? "B" + name[1..] : name).ToArray()
        };
        CheckColumns(reference, table.ColumnNames, table.ColumnPartitions, table.Classes, table.ClassSizes,
            table.EpsilonZeroParts);
        CheckGreenRows(reference, table.RowNames, table.RowPartitions, table.RowBipartitions,
            (i, j) => table[i, j]);
    }

    [Fact]
    public void RankOneUsesPartitionsOfTwoOnBothAxes()
    {
        var table = GreenTable.SOCharacteristicTwo(3);
        Assert.Equal(new[] { "11", "2" }, table.RowNames);
        Assert.Equal(table.RowNames, table.ColumnNames);
        Assert.Empty(table.RowBipartitions);
        Assert.Equal(new[] { 1, 1 }, table.ColumnPartitions[0]);
        Assert.Equal(new[] { 2 }, table.RowPartitions[1]);
        Assert.Equal(LaurentPolynomial.Variable.Pow(2) - 1, table.ClassSizes[1]);
    }

    [Fact]
    public void RankTwoDistinguishesEpsilonMarksAndRationalForms()
    {
        var table = GreenTable.SOCharacteristicTwo(5);
        Assert.Equal(new[] { "1111", "22", "(22)", "211", "4(11)", "4(2)" }, table.ColumnNames);
        Assert.Equal("B2:1,1|", table.RowNames[0]);
        Assert.Equal(table.ColumnPartitions[1], table.ColumnPartitions[2]);
        Assert.NotEqual(table.Classes[1].Geometric, table.Classes[2].Geometric);
        Assert.Empty(table.EpsilonZeroParts[1]);
        Assert.Equal(new[] { 2 }, table.EpsilonZeroParts[2]);
        Assert.Equal(new Rational(3825), table.ClassSizes[1].Evaluate(4));
        Assert.Equal(new Rational(255), table.ClassSizes[2].Evaluate(4));
        Assert.Equal(new Rational(9), table[0, 1].Evaluate(4));
        Assert.Equal(new Rational(25), table[0, 2].Evaluate(4));
        Assert.Equal("B0:|", table.RowNames[5]);
        Assert.Equal((4, 0), table.Classes[4]);
        Assert.Equal((4, 1), table.Classes[5]);
        Assert.Equal(LaurentPolynomial.Variable, table[5, 4]);
        Assert.Equal(-LaurentPolynomial.Variable, table[5, 5]);
    }

    [Theory]
    [InlineData(int.MinValue)] [InlineData(-1)] [InlineData(0)] [InlineData(1)] [InlineData(2)] [InlineData(4)]
    public void RequiresOddDimensionAtLeastThree(int dimension) =>
        Assert.Throws<ArgumentOutOfRangeException>("dimension", () => GreenTable.SOCharacteristicTwo(dimension));
}
