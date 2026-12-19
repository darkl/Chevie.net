using static Chevie.Tests.SymplecticReference;

namespace Chevie.Tests;

public class SymplecticGreenCharacteristicTwoTests
{
    [Theory]
    [InlineData(2)] [InlineData(4)] [InlineData(6)] [InlineData(8)] [InlineData(10)] [InlineData(12)]
    public void MatchesEverySignedCycleAndMarkedClass(int dimension) =>
        CheckTable(dimension, GreenTable.SpCharacteristicTwo(dimension));

    [Theory]
    [InlineData(2)] [InlineData(4)] [InlineData(6)] [InlineData(8)] [InlineData(10)] [InlineData(12)]
    public void GSpMatchesEverySignedCycleAndMarkedClass(int dimension) =>
        CheckTable(dimension, GreenTable.GSpCharacteristicTwo(dimension));

    [Theory]
    [InlineData(2)] [InlineData(4)] [InlineData(6)] [InlineData(8)] [InlineData(10)] [InlineData(12)]
    public void AdjointPSpMatchesEverySignedCycleAndMarkedClass(int dimension) =>
        CheckTable(dimension, GreenTable.PSpCharacteristicTwo(dimension));

    [Fact]
    public void AdjointPSpRetainsBothRegularFormsOverTheFieldOfFourElements()
    {
        var table = GreenTable.PSpCharacteristicTwo(4);
        CheckMarkedClasses(table);
        Assert.Equal((4, 0), table.Classes[4]);
        Assert.Equal((4, 1), table.Classes[5]);
        Assert.Equal(new Rational(30600), table.ClassSizes[4].Evaluate(4));
        Assert.Equal(table.ClassSizes[4], table.ClassSizes[5]);
        Assert.Equal("C0:|", table.RowNames[5]);
        Assert.Equal(new Rational(4), table[5, 4].Evaluate(4));
        Assert.Equal(new Rational(-4), table[5, 5].Evaluate(4));
    }

    [Theory]
    [InlineData(-2)] [InlineData(0)] [InlineData(1)] [InlineData(5)]
    public void AdjointPSpRequiresPositiveEvenDimension(int dimension) =>
        Assert.Throws<ArgumentOutOfRangeException>(() => GreenTable.PSpCharacteristicTwo(dimension));

    private static void CheckTable(int dimension, CharacteristicTwoSymplecticGreenTable table)
    {
        var reference = CharacteristicTwo.Single(t => t.Dimension == dimension);
        CheckColumns(reference, table.ColumnNames, table.ColumnPartitions, table.Classes, table.ClassSizes,
            table.EpsilonZeroParts);
        CheckGreenRows(reference, table.RowNames, table.RowPartitions, table.RowBipartitions,
            (i, j) => table[i, j]);
    }

    [Fact]
    public void GSpRetainsMarkedClassesAndBothRegularFormsInCharacteristicTwo()
    {
        var even = GreenTable.GSpCharacteristicTwo(4);
        var odd = GreenTable.GSp(4);
        CheckMarkedClasses(even);
        Assert.Equal("4", odd.ColumnNames[^1]);
        Assert.Equal((4, 0), even.Classes[4]);
        Assert.Equal((4, 1), even.Classes[5]);
        Assert.Equal(odd.ClassSizes[^1], even.ClassSizes[4] + even.ClassSizes[5]);
        Assert.Equal("C0:|", even.RowNames[^1]);
        Assert.Equal(LaurentPolynomial.Variable, even[5, 4]);
        Assert.Equal(-LaurentPolynomial.Variable, even[5, 5]);
    }

    [Theory]
    [InlineData(-2)] [InlineData(0)] [InlineData(1)] [InlineData(5)]
    public void GSpRequiresPositiveEvenDimension(int dimension) =>
        Assert.Throws<ArgumentOutOfRangeException>(() => GreenTable.GSpCharacteristicTwo(dimension));

    [Fact]
    public void EpsilonSeparatesGeometricClassesWithTheSamePartition()
    {
        var even = GreenTable.SpCharacteristicTwo(4);
        var odd = GreenTable.Sp(4);
        CheckMarkedClasses(even);
        Assert.Throws<NotSupportedException>(() => ((IList<int>)even.EpsilonZeroParts[2])[0] = 9);
        Assert.Equal(odd.Classes[0].Geometric, odd.Classes[1].Geometric);
        Assert.Equal(new[] { "22(11)", "22(2)" }, odd.ColumnNames.Take(2));
    }

    private static void CheckMarkedClasses(CharacteristicTwoSymplecticGreenTable even)
    {
        Assert.Equal(new[] { "1111", "22", "(22)", "211", "4(11)", "4(2)" }, even.ColumnNames);
        Assert.Equal(even.ColumnPartitions[1], even.ColumnPartitions[2]);
        Assert.NotEqual(even.Classes[1].Geometric, even.Classes[2].Geometric);
        Assert.Empty(even.EpsilonZeroParts[1]);
        Assert.Equal(new[] { 2 }, even.EpsilonZeroParts[2]);
        Assert.Equal(new Rational(45), even.ClassSizes[1].Evaluate(2));
        Assert.Equal(new Rational(15), even.ClassSizes[2].Evaluate(2));
    }

    [Fact]
    public void CuspidalSeriesHasIntegralShiftAndOppositeRegularValues()
    {
        var table = GreenTable.SpCharacteristicTwo(4);
        var q = LaurentPolynomial.Variable;
        Assert.Equal("C0:|", table.RowNames[5]);
        for (var j = 0; j < 4; j++) Assert.Equal(LaurentPolynomial.Zero, table[5, j]);
        Assert.Equal(q, table[5, 4]);
        Assert.Equal(-q, table[5, 5]);
        Assert.Equal(new Rational(-4), table[5, 5].Evaluate(4));
    }

    [Theory]
    [InlineData(-2)] [InlineData(0)] [InlineData(1)] [InlineData(5)]
    public void RequiresPositiveEvenDimension(int dimension) =>
        Assert.Throws<ArgumentOutOfRangeException>(() => GreenTable.SpCharacteristicTwo(dimension));
}
