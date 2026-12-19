using static Chevie.Tests.SymplecticReference;

namespace Chevie.Tests;

public class SymplecticGreenCharacteristicTwoTests
{
    [Theory]
    [InlineData(2)] [InlineData(4)] [InlineData(6)] [InlineData(8)] [InlineData(10)] [InlineData(12)]
    public void MatchesEverySignedCycleAndMarkedClass(int dimension)
    {
        var reference = CharacteristicTwo.Single(t => t.Dimension == dimension);
        var table = GreenTable.SpCharacteristicTwo(dimension);
        Assert.Equal(reference.RowNames, table.RowNames);
        Assert.Equal(reference.ColumnNames, table.ColumnNames);
        Assert.Equal(reference.RowBipartitions.Length, table.RowBipartitions.Count);
        Assert.Equal(reference.RowPartitions.Length, table.RowPartitions.Count);
        Assert.Equal(reference.Classes.Length, table.Classes.Count);
        Assert.Equal(reference.Classes.Length, table.ColumnPartitions.Count);
        Assert.Equal(reference.Classes.Length, table.EpsilonZeroParts.Count);
        Assert.Equal(reference.ClassSizes.Select(Decode), table.ClassSizes);
        for (var j = 0; j < reference.Classes.Length; j++)
        {
            var pair = reference.Classes[j];
            Assert.Equal((pair[0], pair[1]), table.Classes[j]);
            Assert.Equal(reference.ColumnPartitions[j], table.ColumnPartitions[j]);
            Assert.Equal(reference.EpsilonZeroParts![j], table.EpsilonZeroParts[j]);
        }
        for (var i = 0; i < reference.Values.Length; i++)
        {
            Assert.Equal(reference.RowPartitions[i], table.RowPartitions[i]);
            if (dimension > 2)
            {
                Assert.Equal(reference.RowBipartitions[i][0], table.RowBipartitions[i].Positive);
                Assert.Equal(reference.RowBipartitions[i][1], table.RowBipartitions[i].Negative);
            }
            Assert.Equal(table.ColumnNames.Count, reference.Values[i].Length);
            for (var j = 0; j < reference.Values[i].Length; j++)
            {
                var expected = Decode(reference.Values[i][j]);
                var actual = table[i, j];
                Assert.True(expected == actual, $"Sp({dimension}) {table.RowNames[i]} on {table.ColumnNames[j]} expected {expected}, got {actual}");
            }
        }
        Assert.Equal(LaurentPolynomial.Variable.Pow(dimension * (dimension / 2)),
            table.ClassSizes.Aggregate(LaurentPolynomial.Zero, (sum, p) => sum + p));
    }

    [Fact]
    public void EpsilonSeparatesGeometricClassesWithTheSamePartition()
    {
        var even = GreenTable.SpCharacteristicTwo(4);
        var odd = GreenTable.Sp(4);
        Assert.Equal(new[] { "1111", "22", "(22)", "211", "4(11)", "4(2)" }, even.ColumnNames);
        Assert.Equal(even.ColumnPartitions[1], even.ColumnPartitions[2]);
        Assert.NotEqual(even.Classes[1].Geometric, even.Classes[2].Geometric);
        Assert.Empty(even.EpsilonZeroParts[1]);
        Assert.Equal(new[] { 2 }, even.EpsilonZeroParts[2]);
        Assert.Throws<NotSupportedException>(() => ((IList<int>)even.EpsilonZeroParts[2])[0] = 9);
        Assert.Equal(odd.Classes[0].Geometric, odd.Classes[1].Geometric);
        Assert.Equal(new[] { "22(11)", "22(2)" }, odd.ColumnNames.Take(2));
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
