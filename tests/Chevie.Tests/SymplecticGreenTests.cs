using static Chevie.Tests.SymplecticReference;
using Chevie;

namespace Chevie.Tests;

public class SymplecticGreenTests
{
    [Theory]
    [InlineData(2)] [InlineData(4)] [InlineData(6)] [InlineData(8)] [InlineData(10)] [InlineData(12)]
    public void MatchesEveryGeneralizedRowAndRationalClass(int dimension)
    {
        var reference = Tables.Single(t => t.Dimension == dimension);
        var table = GreenTable.Sp(dimension);
        CheckColumns(reference, table.ColumnNames, table.ColumnPartitions, table.Classes, table.ClassSizes);
        CheckGreenRows(reference, table.RowNames, table.RowPartitions, table.RowBipartitions,
            (i, j) => table[i, j].InV);
    }

    [Fact]
    public void ComponentCharactersSeparateClassesAndGiveOppositeHalfPowers()
    {
        var table = GreenTable.Sp(4);
        Assert.Equal("22(11)", table.ColumnNames[0]);
        Assert.Equal("22(2)", table.ColumnNames[1]);
        Assert.NotEqual(table.ClassSizes[0], table.ClassSizes[1]);
        Assert.Equal(new Rational(1, 2), table.ClassSizes[0][5]);
        Assert.Equal(new Rational(-1, 2), table.ClassSizes[1][5]);
        Assert.Equal("v", table[5, 5].ToString());
        Assert.Equal("-v", table[5, 6].ToString());
        Assert.Equal(new Rational(3), table[5, 5].InV.Evaluate(3));
        Assert.Equal("v^5 + v^3", table[5, 3].ToString());
    }

    [Theory]
    [InlineData(-2)] [InlineData(0)] [InlineData(1)] [InlineData(5)]
    public void RequiresPositiveEvenDimension(int dimension) =>
        Assert.Throws<ArgumentOutOfRangeException>(() => GreenTable.Sp(dimension));
}
