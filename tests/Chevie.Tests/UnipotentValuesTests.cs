using Chevie;

namespace Chevie.Tests;

public class UnipotentValuesTests
{
    private static readonly TypeAReference[] Tables = TypeAReference.Load("gl-unipotent.json");
    private static readonly TypeAReference[] UnitaryTables = TypeAReference.Load("gu-unipotent.json");

    [Theory]
    [InlineData(1)] [InlineData(2)] [InlineData(3)] [InlineData(4)] [InlineData(5)]
    [InlineData(6)] [InlineData(7)] [InlineData(8)] [InlineData(9)] [InlineData(10)]
    public void MatchesEveryCharacterAndClassInReferenceOrder(int n)
        => Tables.Single(t => t.N == n).Check("GL", UnipotentValues.GL(n));

    [Theory]
    [InlineData(1)] [InlineData(2)] [InlineData(3)] [InlineData(4)] [InlineData(5)]
    [InlineData(6)] [InlineData(7)] [InlineData(8)] [InlineData(9)] [InlineData(10)]
    public void UnitaryMatchesEveryCharacterAndClassInReferenceOrder(int n)
        => UnitaryTables.Single(t => t.N == n).Check("GU", UnipotentValues.GU(n));

    [Fact]
    public void UnitaryRowSignsNormalizeDegreesAndRetainNegativeValues()
    {
        var q = LaurentPolynomial.Variable;
        Assert.Equal(q, UnipotentValues.GU(2)[0, 0]);
        var table = UnipotentValues.GU(3);
        Assert.Equal(q.Pow(3), table[0, 0]);
        Assert.Equal("^2A2", table.RowNames[1]);
        Assert.Equal("21", table.ColumnNames[1]);
        Assert.Equal(q.Pow(2) - q, table[1, 0]);
        Assert.Equal(-q, table[1, 1]);
        Assert.Equal(GreenTable.GU(3).ClassSizes, table.ClassSizes);
    }

    [Fact]
    public void UnitaryRankTwoLabelsRespectTheRelativeRootOrientation()
    {
        var table = UnipotentValues.GU(4);
        Assert.Equal(new[] { ".11", ".2", "1.1", "11.", "2." }, table.RowNames);
        Assert.Equal(new[] { "1111", "211", "22", "31", "4" }, table.ColumnNames);
    }

    [Fact]
    public void UnitaryBeyondFixturesKeepsPositiveDegreesAndCuspidalSeriesLabels()
    {
        var table = UnipotentValues.GU(11);
        Assert.Equal(56, table.RowNames.Count);
        Assert.Equal(".11111", table.RowNames[0]);
        Assert.Equal("^2A2:4.", table.RowNames[^2]);
        Assert.Equal("(10,1)", table.ColumnNames[^2]);
        Assert.Equal("5.", table.RowNames[^1]);
        Assert.Equal(LaurentPolynomial.Variable.Pow(55), table[0, 0]);
        for (var i = 0; i < table.RowNames.Count; i++)
        {
            var degree = table[i, 0];
            Assert.Equal(Rational.One, degree[degree.Degree]);
            Assert.Equal(LaurentPolynomial.One, table[table.RowNames.Count - 1, i]);
        }
    }

    [Fact]
    public void BeyondFixturesSteinbergAndTrivialHaveExpectedRestrictions()
    {
        var table = UnipotentValues.GL(11);
        Assert.Equal(56, table.RowPartitions.Count);
        Assert.Equal("11111111111", table.RowNames[0]);
        Assert.Equal("11", table.RowNames[^1]);
        Assert.Equal(LaurentPolynomial.Variable.Pow(55), table[0, 0]);
        for (var j = 0; j < table.ColumnPartitions.Count; j++)
        {
            if (j > 0) Assert.Equal(LaurentPolynomial.Zero, table[0, j]);
            Assert.Equal(LaurentPolynomial.One, table[table.RowNames.Count - 1, j]);
        }
    }

    [Fact]
    public void CharacterRowsRecoverGreenRowsForTheThreeCycleTypesOfS3()
    {
        var characters = UnipotentValues.GL(3);
        var green = GreenTable.GL(3);
        Assert.Equal(green.ClassSizes, characters.ClassSizes);
        for (var j = 0; j < 3; j++)
        {
            var sign = characters[0, j];
            var standard = characters[1, j];
            var trivial = characters[2, j];
            Assert.Equal(green[0, j], sign + 2 * standard + trivial);
            Assert.Equal(green[1, j], trivial - sign);
            Assert.Equal(green[2, j], sign - standard + trivial);
        }
    }

    [Theory]
    [InlineData(0)] [InlineData(-1)]
    public void RequiresPositiveDimension(int n)
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => UnipotentValues.GL(n));
        Assert.Throws<ArgumentOutOfRangeException>(() => UnipotentValues.GU(n));
    }
}
