using static Chevie.Tests.SymplecticReference;

namespace Chevie.Tests;

public class GSpGreenTests
{
    [Theory]
    [InlineData(2)] [InlineData(4)] [InlineData(6)] [InlineData(8)] [InlineData(10)] [InlineData(12)]
    public void MatchesEverySeriesAndRationalClass(int dimension) =>
        CheckTable(dimension, GreenTable.GSp(dimension));

    [Theory]
    [InlineData(2)] [InlineData(4)] [InlineData(6)] [InlineData(8)] [InlineData(10)] [InlineData(12)]
    public void AdjointPSpMatchesEverySeriesAndRationalClass(int dimension) =>
        CheckTable(dimension, GreenTable.PSp(dimension));

    private static void CheckTable(int dimension, GSpGreenTable table)
    {
        var reference = Similitudes.Single(t => t.Dimension == dimension);
        CheckColumns(reference, table.ColumnNames, table.ColumnPartitions, table.Classes, table.ClassSizes);
        CheckGreenRows(reference, table.RowNames, table.RowPartitions, table.RowBipartitions,
            (i, j) => table[i, j]);
    }

    [Fact]
    public void AdjointRankOneUsesFullRationalPoints()
    {
        var sp = GreenTable.Sp(2);
        var adjoint = GreenTable.PSp(2);
        Assert.Equal(new[] { "11", "2", "cuspidal" }, sp.RowNames);
        Assert.Equal(new[] { "11", "2" }, adjoint.RowNames);
        Assert.Equal(new[] { "11", "2(11)", "2(2)" }, sp.ColumnNames);
        Assert.Equal(new[] { "11", "2" }, adjoint.ColumnNames);
        Assert.Equal(sp.ClassSizes[1] + sp.ClassSizes[2], adjoint.ClassSizes[1]);
        Assert.Equal(new Rational(8), adjoint.ClassSizes[1].Evaluate(3));
    }

    [Fact]
    public void AdjointRankTwoRetainsBothFormsOfTwoEqualBlocks()
    {
        var table = GreenTable.PSp(4);
        Assert.Equal(new[] { "22(11)", "22(2)", "1111", "211", "4" }, table.ColumnNames);
        Assert.Equal(new Rational[] { 480, 240, 1, 80, 5760 }, table.ClassSizes.Select(p => p.Evaluate(3)));
        Assert.Equal(new Rational[] { 10, 4, 160, 16, 1 },
            Enumerable.Range(0, 5).Select(j => table[0, j].Evaluate(3)));
    }

    [Theory]
    [InlineData(-2)] [InlineData(0)] [InlineData(1)] [InlineData(5)]
    public void AdjointPSpRequiresPositiveEvenDimension(int dimension) =>
        Assert.Throws<ArgumentOutOfRangeException>(() => GreenTable.PSp(dimension));

    [Fact]
    public void SimilitudesFuseOnlySomeRationalClasses()
    {
        var sp = GreenTable.Sp(4);
        var gsp = GreenTable.GSp(4);
        Assert.Equal(new[] { "22(11)", "22(2)", "1111", "211", "4" }, gsp.ColumnNames);
        Assert.Equal(sp.ClassSizes.Take(3), gsp.ClassSizes.Take(3));
        Assert.Equal(sp.ClassSizes[3] + sp.ClassSizes[4], gsp.ClassSizes[3]);
        Assert.Equal(sp.ClassSizes[5] + sp.ClassSizes[6], gsp.ClassSizes[4]);
        Assert.Equal(new Rational(5760), gsp.ClassSizes[4].Evaluate(3));
    }

    [Fact]
    public void CuspidalRowUsesTheOrderedQuotientGenerators()
    {
        var table = GreenTable.GSp(12);
        Assert.Equal("C0:|", table.RowNames[^1]);
        Assert.Equal(new[] { "642(11,11)", "642(11,2)", "642(2,11)", "642(2,2)" },
            table.ColumnNames.Skip(46).Take(4));
        var q7 = LaurentPolynomial.Variable.Pow(7);
        Assert.Equal(new[] { q7, q7, -q7, -q7 },
            Enumerable.Range(46, 4).Select(j => table[table.RowNames.Count - 1, j]));
    }

    [Theory]
    [InlineData(-2)] [InlineData(0)] [InlineData(1)] [InlineData(5)]
    public void RequiresPositiveEvenDimension(int dimension) =>
        Assert.Throws<ArgumentOutOfRangeException>(() => GreenTable.GSp(dimension));
}
