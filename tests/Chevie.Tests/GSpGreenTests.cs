using static Chevie.Tests.SymplecticReference;

namespace Chevie.Tests;

public class GSpGreenTests
{
    [Theory]
    [InlineData(2)] [InlineData(4)] [InlineData(6)] [InlineData(8)] [InlineData(10)] [InlineData(12)]
    public void MatchesEverySeriesAndRationalClass(int dimension)
    {
        var reference = Similitudes.Single(t => t.Dimension == dimension);
        var table = GreenTable.GSp(dimension);
        CheckColumns(reference, table.ColumnNames, table.ColumnPartitions, table.Classes, table.ClassSizes);
        CheckGreenRows(reference, table.RowNames, table.RowPartitions, table.RowBipartitions,
            (i, j) => table[i, j]);
    }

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
