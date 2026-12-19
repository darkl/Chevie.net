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
        Assert.Equal(reference.RowNames, table.RowNames);
        Assert.Equal(reference.ColumnNames, table.ColumnNames);
        Assert.Equal(reference.RowBipartitions.Length, table.RowBipartitions.Count);
        Assert.Equal(reference.RowPartitions.Length, table.RowPartitions.Count);
        Assert.Equal(reference.Classes.Length, table.Classes.Count);
        Assert.Equal(reference.Classes.Length, table.ColumnPartitions.Count);
        Assert.Equal(reference.ClassSizes.Select(Decode), table.ClassSizes);
        for (var j = 0; j < reference.Classes.Length; j++)
        {
            var pair = reference.Classes[j];
            Assert.Equal((pair[0], pair[1]), table.Classes[j]);
            Assert.Equal(reference.ColumnPartitions[j], table.ColumnPartitions[j]);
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
                Assert.True(expected == actual, $"GSp({dimension}) {table.RowNames[i]} on {table.ColumnNames[j]} expected {expected}, got {actual}");
            }
        }
        Assert.Equal(LaurentPolynomial.Variable.Pow(dimension * (dimension / 2)),
            table.ClassSizes.Aggregate(LaurentPolynomial.Zero, (sum, p) => sum + p));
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
