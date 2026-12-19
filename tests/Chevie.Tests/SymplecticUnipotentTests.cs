using static Chevie.Tests.SymplecticReference;

namespace Chevie.Tests;

public class SymplecticUnipotentTests
{
    [Theory]
    [InlineData(2)] [InlineData(4)] [InlineData(6)] [InlineData(8)] [InlineData(10)] [InlineData(12)]
    public void MatchesEverySymbolAndRestrictionInReferenceOrder(int dimension)
    {
        var rows = Restrictions.Single(t => t.Dimension == dimension);
        var columns = Tables.Single(t => t.Dimension == dimension);
        var table = UnipotentValues.Sp(dimension);
        Assert.Equal(rows.RowNames, table.RowNames);
        Assert.Equal(rows.RowSymbols.Length, table.RowSymbols.Count);
        Assert.Equal(rows.RowPartitions.Length, table.RowPartitions.Count);
        Assert.Equal(columns.ColumnNames, table.ColumnNames);
        Assert.Equal(columns.ClassSizes.Select(Decode), table.ClassSizes);
        Assert.Equal(columns.Classes.Length, table.Classes.Count);
        Assert.Equal(columns.ColumnPartitions.Length, table.ColumnPartitions.Count);
        for (var j = 0; j < columns.Classes.Length; j++)
        {
            Assert.Equal((columns.Classes[j][0], columns.Classes[j][1]), table.Classes[j]);
            Assert.Equal(columns.ColumnPartitions[j], table.ColumnPartitions[j]);
        }
        for (var i = 0; i < rows.Values.Length; i++)
        {
            Assert.Equal(rows.RowPartitions[i], table.RowPartitions[i]);
            if (dimension > 2)
            {
                Assert.Equal(rows.RowSymbols[i][0], table.RowSymbols[i].Upper);
                Assert.Equal(rows.RowSymbols[i][1], table.RowSymbols[i].Lower);
            }
            Assert.Equal(columns.Classes.Length, rows.Values[i].Length);
            for (var j = 0; j < rows.Values[i].Length; j++)
            {
                var expected = Decode(rows.Values[i][j]);
                var actual = table[i, j];
                Assert.True(expected == actual, $"Sp({dimension}) {table.RowNames[i]} on {table.ColumnNames[j]} expected {expected}, got {actual}");
            }
        }
    }

    [Fact]
    public void CuspidalRestrictionDistinguishesRationalFormsAndExcludesHalfPowers()
    {
        var table = UnipotentValues.Sp(4);
        var green = GreenTable.Sp(4);
        var q = LaurentPolynomial.Variable;
        var half = new Rational(1, 2);
        Assert.Equal("(0,1,2|)", table.RowNames[5]);
        Assert.Equal("22(11)", table.ColumnNames[0]);
        Assert.Equal("22(2)", table.ColumnNames[1]);
        Assert.Equal(LaurentPolynomial.Zero, table[5, 0]);
        Assert.Equal(q, table[5, 1]);
        Assert.Equal(half * q * (q - 1).Pow(2), table[5, 2]);
        Assert.Equal(new Rational(6), table[5, 2].Evaluate(3));

        // Opposite half powers in the nonprincipal Springer series do not
        // contribute to the equal values on the two forms of (2,1,1).
        var v = LaurentPolynomial.Variable;
        Assert.Equal("C1:1|", green.RowNames[5]);
        Assert.Equal(v.Pow(5) + v.Pow(3), green[5, 3].InV);
        Assert.Equal(-green[5, 3].InV, green[5, 4].InV);
        Assert.Equal(half * (q - q.Pow(2)), table[5, 3]);
        Assert.Equal(table[5, 3], table[5, 4]);
        Assert.Equal(new Rational(-3), table[5, 4].Evaluate(3));
    }

    [Fact]
    public void SymbolRowsAreReadOnly()
    {
        var symbol = UnipotentValues.Sp(4).RowSymbols[0];
        Assert.Throws<NotSupportedException>(() => ((IList<int>)symbol.Upper)[0] = 9);
        Assert.Throws<NotSupportedException>(() => ((IList<int>)symbol.Lower)[0] = 9);
    }

    [Theory]
    [InlineData(-2)] [InlineData(0)] [InlineData(1)] [InlineData(5)]
    public void RequiresPositiveEvenDimension(int dimension) =>
        Assert.Throws<ArgumentOutOfRangeException>(() => UnipotentValues.Sp(dimension));
}
