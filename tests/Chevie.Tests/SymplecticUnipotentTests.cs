using static Chevie.Tests.SymplecticReference;

namespace Chevie.Tests;

public class SymplecticUnipotentTests
{
    [Theory]
    [InlineData(2)] [InlineData(4)] [InlineData(6)] [InlineData(8)] [InlineData(10)] [InlineData(12)]
    public void MatchesEverySymbolAndRestrictionInReferenceOrder(int dimension)
    {
        var table = UnipotentValues.Sp(dimension);
        Assert.Empty(table.EpsilonZeroParts);
        CheckTable(Restrictions.Single(t => t.Dimension == dimension),
            Tables.Single(t => t.Dimension == dimension), table);
    }

    [Theory]
    [InlineData(2)] [InlineData(4)] [InlineData(6)] [InlineData(8)] [InlineData(10)] [InlineData(12)]
    public void MatchesEverySymbolAndMarkedClassInCharacteristicTwo(int dimension)
    {
        var rows = CharacteristicTwoRestrictions.Single(t => t.Dimension == dimension);
        var columns = CharacteristicTwo.Single(t => t.Dimension == dimension);
        var table = UnipotentValues.SpCharacteristicTwo(dimension);
        Assert.Equal(columns.Classes.Length, table.EpsilonZeroParts.Count);
        for (var j = 0; j < columns.Classes.Length; j++)
            Assert.Equal(columns.EpsilonZeroParts![j], table.EpsilonZeroParts[j]);
        CheckTable(rows, columns, table);
    }

    [Theory]
    [InlineData(2)] [InlineData(4)] [InlineData(6)] [InlineData(8)] [InlineData(10)] [InlineData(12)]
    public void GSpMatchesEverySymbolAndRationalClass(int dimension)
    {
        var table = UnipotentValues.GSp(dimension);
        Assert.Empty(table.EpsilonZeroParts);
        CheckTable(SimilitudeRestrictions.Single(t => t.Dimension == dimension),
            Similitudes.Single(t => t.Dimension == dimension), table, "GSp");
    }

    [Fact]
    public void GSpFusionPreservesCharacterValuesAndAddsClassSizes()
    {
        var sp = UnipotentValues.Sp(4);
        var gsp = UnipotentValues.GSp(4);
        Assert.Equal(sp.RowNames, gsp.RowNames);
        Assert.Equal(new[] { "22(11)", "22(2)", "1111", "211", "4" }, gsp.ColumnNames);
        Assert.Equal(sp.ClassSizes[3] + sp.ClassSizes[4], gsp.ClassSizes[3]);
        Assert.Equal(sp.ClassSizes[5] + sp.ClassSizes[6], gsp.ClassSizes[4]);
        for (var i = 0; i < gsp.RowNames.Count; i++)
        {
            Assert.Equal(sp[i, 3], gsp[i, 3]);
            Assert.Equal(sp[i, 4], gsp[i, 3]);
            Assert.Equal(sp[i, 5], gsp[i, 4]);
            Assert.Equal(sp[i, 6], gsp[i, 4]);
        }
        var q = LaurentPolynomial.Variable;
        Assert.Equal("(0,1,2|)", gsp.RowNames[5]);
        Assert.Equal(LaurentPolynomial.Zero, gsp[5, 0]);
        Assert.Equal(q, gsp[5, 1]);
        Assert.Equal(new Rational(1, 2) * (q - q.Pow(2)), gsp[5, 3]);
    }

    [Theory]
    [InlineData(-2)] [InlineData(0)] [InlineData(1)] [InlineData(5)]
    public void GSpRequiresPositiveEvenDimension(int dimension) =>
        Assert.Throws<ArgumentOutOfRangeException>(() => UnipotentValues.GSp(dimension));

    private static void CheckTable(Characters rows, Green columns, SymplecticUnipotentValues table,
        string group = "Sp")
    {
        var dimension = rows.Dimension;
        Assert.Equal(rows.RowNames.Length, rows.Values.Length);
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
                Assert.True(expected == actual, $"{group}({dimension}) {table.RowNames[i]} on {table.ColumnNames[j]} expected {expected}, got {actual}");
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
    public void CharacteristicTwoCuspidalRowSeparatesMarkedAndRegularClasses()
    {
        var table = UnipotentValues.SpCharacteristicTwo(4);
        var green = GreenTable.SpCharacteristicTwo(4);
        var q = LaurentPolynomial.Variable;
        var half = new Rational(1, 2);
        Assert.Equal("(0,1,2|)", table.RowNames[5]);
        Assert.Equal(new[] { "1111", "22", "(22)", "211", "4(11)", "4(2)" }, table.ColumnNames);
        Assert.Equal(table.ColumnPartitions[1], table.ColumnPartitions[2]);
        Assert.Empty(table.EpsilonZeroParts[1]);
        Assert.Equal(new[] { 2 }, table.EpsilonZeroParts[2]);
        Assert.Throws<NotSupportedException>(() => ((IList<int>)table.EpsilonZeroParts[2])[0] = 4);
        Assert.Equal(half * q, table[5, 1]);
        Assert.Equal(half * (q - q.Pow(2)), table[5, 2]);
        Assert.Equal(half * green[5, 4], table[5, 4]);
        Assert.Equal(-half * q, table[5, 5]);
        Assert.Equal(new Rational[] { 1, 1, -1, -1, 1, -1 },
            Enumerable.Range(0, 6).Select(j => table[5, j].Evaluate(2)));
    }

    [Fact]
    public void DefectFiveRetainsTheThirdSpringerSeriesInCharacteristicTwo()
    {
        var table = UnipotentValues.SpCharacteristicTwo(12);
        var quarter = new Rational(1, 4) * LaurentPolynomial.Variable.Pow(5);
        Assert.Equal("(0,1,2,3,4|)", table.RowNames[85]);
        Assert.Equal("84(11,11)", table.ColumnNames[33]);
        Assert.Equal("84(2,11)", table.ColumnNames[35]);
        Assert.Equal(quarter, table[85, 33]);
        Assert.Equal(-quarter, table[85, 35]);
    }

    [Theory]
    [InlineData(-2)] [InlineData(0)] [InlineData(1)] [InlineData(5)]
    public void CharacteristicTwoRequiresPositiveEvenDimension(int dimension) =>
        Assert.Throws<ArgumentOutOfRangeException>(() => UnipotentValues.SpCharacteristicTwo(dimension));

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
