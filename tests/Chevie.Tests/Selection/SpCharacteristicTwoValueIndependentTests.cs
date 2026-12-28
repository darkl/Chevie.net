using System.Numerics;

namespace Chevie.Tests;

public class SpCharacteristicTwoValueIndependentTests
{
    [Fact]
    public void RankOneValuesRecoverS3AndTheTwoA5QuadraticValues()
    {
        var selector = OrdinaryCharacterSelector.SpCharacteristicTwo(1);
        var cuspidal = selector.Characters(limit: 100).Items.Single(r => r.Orbits is [{ Sign: -1 }]);
        var steinberg = selector.Characters(limit: 100).Items.Single(r => r.Orbits.Count == 0 && r.Degree.Evaluate(2) == 2);
        var regular = selector.Classes(limit: 100).Items.Single(c => c.Class.SelfDual?.UnipotentLabel == "2");
        var elliptic = selector.Classes(limit: 100).Items.Single(c => c.Orbits is [{ Sign: -1 }]);
        Assert.Equal((Cyclotomic)(-1), selector.Specialize(cuspidal.Id, regular.Id, 2, new Dictionary<string, Rational>(), [1]).Value);
        Assert.Equal(Cyclotomic.Zero, selector.Specialize(steinberg.Id, regular.Id, 2, new Dictionary<string, Rational>(), []).Value);
        Assert.Equal(Cyclotomic.One, selector.Specialize(cuspidal.Id, elliptic.Id, 2,
            new Dictionary<string, Rational> { ["x1"] = new(1, 3) }, [1]).Value);
        Assert.Equal((Cyclotomic)(-1), selector.Specialize(steinberg.Id, elliptic.Id, 2,
            new Dictionary<string, Rational> { ["x1"] = new(1, 3) }, []).Value);
        var z = Cyclotomic.RootOfUnity(5);
        var turns = new Dictionary<string, Rational> { ["x1"] = new(1, 5) };
        Assert.Equal(-(z + z.Conjugate()), selector.Specialize(cuspidal.Id, elliptic.Id, 4, turns, [1]).Value);
        Assert.Equal(-(z.Pow(2) + z.Pow(3)), selector.Specialize(cuspidal.Id, elliptic.Id, 4, turns, [2]).Value);
    }

    [Fact]
    public void Sp4AtTwoIsAnIntegralOrthogonalCharacterTableOfS6()
    {
        var selector = OrdinaryCharacterSelector.SpCharacteristicTwo(2);
        var rows = selector.Characters(limit: 1000).Items.Where(r => selector.Multiplicity(r.Id, 2) > 0).ToArray();
        var columns = selector.Classes(limit: 1000).Items.Where(c => selector.Multiplicity(c.Id, 2) > 0).ToArray();
        Assert.Equal(11, rows.Length); Assert.Equal(11, columns.Length);
        Assert.All(rows, r => Assert.Equal(BigInteger.One, selector.Multiplicity(r.Id, 2)));
        Assert.All(columns, c => Assert.Equal(BigInteger.One, selector.Multiplicity(c.Id, 2)));
        var values = new Cyclotomic[11, 11];
        for (var i = 0; i < rows.Length; i++)
        for (var j = 0; j < columns.Length; j++)
        {
            var digits = Enumerable.Repeat(BigInteger.One, rows[i].Orbits.Count).ToArray();
            var turns = columns[j].Orbits.ToDictionary(o => o.Name,
                o => new Rational(1, BigInteger.Pow(2, o.Degree) - o.Sign));
            values[i, j] = selector.Specialize(rows[i].Id, columns[j].Id, 2, turns, digits).Value;
        }
        for (var i = 0; i < rows.Length; i++)
        for (var j = 0; j < rows.Length; j++)
        {
            var inner = Cyclotomic.Zero;
            for (var c = 0; c < columns.Length; c++)
                inner += values[i, c] * values[j, c].Conjugate() * columns[c].ClassSize.Evaluate(2);
            Assert.Equal((Cyclotomic)(i == j ? 720 : 0), inner);
        }
        var sign = Array.FindIndex(rows, r => r.Orbits.Count == 0 && r.PositiveSymbol.Upper.SequenceEqual(new[] { 0, 1, 2 }) &&
            r.PositiveSymbol.Lower.Count == 0);
        Assert.True(sign >= 0);
        Assert.Equal(new Rational(1), rows[sign].Degree.Evaluate(2));
        for (var j = 0; j < columns.Length; j++) Assert.Contains(values[sign, j], new Cyclotomic[] { -1, 1 });
    }

    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    public void FullPureUnipotentColumnsMatchTheExistingCharacteristicTwoProvider(int rank)
    {
        var selector = OrdinaryCharacterSelector.SpCharacteristicTwo(rank);
        var pure = selector.Characters(limit: 1000).Items.Where(r => r.Orbits.Count == 0).ToArray();
        var table = UnipotentValues.SpCharacteristicTwo(2 * rank);
        Assert.Equal(table.RowNames.Count, pure.Length);
        foreach (var column in selector.Classes(limit: 1000).Items.Where(c => c.Class.SelfDual?.Rank == rank))
        {
            var at = table.ColumnNames.ToList().IndexOf(column.Class.SelfDual!.UnipotentLabel);
            Assert.True(at >= 0);
            for (var r = 0; r < pure.Length; r++)
            {
                var expression = selector.Expression(pure[r].Id, column.Id);
                var expected = table[r, at];
                if (expected.IsZero) Assert.Empty(expression.Terms);
                else Assert.Equal(expected, Assert.Single(expression.Terms).Coefficient);
            }
        }
    }

    [Fact]
    public void AProperNormCarriesANonzeroNonuniformRationalComponentCorrection()
    {
        var selector = OrdinaryCharacterSelector.SpCharacteristicTwo(4);
        var row = selector.Characters(limit: 1000).Items.Single(r => r.PositiveSymbol.Upper.SequenceEqual(new[] { 0, 1, 2 }) &&
            r.PositiveSymbol.Lower.Count == 0 && r.Orbits is [{ Degree: 1, Sign: 1 }] &&
            r.Orbits[0].Partition.SequenceEqual(new[] { 2 }));
        var columns = new[] { "4(11)", "4(2)" }.Select(label => selector.ClassCatalog.ClassInfo(
            [new(2, 1, 1)], new(2, label))).ToArray();
        var a = selector.Expression(row.Id, columns[0]);
        var b = selector.Expression(row.Id, columns[1]);
        Assert.Equal(4, a.Terms.Count); Assert.Equal(4, b.Terms.Count);
        var coefficient = LaurentPolynomial.Variable * new Rational(1, 4);
        Assert.Contains(a.Terms[0].Coefficient, new[] { coefficient, -coefficient });
        foreach (var (x, y) in a.Terms.Zip(b.Terms))
        {
            Assert.Equal(-x.Coefficient, y.Coefficient);
            Assert.Equal(2, x.Arguments[0].Single().NormFromDegree);
            Assert.Equal(1, x.Arguments[0].Single().NormToDegree);
        }
        var q = BigInteger.Pow(2, 102); // q=4 mod 15 gives a full split degree-two class mark.
        var turns = new Dictionary<string, Rational> { ["x1"] = new(1, 15) };
        a.ValidateParameters(q, turns, [1]);
        var first = a.Specialize(q, turns, [1]).Value;
        var second = b.Specialize(q, turns, [1]).Value;
        Assert.NotEqual(Cyclotomic.Zero, first);
        Assert.Equal(-first, second);
    }

    [Fact]
    public void ZeroExpressionsValidateAllDomainsAndImmutableReplayKeepsItsScope()
    {
        var selector = OrdinaryCharacterSelector.SpCharacteristicTwo(1);
        var row = selector.Characters(limit: 100).Items.Single(r => r.Orbits is [{ Sign: -1 }]);
        var column = selector.Classes(limit: 100).Items.Single(c => c.Orbits is [{ Sign: 1 }]);
        var expression = selector.Expression(row.Id, column.Id);
        Assert.Empty(expression.Terms);
        var values = new Dictionary<string, Rational> { ["x1"] = new(1, 3) };
        var digits = new BigInteger[] { 1 };
        var point = selector.Representative(row.Id, column.Id, 4, values, digits);
        values["x1"] = new(1, 5); digits[0] = 0;
        Assert.Equal(new Rational(1, 3), point.Eigenvalues["x1"]);
        Assert.Equal(BigInteger.One, point.Exponents[0]);
        Assert.Equal(Cyclotomic.Zero, selector.Specialize(point).Value);
        Assert.Throws<ArgumentException>(() => OrdinaryCharacterSelector.SpCharacteristicTwo(2).Specialize(point));
        Assert.Throws<ArgumentException>(() => expression.Specialize(4, values, [1]));
        Assert.Throws<ArgumentException>(() => expression.Specialize(4,
            new Dictionary<string, Rational> { ["X1"] = new(1, 3) }, [1]));
        Assert.Throws<ArgumentException>(() => expression.Specialize(4,
            new Dictionary<string, Rational> { ["x1"] = new(1, 3) }, [0]));
        Assert.Throws<ArgumentOutOfRangeException>(() => expression.Specialize(3,
            new Dictionary<string, Rational> { ["x1"] = new(1, 3) }, [1]));
        Assert.Throws<ArgumentOutOfRangeException>(() => selector.Expression(row.Id, column.Id, maximumTerms: 0));
        var rankTwo = OrdinaryCharacterSelector.SpCharacteristicTwo(2);
        Assert.Throws<InvalidOperationException>(() => rankTwo.Expression(rankTwo.Characters(limit: 1).Items[0].Id,
            rankTwo.Classes(limit: 1).Items[0].Id, maximumTerms: 1));
    }
}
