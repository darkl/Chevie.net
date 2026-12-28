using System.Numerics;

namespace Chevie.Tests;

public class SOEvenSelectorIndependentTests
{
    [Theory]
    [InlineData(1, 1)] [InlineData(1, 3)] [InlineData(-1, 1)] [InlineData(-1, 3)]
    public void RankFiveComponentProjectorIsolatesANonzeroNonuniformLineLevi(int witt, int residue)
    {
        var selector = OrdinaryCharacterSelector.SOEven(5, witt, residue);
        var row = selector.Characters(limit: 2000).Items.Single(r => r.Positive is { Rank: 4 } core &&
            core.WittSign == witt && core.CharacterIndex == (witt == 1 ? 13 : 0) && r.Negative == null &&
            r.Factors is [{ Degree: 1, Sign: 1 }]);
        var columns = selector.Classes(limit: 2000).Items.Where(c =>
            c.Class.Positive is { Rank: 2, WittSign: 1 } plus && c.Class.Negative is { Rank: 2 } minus &&
            minus.WittSign == witt && plus.UnipotentLabel.StartsWith("2,2(", StringComparison.Ordinal) &&
            minus.UnipotentLabel.StartsWith("2,2(", StringComparison.Ordinal) &&
            c.Orbits is [{ Degree: 1, Sign: 1 }]).ToArray();
        Assert.Equal(4, columns.Length);
        var sums = new Dictionary<SpDeterminantPower, LaurentPolynomial>();
        var q = LaurentPolynomial.Variable;
        var field = residue == 1 ? 9 : 7;
        var value = Cyclotomic.Zero;
        foreach (var column in columns)
        {
            var component = (column.Class.Positive!.UnipotentLabel.EndsWith("(11)", StringComparison.Ordinal) ? 1 : -1) *
                (column.Class.Negative!.UnipotentLabel.EndsWith("(11)", StringComparison.Ordinal) ? 1 : -1);
            var f = selector.Expression(row.Id, column.Id);
            foreach (var t in f.Terms)
            {
                Assert.Empty(t.QuadraticPowers);
                var argument = Assert.Single(Assert.Single(t.Arguments));
                sums[argument] = sums.GetValueOrDefault(argument, LaurentPolynomial.Zero) + component * t.Coefficient;
            }
            value += component * selector.Specialize(row.Id, column.Id, field,
                new Dictionary<string, Rational> { ["x1"] = new(1, field - 1) }, [1]).Value;
        }
        var remaining = sums.Where(t => !t.Value.IsZero).ToArray();
        Assert.Equal(2, remaining.Length);
        Assert.Equal(new[] { -1, 1 }, remaining.Select(t => t.Key.Exponent).Order());
        foreach (var t in remaining)
        {
            Assert.Equal("x1", t.Key.Orbit);
            Assert.Equal(2 * (residue == 1 ? 1 : -1) * q.Pow(2), t.Value);
        }
        var z = Cyclotomic.RootOfUnity(field - 1);
        Assert.Equal(2 * (residue == 1 ? 1 : -1) * field * field * (z + z.Conjugate()), value);
        Assert.NotEqual(Cyclotomic.Zero, value);
    }

    [Fact]
    public void LargeFieldCountsAndImmutableRepresentativesReplayWithoutFieldCoordinates()
    {
        var selector = OrdinaryCharacterSelector.SOEven(2);
        var row = selector.Characters(limit: 64).Items.First(r => r.Orbits is [{ Degree: 1, Sign: 1 }, { Degree: 1, Sign: 1 }]);
        var column = selector.Classes(limit: 64).Items.First(c => c.Orbits is [{ Degree: 1, Sign: 1 }, { Degree: 1, Sign: 1 }]);
        var q = BigInteger.Pow(3, 100);
        var supply = (q - 3) / 2;
        Assert.True(selector.Admits(q));
        Assert.Equal(supply * (supply - 1) / 2, selector.Multiplicity(row.Id, q));
        Assert.Equal(supply * (supply - 1) / 2, selector.Multiplicity(column.Id, q));
        var turns = new Dictionary<string, Rational> { ["x1"] = new(1, 5), ["x2"] = new(2, 5) };
        BigInteger[] exponents = [1, 2];
        var point = selector.Representative(row.Id, column.Id, q, turns, exponents);
        turns["x1"] = Rational.Zero;
        exponents[0] = 0;
        Assert.Equal(new Rational(1, 5), point.Eigenvalues["x1"]);
        Assert.Equal(BigInteger.One, point.Exponents[0]);
        var reopened = OrdinaryCharacterSelector.SOEven(2);
        var value = reopened.Specialize(point);
        var z = Cyclotomic.RootOfUnity(5);
        Assert.Equal(2 + z + z.Conjugate(), value.Value);
        Assert.Equal((q + 1) * (q + 1), value.Degree);
        Assert.False(selector.Admits(BigInteger.Pow(3, 101)));
        Assert.Throws<ArgumentOutOfRangeException>(() => selector.Multiplicity(row.Id, BigInteger.Pow(3, 101)));
        Assert.Throws<ArgumentException>(() => OrdinaryCharacterSelector.SOEven(2, qMod4: 3).Specialize(point));
    }

    [Fact]
    public void ScopeResidueMarksAndPageWindowsAreCheckedEvenWhenTheValueVanishes()
    {
        var selector = OrdinaryCharacterSelector.SOEven(2);
        var row = selector.Characters(limit: 64).Items.First(r => r.Orbits is [{ Degree: 1, Sign: 1 }, { Degree: 1, Sign: 1 }]);
        var zero = selector.Classes(limit: 64).Items.First(c => c.Orbits is [{ Degree: 1, Sign: -1 }] &&
            c.Orbits[0].Partition.SequenceEqual(new[] { 1, 1 }));
        var point = new Dictionary<string, Rational> { ["x1"] = new(1, 10) };
        Assert.Empty(selector.Expression(row.Id, zero.Id).Terms);
        Assert.Equal(Cyclotomic.Zero, selector.Specialize(row.Id, zero.Id, 9, point, [1, 2]).Value);
        Assert.Throws<ArgumentException>(() => selector.Representative(row.Id, zero.Id, 9, point, [1, 7]));
        Assert.Throws<ArgumentException>(() => selector.Representative(row.Id, zero.Id, 9,
            new Dictionary<string, Rational> { ["x1"] = new(1, 8) }, [1, 2]));
        Assert.Throws<ArgumentException>(() => selector.Representative(row.Id, zero.Id, 9,
            new Dictionary<string, Rational> { ["X1"] = new(1, 10) }, [1, 2]));
        var insensitive = new Dictionary<string, Rational>(StringComparer.OrdinalIgnoreCase) { ["X1"] = new(1, 10) };
        Assert.Throws<ArgumentException>(() => selector.Representative(row.Id, zero.Id, 9, insensitive, [1, 2]));
        Assert.Throws<ArgumentException>(() => selector.Specialize(row.Id, zero.Id, 9, insensitive, [1, 2]));
        Assert.Throws<ArgumentException>(() => selector.Expression(zero.Id, row.Id));
        Assert.Throws<ArgumentException>(() => selector.Expression(row.Id, zero.Id + "x"));
        Assert.Throws<ArgumentException>(() => OrdinaryCharacterSelector.SOEven(3).Expression(row.Id, zero.Id));
        Assert.Throws<ArgumentException>(() => OrdinaryCharacterSelector.SOEven(2, -1).Expression(row.Id, zero.Id));
        Assert.Throws<ArgumentException>(() => OrdinaryCharacterSelector.SOEven(2, qMod4: 3).Expression(row.Id, zero.Id));
        var old = new SOEvenCharacterCatalog(4).Characters(limit: 1).Items[0];
        Assert.Throws<ArgumentException>(() => selector.Expression(old.Id, zero.Id));
        Assert.Throws<ArgumentOutOfRangeException>(() => selector.Specialize(row.Id, zero.Id, 7, point, [1, 2]));
        Assert.Throws<ArgumentOutOfRangeException>(() => selector.ExpressionPage(row.Id, zero.Id, -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => selector.ExpressionPage(row.Id, zero.Id, limit: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => selector.ExpressionPage(row.Id, zero.Id, int.MaxValue, 1));
        var empty = selector.ExpressionPage(row.Id, zero.Id, 20, 1);
        Assert.Empty(empty.Terms.Items);
        Assert.Null(empty.Terms.NextOffset);
        Assert.Equal(selector.Expression(row.Id, zero.Id).Degree, empty.Degree);
        Assert.Equal((row.Id, zero.Id, 1), (empty.Character.Id, empty.Class.Id, empty.QMod4));
    }

    [Fact]
    public void TheWholeExpansionBudgetAppliesBeforePagingAndFailedPairsLeaveThePreviousCacheIntact()
    {
        var selector = OrdinaryCharacterSelector.SOEven(2, maximumTerms: 1);
        var row = selector.Characters(limit: 64).Items.First(r => r.Orbits is [{ Degree: 1, Sign: 1 }, { Degree: 1, Sign: 1 }]);
        var columns = selector.Classes(limit: 64).Items;
        var miss = columns.First(c => c.Orbits is [{ Degree: 1, Sign: -1 }] && c.Orbits[0].Partition.SequenceEqual(new[] { 1, 1 }));
        var hit = columns.First(c => c.Orbits is [{ Degree: 1, Sign: 1 }, { Degree: 1, Sign: 1 }]);
        var previous = selector.Expression(row.Id, miss.Id);
        var representative = selector.Representative(row.Id, hit.Id, 9,
            new Dictionary<string, Rational> { ["x1"] = new(1, 8), ["x2"] = new(1, 4) }, [1, 2]);
        Assert.Throws<InvalidOperationException>(() => selector.ExpressionPage(row.Id, hit.Id, 100, 1));
        Assert.Throws<InvalidOperationException>(() => selector.Specialize(representative));
        Assert.Same(previous, selector.Expression(row.Id, miss.Id));
        Assert.Throws<ArgumentOutOfRangeException>(() => OrdinaryCharacterSelector.SOEven(1));
        Assert.Throws<ArgumentOutOfRangeException>(() => OrdinaryCharacterSelector.SOEven(2, wittSign: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => OrdinaryCharacterSelector.SOEven(2, qMod4: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => OrdinaryCharacterSelector.SOEven(2, maximumTerms: 0));
    }
}
