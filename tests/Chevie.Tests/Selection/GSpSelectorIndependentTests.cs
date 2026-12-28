using System.Numerics;

namespace Chevie.Tests;

public class GSpSelectorIndependentTests
{
    private static GSpClassFamily Find(GSpCharacterCatalog selector, Func<GSpClassFamily, bool> predicate)
    {
        var offset = 0;
        while (true)
        {
            var page = selector.Classes(offset, 16);
            var found = page.Items.FirstOrDefault(predicate);
            if (found != null) return found;
            if (page.NextOffset is not int next) throw new InvalidDataException("Missing class profile.");
            offset = next;
        }
    }

    [Fact]
    public void NonprimeNonsquareExtensionsKeepTheirOrderedPhasesAndImmutableMarks()
    {
        var selector = OrdinaryCharacterSelector.GSp(2, 1);
        var row = selector.Characters(limit: 100).Items.Single(r => r.NegativeSymbol?.Rank == 2 && r.NegativeIsDegenerate);
        var column = Find(selector, c => c.Class.SelfDual is [{ Root: GSpRoot.Exchanged, UnipotentLabel: "11" }] &&
            c.Orbits.Count == 0);
        var turns = new Dictionary<string, Rational> { ["mu"] = new(1, 8), ["rho"] = new(1, 16) };
        BigInteger[] digits = [0];
        var point = selector.Representative(row.Id, column.Id, 9, turns, digits);
        turns["mu"] = 0;
        digits[0] = 4;
        Assert.Equal(new Rational(1, 8), point.Eigenvalues["mu"]);
        Assert.Equal(BigInteger.Zero, point.Exponents[0]);
        var reopened = OrdinaryCharacterSelector.GSp(2, 1);
        Assert.Equal((Cyclotomic)(-82), reopened.Specialize(point).Value);
        Assert.Throws<ArgumentException>(() => OrdinaryCharacterSelector.GSp(2, 3).Specialize(point));
        Assert.Throws<ArgumentException>(() => OrdinaryCharacterSelector.GSp(1, 1).Specialize(point));
        Assert.Equal((Cyclotomic)82, selector.Specialize(row.Id, column.Id, 9, point.Eigenvalues, [4]).Value);
        Assert.Equal(new[] { "mu", "rho" }, column.Inputs.Select(i => i.Name));
        var expression = selector.Expression(row.Id, column.Id);
        Assert.Equal(4, expression.Terms.Count);
        Assert.Equal((BigInteger)738, selector.Specialize(point).Degree);
        var wrongRoot = point.Eigenvalues.ToDictionary(p => p.Key, p => p.Value);
        wrongRoot["rho"] = new(1, 15);
        Assert.Throws<ArgumentException>(() => selector.Representative(row.Id, column.Id, 9, wrongRoot, [0]));
    }

    [Fact]
    public void GL2EllipticFormulaAndCoupledGeneratorRelationPassThroughSelectedIds()
    {
        var selector = OrdinaryCharacterSelector.GSp(1, 1);
        var row = selector.Characters().Items.Single(r => r.Orbits is [{ Degree: 1, Sign: -1 }] && r.NegativeSymbol == null);
        var column = Find(selector, c => c.MultiplierSquareClass == MultiplierSquareClass.Nonsquare &&
            c.Orbits is [{ Degree: 1, Sign: -1 }] && c.Class.SelfDual.Count == 0);
        var turns = new Dictionary<string, Rational> { ["mu"] = new(1, 8), ["x1"] = new(1, 80) };
        var z = Cyclotomic.RootOfUnity(80);
        var expected = -(z.Pow(21) + z.Pow(29));
        Assert.Equal(expected, selector.Specialize(row.Id, column.Id, 9, turns, [1, 2]).Value);
        Assert.Equal(expected, selector.Specialize(row.Id, column.Id, 9, turns, [11, 1]).Value);
        Assert.Throws<ArgumentException>(() => selector.Representative(row.Id, column.Id, 9, turns, [5, 2]));
        var wrongNorm = new Dictionary<string, Rational> { ["mu"] = new(1, 8), ["x1"] = new(1, 8) };
        Assert.Throws<ArgumentException>(() => selector.Representative(row.Id, column.Id, 9, wrongNorm, [1, 2]));
    }

    [Fact]
    public void LargeExtensionPointReplaysWithoutAFieldSizeOrConductorConflation()
    {
        var selector = OrdinaryCharacterSelector.GSp(1, 1);
        var row = selector.Characters().Items.Single(r => r.Orbits is [{ Degree: 1, Sign: -1 }] && r.NegativeSymbol == null);
        var column = Find(selector, c => c.Class.SelfDual is [{ Root: GSpRoot.Plus, UnipotentLabel: "11" }]);
        var q = BigInteger.Pow(3, 100);
        var point = selector.Representative(row.Id, column.Id, q,
            new Dictionary<string, Rational> { ["mu"] = new(1, 2), ["rho"] = new(1, 4) }, [1, 2]);
        var value = OrdinaryCharacterSelector.GSp(1, 1).Specialize(point);
        Assert.Equal(q - 1, value.Degree);
        Assert.Equal((Cyclotomic)new Rational(q - 1) * Cyclotomic.RootOfUnity(4), value.Value);
    }

    [Fact]
    public void NonuniformNegativePairRemainsNonzeroOnTheMarkedMixedFixedSpaces()
    {
        var selector = OrdinaryCharacterSelector.GSp(4, 3);
        var row = selector.Characters(limit: 1000).Items.Single(r => r.PositiveSymbol.Rank == 0 &&
            r.NegativeSymbol is { } n && n.Upper.SequenceEqual(new[] { 0, 1, 2, 3 }) &&
            n.Lower.Count == 0 && r.Orbits.Count == 0);
        var column = Find(selector, c => c.Class.SelfDual is [
            { Root: GSpRoot.Plus, Rank: 1, UnipotentLabel: "2(11)" },
            { Root: GSpRoot.Minus, Rank: 3, UnipotentLabel: "42(11,11)" }] && c.Orbits.Count == 0);
        var term = Assert.Single(selector.ExpressionPage(row.Id, column.Id, limit: 1).Terms.Items);
        var q = LaurentPolynomial.Variable;
        Assert.Equal((q - q.Pow(3)) * new Rational(1, 2), term.Coefficient);
        Assert.Equal((Cyclotomic)(-12), selector.Specialize(row.Id, column.Id, 3,
            new Dictionary<string, Rational> { ["mu"] = 0, ["rho"] = 0 }, [0]).Value);
        Assert.Equal(2, row.TwistStabilizer);
    }

    [Fact]
    public void PagesAreLazyAndReplayableWithoutBuildingHighRankValues()
    {
        var selector = OrdinaryCharacterSelector.GSp(20, 1);
        var first = selector.Classes(limit: 1);
        Assert.Equal(1, first.NextOffset);
        Assert.Same(first.Items[0], selector.Class(first.Items[0].Id));
        var second = selector.Classes(1, 1);
        Assert.Equal(2, second.NextOffset);
        Assert.NotEqual(first.Items[0].Id, second.Items[0].Id);
        Assert.Equal(first.Items[0].Id, selector.Classes(limit: 1).Items[0].Id);
        Assert.Equal(first.Items[0].Id, OrdinaryCharacterSelector.GSp(20, 1).Class(first.Items[0].Id).Id);
    }

    [Fact]
    public void VanishingStillChecksNamesBranchesAndBothInputScopes()
    {
        var selector = OrdinaryCharacterSelector.GSp(1, 1);
        var row = selector.Characters().Items.First(r => r.TwistStabilizer == 2);
        var column = Find(selector, c => c.MultiplierSquareClass == MultiplierSquareClass.Nonsquare &&
            c.Orbits is [{ Degree: 1, Sign: -1 }]);
        var turns = new Dictionary<string, Rational> { ["mu"] = new(1, 8), ["x1"] = new(1, 80) };
        Assert.Empty(selector.Expression(row.Id, column.Id).Terms);
        Assert.Equal(Cyclotomic.Zero, selector.Specialize(row.Id, column.Id, 9, turns, [0]).Value);
        Assert.Throws<ArgumentException>(() => selector.Representative(row.Id, column.Id, 9,
            new Dictionary<string, Rational> { ["mu"] = 0, ["x1"] = new(1, 80) }, [0]));
        Assert.Throws<ArgumentException>(() => selector.Representative(row.Id, column.Id, 9,
            new Dictionary<string, Rational> { ["MU"] = new(1, 8), ["x1"] = new(1, 80) }, [0]));
        Assert.Throws<ArgumentException>(() => selector.Representative(row.Id, column.Id, 9, turns, [0, 1]));
        Assert.Throws<ArgumentException>(() => selector.Expression(column.Id, row.Id));
        Assert.Throws<ArgumentException>(() => selector.Class(column.Id + "x"));
        Assert.Throws<ArgumentException>(() => OrdinaryCharacterSelector.GSp(1, 3).Expression(row.Id, column.Id));
        Assert.Throws<ArgumentException>(() => OrdinaryCharacterSelector.GSp(2, 1).Class(column.Id));
        Assert.ThrowsAny<ArgumentException>(() => selector.Specialize(row.Id, column.Id, 7, turns, [0]));
        Assert.Throws<ArgumentOutOfRangeException>(() => selector.Multiplicity(column.Id, 7));
        Assert.Throws<ArgumentOutOfRangeException>(() => selector.ClassCount(7));
        Assert.Throws<ArgumentOutOfRangeException>(() => selector.ExpressionPage(row.Id, column.Id, -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => selector.ExpressionPage(row.Id, column.Id, limit: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => selector.ExpressionPage(row.Id, column.Id, int.MaxValue, 1));
        var empty = selector.ExpressionPage(row.Id, column.Id, 7, 1);
        Assert.Empty(empty.Terms.Items);
        Assert.Null(empty.Terms.NextOffset);
        Assert.Equal((row.Id, column.Id, 1), (empty.Character.Id, empty.Class.Id, empty.QMod4));
    }

    [Fact]
    public void BudgetCoversTheWholeSumAndRejectedPairsPreserveThePreviousExpression()
    {
        var selector = OrdinaryCharacterSelector.GSp(1, 1);
        var row = selector.Characters().Items.Single(r => r.Orbits is [{ Degree: 1, Sign: -1 }] && r.NegativeSymbol == null);
        var hit = Find(selector, c => c.MultiplierSquareClass == MultiplierSquareClass.Nonsquare &&
            c.Orbits is [{ Degree: 1, Sign: -1 }] && c.Class.SelfDual.Count == 0);
        var miss = Find(selector, c => c.MultiplierSquareClass == MultiplierSquareClass.Square &&
            c.Orbits is [{ Degree: 1, Sign: 1 }] && c.Class.SelfDual.Count == 0);
        var previous = selector.Expression(row.Id, miss.Id, maximumTerms: 1);
        var point = selector.Representative(row.Id, hit.Id, 9,
            new Dictionary<string, Rational> { ["mu"] = new(1, 8), ["x1"] = new(1, 80) }, [1, 2]);
        Assert.Throws<InvalidOperationException>(() => selector.ExpressionPage(row.Id, hit.Id, 100, 1, maximumTerms: 1));
        Assert.Throws<InvalidOperationException>(() => selector.Specialize(point, maximumTerms: 1));
        Assert.Same(previous, selector.Expression(row.Id, miss.Id, maximumTerms: 1));
        var full = selector.Expression(row.Id, hit.Id);
        Assert.Throws<InvalidOperationException>(() => selector.Expression(row.Id, hit.Id, maximumTerms: 1));
        Assert.Same(full, selector.Expression(row.Id, hit.Id));
        Assert.Throws<ArgumentOutOfRangeException>(() => selector.Expression(row.Id, hit.Id, maximumTerms: 0));
    }
}
