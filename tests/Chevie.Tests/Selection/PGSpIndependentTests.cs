using System.Numerics;

namespace Chevie.Tests;

public class PGSpIndependentTests
{
    [Theory]
    [InlineData(1)] [InlineData(3)]
    public void PGL2DegreeFamiliesAndQuotientClassEquationAreExact(int residue)
    {
        var selector = OrdinaryCharacterSelector.PGSp(1, residue);
        var q = LaurentPolynomial.Variable;
        Assert.Equal(q * (q.Pow(2) - 1), selector.GroupOrder);
        var rows = selector.Characters(limit: 100).Items;
        var degrees = rows.GroupBy(r => r.Degree).ToDictionary(g => g.Key,
            g => g.Aggregate(LaurentPolynomial.Zero, (s, r) => s + r.Multiplicity));
        Assert.Equal((LaurentPolynomial)2, degrees[LaurentPolynomial.One]);
        Assert.Equal((LaurentPolynomial)2, degrees[q]);
        Assert.Equal((q - 3) * new Rational(1, 2), degrees[q + 1]);
        Assert.Equal((q - 1) * new Rational(1, 2), degrees[q - 1]);
        Assert.Equal(selector.GroupOrder, rows.Aggregate(LaurentPolynomial.Zero,
            (s, r) => s + r.Multiplicity * r.Degree * r.Degree));
        var columns = selector.Classes(limit: 100).Items;
        Assert.Equal(selector.GroupOrder, columns.Aggregate(LaurentPolynomial.Zero,
            (s, c) => s + c.Multiplicity * c.ClassSize));
        foreach (var branch in new[] { MultiplierSquareClass.Square, MultiplierSquareClass.Nonsquare })
            Assert.Equal(selector.GroupOrder * new Rational(1, 2), columns.Where(c => c.MultiplierSquareClass == branch)
                .Aggregate(LaurentPolynomial.Zero, (s, c) => s + c.Multiplicity * c.ClassSize));
        foreach (var field in residue == 1 ? new[] { 5, 9, 25 } : new[] { 3, 7, 27 })
        {
            Assert.Equal((BigInteger)(field + 2), selector.CharacterCount(field));
            Assert.Equal((BigInteger)(field + 2), selector.ClassCount(field));
        }
        if (residue == 1)
        {
            var involutions = columns.Where(c => c.ScalarOrder == 2).ToArray();
            Assert.Equal(2, involutions.Length);
            Assert.Equal(new[] { new Rational(36), new Rational(45) },
                involutions.Select(c => c.ClassSize.Evaluate(9)).Order().ToArray());
        }
    }

    [Fact]
    public void PGSp4HasTheFullAdjointOrderAndExactDegreeAndClassMass()
    {
        var selector = OrdinaryCharacterSelector.PGSp(2, 3);
        Assert.Equal(new Rational(51840), selector.GroupOrder.Evaluate(3));
        Assert.Equal((BigInteger)25, selector.ClassCount(3)); // U4(2).2, rather than its index-two subgroup.
        Assert.Equal(selector.ClassCount(3), selector.CharacterCount(3));
        var rows = selector.Characters(limit: 1000).Items;
        var columns = selector.Classes(limit: 1000).Items;
        Assert.Equal(selector.GroupOrder, rows.Aggregate(LaurentPolynomial.Zero,
            (s, r) => s + r.Multiplicity * r.Degree * r.Degree));
        Assert.Equal(selector.GroupOrder, columns.Aggregate(LaurentPolynomial.Zero,
            (s, c) => s + c.Multiplicity * c.ClassSize));
    }

    [Fact]
    public void CoupledUnitaryStartsTransportTheCenterSolutionWithoutReducingTheMarks()
    {
        var selector = OrdinaryCharacterSelector.PGSp(1, 1);
        var rows = selector.Characters(limit: 100).Items.Where(r => r.Orbits is [{ Degree: 1, Sign: -1 }]).ToArray();
        var first = rows.Single(r => r.MultiplierSolution == 0);
        var second = rows.Single(r => r.MultiplierSolution == 1);
        var column = selector.Classes(limit: 100).Items.Single(c => c.MultiplierSquareClass == MultiplierSquareClass.Nonsquare &&
            c.ScalarOrder == 1 && c.Orbits is [{ Degree: 1, Sign: -1 }]);
        var marks = new Dictionary<string, Rational> { ["mu"] = new(1, 8), ["x1"] = new(1, 80) };
        var z = Cyclotomic.RootOfUnity(10);
        var expected = -(z + z.Conjugate());
        Assert.Equal((BigInteger)(-1), selector.MultiplierExponent(first.Id, 9, [2]));
        Assert.Equal((BigInteger)(-2), selector.MultiplierExponent(second.Id, 9, [12]));
        Assert.Equal(expected, selector.Specialize(first.Id, column.Id, 9, marks, [2]).Value);
        Assert.Equal(expected, selector.Specialize(second.Id, column.Id, 9, marks, [12]).Value);
        Assert.NotEqual(expected, selector.Specialize(first.Id, column.Id, 9, marks, [12]).Value);
        Assert.Throws<ArgumentException>(() => selector.MultiplierExponent(first.Id, 9, [1]));
        Assert.Throws<ArgumentException>(() => selector.MultiplierExponent(first.Id, 9, [0]));
    }

    [Fact]
    public void NonuniformCorrectionAndTheWholeRationalTupleSurviveProjectiveDescent()
    {
        var selector = OrdinaryCharacterSelector.PGSp(4, 3);
        var row = selector.Characters(limit: 2000).Items.Single(r => r.PositiveSymbol.Rank == 0 &&
            r.NegativeSymbol is { } n && n.Upper.SequenceEqual(new[] { 0, 1, 2, 3 }) &&
            n.Lower.Count == 0 && r.Orbits.Count == 0);
        var column = selector.Classes(limit: 2000).Items.Single(c => c.Lift.SelfDual is [
            { Root: GSpRoot.Plus, Rank: 1, UnipotentLabel: "2(11)" },
            { Root: GSpRoot.Minus, Rank: 3, UnipotentLabel: "42(11,11)" }]);
        Assert.False(column.SelfDualFixed);
        Assert.Equal(1, column.ScalarOrder);
        var term = Assert.Single(selector.Expression(row.Id, column.Id).Terms);
        var q = LaurentPolynomial.Variable;
        Assert.Equal((q - q.Pow(3)) * new Rational(1, 2), term.Coefficient);
        Assert.Equal(-2 * (q - 1), term.Multiplier.Constant);
        var turns = new Dictionary<string, Rational> { ["mu"] = 0, ["rho"] = 0 };
        var snapshot = selector.Representative(row.Id, column.Id, 3, turns, []);
        turns["rho"] = new(1, 2);
        Assert.Equal(Rational.Zero, snapshot.Eigenvalues["rho"]);
        Assert.Equal((Cyclotomic)(-12), OrdinaryCharacterSelector.PGSp(4, 3).Specialize(snapshot).Value);
        Assert.Equal((Cyclotomic)(-12), selector.Specialize(row.Id, column.Id, 3,
            new Dictionary<string, Rational> { ["mu"] = 1, ["rho"] = new(1, 2) }, []).Value);
    }

    [Fact]
    public void ScalarStrataAndZeroValuesRejectIncorrectMarksAndScopes()
    {
        var selector = OrdinaryCharacterSelector.PGSp(1, 1);
        var row = selector.Characters(limit: 100).Items.Single(r => r.Orbits is [{ Degree: 1, Sign: -1 }] &&
            r.MultiplierSolution == 0);
        var columns = selector.Classes(limit: 100).Items.Where(c => c.MultiplierSquareClass == MultiplierSquareClass.Nonsquare &&
            c.Orbits is [{ Degree: 1, Sign: -1 }]).ToArray();
        var free = columns.Single(c => c.ScalarOrder == 1);
        var fixedClass = columns.Single(c => c.ScalarOrder == 2);
        var generic = new Dictionary<string, Rational> { ["mu"] = new(1, 8), ["x1"] = new(1, 80) };
        var invariant = new Dictionary<string, Rational> { ["mu"] = new(1, 8), ["x1"] = new(13, 16) };
        Assert.Throws<ArgumentException>(() => selector.Representative(row.Id, fixedClass.Id, 9, generic, [2]));
        Assert.Throws<ArgumentException>(() => selector.Representative(row.Id, free.Id, 9, invariant, [2]));
        _ = selector.Representative(row.Id, fixedClass.Id, 9, invariant, [2]);
        Assert.Throws<ArgumentException>(() => selector.Representative(row.Id, free.Id, 9,
            new Dictionary<string, Rational> { ["MU"] = new(1, 8), ["x1"] = new(1, 80) }, [2]));
        Assert.Throws<ArgumentException>(() => selector.Expression(free.Id, row.Id));
        Assert.Throws<ArgumentException>(() => selector.Class(free.Id + "x"));
        Assert.Throws<ArgumentException>(() => OrdinaryCharacterSelector.PGSp(1, 3).Expression(row.Id, free.Id));
        Assert.Throws<ArgumentException>(() => selector.Expression(row.Lift.Id, free.Id));
        Assert.Throws<ArgumentOutOfRangeException>(() => selector.ExpressionPage(row.Id, free.Id, -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => selector.ExpressionPage(row.Id, free.Id, limit: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => selector.ExpressionPage(row.Id, free.Id, int.MaxValue, 1));
        var empty = selector.ExpressionPage(row.Id, free.Id, 30, 1);
        Assert.Empty(empty.Terms.Items); Assert.Null(empty.Terms.NextOffset);
        Assert.Equal((row.Id, free.Id, 1), (empty.Character.Id, empty.Class.Id, empty.QMod4));
        var rankFour = OrdinaryCharacterSelector.PGSp(4, 3);
        var nonuniform = rankFour.Characters(limit: 2000).Items.Single(r => r.PositiveSymbol.Rank == 0 &&
            r.NegativeSymbol is { } n && n.Upper.SequenceEqual(new[] { 0, 1, 2, 3 }) && n.Lower.Count == 0 && r.Orbits.Count == 0);
        var outer = rankFour.Classes(limit: 2000).Items.Single(c =>
            c.Lift.SelfDual is [{ Root: GSpRoot.Exchanged, Rank: 2, UnipotentLabel: "22(11)" }]);
        Assert.Empty(rankFour.Expression(nonuniform.Id, outer.Id).Terms);
        Assert.Equal(Cyclotomic.Zero, rankFour.Specialize(nonuniform.Id, outer.Id, 3,
            new Dictionary<string, Rational> { ["mu"] = new(1, 2), ["rho"] = new(1, 4) }, []).Value);
        Assert.Throws<ArgumentException>(() => rankFour.Specialize(nonuniform.Id, outer.Id, 3,
            new Dictionary<string, Rational> { ["mu"] = 0, ["rho"] = new(1, 4) }, []));
    }

    [Fact]
    public void LargeFieldsAndLazyCatalogPrefixesStaySeparateFromCyclotomicStorage()
    {
        var selector = OrdinaryCharacterSelector.PGSp(1, 1);
        var q = BigInteger.Pow(3, 100);
        Assert.Equal(q + 2, selector.ClassCount(q));
        var row = selector.Characters(limit: 100).Items.Single(r => r.Orbits is [{ Degree: 1, Sign: -1 }] &&
            r.MultiplierSolution == 0);
        var column = selector.Classes(limit: 100).Items.Single(c =>
            c.Lift.SelfDual is [{ Root: GSpRoot.Plus, UnipotentLabel: "11" }]);
        var point = selector.Representative(row.Id, column.Id, q,
            new Dictionary<string, Rational> { ["mu"] = new(1, 2), ["rho"] = new(1, 4) }, [2]);
        var value = OrdinaryCharacterSelector.PGSp(1, 1).Specialize(point);
        Assert.Equal(q - 1, value.Degree);
        Assert.Equal((Cyclotomic)new Rational(q - 1), value.Value);
        Assert.Throws<ArgumentException>(() => OrdinaryCharacterSelector.PGSp(1, 3).Specialize(point));
        Assert.Throws<ArgumentException>(() => OrdinaryCharacterSelector.PGSp(2, 1).Specialize(point));
        var high = OrdinaryCharacterSelector.PGSp(20, 1);
        var first = high.Classes(limit: 1);
        Assert.Equal(1, first.NextOffset);
        Assert.Same(first.Items[0], high.Class(first.Items[0].Id));
        Assert.Equal(first.Items[0].Id, OrdinaryCharacterSelector.PGSp(20, 1).Classes(limit: 1).Items[0].Id);
    }

    [Fact]
    public void CompleteBudgetIsIndependentOfTermPagesAndFailedPreparationsKeepTheCache()
    {
        var selector = OrdinaryCharacterSelector.PGSp(1, 1);
        var row = selector.Characters(limit: 100).Items.Single(r => r.Orbits is [{ Degree: 1, Sign: -1 }] &&
            r.MultiplierSolution == 0);
        var classes = selector.Classes(limit: 100).Items;
        var hit = classes.First(c => c.MultiplierSquareClass == MultiplierSquareClass.Nonsquare &&
            c.ScalarOrder == 1 && c.Orbits is [{ Degree: 1, Sign: -1 }]);
        var miss = classes.First(c => c.MultiplierSquareClass == MultiplierSquareClass.Square &&
            c.ScalarOrder == 1 && c.Orbits is [{ Degree: 1, Sign: 1 }]);
        var previous = selector.Expression(row.Id, miss.Id, maximumTerms: 1);
        Assert.Throws<InvalidOperationException>(() => selector.ExpressionPage(row.Id, hit.Id, 100, 1, maximumTerms: 1));
        Assert.Same(previous, selector.Expression(row.Id, miss.Id, maximumTerms: 1));
        var full = selector.Expression(row.Id, hit.Id);
        Assert.Throws<InvalidOperationException>(() => selector.Expression(row.Id, hit.Id, maximumTerms: 1));
        Assert.Same(full, selector.Expression(row.Id, hit.Id));
        Assert.Throws<ArgumentOutOfRangeException>(() => selector.Expression(row.Id, hit.Id, maximumTerms: 0));
    }
}
