using System.Numerics;

namespace Chevie.Tests;

public class PSpIndependentTests
{
    [Theory]
    [InlineData(3, new[] { 1, 1, 1, 3 }, new[] { 1, 3, 4, 4 })]
    [InlineData(5, new[] { 1, 3, 3, 4, 5 }, new[] { 1, 12, 12, 15, 20 })]
    [InlineData(7, new[] { 1, 3, 3, 6, 7, 8 }, new[] { 1, 21, 24, 24, 42, 56 })]
    [InlineData(9, new[] { 1, 5, 5, 8, 8, 9, 10 }, new[] { 1, 40, 40, 45, 72, 72, 90 })]
    public void RankOneMatchesTheKnownFiniteSimpleAndSmallGroupTables(int q, int[] degrees, int[] sizes)
    {
        // PSp2(3)=A4, PSp2(5)=A5, PSp2(7)=PSL2(7), PSp2(9)=A6.
        var selector = OrdinaryCharacterSelector.PSp(1, q % 4);
        var rows = selector.Characters(limit: 100).Items;
        var columns = selector.Classes(limit: 100).Items;
        var actualDegrees = rows.SelectMany(r => Enumerable.Repeat((int)r.Degree.Evaluate(q).Numerator,
            (int)selector.Multiplicity(r.Id, q))).Order().ToArray();
        var actualSizes = columns.SelectMany(c => Enumerable.Repeat((int)c.ClassSize.Evaluate(q).Numerator,
            (int)selector.Multiplicity(c.Id, q))).Order().ToArray();
        Assert.Equal(degrees, actualDegrees);
        Assert.Equal(sizes, actualSizes);
        var order = q * (q * q - 1) / 2;
        Assert.Equal((BigInteger)order, selector.GroupOrder.Evaluate(q).Numerator);
        Assert.Equal(order, actualDegrees.Sum(d => d * d));
        Assert.Equal(order, actualSizes.Sum());
        Assert.Equal((q + 5) / 2, selector.CharacterCount(q));
        Assert.Equal(selector.CharacterCount(q), selector.ClassCount(q));
        Assert.Equal(q + 2, OrdinaryCharacterSelector.PGSp(1, q % 4).ClassCount(q));
    }

    [Theory]
    [InlineData(3)]
    [InlineData(5)]
    [InlineData(9)]
    public void OrderedExceptionalRowsDistinguishTheTwoRationalUnipotentClasses(int q)
    {
        var selector = OrdinaryCharacterSelector.PSp(1, q % 4);
        var rows = selector.Characters(limit: 100).Items.Where(r => r.Orbits.Count == 0 &&
            r.PositiveSymbol.Rank == 0 && r.NegativeSymbol != null && r.Degree.Evaluate(q) == (q % 4 == 1 ? q + 1 : q - 1) / 2).ToArray();
        Assert.Equal(2, rows.Length);
        Assert.Equal(rows[0].NegativeSymbol!.Upper, rows[1].NegativeSymbol!.Lower);
        Assert.Equal(rows[0].NegativeSymbol!.Lower, rows[1].NegativeSymbol!.Upper);
        var columns = selector.Classes(limit: 100).Items.Where(c =>
            c.Lift.SelfDual is [{ Root: 1, Rank: 1 }] && c.Lift.SelfDual[0].Partition[0] == 2).ToArray();
        Assert.Equal(2, columns.Length);
        Assert.All(columns, c => Assert.Single(c.Representatives));
        var first = selector.Specialize(rows[0].Id, columns[0].Id, q, new Dictionary<string, Rational>(), []).Value;
        var second = selector.Specialize(rows[1].Id, columns[0].Id, q, new Dictionary<string, Rational>(), []).Value;
        Assert.NotEqual(first, second);
        Assert.Equal(first, selector.Specialize(rows[1].Id, columns[1].Id, q, new Dictionary<string, Rational>(), []).Value);
        Assert.Equal(second, selector.Specialize(rows[0].Id, columns[1].Id, q, new Dictionary<string, Rational>(), []).Value);
        if (q == 9)
        {
            Assert.Equal(new Cyclotomic[] { -1, 2 }, new[] { first.Constant, second.Constant }.OrderBy(x => x.ToString()));
            Assert.Equal(Cyclotomic.Zero, first.RadicalCoefficient);
            Assert.Equal(Cyclotomic.Zero, second.RadicalCoefficient);
        }
        else
        {
            var real = new Rational(q == 3 ? -1 : 1, 2);
            Assert.Equal((Cyclotomic)real, first.Constant);
            Assert.Equal((Cyclotomic)real, second.Constant);
            Assert.Equal((long)q, first.Radicand);
            Assert.Equal((long)q, second.Radicand);
            var halfRoot = q == 3 ? Cyclotomic.RootOfUnity(4) * new Rational(1, 2) : (Cyclotomic)new Rational(1, 2);
            Assert.Contains(first.RadicalCoefficient, new[] { halfRoot, -halfRoot });
            Assert.Equal(-first.RadicalCoefficient, second.RadicalCoefficient);
        }
        Assert.All(rows, r => Assert.Contains(selector.Expression(r.Id, columns[0].Id).Terms, t => !t.GaussCoefficient.IsZero));
    }

    [Fact]
    public void MixedFixedLabelsRetainIndividualSpMarksBeforeScalarNegation()
    {
        var psp = OrdinaryCharacterSelector.PSp(2, 1);
        var columns = psp.Classes(limit: 1000).Items;
        var labels = columns.Where(c => c.Lift.SelfDual.Count == 2 &&
            c.Lift.SelfDual.All(b => b.Rank == 1 && b.Partition[0] == 2)).ToArray();
        Assert.Equal(3, labels.Length); // Two unordered equal pairs and one unequal pair.
        Assert.Equal(2, labels.Count(c => c.SelfDualFixed));
        Assert.Single(labels, c => !c.SelfDualFixed);
        Assert.All(labels, c => Assert.Single(c.Representatives));
        var gsp = OrdinaryCharacterSelector.PGSp(2, 1).Classes(limit: 1000).Items
            .Where(c => c.MultiplierSquareClass == MultiplierSquareClass.Square &&
                c.Lift.SelfDual.Count == 2 && c.Lift.SelfDual.All(b => b.Rank == 1 && b.Partition[0] == 2)).ToArray();
        Assert.Equal(2, gsp.Length); // A common nonsquare similitude fuses the two equal pairs.
        Assert.All(gsp, c => Assert.Equal(2, c.Representatives.Count));
    }

    [Theory]
    [InlineData(1)]
    [InlineData(3)]
    public void NonuniformNegativeSymbolRetainsTheExactMixedFixedSpaceContribution(int residue)
    {
        var selector = OrdinaryCharacterSelector.PSp(4, residue);
        var row = selector.Characters(limit: 2000).Items.First(r => r.PositiveSymbol.Rank == 0 &&
            r.NegativeSymbol is { } n && n.Upper.SequenceEqual(new[] { 0, 1, 2, 3 }) &&
            n.Lower.Count == 0 && r.Orbits.Count == 0);
        var column = selector.Classes(limit: 1000).Items.Single(c => c.Lift.SelfDual is [
            { Root: 1, Rank: 1, UnipotentLabel: "2(11)" },
            { Root: -1, Rank: 3, UnipotentLabel: "42(11,11)" }]);
        var expression = selector.Expression(row.Id, column.Id);
        Assert.False(expression.Native.Orthogonal!.NegativeSymbol.IsUniform);
        var term = Assert.Single(expression.Terms);
        var q = LaurentPolynomial.Variable;
        Assert.Equal((residue == 1 ? 1 : -1) * (q.Pow(3) - q) * new Rational(1, 4), term.RationalPart);
        Assert.Equal(LaurentPolynomial.Zero, term.GaussCoefficient);
        Assert.Equal((Cyclotomic)(residue == 1 ? 30 : -6), selector.Specialize(row.Id, column.Id,
            residue == 1 ? 5 : 3, new Dictionary<string, Rational>(), []).Value.Constant);
    }

    [Fact]
    public void PositiveNonuniformResidualUsesTheFullExistingUnipotentValue()
    {
        var selector = OrdinaryCharacterSelector.PSp(2, 3);
        var row = selector.Characters(limit: 1000).Items.Single(r => r.Orbits.Count == 0 &&
            r.NegativeSymbol == null && r.PositiveSymbol.Upper.SequenceEqual(new[] { 0, 1, 2 }) &&
            r.PositiveSymbol.Lower.Count == 0);
        var column = selector.Classes(limit: 1000).Items.Single(c => c.Lift.SelfDual is [
            { Root: 1, Rank: 1, UnipotentLabel: "2(11)" },
            { Root: -1, Rank: 1, UnipotentLabel: "2(2)" }]);
        var expression = selector.Expression(row.Id, column.Id);
        Assert.False(expression.Native.Levi!.ResidualCharacter!.IsUniform);
        var unipotent = UnipotentValues.SpOnClass(column.Lift);
        var index = unipotent.RowNames.ToList().IndexOf("(0,1,2|)");
        Assert.True(index >= 0);
        var value = selector.Specialize(row.Id, column.Id, 3, new Dictionary<string, Rational>(), []).Value;
        Assert.Equal((Cyclotomic)unipotent[index].Evaluate(3), value.Constant);
        Assert.Equal(Cyclotomic.Zero, value.RadicalCoefficient);
    }

    [Fact]
    public void ZeroValuesStillValidateNamesParityFullOrbitsAndScalarStrata()
    {
        var selector = OrdinaryCharacterSelector.PSp(1, 1);
        var row = selector.Characters(limit: 100).Items.First(r => r.Orbits is [{ Sign: -1 }]);
        var columns = selector.Classes(limit: 100).Items.Where(c => c.Orbits is [{ Sign: 1 }]).ToArray();
        var free = columns.Single(c => c.ScalarOrder == 1);
        var fixedClass = columns.Single(c => c.ScalarOrder == 2);
        var names = new Dictionary<string, Rational> { ["x1"] = new(1, 8) };
        var expression = selector.Expression(row.Id, free.Id);
        Assert.Empty(expression.Terms);
        Assert.Equal(Cyclotomic.Zero, selector.Specialize(row.Id, free.Id, 9, names, [2]).Value.Constant);
        Assert.Throws<ArgumentException>(() => selector.Specialize(row.Id, free.Id, 9, names, [1]));
        Assert.Throws<ArgumentException>(() => selector.Specialize(row.Id, free.Id, 9,
            new Dictionary<string, Rational> { ["X1"] = new(1, 8) }, [2]));
        Assert.Throws<ArgumentException>(() => selector.Specialize(row.Id, free.Id, 9,
            new Dictionary<string, Rational> { ["x1"] = new(1, 2) }, [2]));
        Assert.Throws<ArgumentException>(() => selector.Specialize(row.Id, free.Id, 9,
            new Dictionary<string, Rational> { ["x1"] = new(1, 4) }, [2]));
        Assert.Throws<ArgumentException>(() => selector.Specialize(row.Id, fixedClass.Id, 9, names, [2]));
        var digits = new BigInteger[] { 2 };
        var point = selector.Representative(row.Id, free.Id, 9, names, digits);
        names["x1"] = new(1, 4); digits[0] = 1;
        Assert.Equal(new Rational(1, 8), point.Eigenvalues["x1"]);
        Assert.Equal((BigInteger)2, point.Exponents[0]);
        Assert.Equal(Cyclotomic.Zero, selector.Specialize(point).Value.Constant);
        selector.ValidateParameters(row.Id, 9, [2]);
        Assert.Throws<ArgumentException>(() => selector.ValidateParameters(row.Id, 9, [0]));
    }

    [Fact]
    public void ImmutableReplayRetainsScopeAndCountsAndValuesAdmitLargeExtensionFields()
    {
        var q = BigInteger.Pow(3, 100);
        var selector = OrdinaryCharacterSelector.PSp(1, 1);
        Assert.Equal((q + 5) / 2, selector.ClassCount(q));
        Assert.Equal(selector.ClassCount(q), selector.CharacterCount(q));
        var row = selector.Characters(limit: 100).Items.Single(r => r.Orbits.Count == 0 &&
            r.NegativeSymbol == null && r.Degree.Evaluate(q) == new Rational(q));
        var identity = selector.Classes(limit: 100).Items.Single(c =>
            c.Lift.SelfDual is [{ Root: 1 }] && c.Lift.SelfDual[0].Partition[0] == 1);
        var point = selector.Representative(row.Id, identity.Id, q, new Dictionary<string, Rational>(), []);
        var value = OrdinaryCharacterSelector.PSp(1, 1).Specialize(point);
        Assert.Equal(q, value.Degree);
        Assert.Equal((Cyclotomic)new Rational(q), value.Value.Constant);
        Assert.Equal(Cyclotomic.Zero, value.Value.RadicalCoefficient);
        Assert.Throws<ArgumentException>(() => OrdinaryCharacterSelector.PSp(1, 3).Specialize(point));
        Assert.Throws<ArgumentException>(() => OrdinaryCharacterSelector.PSp(2, 1).Specialize(point));
        Assert.Equal(1, OrdinaryCharacterSelector.PSp(20, 1).Classes(limit: 1).NextOffset);
        Assert.Equal(1, OrdinaryCharacterSelector.PSp(20, 1).Characters(limit: 1).NextOffset);
        Assert.Throws<ArgumentException>(() => selector.Character(row.Id + "x"));
        Assert.Throws<ArgumentException>(() => selector.Class(OrdinaryCharacterSelector.PGSp(1, 1).Classes(limit: 1).Items[0].Id));
    }

    [Fact]
    public void CharacterAndClassMassesAgreeAtSmallOddPrimePowersInRankTwo()
    {
        foreach (var q in new[] { 3, 5, 9 })
        {
            var selector = OrdinaryCharacterSelector.PSp(2, q % 4);
            var order = selector.GroupOrder.Evaluate(q);
            var degreeMass = selector.Characters(limit: 1000).Items.Aggregate(Rational.Zero,
                (sum, row) => sum + new Rational(selector.Multiplicity(row.Id, q)) * row.Degree.Evaluate(q).Pow(2));
            var classMass = selector.Classes(limit: 1000).Items.Aggregate(Rational.Zero,
                (sum, c) => sum + new Rational(selector.Multiplicity(c.Id, q)) * c.ClassSize.Evaluate(q));
            Assert.Equal(order, degreeMass);
            Assert.Equal(order, classMass);
            Assert.Equal(selector.ClassCount(q), selector.CharacterCount(q));
        }
    }
}
