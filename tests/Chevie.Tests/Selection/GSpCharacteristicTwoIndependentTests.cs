using System.Numerics;

namespace Chevie.Tests;

public class GSpCharacteristicTwoIndependentTests
{
    [Theory]
    [InlineData(1, 2)]
    [InlineData(1, 4)]
    [InlineData(1, 8)]
    [InlineData(2, 2)]
    [InlineData(2, 4)]
    public void DirectProductClassMassAndDegreeSquaresAgree(int rank, int q)
    {
        var gsp = OrdinaryCharacterSelector.GSpCharacteristicTwo(rank);
        var sp = OrdinaryCharacterSelector.SpCharacteristicTwo(rank);
        Assert.Equal((q - 1) * sp.CharacterCount(q), gsp.CharacterCount(q));
        Assert.Equal(gsp.CharacterCount(q), gsp.ClassCount(q));
        var rows = gsp.Characters(limit: 1000).Items;
        var columns = gsp.Classes(limit: 1000).Items;
        Assert.Equal(gsp.GroupOrder.Evaluate(q), rows.Aggregate(Rational.Zero, (s, r) =>
            s + new Rational(gsp.Multiplicity(r.Id, q)) * r.Degree.Evaluate(q).Pow(2)));
        Assert.Equal(gsp.GroupOrder.Evaluate(q), columns.Aggregate(Rational.Zero, (s, c) =>
            s + new Rational(gsp.Multiplicity(c.Id, q)) * c.ClassSize.Evaluate(q)));
        if (rank == 1) Assert.Equal((BigInteger)(q * q - 1), gsp.ClassCount(q)); // GSp(2,q)=GL(2,q), even q.
        foreach (var (a, b) in columns.Zip(sp.Classes(limit: 1000).Items))
            Assert.Equal(a.ClassSize, b.ClassSize);
    }

    [Fact]
    public void AScalarTimesMixedNonuniformClassUsesTheUniqueRootAndIndependentMultiplierCharacter()
    {
        var selector = OrdinaryCharacterSelector.GSpCharacteristicTwo(3);
        var row = selector.Characters(limit: 1000).Items.Single(r => r.PositiveSymbol.Upper.SequenceEqual(new[] { 0, 1, 2 }) &&
            r.PositiveSymbol.Lower.Count == 0 && r.Orbits is [{ Degree: 1, Sign: -1 }]);
        var columns = selector.Classes(limit: 1000).Items.Where(c => c.Class.SelfDual?.Rank == 2 &&
            c.Orbits is [{ Degree: 1, Sign: -1 }]).ToArray();
        var a = columns.Single(c => c.Class.SelfDual!.UnipotentLabel == "4(11)");
        var b = columns.Single(c => c.Class.SelfDual!.UnipotentLabel == "4(2)");
        // q=4: mu=zeta3, unique sqrt(mu)=zeta3^2, and normalized eigenvalue=zeta5.
        var values = new Dictionary<string, Rational> { ["mu"] = new(1, 3), ["x1"] = new Rational(1, 5) + new Rational(2, 3) };
        var z = Cyclotomic.RootOfUnity(5);
        var omega = Cyclotomic.RootOfUnity(3);
        var first = selector.Specialize(row.Id, a.Id, 4, values, [1, 1]);
        var second = selector.Specialize(row.Id, b.Id, 4, values, [1, 1]);
        Assert.Equal(omega * (1 - 2 * (z + z.Conjugate())), first.Value);
        Assert.Equal(2 * omega, first.Value + second.Value);
        Assert.Equal(new Rational(1, 5), a.Class.NormalizeEigenvalues(4, values)["x1"]);
        // Scalar multiplication by zeta3 changes mu by zeta3^2, giving omega(z^2).
        var shifted = new Dictionary<string, Rational>
        {
            ["mu"] = values["mu"] + new Rational(2, 3),
            ["x1"] = values["x1"] + new Rational(1, 3)
        };
        Assert.Equal(omega.Pow(2) * first.Value, selector.Specialize(row.Id, a.Id, 4, shifted, [1, 1]).Value);
    }

    [Fact]
    public void EvenSquareRootDoesNotCreateASpuriousOrderTwoPhaseAndLargeFieldsRemainExact()
    {
        var selector = OrdinaryCharacterSelector.GSpCharacteristicTwo(1);
        var row = selector.Characters(limit: 100).Items.Single(r => r.Orbits.Count == 0 && r.Degree == LaurentPolynomial.One);
        var column = selector.Classes(limit: 100).Items.Single(c => c.Class.SelfDual?.Partition.SequenceEqual(new[] { 1, 1 }) == true);
        var q = BigInteger.Pow(2, 100); // q=1 mod 3; c=mu*q/2=2/3, rather than mu/2=1/6.
        var marks = new Dictionary<string, Rational> { ["mu"] = new(1, 3) };
        var value = selector.Specialize(row.Id, column.Id, q, marks, [1]);
        Assert.Equal(Cyclotomic.RootOfUnity(3), value.Value);
        Assert.Equal(BigInteger.One, value.Degree);
        Assert.IsType<CharacterArgument.EvenSquareRoot>(column.Class.SquareRoot);
    }

    [Fact]
    public void SuppliedUnitAndRenamedMultiplierChartsGiveTheSameNormalizedCharacter()
    {
        var selector = OrdinaryCharacterSelector.GSpCharacteristicTwo(1);
        var row = selector.Characters(limit: 100).Items.Single(r => r.Orbits is [{ Sign: 1 }]);
        var renamed = new GSpCharacteristicTwoClassCatalog(2, new GSpMultiplier("x1")).ClassInfo([new(1, 1, 1)]);
        var unit = new GSpCharacteristicTwoClassCatalog(2, GSpMultiplier.One).ClassInfo([new(1, 1, 1)]);
        Assert.Equal(new[] { "x1", "x2" }, renamed.Inputs.Select(i => i.Name));
        Assert.Equal(new[] { "x1" }, unit.Inputs.Select(i => i.Name));
        var shifted = selector.Expression(row.Id, renamed).Specialize(4,
            new Dictionary<string, Rational> { ["x1"] = new(1, 3), ["x2"] = Rational.Zero }, [1, 2]);
        var normalized = selector.Expression(row.Id, unit).Specialize(4,
            new Dictionary<string, Rational> { ["x1"] = new(1, 3) }, [1, 2]);
        Assert.Equal((Cyclotomic)(-1), normalized.Value);
        Assert.Equal(Cyclotomic.RootOfUnity(3).Pow(2) * normalized.Value, shifted.Value);
    }

    [Fact]
    public void ZeroTermsStillCheckBothMarkedDomainsAndReplayOwnsItsInputs()
    {
        var selector = OrdinaryCharacterSelector.GSpCharacteristicTwo(1);
        var row = selector.Characters(limit: 100).Items.Single(r => r.Orbits is [{ Sign: -1 }]);
        var column = selector.Classes(limit: 100).Items.Single(c => c.Orbits is [{ Sign: 1 }]);
        var expression = selector.Expression(row.Id, column.Id);
        Assert.Empty(expression.Terms);
        var values = new Dictionary<string, Rational> { ["mu"] = new(1, 3), ["x1"] = new(1, 3) };
        var digits = new BigInteger[] { 1, 2 };
        var point = selector.Representative(row.Id, column.Id, 4, values, digits);
        values["mu"] = new(1, 5); digits[0] = 0;
        Assert.Equal(new Rational(1, 3), point.Eigenvalues["mu"]); Assert.Equal(BigInteger.One, point.Exponents[0]);
        Assert.Equal(Cyclotomic.Zero, selector.Specialize(point).Value);
        Assert.Throws<ArgumentException>(() => expression.Specialize(4, values, [1, 2]));
        Assert.Throws<ArgumentException>(() => expression.Specialize(4, point.Eigenvalues, [0, 2]));
        Assert.Throws<ArgumentException>(() => expression.Specialize(4, point.Eigenvalues, [1]));
        Assert.Throws<ArgumentOutOfRangeException>(() => expression.Specialize(3, point.Eigenvalues, [1, 2]));
        Assert.Throws<ArgumentException>(() => OrdinaryCharacterSelector.GSpCharacteristicTwo(2).Specialize(point));
        Assert.Throws<ArgumentException>(() => selector.Character(column.Id));
        Assert.Throws<ArgumentException>(() => selector.Class(OrdinaryCharacterSelector.SpCharacteristicTwo(1).Classes(limit: 1).Items[0].Id));
        Assert.Throws<ArgumentException>(() => new GSpCharacteristicTwoClassCatalog(2, GSpMultiplier.MinusOne));
        Assert.Throws<ArgumentOutOfRangeException>(() => selector.Expression(row.Id, column.Id, 0));
    }
}
