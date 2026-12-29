using System.Numerics;

namespace Chevie.Tests;

public class PSOIndependentTests
{
    [Theory]
    [InlineData(1, 1)] [InlineData(-1, 1)]
    [InlineData(1, 3)] [InlineData(-1, 3)]
    public void FourSpaceModelsAndMultiplierCosetsHaveTheExpectedMass(int witt, int residue)
    {
        var p = OrdinaryCharacterSelector.PSOEven(2, witt, residue);
        var t = LaurentPolynomial.Variable;
        // Split PGL₂(q) × PGL₂(q) and nonsplit PGL₂(q²).
        var count = witt == 1 ? (t + 2).Pow(2) : t.Pow(2) + 2;
        Assert.Equal(count, p.ClassCatalog().ClassCountFormula);
        var order = t.Pow(2) * (t.Pow(2) - 1) * (t.Pow(2) - witt);
        Assert.Equal(order, p.GroupOrder);
        foreach (var branch in Enum.GetValues<MultiplierSquareClass>())
        {
            var classes = p.ClassCatalog(branch);
            var mass = LaurentPolynomial.Zero;
            foreach (var f in classes.ClassTypes)
            {
                Assert.Same(f, p.Class(f.Id));
                Assert.Equal(branch, f.Class.MultiplierSquareClass);
                mass += f.Multiplicity * f.Class.ClassSize;
            }
            Assert.Equal(order, 2 * mass);
        }
        var q = BigInteger.Pow(3, residue == 1 ? 100 : 101);
        Assert.True(p.Admits(q));
        Assert.Equal(count.Evaluate(q).Numerator, p.CharacterCount(q));
        Assert.Equal(p.CharacterCount(q), p.ClassCount(q));
    }

    [Fact]
    public void AQuadraticReturnExchangesOrientationsAndKeepsBothScalarSolutions()
    {
        var p = OrdinaryCharacterSelector.PSOEven(2, -1);
        var gso = OrdinaryCharacterSelector.GSOEven(2, -1);
        var column = p.ClassCatalog(MultiplierSquareClass.Nonsquare).ClassTypes.Single(c => c.Class.FusedOrientations);
        Assert.Equal(new[] { SOOrientation.Even, SOOrientation.Odd }, column.Lifts.Select(f => f.Class.Orientation));
        Assert.Equal((2, 1), (column.Class.FullScalarOrder, column.Class.ScalarOrder));
        Assert.Equal(LaurentPolynomial.Variable - 1, column.Class.ScalarFiber);
        var turns = new Dictionary<string, Rational> { ["mu"] = new(1, 8), ["c"] = new(1, 16) };
        var row = p.Characters().Items.Single(r =>
            r.Degree == LaurentPolynomial.Variable.Pow(2) && r.Lift.Extension == GSOExtension.Marked);
        // A nonsplit involution fixes no projective point in PGL₂(81).
        foreach (var lift in column.Lifts)
        {
            var projected = p.ClassCatalog().ClassInfo(lift.Class);
            Assert.Same(lift.Class, projected.Lift);
            Assert.Equal(SOOrientation.Even, projected.Orientation);
            Assert.Equal(column.Class.ClassSize, projected.ClassSize);
            Assert.Equal<Cyclotomic>(-1, p.SpecializeLift(gso.Representative(row.Lift.Id, lift.Id, 9, turns, [0])).Value);
            Assert.Equal<Cyclotomic>(1, p.SpecializeLift(gso.Representative(row.Lift.Id, lift.Id, 9, turns, [4])).Value);
        }
        var induced = p.Characters().Items.Single(r => r.Lift.Extension == GSOExtension.Induced);
        Assert.Equal(-2, p.MultiplierExponent(induced.Id, 9, []));
        Assert.Empty(p.Expression(induced.Id, column.Id).Terms);
        var invalid = gso.Representative(induced.Lift.Id, column.Lift.Id, 9, turns, [0]);
        Assert.Equal(Cyclotomic.Zero, gso.Specialize(invalid).Value);
        Assert.Throws<ArgumentException>(() => p.SpecializeLift(invalid));
        Assert.Throws<ArgumentException>(() => p.ClassCatalog(MultiplierSquareClass.Square).Class(column.Id));
        Assert.Throws<ArgumentException>(() => new PSOClassCatalog(4).ClassInfo(column.Lift.Class));
        Assert.Throws<NotSupportedException>(() => ((IList<GSOClassFamily>)column.Lifts).Clear());
    }

    [Fact]
    public void TheFullTraceStabilizerValidatesTheLiftEvenWhenTheProperStabilizerIsTrivial()
    {
        var p = OrdinaryCharacterSelector.PSOEven(3);
        var profile = p.ClassCatalog(MultiplierSquareClass.Square).ClassTypes.Single(c =>
            c.Class.FusedOrientations && c.Class.Lift.Primary is
                [{ Degree: 1, Sign: 1 }, { Degree: 1, Sign: 1 }, { Degree: 1, Sign: 1 }]);
        var turns = new Dictionary<string, Rational>
        {
            ["mu"] = 0, ["c"] = 0, ["x1"] = new(1, 8), ["x2"] = new(1, 4), ["x3"] = new(3, 8)
        };
        profile.Class.ValidateRepresentative(9, turns);
        Assert.Equal(1, profile.Class.ScalarOrder);
        Assert.Equal(2, profile.Class.FullScalarOrder);
        Assert.Equal(1, profile.Class.Multiplicity(9));
        // Three disjoint orbits in F₁₃, but their negations escape the set.
        turns["x1"] = new(1, 12);
        turns["x2"] = new(2, 12);
        turns["x3"] = new(3, 12);
        Assert.Throws<ArgumentException>(() => profile.Class.ValidateRepresentative(13, turns));
    }

    [Fact]
    public void VeryEvenAxesStaySeparateAndReplayRetainsTheIntrinsicFrame()
    {
        var p = OrdinaryCharacterSelector.PSOEven(2);
        var axes = p.ClassCatalog(MultiplierSquareClass.Square).ClassTypes.Where(c =>
            c.Class.Lift.Positive is { Rank: 2, Labels.Count: 2 }).ToArray();
        Assert.Equal(new[] { "11,2", "2,11" }, axes.SelectMany(c => c.Class.Representatives).SelectMany(x => x));
        Assert.All(axes, c => Assert.Single(c.Lifts));
        var row = p.Characters(limit: 100).Items.First(r =>
            r.Orbits is [{ Degree: 1, Sign: -1, Partition: [2] }] && r.QuadraticSigns is [-1]);
        var turns = new Dictionary<string, Rational> { ["mu"] = 0, ["c"] = 0 };
        var point = p.Representative(row.Id, axes[0].Id, 9, turns, [1]);
        Assert.Equal(-1, point.MultiplierExponent);
        Assert.Throws<ArgumentException>(() => p.MultiplierExponent(row.Id, 9, [2]));
        Assert.Throws<ArgumentException>(() => p.MultiplierExponent(row.Id, 9, [5]));
        Assert.Throws<ArgumentException>(() => p.Character(row.Lift.Id));
        Assert.Throws<ArgumentException>(() => p.Class(axes[0].Lift.Id));
        Assert.Throws<ArgumentException>(() => p.ClassCatalog(semisimpleOnly: true).Class(axes[0].Id));
        Assert.Throws<ArgumentException>(() => OrdinaryCharacterSelector.PGOEven(2).Class(axes[0].Id));
        Assert.Throws<ArgumentException>(() => OrdinaryCharacterSelector.PSOEven(2, -1).Specialize(point));
        Assert.Throws<ArgumentException>(() => OrdinaryCharacterSelector.PSOEven(2, 1, 3).Specialize(point));
        Assert.Throws<ArgumentOutOfRangeException>(() => p.ExpressionPage(row.Id, axes[0].Id, limit: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => p.Expression(row.Id, axes[0].Id, 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => OrdinaryCharacterSelector.PSOEven(1));
        Assert.Throws<ArgumentOutOfRangeException>(() => new PSOClassCatalog(2));
    }
}
