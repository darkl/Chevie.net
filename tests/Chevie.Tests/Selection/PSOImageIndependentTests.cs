using System.Numerics;

namespace Chevie.Tests;

public class PSOImageIndependentTests
{
    [Theory]
    [InlineData(1, 288, 14, 25)]
    [InlineData(-1, 360, 7, 11)]
    public void TheImageHasItsOwnClassesAndIndividualConstituents(int witt, int order, int count, int adjointCount)
    {
        var p = OrdinaryCharacterSelector.PSOImageEven(2, witt, 3);
        var adjoint = OrdinaryCharacterSelector.PSOEven(2, witt, 3);
        Assert.Equal(order, p.GroupOrder.Evaluate(3).Numerator);
        Assert.Equal(2 * p.GroupOrder, adjoint.GroupOrder);
        Assert.Equal(count, p.ClassCount(3));
        Assert.Equal(count, p.CharacterCount(3));
        Assert.Equal(adjointCount, adjoint.ClassCount(3));
        var rows = p.Characters(limit: 100).Items.Where(r => p.Multiplicity(r.Id, 3) != 0).ToArray();
        var columns = p.Classes(limit: 100).Items.Where(c => p.Multiplicity(c.Id, 3) != 0).ToArray();
        // In split type the two S₄ factors have equal sign. Restriction pairs
        // the tensor rows under simultaneous sign twist and splits 2 ⊗ 2.
        // In nonsplit type the image is PSL₂(9) = A₆.
        int[] degrees = witt == 1 ? [1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 6, 6, 9, 9] : [1, 5, 5, 8, 8, 9, 10];
        int[] sizes = witt == 1 ? [1, 3, 3, 8, 8, 9, 24, 24, 32, 32, 36, 36, 36, 36] : [1, 40, 40, 45, 72, 72, 90];
        Assert.Equal(degrees, rows.Select(r => (int)r.Degree.Evaluate(3).Numerator).Order());
        Assert.Equal(sizes, columns.Select(c => (int)c.ClassSize.Evaluate(3).Numerator).Order());

        var pair = rows.Where(r => r.Lift.Constituent != null).ToArray();
        Assert.Equal(new int?[] { 0, 1 }, pair.Select(r => r.Lift.Constituent));
        var regular = columns.Where(c => c.Lift.Class.Positive?.Partition.SequenceEqual([3, 1]) == true).ToArray();
        Assert.Equal(new[] { "2,2(11)", "2,2(2)" }, regular.Select(c => c.Lift.Class.Positive!.UnipotentLabel));
        Assert.Equal(2, adjoint.ClassCatalog(MultiplierSquareClass.Square).ClassTypes.Single(c =>
            c.Class.Lift.Positive?.Partition.SequenceEqual([3, 1]) == true).Class.Representatives.Count);
        // The two C₃ phases in A₄ × A₄ add or subtract. In A₆ the two
        // degree-five actions interchange the single and double 3-cycles.
        int[] expected = witt == 1 ? [-1, 2, 2, -1] : [2, -1, -1, 2];
        var values = pair.SelectMany(r => regular.Select(c => p.Specialize(r.Id, c.Id, 3,
            new Dictionary<string, Rational>(), []).Value));
        Assert.Equal(expected.Select(x => (Cyclotomic)x), values);
        Assert.Throws<ArgumentException>(() => adjoint.Character(pair[0].Id));
        Assert.Throws<ArgumentException>(() => p.Class(adjoint.Classes().Items[0].Id));
    }

    [Fact]
    public void AlternatingSixHasTwoMarkedOrderFiveClassesAndGaloisConjugateRows()
    {
        var p = OrdinaryCharacterSelector.PSOImageEven(2, -1, 3);
        var rows = p.Characters().Items.Where(r => r.Orbits is [{ Degree: 2, Sign: -1 }]).ToArray();
        var columns = p.Classes().Items.Where(c => c.Orbits is [{ Degree: 2, Sign: -1 }] && p.Multiplicity(c.Id, 3) == 1).ToArray();
        var z = Cyclotomic.RootOfUnity(5);
        var phi = -z.Pow(2) - z.Pow(3);
        Assert.Equal(new[] { SOOrientation.Even, SOOrientation.Odd }, columns.Select(c => c.Orientation));
        Assert.Equal(new SOOrientation?[] { SOOrientation.Even, SOOrientation.Odd }, rows.Select(r => r.Lift.Orientation));
        foreach (var r in rows)
        foreach (var c in columns)
        {
            var turns = new Dictionary<string, Rational> { ["x1"] = new(1, 10) };
            var v = p.Specialize(r.Id, c.Id, 3, turns, [2]);
            Assert.Equal(8, v.Degree);
            Assert.Equal(r.Lift.Orientation == c.Orientation ? phi : 1 - phi, v.Value);
            turns["x1"] += new Rational(1, 2);
            Assert.Equal(v.Value, p.Specialize(r.Id, c.Id, 3, turns, [2]).Value);
        }
    }

    [Fact]
    public void NegationCanExchangeProperFramesEvenThoughTheFullTraceSetIsFixed()
    {
        var p = OrdinaryCharacterSelector.PSOImageEven(3);
        var r = p.Characters(limit: 200).Items.Single(r => r.Lift.SpinorTwist && r.Degree == LaurentPolynomial.One);
        var c = p.Classes(limit: 200).Items.Single(c => c.FullScalarOrder == 2 &&
            c.Orbits is [{ Sign: 1 }, { Sign: 1 }, { Sign: 1 }]);
        Assert.Equal((true, 1, SOOrientation.Even), (c.FusedOrientations, c.ScalarOrder, c.Orientation));
        var turns = new Dictionary<string, Rational> { ["x1"] = new(1, 4), ["x2"] = new(1, 12), ["x3"] = new(5, 12) };
        var point = p.Representative(r.Id, c.Id, 13, turns, []);
        var vector = OrdinaryCharacterSelector.SOEven(3);
        var odd = vector.Classes(limit: 300).Items.Single(f => f.Class.Name == c.Lift.Class.OppositeOrientation().Name);
        var other = vector.Representative(r.Lift.Id, odd.Id, 13, turns, []);
        // The spinor norm of the split torus element has exponent 3 + 1 + 5.
        Assert.Equal((Cyclotomic)(-1), p.Specialize(point).Value);
        Assert.Equal(p.Specialize(point).Value, p.SpecializeLift(other).Value);
        turns["x1"] = new(1, 6);
        Assert.Throws<ArgumentException>(() => p.Specialize(r.Id, c.Id, 13, turns, []));
        turns["x1"] = new(11, 12);
        Assert.Throws<ArgumentException>(() => p.Representative(r.Id, c.Id, 13, turns, []));
    }

    [Fact]
    public void AFullPrimePowerCanHaveSmallCyclotomicPhases()
    {
        var q = BigInteger.Pow(3, 100);
        var p = OrdinaryCharacterSelector.PSOImageEven(2);
        Assert.True(p.Admits(q));
        Assert.False(p.Admits(3 * q));
        var r = p.Characters().Items.Single(r => r.Lift.Orientation == SOOrientation.Even &&
            r.Orbits is [{ Degree: 1, Sign: 1 }, { Degree: 1, Sign: 1 }] && r.QuadraticSigns is [1, 1]);
        var c = p.Classes().Items.Single(c => c.Orientation == SOOrientation.Even && c.FullScalarOrder == 1 &&
            c.Orbits is [{ Degree: 1, Sign: 1 }, { Degree: 1, Sign: 1 }]);
        var turns = new Dictionary<string, Rational> { ["x1"] = new(1, 5), ["x2"] = new(2, 5) };
        BigInteger[] starts = [2 - (q - 1), 4];
        p.ValidateParameters(r.Id, q, starts);
        var value = p.Specialize(r.Id, c.Id, q, turns, starts);
        // The four even signed permutations give the phases 0, 0, 2/5 and −2/5.
        var z = Cyclotomic.RootOfUnity(5).Pow(2);
        Assert.Equal(2 + z + z.Conjugate(), value.Value);
        Assert.Equal((q + 1) * (q + 1), value.Degree);
        Assert.Throws<ArgumentOutOfRangeException>(() => p.Multiplicity(r.Id, 3 * q));
    }

    [Fact]
    public void ScalarAndScopeChecksApplyEvenOnAnEmptyExpression()
    {
        var p = OrdinaryCharacterSelector.PSOImageEven(2, -1, 3);
        var so = OrdinaryCharacterSelector.SOEven(2, -1, 3);
        var row = p.Characters().Items.First(r => r.Orbits is [{ Degree: 2, Sign: -1 }]);
        var column = p.Classes().Items.Single(c => c.Lift.Class is { Positive.Rank: 1, Negative.Rank: 1 });
        var empty = new Dictionary<string, Rational>();
        var badLift = so.Representative(row.Lift.Id, column.Lift.Id, 3, empty, [1]);
        Assert.Equal(Cyclotomic.Zero, so.Specialize(badLift).Value);
        Assert.Throws<ArgumentException>(() => p.SpecializeLift(badLift));
        Assert.Throws<ArgumentException>(() => p.Specialize(row.Id, column.Id, 3, empty, [1]));
        Assert.Throws<ArgumentException>(() => p.ValidateParameters(row.Id, 3, [0]));
        Assert.Throws<ArgumentException>(() => p.ValidateParameters(row.Id, 3, [2, 0]));
        Assert.Throws<ArgumentException>(() => p.Representative(row.Id, column.Id, 3,
            new Dictionary<string, Rational> { ["mu"] = 0, ["c"] = 0 }, [2]));
        var point = p.Representative(row.Id, column.Id, 3, empty, [2]);
        Assert.Equal(Cyclotomic.Zero, p.Specialize(point).Value);
        Assert.Throws<ArgumentException>(() => OrdinaryCharacterSelector.PSOImageEven(2, 1, 3).Specialize(point));
        Assert.Throws<ArgumentException>(() => OrdinaryCharacterSelector.PSOImageEven(2, -1, 1).SpecializeLift(point.Lift));
        Assert.Throws<ArgumentException>(() => p.Class(column.Lift.Id));
        Assert.Throws<ArgumentOutOfRangeException>(() => p.ExpressionPage(row.Id, column.Id, limit: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => OrdinaryCharacterSelector.PSOImageEven(1));
        Assert.Throws<ArgumentOutOfRangeException>(() => OrdinaryCharacterSelector.PSOImageEven(2, qMod4: 2));
    }
}
