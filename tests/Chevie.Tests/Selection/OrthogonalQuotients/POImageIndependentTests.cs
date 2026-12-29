using System.Numerics;

namespace Chevie.Tests;

public class POImageIndependentTests
{
    [Theory]
    [InlineData(1, 576, 16)]
    [InlineData(-1, 720, 11)]
    public void QuotientOfTheReflectionGroupGivesTheMarkedClassSizes(int witt, int order, int count)
    {
        var image = OrdinaryCharacterSelector.POImageEven(2, witt, 3);
        var proper = OrdinaryCharacterSelector.PSOImageEven(2, witt, 3);
        var rational = OrdinaryCharacterSelector.PGOEven(2, witt, 3);
        Assert.Equal(order, image.GroupOrder.Evaluate(3).Numerator);
        Assert.Equal(2 * proper.GroupOrder, image.GroupOrder);
        Assert.Equal(2 * image.GroupOrder, rational.GroupOrder);
        Assert.Equal(count, image.ClassCount(3));
        Assert.Equal(count, image.CharacterCount(3));
        var actual = image.Classes(limit: 64).Items.SelectMany(c => Enumerable.Repeat(
            (c.DeterminantSign, c.ScalarOrder, (int)c.ClassSize.Evaluate(3).Numerator),
            (int)image.Multiplicity(c.Id, 3)));
        Assert.Equal(FourSpaceIsometries.ProjectiveClasses(witt).Order(), actual.Order());
        Assert.Throws<ArgumentException>(() => image.Class(proper.Classes().Items[0].Id));
        Assert.Throws<ArgumentException>(() => image.Character(rational.Characters().Items[0].Id));
    }

    [Theory]
    [InlineData(1, 3)]
    [InlineData(-1, 3)]
    [InlineData(1, 9)]
    [InlineData(-1, 9)]
    public void TheSpinorNormOfMinusIdentityControlsBothExtensions(int witt, int q)
    {
        // The spinor norm of −I in dimension four is the discriminant.
        // Negating a reflection keeps its line as the positive eigenspace.
        var image = OrdinaryCharacterSelector.POImageEven(2, witt, q % 4);
        var linear = image.Characters(limit: 64).Items.Where(r => r.Degree == LaurentPolynomial.One).ToArray();
        Assert.Equal(witt == 1 ? 4 : 2, linear.Length);
        var reflections = image.Classes(limit: 64).Items.Where(c => c.Lift.Class is OEvenJordanClass.Outer
            { Positive.Rank: 0, Negative.Rank: 1, IsSemisimple: true }).ToArray();
        Assert.Equal(2, reflections.Length);
        foreach (var c in reflections)
        {
            var line = ((OEvenJordanClass.Outer)c.Lift.Class).PositiveDiscriminantSign;
            Assert.False(c.SelfDualFixed);
            Assert.Equal(1, c.ScalarOrder);
            foreach (var r in linear)
            {
                Assert.False(witt == -1 && r.Lift.Orthogonal.SpinorTwist);
                var sign = (int)r.Extension * (r.Lift.Orthogonal.SpinorTwist ? line : 1);
                Assert.Equal<Cyclotomic>(sign, image.Specialize(r.Id, c.Id, q, new Dictionary<string, Rational>(), []).Value);
            }
        }
    }

    [Theory]
    [InlineData(1, 2, 2)]
    [InlineData(-1, 1, 1)]
    public void AStableFreePairStillRequiresMatchingLineDiscriminants(int witt, int order, int count)
    {
        // Over F9 negation exchanges the two fourth roots of order four.
        // On the remaining two lines the norm types agree exactly in the
        // split form. In the nonsplit form the two ordered choices coalesce.
        var image = OrdinaryCharacterSelector.POImageEven(2, witt);
        var row = image.Characters(limit: 64).Items.Single(r => r.Degree == LaurentPolynomial.One &&
            r.Extension == OEvenExtension.Negative && !r.Lift.Orthogonal.SpinorTwist);
        var columns = image.Classes(limit: 64).Items.Where(c => c.DeterminantSign == -1 &&
            c.Orbits is [{ Degree: 1, Sign: 1 }] && c.ScalarOrder == order).ToArray();
        Assert.Equal(count, columns.Length);
        foreach (var c in columns)
        {
            var lift = Assert.IsType<OEvenJordanClass.Outer>(c.Lift.Class);
            Assert.Equal(witt, lift.PositiveDiscriminantSign * lift.NegativeDiscriminantSign);
            Assert.Equal(witt == 1, c.SelfDualFixed);
            var roots = new Dictionary<string, Rational> { ["x1"] = new(1, 4) };
            Assert.Equal<Cyclotomic>(-1, image.Specialize(row.Id, c.Id, 9, roots, []).Value);
            if (order == 2)
            {
                roots["x1"] = new(1, 8);
                Assert.Throws<ArgumentException>(() => image.Specialize(row.Id, c.Id, 9, roots, []));
            }
        }
    }

    [Fact]
    public void DecoratedPairsAndDualParityAreCheckedSeparately()
    {
        var image = OrdinaryCharacterSelector.POImageEven(2);
        var row = image.Characters(offset: 1, limit: 1).Items.Single();
        Assert.Equal(OEvenExtension.Induced, row.Extension);
        Assert.Equal(new[] { -1, -1 }, row.QuadraticSigns);
        var columns = image.Classes(limit: 2);
        Assert.Equal(2, columns.NextOffset);
        var free = columns.Items[0];
        var fixedSet = columns.Items[1];
        Assert.True(fixedSet.FusedOrientations);
        Assert.Equal(2, fixedSet.ScalarOrder);
        Assert.Equal(1, free.ScalarOrder);
        // On C8 the two reciprocal pairs {±1} and {±3} exchange under +4.
        // Replacing the second pair by {±2} breaks the symmetry.
        var turns = new Dictionary<string, Rational> { ["x1"] = new(1, 8), ["x2"] = new(3, 8) };
        var p = image.Representative(row.Id, fixedSet.Id, 9, turns, [1, 3]);
        Assert.Throws<ArgumentException>(() => image.Representative(row.Id, free.Id, 9, turns, [1, 3]));
        Assert.Throws<ArgumentException>(() => image.ValidateParameters(row.Id, 9, [1, 2]));
        Assert.Throws<ArgumentException>(() => image.ValidateParameters(row.Id, 9, [1, 7]));
        Assert.Throws<ArgumentException>(() => OrdinaryCharacterSelector.POImageEven(2, -1).Specialize(p));
        Assert.Throws<ArgumentException>(() => OrdinaryCharacterSelector.POImageEven(2, 1, 3).Specialize(p));
        turns["x2"] = new(2, 8);
        Assert.Throws<ArgumentException>(() => image.Specialize(row.Id, fixedSet.Id, 9, turns, [1, 3]));
        Assert.Equal(new Rational(3, 8), p.Eigenvalues["x2"]);
        Assert.Equal(8, image.Expression(row.Id, free.Id).Terms.Count);
        var small = OrdinaryCharacterSelector.POImageEven(2, maximumTerms: 7);
        Assert.Throws<InvalidOperationException>(() => small.ExpressionPage(row.Id, free.Id, limit: 1));
        Assert.Throws<ArgumentOutOfRangeException>(() => image.ExpressionPage(row.Id, free.Id, offset: -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => image.ExpressionPage(row.Id, free.Id, limit: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => OrdinaryCharacterSelector.POImageEven(2, maximumTerms: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => OrdinaryCharacterSelector.POImageEven(1));
        Assert.Throws<ArgumentOutOfRangeException>(() => image.ClassCount(4));
        Assert.True(image.Admits(BigInteger.Pow(3, 100)));
    }

    [Fact]
    public void NontrivialCentralCharacterPreventsDescentEvenWhenTheOuterTraceVanishes()
    {
        var image = OrdinaryCharacterSelector.POImageEven(2);
        var cover = OrdinaryCharacterSelector.OEven(2);
        var row = cover.Characters(limit: 1).Items.Single();
        var outer = cover.Classes(limit: 64).Items.First(c => c.Class is OEvenJordanClass.Outer { Orbits.Count: 0 });
        var lift = cover.Representative(row.Id, outer.Id, 9, new Dictionary<string, Rational>(), [1, 2]);
        Assert.Equal(Cyclotomic.Zero, cover.Specialize(lift).Value);
        Assert.Throws<ArgumentException>(() => image.SpecializeLift(lift));
        var accepted = cover.Representative(row.Id, outer.Id, 9, new Dictionary<string, Rational>(), [1, 3]);
        Assert.Equal(Cyclotomic.Zero, image.SpecializeLift(accepted).Value);
        Assert.Throws<ArgumentException>(() => OrdinaryCharacterSelector.POImageEven(2, -1).SpecializeLift(accepted));
    }
}
