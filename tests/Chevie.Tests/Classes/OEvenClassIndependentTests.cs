using System.Numerics;

namespace Chevie.Tests;

public class OEvenClassIndependentTests
{
    [Theory]
    [InlineData(1, 1152, 15)]
    [InlineData(-1, 1440, 12)]
    public void ReflectionsGenerateTheSameClassSizesInEachComponent(int witt, int order, int properCount)
    {
        var catalog = new OEvenClassCatalog(4, witt, qMod4: 3);
        var classes = FourSpaceIsometries.ClassSizes(witt);
        Assert.Equal(order, classes.Sum(c => c.Size));
        Assert.Equal(properCount, classes.Count(c => c.Sign == 1));
        Assert.Equal(10, classes.Count(c => c.Sign == -1));
        foreach (var sign in new[] { 1, -1 })
        {
            var expected = classes.Where(c => c.Sign == sign).Select(c => c.Size).Order();
            var actual = catalog.Specialize(3).Where(e => e.Family.Class.DeterminantSign == sign)
                .SelectMany(e => Enumerable.Repeat(e.Family.Class.ClassSize.Evaluate(3), (int)e.ClassMultiplicity));
            Assert.Equal(expected.Select(n => new Rational(n)).ToArray(), actual.Order().ToArray());
        }
    }

    [Theory]
    [InlineData(1, 3)]
    [InlineData(-1, 3)]
    [InlineData(1, 9)]
    [InlineData(-1, 9)]
    public void ReflectionNormsAreSeparateEvenWhenSimilitudesJoinThem(int witt, int q)
    {
        var catalog = new OEvenClassCatalog(4, witt, q % 4);
        var threeSpace = new SOOddBlock(1, "11");
        var line = new SOOddBlock(0, "1");
        var full = new GOClassCatalog(4, witt, qMod4: q % 4);
        var fused = full.ClassInfo([], threeSpace, line, 1);
        Assert.Equal(fused.TypeName, full.ClassInfo([], threeSpace, line, -1).TypeName);
        Assert.Equal(2, fused.RationalMarks.Count);
        var reflections = catalog.ClassTypes.Where(f => f.Class is OEvenJordanClass.Outer
            { Positive.Rank: 1, Negative.Rank: 0, IsSemisimple: true }).ToArray();
        Assert.Equal(2, reflections.Length);
        Assert.NotEqual(reflections[0].Id, reflections[1].Id);
        foreach (var (family, beta) in reflections.Zip(new[] { 1, -1 }))
        {
            var c = catalog.ClassInfo([], threeSpace, line, beta);
            Assert.Equal(c.Label, family.Label);
            Assert.Equal((2 - q % 4) * witt * beta, c.PositiveDiscriminantSign);
            Assert.Equal(BigInteger.One, c.Multiplicity(q));
            // Each norm type contains half of the nonsingular lines.
            Assert.Equal(new Rational(q * (q * q - witt), 2), c.ClassSize.Evaluate(q));
            Assert.Equal(2 * c.ClassSize, fused.ClassSize);
        }
    }

    [Fact]
    public void FusionChangesOrientationOnlyAndRetainsTheOrderedVeryEvenTuples()
    {
        var catalog = new OEvenClassCatalog(4);
        var first = catalog.ClassInfo([], new SOEvenBlock(2, 1, "11,2"));
        var second = catalog.ClassInfo([], new SOEvenBlock(2, 1, "2,11"));
        Assert.Equal(first.Label, second.Label);
        Assert.Equal(new[] { "11,2", "2,11" }, second.Representatives.Select(t => t.Single()));
        Assert.Equal(new[] { SOOrientation.Even, SOOrientation.Odd }, second.ConnectedClasses.Select(s => s.Orientation));
        Assert.Equal(second.Canonical.CentralizerOrder, second.CentralizerOrder);
        Assert.Equal(2 * second.Canonical.ClassSize, second.ClassSize);
        Assert.Equal(second.Label, catalog.ClassInfo(second.ConnectedClasses[1]).Label);
        var a = catalog.ClassInfo([], new SOEvenBlock(2, 1, "2,2(11)"));
        var b = catalog.ClassInfo([], new SOEvenBlock(2, 1, "2,2(2)"));
        Assert.NotEqual(a.Label, b.Label);
        Assert.Single(a.ConnectedClasses);
        Assert.Equal(2 * a.Canonical.CentralizerOrder, a.CentralizerOrder);
        Assert.Equal(a.Canonical.ClassSize, a.ClassSize);
        var free = catalog.ClassInfo([new SpPrimary(2, 1, 1)]);
        Assert.True(free.FusedOrientations);
        Assert.Empty(Assert.Single(free.Representatives));
    }

    [Fact]
    public void MixedTwelveSpaceUsesTheUnitaryReturnAndBothLineComponents()
    {
        var catalog = new OEvenClassCatalog(12, wittSign: -1, qMod4: 3);
        var c = catalog.ClassInfo([new SpPrimary(4, -1, 1)], new SOOddBlock(0, "1"),
            new SOOddBlock(1, "2"), negativeDiscriminantSign: 1);
        // The regular unipotent centralizer in SO(3) has order q. The
        // free pair contributes the norm-one torus of order q^4 + 1.
        var t = LaurentPolynomial.Variable;
        Assert.Equal(4 * t * (t.Pow(4) + 1), c.CentralizerOrder);
        Assert.Equal(-1, c.PositiveDiscriminantSign);
        Assert.False(c.IsSemisimple);
        var q = BigInteger.Pow(3, 101);
        c.ValidateRepresentative(q, new Dictionary<string, Rational> { ["x1"] = new(1, BigInteger.Pow(q, 4) + 1) });
        Assert.True(c.Multiplicity(q) > 0);
    }

    [Fact]
    public void FilteredOffsetsRetainNativeIdsAndRejectOtherScopes()
    {
        var full = new OEvenClassCatalog(6, -1);
        var part = new OEvenClassCatalog(6, -1, determinantSign: -1, semisimpleOnly: true);
        var expected = full.ClassTypes.Where(f => f.Class.DeterminantSign == -1 && f.Class.IsSemisimple).ToArray();
        var page = part.Classes(offset: 1, limit: 2);
        Assert.Equal(3, page.NextOffset);
        Assert.Equal(expected.Skip(1).Take(2).Select(f => f.Id), page.Items.Select(f => f.Id));
        Assert.Same(page.Items[0], part.Class(expected[1].Id));
        Assert.Equal(expected.Select(f => f.Id), part.ClassTypes.Select(f => f.Id));
        Assert.Throws<ArgumentException>(() => part.Class(full.ClassTypes.First().Id));
        Assert.Throws<ArgumentException>(() => part.Class(full.ClassTypes.First(f => f.Class.DeterminantSign == -1 &&
            !f.Class.IsSemisimple).Id));
        Assert.Throws<ArgumentException>(() => new OEvenClassCatalog(6, -1, 3).Class(expected[0].Id));
        Assert.Throws<ArgumentException>(() => new OEvenClassCatalog(6, 1).Class(expected[0].Id));
        Assert.Throws<ArgumentException>(() => part.ClassInfo([], new SOOddBlock(1, "2"), new SOOddBlock(1, "11"), 1));
        Assert.Throws<ArgumentException>(() => part.ClassInfo(new SOEvenClassCatalog(6, -1).Classes().Items[0]));
        Assert.Throws<ArgumentOutOfRangeException>(() => part.ClassCount(3));
        Assert.Throws<ArgumentOutOfRangeException>(() => part.ClassCount(21));
        Assert.Throws<ArgumentOutOfRangeException>(() => new OEvenClassCatalog(2));
        Assert.Throws<ArgumentOutOfRangeException>(() => new OEvenClassCatalog(5));
        Assert.Throws<ArgumentOutOfRangeException>(() => new OEvenClassCatalog(6, determinantSign: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => new OEvenClassCatalog(6, qMod4: 2));
        Assert.Throws<ArgumentOutOfRangeException>(() => new OEvenClassCatalog(6, wittSign: 0));
    }

    [Fact]
    public void OuterLabelsRequireTwoOddSpacesAndDisjointSignedTraceOrbits()
    {
        var catalog = new OEvenClassCatalog(6);
        var line = new SOOddBlock(0, "1");
        SpPrimary[] slots = [new(1, -1, 1), new(1, 1, 1)];
        var c = catalog.ClassInfo(slots, line, line, -1);
        slots[0] = new(2, 1, 1);
        Assert.Equal(new[] { 1, -1 }, c.Orbits.Select(o => o.Sign));
        // At q = 9 the nonsplit pair supplies a minus sign, cancelling beta = −1.
        Assert.Equal(1, c.PositiveDiscriminantSign);
        var turns = new Dictionary<string, Rational> { ["x1"] = new(1, 8), ["x2"] = new(1, 10) };
        c.ValidateRepresentative(9, turns);
        Assert.Throws<ArgumentOutOfRangeException>(() => c.ValidateRepresentative(7, turns));
        turns["x2"] = new(1, 8);
        Assert.Throws<ArgumentException>(() => c.ValidateRepresentative(9, turns));
        turns["x2"] = new(1, 4);
        Assert.Throws<ArgumentException>(() => c.ValidateRepresentative(9, turns));
        turns.Remove("x2");
        Assert.Throws<ArgumentException>(() => c.ValidateRepresentative(9, turns));
        Assert.Throws<ArgumentException>(() => catalog.ClassInfo([], line, line, 1));
        Assert.Throws<ArgumentOutOfRangeException>(() => catalog.ClassInfo(slots, line, line, 0));
    }
}
