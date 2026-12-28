using System.Numerics;

namespace Chevie.Tests;

public class SOEvenIndependentTests
{
    [Fact]
    public void A1ProductSeparatesTheTwoVeryEvenClassesAndTheTwoForkTori()
    {
        var catalog = new SOEvenClassCatalog(4);
        var first = catalog.ClassInfo([], new(2, 1, "11,2"));
        var second = catalog.ClassInfo([], new(2, 1, "2,11"));
        var q = LaurentPolynomial.Variable;
        Assert.NotEqual(first.Name, second.Name);
        Assert.Equal(first.OrthogonalName, second.OrthogonalName);
        Assert.Equal(second.Name, first.OppositeOrientation().Name);
        Assert.Equal(first.Name, second.OppositeOrientation().Name);
        foreach (var (c, direct, opposite) in new[] { (first, q + 1, 1 - q), (second, 1 - q, q + 1) })
        {
            // In A1 × A1 one torus reflects the first factor and the other the second.
            Assert.Equal(direct, Assert.Single(catalog.Expression([1], c, ["eta"]).Terms).Coefficient);
            Assert.Equal(opposite, Assert.Single(catalog.Expression([0], c, ["eta"]).Terms).Coefficient);
        }
    }

    [Fact]
    public void SimultaneousFlipsPreserveTheProperClassAndComposeBothProducts()
    {
        var catalog = new SOEvenClassCatalog(8);
        var q = LaurentPolynomial.Variable;
        var expected = new[] { 2 * (q.Pow(2) + 1), 2 * (1 - q.Pow(2)) };
        for (var a = 0; a < 2; a++)
        for (var b = 0; b < 2; b++)
        {
            var labels = new[] { "11,2", "2,11" };
            var c = catalog.ClassInfo([], new(2, 1, labels[a]), new(2, 1, labels[b]));
            Assert.Equal(a == b ? SOOrientation.Even : SOOrientation.Odd, c.Orientation);
            Assert.Equal(2, c.ConnectedLabels.Count);
            Assert.Equal(2, c.ComponentGroupOrder);
            Assert.Equal(1, c.ComponentStabilizerOrder);
            var f = catalog.Expression([1, 3], c, ["eta", "psi"]);
            Assert.Equal(2, f.Terms.Count);
            Assert.All(f.Terms, t => Assert.Equal(expected[a ^ b], t.Coefficient));
            Assert.Equal(c.Name, c.OppositeOrientation().OppositeOrientation().Name);
        }
    }

    [Fact]
    public void AnOddFixedPartFusesOnlyTheCompensatedVeryEvenLabel()
    {
        var catalog = new SOEvenClassCatalog(8, -1);
        var first = catalog.ClassInfo([], new(2, 1, "11,2"), new(2, -1, "2,2(11)"));
        var compensated = catalog.ClassInfo([], new(2, 1, "2,11"), new(2, -1, "2,2(11)"));
        var different = catalog.ClassInfo([], new(2, 1, "11,2"), new(2, -1, "2,2(2)"));
        Assert.Equal(SOOrientation.Unique, first.Orientation);
        Assert.Equal(first.Name, compensated.Name);
        Assert.NotEqual(first.Name, different.Name);
        Assert.Equal(2, first.ConnectedLabels.Count);
        Assert.Same(first, first.OppositeOrientation());
        Assert.Equal(1, first.ComponentStabilizerOrder);
    }

    [Fact]
    public void ARepeatedUnitaryBlockChangesTheTransportParityEvenWithoutFixedSpaces()
    {
        var catalog = new SOEvenClassCatalog(4);
        var even = catalog.ClassInfo([new(1, -1, 2)], orientation: SOOrientation.Even);
        var odd = even.OppositeOrientation();
        var a = catalog.Expression([0, 1], even, ["eta", "psi"]);
        var b = catalog.Expression([0, 1], odd, ["eta", "psi"]);
        Assert.Equal(2, a.Terms.Count);
        Assert.Equal(2, b.Terms.Count);
        var mark = new Dictionary<string, Rational> { ["x1"] = new(1, 6) };
        // The two pairs are (x,x),(x^-1,x^-1) and (x,x^-1),(x^-1,x).
        Assert.Equal<Cyclotomic>(-2, a.Specialize(5, mark, [1, 2]).Value);
        Assert.Equal<Cyclotomic>(1, b.Specialize(5, mark, [1, 2]).Value);
        Assert.Empty(catalog.Expression([1], even, ["eta"]).Terms);
        Assert.Equal(2, catalog.Expression([1], odd, ["eta"]).Terms.Count);
        Assert.Empty(catalog.Expression([0], odd, ["eta"]).Terms);
        Assert.Throws<InvalidOperationException>(() => catalog.Expression([0, 1], even, ["eta", "psi"], maximumTerms: 1));
    }

    [Fact]
    public void SplitLocalLabelsStayIntrinsicInANonsplitAmbientSpace()
    {
        var c = new SOEvenClassCatalog(6, -1);
        var primary = new[] { new SpPrimary(1, -1, 1) };
        var first = c.ClassInfo(primary, new(2, 1, "11,2"));
        var second = c.ClassInfo(primary, new(2, 1, "2,11"));
        Assert.Equal(SOOrientation.Even, first.Orientation);
        Assert.Equal(SOOrientation.Odd, second.Orientation);
        Assert.NotEqual(first.Name, second.Name);
        Assert.Equal(first.OrthogonalName, second.OrthogonalName);
        Assert.Equal(second.Name, first.OppositeOrientation().Name);
        Assert.Equal((BigInteger.Pow(3, 101) - 1) / 2, first.Multiplicity(BigInteger.Pow(3, 101)));
    }

    [Fact]
    public void SeparatesFieldSizeFromCyclotomicRepresentationAtALargeExtension()
    {
        var c = new SOEvenClassCatalog(4);
        var label = c.ClassInfo([new(1, 1, 1, 1)], orientation: SOOrientation.Even);
        var f = c.Expression([], label, ["eta", "psi"]);
        var q = BigInteger.Pow(3, 100);
        var z = Cyclotomic.RootOfUnity(5);
        var point = new Dictionary<string, Rational> { ["x1"] = new(1, 5) };
        Assert.Equal((z.Pow(2) + z.Pow(3)) * new Rational(q + 1), f.Specialize(q, point, [1, 2]).Value);
    }

    [Fact]
    public void ChecksFormsConnectedLabelsScopeAndMarksBeforeAnEmptySum()
    {
        var c = new SOEvenClassCatalog(4);
        Assert.Throws<ArgumentException>(() => c.ClassInfo([new(1, -1, 2)]));
        Assert.Throws<ArgumentException>(() => c.ClassInfo([new(1, -1, 2)], orientation: SOOrientation.Unique));
        Assert.Throws<ArgumentException>(() => new SOEvenClassCatalog(4, -1)
            .ClassInfo([new(1, -1, 2)], orientation: SOOrientation.Even));
        Assert.Throws<ArgumentException>(() => c.ClassInfo([], new(2, 1, "11,2"), orientation: SOOrientation.Odd));
        Assert.Throws<ArgumentException>(() => new SOEvenBlock(2, -1, "11,2"));
        Assert.Throws<ArgumentException>(() => new SOEvenClassCatalog(4, semisimpleOnly: true)
            .ClassInfo([], new(2, 1, "11,2")));
        var even = c.ClassInfo([new(1, -1, 2)], orientation: SOOrientation.Even);
        var zero = c.Expression([1], even, ["eta"]);
        Assert.Empty(zero.Terms);
        Assert.Equal(Cyclotomic.Zero, zero.Specialize(5, new Dictionary<string, Rational> { ["x1"] = new(1, 6) }, [1]).Value);
        Assert.Throws<ArgumentException>(() => zero.Specialize(5,
            new Dictionary<string, Rational> { ["x1"] = new(1, 4) }, [1]));
        Assert.Throws<ArgumentException>(() => zero.Specialize(5,
            new Dictionary<string, Rational> { ["X1"] = new(1, 6) }, [1]));
        Assert.Throws<ArgumentException>(() => zero.Specialize(5,
            new Dictionary<string, Rational> { ["x1"] = new(1, 6) }, []));
        Assert.Throws<ArgumentOutOfRangeException>(() => c.Expression([2], even, ["eta"]));
    }
}
