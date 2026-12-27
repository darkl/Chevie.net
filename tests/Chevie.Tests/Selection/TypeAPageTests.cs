using System.Numerics;

namespace Chevie.Tests;

public class TypeAPageTests
{
    private sealed record Window(int Offset, int? NextOffset, string[] Permutations);
    private sealed record Sample(string Kind, string CharacterId, string ClassId, Window[] Pages);

    [Fact]
    public void DefaultWindowsReplayAllPrincipalSeriesTermsInBothDirections()
    {
        foreach (var sample in SymbolicFixture.Read<Sample>("type-a-pages.json"))
        {
            var gl = OrdinaryCharacterSelector.GL(5);
            var gu = OrdinaryCharacterSelector.GU(5);
            var r = sample.CharacterId;
            var c = sample.ClassId;
            foreach (var window in sample.Pages.Concat(sample.Pages.Reverse()))
            {
                if (sample.Kind == "gl")
                {
                    var page = gl.ExpressionPage(r, c, window.Offset);
                    Assert.Equal((r, c), (page.Character.Id, page.Class.Id));
                    Assert.Equal(window.NextOffset, page.Terms.NextOffset);
                    Assert.Equal(window.Permutations, page.Terms.Items.Select(t =>
                    {
                        Assert.Equal(LaurentPolynomial.One, t.Coefficient);
                        return string.Concat(t.Arguments.Select(a =>
                        {
                            var p = Assert.Single(a);
                            Assert.Equal(new GLNormPower(p.Orbit, 1, 1, 0, 1), p);
                            return p.Orbit[1..];
                        }));
                    }));
                }
                else
                {
                    var page = gu.ExpressionPage(r, c, window.Offset);
                    Assert.Equal((r, c), (page.Character.Id, page.Class.Id));
                    Assert.Equal(window.NextOffset, page.Terms.NextOffset);
                    Assert.Equal(window.Permutations, page.Terms.Items.Select(t =>
                    {
                        Assert.Equal(LaurentPolynomial.One, t.Coefficient);
                        return string.Concat(t.Arguments.Select(a =>
                        {
                            var p = Assert.Single(a);
                            Assert.Equal(new GUNormPower(p.Orbit, 2, 2, 0, 0, 1), p);
                            return p.Orbit[1..];
                        }));
                    }));
                }
            }
        }
    }

    [Fact]
    public void WindowsPreserveConditionsAndDoNotRelaxTheExpansionBudget()
    {
        var small = OrdinaryCharacterSelector.GL(2, maximumTerms: 1);
        var r = small.Characters().Items[0].Id;
        var c = small.Classes().Items[0].Id;
        Assert.Throws<InvalidOperationException>(() => small.ExpressionPage(r, c, limit: 1));
        var gl = OrdinaryCharacterSelector.GL(2, maximumTerms: 12);
        var page = gl.ExpressionPage(r, c, limit: 1);
        Assert.Equal(1, page.Terms.NextOffset);
        Assert.Equal((0, 1), Assert.Single(page.Character.DistinctOrbitPairs));
        Assert.Single(page.Class.Class.OrbitConditions);
        Assert.Equal(gl.Expression(r, c).Degree, page.Degree);
        Assert.Null(gl.ExpressionPage(r, c, 1, 1).Terms.NextOffset);
        var past = gl.ExpressionPage(r, c, 40).Terms;
        Assert.Empty(past.Items);
        Assert.Null(past.NextOffset);
        Assert.Throws<ArgumentOutOfRangeException>(() => gl.ExpressionPage(r, c, -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => gl.ExpressionPage(r, c, limit: 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => gl.ExpressionPage(r, c, int.MaxValue, 2));
        Assert.Throws<ArgumentException>(() => gl.ExpressionPage(r, c + "x"));
        Assert.Throws<ArgumentException>(() => OrdinaryCharacterSelector.GU(2).ExpressionPage(r, c));
        Assert.Throws<ArgumentException>(() => gl.ExpressionPage(c, r));
        Assert.Equal(2, gl.Specialize(r, c, 3, new Dictionary<string, Rational>
            { ["x1"] = 0, ["x2"] = new(1, 2) }, [0, 1]).Terms.Count);
    }

    [Fact]
    public void TheProjectorCacheSeparatesBudgetsOriginsAndGaussScales()
    {
        var branch = OrdinaryCharacterSelector.TypeABranches(TypeAGroup.SL, 2).Single(b => b.Admits(3));
        var selector = OrdinaryCharacterSelector.TypeA(branch);
        var field = selector.At(3);
        var r = field.ReduceCharacter([new(1, 0, 1), new(1, 1, 1)]).Family.Id;
        var c = field.ReduceClass([new(1, 0, 2)], 0).Family.Id;
        var first = selector.ExpressionPage(r, c, limit: 1);
        Assert.All(first.Cases, b => Assert.Equal(1, b.Terms.NextOffset));
        Assert.Throws<InvalidOperationException>(() => selector.ExpressionPage(r, c, limit: 1, maximumTerms: 1));
        Assert.Throws<ArgumentException>(() => selector.ExpressionPage(r, c, additiveCharacterSquareClass: 0));
        Assert.Throws<ArgumentException>(() => selector.ExpressionPage(r, c + "x"));
        Assert.Throws<ArgumentOutOfRangeException>(() => selector.ExpressionPage(r, c, limit: 0));
        var expected = Cyclotomic.RootOfUnity(4) * new Rational(1, 2);
        foreach (var (origin, square, sign) in new[] { (0, 1, 1), (1, 1, -1), (1, -1, 1), (0, -1, -1) })
        {
            var last = selector.ExpressionPage(r, c, 1, 1, origin, square);
            var terms = last.Cases.Single(b => b.Admits(3)).Terms;
            Assert.Null(terms.NextOffset);
            Assert.Equal(expected * sign, Assert.Single(terms.Items).Coefficient[1]);
            Assert.Equal(expected * sign, selector.Specialize(r, c, 3, [0], [0],
                originPower: origin, additiveCharacterSquareClass: square).RadicalCoefficient);
        }
    }

    [Fact]
    public void DirectCentralSpecializationAcceptsEitherTurnsOrSmithDigits()
    {
        var branch = OrdinaryCharacterSelector.TypeABranches(TypeAForm.Unitary, 1, 1, frobenius: [[-1]])
            .Single(b => b.Admits(3));
        var selector = OrdinaryCharacterSelector.TypeA(branch);
        var r = selector.Characters().Items[0].Id;
        var c = selector.Classes().Items[0].Id;
        var w = (BigInteger.One << 53) + 1;
        var t = new Rational(1, 4);
        DeterminantValue Value(DeterminantCentralCoordinates central) =>
            selector.Specialize(r, c, 3, [0], [0], central);
        var result = Value(new(Weight: [w], Torus: [t]));
        Assert.Equal(Cyclotomic.RootOfUnity(4), result.Constant);
        Assert.Equal(result, Value(new(Weight: [w], Digits: [1])));
        Assert.Throws<ArgumentException>(() => Value(new(Torus: [t], Digits: [1])));
        Assert.Throws<ArgumentException>(() => Value(new(Torus: [new Rational(1, 3)])));
        Assert.Throws<ArgumentException>(() => Value(new(Weight: [])));
        Assert.Throws<ArgumentException>(() => Value(new(Digits: [])));
        Assert.Throws<ArgumentException>(() => Value(new(Extension: 1)));
    }
}
