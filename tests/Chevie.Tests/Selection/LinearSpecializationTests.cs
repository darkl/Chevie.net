using System.Numerics;
using static Chevie.Tests.SymbolicFixture;

namespace Chevie.Tests;

public class LinearSpecializationTests
{
    private sealed record Term(string Coefficient, Exact Theta, Exact Contribution);
    private sealed record Point(string Kind, int Dimension, string Row, string Column, string Q, string[] Phases,
        string[] Exponents, bool Valid, string? Degree, Exact? Value, Term[]? Terms);

    private static readonly Point[] Points = Read<Point>("linear-specialization.json");
    public static TheoryData<int> Cases => new(Enumerable.Range(0, Points.Length));

    [Theory]
    [MemberData(nameof(Cases))]
    public void MatchesNativeAndSelectedPointsInTermOrder(int index)
    {
        var p = Points[index];
        var q = BigInteger.Parse(p.Q);
        var phases = p.Phases.Select(Rational.Parse).ToArray();
        var named = phases.Select((x, i) => (Name: $"x{i + 1}", Phase: x)).Reverse()
            .ToDictionary(x => x.Name, x => x.Phase);
        var exponents = p.Exponents.Select(x => BigInteger.Parse(x)).ToArray();
        if (p.Kind == "gl")
            Check(OrdinaryCharacterSelector.GL(p.Dimension), e => e.Specialize(q, phases, exponents));
        else
            Check(OrdinaryCharacterSelector.GU(p.Dimension), e => e.Specialize(q, phases, exponents));

        void Check<TFactor, TClass, TExpression>(LinearCharacterSelector<TFactor, TClass, TExpression> selector,
            Func<TExpression, LinearCharacterValue> specialize)
        {
            var row = selector.Characters(limit: 128).Items.Single(r => r.Label == p.Row);
            var column = selector.Classes(limit: 128).Items.Single(c => c.Label == p.Column);
            var expression = selector.Expression(row.Id, column.Id);
            LinearCharacterValue Selected() => selector.Specialize(row.Id, column.Id, q, named, exponents);
            if (!p.Valid)
            {
                Assert.ThrowsAny<ArgumentException>(() => specialize(expression));
                Assert.ThrowsAny<ArgumentException>(Selected);
                return;
            }
            foreach (var result in new[] { specialize(expression), Selected() })
            {
                Assert.Equal(q, result.FieldSize);
                Assert.Equal(BigInteger.Parse(p.Degree!), result.Degree);
                Assert.Equal(p.Value!.Number(), result.Value);
                Assert.Equal(p.Terms!.Length, result.Terms.Count);
                for (var i = 0; i < result.Terms.Count; i++)
                {
                    Assert.Equal(Rational.Parse(p.Terms[i].Coefficient), result.Terms[i].Coefficient);
                    Assert.Equal(p.Terms[i].Theta.Number(), result.Terms[i].Theta);
                    Assert.Equal(p.Terms[i].Contribution.Number(), result.Terms[i].Contribution);
                }
            }
        }
    }

    [Fact]
    public void EllipticGU3ValuesRespectSignedOrbitTwistsAndScalarClass()
    {
        var row = new GUCharacterExpression(new GUJordanClass(3, new GUPrimary("t", 3, 1)),
            [new GUCharacterFactor("theta", 3, 1)]);
        var z = Cyclotomic.RootOfUnity(28);
        var i = z.Pow(7);
        var period = z.Pow(4) + z.Pow(8) + z.Pow(16);
        foreach (var (j, expected) in new[] { (1, i * period), (2, period), (3, -i * period.Conjugate()), (8, -period) })
        {
            // The norm-one generator is the 26th power of the ambient generator of order 728.
            Rational[] mark = [new Rational(26 * j, 728)];
            var value = row.Specialize(3, mark, [1]);
            Assert.Equal(32, value.Degree);
            Assert.Equal(expected, value.Value);
            Assert.Equal(new[] { 1, 25, 9 }.Select(h => z.Pow(j * h)), value.Terms.Select(t => t.Theta));
            Assert.All(value.Terms, term => Assert.Equal(-Rational.One, term.Coefficient));
            Assert.Equal(i.Pow(j) * expected, row.Specialize(3, mark, [8]).Value);
        }
        Rational[] scalar = [new Rational(7, 28)];
        Assert.Throws<ArgumentException>(() => row.Specialize(3, scalar, [1]));
        Assert.Throws<ArgumentException>(() => row.Specialize(3, [new Rational(1, 28)], [7]));
        var central = new GUCharacterExpression(new GUJordanClass(3, new GUPrimary("s", 1, 1, 1, 1)), row.Factors);
        Assert.Equal(32 * i, central.Specialize(3, scalar, [1]).Value);
        Assert.Equal(32, central.Specialize(3, scalar, [8]).Value);
    }

    [Fact]
    public void EllipticGL3ValuesAreConjugatePeriods()
    {
        var row = new GLCharacterExpression(new GLJordanClass(3, new GLPrimary("t", 3, 1)),
            [new GLCharacterFactor("theta", 3, 1)]);
        var z = Cyclotomic.RootOfUnity(7);
        var period = z + z.Pow(2) + z.Pow(4);
        var result = row.Specialize(2, [new Rational(1, 7)], [1]);
        Assert.Equal(3, result.Degree);
        Assert.Equal(period, result.Value);
        Assert.Equal(period.Conjugate(), row.Specialize(2, [new Rational(3, 7)], [1]).Value);
    }

    [Fact]
    public void RequiresExactlyTheSelectedMarksEvenForZeroSums()
    {
        var gl = OrdinaryCharacterSelector.GL(2);
        var r = gl.Characters().Items[0].Id;
        var c = gl.Classes().Items.Single(x => x.Label == "2:[1]").Id;
        var expr = gl.Expression(r, c);
        Assert.Empty(expr.Terms);
        var x = new Rational(1, 8);
        Assert.Throws<ArgumentException>(() => expr.Specialize(3, [], [0, 1]));
        Assert.Throws<ArgumentException>(() => expr.Specialize(3, [x], [1]));
        Assert.Throws<ArgumentException>(() => gl.Specialize(r, c, 3,
            new Dictionary<string, Rational> { ["X1"] = x }, [0, 1]));
        Assert.Throws<ArgumentException>(() => gl.Specialize(r, c, 3,
            new Dictionary<string, Rational> { ["x1"] = x, ["x2"] = x }, [0, 1]));
    }

    [Fact]
    public void ReducesTheCombinedPhaseBeforeConstructingACyclotomicField()
    {
        var gl = OrdinaryCharacterSelector.GL(2);
        var row = gl.Expression(gl.Characters().Items[0].Id, gl.Classes().Items[0].Id);
        var q = BigInteger.One << 64;
        var x = new Rational(1, q - 1);
        var result = row.Specialize(q, [x, -x], [1, q - 1 + (q - 1) / 3 + 1]);
        Assert.Equal(-1, result.Value);
        Assert.All(result.Terms, term => Assert.Equal(3, term.Theta.Conductor));
    }

    [Fact]
    public void ChecksTheCharacteristicSeparatelyFromTheExtensionSize()
    {
        var row = new GLCharacterExpression(new GLJordanClass(1, new GLPrimary("x", 1, 1)),
            [new GLCharacterFactor("k", 1, 1)]);
        foreach (var q in new[] { BigInteger.Pow(3, 41), BigInteger.Pow(101, 36), BigInteger.Pow(65537, 7) })
        {
            Assert.Equal(1, row.Specialize(q, [0], [0]).Value);
            Assert.Throws<ArgumentOutOfRangeException>(() => row.Specialize(q * 103, [0], [0]));
        }
        Assert.Throws<ArgumentOutOfRangeException>(() => row.Specialize(BigInteger.Pow(101 * 103, 12), [0], [0]));
        Assert.Throws<ArgumentOutOfRangeException>(() => row.Specialize((BigInteger.One << 61) - 1, [0], [0]));
    }
}
