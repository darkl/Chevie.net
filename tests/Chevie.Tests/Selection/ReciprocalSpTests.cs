using System.Numerics;
using static Chevie.Tests.SymbolicFixture;

namespace Chevie.Tests;

public class ReciprocalSpTests
{
    private sealed record Monomial(int TwicePower, Exact Coefficient);
    private sealed record Quadratic(string Orbit, string[] Exponent);
    private sealed record Term(Monomial[] Coefficient, SpTorusFixture.Power[][] Arguments, Quadratic[] Quadratic);
    private sealed record Branch(int? Residue, int? CoreSign, Term[] Terms);
    private sealed record Result(Exact A, Exact B, string Radicand);
    private sealed record Sample(string CharacterId, string ClassId, int FieldSize, int[] Character,
        Dictionary<string, string> Eigenvalues, string[] Degree, Branch[] Branches, Result Result);
    private static readonly Sample[] Samples = Read<Sample>("reciprocal-sp-values.json");
    public static TheoryData<int> Cases => new(Enumerable.Range(0, Samples.Length));

    [Theory]
    [MemberData(nameof(Cases))]
    public void SelectsTheOrderedSpExpressionAndSpecializesEveryMark(int index)
    {
        var s = Samples[index];
        var selector = OrdinaryCharacterSelector.Sp(2);
        var x = selector.Expression(s.CharacterId, s.ClassId);
        Assert.Equal(Polynomial(s.Degree), x.Degree);
        if (x.Levi is { } levi)
        {
            var b = Assert.Single(s.Branches);
            Assert.Null(b.Residue);
            Assert.Equal(b.Terms.Length, levi.Terms.Count);
            foreach (var (t, term) in b.Terms.Zip(levi.Terms))
                CheckTerm(t, term.Coefficient, LaurentPolynomial.Zero, term.Arguments, [], false);
        }
        else
        {
            var actual = x.Orthogonal!.Branches;
            Assert.Equal(s.Branches.Length, actual.Count);
            foreach (var (b, branch) in s.Branches.Zip(actual))
            {
                Assert.Equal(b.Residue, branch.QMod4);
                Assert.Equal(b.CoreSign, branch.CoreCentralSign);
                Assert.Equal(b.Terms.Length, branch.Terms.Count);
                foreach (var (t, term) in b.Terms.Zip(branch.Terms))
                    CheckTerm(t, term.RationalPart, term.GaussCoefficient, term.Arguments,
                        term.QuadraticPowers, b.Residue == 3);
            }
        }

        var point = s.Eigenvalues.ToDictionary(p => p.Key, p => Rational.Parse(p.Value));
        var (degree, value) = selector.Specialize(s.CharacterId, s.ClassId, s.FieldSize, point,
            s.Character.Select(k => (BigInteger)k).ToArray());
        Assert.Equal(x.Degree.Evaluate(s.FieldSize), new Rational(degree));
        Assert.Equal(s.Result.A.Number(), value.Constant);
        Assert.Equal(s.Result.B.Number(), value.RadicalCoefficient);
        Assert.Equal(long.Parse(s.Result.Radicand), value.Radicand);
    }

    private static void CheckTerm(Term t, LaurentPolynomial a, LaurentPolynomial b,
        IReadOnlyList<IReadOnlyList<SpDeterminantPower>> arguments, IReadOnlyList<SpQuadraticPower> powers, bool imaginary)
    {
        var expected = t.Coefficient.ToDictionary(m => m.TwicePower, m => m.Coefficient.Number());
        var unit = imaginary ? Cyclotomic.RootOfUnity(4) : Cyclotomic.One;
        for (var j = 0; j <= Math.Max(a.Degree, b.Degree); j++)
        {
            if (!a[j].IsZero) { Assert.Equal<Cyclotomic>(a[j], expected[2 * j]); expected.Remove(2 * j); }
            if (!b[j].IsZero) { Assert.Equal(b[j] * unit, expected[2 * j + 1]); expected.Remove(2 * j + 1); }
        }
        Assert.Empty(expected);
        Assert.Equal(t.Arguments.Length, arguments.Count);
        foreach (var (input, product) in t.Arguments.Zip(arguments)) Assert.Equal(input.Select(p => p.Value()), product);
        Assert.Equal(t.Quadratic.Select(p => new SpQuadraticPower(p.Orbit, Polynomial(p.Exponent))), powers);
    }

    [Fact]
    public void RejectsIncorrectSignedReturnsCollisionsAndStaleIds()
    {
        var sp = OrdinaryCharacterSelector.Sp(2);
        var s = Samples[0];
        var r = s.CharacterId;
        var c = s.ClassId;
        void Apply(Rational second, int k, string name = "x2") =>
            sp.Specialize(r, c, 7, new Dictionary<string, Rational> { ["x1"] = new(1, 6), [name] = second }, [1, k]);
        Assert.Throws<ArgumentException>(() => Apply(new(5, 6), 2));
        Assert.Throws<ArgumentException>(() => Apply(new(1, 8), 2));
        Assert.Throws<ArgumentException>(() => Apply(new(1, 3), 5));
        Assert.Throws<ArgumentException>(() => Apply(new(1, 3), 2, "X2"));
        Assert.Throws<ArgumentException>(() => sp.Expression(r, c + "x"));
        Assert.Throws<InvalidOperationException>(() => OrdinaryCharacterSelector.Sp(2, 1).Expression(r, c));
    }
}
