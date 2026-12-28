using System.Numerics;
using static Chevie.Tests.SymbolicFixture;

namespace Chevie.Tests;

public class SOOddCharacterTests
{
    private sealed record Power(string Orbit, string[] Exponent);
    private sealed record Term(string[] Coefficient, SpTorusFixture.Power[][] Arguments, Power[] Powers);
    private sealed record Branch(int? Residue, Term[] Terms);
    private sealed record Point(int FieldSize, string[] Character, Dictionary<string, string> Eigenvalues, string Degree, Exact Value);
    private sealed record Pair(string CharacterId, string ClassId, string Row, string Column,
        string[] Degree, Branch[] Branches, Point[] Points);
    private sealed record Catalog(int Rank, Pair[] Pairs);
    private static readonly Catalog[] Samples = Read<Catalog>("so-odd-values.json");
    [Theory]
    [InlineData(0)]
    [InlineData(1)]
    public void LowRankSelectorMatchesEveryOrderedCoefficientPhaseAndMarkedValue(int index) => CompareCatalog(index);

    [Theory]
    [InlineData(2)]
    [InlineData(3)]
    [InlineData(4)]
    public void NonuniformSelectorMatchesHigherRankFourierAndResidueCases(int index) => CompareCatalog(index);

    private static void CompareCatalog(int index)
    {
        var sample = Samples[index];
        var selector = OrdinaryCharacterSelector.SOOdd(sample.Rank);
        var seed = LaurentPolynomial.Zero;
        foreach (var p in sample.Pairs)
        {
            var expression = selector.Expression(p.CharacterId, p.ClassId);
            Assert.Equal(Polynomial(p.Degree), expression.Degree);
            if (sample.Rank == 6)
                seed += 4 * (p.Column.Contains("531(11,") ? 1 : -1) * Assert.Single(expression.Terms).Coefficient;
            Assert.Same(expression, selector.Expression(p.CharacterId, p.ClassId));
            var actual = expression.Branches;
            if (p.Branches[0].Residue is null)
            {
                Assert.Empty(actual);
                Check(p.Branches[0].Terms, expression.Terms, p.Row + " on " + p.Column);
            }
            else
            {
                Assert.Equal(p.Branches.Length, actual.Count);
                foreach (var (expected, b) in p.Branches.Zip(actual))
                {
                    Assert.Equal(expected.Residue, b.QMod4);
                    Check(expected.Terms, b.Terms, p.Row + " on " + p.Column);
                }
            }
            foreach (var point in p.Points)
            {
                var result = selector.Specialize(p.CharacterId, p.ClassId, point.FieldSize,
                    point.Eigenvalues.ToDictionary(k => k.Key, k => Rational.Parse(k.Value)),
                    point.Character.Select(BigInteger.Parse).ToArray());
                Assert.Equal(BigInteger.Parse(point.Degree), result.Degree);
                Assert.Equal(point.Value.Number(), result.Value);
                Assert.Equal(result.Value, result.Terms.Aggregate(Cyclotomic.Zero, (a, t) => a + t.Contribution));
            }
        }
        // Waldspurger's defect-five seed after the component-character projector.
        if (sample.Rank == 6) Assert.Equal(4 * LaurentPolynomial.Variable.Pow(5), seed);
    }

    private static void Check(Term[] expected, IReadOnlyList<SOOddCharacterTerm> actual, string context)
    {
        Assert.True(expected.Length == actual.Count, context + $" expected {expected.Length} terms, got {actual.Count}: " +
            string.Join(";", actual.Select(t => t.Coefficient + " " + string.Join("|", t.Arguments.Select(a => string.Join(",", a))))));
        foreach (var (a, b) in expected.Zip(actual))
        {
            Assert.Equal(Polynomial(a.Coefficient), b.Coefficient);
            Assert.Equal(a.Arguments.Length, b.Arguments.Count);
            foreach (var (x, y) in a.Arguments.Zip(b.Arguments)) Assert.Equal(x.Select(p => p.Value()), y);
            Assert.Equal(a.Powers.Select(p => new SpQuadraticPower(p.Orbit, Polynomial(p.Exponent))), b.QuadraticPowers);
        }
    }

    private sealed record NormCase(string[] Degree, Term[] Terms, Exact Value);

    [Fact]
    public void DirectRankEightInputNormalizesProductsOfGenuineNorms()
    {
        var expected = Assert.Single(Read<NormCase>("so-odd-norms.json"));
        var label = new SOOddJordanClass(17, [new(4, 1, 1, 1)], new(1, 0, "1"));
        var f = new SOOddCharacterExpression(label, [new("eta", 2, 1, 2, 2)]);
        Assert.Equal(Polynomial(expected.Degree), f.Degree);
        Check(expected.Terms, f.Terms, "rank-eight genuine determinant norms");
        Assert.Equal(expected.Value.Number(), f.Specialize(3, [new(1, 80)], [BigInteger.One]).Value);
    }

    [Fact]
    public void NonuniformLineLeviChangesBothFormalArguments()
    {
        var so = OrdinaryCharacterSelector.SOOdd(3);
        var row = so.Characters(limit: 200).Items.Single(r => r.Label == "(0,1,2 | ) +1[1]");
        var q = LaurentPolynomial.Variable;
        foreach (var (label, sign) in new[] { ("2,2(11)", 1), ("2,2(2)", -1) })
        {
            var c = so.Classes(limit: 200).Items.Single(c => c.Label == "+ 1 − split " + label + " +1[1]");
            var f = so.Expression(row.Id, c.Id);
            Assert.Equal(2, f.Terms.Count);
            Assert.All(f.Terms, t => Assert.Equal((sign * q - 1) * new Rational(1, 2), t.Coefficient));
            Assert.Equal(new[] { 1, -1 }, f.Terms.Select(t => t.Arguments[0].Single().Exponent));
        }
    }

    [Fact]
    public void GuardsBothMarkedDomainsEvenWhenTheValueVanishes()
    {
        var so = OrdinaryCharacterSelector.SOOdd(2);
        var r = so.Characters(limit: 1).Items.Single();
        var c = so.Classes(limit: 1).Items.Single();
        void Run(Rational x, int k, string name = "x2") => so.Specialize(r.Id, c.Id, 7,
            new Dictionary<string, Rational> { ["x1"] = new(1, 6), [name] = x }, [1, k]);
        Assert.Throws<ArgumentException>(() => Run(new(5, 6), 2));
        Assert.Throws<ArgumentException>(() => Run(new(1, 8), 2));
        Assert.Throws<ArgumentException>(() => Run(new(1, 3), 5));
        Assert.Throws<ArgumentException>(() => Run(new(1, 3), 2, "X2"));
        Assert.Throws<ArgumentException>(() => so.Expression(r.Id, c.Id + "x"));
        Assert.Throws<ArgumentException>(() => so.Expression(OrdinaryCharacterSelector.Sp(2).Characters().Items[0].Id, c.Id));
        Assert.Throws<InvalidOperationException>(() => so.Expression(r.Id, c.Id, maximumTerms: 1));
    }
}
