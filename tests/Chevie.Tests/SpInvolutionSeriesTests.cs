using System.Text.Json;
using static Chevie.Tests.SymbolicFixture;

namespace Chevie.Tests;

public class SpInvolutionSeriesTests
{
    private sealed record Factor(string Character, int Degree, int Sign, int[] Partition);
    private sealed record Positive(int Rank, int Index, int[][] Rows);
    private sealed record Quadratic(string Orbit, string[] Exponent);
    private sealed record Term(JsonElement[] Coefficient, SpTorusFixture.Power[][] Arguments, Quadratic[] Quadratic);
    private sealed record Branch(int QMod4, int CoreCentralSign, Term[] Terms);
    private sealed record Sample(int Dimension, SpTorusFixture.Factor[] Primary, SpTorusFixture.Block[] SelfDual,
        string TypeName, Factor[] Factors, Positive? Positive, int[][] Negative, int Rank, int WittSign,
        string[] Degree, Branch[] Branches);

    private static readonly Sample[] Samples = Read<Sample>("sp-involution-series.json");
    public static TheoryData<int> Cases => new(Enumerable.Range(0, Samples.Length));

    [Theory]
    [MemberData(nameof(Cases))]
    public void MatchesBothResiduesAndEveryOrderedArgument(int index)
    {
        var s = Samples[index];
        var label = SpTorusFixture.ClassOf(s.Dimension, s.Primary, s.SelfDual);
        var negative = new SpUniformOrthogonalSymbol(s.Negative[0], s.Negative[1]);
        var positive = s.Positive is null ? null : new SpUniformResidual(s.Positive.Rank, s.Positive.Index);
        var row = new SpInvolutionSeriesExpression(label, negative,
            s.Factors.Select(f => new SpCharacterFactor(f.Character, f.Degree, f.Sign, f.Partition)).ToArray(), positive);
        Assert.Equal(s.TypeName, row.Class.TypeName);
        Assert.Same(positive, row.Positive);
        Assert.Equal(s.Rank, row.Negative.Rank);
        Assert.Equal(s.WittSign, row.Negative.WittSign);
        Assert.Equal(s.Negative[0], row.Negative.Upper);
        Assert.Equal(s.Negative[1], row.Negative.Lower);
        Assert.Equal(s.Factors.Select(f => f.Character), row.Factors.Select(f => f.Character));
        Assert.Equal(Polynomial(s.Degree), row.Degree);
        Assert.Equal(new[] { 1, 3 }, row.Branches.Select(b => b.QMod4));
        for (var i = 0; i < 2; i++)
        {
            var actual = row.Branches[i];
            var expected = s.Branches[i];
            Assert.Equal(expected.QMod4, actual.QMod4);
            Assert.Equal(expected.CoreCentralSign, actual.CoreCentralSign);
            Assert.Equal(expected.Terms.Length, actual.Terms.Count);
            for (var j = 0; j < expected.Terms.Length; j++)
            {
                var term = actual.Terms[j];
                var reference = expected.Terms[j];
                CheckCoefficient(reference.Coefficient, term, actual.QMod4);
                Assert.Equal(reference.Quadratic.Select(p => new SpQuadraticPower(p.Orbit, Polynomial(p.Exponent))),
                    term.QuadraticPowers);
                Assert.Equal(reference.Arguments.Length, term.Arguments.Count);
                for (var k = 0; k < reference.Arguments.Length; k++)
                    Assert.Equal(reference.Arguments[k].Select(p => p.Value()), term.Arguments[k]);
            }
        }
    }

    // TsChevie gives sparse powers of v = sqrt(q) in the basis 1, i.
    private static void CheckCoefficient(JsonElement[] canonical, SpInvolutionTerm term, int residue)
    {
        var rational = LaurentPolynomial.Zero;
        var gauss = LaurentPolynomial.Zero;
        foreach (var entry in canonical)
        {
            var power = entry[0].GetInt32();
            var imaginary = power % 2 == 1 && residue == 3;
            Assert.Equal("0", entry[1][imaginary ? 0 : 1].GetString());
            var value = Rational.Parse(entry[1][imaginary ? 1 : 0].GetString()!);
            var monomial = new LaurentPolynomial([value], power / 2);
            if (power % 2 == 0) rational += monomial;
            else gauss += monomial;
        }
        Assert.Equal(rational, term.RationalPart);
        Assert.Equal(gauss, term.GaussCoefficient);
    }

    [Fact]
    public void TransposingTheSymbolTransportsTheRationalComponent()
    {
        SpInvolutionSeriesExpression Value(int upper, int lower, string plus) => new(
            new SpJordanClass(4, [new(1, 1, 1)], new SpSelfDualBlock(1, 1, plus)),
            new SpUniformOrthogonalSymbol([upper], [lower]), []);
        var original = Value(2, 0, "2(11)");
        var conjugate = Value(0, 2, "2(11)");
        var transported = Value(0, 2, "2(2)");
        Assert.Equal(original.Degree, conjugate.Degree);
        for (var i = 0; i < 2; i++)
        {
            var a = Assert.Single(original.Branches[i].Terms);
            var b = Assert.Single(conjugate.Branches[i].Terms);
            var c = Assert.Single(transported.Branches[i].Terms);
            Assert.Equal(a.RationalPart, b.RationalPart);
            Assert.False(a.GaussCoefficient.IsZero);
            Assert.Equal(a.GaussCoefficient, -b.GaussCoefficient);
            Assert.Equal(a.GaussCoefficient, c.GaussCoefficient);
            Assert.Equal(a.RationalPart, c.RationalPart);
            Assert.Equal(a.QuadraticPowers, c.QuadraticPowers);
        }
    }

    [Fact]
    public void RejectsMalformedSymbolsAndUnsupportedFamilies()
    {
        Assert.Throws<ArgumentException>(() => new SpUniformOrthogonalSymbol([2], []));
        Assert.Throws<ArgumentException>(() => new SpUniformOrthogonalSymbol([0], [0]));
        Assert.Throws<ArgumentException>(() => new SpUniformOrthogonalSymbol([0, 0], []));
        Assert.Throws<ArgumentException>(() => new SpUniformOrthogonalSymbol([2, 1], []));
        Assert.Throws<ArgumentException>(() => new SpUniformOrthogonalSymbol([-1], [1]));
        Assert.Throws<NotSupportedException>(() => new SpUniformOrthogonalSymbol([0, 1], [2, 3]));
        var label = new SpJordanClass(4, [new(1, 1, 2)]);
        Assert.Throws<ArgumentException>(() => new SpInvolutionSeriesExpression(label, new([3], [0]), []));
        Assert.Throws<ArgumentException>(() => new SpInvolutionSeriesExpression(label, new([1], [0]), []));
    }

    [Fact]
    public void ChecksSeparateMarksSnapshotsAndExpansionLimits()
    {
        var label = new SpJordanClass(4, [new(1, 1, 1)], new SpSelfDualBlock(1, 1, "2(11)"));
        int[] top = [1];
        var symbol = new SpUniformOrthogonalSymbol(top, [0]);
        top[0] = 0;
        SpCharacterFactor[] factors = [new("eta", 1, 1, 1)];
        var row = new SpInvolutionSeriesExpression(label, symbol, factors);
        factors[0] = new("other", 1, 1, 1);
        Assert.Equal(1, row.Negative.Upper[0]);
        Assert.Equal("eta", row.Factors[0].Character);
        row.ValidateParameters(5, [new(1, 4)], [1]);
        Assert.Throws<ArgumentException>(() => row.ValidateParameters(5, [new(1, 4)], [2]));
        Assert.Throws<ArgumentException>(() => row.ValidateParameters(5, [new(1, 6)], [1]));
        Assert.Throws<ArgumentOutOfRangeException>(() => row.ValidateParameters(4, [new(1, 3)], [1]));
        Assert.Throws<ArgumentOutOfRangeException>(() =>
            new SpInvolutionSeriesExpression(label, symbol, factors, maximumTerms: 0));
        Assert.Throws<InvalidOperationException>(() =>
            new SpInvolutionSeriesExpression(label, symbol, factors, maximumTerms: 3));
    }
}
