using System.Text.Json;
using static Chevie.Tests.SymbolicFixture;

namespace Chevie.Tests;

public class SpInvolutionSeriesTests
{
    private sealed record Factor(string Character, int Degree, int Sign, int[] Partition);
    private sealed record Positive(int Rank, int Index, int[][] Rows, string? RowName);
    private sealed record Quadratic(string Orbit, string[] Exponent);
    private sealed record Term(JsonElement[] Coefficient, SpTorusFixture.Power[][] Arguments, Quadratic[] Quadratic);
    private sealed record Branch(int QMod4, int CoreCentralSign, Term[] Terms);
    private sealed record Sample(int Dimension, SpTorusFixture.Factor[] Primary, SpTorusFixture.Block[] SelfDual,
        string TypeName, Factor[] Factors, Positive? Positive, int[][] Negative, int Rank, int WittSign,
        string[] Degree, Branch[] Branches);

    private static readonly Sample[] Uniform = Read<Sample>("sp-involution-series.json");
    private static readonly Sample[] Samples = [.. Uniform, .. Read<Sample>("sp-nonuniform-orthogonal.json"),
        .. Read<Sample>("sp-combined-symbols.json")];
    public static TheoryData<int> Cases => new(Enumerable.Range(0, Samples.Length));

    [Theory]
    [MemberData(nameof(Cases))]
    public void MatchesBothResiduesAndEveryOrderedArgument(int index)
    {
        var s = Samples[index];
        var label = SpTorusFixture.ClassOf(s.Dimension, s.Primary, s.SelfDual);
        SpResidualCharacter? positive = s.Positive switch
        {
            null => null,
            { RowName: null } p => new SpUniformResidual(p.Rank, p.Index),
            var p => new SpResidualCharacter(p.Rank, p.Index)
        };
        var factors = s.Factors.Select(f => new SpCharacterFactor(f.Character, f.Degree, f.Sign, f.Partition)).ToArray();
        SpOrthogonalCharacterExpression row = index < Uniform.Length
            ? new SpInvolutionSeriesExpression(label, new(s.Negative[0], s.Negative[1]), factors, (SpUniformResidual?)positive)
            : new SpOrthogonalCharacterExpression(label, new(s.Negative[0], s.Negative[1]), factors, positive);
        Assert.Equal(s.Negative[0].Except(s.Negative[1]).Count() + s.Negative[1].Except(s.Negative[0]).Count() <= 2,
            row.NegativeSymbol.IsUniform);
        Assert.Equal(s.TypeName, row.Class.TypeName);
        Assert.Same(positive, row.PositiveCharacter);
        Assert.Same(positive as SpUniformResidual, row.Positive);
        if (s.Positive?.RowName is string expectedName)
        {
            Assert.Equal(expectedName, row.PositiveCharacter!.RowName);
            Assert.False(row.PositiveCharacter.IsUniform);
        }
        Assert.Equal(s.Rank, row.NegativeSymbol.Rank);
        Assert.Equal(s.WittSign, row.NegativeSymbol.WittSign);
        Assert.Equal(s.Negative[0], row.NegativeSymbol.Upper);
        Assert.Equal(s.Negative[1], row.NegativeSymbol.Lower);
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

    // On (6,4,2), the product of the first and last component signs
    // selects height three. Here it requires a = 1 and b = 2 together.
    [Fact]
    public void BothFourierCorrectionsContributeToTheMixedClass()
    {
        var positive = new SpResidualCharacter(2, 5);
        var negative = new SpOrthogonalSymbol([0, 1, 2], [3]);
        LaurentPolynomial[] rational = [0, 0], gauss = [0, 0];
        string[] components = ["11", "2"];
        foreach (var first in components)
        foreach (var middle in components)
        foreach (var last in components)
        {
            var label = new SpJordanClass(14, [new(1, 1, 1)],
                new SpSelfDualBlock(1, 6, $"642({first},{middle},{last})"));
            var row = new SpOrthogonalCharacterExpression(label, negative, [new("eta", 1, 1, 1)], positive);
            row.ValidateParameters(5, [new(1, 4)], [1]);
            var sign = first == last ? 1 : -1;
            for (var i = 0; i < 2; i++)
            {
                var term = Assert.Single(row.Branches[i].Terms, t =>
                    t.Arguments[0] is [{ Orbit: "x1", Exponent: 1 }] && t.QuadraticPowers.Count == 0);
                rational[i] += sign * term.RationalPart;
                gauss[i] += sign * term.GaussCoefficient;
            }
        }
        var correction = LaurentPolynomial.Variable.Pow(7);
        Assert.Equal(new[] { correction, -correction }, rational);
        Assert.All(gauss, g => Assert.True(g.IsZero));
    }

    [Fact]
    public void ChecksThePositiveRankAndFamilyBoundBeforeMatching()
    {
        var positive = new SpResidualCharacter(6, 85);
        var negative = new SpOrthogonalSymbol([1], [0]);
        var label = new SpJordanClass(14, [], new(1, 6, "642(11,11,11)"), new(-1, 1, "2(2)"));
        Assert.Throws<InvalidOperationException>(() =>
            new SpOrthogonalCharacterExpression(label, negative, [], positive, maximumTerms: 15));
        Assert.Throws<ArgumentException>(() =>
            new SpOrthogonalCharacterExpression(label, negative, [new("eta", 1, 1, 1)], positive));
        Assert.Throws<ArgumentException>(() =>
            new SpOrthogonalCharacterExpression(label, new([2], [0]), [], positive));
    }

    // Project the full ordered family onto the two outer Fourier columns.
    // Their signed half-defects ±2 require local ranks (1,3) and (3,1).
    [Theory]
    [InlineData(true, "+-+--+-++-+--+-+", -1)]
    [InlineData(false, "++--++----++--++", 1)]
    public void RecoversTheHeightTwoCorrection(bool largePlus, string signs, int sign)
    {
        var label = largePlus
            ? new SpJordanClass(8, [], new(1, 3, "42(11,11)"), new(-1, 1, "2(2)"))
            : new SpJordanClass(8, [], new(1, 1, "2(11)"), new(-1, 3, "42(11,11)"));
        LaurentPolynomial[] rational = [0, 0], gauss = [0, 0];
        var entries = Enumerable.Range(0, 4);
        for (var mask = 0; mask < 16; mask++)
        {
            var upper = entries.Where(i => (mask & (8 >> i)) == 0).ToArray();
            var lower = entries.Except(upper).ToArray();
            var row = new SpOrthogonalCharacterExpression(label, new(upper, lower), []);
            var weight = new Rational(signs[mask] == '+' ? 1 : -1, 4);
            for (var i = 0; i < 2; i++)
            foreach (var term in row.Branches[i].Terms)
            {
                rational[i] += weight * term.RationalPart;
                gauss[i] += weight * term.GaussCoefficient;
            }
        }
        var correction = sign * LaurentPolynomial.Variable.Pow(3);
        Assert.Equal(new[] { correction, -correction }, rational);
        Assert.All(gauss, g => Assert.True(g.IsZero));
    }

    [Fact]
    public void PreservesTheOrderedSymbolAndBoundsTheFullFamily()
    {
        var label = new SpJordanClass(8, [], new(1, 3, "42(11,11)"), new(-1, 1, "2(2)"));
        int[] upper = [0, 1, 2];
        var symbol = new SpOrthogonalSymbol(upper, [3]);
        upper[2] = 3;
        Assert.Equal(2, symbol.Upper[2]);
        Assert.Equal(-1, symbol.WittSign);
        Assert.False(symbol.IsUniform);
        Assert.Throws<InvalidOperationException>(() =>
            new SpOrthogonalCharacterExpression(label, symbol, [], maximumTerms: 15));
        var row = new SpOrthogonalCharacterExpression(label, symbol, []);
        var transpose = new SpOrthogonalCharacterExpression(label, new([3], [0, 1, 2]), []);
        var q = LaurentPolynomial.Variable;
        for (var i = 0; i < 2; i++)
        {
            var a = Assert.Single(row.Branches[i].Terms);
            var b = Assert.Single(transpose.Branches[i].Terms);
            Assert.Equal((i == 0 ? 1 : -1) * (q + q.Pow(3)), 4 * a.RationalPart);
            Assert.Equal(-q, 2 * a.GaussCoefficient);
            Assert.Equal(a.RationalPart, b.RationalPart);
            Assert.Equal(a.GaussCoefficient, -b.GaussCoefficient);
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
        Assert.Same(symbol, row.Negative);
        Assert.Same(row.Negative, row.NegativeSymbol);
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
