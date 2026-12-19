using System.Numerics;
using static Chevie.Tests.SymbolicFixture;

namespace Chevie.Tests;

public class SpSpecializationTests
{
    private sealed record Factor(string Character, int Degree, int Sign, int[] Partition);
    private sealed record Positive(int Rank, int CharacterIndex);
    private sealed record Result(Exact A, Exact? B, string? Radicand);
    private sealed record Term(string Coefficient, Exact Theta, Exact Contribution);
    private sealed record Mark(int Q, string[] Phases, int[] Exponents, bool Valid, string? Degree,
        Result? Value, Term[]? Terms);
    private sealed record Sample(int Dimension, SpTorusFixture.Factor[] Primary, SpTorusFixture.Block[] SelfDual,
        string TypeName, int[]? Word, Factor[] Factors, int[][]? Negative, Positive? Positive, Mark[] Marks);

    private static readonly Sample[] Samples = Read<Sample>("sp-specializations.json");
    public static TheoryData<int> Cases => new(Enumerable.Range(0, Samples.Length));

    [Theory]
    [MemberData(nameof(Cases))]
    public void MatchesExactMarkedValuesAndContributionOrder(int index)
    {
        var s = Samples[index];
        var label = SpTorusFixture.ClassOf(s.Dimension, s.Primary, s.SelfDual);
        Assert.Equal(s.TypeName, label.TypeName);
        var factors = s.Factors.Select(f => new SpCharacterFactor(f.Character, f.Degree, f.Sign, f.Partition)).ToArray();
        var positive = s.Positive is null ? null : new SpResidualCharacter(s.Positive.Rank, s.Positive.CharacterIndex);
        if (s.Negative is not null)
        {
            var row = new SpOrthogonalCharacterExpression(label, new(s.Negative[0], s.Negative[1]), factors, positive);
            foreach (var m in s.Marks)
            {
                var phases = m.Phases.Select(Rational.Parse).ToArray();
                var exponents = m.Exponents.Select(x => (BigInteger)x).ToArray();
                if (!m.Valid)
                {
                    Assert.Throws<ArgumentException>(() => row.Specialize(m.Q, phases, exponents));
                    continue;
                }
                var (degree, value) = row.Specialize(m.Q, phases, exponents);
                Assert.Equal(BigInteger.Parse(m.Degree!), degree);
                Assert.Equal(m.Value!.A.Number(), value.Constant);
                Assert.Equal(m.Value.B!.Number(), value.RadicalCoefficient);
                Assert.Equal(long.Parse(m.Value.Radicand!), value.Radicand);
            }
            return;
        }

        var levi = new SpLeviCharacterExpression(label, positive, factors);
        var regular = s.Word is null ? null
            : new SpRegularCharacterExpression(label, s.Word, factors.Select(f => f.Character).ToArray());
        foreach (var m in s.Marks)
        {
            var phases = m.Phases.Select(Rational.Parse).ToArray();
            var exponents = m.Exponents.Select(x => (BigInteger)x).ToArray();
            if (!m.Valid)
            {
                Assert.Throws<ArgumentException>(() => levi.Specialize(m.Q, phases, exponents));
                if (regular is not null)
                    Assert.Throws<ArgumentException>(() => regular.Specialize(m.Q, phases, exponents));
                continue;
            }
            var result = levi.Specialize(m.Q, phases, exponents);
            Assert.Equal(BigInteger.Parse(m.Degree!), result.Degree);
            Assert.Equal(m.Value!.A.Number(), result.Value);
            Assert.Equal(m.Terms!.Length, result.Terms.Count);
            for (var i = 0; i < result.Terms.Count; i++)
            {
                var expected = m.Terms[i];
                Assert.Equal(Rational.Parse(expected.Coefficient), result.Terms[i].Coefficient);
                Assert.Equal(expected.Theta.Number(), result.Terms[i].Theta);
                Assert.Equal(expected.Contribution.Number(), result.Terms[i].Contribution);
            }
            if (regular is null) continue;
            var toral = regular.Specialize(m.Q, phases, exponents);
            Assert.Equal(result.Degree, toral.Degree);
            Assert.Equal(result.Value, toral.Value);
            Assert.Equal(result.Terms, toral.Terms);
        }
    }

    [Fact]
    public void NormalizesTheOrderedGaussRootOverExtensionFields()
    {
        var label = new SpJordanClass(2, [], new SpSelfDualBlock(1, 1, "2(11)"));
        var row = new SpInvolutionSeriesExpression(label, new([1], [0]), []);
        var square = row.Specialize(25, [], []).Value;
        Assert.Equal(3, square.Constant);
        Assert.True(square.RadicalCoefficient.IsZero);
        Assert.Equal(1, square.Radicand);
        var cube = row.Specialize(27, [], []).Value;
        Assert.Equal(1, 2 * cube.Constant);
        Assert.Equal(-3 * Cyclotomic.RootOfUnity(4), 2 * cube.RadicalCoefficient);
        Assert.Equal(3, cube.Radicand);
    }

    [Fact]
    public void AppliesTheConductorLimitAfterReducingThePhase()
    {
        var q = BigInteger.Pow(3, 25);
        var row = new SpRegularCharacterExpression(new SpJordanClass(2, [new(1, 1, 1)]), [], ["eta"]);
        Rational[] marks = [new(1, q - 1)];
        Assert.Throws<OverflowException>(() => row.Specialize(q, marks, [1]));
        // The character has order 11, so only eleventh roots are required.
        var value = row.Specialize(q, marks, [(q - 1) / 11]);
        var root = Cyclotomic.RootOfUnity(11);
        Assert.Equal(root + root.Conjugate(), value.Value);
    }

    [Fact]
    public void ReducesLargeMarksAndChecksBothDomainsBeforeAnEmptySum()
    {
        var row = new SpRegularCharacterExpression(new SpJordanClass(2, [new(1, 1, 1)]), [], ["eta"]);
        var k = BigInteger.One << 120;
        var actual = row.Specialize(7, [new Rational(1, 6) - k], [6 * k - 1]);
        Assert.Equal(1, actual.Value);
        Assert.Equal(2, actual.Terms.Count);
        var miss = new SpRegularCharacterExpression(new SpJordanClass(2, [new(1, -1, 1)]), [], ["eta"]);
        Assert.Empty(miss.Terms);
        Assert.True(miss.Specialize(5, [new(1, 6)], [1]).Value.IsZero);
        Assert.Throws<ArgumentException>(() => miss.Specialize(5, [new(1, 4)], [1]));
        Assert.Throws<ArgumentException>(() => miss.Specialize(5, [new(1, 6)], [2]));
        Assert.Throws<ArgumentOutOfRangeException>(() => miss.Specialize(4, [], []));
    }
}
