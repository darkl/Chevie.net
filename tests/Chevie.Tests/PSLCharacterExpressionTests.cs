using System.Numerics;
using System.Text.Json;

namespace Chevie.Tests;

public class PSLCharacterExpressionTests
{
    private sealed record Row(string Character, int Degree, int[] Partition);
    private sealed record Primary(string Orbit, int Degree, int[] Partition);
    private sealed record Term(string[] Coefficient, GLNormPower[][] Arguments);
    private sealed record ExactValue(int Order, string[] Coefficients);
    private sealed record Accepted(int[] Exponents, ExactValue Value);
    private sealed record Sample(Row[] Factors, Primary[] Primary, int Power, int Q, string[] Phases,
        int Center, Accepted[] Values, int[][] Nontrivial, int[][] Split, string[] Degree, Term[] Terms);

    private static readonly Sample[] Samples = JsonSerializer.Deserialize<Sample[]>(
        File.ReadAllText(Path.Combine(AppContext.BaseDirectory, "Fixtures", "psl-ordinary.json")),
        new JsonSerializerOptions { PropertyNamingPolicy = JsonNamingPolicy.CamelCase })!;

    public static TheoryData<int> Cases => new(Enumerable.Range(0, Samples.Length));

    private static LaurentPolynomial Polynomial(string[] coefficients) => new(coefficients.Select(Rational.Parse));
    private static BigInteger[] Exponents(int[] values) => values.Select(x => new BigInteger(x)).ToArray();

    [Theory]
    [MemberData(nameof(Cases))]
    public void MatchesMarkedValuesOnEveryCentralTranslate(int index)
    {
        var s = Samples[index];
        var n = s.Primary.Sum(p => p.Degree * p.Partition.Sum());
        var label = new GLJordanClass(n, s.Primary.Select(p =>
            new GLPrimary(p.Orbit, p.Degree, p.Partition)).ToArray());
        var row = s.Factors.Select(f => new GLCharacterFactor(f.Character, f.Degree, f.Partition)).ToArray();
        var sl = new SLCharacterExpression(label, row, s.Power);
        var phases = s.Phases.Select(Rational.Parse).ToArray();
        Assert.Equal(s.Center, (int)BigInteger.GreatestCommonDivisor(n, s.Q - 1));
        Assert.Equal(s.Power, sl.LabelPower);
        foreach (var input in s.Values)
        {
            var expected = new Cyclotomic(input.Value.Order, input.Value.Coefficients.Select(Rational.Parse));
            var exponents = Exponents(input.Exponents);
            var value = sl.IrreduciblePSLValue(s.Q, phases, exponents);
            Assert.Equal(Polynomial(s.Degree), value.Degree);
            Assert.Equal(s.Terms.Length, value.Terms.Count);
            for (var i = 0; i < s.Terms.Length; i++)
            {
                var term = value.Terms[i];
                Assert.Equal(Polynomial(s.Terms[i].Coefficient), term.Coefficient);
                Assert.Equal(s.Terms[i].Arguments.Length, term.Arguments.Count);
                for (var j = 0; j < term.Arguments.Count; j++)
                    Assert.Equal(s.Terms[i].Arguments[j], term.Arguments[j]);
            }

            for (var k = 0; k < s.Center; k++)
            {
                var translated = phases.Select(x => x + new Rational(k, s.Center)).ToArray();
                var lift = sl.IrreduciblePSLValue(s.Q, translated, exponents);
                Assert.Equal(expected, Evaluate(s, translated, exponents, lift.Terms));
            }
            var twist = exponents.Select((x, i) => x + sl.DeterminantTwist[i].Evaluate(s.Q).Numerator).ToArray();
            var twisted = sl.IrreduciblePSLValue(s.Q, phases, twist);
            Assert.Equal(expected, Evaluate(s, phases, twist, twisted.Terms));
        }
        foreach (var bad in s.Nontrivial)
        {
            var exponents = Exponents(bad);
            Assert.Equal(1, sl.RestrictionIndex(s.Q, exponents));
            sl.IrreducibleValue(s.Q, phases, exponents);
            Assert.Throws<ArgumentException>("exponents", () => sl.IrreduciblePSLValue(s.Q, phases, exponents));
        }
        foreach (var split in s.Split)
            Assert.Throws<NotSupportedException>(() => sl.IrreduciblePSLValue(s.Q, phases, Exponents(split)));
    }

    // Evaluate the formal arguments only in the tests. A norm from degree d to e
    // multiplies a supplied phase by (q^d - 1)/(q^e - 1).
    private static Cyclotomic Evaluate(Sample s, Rational[] phases, BigInteger[] exponents,
        IReadOnlyList<GLCharacterTerm> terms)
    {
        var byName = s.Primary.Select((p, i) => (p.Orbit, Phase: phases[i])).ToDictionary(x => x.Orbit, x => x.Phase);
        var sum = Cyclotomic.Zero;
        foreach (var term in terms)
        {
            var phase = Rational.Zero;
            for (var j = 0; j < term.Arguments.Count; j++)
                foreach (var p in term.Arguments[j])
                {
                    var norm = (BigInteger.Pow(s.Q, p.OrbitDegree) - 1) / (BigInteger.Pow(s.Q, p.NormDegree) - 1);
                    phase += byName[p.Orbit] * norm * BigInteger.Pow(s.Q, p.FrobeniusPower) * p.Exponent * exponents[j];
                }
            var root = Cyclotomic.RootOfUnity((int)phase.Denominator).Pow((int)(phase.Numerator % phase.Denominator));
            sum += root * term.Coefficient.Evaluate(s.Q);
        }
        return sum;
    }

    [Fact]
    public void UsesTheSLCenterEvenWhenTheAmbientClassDoesNotSplit()
    {
        var label = new GLJordanClass(2, new GLPrimary("b", 2, 1));
        GLCharacterFactor[] row = [new("eta", 2, 1)];
        var sl = new SLCharacterExpression(label, row);
        Assert.Equal(1, sl.ClassSplittingIndex(5));
        Rational[] phases = [new(1, 6)];
        Assert.Throws<ArgumentException>(() => sl.IrreduciblePSLValue(5, phases, [1]));
        Assert.Equal(2, sl.IrreduciblePSLValue(5, phases, [2]).Terms.Count);
        var pgl = new PGLCharacterExpression(label, row, scalarOrder: 1);
        Assert.Throws<ArgumentException>(() => pgl.ValidateCharacterExponents(5, [2]));
    }

    [Fact]
    public void RequiresValidClassAndDualLabelsBeforeDescent()
    {
        var label = new GLJordanClass(2, new GLPrimary("b", 2, 1));
        GLCharacterFactor[] row = [new("eta", 2, 1)];
        var sl = new SLCharacterExpression(label, row);
        Assert.Throws<ArgumentException>(() => sl.IrreduciblePSLValue(5, [new(1, 8)], [2]));
        Assert.Throws<ArgumentException>(() => sl.IrreduciblePSLValue(5, [new(1, 6)], [6]));
        Assert.Throws<ArgumentException>(() => sl.IrreduciblePSLValue(5, [new(1, 6)], []));
        var outside = new SLCharacterExpression(label, row, labelPower: 1);
        Assert.Throws<ArgumentOutOfRangeException>(() => outside.IrreduciblePSLValue(5, [new(1, 6)], [2]));
    }
}
