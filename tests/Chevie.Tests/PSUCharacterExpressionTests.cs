using System.Numerics;
using System.Text.Json;

namespace Chevie.Tests;

public class PSUCharacterExpressionTests
{
    private sealed record Row(string Character, int Degree, int[] Partition);
    private sealed record Primary(string Orbit, int Degree, int[] Partition);
    private sealed record Term(string[] Coefficient, GUNormPower[][] Arguments);
    private sealed record ExactValue(int Order, string[] Coefficients);
    private sealed record Accepted(int[] Exponents, ExactValue Value, ExactValue[] Theta);
    private sealed record Sample(Row[] Factors, Primary[] Primary, int Power, int Q, string[] Phases,
        int Center, Accepted[] Values, int[][] Nontrivial, int[][] Split, string[] Degree, Term[] Terms);

    private static readonly Sample[] Samples = JsonSerializer.Deserialize<Sample[]>(
        File.ReadAllText(Path.Combine(AppContext.BaseDirectory, "Fixtures", "psu-ordinary.json")),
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
        var label = new GUJordanClass(n, s.Primary.Select(p =>
            new GUPrimary(p.Orbit, p.Degree, p.Partition)).ToArray());
        var row = s.Factors.Select(f => new GUCharacterFactor(f.Character, f.Degree, f.Partition)).ToArray();
        var su = new SUCharacterExpression(label, row, s.Power);
        var phases = s.Phases.Select(Rational.Parse).ToArray();
        Assert.Equal(s.Center, (int)BigInteger.GreatestCommonDivisor(n, s.Q + 1));
        Assert.Equal(s.Power, su.LabelPower);
        foreach (var input in s.Values)
        {
            var expected = Exact(input.Value);
            var exponents = Exponents(input.Exponents);
            var value = su.IrreduciblePSUValue(s.Q, phases, exponents);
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

            var theta = input.Theta.Select(Exact).ToArray();
            for (var k = 0; k < s.Center; k++)
            {
                var translated = phases.Select(x => x + new Rational(k, s.Center)).ToArray();
                var lift = su.IrreduciblePSUValue(s.Q, translated, exponents);
                Assert.Equal(expected, Evaluate(s, translated, exponents, lift.Terms, theta));
            }
            var twist = exponents.Select((x, i) => x + su.DeterminantTwist[i].Evaluate(s.Q).Numerator).ToArray();
            var twisted = su.IrreduciblePSUValue(s.Q, phases, twist);
            Assert.Equal(expected, Evaluate(s, phases, twist, twisted.Terms, theta));
        }
        foreach (var bad in s.Nontrivial)
        {
            var exponents = Exponents(bad);
            Assert.Equal(1, su.RestrictionIndex(s.Q, exponents));
            su.IrreducibleValue(s.Q, phases, exponents);
            Assert.Throws<ArgumentException>("exponents", () => su.IrreduciblePSUValue(s.Q, phases, exponents));
        }
        foreach (var split in s.Split)
            Assert.Throws<NotSupportedException>(() => su.IrreduciblePSUValue(s.Q, phases, Exponents(split)));
    }

    private static Cyclotomic Exact(ExactValue value) =>
        new(value.Order, value.Coefficients.Select(Rational.Parse));

    // Check every character product before summing. An inverse conjugate acts
    // on the supplied phase before the norm, and the outer power acts after it.
    private static Cyclotomic Evaluate(Sample s, Rational[] phases, BigInteger[] exponents,
        IReadOnlyList<GUCharacterTerm> terms, Cyclotomic[] expected)
    {
        var byName = s.Primary.Select((p, i) => (p.Orbit, Phase: phases[i])).ToDictionary(x => x.Orbit, x => x.Phase);
        BigInteger Power(long degree) => BigInteger.Pow(s.Q, checked((int)degree));

        Assert.Equal(expected.Length, terms.Count);
        var sum = Cyclotomic.Zero;
        for (var i = 0; i < terms.Count; i++)
        {
            var term = terms[i];
            var phase = Rational.Zero;
            for (var j = 0; j < term.Arguments.Count; j++)
                foreach (var p in term.Arguments[j])
                {
                    var x = byName[p.Orbit];
                    if (p.InverseConjugatePower != 0) x *= -Power(p.InverseConjugatePower);
                    var norm = (Power(p.FieldDegree) - 1) / (Power(p.NormDegree) - 1);
                    phase += x * norm * Power(p.FrobeniusPower) * p.Exponent * exponents[j];
                }
            var root = Cyclotomic.RootOfUnity((int)phase.Denominator).Pow((int)(phase.Numerator % phase.Denominator));
            Assert.Equal(expected[i], root);
            sum += root * term.Coefficient.Evaluate(s.Q);
        }
        return sum;
    }

    [Fact]
    public void UsesTheSUCenterAndTheOriginalEvenPeriodExponent()
    {
        var label = new GUJordanClass(3, new GUPrimary("x", 1, 1), new GUPrimary("y", 2, 1));
        GUCharacterFactor[] row = [new("a", 1, 1), new("b", 2, 1)];
        var su = new SUCharacterExpression(label, row);
        Assert.Equal(1, su.ClassSplittingIndex(5));
        Rational[] phases = [new(1, 6), new(1, 24)];
        // The SU center has order three. The GU center has order six.
        Assert.Equal(2, su.IrreduciblePSUValue(5, phases, [2, 1]).Terms.Count);
        Assert.Throws<ArgumentException>(() => su.IrreduciblePSUValue(5, phases, [1, 1]));
        var pgu = new PGUCharacterExpression(label, row, scalarOrder: 1);
        Assert.Throws<ArgumentException>(() => pgu.ValidateCharacterExponents(5, [2, 1]));
    }

    [Fact]
    public void RequiresValidClassAndDualLabelsBeforeDescent()
    {
        var label = new GUJordanClass(2, new GUPrimary("b", 2, 1));
        GUCharacterFactor[] row = [new("eta", 2, 1)];
        var su = new SUCharacterExpression(label, row);
        Assert.Throws<ArgumentException>(() => su.IrreduciblePSUValue(7, [new(1, 12)], [2]));
        Assert.Throws<ArgumentException>(() => su.IrreduciblePSUValue(7, [new(1, 6)], [6]));
        Assert.Throws<ArgumentException>(() => su.IrreduciblePSUValue(7, [new(1, 6)], []));
        var outside = new SUCharacterExpression(label, row, labelPower: 1);
        Assert.Throws<ArgumentOutOfRangeException>(() => outside.IrreduciblePSUValue(7, [new(1, 6)], [2]));
    }
}
