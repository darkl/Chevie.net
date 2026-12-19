using System.Numerics;
using System.Text.Json;

namespace Chevie.Tests;

public class SLCharacterExpressionTests
{
    private sealed record Row(string Character, int Degree, int[] Partition);
    private sealed record Primary(string Orbit, int Degree, int[] Partition);
    private sealed record Term(string[] Coefficient, GLNormPower[][] Arguments);
    private sealed record Restriction(int[] Exponents, int Index);
    private sealed record Sample(Row[] Factors, Primary[] Primary, int Power, int Order, int Q,
        string[] Phases, string[][] RejectedPhases, Restriction[] Restrictions, int[][] Invalid,
        string[][] Twist, string[] Degree, Term[] Terms);

    private static readonly Sample[] Samples = JsonSerializer.Deserialize<Sample[]>(
        File.ReadAllText(Path.Combine(AppContext.BaseDirectory, "Fixtures", "sl-ordinary.json")),
        new JsonSerializerOptions { PropertyNamingPolicy = JsonNamingPolicy.CamelCase })!;

    public static TheoryData<int> Cases => new(Enumerable.Range(0, Samples.Length));

    private static LaurentPolynomial Polynomial(string[] coefficients) => new(coefficients.Select(Rational.Parse));
    private static BigInteger[] Exponents(int[] values) => values.Select(x => new BigInteger(x)).ToArray();

    [Theory]
    [MemberData(nameof(Cases))]
    public void MatchesMarkedClassesAndIndividualRestrictions(int index)
    {
        var s = Samples[index];
        var n = s.Primary.Sum(p => p.Degree * p.Partition.Sum());
        var label = new GLJordanClass(n, s.Primary.Select(p =>
            new GLPrimary(p.Orbit, p.Degree, p.Partition)).ToArray());
        var row = s.Factors.Select(f => new GLCharacterFactor(f.Character, f.Degree, f.Partition)).ToArray();
        var expression = new SLCharacterExpression(label, row, s.Power);
        Assert.Same(label, expression.Lift.Class);
        Assert.Equal(s.Power, expression.LabelPower);
        Assert.Equal(s.Order, expression.ClassSplittingIndex(s.Q));
        Assert.Equal(s.Twist.Select(Polynomial), expression.DeterminantTwist);
        var phases = s.Phases.Select(Rational.Parse).ToArray();

        foreach (var restriction in s.Restrictions)
        {
            var exponents = Exponents(restriction.Exponents);
            Assert.Equal(restriction.Index, expression.RestrictionIndex(s.Q, exponents));
            if (restriction.Index > 1)
            {
                Assert.Throws<NotSupportedException>(() => expression.IrreducibleValue(s.Q, phases, exponents));
                continue;
            }
            var value = expression.IrreducibleValue(s.Q, phases, exponents);
            Assert.Same(expression.Lift.Terms, value.Terms);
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
        }

        var valid = Exponents(s.Restrictions.First(r => r.Index == 1).Exponents);
        foreach (var bad in s.RejectedPhases)
            Assert.Throws<ArgumentException>(() =>
                expression.IrreducibleValue(s.Q, bad.Select(Rational.Parse).ToArray(), valid));
        foreach (var bad in s.Invalid)
            Assert.Throws<ArgumentException>(() => expression.IrreducibleValue(s.Q, phases, Exponents(bad)));
        var outside = new SLCharacterExpression(label, row, s.Order);
        Assert.Throws<ArgumentOutOfRangeException>(() => outside.IrreducibleValue(s.Q, phases, valid));
    }

    [Fact]
    public void ClassSplittingAndCharacterSplittingAreIndependent()
    {
        var label = new GLJordanClass(2, new GLPrimary("x", 1, 2));
        var expression = new SLCharacterExpression(label, [new("eta", 2, 1)], labelPower: 1);
        Assert.Equal(2, expression.ClassSplittingIndex(3));
        Assert.Equal(1, expression.ClassSplittingIndex(4));
        Assert.Equal(1, expression.RestrictionIndex(3, [1]));
        Assert.Equal(2, expression.RestrictionIndex(3, [2]));
        Assert.Equal((LaurentPolynomial)(-1), Assert.Single(expression.IrreducibleValue(3, [0], [1]).Terms).Coefficient);
        Assert.Throws<NotSupportedException>(() => expression.IrreducibleValue(3, [0], [2]));
        Assert.Throws<ArgumentOutOfRangeException>(() => expression.IrreducibleValue(4, [0], [1]));
    }

    [Fact]
    public void StabilizerPreservesPartitionsEvenWhenTheirSizesAgree()
    {
        var label = new GLJordanClass(4, new GLPrimary("x", 1, 4));
        var equal = new SLCharacterExpression(label, [new("v", 1, 2), new("u", 1, 2)]);
        var distinct = new SLCharacterExpression(label, [new("v", 1, 2), new("u", 1, 1, 1)]);
        Assert.Equal(2, equal.RestrictionIndex(5, [0, 2]));
        Assert.Equal(2, equal.RestrictionIndex(5, [2, 0]));
        Assert.Equal(1, distinct.RestrictionIndex(5, [0, 2]));
        Assert.Equal(4, distinct.ClassSplittingIndex(5));
    }

    [Fact]
    public void ChecksLabelInputsAndLiftBudget()
    {
        var label = new GLJordanClass(2, new GLPrimary("b", 2, 1));
        GLCharacterFactor[] row = [new("eta", 2, 1)];
        Assert.Throws<ArgumentOutOfRangeException>(() => new SLCharacterExpression(label, row, -1));
        Assert.Throws<ArgumentNullException>(() => new SLCharacterExpression(null!, row));
        Assert.Throws<ArgumentNullException>(() => new SLCharacterExpression(label, null!));
        Assert.Throws<InvalidOperationException>(() => new SLCharacterExpression(label, row, maximumTerms: 1));
        var expression = new SLCharacterExpression(label, row);
        Assert.Throws<ArgumentNullException>(() => expression.IrreducibleValue(3, null!, [1]));
        Assert.Throws<ArgumentNullException>(() => expression.RestrictionIndex(3, null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => expression.RestrictionIndex(1, [1]));
        Assert.Throws<ArgumentOutOfRangeException>(() => expression.RestrictionIndex(6, [1]));
        Assert.Throws<ArgumentOutOfRangeException>(() => expression.ClassSplittingIndex(BigInteger.One << 53));
        Assert.Throws<NotSupportedException>(() => ((IList<LaurentPolynomial>)expression.DeterminantTwist).Clear());
    }
}
