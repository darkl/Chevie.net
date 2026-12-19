using System.Numerics;
using System.Text.Json;

namespace Chevie.Tests;

public class PGLCharacterExpressionTests
{
    private sealed record Row(string Character, int Degree, int[] Partition);
    private sealed record Primary(string Orbit, int Degree, int[] Partition);
    private sealed record Term(string[] Coefficient, GLNormPower[][] Arguments);
    private sealed record Sample(Row[] Factors, Primary[] Primary, int ScalarOrder, int[] Weights,
        string[] Modulus, string[] Degree, Term[] Terms, int Q, int[][] Accepted, int[][] Rejected);

    private static readonly Sample[] Samples = JsonSerializer.Deserialize<Sample[]>(
        File.ReadAllText(Path.Combine(AppContext.BaseDirectory, "Fixtures", "pgl-ordinary.json")),
        new JsonSerializerOptions { PropertyNamingPolicy = JsonNamingPolicy.CamelCase })!;

    public static TheoryData<int> Cases => new(Enumerable.Range(0, Samples.Length));

    private static LaurentPolynomial Polynomial(string[] coefficients) => new(coefficients.Select(Rational.Parse));

    [Theory]
    [MemberData(nameof(Cases))]
    public void MatchesProjectiveTermsAndCharacterConditions(int index)
    {
        var s = Samples[index];
        var n = s.Primary.Sum(p => p.Degree * p.Partition.Sum());
        var label = new GLJordanClass(n, s.Primary.Select(p =>
            new GLPrimary(p.Orbit, p.Degree, p.Partition)).ToArray());
        var factors = s.Factors.Select(f => new GLCharacterFactor(f.Character, f.Degree, f.Partition)).ToArray();
        var value = new PGLCharacterExpression(label, factors, s.ScalarOrder);
        Assert.Same(label, value.Lift.Class);
        Assert.Same(value.Lift.Terms, value.Terms);
        Assert.Same(value.Lift.Degree, value.Degree);
        Assert.Equal(s.ScalarOrder, value.ScalarOrder);
        Assert.Equal(s.Weights, value.ScalarWeights);
        Assert.Equal(Polynomial(s.Modulus), value.ScalarModulus);
        Assert.Equal(Polynomial(s.Degree), value.Degree);
        Assert.Equal(s.Terms.Length, value.Terms.Count);
        for (var i = 0; i < s.Terms.Length; i++)
        {
            var term = value.Terms[i];
            Assert.Equal(Polynomial(s.Terms[i].Coefficient), term.Coefficient);
            Assert.Equal(s.Weights.Length, term.Arguments.Count);
            for (var j = 0; j < term.Arguments.Count; j++)
            {
                Assert.Equal(s.Terms[i].Arguments[j], term.Arguments[j]);
                // Under x -> c*x, base-field c survives Frobenius and the norm raises
                // it to the extension index. Every term must have the same scalar action.
                var weight = term.Arguments[j].Sum(p => p.Exponent * (p.OrbitDegree / p.NormDegree));
                Assert.Equal(s.Weights[j], weight);
            }
        }
        foreach (var input in s.Accepted)
            value.ValidateCharacterExponents(s.Q, input.Select(x => new BigInteger(x)).ToArray());
        foreach (var input in s.Rejected)
            Assert.Throws<ArgumentException>(() =>
                value.ValidateCharacterExponents(s.Q, input.Select(x => new BigInteger(x)).ToArray()));
    }

    [Fact]
    public void ScalarRelatedEllipticLiftsHaveTheSameCuspidalValue()
    {
        var label = new GLJordanClass(2, new GLPrimary("b", 2, 1));
        var expression = new PGLCharacterExpression(label, [new GLCharacterFactor("eta", 2, 1)], 2);
        expression.ValidateCharacterExponents(3, [2]);
        Assert.Throws<ArgumentException>(() => expression.ValidateCharacterExponents(3, [1]));

        // In PGL(2,3) the supplied phases differ by the scalar -1. Both conjugates
        // have character phase 1/2, so each term contributes its negated coefficient.
        foreach (var phase in new[] { new Rational(1, 4), new Rational(3, 4) })
        {
            var sum = LaurentPolynomial.Zero;
            foreach (var term in expression.Terms)
            {
                var power = Assert.Single(Assert.Single(term.Arguments));
                Assert.Equal(2, power.NormDegree);
                var image = phase * BigInteger.Pow(3, power.FrobeniusPower) * power.Exponent;
                Assert.True((2 * image - new Rational(1, 2)).IsInteger);
                sum -= term.Coefficient;
            }
            Assert.Equal((LaurentPolynomial)2, sum);
        }
    }

    [Fact]
    public void ValidatesConditionsEvenOnAnEmptySum()
    {
        var label = new GLJordanClass(2, new GLPrimary("a", 1, 1), new GLPrimary("b", 1, 1));
        var expression = new PGLCharacterExpression(label, [new GLCharacterFactor("eta", 2, 1)], 1);
        Assert.Empty(expression.Terms);
        Assert.Throws<ArgumentException>(() => expression.ValidateCharacterExponents(5, [1]));
        Assert.Throws<ArgumentOutOfRangeException>(() => expression.ValidateCharacterExponents(1, [0]));
        Assert.Throws<ArgumentNullException>(() => expression.ValidateCharacterExponents(5, null!));
        Assert.Throws<NotSupportedException>(() => ((IList<int>)expression.ScalarWeights)[0] = 2);
    }

    [Fact]
    public void RequiresAScalarOrderDividingTheDimensionAndHonorsTheLiftBudget()
    {
        var label = new GLJordanClass(2, new GLPrimary("b", 2, 1));
        GLCharacterFactor[] row = [new("eta", 2, 1)];
        Assert.Throws<ArgumentNullException>(() => new PGLCharacterExpression(null!, row, 1));
        Assert.Throws<ArgumentOutOfRangeException>(() => new PGLCharacterExpression(label, row, 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => new PGLCharacterExpression(label, row, 3));
        Assert.Throws<InvalidOperationException>(() => new PGLCharacterExpression(label, row, 2, 1));
    }
}
