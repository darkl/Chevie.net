using System.Numerics;
using System.Text.Json;

namespace Chevie.Tests;

public class PGUCharacterExpressionTests
{
    private sealed record Row(string Character, int Degree, int[] Partition);
    private sealed record Primary(string Orbit, int Degree, int[] Partition);
    private sealed record Term(string[] Coefficient, GUNormPower[][] Arguments);
    private sealed record Sample(Row[] Factors, Primary[] Primary, int ScalarOrder, int[] Weights,
        string[] Modulus, string[] Degree, Term[] Terms, int Q, int[][] Accepted, int[][] Rejected,
        int[][][] Lifts, int[][][] Invalid);

    private static readonly Sample[] Samples = JsonSerializer.Deserialize<Sample[]>(
        File.ReadAllText(Path.Combine(AppContext.BaseDirectory, "Fixtures", "pgu-ordinary.json")),
        new JsonSerializerOptions { PropertyNamingPolicy = JsonNamingPolicy.CamelCase })!;

    public static TheoryData<int> Cases => new(Enumerable.Range(0, Samples.Length));

    private static LaurentPolynomial Polynomial(string[] coefficients) => new(coefficients.Select(Rational.Parse));

    [Theory]
    [MemberData(nameof(Cases))]
    public void MatchesProjectiveTermsAndCharacterConditions(int index)
    {
        var s = Samples[index];
        var n = s.Primary.Sum(p => p.Degree * p.Partition.Sum());
        var label = new GUJordanClass(n, s.Primary.Select(p =>
            new GUPrimary(p.Orbit, p.Degree, p.Partition)).ToArray());
        var factors = s.Factors.Select(f => new GUCharacterFactor(f.Character, f.Degree, f.Partition)).ToArray();
        var value = new PGUCharacterExpression(label, factors, s.ScalarOrder);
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
                // On norm-one scalars F acts by inversion. An inner inverse
                // conjugate has odd power and therefore fixes such a scalar.
                var weight = term.Arguments[j].Sum(p => p.Exponent * (p.FieldDegree / p.NormDegree)
                    * (p.FrobeniusPower % 2 == 0 ? 1 : -1));
                Assert.Equal(s.Weights[j], weight);
            }
        }
        foreach (var input in s.Accepted)
            value.ValidateCharacterExponents(s.Q, input.Select(x => new BigInteger(x)).ToArray());
        foreach (var input in s.Rejected)
            Assert.Throws<ArgumentException>(() =>
                value.ValidateCharacterExponents(s.Q, input.Select(x => new BigInteger(x)).ToArray()));
        foreach (var lift in s.Lifts) value.ValidateLift(s.Q, Phases(lift));
        foreach (var lift in s.Invalid)
            Assert.Throws<ArgumentException>(() => value.ValidateLift(s.Q, Phases(lift)));

        static Rational[] Phases(int[][] input) =>
            input.Select(p => new Rational(p[0], p.Length == 1 ? 1 : p[1])).ToArray();
    }

    [Fact]
    public void ScalarRelatedLiftsHaveTheSameQuadraticDeterminantValue()
    {
        var label = new GUJordanClass(2, new GUPrimary("b", 2, 1));
        var expression = new PGUCharacterExpression(label, [new GUCharacterFactor("eta", 1, 2)], 2);
        expression.ValidateCharacterExponents(3, [2]);
        Assert.Throws<ArgumentException>(() => expression.ValidateCharacterExponents(3, [1]));

        // Shift by a norm-one scalar of order four. Neither representative
        // belongs to the other's signed orbit. The determinant is b/F(b).
        var term = Assert.Single(expression.Terms);
        var argument = Assert.Single(term.Arguments);
        foreach (var phase in new[] { new Rational(1, 8), new Rational(3, 8) })
        {
            expression.ValidateLift(3, [phase]);
            var determinant = argument.Aggregate(Rational.Zero, (sum, p) =>
                sum + phase * BigInteger.Pow(3, (int)p.FrobeniusPower) * p.Exponent);
            Assert.True((2 * determinant - new Rational(1, 2)).IsInteger);
            Assert.Equal(-LaurentPolynomial.One, -term.Coefficient);
        }
    }

    [Fact]
    public void ScalarOrderPreservesPartitionsAndDoesNotScaleTheCharacter()
    {
        var x = new GUPrimary("x", 1, 2);
        var label = new GUJordanClass(4, x, new GUPrimary("y", 1, 2));
        GUCharacterFactor[] row = [new("eta", 1, 3, 1)];
        var value = new PGUCharacterExpression(label, row, 2);
        value.ValidateCharacterExponents(3, [1]);
        var term = Assert.Single(value.Terms);
        foreach (var shift in new[] { Rational.Zero, new Rational(1, 4) })
        {
            Rational[] phases = [shift, shift + new Rational(1, 2)];
            value.ValidateLift(3, phases);
            var argument = Assert.Single(term.Arguments);
            Assert.True(argument.Aggregate(Rational.Zero, (sum, p) =>
                sum + p.Exponent * phases[p.Orbit == "x" ? 0 : 1]).IsInteger);
            Assert.Equal(-LaurentPolynomial.One, term.Coefficient);
        }

        // The same two eigenspaces have equal dimensions but different Jordan partitions.
        var other = new GUJordanClass(4, x, new GUPrimary("y", 1, 1, 1));
        Rational[] marks = [0, new Rational(1, 2)];
        new PGUCharacterExpression(other, row, 1).ValidateLift(3, marks);
        Assert.Throws<ArgumentException>(() => new PGUCharacterExpression(other, row, 2).ValidateLift(3, marks));
    }

    [Fact]
    public void ValidatesConditionsEvenOnAnEmptySum()
    {
        var label = new GUJordanClass(2, new GUPrimary("a", 1, 1), new GUPrimary("b", 1, 1));
        var expression = new PGUCharacterExpression(label, [new GUCharacterFactor("eta", 2, 1)], 1);
        Assert.Empty(expression.Terms);
        Assert.Throws<ArgumentException>(() => expression.ValidateCharacterExponents(5, [1]));
        Assert.Throws<ArgumentOutOfRangeException>(() => expression.ValidateCharacterExponents(1, [0]));
        Assert.Throws<ArgumentNullException>(() => expression.ValidateCharacterExponents(5, null!));
        Assert.Throws<ArgumentNullException>(() => expression.ValidateLift(5, null!));
        Assert.Throws<ArgumentException>(() => expression.ValidateLift(5, [0]));
        Assert.Throws<ArgumentException>(() => expression.ValidateLift(5, [0, 1]));
        Assert.Throws<ArgumentOutOfRangeException>(() => expression.ValidateLift(6, [0, 0]));
        Assert.Throws<NotSupportedException>(() => ((IList<int>)expression.ScalarWeights)[0] = 2);
    }

    [Fact]
    public void RequiresAScalarOrderDividingTheDimensionAndHonorsTheLiftBudget()
    {
        var label = new GUJordanClass(2, new GUPrimary("b", 2, 1));
        GUCharacterFactor[] row = [new("eta", 2, 1)];
        Assert.Throws<ArgumentNullException>(() => new PGUCharacterExpression(null!, row, 1));
        Assert.Throws<ArgumentOutOfRangeException>(() => new PGUCharacterExpression(label, row, 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => new PGUCharacterExpression(label, row, 3));
        Assert.Throws<InvalidOperationException>(() => new PGUCharacterExpression(label, row, 2, 1));
    }
}
