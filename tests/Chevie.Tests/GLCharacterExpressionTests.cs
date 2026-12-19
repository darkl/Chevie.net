using System.Text.Json;

namespace Chevie.Tests;

public class GLCharacterExpressionTests
{
    private sealed record Row(string Character, int Degree, int[] Partition);
    private sealed record Primary(string Orbit, int Degree, int[] Partition);
    private sealed record Coordinate(string Name, int Degree, string[] Modulus);
    private sealed record Power(string Orbit, int OrbitDegree, int NormDegree, int FrobeniusPower, int Exponent);
    private sealed record Term(string[] Coefficient, Power[][] Arguments);
    private sealed record Sample(int N, Row[] Factors, Primary[] Primary, Coordinate[] Coordinates,
        int[][] Distinct, string[] Degree, Term[] Terms);

    private static readonly Sample[] Samples = JsonSerializer.Deserialize<Sample[]>(
        File.ReadAllText(Path.Combine(AppContext.BaseDirectory, "Fixtures", "gl-ordinary.json")),
        new JsonSerializerOptions { PropertyNamingPolicy = JsonNamingPolicy.CamelCase })!;

    public static TheoryData<int> Cases => new(Enumerable.Range(0, Samples.Length));

    private static LaurentPolynomial Polynomial(string[] coefficients) => new(coefficients.Select(Rational.Parse));

    [Theory]
    [MemberData(nameof(Cases))]
    public void MatchesOrderedOrdinaryCharacterData(int index)
    {
        var s = Samples[index];
        var label = new GLJordanClass(s.N,
            s.Primary.Select(p => new GLPrimary(p.Orbit, p.Degree, p.Partition)).ToArray());
        var expression = new GLCharacterExpression(label,
            s.Factors.Select(f => new GLCharacterFactor(f.Character, f.Degree, f.Partition)).ToArray());
        Assert.Same(label, expression.Class);
        Assert.Equal(Polynomial(s.Degree), expression.Degree);
        Assert.Equal(s.Distinct.Select(p => (p[0], p[1])), expression.DistinctOrbitPairs);
        Assert.Equal(s.Factors.Length, expression.Factors.Count);
        for (var j = 0; j < s.Factors.Length; j++)
        {
            var factor = expression.Factors[j];
            Assert.Equal(s.Coordinates[j].Name, factor.Character);
            Assert.Equal(s.Coordinates[j].Degree, factor.Degree);
            Assert.Equal(Polynomial(s.Coordinates[j].Modulus), factor.Modulus);
            Assert.Equal(s.Factors[j].Partition, factor.Partition);
        }
        Assert.Equal(s.Terms.Length, expression.Terms.Count);
        for (var i = 0; i < s.Terms.Length; i++)
        {
            var expected = s.Terms[i];
            var actual = expression.Terms[i];
            Assert.Equal(Polynomial(expected.Coefficient), actual.Coefficient);
            Assert.Equal(expected.Arguments.Length, actual.Arguments.Count);
            for (var j = 0; j < expected.Arguments.Length; j++)
                Assert.Equal(expected.Arguments[j], actual.Arguments[j].Select(p =>
                    new Power(p.Orbit, p.OrbitDegree, p.NormDegree, p.FrobeniusPower, p.Exponent)));
        }
    }

    [Theory]
    [InlineData(1)]
    [InlineData(2)]
    [InlineData(3)]
    [InlineData(4)]
    [InlineData(5)]
    public void DegreeOneDualOrbitRecoversUnipotentColumnAtTrivialCharacter(int n)
    {
        var label = n switch
        {
            1 => new GLJordanClass(1, new GLPrimary("a", 1, 1)),
            2 => new GLJordanClass(2, new GLPrimary("b", 2, 1)),
            _ => new GLJordanClass(n, new GLPrimary("b", 2, 1), new GLPrimary("a", 1, n - 2))
        };
        var column = UnipotentValues.GLOnClass(label);
        var degrees = UnipotentValues.GL(n);
        for (var i = 0; i < column.RowNames.Count; i++)
        {
            int[] shape = n == 1 ? [1] : column.RowPartitions[i].ToArray();
            var row = new GLCharacterExpression(label, [new GLCharacterFactor("eta", 1, shape)]);
            Assert.Equal(degrees[i, 0], row.Degree);
            Assert.Equal(column[i], row.Terms.Aggregate(LaurentPolynomial.Zero, (sum, t) => sum + t.Coefficient));
        }
    }

    [Fact]
    public void CopiesTheDualRowIndependentlyOfTheClass()
    {
        int[] parts = [2, 1];
        GLCharacterFactor[] row = [new("η", 1, parts)];
        var label = new GLJordanClass(3, new GLPrimary("a", 1, 1, 1, 1));
        var value = new GLCharacterExpression(label, row);
        row[0] = new GLCharacterFactor("other", 1, 3);
        parts[0] = 1;
        Assert.Equal("η", value.Factors[0].Character);
        Assert.Equal(new[] { 2, 1 }, value.Factors[0].Partition);
        Assert.Equal(new[] { 1, 1, 1 }, value.Class.Primary[0].Partition);
        var term = Assert.Single(value.Terms);
        Assert.Equal(value.Degree, term.Coefficient);
        Assert.Equal(3, Assert.Single(Assert.Single(term.Arguments)).Exponent);
        Assert.Throws<NotSupportedException>(() => ((IList<int>)value.Factors[0].Partition)[0] = 1);
        Assert.Throws<NotSupportedException>(() => ((System.Collections.IList)term.Arguments[0]).Clear());
    }

    [Fact]
    public void RejectsInvalidDualLabelsAndWrongDimensions()
    {
        var label = new GLJordanClass(2, new GLPrimary("a", 1, 2));
        var eta = new GLCharacterFactor("eta", 1, 1);
        Assert.Throws<ArgumentNullException>("label", () => new GLCharacterExpression(null!, [eta]));
        Assert.Throws<ArgumentNullException>("factors", () => new GLCharacterExpression(label, null!));
        Assert.Throws<ArgumentNullException>("factors", () => new GLCharacterExpression(label, [null!]));
        Assert.Throws<ArgumentException>("factors", () => new GLCharacterExpression(label, []));
        Assert.Throws<ArgumentException>("factors", () => new GLCharacterExpression(label, [eta]));
        Assert.Throws<ArgumentException>("factors", () => new GLCharacterExpression(label, [eta, eta]));
        Assert.Throws<ArgumentException>("factors", () => new GLCharacterExpression(label,
            [new GLCharacterFactor("eta", int.MaxValue, int.MaxValue)]));
        Assert.Throws<ArgumentException>(() => new GLCharacterFactor("eta", 1, 1, 2));
        Assert.Throws<ArgumentException>(() => new GLCharacterFactor("eta", 1));
        Assert.ThrowsAny<ArgumentException>(() => new GLCharacterFactor("a-b", 1, 1));
        Assert.ThrowsAny<ArgumentException>(() => new GLCharacterFactor("eta", 0, 1));
        Assert.ThrowsAny<ArgumentException>(() => new GLCharacterFactor("eta", 1, 2, 0));
    }

    [Fact]
    public void BudgetsBothTheExpansionAndTheMatchesBeforeCancellation()
    {
        var label = new GLJordanClass(2, new GLPrimary("x", 2, 1));
        GLCharacterFactor[] row = [new("eta", 1, 1, 1)];
        Assert.Throws<ArgumentOutOfRangeException>(() => new GLCharacterExpression(label, row, 0));
        Assert.Throws<InvalidOperationException>(() => new GLCharacterExpression(label, row, 1));
        var scalar = new GLJordanClass(2, new GLPrimary("x", 1, 1, 1));
        var split = new GLJordanClass(2, new GLPrimary("x", 1, 1), new GLPrimary("y", 1, 1));
        Assert.Single(new GLCharacterExpression(scalar, row, 2).Terms);
        Assert.Single(new GLCharacterExpression(split, row, 2).Terms);
        Assert.Throws<InvalidOperationException>(() =>
            new GLCharacterExpression(label, [new GLCharacterFactor("u", 2, 1)], 1));
    }
}
