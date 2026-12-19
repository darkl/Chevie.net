using System.Text.Json;

namespace Chevie.Tests;

public class GUCharacterExpressionTests
{
    private sealed record Row(string Character, int Degree, int[] Partition);
    private sealed record Primary(string Orbit, int Degree, int[] Partition);
    private sealed record Coordinate(string Name, int Degree, string[] Modulus);
    private sealed record Power(string Orbit, long FieldDegree, long NormDegree, int InverseConjugatePower,
        long FrobeniusPower, int Exponent);
    private sealed record Term(string[] Coefficient, Power[][] Arguments);
    private sealed record Sample(int N, Row[] Factors, Primary[] Primary, Coordinate[] Coordinates,
        int[][] Distinct, string[] Degree, Term[] Terms);

    private static readonly Sample[] Samples = JsonSerializer.Deserialize<Sample[]>(
        File.ReadAllText(Path.Combine(AppContext.BaseDirectory, "Fixtures", "gu-ordinary.json")),
        new JsonSerializerOptions { PropertyNamingPolicy = JsonNamingPolicy.CamelCase })!;

    public static TheoryData<int> Cases => new(Enumerable.Range(0, Samples.Length));

    private static LaurentPolynomial Polynomial(string[] coefficients) => new(coefficients.Select(Rational.Parse));

    [Theory]
    [MemberData(nameof(Cases))]
    public void MatchesOrderedOrdinaryCharacterData(int index)
    {
        var s = Samples[index];
        var label = new GUJordanClass(s.N,
            s.Primary.Select(p => new GUPrimary(p.Orbit, p.Degree, p.Partition)).ToArray());
        var expression = new GUCharacterExpression(label,
            s.Factors.Select(f => new GUCharacterFactor(f.Character, f.Degree, f.Partition)).ToArray());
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
                    new Power(p.Orbit, p.FieldDegree, p.NormDegree, p.InverseConjugatePower,
                        p.FrobeniusPower, p.Exponent)));
        }
    }

    [Theory]
    [InlineData(1)]
    [InlineData(2)]
    [InlineData(3)]
    [InlineData(4)]
    [InlineData(5)]
    [InlineData(6)]
    [InlineData(7)]
    public void DegreeOneDualOrbitRecoversUnipotentColumnAtTrivialCharacter(int n)
    {
        var label = n switch
        {
            1 => new GUJordanClass(1, new GUPrimary("a", 1, 1)),
            2 => new GUJordanClass(2, new GUPrimary("b", 2, 1)),
            6 => new GUJordanClass(6, new GUPrimary("z", 3, 2)),
            7 => new GUJordanClass(7, new GUPrimary("z", 4, 1), new GUPrimary("b", 2, 1), new GUPrimary("a", 1, 1)),
            _ => new GUJordanClass(n, new GUPrimary("b", 2, 1), new GUPrimary("a", 1, n - 2))
        };
        var column = UnipotentValues.GUOnClass(label);
        var degrees = UnipotentValues.GU(n);
        for (var i = 0; i < column.RowNames.Count; i++)
        {
            int[] shape = n == 1 ? [1] : column.RowPartitions[i].ToArray();
            var row = new GUCharacterExpression(label, [new GUCharacterFactor("eta", 1, shape)]);
            Assert.Equal(degrees[i, 0], row.Degree);
            Assert.Equal(column[i], row.Terms.Aggregate(LaurentPolynomial.Zero, (sum, t) => sum + t.Coefficient));
        }
    }

    [Fact]
    public void PrincipalAndCuspidalGU2RowsHaveOppositeTorusSigns()
    {
        var q = LaurentPolynomial.Variable;
        var even = new GUJordanClass(2, new GUPrimary("b", 2, 1));
        var odd = new GUJordanClass(2, new GUPrimary("y", 1, 1), new GUPrimary("x", 1, 1));
        GUCharacterFactor[] principal = [new("eta", 2, 1)];
        GUCharacterFactor[] cuspidal = [new("eta", 1, 1), new("xi", 1, 1)];

        var borel = new GUCharacterExpression(even, principal);
        Assert.Equal(q + 1, borel.Degree);
        Assert.Equal(new GUNormPower("b", 2, 2, 0, 1, -1), borel.Terms[1].Arguments[0][0]);
        var elliptic = new GUCharacterExpression(odd, cuspidal);
        Assert.Equal(q - 1, elliptic.Degree);
        Assert.Equal(2, elliptic.Terms.Count);
        Assert.All(elliptic.Terms, t => Assert.Equal(-LaurentPolynomial.One, t.Coefficient));
        Assert.Empty(new GUCharacterExpression(odd, principal).Terms);
        Assert.Empty(new GUCharacterExpression(even, cuspidal).Terms);
    }

    [Fact]
    public void PreservesTheInputToARestrictedNorm()
    {
        var label = new GUJordanClass(4, new GUPrimary("b", 4, 1));
        var row = new GUCharacterExpression(label, [new GUCharacterFactor("eta", 1, 4)]);
        Assert.Equal(3, row.Terms.Count);
        Assert.Equal(new GUNormPower("b", 4, 2, 1, 0, 1), row.Terms[1].Arguments[0][0]);
        Assert.Equal(new GUNormPower("b", 4, 2, 1, 1, -1), row.Terms[1].Arguments[0][1]);
        Assert.Equal(new GUNormPower("b", 4, 2, 3, 0, 1), row.Terms[2].Arguments[0][0]);
    }

    [Fact]
    public void CopiesTheDualRowIndependentlyOfTheClass()
    {
        int[] parts = [2, 1];
        GUCharacterFactor[] row = [new("η", 1, parts)];
        var label = new GUJordanClass(3, new GUPrimary("a", 1, 1, 1, 1));
        var value = new GUCharacterExpression(label, row);
        row[0] = new GUCharacterFactor("other", 1, 3);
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
        var label = new GUJordanClass(2, new GUPrimary("a", 1, 2));
        var eta = new GUCharacterFactor("eta", 1, 1);
        Assert.Throws<ArgumentNullException>("label", () => new GUCharacterExpression(null!, [eta]));
        Assert.Throws<ArgumentNullException>("factors", () => new GUCharacterExpression(label, null!));
        Assert.Throws<ArgumentNullException>("factors", () => new GUCharacterExpression(label, [null!]));
        Assert.Throws<ArgumentException>("factors", () => new GUCharacterExpression(label, []));
        Assert.Throws<ArgumentException>("factors", () => new GUCharacterExpression(label, [eta]));
        Assert.Throws<ArgumentException>("factors", () => new GUCharacterExpression(label, [eta, eta]));
        Assert.Throws<ArgumentException>("factors", () => new GUCharacterExpression(label,
            [new GUCharacterFactor("eta", int.MaxValue, int.MaxValue)]));
        Assert.Throws<ArgumentException>(() => new GUCharacterFactor("eta", 1, 1, 2));
        Assert.Throws<ArgumentException>(() => new GUCharacterFactor("eta", 1));
        Assert.ThrowsAny<ArgumentException>(() => new GUCharacterFactor("a-b", 1, 1));
        Assert.ThrowsAny<ArgumentException>(() => new GUCharacterFactor("eta", 0, 1));
        Assert.ThrowsAny<ArgumentException>(() => new GUCharacterFactor("eta", 1, 2, 0));
    }

    [Fact]
    public void BudgetsBothTheExpansionAndTheMatchesBeforeCancellation()
    {
        var label = new GUJordanClass(2, new GUPrimary("x", 2, 1));
        GUCharacterFactor[] row = [new("eta", 1, 1, 1)];
        Assert.Throws<ArgumentOutOfRangeException>(() => new GUCharacterExpression(label, row, 0));
        Assert.Throws<InvalidOperationException>(() => new GUCharacterExpression(label, row, 1));
        var scalar = new GUJordanClass(2, new GUPrimary("x", 1, 1, 1));
        var separate = new GUJordanClass(2, new GUPrimary("x", 1, 1), new GUPrimary("y", 1, 1));
        Assert.Single(new GUCharacterExpression(scalar, row, 2).Terms);
        Assert.Single(new GUCharacterExpression(separate, row, 2).Terms);
        Assert.Throws<InvalidOperationException>(() =>
            new GUCharacterExpression(label, [new GUCharacterFactor("u", 2, 1)], 1));
    }
}
