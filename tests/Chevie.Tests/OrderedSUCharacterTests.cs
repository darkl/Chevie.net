using System.Numerics;
using System.Text.Json;

namespace Chevie.Tests;

public class OrderedSUCharacterTests
{
    private sealed record Factor(string Character, int Degree, int[] Partition);
    private sealed record Primary(string Orbit, int Degree, int[] Partition, string Phase);
    private sealed record Coordinate(int SourceCoordinate, int FrobeniusPower, int Power, string Shift);
    private sealed record Component(int Order, string[] Coefficient, SURegularScalar? RegularScalar, Coordinate[] Coordinates,
        Factor[] Factors, int[][] Partitions);
    private sealed record Exact(int Order, string[] Coefficients)
    {
        public Cyclotomic Number() => new(Order, Coefficients.Select(Rational.Parse));
    }
    private sealed record Term(int Order, string[] Coefficient, GUNormPower[][] Arguments, Exact Theta, Exact RegularScalar,
        Exact Contribution);
    private sealed record Row(int Index, string[] Degree, Component[] Components,
        Term[] Terms, Exact Value);
    private sealed record Sample(Factor[] Factors, Primary[] Primary, int Q, int[] Exponents,
        int Order, int[] Permutation, int LabelPower, int OriginPower, int SquareClass, Row[] Rows);

    private static readonly Sample[] Samples = JsonSerializer.Deserialize<Sample[]>(
        File.ReadAllText(Path.Combine(AppContext.BaseDirectory, "Fixtures", "ordered-su.json")),
        new JsonSerializerOptions { PropertyNamingPolicy = JsonNamingPolicy.CamelCase })!;

    public static TheoryData<int> Cases => new(Enumerable.Range(0, Samples.Length));

    private static LaurentPolynomial Polynomial(string[] coefficients) => new(coefficients.Select(Rational.Parse));

    private static SUCharacterExpression Expression(Sample s)
    {
        var n = s.Primary.Sum(p => p.Degree * p.Partition.Sum());
        var label = new GUJordanClass(n, s.Primary.Select(p =>
            new GUPrimary(p.Orbit, p.Degree, p.Partition)).ToArray());
        var factors = s.Factors.Select(f => new GUCharacterFactor(f.Character, f.Degree, f.Partition)).ToArray();
        return new SUCharacterExpression(label, factors, s.LabelPower);
    }

    [Theory]
    [MemberData(nameof(Cases))]
    public void MatchesOrderedFourierComponentsAndExactValues(int index)
    {
        var s = Samples[index];
        var su = Expression(s);
        var phases = s.Primary.Select(p => Rational.Parse(p.Phase)).ToArray();
        var exponents = s.Exponents.Select(x => new BigInteger(x)).ToArray();
        // Use negative representatives of the same dual orbits, including nontrivial periods.
        var shifted = s.Factors.Select((factor, i) =>
            exponents[i] - (BigInteger.Pow(s.Q, factor.Degree) - (factor.Degree % 2 == 0 ? 1 : -1))).ToArray();
        Assert.Throws<NotSupportedException>(() => su.IrreducibleValue(s.Q, phases, exponents));
        Assert.Equal(s.Order, s.Rows.Length);
        foreach (var row in s.Rows)
        {
            var f = su.OrderedConstituent(s.Order, row.Index, s.Permutation, s.OriginPower, s.SquareClass);
            Assert.Same(su, f.Source);
            Assert.Equal(s.LabelPower, f.Source.LabelPower);
            Assert.Equal(s.Order, f.Order);
            Assert.Equal(row.Index, f.Index);
            Assert.Equal((s.OriginPower % s.Order + s.Order) % s.Order, f.OriginPower);
            Assert.Equal(s.SquareClass, f.AdditiveCharacterSquareClass);
            Assert.Equal(s.Permutation, f.DeterminantPermutation);
            Assert.Equal(Polynomial(row.Degree), f.Degree);
            Assert.Equal(su.Lift.Degree, f.Degree * s.Order);
            Assert.Equal(row.Components.Length, f.Components.Count);
            for (var i = 0; i < f.Components.Count; i++)
                CheckComponent(row.Components[i], f.Components[i]);

            var result = f.Specialize(s.Q, phases, exponents);
            var equivalent = f.Specialize(s.Q, phases, shifted);
            var twist = su.DeterminantTwist.Select((p, i) => exponents[i] + p.Evaluate(s.Q).Numerator).ToArray();
            Assert.Equal(result.Value, f.Specialize(s.Q, phases, twist).Value);
            Assert.Equal(result.Value, equivalent.Value);
            Assert.Equal<SUTraceContribution>(result.Terms, equivalent.Terms);
            Assert.Equal(f.Degree.Evaluate(s.Q), result.Degree);
            Assert.Equal(row.Value.Number(), result.Value);
            Assert.Equal(row.Terms.Length, f.Terms.Count);
            Assert.Equal(row.Terms.Length, result.Terms.Count);
            for (var i = 0; i < row.Terms.Length; i++)
            {
                var expected = row.Terms[i];
                var term = f.Terms[i];
                Assert.Equal(expected.Order, term.Order);
                Assert.Equal(f.Components.Single(c => c.Order == term.Order).RegularScalar, term.RegularScalar);
                Assert.Equal(Polynomial(expected.Coefficient), term.Coefficient);
                Assert.Equal(expected.Arguments.Length, term.Arguments.Count);
                for (var j = 0; j < term.Arguments.Count; j++)
                    Assert.Equal(expected.Arguments[j], term.Arguments[j]);
                var exact = result.Terms[i];
                Assert.Equal(term.Order, exact.Order);
                Assert.Equal(term.Coefficient.Evaluate(s.Q), exact.Coefficient);
                Assert.Equal(expected.Theta.Number(), exact.Theta);
                Assert.Equal(expected.RegularScalar.Number(), exact.RegularScalar);
                Assert.Equal(expected.Contribution.Number(), exact.Contribution);
            }
        }
    }

    private static void CheckComponent(Component expected, SUTraceComponent actual)
    {
        Assert.Equal(expected.Order, actual.Order);
        Assert.Equal(Polynomial(expected.Coefficient), actual.Coefficient);
        Assert.Equal(expected.RegularScalar, actual.RegularScalar);
        Assert.Equal(expected.Coordinates.Select(c => new SUTraceCoordinate(
            c.SourceCoordinate, c.FrobeniusPower, c.Power, Rational.Parse(c.Shift))), actual.Coordinates);
        Assert.Equal(expected.Partitions.Length, actual.Source.Class.Primary.Count);
        for (var i = 0; i < expected.Partitions.Length; i++)
            Assert.Equal(expected.Partitions[i], actual.Source.Class.Primary[i].Partition);
        Assert.Equal(expected.Factors.Length, actual.Source.Factors.Count);
        for (var i = 0; i < expected.Factors.Length; i++)
        {
            var f = actual.Source.Factors[i];
            Assert.Equal(expected.Factors[i].Character, f.Character);
            Assert.Equal(expected.Factors[i].Degree, f.Degree);
            Assert.Equal(expected.Factors[i].Partition, f.Partition);
        }
    }

    private static SUCharacterExpression Plane(int labelPower = 0) =>
        new(new GUJordanClass(2, new GUPrimary("x", 1, 2)), [new("eta", 2, 1)], labelPower);

    [Fact]
    public void ChangingTheHermitianCutOriginExchangesTheRegularRows()
    {
        Cyclotomic Value(int index, int origin, int label = 0) =>
            Plane(label).OrderedConstituent(2, index, [1, 0], origin).Specialize(3, [0], [1]).Value;
        var z = Cyclotomic.RootOfUnity(3);
        Assert.Equal(1 + z.Pow(2), Value(0, 0));
        Assert.Equal(1 + z, Value(1, 0));
        Assert.NotEqual(Value(0, 0), Value(1, 0));
        Assert.Equal(Value(0, 0), Value(1, 1));
        Assert.Equal(Value(1, 0), Value(0, -1));
        Assert.Equal(Value(0, 1), Value(0, 0, 1));
    }

    [Fact]
    public void ChecksSignedTranslationAndFullOrderEvenWithoutHigherTraces()
    {
        var su = new SUCharacterExpression(new GUJordanClass(3, new GUPrimary("x", 1, 1, 1, 1)),
            [new("a", 3, 1)]);
        var wrong = su.OrderedConstituent(3, 0, [1, 2, 0], 0);
        Assert.Single(wrong.Components);
        Assert.Throws<ArgumentException>("exponents", () => wrong.Specialize(2, [0], [1]));
        var smaller = su.OrderedConstituent(1, 0, [0, 1, 2], 0);
        Assert.Throws<ArgumentException>("exponents", () => smaller.Specialize(2, [0], [1]));
        var nonsquare = su.OrderedConstituent(3, 0, [2, 0, 1], 0, -1);
        Assert.Throws<ArgumentException>(() => nonsquare.Specialize(2, [0], [1]));
    }

    [Fact]
    public void ChecksPermutationAndCopiesTheCertificate()
    {
        var su = Plane();
        int[] p = [1, 0];
        var f = su.OrderedConstituent(2, 0, p, 0);
        p[1] = 1;
        Assert.Equal(new[] { 1, 0 }, f.DeterminantPermutation);
        Assert.Throws<ArgumentNullException>(() => su.OrderedConstituent(2, 0, null!, 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => su.OrderedConstituent(2, 2, [1, 0], 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => su.OrderedConstituent(2, 0, [1, 0], 0, 0));
        Assert.Throws<ArgumentException>(() => su.OrderedConstituent(2, 0, p, 0));
        Assert.Throws<ArgumentException>(() => su.OrderedConstituent(2, 0, [0, 1], 0));
        var label = new GUJordanClass(4, new GUPrimary("x", 1, 4));
        var shapes = new SUCharacterExpression(label, [new("a", 1, 2), new("b", 1, 1, 1)]);
        Assert.Throws<ArgumentException>(() => shapes.OrderedConstituent(2, 0, [1, 0], 0));
        var cycles = new SUCharacterExpression(label, [new("a", 2, 1), new("b", 1, 1), new("c", 1, 1)]);
        Assert.Throws<ArgumentException>(() => cycles.OrderedConstituent(2, 0, [2, 3, 0, 1], 0));
    }

    [Fact]
    public void ChecksClassAndDualDomainsAndSeparateGaussBudget()
    {
        var su = Plane();
        var f = su.OrderedConstituent(2, 0, [1, 0], 0);
        Assert.Throws<ArgumentException>(() => f.Specialize(3, [0], [0]));
        Assert.Throws<ArgumentException>(() => f.Specialize(3, [new(1, 4)], [1]));
        Assert.Throws<ArgumentOutOfRangeException>(() =>
            Plane(2).OrderedConstituent(2, 0, [1, 0], 0).Specialize(3, [0], [1]));
        Assert.Throws<InvalidOperationException>(() => su.OrderedConstituent(2, 0, [1, 0], 0, maximumTerms: 1));
        var small = su.OrderedConstituent(2, 0, [1, 0], 0, maximumTerms: 2);
        Assert.Throws<InvalidOperationException>(() => small.Specialize(3, [0], [1]));
        Assert.Equal((Cyclotomic)(-1), small.Specialize(9, [0], [4]).Value);
    }
}
