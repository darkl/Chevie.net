using System.Numerics;
using System.Text.Json;

namespace Chevie.Tests;

public class OrderedSLCharacterTests
{
    private sealed record Factor(string Character, int Degree, int[] Partition);
    private sealed record Primary(string Orbit, int Degree, int[] Partition, string Phase);
    private sealed record Coordinate(int SourceCoordinate, int FrobeniusPower, int Power, string Shift);
    private sealed record Component(int Order, string[] Coefficient, int GaussPower, Coordinate[] Coordinates,
        Factor[] Factors, int[][] Partitions);
    private sealed record Exact(int Order, string[] Coefficients)
    {
        public Cyclotomic Number() => new(Order, Coefficients.Select(Rational.Parse));
    }
    private sealed record Term(int Order, string[] Coefficient, GLNormPower[][] Arguments, Exact Theta, Exact Gauss);
    private sealed record Row(int Index, int[] Intervals, string[] Degree, Component[] Components,
        Term[] Terms, Exact Value);
    private sealed record Sample(Factor[] Factors, Primary[] Primary, int Q, int[] Exponents,
        int Order, int[] Permutation, int LabelPower, int OriginPower, int SquareClass, Row[] Rows);

    private sealed record Descent(int Q, int Order, int LabelPower, int OriginPower, int[] Exponents,
        int CenterOrder, bool Descends);

    private static readonly Descent[] Descents = JsonSerializer.Deserialize<Descent[]>(
        File.ReadAllText(Path.Combine(AppContext.BaseDirectory, "Fixtures", "ordered-psl.json")),
        new JsonSerializerOptions { PropertyNamingPolicy = JsonNamingPolicy.CamelCase })!;

    private static readonly Sample[] Samples = JsonSerializer.Deserialize<Sample[]>(
        File.ReadAllText(Path.Combine(AppContext.BaseDirectory, "Fixtures", "ordered-sl.json")),
        new JsonSerializerOptions { PropertyNamingPolicy = JsonNamingPolicy.CamelCase })!;

    public static TheoryData<int> Cases => new(Enumerable.Range(0, Samples.Length));

    private static LaurentPolynomial Polynomial(string[] coefficients) => new(coefficients.Select(Rational.Parse));

    private static SLCharacterExpression Expression(Sample s)
    {
        var n = s.Primary.Sum(p => p.Degree * p.Partition.Sum());
        var label = new GLJordanClass(n, s.Primary.Select(p =>
            new GLPrimary(p.Orbit, p.Degree, p.Partition)).ToArray());
        var factors = s.Factors.Select(f => new GLCharacterFactor(f.Character, f.Degree, f.Partition)).ToArray();
        return new SLCharacterExpression(label, factors, s.LabelPower);
    }

    [Theory]
    [MemberData(nameof(Cases))]
    public void MatchesOrderedFourierComponentsAndExactValues(int index)
    {
        var s = Samples[index];
        var sl = Expression(s);
        var phases = s.Primary.Select(p => Rational.Parse(p.Phase)).ToArray();
        var exponents = s.Exponents.Select(x => new BigInteger(x)).ToArray();
        // Use negative representatives of the same dual orbits, including nontrivial periods.
        var shifted = s.Factors.Select((factor, i) =>
            exponents[i] - (BigInteger.Pow(s.Q, factor.Degree) - 1)).ToArray();
        Assert.Throws<NotSupportedException>(() => sl.IrreducibleValue(s.Q, phases, exponents));
        Assert.Equal(s.Order, s.Rows.Length);
        foreach (var row in s.Rows)
        {
            var f = sl.OrderedConstituent(s.Order, row.Index, s.Permutation, s.OriginPower, s.SquareClass);
            Assert.Same(sl, f.Source);
            Assert.Equal(s.LabelPower, f.Source.LabelPower);
            Assert.Equal(s.Order, f.Order);
            Assert.Equal(row.Index, f.Index);
            Assert.Equal((s.OriginPower % s.Order + s.Order) % s.Order, f.OriginPower);
            Assert.Equal(s.SquareClass, f.AdditiveCharacterSquareClass);
            Assert.Equal(s.Permutation, f.DeterminantPermutation);
            Assert.Equal(row.Intervals, f.WhittakerIntervals);
            Assert.Equal(Polynomial(row.Degree), f.Degree);
            Assert.Equal(sl.Lift.Degree, f.Degree * s.Order);
            Assert.Equal(row.Components.Length, f.Components.Count);
            for (var i = 0; i < f.Components.Count; i++)
                CheckComponent(row.Components[i], f.Components[i]);

            var result = f.Specialize(s.Q, phases, exponents);
            var equivalent = f.Specialize(s.Q, phases, shifted);
            Assert.Equal(result.Value, equivalent.Value);
            Assert.Equal<SLTraceContribution>(result.Terms, equivalent.Terms);
            Assert.Equal(f.Degree.Evaluate(s.Q), result.Degree);
            Assert.Equal(row.Value.Number(), result.Value);
            Assert.Equal(row.Terms.Length, f.Terms.Count);
            Assert.Equal(row.Terms.Length, result.Terms.Count);
            for (var i = 0; i < row.Terms.Length; i++)
            {
                var expected = row.Terms[i];
                var term = f.Terms[i];
                Assert.Equal(expected.Order, term.Order);
                Assert.Equal(f.Components.Single(c => c.Order == term.Order).Gauss, term.Gauss);
                Assert.Equal(Polynomial(expected.Coefficient), term.Coefficient);
                Assert.Equal(expected.Arguments.Length, term.Arguments.Count);
                for (var j = 0; j < term.Arguments.Count; j++)
                    Assert.Equal(expected.Arguments[j], term.Arguments[j]);
                var exact = result.Terms[i];
                Assert.Equal(term.Order, exact.Order);
                Assert.Equal(term.Coefficient.Evaluate(s.Q), exact.Coefficient);
                Assert.Equal(expected.Theta.Number(), exact.Theta);
                Assert.Equal(expected.Gauss.Number(), exact.Gauss);
            }
        }
    }

    [Theory]
    [MemberData(nameof(Cases))]
    public void ChecksDescentOnEachOrderedRowAndCentralTranslate(int index)
    {
        Assert.Equal(Samples.Length, Descents.Length);
        var s = Samples[index];
        var d = Descents[index];
        Assert.Equal((s.Q, s.Order, s.LabelPower, s.OriginPower), (d.Q, d.Order, d.LabelPower, d.OriginPower));
        Assert.Equal(s.Exponents, d.Exponents);
        var sl = Expression(s);
        var phases = s.Primary.Select(p => Rational.Parse(p.Phase)).ToArray();
        var exponents = s.Exponents.Select(x => new BigInteger(x)).ToArray();
        foreach (var row in s.Rows)
        {
            var f = sl.OrderedConstituent(s.Order, row.Index, s.Permutation, s.OriginPower, s.SquareClass);
            var ambient = f.Specialize(s.Q, phases, exponents);
            Assert.Equal(row.Value.Number(), ambient.Value);
            if (!d.Descends)
            {
                Assert.Throws<ArgumentException>("exponents", () => f.SpecializePSL(s.Q, phases, exponents));
                continue;
            }

            for (var k = 0; k < d.CenterOrder; k++)
            {
                var translated = phases.Select(x => x + new Rational(k, d.CenterOrder)).ToArray();
                var result = f.SpecializePSL(s.Q, translated, exponents);
                Assert.Equal(Polynomial(row.Degree).Evaluate(s.Q), result.Degree);
                Assert.Equal(row.Value.Number(), result.Value);
                Assert.Equal<SLTraceContribution>(ambient.Terms, result.Terms);
            }
        }
    }

    [Fact]
    public void TransportingTheCompanionOriginPreservesTheOrderedPair()
    {
        // For the companion of (t² + 1)² over F₃ the unipotent Jordan basis
        // has determinant −1. Moving to standard chains shifts the relative label.
        var label = new GLJordanClass(4, new GLPrimary("b", 2, 2));
        Cyclotomic Value(int index, int power, int origin, int numerator) =>
            new SLCharacterExpression(label, [new("eta", 2, 2)], power)
                .OrderedConstituent(2, index, [1, 0], origin)
                .SpecializePSL(3, [new(numerator, 4)], [2]).Value;

        for (var j = 0; j < 2; j++)
        {
            var companion = Value(j, 0, 1, 1);
            Assert.Equal((Cyclotomic)(3 * j), companion);
            Assert.Equal(companion, Value(j, 0, 1, 3));
            Assert.Equal(companion, Value(j, 1, 0, 3));
            Assert.NotEqual(companion, Value(j, 0, 0, 3));
        }
    }

    [Fact]
    public void DescentChecksTheCenterEvenOnAnEmptySumAndKeepsTheTwistGuard()
    {
        var label = new GLJordanClass(2, new GLPrimary("b", 2, 1));
        var principal = new SLCharacterExpression(label, [new("a", 1, 1), new("c", 1, 1)]);
        var f = principal.OrderedConstituent(2, 0, [1, 0], 0);
        Assert.Empty(f.Terms);
        Assert.Throws<ArgumentException>("exponents", () => f.SpecializePSL(3, [new(1, 4)], [0, 1]));

        var triple = new SLCharacterExpression(new GLJordanClass(3, new GLPrimary("x", 1, 3)),
            [new("a", 1, 1), new("b", 1, 1), new("c", 1, 1)]);
        var wrong = triple.OrderedConstituent(3, 0, [2, 0, 1], 0);
        Assert.Throws<ArgumentException>("exponents", () => wrong.SpecializePSL(4, [0], [0, 1, 2]));
        Assert.Throws<ArgumentOutOfRangeException>(() =>
            Cuspidal(2).OrderedConstituent(2, 0, [1, 0], 0).SpecializePSL(3, [0], [2]));
    }

    private static void CheckComponent(Component expected, SLTraceComponent actual)
    {
        Assert.Equal(expected.Order, actual.Order);
        Assert.Equal(Polynomial(expected.Coefficient), actual.Coefficient);
        if (expected.GaussPower == 0) Assert.Null(actual.Gauss);
        else Assert.Equal(new SLGaussProduct(expected.Order, expected.GaussPower), actual.Gauss);
        Assert.Equal(expected.Coordinates.Select(c => new SLTraceCoordinate(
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

    private static SLCharacterExpression Cuspidal(int labelPower = 0) =>
        new(new GLJordanClass(2, new GLPrimary("x", 1, 2)), [new("eta", 2, 1)], labelPower);

    [Fact]
    public void ReversingTheOriginExchangesUnequalWhittakerValues()
    {
        var sl = Cuspidal();
        Cyclotomic Value(int index, int origin) =>
            sl.OrderedConstituent(2, index, [1, 0], origin).Specialize(3, [0], [2]).Value;
        var z = Cyclotomic.RootOfUnity(3);
        Assert.Equal(z, Value(0, 0));
        Assert.Equal(z.Conjugate(), Value(1, 0));
        Assert.NotEqual(Value(0, 0), Value(1, 0));
        Assert.Equal(Value(0, 0), Value(1, 1));
        Assert.Equal(Value(1, 0), Value(0, -1));
        Assert.Equal((Cyclotomic)(-1), Value(0, 0) + Value(1, 0));
    }

    [Fact]
    public void ChecksSlotPermutationAndCopiesItsInput()
    {
        var sl = Cuspidal();
        int[] p = [1, 0];
        var f = sl.OrderedConstituent(2, 0, p, 0);
        p[1] = 1;
        Assert.Equal(new[] { 1, 0 }, f.DeterminantPermutation);
        Assert.Throws<ArgumentNullException>(() => sl.OrderedConstituent(2, 0, null!, 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => sl.OrderedConstituent(0, 0, [1, 0], 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => sl.OrderedConstituent(2, 2, [1, 0], 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => sl.OrderedConstituent(2, 0, [1, 0], 0, 0));
        Assert.Throws<ArgumentException>(() => sl.OrderedConstituent(2, 0, p, 0));
        Assert.Throws<ArgumentException>(() => sl.OrderedConstituent(2, 0, [0, 1], 0));
        Assert.Throws<ArgumentException>(() => sl.OrderedConstituent(2, 0, [2, 0], 0));
        var label = new GLJordanClass(4, new GLPrimary("x", 1, 4));
        var shapes = new SLCharacterExpression(label, [new("a", 1, 2), new("b", 1, 1, 1)]);
        Assert.Throws<ArgumentException>(() => shapes.OrderedConstituent(2, 0, [1, 0], 0));
        var cycles = new SLCharacterExpression(label, [new("a", 2, 1), new("b", 1, 1), new("c", 1, 1)]);
        Assert.Throws<ArgumentException>(() => cycles.OrderedConstituent(2, 0, [2, 3, 0, 1], 0));
    }

    [Fact]
    public void ChecksExactTranslationEvenWhenNoHigherTraceSurvives()
    {
        var sl = new SLCharacterExpression(new GLJordanClass(3, new GLPrimary("x", 1, 1, 1, 1)),
            [new("a", 1, 1), new("b", 1, 1), new("c", 1, 1)]);
        var wrong = sl.OrderedConstituent(3, 0, [2, 0, 1], 0);
        Assert.Single(wrong.Components);
        Assert.Throws<ArgumentException>(() => wrong.Specialize(4, [0], [0, 1, 2]));
        var smaller = sl.OrderedConstituent(1, 0, [0, 1, 2], 0);
        Assert.Throws<ArgumentException>(() => smaller.Specialize(4, [0], [0, 1, 2]));
        var nonsquare = sl.OrderedConstituent(3, 0, [1, 2, 0], 0, -1);
        Assert.Throws<ArgumentException>(() => nonsquare.Specialize(4, [0], [0, 1, 2]));
    }

    [Fact]
    public void RetainsZeroQuarticWeightAndChecksTheGenerator()
    {
        var sl = new SLCharacterExpression(new GLJordanClass(4, new GLPrimary("x", 1, 4)),
            [new("a", 1, 1), new("b", 1, 1), new("c", 1, 1), new("d", 1, 1)]);
        var f = sl.OrderedConstituent(4, 1, [1, 2, 3, 0], 0);
        var quartic = Assert.Single(f.Terms, t => t.Order == 4);
        Assert.True(quartic.Coefficient.IsZero);
        Assert.Equal(new SLGaussProduct(4, 1), quartic.Gauss);
        var exact = f.Specialize(5, [0], [0, 1, 2, 3]);
        var trace = Assert.Single(exact.Terms, t => t.Order == 4);
        Assert.False(trace.Gauss.IsZero);
        Assert.True(trace.Contribution.IsZero);
        Assert.Throws<ArgumentException>(() => f.Specialize(5, [0], [0, 3, 2, 1]));
    }

    [Fact]
    public void ChecksBothDomainsAndDistinctBudgets()
    {
        var sl = Cuspidal();
        var f = sl.OrderedConstituent(2, 0, [1, 0], 0);
        Assert.Throws<ArgumentException>(() => f.Specialize(3, [0], [1]));
        Assert.Throws<ArgumentException>(() => f.Specialize(3, [0], [0]));
        Assert.Throws<ArgumentException>(() => f.Specialize(5, [new(1, 4)], [3]));
        Assert.Throws<ArgumentOutOfRangeException>(() =>
            Cuspidal(2).OrderedConstituent(2, 0, [1, 0], 0).Specialize(3, [0], [2]));
        Assert.Throws<InvalidOperationException>(() => sl.OrderedConstituent(2, 0, [1, 0], 0, maximumTerms: 1));
        var small = sl.OrderedConstituent(2, 0, [1, 0], 0, maximumTerms: 2);
        Assert.Throws<InvalidOperationException>(() => small.Specialize(3, [0], [2]));
    }
}
