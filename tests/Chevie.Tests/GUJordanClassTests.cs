using System.Text.Json;

namespace Chevie.Tests;

public class GUJordanClassTests
{
    private sealed record Factor(string Orbit, int Degree, int[] Partition, long FieldDegree, int? NormToDegree);
    private sealed record Condition(string Left, string Right, int Power, bool Inverted);
    private sealed record Sample(int Dimension, Factor[] Input, Factor[] Parameter, Condition[] Conditions,
        string TypeName, bool IsSemisimple, string[] CentralizerOrder, string[] ClassSize, string[] ClassMultiplicity);

    private static readonly Sample[] Samples = JsonSerializer.Deserialize<Sample[]>(
        File.ReadAllText(Path.Combine(AppContext.BaseDirectory, "Fixtures", "gu-jordan.json")),
        new JsonSerializerOptions { PropertyNamingPolicy = JsonNamingPolicy.CamelCase })!;

    public static TheoryData<int> Cases => new(Enumerable.Range(0, Samples.Length));

    [Theory]
    [MemberData(nameof(Cases))]
    public void MatchesSignedOrbitsAndEveryClassPolynomialCoefficient(int index)
    {
        var s = Samples[index];
        var label = new GUJordanClass(s.Dimension,
            s.Input.Select(p => new GUPrimary(p.Orbit, p.Degree, p.Partition)).ToArray());
        Assert.Equal(s.Dimension, label.Dimension);
        Assert.Equal(s.Parameter.Length, label.Primary.Count);
        for (var i = 0; i < s.Parameter.Length; i++)
        {
            var p = s.Parameter[i];
            var actual = label.Primary[i];
            Assert.Equal((p.Orbit, p.Degree, p.FieldDegree, p.NormToDegree),
                (actual.Orbit, actual.Degree, actual.FieldDegree, actual.NormToDegree));
            Assert.Equal(p.Partition, actual.Partition);
            Assert.Equal(p.Partition.Sum(), actual.Multiplicity);
        }
        Assert.Equal(s.Conditions.Select(c => (c.Left, c.Right, c.Power, c.Inverted)), label.OrbitConditions);
        Assert.Equal(s.TypeName, label.TypeName);
        Assert.Equal(s.IsSemisimple, label.IsSemisimple);
        Assert.Equal(new LaurentPolynomial(s.CentralizerOrder.Select(Rational.Parse)), label.CentralizerOrder);
        Assert.Equal(new LaurentPolynomial(s.ClassSize.Select(Rational.Parse)), label.ClassSize);
        Assert.Equal(new LaurentPolynomial(s.ClassMultiplicity.Select(Rational.Parse)), label.ClassMultiplicity);
    }

    [Fact]
    public void OddAndEvenReturnsUseDifferentMultiplicitySpaceOrders()
    {
        var q = LaurentPolynomial.Variable;
        var label = new GUJordanClass(10, new GUPrimary("a", 3, 1, 1), new GUPrimary("b", 2, 1, 1));
        var unitary = q.Pow(3) * (q.Pow(3) + 1) * (q.Pow(6) - 1);
        var split = q.Pow(2) * (q.Pow(2) - 1) * (q.Pow(4) - 1);
        Assert.Equal(unitary * split, label.CentralizerOrder);
    }

    [Fact]
    public void CountsExactSignedPeriodsBeforeAssigningRepeatedPartitions()
    {
        var single = new GUJordanClass(2, new GUPrimary("x", 2, 1));
        var pair = new GUJordanClass(4, new GUPrimary("x", 2, 1), new GUPrimary("y", 2, 1));
        Assert.Equal(Rational.Zero, single.ClassMultiplicity.Evaluate(2));
        Assert.Equal(new Rational(2), single.ClassMultiplicity.Evaluate(3));
        Assert.Equal(Rational.One, pair.ClassMultiplicity.Evaluate(3));
        Assert.Equal(new[] { ("x", "x", 1, true), ("y", "y", 1, true),
            ("y", "x", 0, false), ("y", "x", 1, true) }, pair.OrbitConditions);
    }

    [Fact]
    public void SingleDegreeOnePrimaryAgreesWithUnitaryGreenClassSizes()
    {
        var table = GreenTable.GU(5);
        for (var j = 0; j < table.ColumnNames.Count; j++)
        {
            var label = new GUJordanClass(5, new GUPrimary("a", 1, table.ColumnPartitions[j].ToArray()));
            Assert.Equal(table.ClassSizes[j], label.ClassSize);
        }
    }

    [Fact]
    public void CopiesTheSuppliedOrderAndPartitions()
    {
        int[] blocks = [1, 2];
        GUPrimary[] input = [new("b", 2, blocks), new("a", 1, 1)];
        var label = new GUJordanClass(7, input);
        blocks[0] = 4;
        input[0] = input[1];
        Assert.Equal("b", label.Primary[0].Orbit);
        Assert.Equal(new[] { 2, 1 }, label.Primary[0].Partition);
        Assert.Equal("1:[1] | 2:[2,1]", label.TypeName);
        Assert.Throws<NotSupportedException>(() => ((IList<GUPrimary>)label.Primary)[0] = input[1]);
        Assert.Throws<NotSupportedException>(() => ((IList<int>)label.Primary[0].Partition)[0] = 4);
    }

    [Fact]
    public void RejectsInvalidFormalLabelsAndDimensions()
    {
        Assert.Throws<ArgumentNullException>(() => new GUPrimary(null!, 1, 1));
        Assert.Throws<ArgumentException>(() => new GUPrimary("a b", 1, 1));
        Assert.Throws<ArgumentOutOfRangeException>(() => new GUPrimary("x", 0, 1));
        Assert.Throws<ArgumentNullException>(() => new GUPrimary("x", 1, null!));
        Assert.Throws<ArgumentException>(() => new GUPrimary("x", 1));
        Assert.Throws<ArgumentOutOfRangeException>(() => new GUPrimary("x", 1, 2, 0));
        Assert.Throws<ArgumentOutOfRangeException>(() => new GUJordanClass(0));
        Assert.Throws<ArgumentNullException>("primary", () => new GUJordanClass(1, null!));
        Assert.Throws<ArgumentNullException>("primary", () => new GUJordanClass(1, [null!]));
        Assert.Throws<ArgumentException>("primary", () => new GUJordanClass(1));
        Assert.Throws<ArgumentException>("primary", () =>
            new GUJordanClass(3, new GUPrimary("a", 1, 1), new GUPrimary("a", 2, 1)));
        Assert.Throws<ArgumentException>("primary", () => new GUJordanClass(3, new GUPrimary("a", 2, 2)));
        Assert.Throws<ArgumentException>("primary", () => new GUJordanClass(1, new GUPrimary("a", int.MaxValue, int.MaxValue)));
    }
}
