using System.Text.Json;

namespace Chevie.Tests;

public class GLJordanClassTests
{
    private sealed record Factor(string Orbit, int Degree, int[] Partition);
    private sealed record Condition(string Left, string Right, int Power);
    private sealed record Sample(int Dimension, Factor[] Input, Factor[] Parameter, Condition[] Conditions,
        string TypeName, string[] CentralizerOrder, string[] ClassSize, string[] ClassMultiplicity);

    private static readonly Sample[] Samples = JsonSerializer.Deserialize<Sample[]>(
        File.ReadAllText(Path.Combine(AppContext.BaseDirectory, "Fixtures", "gl-jordan.json")),
        new JsonSerializerOptions { PropertyNamingPolicy = JsonNamingPolicy.CamelCase })!;

    public static TheoryData<int> Cases => new(Enumerable.Range(0, Samples.Length));

    [Theory]
    [MemberData(nameof(Cases))]
    public void MatchesThePinnedClassParameterAndAllCoefficients(int index)
    {
        var expected = Samples[index];
        var primary = expected.Input.Select(p => new GLPrimary(p.Orbit, p.Degree, p.Partition)).ToArray();
        var actual = new GLJordanClass(expected.Dimension, primary);
        Assert.Equal(expected.Dimension, actual.Dimension);
        Assert.Equal(expected.Parameter.Length, actual.Primary.Count);
        for (var i = 0; i < expected.Parameter.Length; i++)
        {
            var p = expected.Parameter[i];
            Assert.Equal(p.Orbit, actual.Primary[i].Orbit);
            Assert.Equal(p.Degree, actual.Primary[i].Degree);
            Assert.Equal(p.Partition, actual.Primary[i].Partition);
            Assert.Equal(p.Partition.Sum(), actual.Primary[i].Multiplicity);
        }
        Assert.Equal(expected.Conditions.Select(c => (c.Left, c.Right, c.Power)), actual.OrbitConditions);
        Assert.Equal(expected.TypeName, actual.TypeName);
        Assert.Equal(new LaurentPolynomial(expected.CentralizerOrder.Select(Rational.Parse)), actual.CentralizerOrder);
        Assert.Equal(new LaurentPolynomial(expected.ClassSize.Select(Rational.Parse)), actual.ClassSize);
        Assert.Equal(new LaurentPolynomial(expected.ClassMultiplicity.Select(Rational.Parse)), actual.ClassMultiplicity);
    }

    [Fact]
    public void SnapshotsBothLevelsAndPreservesTheAssignmentOfOrbits()
    {
        int[] blocks = [1, 2];
        GLPrimary[] input = [new("b", 2, blocks), new("a", 1, 1)];
        var label = new GLJordanClass(7, input);
        Assert.Equal(new[] { 1, 2 }, blocks);
        blocks[0] = 9;
        input[0] = input[1];
        Assert.Equal("b", label.Primary[0].Orbit);
        Assert.Equal(new[] { 2, 1 }, label.Primary[0].Partition);
        Assert.Equal("1:[1] | 2:[2,1]", label.TypeName);
        Assert.Throws<NotSupportedException>(() => ((IList<GLPrimary>)label.Primary)[0] = input[1]);
        Assert.Throws<NotSupportedException>(() => ((IList<int>)label.Primary[0].Partition)[0] = 7);
    }

    [Fact]
    public void RepeatedPrimaryTypesUseDistinctOrbitsAndRespectFieldCapacity()
    {
        var label = new GLJordanClass(4, new GLPrimary("b", 2, 1), new GLPrimary("c", 2, 1));
        Assert.Equal(new[] { ("b", "b", 1), ("c", "c", 1), ("c", "b", 0), ("c", "b", 1) },
            label.OrbitConditions);
        Assert.Equal(Rational.Zero, label.ClassMultiplicity.Evaluate(2));
        Assert.Equal(new Rational(3), label.ClassMultiplicity.Evaluate(3));
    }

    [Fact]
    public void SingleLinearPrimaryAgreesWithUnipotentClassSizes()
    {
        var green = GreenTable.GL(5);
        for (var j = 0; j < green.ColumnNames.Count; j++)
        {
            var label = new GLJordanClass(5, new GLPrimary("a", 1, green.ColumnPartitions[j].ToArray()));
            Assert.Equal(green.ClassSizes[j], label.ClassSize);
        }
    }

    [Theory]
    [InlineData("")] [InlineData("3a")] [InlineData("a-b")] [InlineData("a b")] [InlineData("x\n")]
    public void RejectsInvalidOrbitIdentifiers(string name) =>
        Assert.ThrowsAny<ArgumentException>(() => new GLPrimary(name, 1, 1));

    [Theory]
    [InlineData(0)] [InlineData(-1)]
    public void RequiresPositiveDimensionsDegreesAndParts(int invalid)
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => new GLJordanClass(invalid));
        Assert.Throws<ArgumentOutOfRangeException>(() => new GLPrimary("a", invalid, 1));
        Assert.Throws<ArgumentOutOfRangeException>(() => new GLPrimary("a", 1, 2, invalid));
    }

    [Fact]
    public void RejectsMissingData()
    {
        Assert.Throws<ArgumentNullException>(() => new GLPrimary(null!, 1, 1));
        Assert.Throws<ArgumentNullException>(() => new GLPrimary("a", 1, null!));
        Assert.Throws<ArgumentException>(() => new GLPrimary("a", 1));
        Assert.Throws<ArgumentNullException>("primary", () => new GLJordanClass(1, null!));
        Assert.Throws<ArgumentNullException>("primary", () => new GLJordanClass(1, [null!]));
        Assert.Throws<ArgumentException>("primary", () => new GLJordanClass(1));
    }

    [Fact]
    public void RejectsRepeatedLabelsAndIncorrectWeightedDimensions()
    {
        var a = new GLPrimary("a", 1, 1);
        Assert.Throws<ArgumentException>("primary", () => new GLJordanClass(2, a, a));
        Assert.Throws<ArgumentException>("primary", () => new GLJordanClass(3, a, new GLPrimary("a", 2, 1)));
        Assert.Throws<ArgumentException>("primary", () => new GLJordanClass(3, new GLPrimary("x", 2, 2, 1)));
        Assert.Throws<ArgumentException>("primary", () => new GLJordanClass(1, new GLPrimary("x", int.MaxValue, int.MaxValue)));
    }
}
