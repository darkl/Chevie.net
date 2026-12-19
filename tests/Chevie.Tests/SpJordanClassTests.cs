using System.Text.Json;

namespace Chevie.Tests;

public class SpJordanClassTests
{
    private sealed record Factor(string Orbit, int Degree, int Sign, int[] Partition, long FieldDegree, int? NormToDegree);
    private sealed record RootBlock(string Root, int Rank, string UnipotentLabel, int[] Partition,
        int GeometricClassIndex, int ComponentRepresentative, string SimilitudePartner);
    private sealed record Capacity(int Degree, int Sign, int Required, string[] Available);
    private sealed record Sample(int Dimension, string TypeName, Factor[] Primary, RootBlock[] SelfDual,
        Capacity[] Capacities, string[] ClassMultiplicity, string[] CentralizerOrder, string[] ClassSize);

    private static readonly Sample[] Samples = JsonSerializer.Deserialize<Sample[]>(
        File.ReadAllText(Path.Combine(AppContext.BaseDirectory, "Fixtures", "sp-jordan.json")),
        new JsonSerializerOptions { PropertyNamingPolicy = JsonNamingPolicy.CamelCase })!;

    public static TheoryData<int> Cases => new(Enumerable.Range(0, Samples.Length));

    // Reverse both lists and each partition to exercise the canonical order independently.
    private static SpJordanClass Label(Sample s) => new(s.Dimension,
        s.Primary.Reverse().Select(p => new SpPrimary(p.Degree, p.Sign, p.Partition.Reverse().ToArray())).ToArray(),
        s.SelfDual.Reverse().Select(b => new SpSelfDualBlock(b.Root == "plus" ? 1 : -1, b.Rank, b.UnipotentLabel)).ToArray());

    private static LaurentPolynomial Polynomial(string[] coefficients) => new(coefficients.Select(Rational.Parse));

    [Theory]
    [MemberData(nameof(Cases))]
    public void MatchesOrderedTraceOrbitsRationalColumnsAndAllCoefficients(int index)
    {
        var s = Samples[index];
        var label = Label(s);
        Assert.Equal(s.Dimension, label.Dimension);
        Assert.Equal(s.TypeName, label.TypeName);
        Assert.Equal(s.Primary.Length, label.Primary.Count);
        for (var i = 0; i < s.Primary.Length; i++)
        {
            var p = s.Primary[i];
            var (orbit, block) = label.Primary[i];
            Assert.Equal((p.Orbit, p.Degree, p.Sign, p.FieldDegree, p.NormToDegree),
                (orbit, block.Degree, block.Sign, block.FieldDegree, block.NormToDegree));
            Assert.Equal(p.Partition, block.Partition);
            Assert.Equal(p.Partition.Sum(), block.Multiplicity);
        }
        Assert.Equal(s.SelfDual.Length, label.SelfDual.Count);
        for (var i = 0; i < s.SelfDual.Length; i++)
        {
            var p = s.SelfDual[i];
            var actual = label.SelfDual[i];
            Assert.Equal((p.Root == "plus" ? 1 : -1, p.Rank, p.UnipotentLabel),
                (actual.Root, actual.Rank, actual.UnipotentLabel));
            Assert.Equal(p.Partition, actual.Partition);
            Assert.Equal((p.GeometricClassIndex, p.ComponentRepresentative, p.SimilitudePartner),
                (actual.GeometricClassIndex, actual.ComponentRepresentative, actual.SimilitudePartner));
        }
        Assert.Equal(s.Capacities.Select(c => (c.Degree, c.Sign, c.Required, Polynomial(c.Available))),
            label.OrbitCapacities);
        Assert.Equal(s.Primary.All(p => p.Partition[0] == 1) && s.SelfDual.All(b => b.Partition[0] == 1),
            label.IsSemisimple);
        Assert.Equal(Polynomial(s.ClassMultiplicity), label.ClassMultiplicity);
        Assert.Equal(Polynomial(s.CentralizerOrder), label.CentralizerOrder);
        Assert.Equal(Polynomial(s.ClassSize), label.ClassSize);
    }

    [Theory]
    [InlineData(2)]
    [InlineData(4)]
    public void CompleteSmallRankProfilesAccountForEveryElement(int dimension)
    {
        var q = LaurentPolynomial.Variable;
        var order = LaurentPolynomial.One;
        for (var i = 1; i <= dimension / 2; i++) order *= q.Pow(2 * i - 1) * (q.Pow(2 * i) - 1);
        var total = Samples.Where(s => s.Dimension == dimension).Select(Label)
            .Aggregate(LaurentPolynomial.Zero, (sum, c) => sum + c.ClassSize * c.ClassMultiplicity);
        Assert.Equal(order, total);
    }

    [Fact]
    public void RetainsBothRationalFormsAndTheirDifferentSizes()
    {
        var a = new SpJordanClass(4, [], new SpSelfDualBlock(1, 2, "22(11)"));
        var b = new SpJordanClass(4, [], new SpSelfDualBlock(1, 2, "22(2)"));
        Assert.Equal(a.SelfDual[0].Partition, b.SelfDual[0].Partition);
        Assert.NotEqual(a.TypeName, b.TypeName);
        Assert.NotEqual(a.ClassSize, b.ClassSize);
    }

    [Fact]
    public void RepeatedFactorsRequireDistinctTraceOrbits()
    {
        var p = new SpPrimary(1, 1, 1);
        var pair = new SpJordanClass(4, [p, p]);
        Assert.Equal(Rational.Zero, pair.ClassMultiplicity.Evaluate(5));
        Assert.Equal(Rational.One, pair.ClassMultiplicity.Evaluate(7));
        Assert.Equal(new[] { "x1", "x2" }, pair.Primary.Select(x => x.Orbit));
    }

    [Fact]
    public void SnapshotsTheInputs()
    {
        int[] parts = [1, 2];
        SpPrimary[] primary = [new(1, -1, parts)];
        SpSelfDualBlock[] roots = [new(-1, 1, "11")];
        var label = new SpJordanClass(8, primary, roots);
        parts[0] = 4;
        primary[0] = new(1, 1, 1);
        roots[0] = new(1, 1, "11");
        Assert.Equal(-1, label.Primary[0].Block.Sign);
        Assert.Equal(new[] { 2, 1 }, label.Primary[0].Block.Partition);
        Assert.Equal(-1, label.SelfDual[0].Root);
        Assert.Throws<NotSupportedException>(() => ((IList<int>)label.Primary[0].Block.Partition)[0] = 4);
    }

    [Fact]
    public void RejectsInvalidFactorsRootsColumnsAndDimensions()
    {
        Assert.Throws<ArgumentOutOfRangeException>(() => new SpPrimary(0, 1, 1));
        Assert.Throws<ArgumentOutOfRangeException>(() => new SpPrimary(1, 0, 1));
        Assert.Throws<ArgumentException>(() => new SpPrimary(1, 1));
        Assert.Throws<ArgumentOutOfRangeException>(() => new SpPrimary(1, 1, 0));
        Assert.Throws<ArgumentNullException>(() => new SpPrimary(1, -1, null!));
        Assert.Throws<ArgumentOutOfRangeException>(() => new SpSelfDualBlock(0, 1, "11"));
        Assert.Throws<ArgumentOutOfRangeException>(() => new SpSelfDualBlock(1, 0, "11"));
        Assert.Throws<ArgumentException>(() => new SpSelfDualBlock(1, 1, "2"));
        Assert.Throws<ArgumentException>(() => new SpSelfDualBlock(-1, 2, "2(11)"));
        Assert.Throws<ArgumentNullException>(() => new SpJordanClass(2, null!));
        Assert.Throws<ArgumentNullException>(() => new SpJordanClass(2, [null!]));
        Assert.Throws<ArgumentNullException>(() => new SpJordanClass(2, [], [null!]));
        Assert.Throws<ArgumentOutOfRangeException>(() => new SpJordanClass(0, []));
        Assert.Throws<ArgumentOutOfRangeException>(() => new SpJordanClass(3, []));
        Assert.Throws<ArgumentException>(() => new SpJordanClass(4, [new(1, 1, 1)]));
        Assert.Throws<ArgumentException>(() => new SpJordanClass(4, [], new(1, 1, "11"), new(1, 1, "2(2)")));
    }
}
