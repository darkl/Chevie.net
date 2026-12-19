using System.Text.Json;

namespace Chevie.Tests;

public class GUUnipotentColumnTests
{
    private sealed record Factor(string Orbit, int Degree, int[] Partition);
    private sealed record Sample(int Dimension, Factor[] Primary, string[] RowNames,
        int[][] RowPartitions, string[][] Values);

    private static readonly Sample[] Samples = JsonSerializer.Deserialize<Sample[]>(
        File.ReadAllText(Path.Combine(AppContext.BaseDirectory, "Fixtures", "gu-unipotent-columns.json")),
        new JsonSerializerOptions { PropertyNamingPolicy = JsonNamingPolicy.CamelCase })!;

    public static TheoryData<int> Cases => new(Enumerable.Range(0, Samples.Length));

    [Theory]
    [MemberData(nameof(Cases))]
    public void MatchesOrdinaryCharacterExpansionWithTrivialTorusCharacter(int index)
    {
        var sample = Samples[index];
        var label = new GUJordanClass(sample.Dimension,
            sample.Primary.Select(p => new GUPrimary(p.Orbit, p.Degree, p.Partition)).ToArray());
        var column = UnipotentValues.GUOnClass(label);
        Assert.Same(label, column.Class);
        Assert.Equal(sample.RowNames, column.RowNames);
        Assert.Equal(sample.RowPartitions.Length, column.RowPartitions.Count);
        Assert.Equal(column.RowNames.Count, sample.Values.Length);
        for (var i = 0; i < sample.Values.Length; i++)
        {
            Assert.Equal(sample.RowPartitions[i], column.RowPartitions[i]);
            Assert.Equal(new LaurentPolynomial(sample.Values[i].Select(Rational.Parse)), column[i]);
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
    public void SingleLinearOrbitRecoversEveryUnipotentColumn(int n)
    {
        var table = UnipotentValues.GU(n);
        for (var j = 0; j < table.ColumnNames.Count; j++)
        {
            int[] blocks = n == 1 ? [1] : table.ColumnPartitions[j].ToArray();
            var column = UnipotentValues.GUOnClass(new GUJordanClass(n, new GUPrimary("a", 1, blocks)));
            Assert.Equal(table.RowNames, column.RowNames);
            for (var i = 0; i < table.RowNames.Count; i++)
            {
                Assert.Equal(table.RowPartitions[i], column.RowPartitions[i]);
                Assert.Equal(table[i, j], column[i]);
            }
        }
    }

    [Fact]
    public void MixedOrbitParitiesPreserveTheCuspidalSeriesAndSuppliedLabels()
    {
        var label = new GUJordanClass(7, new GUPrimary("b", 2, 1, 1), new GUPrimary("a", 1, 2, 1));
        var first = UnipotentValues.GUOnClass(label);
        var second = UnipotentValues.GUOnClass(new GUJordanClass(7,
            new GUPrimary("x", 1, 1, 2), new GUPrimary("y", 2, 1, 1)));
        var q = LaurentPolynomial.Variable;
        Assert.Same(label, first.Class);
        Assert.Equal("b", first.Class.Primary[0].Orbit);
        Assert.Equal("^2A2:1.1", first.RowNames[8]);
        Assert.Equal(-q.Pow(3) - q, first[8]);
        Assert.Equal(LaurentPolynomial.Zero, first[0]);
        Assert.Equal(first.RowNames, second.RowNames);
        for (var i = 0; i < first.RowNames.Count; i++) Assert.Equal(first[i], second[i]);
    }

    [Fact]
    public void MatchesTheIsotropicLineCalculationForTwoUnitaryPlanes()
    {
        // TsChevie, docs/type-a-character-values.md, independent GU₄ mixed check.
        var y = new GUPrimary("y", 1, 1, 1);
        var mixed = UnipotentValues.GUOnClass(new GUJordanClass(4, new GUPrimary("x", 1, 2), y));
        var semisimple = UnipotentValues.GUOnClass(new GUJordanClass(4, new GUPrimary("x", 1, 1, 1), y));
        var q = LaurentPolynomial.Variable;
        Assert.Equal(new[] { 2, 1, 1 }, mixed.RowPartitions[1]);
        Assert.Equal(new[] { 2, 2 }, mixed.RowPartitions[2]);
        Assert.Equal(q, mixed[1]);
        Assert.Equal(LaurentPolynomial.One, mixed[2]);
        Assert.Equal(2 * q - q.Pow(2), semisimple[1]);
        Assert.Equal(q.Pow(2) + 1, semisimple[2]);
    }

    [Fact]
    public void DistinguishesPhysicalCyclesInDimensionTwo()
    {
        var separate = UnipotentValues.GUOnClass(new GUJordanClass(2,
            new GUPrimary("x", 1, 1), new GUPrimary("y", 1, 1)));
        var paired = UnipotentValues.GUOnClass(new GUJordanClass(2, new GUPrimary("z", 2, 1)));
        Assert.Equal(-LaurentPolynomial.One, separate[0]);
        Assert.Equal(LaurentPolynomial.One, paired[0]);
        Assert.Equal(Rational.Zero, paired.Class.ClassMultiplicity.Evaluate(2));
    }

    [Fact]
    public void RequiresAClassAndProvidesReadOnlyRowLabels()
    {
        Assert.Throws<ArgumentNullException>("label", () => UnipotentValues.GUOnClass(null!));
        var column = UnipotentValues.GUOnClass(new GUJordanClass(3, new GUPrimary("b", 3, 1)));
        Assert.Throws<NotSupportedException>(() => ((IList<string>)column.RowNames)[0] = "changed");
        Assert.Throws<NotSupportedException>(() => ((IList<int>)column.RowPartitions[0])[0] = 3);
        Assert.Throws<NotSupportedException>(() => ((System.Collections.IList)column.RowPartitions)[0] = column.RowPartitions[1]);
    }
}
