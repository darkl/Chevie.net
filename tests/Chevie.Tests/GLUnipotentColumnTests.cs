using System.Text.Json;

namespace Chevie.Tests;

public class GLUnipotentColumnTests
{
    private sealed record Factor(string Orbit, int Degree, int[] Partition);
    private sealed record Sample(int Dimension, Factor[] Primary, string[] RowNames,
        int[][] RowPartitions, string[][] Values);

    private static readonly Sample[] Samples = JsonSerializer.Deserialize<Sample[]>(
        File.ReadAllText(Path.Combine(AppContext.BaseDirectory, "Fixtures", "gl-unipotent-columns.json")),
        new JsonSerializerOptions { PropertyNamingPolicy = JsonNamingPolicy.CamelCase })!;

    public static TheoryData<int> Cases => new(Enumerable.Range(0, Samples.Length));

    [Theory]
    [MemberData(nameof(Cases))]
    public void MatchesOrdinaryCharacterExpansionWithTrivialTorusCharacter(int index)
    {
        var sample = Samples[index];
        var label = new GLJordanClass(sample.Dimension,
            sample.Primary.Select(p => new GLPrimary(p.Orbit, p.Degree, p.Partition)).ToArray());
        var column = UnipotentValues.GLOnClass(label);
        Assert.Same(label, column.Class);
        Assert.Equal(sample.RowNames, column.RowNames);
        Assert.Equal(sample.RowPartitions.Length, column.RowPartitions.Count);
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
    public void SingleLinearOrbitRecoversEveryUnipotentColumn(int n)
    {
        var table = UnipotentValues.GL(n);
        for (var j = 0; j < table.ColumnNames.Count; j++)
        {
            int[] blocks = n == 1 ? [1] : table.ColumnPartitions[j].ToArray();
            var column = UnipotentValues.GLOnClass(new GLJordanClass(n, new GLPrimary("a", 1, blocks)));
            Assert.Equal(table.RowNames, column.RowNames);
            for (var i = 0; i < table.RowNames.Count; i++)
            {
                Assert.Equal(table.RowPartitions[i], column.RowPartitions[i]);
                Assert.Equal(table[i, j], column[i]);
            }
        }
    }

    [Fact]
    public void PermutingAndRenamingOrbitsPreservesTheMixedColumn()
    {
        var first = UnipotentValues.GLOnClass(new GLJordanClass(6,
            new GLPrimary("b", 2, 1, 1), new GLPrimary("a", 1, 2)));
        var second = UnipotentValues.GLOnClass(new GLJordanClass(6,
            new GLPrimary("x", 1, 2), new GLPrimary("y", 2, 1, 1)));
        Assert.Equal("222", first.RowNames[3]);
        Assert.Equal(LaurentPolynomial.Variable.Pow(2) + 1, first[3]);
        Assert.Equal(LaurentPolynomial.Zero, first[0]);
        for (var i = 0; i < first.RowNames.Count; i++) Assert.Equal(first[i], second[i]);
    }

    [Fact]
    public void RegularEllipticColumnHasAlternatingHookValuesBeyondTheFixtures()
    {
        var column = UnipotentValues.GLOnClass(new GLJordanClass(11, new GLPrimary("a", 11, 1)));
        Assert.Equal(56, column.RowNames.Count);
        for (var i = 0; i < column.RowNames.Count; i++)
        {
            var parts = column.RowPartitions[i];
            var hook = parts.Count == 1 || parts[1] == 1;
            LaurentPolynomial expected = hook ? (parts.Count % 2 == 1 ? 1 : -1) : 0;
            Assert.Equal(expected, column[i]);
        }
    }

    [Fact]
    public void RequiresAClassAndProvidesReadOnlyRowLabels()
    {
        Assert.Throws<ArgumentNullException>(() => UnipotentValues.GLOnClass(null!));
        var column = UnipotentValues.GLOnClass(new GLJordanClass(2, new GLPrimary("b", 2, 1)));
        Assert.Throws<NotSupportedException>(() => ((IList<string>)column.RowNames)[0] = "changed");
        Assert.Throws<NotSupportedException>(() => ((IList<int>)column.RowPartitions[0])[0] = 3);
        Assert.Throws<NotSupportedException>(() => ((System.Collections.IList)column.RowPartitions)[0] = column.RowPartitions[1]);
    }
}
