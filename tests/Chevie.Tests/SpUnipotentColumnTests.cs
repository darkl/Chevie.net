using static Chevie.Tests.SymbolicFixture;

namespace Chevie.Tests;

public class SpUnipotentColumnTests
{
    private sealed record Factor(int Degree, int Sign, int[] Partition);
    private sealed record Block(string Root, int Rank, string UnipotentLabel);
    private sealed record Sample(int Dimension, Factor[] Primary, Block[] SelfDual, string TypeName, string[][] Rows);

    private static readonly Sample[] Samples = Read<Sample>("sp-unipotent-columns.json");

    public static TheoryData<int> Cases => new(Enumerable.Range(0, Samples.Length));

    private static SpJordanClass ClassOf(Sample s) => new(s.Dimension,
        s.Primary.Select(p => new SpPrimary(p.Degree, p.Sign, p.Partition)).ToArray(),
        s.SelfDual.Select(b => new SpSelfDualBlock(SpRoot(b.Root), b.Rank, b.UnipotentLabel)).ToArray());

    [Theory]
    [MemberData(nameof(Cases))]
    public void MatchesAllOrderedCharactersOnTheRationalProfile(int index)
    {
        var s = Samples[index];
        var label = ClassOf(s);
        var column = UnipotentValues.SpOnClass(label);
        Assert.Same(label, column.Class);
        Assert.Equal(s.TypeName, column.Class.TypeName);
        Assert.Equal(s.Rows.Select(row => row[0]), column.RowNames);
        for (var i = 0; i < s.Rows.Length; i++)
            Assert.Equal(Polynomial(s.Rows[i][1..]), column[i]);
    }

    [Theory]
    [MemberData(nameof(Cases))]
    public void ResidualCharactersWithoutLinearFactorsRecoverEveryRow(int index)
    {
        var s = Samples[index];
        var label = ClassOf(s);
        for (var i = 0; i < s.Rows.Length; i++)
        {
            var residual = new SpResidualCharacter(s.Dimension / 2, i);
            Assert.Equal(s.Rows[i][0], residual.RowName);
            var row = new SpLeviCharacterExpression(label, residual, []);
            var expected = Polynomial(s.Rows[i][1..]);
            if (expected.IsZero) Assert.Empty(row.Terms);
            else
            {
                var term = Assert.Single(row.Terms);
                Assert.Empty(term.Arguments);
                Assert.Equal(expected, term.Coefficient);
            }
        }
    }

    [Fact]
    public void ComponentSignsSeparateTheCuspidalValuesEvenWhenTheTorusValuesAgree()
    {
        var same = new SpJordanClass(4, [], new(1, 1, "2(11)"), new(-1, 1, "2(11)"));
        var opposite = new SpJordanClass(4, [], new(1, 1, "2(11)"), new(-1, 1, "2(2)"));
        int[][] words = [[], [0], [1], [0, 1], [0, 1, 0, 1]];
        foreach (var word in words)
        {
            string[] names = word is [1] or [0, 1] ? ["a"] : ["a", "b"];
            LaurentPolynomial Value(SpJordanClass label) =>
                new SpDeligneLusztigExpression(label, word, names).TrivialCharacterValue;
            Assert.Equal(Value(same), Value(opposite));
        }

        var a = UnipotentValues.SpOnClass(same);
        var b = UnipotentValues.SpOnClass(opposite);
        Assert.Equal("(0,1,2|)", a.RowNames[5]);
        var q = LaurentPolynomial.Variable;
        Assert.Equal(q - 1, 2 * a[5]);
        Assert.Equal(-q - 1, 2 * b[5]);
    }

    [Theory]
    [InlineData(2)]
    [InlineData(4)]
    [InlineData(6)]
    public void CentralTranslationPreservesEveryLocalColumn(int dimension)
    {
        var table = UnipotentValues.Sp(dimension);
        for (var j = 0; j < table.ColumnNames.Count; j++)
        {
            var label = new SpJordanClass(dimension, [], new SpSelfDualBlock(-1, dimension / 2, table.ColumnNames[j]));
            var column = UnipotentValues.SpOnClass(label);
            Assert.Equal(table.RowNames, column.RowNames);
            Assert.Equal(table.RowPartitions, column.RowPartitions);
            Assert.Equal(table.RowSymbols.Count, column.RowSymbols.Count);
            for (var i = 0; i < table.RowSymbols.Count; i++)
            {
                Assert.Equal(table.RowSymbols[i].Upper, column.RowSymbols[i].Upper);
                Assert.Equal(table.RowSymbols[i].Lower, column.RowSymbols[i].Lower);
            }
            for (var i = 0; i < table.RowNames.Count; i++) Assert.Equal(table[i, j], column[i]);
        }
    }

    [Fact]
    public void RejectsMissingClass() =>
        Assert.Throws<ArgumentNullException>(() => UnipotentValues.SpOnClass(null!));
}
