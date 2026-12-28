using System.Numerics;

namespace Chevie.Tests;

public class SOOddIndependentTests
{
    [Fact]
    public void SOThreeOverThreeRecoversTheOrdinaryCharacterTableOfS4()
    {
        var so = OrdinaryCharacterSelector.SOOdd(1);
        var rows = so.Characters().Items.Where(r => so.Multiplicity(r.Id, 3) > 0).ToArray();
        var columns = so.Classes().Items.Where(c => so.Multiplicity(c.Id, 3) > 0).ToArray();
        // Cycle types 4, 2.1.1, 2.2, 1.1.1.1, 3.1 in the native SO order.
        int[][] expected = [[0, 0, 2, 2, -1], [-1, 1, -1, 3, 0], [1, 1, 1, 1, 1],
            [1, -1, -1, 3, 0], [-1, -1, 1, 1, 1]];
        Assert.Equal(5, rows.Length);
        Assert.Equal(5, columns.Length);
        for (var i = 0; i < 5; i++)
        for (var j = 0; j < 5; j++)
        {
            var result = so.Specialize(rows[i].Id, columns[j].Id, 3,
                j == 0 ? new Dictionary<string, Rational> { ["x1"] = new(1, 4) } : [],
                i == 0 ? [BigInteger.One] : []);
            Assert.Equal<Cyclotomic>(expected[i][j], result.Value);
        }
    }

    [Fact]
    public void NativeJordanInputsMatchSelectionAndRetainTheirVectorPartitions()
    {
        var primary = new[] { new SpPrimary(1, 1, 1) };
        var label = new SOOddJordanClass(7, primary, new(1, 0, "1"), new(-1, 2, "2,2(11)", 1));
        primary[0] = new(1, -1, 1);
        Assert.Equal(1, label.Primary.Single().Block.Sign);
        Assert.Equal(1, label.PositiveDiscriminantSign);
        Assert.Equal(new[] { 3, 1 }, label.Negative!.Partition);
        var direct = new SOOddCharacterExpression(label, [new("eta", 1, 1, 1)], new(2, 5));
        var so = OrdinaryCharacterSelector.SOOdd(3);
        var row = so.Characters(limit: 200).Items.Single(r => r.Label == "(0,1,2 | ) +1[1]");
        var column = so.Classes(limit: 200).Items.Single(c => c.Label == "+ 1 − split 2,2(11) +1[1]");
        var selected = so.Expression(row.Id, column.Id);
        Assert.Equal(column.CentralizerOrder, label.CentralizerOrder);
        Assert.Equal(column.Multiplicity, label.ClassMultiplicity);
        Assert.Equal(selected.Degree, direct.Degree);
        Assert.Equal(selected.Specialize(5, [new(1, 4)], [1]).Value,
            direct.Specialize(5, [new(1, 4)], [1]).Value);
        var rankOne = new SOOddSelfDualBlock(1, 1, "2");
        Assert.Equal(new[] { 3 }, rankOne.Partition);
    }

    [Theory]
    [InlineData(1)]
    [InlineData(2)]
    public void RestrictsToTheExistingUnipotentTables(int rank)
    {
        var so = OrdinaryCharacterSelector.SOOdd(rank);
        var table = UnipotentValues.SO(2 * rank + 1);
        var rows = so.Characters(limit: 200).Items.Where(r => r.Orbits.Count == 0 && r.Negative == null).ToArray();
        var columns = so.Classes(limit: 200).Items.Where(c => c.Blocks[0].Rank == rank).ToArray();
        Assert.Equal(table.RowNames.Count, rows.Length);
        foreach (var c in columns)
        {
            var j = table.ColumnNames.ToList().IndexOf(c.Blocks[0].Label);
            for (var i = 0; i < rows.Length; i++)
            {
                var f = so.Expression(rows[i].Id, c.Id);
                Assert.Equal(table[i, j], f.Terms.Aggregate(LaurentPolynomial.Zero, (a, t) => a + t.Coefficient));
            }
        }
    }

    [Fact]
    public void ValidatesMarkedOrbitsBeforeSpecializingATorusMiss()
    {
        var so = OrdinaryCharacterSelector.SOOdd(2);
        var row = so.Characters().Items.Single(r => r.Label == "(0 | ) +2[1]");
        var column = so.Classes().Items[0];
        var f = so.Expression(row.Id, column.Id);
        Assert.Empty(f.Terms);
        var phases = new Rational[] { new(1, 6), new(1, 3) };
        Assert.Equal(Cyclotomic.Zero, f.Specialize(7, phases, [BigInteger.One]).Value);
        Assert.Throws<ArgumentException>(() => f.Specialize(7, [new(1, 6), new(5, 6)], [BigInteger.One]));
        Assert.Throws<ArgumentException>(() => f.Specialize(7, phases, [new BigInteger(8)]));
    }

    [Fact]
    public void EnforcesTheOddVectorAndRationalLabelDomain()
    {
        Assert.Throws<ArgumentException>(() => new SOOddSelfDualBlock(-1, 1, "11"));
        Assert.Throws<ArgumentException>(() => new SOOddSelfDualBlock(1, 1, "2", 1));
        Assert.Throws<ArgumentException>(() => new SOOddSelfDualBlock(-1, 2, "11,2", -1));
        Assert.Throws<ArgumentOutOfRangeException>(() => new SOOddJordanClass(4, [], new(1, 0, "1")));
        Assert.Throws<ArgumentException>(() => new SOOddJordanClass(3, [], new(1, 0, "1")));
        var label = new SOOddJordanClass(3, [], new(1, 1, "2"));
        Assert.Throws<ArgumentException>(() => new SOOddCharacterExpression(label, [], positive: new(2, 0)));
        var f = new SOOddCharacterExpression(label, [], positive: new(1, 1));
        Assert.Throws<ArgumentOutOfRangeException>(() => f.Specialize(4, [], []));
        Assert.Throws<ArgumentOutOfRangeException>(() => f.Specialize(15, [], []));
        Assert.Throws<ArgumentException>(() => f.Specialize(3, [Rational.Zero], []));
        Assert.Throws<ArgumentException>(() => f.Specialize(3, [], [BigInteger.One]));
    }
}
