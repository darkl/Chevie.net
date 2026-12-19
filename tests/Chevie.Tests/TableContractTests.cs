using Chevie;

namespace Chevie.Tests;

public class TableContractTests
{
    [Theory]
    [InlineData(1)]
    [InlineData(2)]
    [InlineData(3)]
    [InlineData(4)]
    public void GreenAndCharacterTablesShareClassConventions(int n)
    {
        CheckColumns(GreenTable.GL(n), UnipotentValues.GL(n));
        CheckColumns(GreenTable.GU(n), UnipotentValues.GU(n));
    }

    private static void CheckColumns(GreenTable green, UnipotentValues characters)
    {
        Assert.Equal(green.ColumnNames, characters.ColumnNames);
        Assert.Equal(green.ClassSizes, characters.ClassSizes);
        for (var j = 0; j < green.ColumnNames.Count; j++)
            Assert.Equal(green.ColumnPartitions[j], characters.ColumnPartitions[j]);
    }

    [Fact]
    public void OnlyTheOddSpGreenTableAddsACuspidalRowInRankOne()
    {
        var odd = GreenTable.Sp(2);
        Assert.Equal(new[] { "11", "2", "cuspidal" }, odd.RowNames);
        Assert.Empty(odd.RowPartitions[2]);
        var names = new[] { "11", "2" };
        Assert.Equal(names, GreenTable.GSp(2).RowNames);
        Assert.Equal(names, GreenTable.PSp(2).RowNames);
        Assert.Equal(names, GreenTable.SpCharacteristicTwo(2).RowNames);
        Assert.Equal(names, GreenTable.GSpCharacteristicTwo(2).RowNames);
        Assert.Equal(names, GreenTable.PSpCharacteristicTwo(2).RowNames);
        var characters = new[]
        {
            UnipotentValues.Sp(2), UnipotentValues.GSp(2), UnipotentValues.PSp(2),
            UnipotentValues.SpCharacteristicTwo(2), UnipotentValues.GSpCharacteristicTwo(2),
            UnipotentValues.PSpCharacteristicTwo(2)
        };
        foreach (var table in characters)
        {
            Assert.Equal(names, table.RowNames);
            Assert.Empty(table.RowSymbols);
            Assert.Equal(odd.RowPartitions[0], table.RowPartitions[0]);
            Assert.Equal(odd.RowPartitions[1], table.RowPartitions[1]);
            Assert.Throws<NotSupportedException>(() => ((IList<int>)table.RowPartitions[0])[0] = 9);
        }
    }

    [Fact]
    public void SymplecticClassAndSignedCycleLabelsAreReadOnly()
    {
        var table = GreenTable.Sp(4);
        var cycles = table.RowBipartitions.First(pair => pair.Positive.Count > 0 && pair.Negative.Count > 0);
        Assert.Throws<NotSupportedException>(() => ((IList<int>)cycles.Positive)[0] = 9);
        Assert.Throws<NotSupportedException>(() => ((IList<int>)cycles.Negative)[0] = 9);
        Assert.Throws<NotSupportedException>(() => ((IList<int>)table.ColumnPartitions[0])[0] = 9);
        Assert.Throws<NotSupportedException>(() => ((IList<(int, int)>)table.Classes)[0] = (9, 9));
    }
}
