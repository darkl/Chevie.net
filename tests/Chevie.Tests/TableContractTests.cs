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
