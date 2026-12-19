using System.Text.Json;
using Chevie;

namespace Chevie.Tests;

internal sealed record TypeAReference(int N, string[] RowNames, string[] ColumnNames,
    int[][] RowPartitions, int[][] ColumnPartitions, string[][] ClassSizes, string[][][] Values)
{
    internal static TypeAReference[] Load(string file) => JsonSerializer.Deserialize<TypeAReference[]>(
        File.ReadAllText(Path.Combine(AppContext.BaseDirectory, "Fixtures", file)),
        new JsonSerializerOptions { PropertyNamingPolicy = JsonNamingPolicy.CamelCase })!;

    private static LaurentPolynomial Polynomial(string[] coefficients) =>
        new(coefficients.Select(Rational.Parse));

    internal void Check(string family, UnipotentClassTable table)
    {
        Assert.Equal(RowNames, table.RowNames);
        Assert.Equal(ColumnNames, table.ColumnNames);
        Assert.Equal(RowPartitions.Length, table.RowPartitions.Count);
        Assert.Equal(ColumnPartitions.Length, table.ColumnPartitions.Count);
        Assert.Equal(ClassSizes.Select(Polynomial), table.ClassSizes);
        for (var i = 0; i < Values.Length; i++)
        {
            Assert.Equal(RowPartitions[i], table.RowPartitions[i]);
            Assert.Equal(ColumnPartitions[i], table.ColumnPartitions[i]);
            for (var j = 0; j < Values[i].Length; j++)
            {
                var expected = Polynomial(Values[i][j]);
                var actual = table[i, j];
                Assert.True(expected == actual, $"{family}({N}) [{i}, {j}] expected {expected}, got {actual}");
            }
        }
    }
}
