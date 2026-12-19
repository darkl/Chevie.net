using static Chevie.SymplecticTableData;

namespace Chevie;

/// <summary>Generalized Green functions for a split symplectic group in odd characteristic.</summary>
public sealed class SymplecticGreenTable
{
    private readonly SquareRootPolynomial[,] values;

    /// <summary>Relative Weyl class labels in generalized Springer series order.</summary>
    public IReadOnlyList<string> RowNames { get; }

    /// <summary>Signed cycle types. Sp(2) uses the type A labels in RowPartitions instead.</summary>
    public IReadOnlyList<(IReadOnlyList<int> Positive, IReadOnlyList<int> Negative)> RowBipartitions { get; }

    /// <summary>Type A cycle partitions for Sp(2), empty partitions in higher ranks.</summary>
    public IReadOnlyList<IReadOnlyList<int>> RowPartitions { get; }

    /// <summary>Rational class labels, including component-group conjugacy classes.</summary>
    public IReadOnlyList<string> ColumnNames { get; }

    /// <summary>Jordan partitions in column order, repeated for distinct rational forms.</summary>
    public IReadOnlyList<IReadOnlyList<int>> ColumnPartitions { get; }

    /// <summary>Zero-based geometric class and component class indices for each column.</summary>
    public IReadOnlyList<(int Geometric, int Component)> Classes { get; }

    /// <summary>Rational class cardinalities as polynomials in q.</summary>
    public IReadOnlyList<LaurentPolynomial> ClassSizes { get; }

    /// <summary>The exact value in v = √q at a zero-based row and column.</summary>
    public SquareRootPolynomial this[int row, int column] => values[row, column];

    internal SymplecticGreenTable(int dimension)
    {
        var data = new SymplecticTableData(dimension);
        var rank = data.Rank;
        var series = data.Series;
        var labels = series.SelectMany(s => s.Labels).ToArray();
        var count = labels.Length;
        RowNames = rank == 1 ? Array.AsReadOnly(["11", "2", "cuspidal"]) :
            Array.AsReadOnly(series.SelectMany(s => s.Labels.Select(p =>
                RowName(s.Rank, p))).ToArray());
        RowBipartitions = rank == 1 ? [] : Array.AsReadOnly(labels
            .Select(p => (Freeze(p.Positive), Freeze(p.Negative))).ToArray());
        RowPartitions = Array.AsReadOnly(rank == 1 ? new[] { Freeze([1, 1]), Freeze([2]), Freeze([]) } :
            Enumerable.Repeat(Freeze([]), count).ToArray());

        Classes = data.Classes;
        ColumnPartitions = data.ColumnPartitions;
        ColumnNames = data.ColumnNames;
        values = new SquareRootPolynomial[count, count];
        var offset = 0;
        foreach (var block in series)
        {
            var rows = data.Expand(block, green: true);
            for (var i = 0; i < rows.Length; i++)
                for (var j = 0; j < count; j++)
                    values[offset + i, j] = new SquareRootPolynomial(rows[i][j], rank - block.Rank);
            offset += block.Labels.Length;
        }
        ClassSizes = data.CheckedSizes();
    }

    private static string RowName(int rank, Bipartition cycles) =>
        FormattableString.Invariant($"C{rank}:{PartitionLabels.Cycles(cycles.Positive)}|{PartitionLabels.Cycles(cycles.Negative)}");
}
