using static Chevie.BCLabels;

namespace Chevie;

/// <summary>Unipotent character values on rational unipotent classes of split SO⁺(2n, q) for odd q.</summary>
public sealed class EvenOrthogonalUnipotentValues
{
    private readonly LaurentPolynomial[][] values;

    /// <summary>Symbol labels in ranks at least four, product labels in rank two and partitions in rank three.</summary>
    public IReadOnlyList<string> RowNames { get; }

    /// <summary>The two increasing beta sets for each character. SO⁺(6) uses RowPartitions instead.</summary>
    public IReadOnlyList<(IReadOnlyList<int> Upper, IReadOnlyList<int> Lower)> RowSymbols { get; }

    /// <summary>Constituent 0 or 1 for equal beta sets, null for other symbols. Empty for SO⁺(6).</summary>
    public IReadOnlyList<int?> RowDegeneracies { get; }

    /// <summary>Character partitions of four for SO⁺(6), empty partitions in other dimensions.</summary>
    public IReadOnlyList<IReadOnlyList<int>> RowPartitions { get; }

    /// <summary>Rational class labels in the same order as <see cref="GreenTable.SOPlus"/>.</summary>
    public IReadOnlyList<string> ColumnNames { get; }

    /// <summary>Jordan partitions in column order. SO⁺(6) uses type A₃ partitions of four.</summary>
    public IReadOnlyList<IReadOnlyList<int>> ColumnPartitions { get; }

    /// <summary>Zero-based geometric and component class indices. Very-even pairs have distinct geometric indices.</summary>
    public IReadOnlyList<(int Geometric, int Component)> Classes { get; }

    /// <summary>Rational class cardinalities as polynomials in q.</summary>
    public IReadOnlyList<LaurentPolynomial> ClassSizes { get; }

    /// <summary>The exact character value in q at a zero-based row and column.</summary>
    public LaurentPolynomial this[int row, int column] => values[row][column];

    internal EvenOrthogonalUnipotentValues(int dimension)
    {
        var data = new BCTableData(dimension, BCFamily.SOPlus);
        var (symbols, rows) = data.TypeDCharacterRows();
        var columns = new EvenOrthogonalColumns(data);
        ColumnNames = columns.Names;
        ColumnPartitions = columns.Partitions;
        Classes = columns.Classes;
        ClassSizes = columns.Sizes;

        if (data.Rank >= 4)
        {
            values = rows;
            RowNames = Array.AsReadOnly(symbols.Select(s => s.Name).ToArray());
        }
        else
        {
            // In D₂ the Steinberg character precedes the two constituents.
            // In D₃ the A₃ characters follow the partition order of S₄.
            int[] order = data.Rank == 2 ? [2, 0, 1, 3] : [1, 0, 3, 2, 4];
            values = order.Select(i => columns.Order.Select(j => rows[i][j]).ToArray()).ToArray();
            if (data.Rank == 3)
            {
                var partitions = new SymmetricCharacters().Partitions(4);
                RowNames = Array.AsReadOnly(partitions.Select(PartitionLabels.Name).ToArray());
                RowPartitions = Array.AsReadOnly(partitions.Select(Freeze).ToArray());
                RowSymbols = [];
                RowDegeneracies = [];
                return;
            }
            RowNames = Array.AsReadOnly(EvenOrthogonalColumns.ProductNames(@"\otimes "));
            symbols = order.Select(i => symbols[i]).ToArray();
        }

        RowPartitions = EmptyPartitions(symbols.Length);
        RowSymbols = Array.AsReadOnly(symbols.Select(s => (Freeze(s.Upper), Freeze(s.Lower))).ToArray());
        RowDegeneracies = Array.AsReadOnly(symbols.Select(s => s.Constituent).ToArray());
    }
}
