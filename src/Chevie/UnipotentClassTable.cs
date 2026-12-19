using System.Globalization;

namespace Chevie;

/// <summary>An immutable polynomial table on unipotent classes, with one class per column.</summary>
/// <remarks>Rows index torus types in a Green table and characters in a table of unipotent values.</remarks>
public abstract class UnipotentClassTable
{
    private readonly LaurentPolynomial[,] values;

    /// <summary>Row partitions in increasing lexicographic order. GL(1) and GU(1) use the empty partition.</summary>
    public IReadOnlyList<IReadOnlyList<int>> RowPartitions { get; }

    /// <summary>Jordan block sizes in the same order as the rows. GL(1) and GU(1) use the empty partition.</summary>
    public IReadOnlyList<IReadOnlyList<int>> ColumnPartitions => RowPartitions;

    /// <summary>Compact row labels. Use the partitions for unambiguous indexing.</summary>
    public IReadOnlyList<string> RowNames { get; }

    /// <summary>Compact unipotent class labels, starting with the identity class.</summary>
    public IReadOnlyList<string> ColumnNames { get; }

    /// <summary>Cardinalities of the unipotent classes in column order.</summary>
    public IReadOnlyList<LaurentPolynomial> ClassSizes { get; }

    /// <summary>The polynomial at a zero-based row and unipotent class column.</summary>
    public LaurentPolynomial this[int row, int column] => values[row, column];

    private static string CompactName(int[] parts) => parts.Length == 0 ? "1" :
        string.Concat(parts.Select(i => i.ToString(CultureInfo.InvariantCulture)));

    private protected UnipotentClassTable(int[][] partitions, LaurentPolynomial[,] values, LaurentPolynomial[] sizes,
        Func<int[], string>? className = null, Func<int[], string>? rowName = null)
    {
        this.values = values;
        ClassSizes = Array.AsReadOnly(sizes);
        RowPartitions = Array.AsReadOnly(partitions.Select(Array.AsReadOnly).ToArray());
        ColumnNames = Array.AsReadOnly(partitions.Select(className ?? CompactName).ToArray());
        if (partitions[0].Length == 0)
            RowNames = Array.AsReadOnly(["Id"]);
        else if (className is null && rowName is null)
            RowNames = ColumnNames;
        else
            RowNames = Array.AsReadOnly(partitions.Select(rowName ?? CompactName).ToArray());
    }
}
