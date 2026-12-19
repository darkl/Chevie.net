namespace Chevie;

/// <summary>An immutable table of polynomials in q on the unipotent classes of GL or GU.</summary>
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

    private protected UnipotentClassTable(int n, bool unitary, TypeARows rows)
    {
        var (partitions, entries, sizes) = SplitTypeAGreen.Compute(n, rows);
        // The torus and the trivial A₁ diagram action both retain the split conventions.
        var twisted = unitary && n >= 3;
        if (twisted) UnitaryTypeA.ApplyEnnola(entries, sizes, rows);

        values = entries;
        ClassSizes = Array.AsReadOnly(sizes);
        RowPartitions = Array.AsReadOnly(partitions.Select(Array.AsReadOnly).ToArray());
        if (n == 1)
        {
            RowNames = Array.AsReadOnly(["Id"]);
            ColumnNames = Array.AsReadOnly(["1"]);
        }
        else if (twisted)
        {
            ColumnNames = Array.AsReadOnly(partitions.Select(PartitionLabels.Name).ToArray());
            Func<int[], string> label = rows == TypeARows.Characters
                ? UnitaryTypeA.CharacterName : PartitionLabels.Compact;
            RowNames = Array.AsReadOnly(partitions.Select(label).ToArray());
        }
        else
        {
            RowNames = ColumnNames = Array.AsReadOnly(partitions.Select(PartitionLabels.Compact).ToArray());
        }
    }
}
