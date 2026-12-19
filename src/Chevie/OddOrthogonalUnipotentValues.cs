namespace Chevie;

/// <summary>Unipotent characters of split SO(2n + 1, q) on rational unipotent classes.</summary>
/// <remarks>
/// Entries and class sizes are polynomials in q. Column order matches the Green table
/// for the same group, dimension and characteristic.
/// SO(3) uses type A₁ labels on both axes. Higher ranks use odd-defect character symbols.
/// </remarks>
public sealed class OddOrthogonalUnipotentValues
{
    private readonly LaurentPolynomial[][] values;

    /// <summary>Normalized symbol labels, or the type A labels 11 and 2 in rank one.</summary>
    public IReadOnlyList<string> RowNames { get; }

    /// <summary>Increasing beta sets in each symbol. Rank one has no symbol labels.</summary>
    public IReadOnlyList<(IReadOnlyList<int> Upper, IReadOnlyList<int> Lower)> RowSymbols { get; }

    /// <summary>Character partitions in rank one, empty partitions in higher ranks.</summary>
    public IReadOnlyList<IReadOnlyList<int>> RowPartitions { get; }

    /// <summary>Rational class labels, including component classes.</summary>
    public IReadOnlyList<string> ColumnNames { get; }

    /// <summary>Jordan partitions in column order. SO(3) uses the type A₁ partitions of two.</summary>
    /// <remarks>In characteristic two the partitions describe the symplectic polar quotient of dimension 2n.</remarks>
    public IReadOnlyList<IReadOnlyList<int>> ColumnPartitions { get; }

    /// <summary>Even block sizes marked with epsilon zero in each characteristic-two column.</summary>
    /// <remarks>Sizes occur once per marked pair in increasing order. The outer list is empty for odd q.</remarks>
    public IReadOnlyList<IReadOnlyList<int>> EpsilonZeroParts { get; }

    /// <summary>Zero-based geometric class and component class indices in column order.</summary>
    public IReadOnlyList<(int Geometric, int Component)> Classes { get; }

    /// <summary>Cardinalities of the rational classes in column order.</summary>
    public IReadOnlyList<LaurentPolynomial> ClassSizes { get; }

    /// <summary>The character value in q at the zero-based row and class column.</summary>
    public LaurentPolynomial this[int row, int column] => values[row][column];

    internal OddOrthogonalUnipotentValues(int dimension, BCFamily family)
    {
        var data = new BCTableData(dimension, family);
        Classes = data.Classes;
        ColumnPartitions = data.ColumnPartitions;
        ColumnNames = data.ColumnNames;
        EpsilonZeroParts = data.EpsilonZeroParts;

        (RowNames, RowPartitions, RowSymbols, values) = data.CharacterRows();
        ClassSizes = data.CheckedSizes();
    }
}
