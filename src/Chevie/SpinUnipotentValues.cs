namespace Chevie;

/// <summary>Unipotent character values on rational unipotent classes of split Spin(2n + 1, q) for odd q.</summary>
/// <remarks>
/// The covering involution acts trivially on every unipotent character. Distinct rational
/// classes above the same SO class therefore have equal values in every row. The faithful
/// Springer series of <see cref="GreenTable.Spin"/> contribute no additional characters.
/// </remarks>
public sealed class SpinUnipotentValues
{
    private readonly LaurentPolynomial[][] values;
    private readonly int[] sources;

    /// <summary>Odd-defect symbol labels, or the type A₁ labels 11 and 2 for Spin(3).</summary>
    public IReadOnlyList<string> RowNames { get; }

    /// <summary>Increasing beta sets of the character symbols. Empty for Spin(3).</summary>
    public IReadOnlyList<(IReadOnlyList<int> Upper, IReadOnlyList<int> Lower)> RowSymbols { get; }

    /// <summary>Character partitions for Spin(3), empty partitions in higher ranks.</summary>
    public IReadOnlyList<IReadOnlyList<int>> RowPartitions { get; }

    /// <summary>Rational class labels in the order of <see cref="GreenTable.Spin"/>.</summary>
    public IReadOnlyList<string> ColumnNames { get; }

    /// <summary>Jordan partitions in the orthogonal quotient. Spin(3) uses partitions of two.</summary>
    public IReadOnlyList<IReadOnlyList<int>> ColumnPartitions { get; }

    /// <summary>Zero-based geometric and component class indices in column order.</summary>
    public IReadOnlyList<(int Geometric, int Component)> Classes { get; }

    /// <summary>Rational Spin class cardinalities as polynomials in q.</summary>
    public IReadOnlyList<LaurentPolynomial> ClassSizes { get; }

    /// <summary>The exact character value in q at a zero-based row and class column.</summary>
    public LaurentPolynomial this[int row, int column] => values[row][sources[column]];

    internal SpinUnipotentValues(int dimension)
    {
        var data = SpinBColumns.BaseData(dimension);
        // Transform the principal series once and pull its character rows back
        // along the class map. Both central lifts index the same polynomial.
        (RowNames, RowPartitions, RowSymbols, values) = data.CharacterRows();
        var columns = new SpinBColumns(data);
        sources = columns.Sources;
        ColumnNames = columns.Names;
        ColumnPartitions = columns.Partitions;
        Classes = columns.Classes;
        ClassSizes = columns.Sizes;
    }
}
