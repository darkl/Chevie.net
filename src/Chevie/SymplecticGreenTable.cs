namespace Chevie;

/// <summary>Generalized Green functions for a split symplectic group in odd characteristic.</summary>
public sealed class SymplecticGreenTable
{
    private readonly SquareRootPolynomial[,] values;

    /// <summary>Relative Weyl class labels in generalized Springer series order.</summary>
    public IReadOnlyList<string> RowNames { get; }

    /// <summary>Signed cycle types. Sp(2) uses the type A labels in RowPartitions instead.</summary>
    public IReadOnlyList<(IReadOnlyList<int> Positive, IReadOnlyList<int> Negative)> RowBipartitions { get; }

    /// <summary>Type A cycle partitions for Sp(2). The cuspidal row and all higher-rank rows have empty partitions.</summary>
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
        (RowNames, RowPartitions, RowBipartitions) = data.GreenRowLabels();
        Classes = data.Classes;
        ColumnPartitions = data.ColumnPartitions;
        ColumnNames = data.ColumnNames;
        values = data.GreenValues((value, shift) => new SquareRootPolynomial(value, shift));
        ClassSizes = data.CheckedSizes();
    }
}
