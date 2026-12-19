namespace Chevie;

/// <summary>Generalized Green functions for split GSp and its adjoint quotient in odd characteristic.</summary>
public sealed class GSpGreenTable
{
    private readonly LaurentPolynomial[,] values;

    /// <summary>Relative Weyl class labels in generalized Springer series order.</summary>
    public IReadOnlyList<string> RowNames { get; }

    /// <summary>Signed cycle types. Rank one uses the type A labels in RowPartitions instead.</summary>
    public IReadOnlyList<(IReadOnlyList<int> Positive, IReadOnlyList<int> Negative)> RowBipartitions { get; }

    /// <summary>Type A cycle partitions in rank one, empty partitions in higher ranks.</summary>
    public IReadOnlyList<IReadOnlyList<int>> RowPartitions { get; }

    /// <summary>Rational class labels shared by GSp and the full rational adjoint group PGSp.</summary>
    public IReadOnlyList<string> ColumnNames { get; }

    /// <summary>Jordan partitions in column order, repeated for distinct rational forms.</summary>
    public IReadOnlyList<IReadOnlyList<int>> ColumnPartitions { get; }

    /// <summary>Zero-based geometric class and component class indices for each column.</summary>
    public IReadOnlyList<(int Geometric, int Component)> Classes { get; }

    /// <summary>Rational class cardinalities as polynomials in q.</summary>
    public IReadOnlyList<LaurentPolynomial> ClassSizes { get; }

    /// <summary>The exact value in q at a zero-based row and column.</summary>
    public LaurentPolynomial this[int row, int column] => values[row, column];

    internal GSpGreenTable(int dimension)
    {
        var data = new SymplecticTableData(dimension, SymplecticFamily.GSpOdd);
        (RowNames, RowPartitions, RowBipartitions) = data.GreenRowLabels();
        Classes = data.Classes;
        ColumnPartitions = data.ColumnPartitions;
        ColumnNames = data.ColumnNames;
        values = data.GreenValues(SymplecticTableData.NormalizeInQ);
        ClassSizes = data.CheckedSizes();
    }
}
