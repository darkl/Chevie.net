namespace Chevie;

/// <summary>Generalized Green functions for split SO(2n + 1, q) in odd characteristic.</summary>
public sealed class OddOrthogonalGreenTable
{
    private readonly LaurentPolynomial[,] values;

    /// <summary>Relative Weyl class labels in generalized Springer series order.</summary>
    public IReadOnlyList<string> RowNames { get; }

    /// <summary>Signed cycle types. Rank one uses the type A labels in RowPartitions instead.</summary>
    public IReadOnlyList<(IReadOnlyList<int> Positive, IReadOnlyList<int> Negative)> RowBipartitions { get; }

    /// <summary>Type A cycle partitions in rank one, empty partitions in higher ranks.</summary>
    public IReadOnlyList<IReadOnlyList<int>> RowPartitions { get; }

    /// <summary>Rational unipotent classes in component-group order within each geometric class.</summary>
    public IReadOnlyList<string> ColumnNames { get; }

    /// <summary>Jordan partitions in column order. SO(3) uses the type A₁ partitions of two.</summary>
    public IReadOnlyList<IReadOnlyList<int>> ColumnPartitions { get; }

    /// <summary>Zero-based geometric class and component class indices for each column.</summary>
    public IReadOnlyList<(int Geometric, int Component)> Classes { get; }

    /// <summary>Rational class cardinalities as polynomials in q.</summary>
    public IReadOnlyList<LaurentPolynomial> ClassSizes { get; }

    /// <summary>The exact value in q at a zero-based row and column.</summary>
    public LaurentPolynomial this[int row, int column] => values[row, column];

    internal OddOrthogonalGreenTable(int dimension)
    {
        var data = new BCTableData(dimension, BCFamily.SOOdd);
        (RowNames, RowPartitions, RowBipartitions) = data.GreenRowLabels();
        Classes = data.Classes;
        // TsChevie presents the adjoint rank-one datum as type A₁ on both axes.
        ColumnPartitions = data.Rank == 1 ? RowPartitions : data.ColumnPartitions;
        ColumnNames = data.Rank == 1 ? RowNames : data.ColumnNames;
        values = data.GreenValues(BCTableData.NormalizeInQ);
        ClassSizes = data.CheckedSizes();
    }
}
