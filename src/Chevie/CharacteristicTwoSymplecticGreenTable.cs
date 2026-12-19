namespace Chevie;

/// <summary>Generalized Green functions for a split symplectic group in characteristic two.</summary>
public sealed class CharacteristicTwoSymplecticGreenTable
{
    private readonly LaurentPolynomial[,] values;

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

    /// <summary>
    /// Even Jordan block sizes marked with epsilon zero in each column.
    /// A size occurs once per marked pair, in increasing order.
    /// </summary>
    public IReadOnlyList<IReadOnlyList<int>> EpsilonZeroParts { get; }

    /// <summary>Zero-based geometric class and component class indices for each column.</summary>
    public IReadOnlyList<(int Geometric, int Component)> Classes { get; }

    /// <summary>Rational class cardinalities as polynomials in q.</summary>
    public IReadOnlyList<LaurentPolynomial> ClassSizes { get; }

    /// <summary>The exact value in q at a zero-based row and column.</summary>
    public LaurentPolynomial this[int row, int column] => values[row, column];

    internal CharacteristicTwoSymplecticGreenTable(int dimension)
    {
        var data = new SymplecticTableData(dimension, characteristicTwo: true);
        (RowNames, RowPartitions, RowBipartitions) = data.GreenRowLabels();
        Classes = data.Classes;
        ColumnPartitions = data.ColumnPartitions;
        ColumnNames = data.ColumnNames;
        EpsilonZeroParts = data.EpsilonZeroParts;
        values = data.GreenValues(Normalize);
        ClassSizes = data.CheckedSizes();
    }

    private static LaurentPolynomial Normalize(LaurentPolynomial value, int shift)
    {
        if (shift % 2 != 0) throw new ArithmeticException("Expected an integral characteristic-two Green shift.");
        return shift == 0 || value.IsZero ? value : value * LaurentPolynomial.Variable.Pow(shift / 2);
    }
}
