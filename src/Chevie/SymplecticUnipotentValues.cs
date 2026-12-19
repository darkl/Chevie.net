using static Chevie.SymplecticTableData;

namespace Chevie;

/// <summary>Unipotent characters of split Sp on rational unipotent classes.</summary>
/// <remarks>
/// Entries and class sizes are polynomials in q. Column order matches the Green table
/// for the same dimension and characteristic.
/// The identity column has Jordan partition (1,…,1) and need not be first.
/// </remarks>
public sealed class SymplecticUnipotentValues
{
    private readonly LaurentPolynomial[][] values;

    /// <summary>Normalized symbol labels, or the type A labels 11 and 2 for Sp(2).</summary>
    public IReadOnlyList<string> RowNames { get; }

    /// <summary>Increasing beta sets in each symbol. Sp(2) has no symbol labels.</summary>
    public IReadOnlyList<(IReadOnlyList<int> Upper, IReadOnlyList<int> Lower)> RowSymbols { get; }

    /// <summary>Character partitions for Sp(2), empty partitions in higher ranks.</summary>
    public IReadOnlyList<IReadOnlyList<int>> RowPartitions { get; }

    /// <summary>Rational class labels, including component classes.</summary>
    public IReadOnlyList<string> ColumnNames { get; }

    /// <summary>Jordan partitions, repeated for distinct rational forms.</summary>
    public IReadOnlyList<IReadOnlyList<int>> ColumnPartitions { get; }

    /// <summary>
    /// In characteristic two, the epsilon-zero block sizes for each column, once per
    /// marked pair in increasing order. This list is empty in odd characteristic.
    /// </summary>
    public IReadOnlyList<IReadOnlyList<int>> EpsilonZeroParts { get; }

    /// <summary>Zero-based geometric class and component class indices in column order.</summary>
    public IReadOnlyList<(int Geometric, int Component)> Classes { get; }

    /// <summary>Cardinalities of the rational classes in column order.</summary>
    public IReadOnlyList<LaurentPolynomial> ClassSizes { get; }

    /// <summary>The character value in q at the zero-based row and class column.</summary>
    public LaurentPolynomial this[int row, int column] => values[row][column];

    internal SymplecticUnipotentValues(int dimension, bool characteristicTwo = false)
    {
        var data = new SymplecticTableData(dimension,
            characteristicTwo ? SymplecticFamily.SpCharacteristicTwo : SymplecticFamily.SpOdd);
        Classes = data.Classes;
        ColumnPartitions = data.ColumnPartitions;
        ColumnNames = data.ColumnNames;
        EpsilonZeroParts = data.EpsilonZeroParts;

        var almost = data.AlmostCharacters();
        ClassSizes = data.CheckedSizes();

        if (data.Rank == 1)
        {
            // In type A₁ the Steinberg row precedes the trivial row.
            RowNames = Array.AsReadOnly(["11", "2"]);
            RowPartitions = Array.AsReadOnly(new[] { Freeze([1, 1]), Freeze([2]) });
            RowSymbols = [];
            values = [almost[1], almost[0]];
            return;
        }

        var symbols = SymplecticCharacters.Symbols(data.Rank, data.Weyl);
        RowNames = Array.AsReadOnly(symbols.Select(s => s.Name).ToArray());
        RowSymbols = Array.AsReadOnly(symbols.Select(s => (Freeze(s.Upper), Freeze(s.Lower))).ToArray());
        RowPartitions = Array.AsReadOnly(Enumerable.Repeat(Freeze([]), symbols.Length).ToArray());
        if (characteristicTwo && almost.Length != symbols.Length)
            throw new ArithmeticException("The characteristic-two series must cover every symbol.");
        values = SymplecticCharacters.Transform(symbols, almost);
    }
}
