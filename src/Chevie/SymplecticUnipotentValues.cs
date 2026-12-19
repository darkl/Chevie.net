using static Chevie.SymplecticTableData;

namespace Chevie;

/// <summary>Unipotent characters of split Sp in odd characteristic on rational unipotent classes.</summary>
/// <remarks>
/// Entries and class sizes are polynomials in q. Columns follow <see cref="GreenTable.Sp"/>.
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

    /// <summary>Zero-based geometric class and component class indices in column order.</summary>
    public IReadOnlyList<(int Geometric, int Component)> Classes { get; }

    /// <summary>Cardinalities of the rational classes in column order.</summary>
    public IReadOnlyList<LaurentPolynomial> ClassSizes { get; }

    /// <summary>The character value in q at the zero-based row and class column.</summary>
    public LaurentPolynomial this[int row, int column] => values[row][column];

    internal SymplecticUnipotentValues(int dimension)
    {
        var data = new SymplecticTableData(dimension);
        Classes = data.Classes;
        ColumnPartitions = data.ColumnPartitions;
        ColumnNames = data.ColumnNames;

        // Only the principal Springer series contributes almost characters on
        // these classes. It also contains every trivial component character.
        var principal = data.Expand(data.Series[0], green: false);
        ClassSizes = data.CheckedSizes();

        if (data.Rank == 1)
        {
            // In type A₁ the Steinberg row precedes the trivial row.
            RowNames = Array.AsReadOnly(["11", "2"]);
            RowPartitions = Array.AsReadOnly(new[] { Freeze([1, 1]), Freeze([2]) });
            RowSymbols = [];
            values = [principal[1], principal[0]];
            return;
        }

        var symbols = SymplecticCharacters.Symbols(data.Rank, data.Weyl);
        RowNames = Array.AsReadOnly(symbols.Select(s => s.Name).ToArray());
        RowSymbols = Array.AsReadOnly(symbols.Select(s => (Freeze(s.Upper), Freeze(s.Lower))).ToArray());
        RowPartitions = Array.AsReadOnly(Enumerable.Repeat(Freeze([]), symbols.Length).ToArray());
        values = SymplecticCharacters.Transform(symbols, principal);
    }
}
