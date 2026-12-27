using static Chevie.BCLabels;

namespace Chevie;

/// <summary>Unipotent character values on rational unipotent classes of SO⁺(2n, q) and, for odd q, SO⁻(2n, q).</summary>
public sealed class EvenOrthogonalUnipotentValues
{
    private readonly LaurentPolynomial[][] values;

    /// <summary>Symbol labels in ranks at least four. Low ranks use product, partition or unitary labels.</summary>
    public IReadOnlyList<string> RowNames { get; }

    /// <summary>The two increasing beta sets for each character. SO⁻(4) and both forms in dimension six use RowPartitions instead.</summary>
    public IReadOnlyList<(IReadOnlyList<int> Upper, IReadOnlyList<int> Lower)> RowSymbols { get; }

    /// <summary>Constituent 0 or 1 for equal beta sets, null for other symbols.</summary>
    /// <remarks>
    /// Empty for SO⁺(6) and all nonsplit tables. SO⁺(4) retains both constituent
    /// indices even though its row names use the two A₁ factors.
    /// </remarks>
    public IReadOnlyList<int?> RowDegeneracies { get; }

    /// <summary>Type A character partitions for SO⁻(4) and both forms in dimension six, empty partitions otherwise.</summary>
    public IReadOnlyList<IReadOnlyList<int>> RowPartitions { get; }

    /// <summary>Rational class labels in the order of the Green table of the same form and dimension.</summary>
    public IReadOnlyList<string> ColumnNames { get; }

    /// <summary>Jordan partitions in column order. Both forms in dimension six use partitions of four.</summary>
    public IReadOnlyList<IReadOnlyList<int>> ColumnPartitions { get; }

    /// <summary>Even block sizes marked with epsilon zero, once per marked pair in increasing order.</summary>
    /// <remarks>Empty for odd q. In characteristic two SO⁺(6) uses unmarked A₃ partitions in every column.</remarks>
    public IReadOnlyList<IReadOnlyList<int>> EpsilonZeroParts { get; }

    /// <summary>Zero-based geometric and component class indices. Split pairs have distinct geometric indices.</summary>
    public IReadOnlyList<(int Geometric, int Component)> Classes { get; }

    /// <summary>Rational class cardinalities as polynomials in q.</summary>
    public IReadOnlyList<LaurentPolynomial> ClassSizes { get; }

    /// <summary>The exact character value in q at a zero-based row and column.</summary>
    public LaurentPolynomial this[int row, int column] => values[row][column];

    internal EvenOrthogonalUnipotentValues(int dimension, BCFamily family)
    {
        var data = new BCTableData(dimension, family);
        var (symbols, rows) = data.TypeDCharacterRows();
        var columns = new EvenOrthogonalColumns(data);
        ColumnNames = columns.Names;
        ColumnPartitions = columns.Partitions;
        EpsilonZeroParts = columns.EpsilonZeroParts;
        Classes = columns.Classes;
        ClassSizes = columns.Sizes;

        if (data.Rank >= 4)
        {
            values = rows;
            RowNames = Array.AsReadOnly(symbols.Select(s => s.Name).ToArray());
        }
        else
        {
            // Translate the symbol order to Steinberg-first A₁ or A₁ × A₁
            // in rank two and the partition order of S₄ in rank three.
            var order = LowRankOrder(data.Rank, data.TwistedD);
            values = order.Select(i => columns.Order.Select(j => rows[i][j]).ToArray()).ToArray();
            if (data.Rank == 3 || data.TwistedD)
            {
                var partitions = new SymmetricCharacters().Partitions(data.Rank == 3 ? 4 : 2);
                Func<int[], string> name = data.Rank == 3 && data.TwistedD
                    ? UnitaryTypeA.CharacterName : PartitionLabels.Name;
                RowNames = Array.AsReadOnly(partitions.Select(name).ToArray());
                RowPartitions = Array.AsReadOnly(partitions.Select(Freeze).ToArray());
                RowSymbols = [];
                RowDegeneracies = [];
                return;
            }
            RowNames = Array.AsReadOnly(EvenOrthogonalColumns.ProductNames(@"\otimes "));
            symbols = order.Select(i => symbols[i]).ToArray();
        }

        RowPartitions = EmptyPartitions(symbols.Length);
        RowSymbols = Array.AsReadOnly(symbols.Select(s => (Freeze(s.Upper), Freeze(s.Lower))).ToArray());
        RowDegeneracies = data.TwistedD ? [] : Array.AsReadOnly(symbols.Select(s => s.Constituent).ToArray());
    }

    internal static int[] LowRankOrder(int rank, bool twisted) => (rank, twisted) switch
    {
        (2, true) => [1, 0],
        (2, false) => [2, 0, 1, 3],
        (3, true) => [2, 4, 1, 0, 3],
        _ => [1, 0, 3, 2, 4]
    };
}
