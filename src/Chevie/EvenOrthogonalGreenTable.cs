using static Chevie.BCLabels;
using static Chevie.EvenOrthogonalColumns;

namespace Chevie;

/// <summary>Generalized Green functions of SO⁺(2n, q) and, for odd q, SO⁻(2n, q).</summary>
public sealed class EvenOrthogonalGreenTable
{
    private readonly LaurentPolynomial[,] values;

    /// <summary>Relative Weyl class labels in generalized Springer series order.</summary>
    public IReadOnlyList<string> RowNames { get; }

    /// <summary>Signed cycle types in row order. SO⁻(4) and both forms in dimension six use RowPartitions instead.</summary>
    public IReadOnlyList<(IReadOnlyList<int> Positive, IReadOnlyList<int> Negative)> RowBipartitions { get; }

    /// <summary>Weyl class index 0 or 1 for a split cycle type, null for other rows.</summary>
    /// <remarks>
    /// Empty for SO⁺(6) and all nonsplit tables. The indices distinguish rows.
    /// The + and − suffixes on split class names distinguish geometric columns independently.
    /// </remarks>
    public IReadOnlyList<int?> RowDegeneracies { get; }

    /// <summary>Type A cycle partitions for SO⁻(4) and both forms in dimension six.</summary>
    /// <remarks>The cuspidal row of SO⁻(4) and all rows labeled by signed cycles have empty partitions.</remarks>
    public IReadOnlyList<IReadOnlyList<int>> RowPartitions { get; }

    /// <summary>Rational unipotent classes, including distinct labels for very-even supports in the split form.</summary>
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

    /// <summary>The exact Green value in q at a zero-based row and column.</summary>
    public LaurentPolynomial this[int row, int column] => values[row, column];

    internal EvenOrthogonalGreenTable(int dimension, BCFamily family)
    {
        var data = new BCTableData(dimension, family);
        var green = data.GreenValues(BCTableData.NormalizeInQ);
        var columns = new EvenOrthogonalColumns(data);
        ColumnNames = columns.Names;
        ColumnPartitions = columns.Partitions;
        EpsilonZeroParts = columns.EpsilonZeroParts;
        Classes = columns.Classes;
        ClassSizes = columns.Sizes;
        if (data.Rank == 2 && data.TwistedD)
        {
            // The exchanged factors give a single A₁ over the quadratic extension.
            values = green;
            (RowNames, RowPartitions) = RankOne(includeCuspidal: true);
            RowBipartitions = [];
            RowDegeneracies = [];
            return;
        }

        var (names, partitions, pairs) = data.GreenRowLabels();
        if (data.Rank >= 4)
        {
            values = green;
            RowNames = names;
            RowPartitions = partitions;
            RowBipartitions = pairs;
            RowDegeneracies = data.TwistedD ? [] : Array.AsReadOnly(data.RowDegeneracies());
            return;
        }

        // Translate both axes through the exceptional root system isomorphisms.
        // All entries and class sizes still come from the type D factorization.
        int[] rows;
        if (data.Rank == 2)
        {
            // The split positive two-cycle gives the individual A₁ reflections.
            // At even q only the principal series occurs and both axes use product order.
            rows = data.CharacteristicTwo ? columns.Order : [0, 2, 3, 1, 4];
            RowNames = data.CharacteristicTwo ? columns.Names
                : Array.AsReadOnly<string>([.. ProductNames(","), "cuspidal"]);
            RowPartitions = partitions;
            RowBipartitions = Reorder(pairs, rows);
            RowDegeneracies = Reorder(data.RowDegeneracies(), rows);
        }
        else if (data.CharacteristicTwo)
        {
            // Split D₃ in characteristic two uses the same A₃ partitions on both axes.
            rows = columns.Order;
            RowNames = columns.Names;
            RowPartitions = columns.Partitions;
            RowBipartitions = [];
            RowDegeneracies = [];
        }
        else
        {
            // D₃ = A₃. In the twisted coset, negate all three coordinates
            // to get the even signed action on the four diagonals. The central
            // negative identity then labels 1111. The A₁ series keeps its order.
            rows = data.TwistedD ? [1, 3, 0, 4, 2, 5, 6] : [0, 2, 1, 4, 3, 5, 6];
            var symmetric = new SymmetricCharacters();
            var principal = symmetric.Partitions(4);
            var relative = symmetric.Partitions(2);
            RowPartitions = Array.AsReadOnly(principal.Concat(relative).Select(Freeze).ToArray());
            RowNames = Array.AsReadOnly(principal.Select(PartitionLabels.Name)
                .Concat(relative.Select(p => "order2^1:" + PartitionLabels.Name(p))).ToArray());
            RowBipartitions = [];
            RowDegeneracies = [];
        }

        values = new LaurentPolynomial[rows.Length, columns.Order.Length];
        for (var i = 0; i < rows.Length; i++)
            for (var j = 0; j < columns.Order.Length; j++)
                values[i, j] = green[rows[i], columns.Order[j]];
    }
}
