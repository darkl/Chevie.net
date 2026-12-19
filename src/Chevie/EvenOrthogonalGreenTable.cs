using static Chevie.BCLabels;
using static Chevie.EvenOrthogonalColumns;

namespace Chevie;

/// <summary>Generalized Green functions of split SO⁺(2n, q) in odd characteristic.</summary>
public sealed class EvenOrthogonalGreenTable
{
    private readonly LaurentPolynomial[,] values;

    /// <summary>Relative Weyl class labels in generalized Springer series order.</summary>
    public IReadOnlyList<string> RowNames { get; }

    /// <summary>Signed cycle types in row order. SO⁺(6) uses RowPartitions instead.</summary>
    public IReadOnlyList<(IReadOnlyList<int> Positive, IReadOnlyList<int> Negative)> RowBipartitions { get; }

    /// <summary>Split Weyl class index 0 or 1, null for unsplit rows. Empty for SO⁺(6).</summary>
    public IReadOnlyList<int?> RowDegeneracies { get; }

    /// <summary>Type A cycle partitions for SO⁺(6), empty partitions in other dimensions.</summary>
    public IReadOnlyList<IReadOnlyList<int>> RowPartitions { get; }

    /// <summary>Rational unipotent classes, including distinct labels for very-even supports.</summary>
    public IReadOnlyList<string> ColumnNames { get; }

    /// <summary>Jordan partitions in column order. SO⁺(6) uses type A₃ partitions of four.</summary>
    public IReadOnlyList<IReadOnlyList<int>> ColumnPartitions { get; }

    /// <summary>Zero-based geometric and component class indices. Very-even pairs have distinct geometric indices.</summary>
    public IReadOnlyList<(int Geometric, int Component)> Classes { get; }

    /// <summary>Rational class cardinalities as polynomials in q.</summary>
    public IReadOnlyList<LaurentPolynomial> ClassSizes { get; }

    /// <summary>The exact Green value in q at a zero-based row and column.</summary>
    public LaurentPolynomial this[int row, int column] => values[row, column];

    internal EvenOrthogonalGreenTable(int dimension)
    {
        var data = new BCTableData(dimension, BCFamily.SOPlus);
        var green = data.GreenValues(BCTableData.NormalizeInQ);
        var columns = new EvenOrthogonalColumns(data);
        ColumnNames = columns.Names;
        ColumnPartitions = columns.Partitions;
        Classes = columns.Classes;
        ClassSizes = columns.Sizes;
        var (names, partitions, pairs) = data.GreenRowLabels();
        var indices = data.RowDegeneracies();
        if (data.Rank >= 4)
        {
            values = green;
            RowNames = names;
            RowPartitions = partitions;
            RowBipartitions = pairs;
            RowDegeneracies = Array.AsReadOnly(indices);
            return;
        }

        // Translate both axes through the exceptional root system isomorphisms.
        // All entries and class sizes still come from the type D factorization.
        int[] rows;
        if (data.Rank == 2)
        {
            // The split positive two-cycle gives the individual A₁ reflections.
            rows = [0, 2, 3, 1, 4];
            RowNames = Array.AsReadOnly([.. ProductNames(","), "cuspidal"]);
            RowPartitions = partitions;
            RowBipartitions = Reorder(pairs, rows);
            RowDegeneracies = Reorder(indices, rows);
        }
        else
        {
            // D₃ = A₃. Positive 21 and negative 21 act on the four diagonals
            // as a transposition and a four-cycle. The second series has type A₁.
            rows = [0, 2, 1, 4, 3, 5, 6];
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
