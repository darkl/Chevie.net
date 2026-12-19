using static Chevie.BCLabels;

namespace Chevie;

/// <summary>Generalized Green functions for split Spin(2n + 1, q) in odd characteristic.</summary>
public sealed class SpinGreenTable
{
    private readonly SquareRootPolynomial[,] values;

    /// <summary>Relative Weyl class labels in Springer order. From rank two, faithful rows start with spin[-1].</summary>
    public IReadOnlyList<string> RowNames { get; }

    /// <summary>Signed cycle types in row order. Spin(3) uses RowPartitions instead.</summary>
    public IReadOnlyList<(IReadOnlyList<int> Positive, IReadOnlyList<int> Negative)> RowBipartitions { get; }

    /// <summary>Type A₁ cycle partitions for Spin(3), empty for the cuspidal row and all higher ranks.</summary>
    public IReadOnlyList<IReadOnlyList<int>> RowPartitions { get; }

    /// <summary>Rational class labels. From rank two, (1) and (z) distinguish the two central lifts.</summary>
    public IReadOnlyList<string> ColumnNames { get; }

    /// <summary>Jordan partitions in the orthogonal quotient. Spin(3) uses partitions of two.</summary>
    public IReadOnlyList<IReadOnlyList<int>> ColumnPartitions { get; }

    /// <summary>Zero-based geometric and component class indices in column order.</summary>
    public IReadOnlyList<(int Geometric, int Component)> Classes { get; }

    /// <summary>Rational class cardinalities as polynomials in q.</summary>
    public IReadOnlyList<LaurentPolynomial> ClassSizes { get; }

    /// <summary>The exact Green value in v = √q at a zero-based row and column.</summary>
    public SquareRootPolynomial this[int row, int column] => values[row, column];

    internal SpinGreenTable(int dimension)
    {
        // Simply connected A₁ uses the same classes and cuspidal row as Sp(2).
        if (dimension == 3)
        {
            var rankOne = new BCTableData(2);
            (RowNames, RowPartitions, RowBipartitions) = rankOne.GreenRowLabels();
            ColumnNames = rankOne.ColumnNames;
            Classes = rankOne.Classes;
            ColumnPartitions = rankOne.ColumnPartitions;
            values = rankOne.GreenValues((p, shift) => new SquareRootPolynomial(p, shift));
            ClassSizes = rankOne.CheckedSizes();
            return;
        }

        var quotient = new BCTableData(dimension, BCFamily.SOOdd);
        var (columns, systems) = SpinBSpringer.Lift(quotient);
        var (names, _, pairs) = quotient.GreenRowLabels();
        var rows = names.ToList();
        var cycles = pairs.ToList();
        ColumnNames = Array.AsReadOnly(columns.Select(c => c.Name).ToArray());
        Classes = Array.AsReadOnly(columns.Select(c => (c.Geometric, c.Component)).ToArray());
        ColumnPartitions = Array.AsReadOnly(columns.Select(c => quotient.ColumnPartitions[c.Source]).ToArray());

        // Inflate the SO rows, repeating the identity point on the two central lifts.
        var initial = quotient.GreenValues((p, shift) => new SquareRootPolynomial(p, shift));
        var sizes = quotient.CheckedSizes();
        ClassSizes = Array.AsReadOnly(columns.Select(c => c.HalfSize
            ? new Rational(1, 2) * sizes[c.Source] : sizes[c.Source]).ToArray());
        values = new SquareRootPolynomial[columns.Length, columns.Length];
        for (var i = 0; i < names.Count; i++)
            for (var j = 0; j < columns.Length; j++)
                values[i, j] = initial[i, columns[j].Source];

        // One faithful component character per covered support, with opposite
        // values on 1 and z. Apply the cuspidal shift in v after expansion.
        var zero = new SquareRootPolynomial(LaurentPolynomial.Zero, 0);
        foreach (var (basis, ordered) in SpinBSpringer.Series(quotient.Weyl, systems))
        {
            var (local, _) = quotient.LocalRows(basis, ordered.Select(s => s.Support).ToArray(), green: true);
            var shift = quotient.Rank - basis.Rank;
            for (var i = 0; i < basis.Cycles.Length; i++)
            {
                var row = rows.Count;
                var pair = basis.Cycles[i].Pair;
                rows.Add("spin[-1]:" + GreenRowName('B', basis.Rank, pair));
                cycles.Add((Freeze(pair.Positive), Freeze(pair.Negative)));
                for (var j = 0; j < columns.Length; j++) values[row, j] = zero;
                for (var k = 0; k < ordered.Length; k++)
                {
                    if (local[i, k].IsZero) continue;
                    var (_, column, degree) = ordered[k];
                    var value = degree * local[i, k];
                    values[row, column] = new(value, shift);
                    values[row, column + 1] = new(-value, shift);
                }
            }
        }
        RowNames = rows.AsReadOnly();
        RowBipartitions = cycles.AsReadOnly();
        RowPartitions = EmptyPartitions(rows.Count);
    }
}
