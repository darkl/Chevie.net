using System.Globalization;
using System.Numerics;
using static Chevie.SymplecticSpringer;

namespace Chevie;

/// <summary>An exact polynomial in v = √q, including odd powers of v.</summary>
public sealed record SquareRootPolynomial
{
    /// <summary>The polynomial in v. Its coefficient at exponent k multiplies q^(k/2).</summary>
    public LaurentPolynomial InV { get; }

    internal SquareRootPolynomial(LaurentPolynomial inQ, int shift)
    {
        if (inQ.IsZero)
        {
            InV = LaurentPolynomial.Zero;
            return;
        }
        var coefficients = new Rational[checked(2 * (inQ.Degree - inQ.Valuation) + 1)];
        for (var e = inQ.Valuation; e <= inQ.Degree; e++)
            coefficients[2 * (e - inQ.Valuation)] = inQ[e];
        InV = new LaurentPolynomial(coefficients, checked(2 * inQ.Valuation + shift));
    }

    /// <summary>Formats the polynomial in v = √q.</summary>
    public override string ToString() => InV.ToString("v");
}

/// <summary>Generalized Green functions for a split symplectic group in odd characteristic.</summary>
public sealed class SymplecticGreenTable
{
    private readonly SquareRootPolynomial[,] values;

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

    /// <summary>Zero-based geometric class and component class indices for each column.</summary>
    public IReadOnlyList<(int Geometric, int Component)> Classes { get; }

    /// <summary>Rational class cardinalities as polynomials in q.</summary>
    public IReadOnlyList<LaurentPolynomial> ClassSizes { get; }

    /// <summary>The exact value in v = √q at a zero-based row and column.</summary>
    public SquareRootPolynomial this[int row, int column] => values[row, column];

    internal SymplecticGreenTable(int rank)
    {
        var weyl = new SignedCharacters();
        var (series, supports) = Build(rank, weyl);
        var labels = series.SelectMany(s => s.Labels).ToArray();
        var count = labels.Length;
        RowNames = rank == 1 ? Array.AsReadOnly(["11", "2", "cuspidal"]) :
            Array.AsReadOnly(series.SelectMany(s => s.Labels.Select(p =>
                FormattableString.Invariant($"C{s.Rank}:{Cycles(p.Positive)}|{Cycles(p.Negative)}"))).ToArray());
        RowBipartitions = rank == 1 ? [] : Array.AsReadOnly(labels
            .Select(p => (Freeze(p.Positive), Freeze(p.Negative))).ToArray());
        RowPartitions = Array.AsReadOnly(rank == 1 ? new[] { Freeze([1, 1]), Freeze([2]), Freeze([]) } :
            Enumerable.Repeat(Freeze([]), count).ToArray());

        var classes = supports.SelectMany((s, i) =>
            Enumerable.Range(0, s.Order).Select(j => (Geometric: i, Component: j))).ToArray();
        Classes = Array.AsReadOnly(classes);
        ColumnPartitions = Array.AsReadOnly(classes.Select(c => Freeze(supports[c.Geometric].Partition)).ToArray());
        ColumnNames = Array.AsReadOnly(classes.Select(c => ClassName(supports[c.Geometric], c.Component)).ToArray());
        values = new SquareRootPolynomial[count, count];
        var sizes = new LaurentPolynomial[count];
        var offset = 0;
        foreach (var block in series)
        {
            ExpandSeries(rank, weyl, block, offset, sizes);
            offset += block.Labels.Length;
        }
        if (sizes.Any(size => size is null)) throw new ArithmeticException("Missing trivial component character.");
        ClassSizes = Array.AsReadOnly(sizes);
    }

    private static IReadOnlyList<int> Freeze(int[] parts) => Array.AsReadOnly(parts);

    private static string Cycles(int[] parts) =>
        string.Join(",", parts.Select(x => x.ToString(CultureInfo.InvariantCulture)));

    private static string ClassName(Support support, int component)
    {
        var name = SymmetricCharacters.PartitionName(support.Partition);
        if (support.Order == 1) return name;
        var bits = BitOperations.Log2((uint)support.Order);
        var labels = Enumerable.Range(0, bits).Reverse().Select(i => ((component >> i) & 1) == 0 ? "11" : "2");
        return name + "(" + string.Join(",", labels) + ")";
    }

    private static int Sign(int mask, int component) =>
        BitOperations.PopCount((uint)(mask & component)) % 2 == 0 ? 1 : -1;

    private void ExpandSeries(int rank, SignedCharacters weyl, Series block, int offset, LaurentPolynomial[] sizes)
    {
        var systems = block.Systems;
        var shift = rank - block.Rank;
        var (characters, pairing) = weyl.Pairing(block.Rank, checked(rank * rank - shift));
        var (x, y) = GreenKernel.Factor(pairing, systems.Select(s => s.Support.Dimension).ToArray(),
            systems.Select(s => s.Support.Offset).ToArray());
        var green = GreenKernel.Transform(characters, x);

        // Component characters expand local systems into rational classes.
        // Apply the cuspidal normalization v^(rank - relative rank) only here.
        for (var i = 0; i < systems.Length; i++)
        {
            var row = Enumerable.Repeat(LaurentPolynomial.Zero, sizes.Length).ToArray();
            for (var k = 0; k < systems.Length; k++)
            {
                var (support, mask) = systems[k];
                if (green[i, k].IsZero) continue;
                for (var j = 0; j < support.Order; j++)
                    row[support.Offset + j] += Sign(mask, j) * green[i, k];
            }
            for (var j = 0; j < row.Length; j++)
                values[offset + i, j] = new SquareRootPolynomial(row[j], shift);
        }

        // Invert the elementary abelian character transform on the trivial
        // local system's row of Y to get the individual rational class sizes.
        for (var i = 0; i < systems.Length; i++)
        {
            var (support, mask) = systems[i];
            if (mask != 0) continue;
            for (var j = 0; j < support.Order; j++)
            {
                var size = LaurentPolynomial.Zero;
                for (var k = 0; k < systems.Length; k++)
                    if (systems[k].Support == support)
                        size += new Rational(Sign(systems[k].Mask, j), support.Order) * y[i, k];
                sizes[support.Offset + j] = size;
            }
        }
    }
}
