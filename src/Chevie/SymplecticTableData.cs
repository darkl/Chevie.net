using System.Numerics;
using static Chevie.SymplecticSpringer;

namespace Chevie;

// Common rational classes and Springer factors for split Sp and GSp.
// See TsChevie ClassicalFamily.ts and ClassicalBCData.ts (MIT, PROVENANCE.md).
internal sealed class SymplecticTableData
{
    private readonly LaurentPolynomial[] sizes;
    private readonly bool characteristicTwo;
    internal int Rank { get; }
    private Series[] Series { get; }
    internal SignedCharacters Weyl { get; } = new();
    internal IReadOnlyList<(int Geometric, int Component)> Classes { get; }
    internal IReadOnlyList<IReadOnlyList<int>> ColumnPartitions { get; }
    internal IReadOnlyList<string> ColumnNames { get; }
    internal IReadOnlyList<IReadOnlyList<int>> EpsilonZeroParts { get; }

    internal SymplecticTableData(int dimension, SymplecticFamily family = SymplecticFamily.SpOdd)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(dimension, 2);
        if (dimension % 2 != 0)
            throw new ArgumentOutOfRangeException(nameof(dimension), "A symplectic space has even dimension.");
        characteristicTwo = family == SymplecticFamily.SpCharacteristicTwo;
        Rank = dimension / 2;
        (Series, var supports) = Build(Rank, Weyl, family);
        var classes = supports.SelectMany((s, i) =>
            Enumerable.Range(0, s.Order).Select(j => (Geometric: i, Component: j))).ToArray();
        Classes = Array.AsReadOnly(classes);
        sizes = new LaurentPolynomial[classes.Length];
        ColumnPartitions = Array.AsReadOnly(classes.Select(c => Freeze(supports[c.Geometric].Partition)).ToArray());
        EpsilonZeroParts = characteristicTwo ? Array.AsReadOnly(classes
            .Select(c => Freeze(supports[c.Geometric].EpsilonZeroParts)).ToArray()) : [];
        var names = supports.Select(s => characteristicTwo
            ? MarkedName(s) : PartitionLabels.Name(s.Partition)).ToArray();
        ColumnNames = Array.AsReadOnly(classes.Select(c =>
            ClassName(names[c.Geometric], supports[c.Geometric].Order, c.Component)).ToArray());
    }

    internal static IReadOnlyList<int> Freeze(int[] parts) => Array.AsReadOnly(parts);

    private static string MarkedName(Support support) =>
        string.Concat(support.Partition.GroupBy(x => x).Select(block =>
        {
            var parts = block.ToArray();
            var label = block.Key >= 10 ? "[" + PartitionLabels.Cycles(parts) + "]" : PartitionLabels.Compact(parts);
            return support.EpsilonZeroParts.Contains(block.Key) ? "(" + label + ")" : label;
        }));

    private static string ClassName(string name, int order, int component)
    {
        if (order == 1) return name;
        var bits = BitOperations.Log2((uint)order);
        var labels = Enumerable.Range(0, bits).Reverse().Select(i => ((component >> i) & 1) == 0 ? "11" : "2");
        return name + "(" + string.Join(",", labels) + ")";
    }

    private static int Sign(int mask, int component) =>
        BitOperations.PopCount((uint)(mask & component)) % 2 == 0 ? 1 : -1;

    internal IReadOnlyList<LaurentPolynomial> CheckedSizes()
    {
        if (sizes.Any(size => size is null)) throw new ArithmeticException("Missing trivial component character.");
        return Array.AsReadOnly(sizes);
    }

    internal (IReadOnlyList<string> Names, IReadOnlyList<IReadOnlyList<int>> Partitions,
        IReadOnlyList<(IReadOnlyList<int> Positive, IReadOnlyList<int> Negative)> Bipartitions) GreenRowLabels()
    {
        if (Rank == 1)
        {
            // The extra rank-zero Springer block occurs only for Sp in odd characteristic.
            string[] names = Series.Length == 1 ? ["11", "2"] : ["11", "2", "cuspidal"];
            var partitions = new[] { Freeze([1, 1]), Freeze([2]), Freeze([]) };
            return (Array.AsReadOnly(names), Array.AsReadOnly(partitions[..names.Length]), []);
        }

        var labels = Series.SelectMany(s => s.Labels.Select(p => (s.Rank, Pair: p))).ToArray();
        return (Array.AsReadOnly(labels.Select(x => RowName(x.Rank, x.Pair)).ToArray()),
            Array.AsReadOnly(Enumerable.Repeat(Freeze([]), labels.Length).ToArray()),
            Array.AsReadOnly(labels.Select(x => (Freeze(x.Pair.Positive), Freeze(x.Pair.Negative))).ToArray()));
    }

    private static string RowName(int rank, Bipartition cycles) =>
        FormattableString.Invariant($"C{rank}:{PartitionLabels.Cycles(cycles.Positive)}|{PartitionLabels.Cycles(cycles.Negative)}");

    // The cuspidal normalization is q^((rank - relative rank)/2).
    // Only the final scalar conversion depends on the choice of variable.
    internal T[,] GreenValues<T>(Func<LaurentPolynomial, int, T> normalize)
    {
        var values = new T[Classes.Count, Classes.Count];
        var offset = 0;
        foreach (var block in Series)
        {
            var rows = Expand(block, green: true);
            for (var i = 0; i < rows.Length; i++)
                for (var j = 0; j < Classes.Count; j++)
                    values[offset + i, j] = normalize(rows[i][j], Rank - block.Rank);
            offset += rows.Length;
        }
        return values;
    }

    internal static LaurentPolynomial NormalizeInQ(LaurentPolynomial value, int shift)
    {
        if (shift % 2 != 0) throw new ArithmeticException("Expected an integral Springer shift in q.");
        return shift == 0 || value.IsZero ? value : value * LaurentPolynomial.Variable.Pow(shift / 2);
    }

    internal LaurentPolynomial[][] AlmostCharacters()
    {
        // In odd characteristic only the principal Springer series contributes.
        if (!characteristicTwo) return Expand(Series[0], green: false);

        // In XSP(4,2) the signed defects 1, -1, 3, -3, ... map to symbol
        // defects |2d-1| = 1, 3, 5, 7, ... in the same bipartition order.
        // Every series contributes, with its own integral cuspidal shift.
        var result = new List<LaurentPolynomial[]>(Classes.Count);
        foreach (var block in Series)
        {
            var rows = Expand(block, green: false);
            var shift = Rank - block.Rank;
            if (shift != 0)
                foreach (var row in rows)
                    for (var j = 0; j < row.Length; j++)
                        row[j] = NormalizeInQ(row[j], shift);
            result.AddRange(rows);
        }
        return result.ToArray();
    }

    // The Green basis uses the relative Weyl transform. Almost characters
    // use X directly. Expand both in the same rational class order.
    private LaurentPolynomial[][] Expand(Series block, bool green)
    {
        var systems = block.Systems;
        var shift = Rank - block.Rank;
        var (characters, pairing) = Weyl.Pairing(block.Rank, checked(Rank * Rank - shift));
        var (x, y) = GreenKernel.Factor(pairing, systems.Select(s => s.Support.Dimension).ToArray(),
            systems.Select(s => s.Support.Offset).ToArray());
        var source = green ? GreenKernel.Transform(characters, x) : x;
        var rows = new LaurentPolynomial[systems.Length][];

        // Component characters expand local systems into rational classes.
        for (var i = 0; i < systems.Length; i++)
        {
            var row = Enumerable.Repeat(LaurentPolynomial.Zero, sizes.Length).ToArray();
            for (var k = 0; k < systems.Length; k++)
            {
                var (support, mask) = systems[k];
                if (source[i, k].IsZero) continue;
                for (var j = 0; j < support.Order; j++)
                    row[support.Offset + j] += Sign(mask, j) * source[i, k];
            }
            rows[i] = row;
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
        return rows;
    }
}
