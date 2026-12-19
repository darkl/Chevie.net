using System.Numerics;
using static Chevie.SymplecticSpringer;

namespace Chevie;

// Common rational classes and Springer factors for odd-characteristic Sp.
// See TsChevie ClassicalFamily.ts and ClassicalBCData.ts (MIT, PROVENANCE.md).
internal sealed class SymplecticTableData
{
    private readonly LaurentPolynomial[] sizes;
    internal int Rank { get; }
    internal Series[] Series { get; }
    internal SignedCharacters Weyl { get; } = new();
    internal IReadOnlyList<(int Geometric, int Component)> Classes { get; }
    internal IReadOnlyList<IReadOnlyList<int>> ColumnPartitions { get; }
    internal IReadOnlyList<string> ColumnNames { get; }

    internal SymplecticTableData(int dimension)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(dimension, 2);
        if (dimension % 2 != 0)
            throw new ArgumentOutOfRangeException(nameof(dimension), "A symplectic space has even dimension.");
        Rank = dimension / 2;
        (Series, var supports) = Build(Rank, Weyl);
        var classes = supports.SelectMany((s, i) =>
            Enumerable.Range(0, s.Order).Select(j => (Geometric: i, Component: j))).ToArray();
        Classes = Array.AsReadOnly(classes);
        sizes = new LaurentPolynomial[classes.Length];
        ColumnPartitions = Array.AsReadOnly(classes.Select(c => Freeze(supports[c.Geometric].Partition)).ToArray());
        ColumnNames = Array.AsReadOnly(classes.Select(c => ClassName(supports[c.Geometric], c.Component)).ToArray());
    }

    internal static IReadOnlyList<int> Freeze(int[] parts) => Array.AsReadOnly(parts);

    private static string ClassName(Support support, int component)
    {
        var name = PartitionLabels.Name(support.Partition);
        if (support.Order == 1) return name;
        var bits = BitOperations.Log2((uint)support.Order);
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

    // The Green basis uses the relative Weyl transform. Almost characters
    // use X directly. Expand both in the same rational class order.
    internal LaurentPolynomial[][] Expand(Series block, bool green)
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
