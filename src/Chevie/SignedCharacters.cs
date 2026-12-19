using System.Numerics;

namespace Chevie;

// Colored cycle order and character recursion follow TsChevie and
// Combinat.jl (MIT, see PROVENANCE.md).
internal readonly record struct Bipartition(int[] Positive, int[] Negative)
{
    // Pad the shorter partition to realize the prescribed defect with the
    // fewest entries. Beta sets use step one and symplectic Springer rows use step two or four.
    internal (int[] Upper, int[] Lower) SymbolRows(int defect, int step, int lowerShift)
    {
        var (first, second) = defect < 0 ? (Negative, Positive) : (Positive, Negative);
        var length = Math.Max(second.Length, first.Length - defect);
        return (Row(first, length + defect, 0), Row(second, length, lowerShift));

        int[] Row(int[] parts, int count, int shift)
        {
            var row = new int[count];
            for (var i = 0; i < count; i++)
                row[i] = step * i + shift + (count - i <= parts.Length ? parts[count - i - 1] : 0);
            return row;
        }
    }
}

internal sealed class SignedCharacters
{
    private readonly SymmetricCharacters symmetric = new();
    private readonly Dictionary<int, Bipartition[]> pairs = new();
    private readonly Dictionary<(Bipartition Shape, Bipartition Cycles, int Offset), BigInteger> cache = new();

    // Prepend a largest part. For equal parts, add positive cycles before
    // negative cycles so that each coloring occurs exactly once.
    internal Bipartition[] Bipartitions(int rank)
    {
        if (pairs.TryGetValue(rank, out var cached)) return cached;
        if (rank == 0) return pairs[0] = [new([], [])];
        var result = new List<Bipartition>();
        for (var part = 1; part <= rank; part++)
            foreach (var (positive, negative) in Bipartitions(rank - part))
            {
                if (positive.FirstOrDefault() > part || negative.FirstOrDefault() > part) continue;
                if (negative.FirstOrDefault() != part)
                    result.Add(new([part, .. positive], negative));
                result.Add(new(positive, [part, .. negative]));
            }
        return pairs[rank] = result.ToArray();
    }

    // Murnaghan–Nakayama for C2 wreath S_n. Removing a negative cycle
    // from the second partition contributes one additional minus sign.
    private BigInteger Character(Bipartition shape, Bipartition cycles, int offset)
    {
        if (offset == cycles.Positive.Length + cycles.Negative.Length)
            return shape.Positive.Length + shape.Negative.Length == 0 ? BigInteger.One : BigInteger.Zero;
        var key = (shape, cycles, offset);
        if (cache.TryGetValue(key, out var cached)) return cached;

        var negative = offset >= cycles.Positive.Length;
        var length = negative ? cycles.Negative[offset - cycles.Positive.Length] : cycles.Positive[offset];
        var sum = BigInteger.Zero;
        for (var color = 0; color < 2; color++)
        {
            var outer = color == 0 ? shape.Positive : shape.Negative;
            var remaining = outer.Sum() - length;
            if (remaining < 0) continue;
            foreach (var inner in symmetric.Partitions(remaining))
            {
                var height = SymmetricCharacters.RibbonHeight(outer, inner);
                if (height == 0) continue;
                var next = color == 0 ? shape with { Positive = inner } : shape with { Negative = inner };
                var term = Character(next, cycles, offset + 1);
                var negate = (height % 2 == 0) ^ (negative && color == 1);
                sum += negate ? -term : term;
            }
        }
        return cache[key] = sum;
    }

    internal (BigInteger[,] Characters, LaurentPolynomial[,] Pairing) Pairing(int rank, int exponent)
    {
        var labels = Bipartitions(rank);
        var characters = new BigInteger[labels.Length, labels.Length];
        var weighted = new LaurentPolynomial[labels.Length];
        var q = LaurentPolynomial.Variable;
        var numerator = LaurentPolynomial.One;
        var order = BigInteger.One;
        for (var i = 1; i <= rank; i++)
        {
            numerator *= q.Pow(2 * i) - 1;
            order *= 2 * i;
        }
        for (var c = 0; c < labels.Length; c++)
        {
            var (positive, negative) = labels[c];
            var centralizer = SymmetricCharacters.Centralizer(positive) * SymmetricCharacters.Centralizer(negative)
                << (positive.Length + negative.Length);
            var determinant = LaurentPolynomial.One;
            foreach (var part in positive) determinant *= q.Pow(part) - 1;
            foreach (var part in negative) determinant *= q.Pow(part) + 1;
            weighted[c] = numerator.DivideExact(determinant) * new Rational(order / centralizer);
            for (var i = 0; i < labels.Length; i++)
                characters[i, c] = Character(labels[i], labels[c], 0);
        }
        return (characters, GreenKernel.Pairing(characters, weighted, order, exponent));
    }
}
