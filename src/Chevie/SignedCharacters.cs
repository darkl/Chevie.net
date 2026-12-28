using System.Numerics;

namespace Chevie;

// Colored cycle order and character recursion follow TsChevie and
// Combinat.jl (MIT, see PROVENANCE.md).
internal readonly record struct Bipartition(int[] Positive, int[] Negative)
{
    // The signed torus matcher sorts relative lengths in increasing order.
    internal int[] SignedLengths() => Positive.Concat(Negative.Select(k => -k)).Order().ToArray();

    // Each signed cycle contributes an independent sign to its Weyl centralizer.
    internal BigInteger Centralizer() =>
        SymmetricCharacters.Centralizer(Positive) * SymmetricCharacters.Centralizer(Negative)
            << (Positive.Length + Negative.Length);

    // Pad the shorter partition to realize the prescribed defect with the
    // fewest entries. Beta sets use step one and classical Springer rows use step two or four.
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

// Restriction to the even signed subgroup follows TsChevie EvenSignedCharacters.ts
// and Chevie.jl weyld.jl (Jean Michel, Frank Luebeck, Goetz Pfeiffer 1994–2001).
// See PROVENANCE.md for the MIT notices.
internal readonly record struct SignedParameter(Bipartition Pair, int? Constituent = null);

internal enum SignedBasisKind { Signed, SplitD, TwistedD }

internal sealed record SignedBasis(int Rank, SignedBasisKind Kind, SignedParameter[] Characters, SignedParameter[] Cycles)
{
    internal static SignedBasis Create(int rank, Bipartition[] pairs, SignedBasisKind kind)
    {
        if (kind == SignedBasisKind.Signed)
        {
            var labels = pairs.Select(p => new SignedParameter(p)).ToArray();
            return new(rank, kind, labels, labels);
        }

        // The character and class parameters have different symmetry conditions.
        var characters = new List<SignedParameter>();
        var cycles = new List<SignedParameter>();
        foreach (var pair in pairs)
        {
            var (positive, negative) = pair;
            if (kind == SignedBasisKind.TwistedD)
            {
                // Preferred extensions put the smallest unmatched beta entry in
                // the lower row. Frobenius exchanges the two constituents of equal rows.
                // See TsChevie TwistedDCharacters.ts and Chevie.jl weyl2d.jl
                // (Frank Luebeck 1994–2001, MIT, see PROVENANCE.md).
                var (upper, lower) = pair.SymbolRows(0, step: 1, lowerShift: 0);
                if (upper.AsSpan().SequenceCompareTo(lower) > 0) characters.Add(new(pair));
                if (negative.Length % 2 == 1) cycles.Add(new(pair));
                continue;
            }
            var comparison = positive.AsSpan().SequenceCompareTo(negative);
            if (comparison < 0) characters.Add(new(pair));
            if (comparison == 0)
            {
                characters.Add(new(pair, 0));
                characters.Add(new(pair, 1));
            }

            if (negative.Length % 2 != 0) continue;
            if (negative.Length == 0 && positive.All(x => x % 2 == 0))
            {
                cycles.Add(new(pair, 0));
                cycles.Add(new(pair, 1));
            }
            else cycles.Add(new(pair));
        }
        return new(rank, kind, characters.ToArray(), cycles.ToArray());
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
    internal BigInteger Character(Bipartition shape, Bipartition cycles, int offset = 0)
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

    // Equal bipartitions restrict to two irreducibles. Their difference is
    // supported on split cycles and uses the character on the halved partition.
    internal BigInteger RestrictedCharacter(SignedParameter shape, SignedParameter cycles)
    {
        var value = Character(shape.Pair, cycles.Pair, 0);
        if (shape.Constituent is null) return value;
        if (cycles.Constituent is not null)
        {
            var half = cycles.Pair.Positive.Select(x => x / 2).ToArray();
            var difference = symmetric.Character(shape.Pair.Positive, half) << half.Length;
            value += shape.Constituent == cycles.Constituent ? difference : -difference;
        }
        if (!value.IsEven) throw new ArithmeticException("Nonintegral split Weyl character.");
        return value / 2;
    }

    internal (BigInteger[,] Characters, LaurentPolynomial[,] Pairing) Pairing(SignedBasis basis, int exponent)
    {
        var typeD = basis.Kind != SignedBasisKind.Signed;
        var count = basis.Cycles.Length;
        var characters = new BigInteger[count, count];
        var weighted = new LaurentPolynomial[count];
        var q = LaurentPolynomial.Variable;
        var numerator = LaurentPolynomial.One;
        var order = BigInteger.One;
        for (var i = 1; i <= basis.Rank; i++)
        {
            // The graph involution negates the degree-n invariant of W(D_n).
            // Only the graded numerator changes, since the coset has order |W(D_n)|.
            var last = typeD && i == basis.Rank;
            var degree = last ? i : 2 * i;
            numerator *= q.Pow(degree) + (last && basis.Kind == SignedBasisKind.TwistedD ? 1 : -1);
            order *= degree;
        }
        for (var c = 0; c < count; c++)
        {
            var cycle = basis.Cycles[c];
            var (positive, negative) = cycle.Pair;
            var bits = positive.Length + negative.Length;
            if (typeD && cycle.Constituent is null) bits--;
            var centralizer = SymmetricCharacters.Centralizer(positive) * SymmetricCharacters.Centralizer(negative)
                << bits;
            var determinant = LaurentPolynomial.One;
            foreach (var part in positive) determinant *= q.Pow(part) - 1;
            foreach (var part in negative) determinant *= q.Pow(part) + 1;
            weighted[c] = numerator.DivideExact(determinant) * new Rational(order / centralizer);
            for (var i = 0; i < count; i++)
                characters[i, c] = RestrictedCharacter(basis.Characters[i], cycle);
        }
        return (characters, GreenKernel.Pairing(characters, weighted, order, exponent));
    }
}
