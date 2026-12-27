namespace Chevie;

// Quotient the expanded dual orbits as in TsChevie's LinearTraceDomain.ts
// (MIT, see PROVENANCE.md). All slot and cycle orders follow first occurrence.
internal sealed class TypeATraceDomain
{
    private readonly record struct Slot(int Factor, int Power, int Next);
    private readonly Slot[] slots;
    private readonly IReadOnlyList<TypeADualFactor> factors;
    private readonly int[] permutation;
    private readonly int order;

    internal IReadOnlyList<int> DeterminantPermutation { get; }
    internal int OriginPower { get; }

    internal TypeATraceDomain(TypeACharacterExpansion expansion, int order, int index,
        IReadOnlyList<int> determinantPermutation, int originPower, int additiveCharacterSquareClass, int maximumTerms)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(order, 1);
        ArgumentOutOfRangeException.ThrowIfNegative(index);
        ArgumentOutOfRangeException.ThrowIfGreaterThanOrEqual(index, order);
        ArgumentNullException.ThrowIfNull(determinantPermutation);
        if (additiveCharacterSquareClass is not (1 or -1))
            throw new ArgumentOutOfRangeException(nameof(additiveCharacterSquareClass));
        ArgumentOutOfRangeException.ThrowIfLessThan(maximumTerms, 1);

        OriginPower = (int)(((long)originPower % order + order) % order);
        factors = expansion.Factors;
        this.order = order;
        permutation = determinantPermutation.ToArray();
        DeterminantPermutation = Array.AsReadOnly(permutation);
        slots = new Slot[factors.Sum(f => f.Degree)];
        var start = 0;
        for (var i = 0; i < factors.Count; i++)
        {
            var degree = factors[i].Degree;
            for (var j = 0; j < degree; j++)
                slots[start + j] = new(i, j, start + (j + 1) % degree);
            start += degree;
        }

        if (permutation.Length != slots.Length || permutation.Any(i => i < 0 || i >= slots.Length) ||
            permutation.Distinct().Count() != slots.Length)
            throw new ArgumentException("Supply a permutation of all dual slots.", nameof(determinantPermutation));
        if (PermutationCycles.Of(permutation).Any(c => c.Length != order))
            throw new ArgumentException("Every cycle must have the proposed order.", nameof(determinantPermutation));
        for (var i = 0; i < slots.Length; i++)
        {
            var a = slots[i];
            var b = slots[permutation[i]];
            if (permutation[a.Next] != b.Next || !factors[a.Factor].Partition.SequenceEqual(factors[b.Factor].Partition))
                throw new ArgumentException("The permutation must commute with Frobenius and preserve partitions.",
                    nameof(determinantPermutation));
        }
    }

    internal readonly record struct Orbit(string Name, int Degree, int[] Partition, int Factor, int FrobeniusPower);

    internal Orbit[] Compress(int d)
    {
        // Translation by 1/d is the (h/d)-th power of the supplied generator.
        var map = PermutationCycles.Power(permutation, order / d);
        var blocks = PermutationCycles.Of(map).ToArray();
        var blockOf = new int[slots.Length];
        for (var i = 0; i < blocks.Length; i++)
            foreach (var j in blocks[i]) blockOf[j] = i;

        // The induced Frobenius cycles are the dual factors on GL(n/d) or GU(n/d).
        var next = blocks.Select(block => blockOf[slots[block[0]].Next]).ToArray();
        var compressed = new List<Orbit>();
        foreach (var cycle in PermutationCycles.Of(next))
        {
            var slot = slots[blocks[cycle[0]][0]];
            var name = FormattableString.Invariant($"compressed{compressed.Count}");
            compressed.Add(new(name, cycle.Length, factors[slot.Factor].Partition.ToArray(), slot.Factor, slot.Power));
        }
        return compressed.ToArray();
    }

    // Ramanujan sum over generators of order d, including zero weights.
    internal static long FourierWeight(int d, long offset)
    {
        long sum = 0;
        for (var e = 1; e <= d; e++)
            if (d % e == 0 && offset % e == 0)
                sum += e * TypeAJordanData.Mobius(d / e);
        return sum;
    }

    internal Rational[] ValidateTwist(TypeADualSpectrum exponents) =>
        ValidateTwist(exponents, order, permutation, factors.Select(f => f.Degree));

    // The full translation must be correct even when a quotient uses
    // only a proper power of the generator in its trace components.
    internal static Rational[] ValidateTwist(TypeADualSpectrum exponents, int order,
        IReadOnlyList<int> permutation, IEnumerable<int> degrees)
    {
        if (exponents.DeterminantOrder % order != 0 || exponents.RestrictionIndex() != order)
            throw new ArgumentException("The selected order must equal the full rational stabilizer order.", nameof(exponents));

        var expanded = exponents.SlotPhases();
        var shift = new Rational(1, order);
        for (var i = 0; i < expanded.Length; i++)
            if (!(expanded[i] + shift - expanded[permutation[i]]).IsInteger)
                throw new ArgumentException("The permutation must translate dual phases by 1/h.", nameof(exponents));

        var phases = new List<Rational>();
        var offset = 0;
        foreach (var degree in degrees)
        {
            phases.Add(expanded[offset]);
            offset += degree;
        }
        return phases.ToArray();
    }
}
