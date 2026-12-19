using System.Numerics;

namespace Chevie;

// Quotient the expanded dual orbits as in TsChevie's LinearTraceDomain.ts
// (MIT, see PROVENANCE.md). All slot and cycle orders follow first occurrence.
internal sealed class SLTraceDomain
{
    private readonly record struct Slot(int Factor, int Power, int Next);
    private readonly Slot[] slots;
    private readonly IReadOnlyList<GLCharacterFactor> factors;
    private readonly int[] permutation;
    private readonly int order;

    internal SLTraceDomain(IReadOnlyList<GLCharacterFactor> factors, int order, int[] determinantPermutation)
    {
        this.factors = factors;
        this.order = order;
        permutation = determinantPermutation;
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
        if (Cycles(permutation).Any(c => c.Length != order))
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

    private static IEnumerable<int[]> Cycles(int[] map)
    {
        var seen = new bool[map.Length];
        for (var i = 0; i < map.Length; i++)
        {
            if (seen[i]) continue;
            var cycle = new List<int>();
            for (var j = i; !seen[j]; j = map[j])
            {
                seen[j] = true;
                cycle.Add(j);
            }
            yield return cycle.ToArray();
        }
    }

    internal (GLCharacterFactor[] Factors, SLTraceCoordinate[] Coordinates) Compress(int d)
    {
        // Translation by 1/d is the (h/d)-th power of the supplied generator.
        var map = new int[slots.Length];
        for (var i = 0; i < slots.Length; i++)
        {
            var j = i;
            for (var k = 0; k < order / d; k++) j = permutation[j];
            map[i] = j;
        }
        var blocks = Cycles(map).ToArray();
        var blockOf = new int[slots.Length];
        for (var i = 0; i < blocks.Length; i++)
            foreach (var j in blocks[i]) blockOf[j] = i;

        // The induced Frobenius cycles are the dual factors on GL(n/d).
        var next = blocks.Select(block => blockOf[slots[block[0]].Next]).ToArray();
        var compressed = new List<GLCharacterFactor>();
        var coordinates = new List<SLTraceCoordinate>();
        foreach (var cycle in Cycles(next))
        {
            var slot = slots[blocks[cycle[0]][0]];
            var name = FormattableString.Invariant($"compressed{compressed.Count}");
            compressed.Add(new(name, cycle.Length, factors[slot.Factor].Partition.ToArray()));
            coordinates.Add(new(slot.Factor, slot.Power, d, new Rational(d - 1, 2)));
        }
        return (compressed.ToArray(), coordinates.ToArray());
    }

    // A permutation of the right order may still be the wrong generator.
    internal Rational[] ValidateTwist(BigInteger q, IReadOnlyList<BigInteger> exponents)
    {
        var spectrum = new GLCharacterSpectrum(factors, q, exponents);
        if ((q - 1) % order != 0 || spectrum.RestrictionIndex() != order)
            throw new ArgumentException("The selected order must equal the full rational stabilizer order.", nameof(exponents));

        var phases = factors.Select((f, i) => new Rational(exponents[i], BigInteger.Pow(q, f.Degree) - 1)).ToArray();
        var expanded = slots.Select(s => phases[s.Factor] * BigInteger.Pow(q, s.Power)).ToArray();
        var shift = new Rational(1, order);
        for (var i = 0; i < slots.Length; i++)
            if (!(expanded[i] + shift - expanded[permutation[i]]).IsInteger)
                throw new ArgumentException("The permutation must translate dual phases by 1/h.", nameof(exponents));
        return phases;
    }
}
