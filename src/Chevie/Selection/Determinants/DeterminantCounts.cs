using System.Numerics;
using static Chevie.TypeAJordanData;

namespace Chevie;

// OrbitCounts.ts and ScalarOrbitCounts.ts (MIT, see PROVENANCE.md).
// D is the full scalar index gcd(n,q−ε), before the central quotient.
internal sealed class DeterminantCounts(TypeAFieldBranch branch)
{
    private readonly int modulus = branch.ScalarIndex;
    private readonly Dictionary<(int Degree, int Residue, int Order), LaurentPolynomial> supplies = [];

    internal LaurentPolynomial Supply(int degree, int residue, int order)
    {
        var key = (degree, residue, order);
        if (!supplies.TryGetValue(key, out var count))
            supplies.Add(key, count = OrbitSupply(degree, residue, order, branch.Step == -1));
        return count;
    }

    // One digit per (degree, residue, partition), with base one greater
    // than its required count. This indexes partial assignments without
    // bounding the total number of digits by the machine word size.
    private sealed record Colour(int Degree, int Residue, int Size, int Required, BigInteger Place);
    private readonly record struct State(BigInteger Digits, int Determinant);

    internal LaurentPolynomial[] Distribution(int order, IReadOnlyList<DeterminantSlot> slots)
    {
        var colours = new List<Colour>();
        var place = BigInteger.One;
        for (var start = 0; start < slots.Count;)
        {
            var slot = slots[start];
            var end = start + 1;
            while (end < slots.Count && slots[end].Degree == slot.Degree && slots[end].Residue == slot.Residue
                && slots[end].Partition.SequenceEqual(slot.Partition)) end++;
            colours.Add(new(slot.Degree, slot.Residue, slot.Partition.Sum(), end - start, place));
            place *= end - start + 1;
            start = end;
        }

        var result = Enumerable.Repeat(LaurentPolynomial.Zero, modulus).ToArray();
        // Möbius inversion removes spectra admitting any additional translation of order f.
        foreach (var f in Divisors(modulus / order))
        {
            var sign = Mobius(f);
            if (sign == 0) continue;
            var total = order * f;
            // The product of an even cycle contributes −1. Its determinant
            // exponent survives modulo D precisely on this field branch.
            var shift = total % 2 == 0 && branch.Dimension / total % 2 == 1 && branch.FieldIndex == modulus
                ? modulus / 2 : 0;
            var states = new Dictionary<State, LaurentPolynomial> { [new(0, shift)] = LaurentPolynomial.One };
            for (var k = 0; k < modulus; k++)
            {
                // An extra translation splits one orbit into c copies with
                // the same partition and compressed residue k/c modulo h.
                var c = (int)BigInteger.GreatestCommonDivisor(f, k);
                var pools = colours.Where(t => t.Residue == k / c % order && t.Degree % (f / c) == 0
                    && t.Required >= c).GroupBy(t => t.Degree);
                foreach (var pool in pools)
                {
                    var supply = Supply(pool.Key / (f / c), k, modulus);
                    if (!supply.IsZero) states = Allocate(states, pool.ToArray(), c, k, supply);
                }
            }
            foreach (var (state, weight) in states)
                if (state.Digits == place - 1)
                    result[state.Determinant] += sign * weight;
        }
        return result;
    }

    // Distinct partitions compete for the same pool. After u choices, the
    // coefficient for taking j more cycles of one colour is binomial(supply−u,j).
    private Dictionary<State, LaurentPolynomial> Allocate(Dictionary<State, LaurentPolynomial> states,
        Colour[] pool, int copies, int residue, LaurentPolynomial supply)
    {
        var next = new Dictionary<State, LaurentPolynomial>();
        foreach (var (state, weight) in states) Visit(0, state, 0, weight);
        return next;

        void Visit(int index, State state, int used, LaurentPolynomial weight)
        {
            if (index == pool.Length)
            {
                next[state] = next.GetValueOrDefault(state, LaurentPolynomial.Zero) + weight;
                return;
            }
            var colour = pool[index];
            var filled = (int)(state.Digits / colour.Place % (colour.Required + 1));
            var remaining = (colour.Required - filled) / copies;
            Visit(index + 1, state, used, weight);
            for (var j = 1; j <= remaining; j++)
            {
                weight *= (supply - (used + j - 1)) * new Rational(1, j);
                var exponent = (state.Determinant + (long)colour.Size * residue) % modulus;
                state = new(state.Digits + copies * colour.Place, (int)exponent);
                Visit(index + 1, state, used + j, weight);
            }
        }
    }
}
