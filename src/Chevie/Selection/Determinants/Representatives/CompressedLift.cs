using System.Numerics;
using static Chevie.DeterminantArithmetic;
using static Chevie.TypeAClassPhases;

namespace Chevie;

// OrbitProfiles.ts (MIT, see PROVENANCE.md). Use the same signed spectrum
// for dual and class lifts because their cyclic charts agree in both forms.
internal sealed class CompressedLift
{
    private readonly List<DeterminantPrimary> primary = [];
    internal int Order { get; }
    internal BigInteger Exponent { get; }
    internal BigInteger[] Starts => primary.Select(p => p.Exponent).ToArray();

    internal CompressedLift(TypeAFieldBranch branch, BigInteger q, IReadOnlyList<DeterminantPrimary> lift)
    {
        ArgumentNullException.ThrowIfNull(lift);
        long remaining = branch.Dimension;
        foreach (var p in lift)
        {
            ArgumentNullException.ThrowIfNull(p);
            foreach (var part in p.Partition)
            {
                remaining -= (long)p.Degree * part;
                if (remaining < 0) break;
                Exponent += p.Exponent * part;
            }
            if (remaining < 0) break;
        }
        if (remaining != 0)
            throw new ArgumentException("The lift must account for the full dimension.", nameof(lift));

        var spectrum = new TypeADualSpectrum(lift.Select(p => (p.Degree, p.Partition)).ToArray(),
            q, lift.Select(p => p.Exponent).ToArray(), branch.Step == -1);
        Order = spectrum.RestrictionIndex();
        var phases = spectrum.SlotPhases();
        var seen = new HashSet<Rational>();
        var offset = 0;
        foreach (var p in lift)
        {
            var x = ModuloOne(Order * phases[offset]);
            offset += p.Degree;
            if (seen.Contains(x)) continue;
            var y = x;
            var degree = 0;
            do
            {
                seen.Add(y);
                y = ModuloOne(branch.Step * q * y);
                degree++;
            } while (y != x);
            var sign = degree % 2 == 0 ? branch.Step : 1;
            var modulus = BigInteger.Pow(q, degree) - (degree % 2 == 0 ? 1 : branch.Step);
            var exponent = Mod(Integer(sign * modulus * x), modulus);
            var least = OrbitChart.Least(exponent, modulus, degree, branch.Step * q);
            primary.Add(new(degree, least, p.Partition.ToArray()));
        }
        primary.Sort(Compare);
    }

    private int Compare(DeterminantPrimary a, DeterminantPrimary b)
    {
        var result = a.Degree.CompareTo(b.Degree);
        if (result == 0) result = a.Partition.Sum().CompareTo(b.Partition.Sum());
        if (result == 0)
            for (var i = 0; i < Math.Min(a.Partition.Count, b.Partition.Count) && result == 0; i++)
                result = a.Partition[i].CompareTo(b.Partition[i]);
        if (result == 0) result = (a.Exponent % Order).CompareTo(b.Exponent % Order);
        return result != 0 ? result : a.Exponent.CompareTo(b.Exponent);
    }

    internal bool Matches(DeterminantFamily family)
    {
        if (family.ScalarOrder != Order || family.Slots.Count != primary.Count) return false;
        for (var i = 0; i < primary.Count; i++)
        {
            var slot = family.Slots[i];
            var p = primary[i];
            if (slot.Degree != p.Degree || slot.Residue != p.Exponent % Order ||
                !slot.Partition.SequenceEqual(p.Partition)) return false;
        }
        return true;
    }
}
