using System.Numerics;
using static System.FormattableString;

namespace Chevie;

// OrbitProfiles.ts (MIT, see PROVENANCE.md). The two catalog sides
// share the decorated spectrum and its determinant distribution.
internal sealed class DeterminantSpectrum
{
    internal int Order { get; }
    internal IReadOnlyList<DeterminantSlot> Slots { get; }
    internal IReadOnlyList<int> Permutation { get; }
    internal IReadOnlyList<DeterminantCapacity> Capacities { get; }
    internal LaurentPolynomial[] Counts { get; }
    internal string Label { get; }

    internal static IEnumerable<DeterminantSpectrum> Profiles(TypeAFieldBranch branch)
    {
        var counts = new DeterminantCounts(branch);
        var modulus = branch.ScalarIndex;
        foreach (var h in TypeAJordanData.Divisors(modulus))
        foreach (var primary in LinearSlot.Profiles(branch.Dimension / h))
        {
            var residues = new int[primary.Length];
            do
            {
                yield return new(branch, h, primary, residues, counts);
            } while (NextDecoration(primary, residues, h));
        }
    }

    // Lexicographic residues, nondecreasing inside each run of equal partitions.
    private static bool NextDecoration(LinearSlot[] primary, int[] residues, int order)
    {
        var i = residues.Length - 1;
        while (i >= 0 && residues[i] == order - 1) i--;
        if (i < 0) return false;
        residues[i]++;
        for (i++; i < residues.Length; i++)
        {
            var equal = primary[i].Degree == primary[i - 1].Degree
                && primary[i].Partition.AsSpan().SequenceEqual(primary[i - 1].Partition);
            residues[i] = equal ? residues[i - 1] : 0;
        }
        return true;
    }

    private DeterminantSpectrum(TypeAFieldBranch branch, int order, LinearSlot[] primary, int[] residues,
        DeterminantCounts counts)
    {
        Order = order;
        var unitary = branch.Step == -1;
        var slots = new DeterminantSlot[primary.Length];
        var permutation = new List<int>();
        var labels = new string[primary.Length];
        for (var i = 0; i < primary.Length; i++)
        {
            var (degree, partition) = primary[i];
            var residue = residues[i];
            var copies = (int)BigInteger.GreatestCommonDivisor(order, residue);
            var period = degree * (order / copies);
            // After e arrows the lift translates by εk/h. Returning to
            // the first copy therefore rotates by e times the inverse of εk/c.
            var rotation = degree * Inverse(branch.Step * residue / copies, order / copies);
            var modulus = TypeAJordanData.FixedPoints(degree, unitary);
            var full = TypeAJordanData.FixedPoints(period, unitary);
            var slope = full.DivideExact(modulus) * new Rational(Sign(period - degree), order);
            var stride = full * new Rational(Sign(period - 1), order);
            slots[i] = new(Invariant($"k{i + 1}"), degree, Array.AsReadOnly(partition), residue,
                modulus, copies, period, rotation, slope, stride);
            labels[i] = Invariant($"{degree}:[{PartitionLabels.Cycles(partition)}]@{residue}");
            var offset = permutation.Count;
            for (var copy = 0; copy < copies; copy++)
            for (var j = 0; j < period; j++)
                permutation.Add(copy + 1 < copies ? permutation.Count + period : offset + (j + rotation) % period);
        }
        Label = string.Join(" | ", labels);
        Slots = Array.AsReadOnly(slots);
        Permutation = permutation.AsReadOnly();
        Capacities = Array.AsReadOnly(slots.GroupBy(s => (s.Degree, s.Residue))
            .Select(p => new DeterminantCapacity(p.Key.Degree, p.Key.Residue, p.Count(),
                counts.Supply(p.Key.Degree, p.Key.Residue, order))).ToArray());
        Counts = counts.Distribution(order, slots);

        int Sign(int power) => unitary && power % 2 != 0 ? -1 : 1;
    }

    private static int Inverse(int value, int modulus)
    {
        // The reduced residue and modulus are coprime. Modulus one has rotation zero.
        long a = modulus, b = value, x = 0, y = 1;
        while (b != 0)
        {
            var q = a / b;
            (a, b) = (b, a - q * b);
            (x, y) = (y, x - q * y);
        }
        return (int)((a * x % modulus + modulus) % modulus);
    }
}

// Name the row and column starts only once for all marks on a profile.
internal sealed class DeterminantProfile(TypeAFieldBranch branch, DeterminantSpectrum spectrum, bool row)
{
    internal int Order => spectrum.Order;
    internal string Label => spectrum.Label;
    internal string Prefix { get; } = branch.Id + (row ? "/character/" : "/class/");
    internal int TranslationOrder { get; } = row || branch.IsImage ? branch.DeterminantIndex : branch.ObstructionCount;
    internal int ExtensionCount { get; } = branch.IsImage ? 1 : branch.DeterminantIndex;
    internal IReadOnlyList<string> CentralVariables { get; } = Array.AsReadOnly(Enumerable.Range(1, branch.Frobenius.Count)
        .Select(i => row ? Invariant($"w{i}") : Invariant($"t{i}")).ToArray());
    internal IReadOnlyList<DeterminantSlot> Slots { get; } = row ? spectrum.Slots
        : Array.AsReadOnly(spectrum.Slots.Select((slot, i) => slot with { Name = Invariant($"j{i + 1}") }).ToArray());
    internal IReadOnlyList<int> Permutation => spectrum.Permutation;
    internal IReadOnlyList<DeterminantCapacity> Capacities => spectrum.Capacities;
}
