using System.Numerics;
using static Chevie.DeterminantArithmetic;

namespace Chevie;

internal sealed record MarkedSpectrum(BigInteger[] Starts, BigInteger[] Exponents,
    BigInteger Determinant, List<Rational> Shifts);

// Representatives.ts and OrbitProfiles.ts (MIT, see PROVENANCE.md).
// A chart specializes the affine expansion once for all starts in a family.
internal sealed class OrbitChart
{
    private readonly DeterminantFamily family;
    private readonly BigInteger q;
    private readonly BigInteger frobenius;
    private readonly Coordinate[] coordinates;
    private readonly (int Degree, IReadOnlyList<int> Partition)[] expanded;

    private sealed record Coordinate(BigInteger Modulus, BigInteger Full, Rational Slope,
        BigInteger Stride, int Sign, int Size);

    internal OrbitChart(DeterminantField field, DeterminantFamily family)
    {
        this.family = family;
        q = field.FieldSize;
        var step = field.Selector.Branch.Step;
        frobenius = step * q;
        coordinates = family.Slots.Select(s => new Coordinate(Integer(s.Modulus.Evaluate(q)),
            BigInteger.Pow(q, s.Period) - (s.Period % 2 == 0 ? 1 : step),
            s.Slope.Evaluate(q), Integer(s.Stride.Evaluate(q)), s.Degree % 2 == 0 ? step : 1,
            s.Partition.Sum())).ToArray();
        expanded = family.Expanded.Select(s => (s.Period, s.Partition)).ToArray();
    }

    internal static BigInteger Least(BigInteger start, BigInteger modulus, int degree, BigInteger frobenius)
    {
        var best = start;
        for (var j = 1; j < degree; j++)
        {
            start = Mod(start * frobenius, modulus);
            best = BigInteger.Min(best, start);
        }
        return best;
    }

    private bool SamePool(int i, int j)
    {
        var a = family.Slots[i];
        var b = family.Slots[j];
        return a.Degree == b.Degree && a.Residue == b.Residue && a.Partition.SequenceEqual(b.Partition);
    }

    private BigInteger[] Translate(BigInteger[] starts, Rational shift)
    {
        var result = new BigInteger[coordinates.Length];
        for (var i = 0; i < result.Length; i++)
        {
            var c = coordinates[i];
            var delta = Integer(shift * family.ScalarOrder * c.Modulus * c.Sign);
            var x = Mod(starts[i] + delta, c.Modulus);
            result[i] = Least(x, c.Modulus, family.Slots[i].Degree, frobenius);
        }
        for (var i = 0; i < result.Length;)
        {
            var end = i + 1;
            while (end < result.Length && SamePool(i, end)) end++;
            Array.Sort(result, i, end - i);
            i = end;
        }
        return result;
    }

    // Every minimizing shift matters for a class with a nontrivial torus.
    private MarkedSpectrum Minimize(BigInteger[] starts)
    {
        var best = starts;
        var shifts = new List<Rational> { 0 };
        for (var i = 1; i < family.TranslationOrder; i++)
        {
            var shift = new Rational(i, family.TranslationOrder);
            var candidate = Translate(starts, shift);
            var comparison = candidate.AsSpan().SequenceCompareTo(best);
            if (comparison > 0) continue;
            if (comparison < 0)
            {
                best = candidate;
                shifts.Clear();
            }
            shifts.Add(shift);
        }
        var exponents = new BigInteger[expanded.Length];
        var determinant = BigInteger.Zero;
        var offset = 0;
        for (var i = 0; i < best.Length; i++)
        {
            var c = coordinates[i];
            var first = Integer(c.Slope * best[i]);
            for (var j = 0; j < family.Slots[i].Copies; j++)
            {
                var value = Mod(first + j * c.Stride, c.Full);
                exponents[offset++] = value;
                determinant += value * c.Size;
            }
        }
        return new(best, exponents, determinant, shifts);
    }

    private bool ExactOrder(MarkedSpectrum point) =>
        new TypeADualSpectrum(expanded, q, point.Exponents, frobenius.Sign < 0).RestrictionIndex() == family.ScalarOrder;

    internal MarkedSpectrum FromLift(CompressedLift lift, Rational shift) =>
        Minimize(Translate(lift.Starts, shift));

    internal MarkedSpectrum FromStarts(IReadOnlyList<BigInteger> starts)
    {
        ArgumentNullException.ThrowIfNull(starts);
        var values = starts.ToArray();
        if (values.Length != coordinates.Length)
            throw new ArgumentException("Supply one start per compressed primary.", nameof(starts));
        for (var i = 0; i < values.Length; i++)
            if (values[i] < 0 || values[i] >= coordinates[i].Modulus ||
                values[i] % family.ScalarOrder != family.Slots[i].Residue)
                throw new ArgumentException("A start is outside its modulus or has the wrong residue.", nameof(starts));
        var point = Minimize(Translate(values, 0));
        if (!ExactOrder(point))
            throw new ArgumentException("The decorated lift has a different scalar stabilizer.", nameof(starts));
        return point;
    }

    internal IEnumerable<MarkedSpectrum> Representatives()
    {
        var starts = new BigInteger[coordinates.Length];
        return Visit(0);

        IEnumerable<MarkedSpectrum> Visit(int i)
        {
            if (i == starts.Length)
            {
                var point = Minimize(starts.ToArray());
                if (point.Shifts[0].IsZero && ExactOrder(point)) yield return point;
                yield break;
            }
            var slot = family.Slots[i];
            var modulus = coordinates[i].Modulus;
            var first = i > 0 && SamePool(i - 1, i) ? starts[i - 1] + family.ScalarOrder : slot.Residue;
            for (var x = first; x < modulus; x += family.ScalarOrder)
            {
                // Only the least start of an orbit of exact period is eligible.
                var y = x;
                var j = 1;
                for (; j < slot.Degree; j++)
                {
                    y = Mod(y * frobenius, modulus);
                    if (y <= x) break;
                }
                if (j < slot.Degree) continue;
                for (j = 0; j < i; j++)
                    if (family.Slots[j].Degree == slot.Degree && starts[j] == x) break;
                if (j < i) continue;
                starts[i] = x;
                foreach (var point in Visit(i + 1)) yield return point;
            }
        }
    }
}
