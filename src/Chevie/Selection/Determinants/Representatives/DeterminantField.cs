using System.Numerics;
using static Chevie.DeterminantArithmetic;

namespace Chevie;

/// <summary>Canonical ordinary characters and classes at one admissible field size.</summary>
/// <remarks>Use <see cref="Character"/> and <see cref="Class"/> for known compressed starts.
/// Use <see cref="ReduceCharacter"/> and <see cref="ReduceClass"/> for full GL or GU lifts.
/// Enumeration visits cyclic starts and central digits, so its cost grows with the field size.</remarks>
public sealed class DeterminantField
{
    private readonly DeterminantLattice lattice;

    /// <summary>Symbolic catalog defining the group and its field branch.</summary>
    public DeterminantFamilySelector Selector { get; }
    /// <summary>Prime power q, including for groups with unitary Frobenius.</summary>
    public BigInteger FieldSize { get; }
    /// <summary>Order of the selected finite group.</summary>
    public BigInteger GroupOrder { get; }
    /// <summary>Positive Smith moduli of qM − I in the central directions, including unit factors.</summary>
    public IReadOnlyList<BigInteger> CentralModuli => lattice.Basis.Moduli;

    internal DeterminantField(DeterminantFamilySelector selector, BigInteger q)
    {
        Selector = selector;
        FieldSize = q;
        GroupOrder = Integer(selector.GroupOrder.Evaluate(q));
        lattice = new(selector.Branch, q);
    }

    /// <summary>Converts Smith digits to a central point in the original basis, in turns modulo one.</summary>
    /// <param name="obstruction">Class obstruction coset, starting at zero.</param>
    /// <param name="digits">One integer per entry of <see cref="CentralModuli"/>. Omission selects all zeros.</param>
    public IReadOnlyList<Rational> TorusPoint(int obstruction, IReadOnlyList<BigInteger>? digits = null) =>
        Array.AsReadOnly(lattice.Point(obstruction, digits));

    /// <summary>Normalizes a compressed character and selects a compatible scalar extension.</summary>
    /// <param name="familyId">Character family ID on this branch, including the constituent index.</param>
    /// <param name="starts">One cyclic start per compressed slot, with the required residue.</param>
    /// <param name="torusWeight">Central weight in the original basis, defaulting to zero.</param>
    /// <param name="extension">Compatible extension index. Omission selects the first. PSL and PSU require zero.</param>
    public DeterminantCharacter Character(string familyId, IReadOnlyList<BigInteger> starts,
        IReadOnlyList<BigInteger>? torusWeight = null, int? extension = null)
    {
        var family = Selector.CharacterFamily(familyId);
        var point = new OrbitChart(this, family).FromStarts(starts);
        return SelectCharacter(family, point, lattice.Weight(torusWeight), extension);
    }

    /// <summary>Normalizes a compressed class in the selected determinant frame.</summary>
    /// <param name="familyId">Class family ID, including the obstruction and determinant mark.</param>
    /// <param name="starts">One cyclic start per compressed slot, with the required residue.</param>
    /// <param name="torus">Central point in turns. Omission selects zero Smith digits in this obstruction coset.</param>
    public DeterminantClass Class(string familyId, IReadOnlyList<BigInteger> starts, IReadOnlyList<Rational>? torus = null)
    {
        var family = Selector.ClassFamily(familyId);
        var point = new OrbitChart(this, family).FromStarts(starts);
        var t = torus == null ? lattice.Point(family.Obstruction)
            : lattice.CheckedPoint(lattice.Scalar(family.Obstruction), torus);
        return SelectClass(family, point, t);
    }

    /// <summary>Recovers the exact self-twist order, compresses a full dual lift and normalizes its central weight.</summary>
    /// <param name="lift">Full dual primary orbits and their signed cyclic exponents.</param>
    /// <param name="torusWeight">Integral central weight, defaulting to zero.</param>
    /// <param name="scalarWeight">Weight cancelling the full central character and compatible with the kernel.
    /// Omission chooses the least nonnegative period shift of the negative central exponent.</param>
    /// <param name="index">Zero-based constituent index in Whittaker order.</param>
    public DeterminantCharacter ReduceCharacter(IReadOnlyList<DeterminantPrimary> lift,
        IReadOnlyList<BigInteger>? torusWeight = null, BigInteger? scalarWeight = null, int index = 0)
    {
        var compressed = new CompressedLift(Selector.Branch, FieldSize, lift);
        var order = BigInteger.GreatestCommonDivisor(Selector.Branch.DeterminantIndex, compressed.Order);
        if (index < 0 || index >= order) throw new ArgumentOutOfRangeException(nameof(index));
        var (weight, extension, shift) = lattice.LiftCharacter(torusWeight, scalarWeight, compressed.Exponent);
        var family = Selector.CharacterFamilies.FirstOrDefault(r => r.Index == index && compressed.Matches(r))
            ?? throw new ArgumentException("No eligible character has this lift and constituent index.", nameof(index));
        var point = new OrbitChart(this, family).FromLift(compressed, shift);
        return SelectCharacter(family, point, weight, extension);
    }

    /// <summary>Reduces the class of (t, ξ⁻¹g), transporting its determinant mark to the fixed cut.</summary>
    /// <param name="lift">Full primary orbits of g, including Jordan block sizes.</param>
    /// <param name="scalar">Correcting scalar ξ in turns, with ξⁿ equal to the determinant of g.</param>
    /// <param name="torus">Central point t in turns with the prescribed Frobenius discrepancy.
    /// Supply one entry per central direction.</param>
    /// <param name="labelPower">Relative determinant mark of the supplied lift.</param>
    /// <param name="originPower">Determinant exponent from the supplied origin to the fixed cut.</param>
    public DeterminantClass ReduceClass(IReadOnlyList<DeterminantPrimary> lift, Rational scalar,
        IReadOnlyList<Rational>? torus = null, BigInteger labelPower = default, BigInteger originPower = default)
    {
        var compressed = new CompressedLift(Selector.Branch, FieldSize, lift);
        var (obstruction, t, shift) = lattice.LiftClass(scalar, torus ?? [], compressed.Exponent);
        var family = Selector.ClassFamilies.FirstOrDefault(c => c.Obstruction == obstruction &&
            c.LabelPower == Mod(labelPower + originPower, c.MarkCount) && compressed.Matches(c))
            ?? throw new ArgumentException("No class has this lift and obstruction.", nameof(lift));
        return SelectClass(family, new OrbitChart(this, family).FromLift(compressed, shift), t);
    }

    /// <summary>Enumerates characters in family, start, central digit and extension order.</summary>
    /// <param name="familyId">Optional restriction to a single character family.</param>
    public IEnumerable<DeterminantCharacter> Characters(string? familyId = null)
    {
        var families = familyId == null ? Selector.CharacterFamilies : [Selector.CharacterFamily(familyId)];
        foreach (var family in families)
        foreach (var point in Points(family))
        foreach (var digits in lattice.Basis.Digits())
        foreach (var row in Extensions(family, point, lattice.Basis.Weight(digits)))
            yield return row;
    }

    /// <summary>Enumerates classes in family, start and central digit order.</summary>
    /// <param name="familyId">Optional restriction to a single class family.</param>
    public IEnumerable<DeterminantClass> Classes(string? familyId = null)
    {
        var families = familyId == null ? Selector.ClassFamilies : [Selector.ClassFamily(familyId)];
        foreach (var family in families)
        foreach (var point in Points(family))
        {
            if (!MatchesDeterminant(family, point)) continue;
            foreach (var digits in lattice.Basis.Digits())
            {
                var t = lattice.Point(family.Obstruction, digits);
                var least = LeastPoint(point, t);
                if (least.AsSpan().SequenceEqual(t))
                    yield return new(family, this, point, lattice.Scalar(family.Obstruction), least);
            }
        }
    }

    private IEnumerable<MarkedSpectrum> Points(DeterminantFamily family) =>
        DeterminantFamilySelector.Count(family, FieldSize).IsZero ? [] : new OrbitChart(this, family).Representatives();

    private DeterminantCharacter SelectCharacter(DeterminantCharacterFamily family, MarkedSpectrum point,
        BigInteger[] weight, int? extension) =>
        Extensions(family, point, weight).FirstOrDefault(r => extension == null || r.Extension == extension)
        ?? throw new ArgumentException("No compatible scalar extension for these starts and weight.", nameof(extension));

    private IEnumerable<DeterminantCharacter> Extensions(DeterminantCharacterFamily family, MarkedSpectrum point,
        BigInteger[] weight)
    {
        var basis = lattice.Pair(weight);
        for (var i = 0; i < family.ExtensionCount; i++)
        {
            var scalar = basis + (BigInteger)Selector.Branch.KernelOrder * i;
            if ((scalar + point.Determinant) % lattice.Period == 0)
                yield return new(family, FieldSize, point, weight, scalar, i);
        }
    }

    private bool MatchesDeterminant(DeterminantClassFamily family, MarkedSpectrum point) =>
        (point.Determinant - family.DeterminantExponent) % lattice.Period == 0;

    private DeterminantClass SelectClass(DeterminantClassFamily family, MarkedSpectrum point, Rational[] torus)
    {
        if (!MatchesDeterminant(family, point))
            throw new ArgumentException("The determinant does not match the selected lifting obstruction.");
        return new(family, this, point, lattice.Scalar(family.Obstruction), LeastPoint(point, torus));
    }

    private Rational[] LeastPoint(MarkedSpectrum point, Rational[] torus)
    {
        var first = point.Shifts[0];
        var best = first.IsZero ? torus : lattice.Translate(torus, first);
        for (var i = 1; i < point.Shifts.Count; i++)
        {
            var candidate = lattice.Translate(torus, point.Shifts[i]);
            if (candidate.AsSpan().SequenceCompareTo(best) < 0) best = candidate;
        }
        return best;
    }
}
