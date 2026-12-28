namespace Chevie;

/// <summary>Jordan blocks at one Frobenius orbit of traces y = x + x⁻¹ away from x = ±1.</summary>
/// <remarks>
/// The roots x and x⁻¹ of X² − yX + 1 have the same partition. Each occurrence
/// of this factor in a profile requires a distinct trace orbit of exact degree d.
/// <see cref="GSpClassCatalog"/> also accepts these degree, sign and partition decorations;
/// its trace is x + μ/x. Use <see cref="GSpTraceOrbit.NormValue"/> for that prescribed norm.
/// </remarks>
public sealed class SpPrimary
{
    private readonly int[] parts;

    /// <summary>The degree d of the trace over the base field.</summary>
    public int Degree { get; }

    /// <summary>+1 for two roots over the trace field, −1 for a conjugate pair over its quadratic extension.</summary>
    public int Sign { get; }

    /// <summary>The field degree of x over the base field.</summary>
    public long FieldDegree => Sign == 1 ? Degree : 2L * Degree;

    /// <summary>For a nonsplit pair x must have norm one to this degree. Null for a split pair.</summary>
    public int? NormToDegree => Sign == -1 ? Degree : null;

    /// <summary>Jordan block sizes at one eigenvalue in nonincreasing order.</summary>
    public IReadOnlyList<int> Partition { get; }

    /// <summary>The sum of block sizes at one eigenvalue. The factor occupies rank d times this sum.</summary>
    public int Multiplicity { get; }

    /// <summary>Copies a nonempty partition of positive block sizes for a signed trace orbit.</summary>
    /// <exception cref="ArgumentOutOfRangeException">The degree or a part is nonpositive, or the sign is outside {+1, −1}.</exception>
    /// <exception cref="ArgumentException">The partition is empty.</exception>
    /// <exception cref="ArgumentNullException">The partition is null.</exception>
    public SpPrimary(int degree, int sign, params int[] partition)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(degree, 1);
        if (sign is not (1 or -1)) throw new ArgumentOutOfRangeException(nameof(sign));
        ArgumentNullException.ThrowIfNull(partition);
        Degree = degree;
        Sign = sign;
        parts = TypeAPrimary.CopyPartition(partition);
        Partition = Array.AsReadOnly(parts);
        Multiplicity = parts.Sum();
    }

    internal static int Compare(SpPrimary a, SpPrimary b)
    {
        var order = (a.Degree, -a.Sign, a.Multiplicity).CompareTo((b.Degree, -b.Sign, b.Multiplicity));
        return order != 0 ? order : a.parts.AsSpan().SequenceCompareTo(b.parts);
    }
}
