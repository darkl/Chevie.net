using System.Globalization;
using System.Numerics;
using System.Text.Json;
using static Chevie.DeterminantArithmetic;

namespace Chevie;

/// <summary>One marked primary of a full linear or unitary lift on either side of the catalog.</summary>
/// <remarks>In degree d the signed phase is ε^(d−1) times the exponent divided by q^d − ε^d.</remarks>
public sealed class DeterminantPrimary
{
    /// <summary>Signed Frobenius period of the orbit.</summary>
    public int Degree { get; }
    /// <summary>Integer exponent in the cyclic chart of this orbit.</summary>
    public BigInteger Exponent { get; }
    /// <summary>Nonincreasing dual partition or Jordan block sizes.</summary>
    public IReadOnlyList<int> Partition { get; }

    /// <summary>Marks a positive-period orbit with an exponent and a nonempty partition.</summary>
    public DeterminantPrimary(int degree, BigInteger exponent, params int[] partition)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(degree, 1);
        Degree = degree;
        Exponent = exponent;
        Partition = TypeADualFactor.CopyPartition(partition);
    }

    internal DeterminantPrimary(DeterminantSlot slot, BigInteger exponent)
        => (Degree, Exponent, Partition) = (slot.Period, exponent, slot.Partition);
}

/// <summary>Canonical marked representative in one finite determinant catalog.</summary>
/// <typeparam name="TFamily">Character or class family carrying the discrete mark.</typeparam>
public abstract class DeterminantRepresentative<TFamily> where TFamily : DeterminantFamily
{
    /// <summary>Symbolic family, including its constituent or class mark.</summary>
    public TFamily Family { get; }
    /// <summary>Prime power q on the selected branch.</summary>
    public BigInteger FieldSize { get; }
    /// <summary>Least compressed cyclic starts under the prescribed rational translations.</summary>
    public IReadOnlyList<BigInteger> Starts { get; }
    /// <summary>Full cyclic exponents in expanded orbit order.</summary>
    public IReadOnlyList<BigInteger> Exponents { get; }
    /// <summary>Expanded GL or GU lift, before the central correction.</summary>
    public IReadOnlyList<DeterminantPrimary> Lift { get; }
    /// <summary>Comparison key within the same field, presentation and side.</summary>
    public string Key { get; }

    internal DeterminantRepresentative(TFamily family, BigInteger q, MarkedSpectrum point,
        int first, int second, IEnumerable<string> central)
    {
        Family = family;
        FieldSize = q;
        Starts = Array.AsReadOnly(point.Starts);
        Exponents = Array.AsReadOnly(point.Exponents);
        Lift = Array.AsReadOnly(family.Expanded.Select((s, i) =>
            new DeterminantPrimary(s, Exponents[i])).ToArray());
        var profile = family.Slots.Select(s => new object[] { s.Degree, s.Partition, s.Residue });
        var id = JsonSerializer.Serialize(new object[] { family.ScalarOrder, profile,
            Starts.Select(k => k.ToString(CultureInfo.InvariantCulture)) });
        Key = FormattableString.Invariant($"{id}/{first}/{second}/{string.Join(',', central)}");
    }
}

/// <summary>One irreducible character with normalized central weights.</summary>
public sealed class DeterminantCharacter : DeterminantRepresentative<DeterminantCharacterFamily>
{
    /// <summary>Integral weight in the original central basis after Smith reduction.</summary>
    public IReadOnlyList<BigInteger> TorusWeight { get; }
    /// <summary>Scalar weight b·w + m times the extension index.</summary>
    public BigInteger ScalarWeight { get; }
    /// <summary>Zero-based compatible extension of the full-group row.</summary>
    public int Extension { get; }
    /// <summary>Degree of this individual constituent.</summary>
    public BigInteger Degree { get; }

    internal DeterminantCharacter(DeterminantCharacterFamily family, BigInteger q, MarkedSpectrum point,
        BigInteger[] weight, BigInteger scalar, int extension)
        : base(family, q, point, family.Index, extension, weight.Select(w => w.ToString(CultureInfo.InvariantCulture)))
    {
        TorusWeight = Array.AsReadOnly(weight);
        ScalarWeight = scalar;
        Extension = extension;
        Degree = Integer(family.Degree.Evaluate(q));
    }
}

/// <summary>One conjugacy class with its correcting scalar and central torus point.</summary>
public sealed class DeterminantClass : DeterminantRepresentative<DeterminantClassFamily>
{
    /// <summary>Correcting scalar ξ in turns. The special representative uses the inverse scalar.</summary>
    public Rational Scalar { get; }
    /// <summary>Central point in the original basis, in turns modulo one.</summary>
    public IReadOnlyList<Rational> Torus { get; }
    /// <summary>Centralizer order in the selected finite group.</summary>
    public BigInteger CentralizerOrder { get; }
    /// <summary>Number of group elements in this class.</summary>
    public BigInteger ClassSize { get; }

    internal DeterminantClass(DeterminantClassFamily family, DeterminantField field, MarkedSpectrum point,
        Rational scalar, Rational[] torus)
        : base(family, field.FieldSize, point, family.Obstruction, family.LabelPower, torus.Select(t => t.ToString()))
    {
        Scalar = scalar;
        Torus = Array.AsReadOnly(torus);
        CentralizerOrder = Integer(family.CentralizerOrder.Evaluate(FieldSize));
        ClassSize = field.GroupOrder / CentralizerOrder;
    }
}
