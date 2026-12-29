using System.Numerics;

namespace Chevie;

/// <summary>Discrete row label within a normalized Spin spectrum.</summary>
public sealed class SpinCharacterMark
{
    /// <summary>Zero-based position in native row order.</summary>
    public int Index { get; }
    /// <summary>Evaluator member, zero for a vector row with its component already selected.</summary>
    public int Member { get; }
    /// <summary>Ordered pair number in a split packet, otherwise null.</summary>
    public int? Pair { get; }
    /// <summary>+1 on the first member of a pair and −1 on the second, otherwise null.</summary>
    public int? Spinor { get; }
    /// <summary>Component choice ±1 on an ordinary disconnected restriction, otherwise null.</summary>
    public int? Constituent { get; }

    internal SpinCharacterMark(SpinCharacterKind kind, bool disconnected, int index)
    {
        Index = index;
        Member = kind == SpinCharacterKind.Vector ? 0 : index;
        var sign = 1 - 2 * (index % 2);
        if (kind == SpinCharacterKind.Paired) (Pair, Spinor) = (index / 2, sign);
        else if (disconnected) Constituent = sign;
    }
}

/// <summary>One irreducible character at a marked finite-field point, with its central character.</summary>
public sealed class SpinCharacterRow
{
    private readonly SpinCharacterPoint point;

    /// <summary>Selected source, including the resolved proper frame.</summary>
    public SpinSpectrum Source => point.Source;
    /// <summary>Canonical starts including the normalized multiplier and marked turns.</summary>
    public SpinOrbitRepresentative Starts => point.Starts;
    /// <summary>Zero-based position in the spectrum, including any disconnected choice.</summary>
    public int Index { get; }
    /// <summary>Packet member. Vector rows already select their component and use member zero.</summary>
    public int Member => Mark.Member;
    /// <summary>Resolved constituent or paired spinor mark.</summary>
    public SpinCharacterMark Mark => Source.Members[Index];
    /// <summary>Positive integral degree of this single row.</summary>
    public BigInteger Degree => point.Degree;
    /// <summary>Ordinary cyclic exponents on vector rows, empty on the other charts.</summary>
    public IReadOnlyList<BigInteger> Exponents => point.Exponents;
    /// <summary>Exact factor turns on faithful rows or four-set turns on paired rows. Empty on vector rows.</summary>
    public IReadOnlyList<Rational> Phases => point.Phases;
    /// <summary>Scalar action of z.</summary>
    public int CoveringSign => Source.CoveringSign;
    /// <summary>Scalar actions of V₀ and V₁ in that order, empty when the volumes are not rational.</summary>
    public IReadOnlyList<Cyclotomic> Volumes => point.Volumes;
    /// <summary>True when the character kills the full rational center.</summary>
    public bool ProjectiveOmega => CoveringSign == 1 && (Volumes.Count == 0 || Volumes[0] == Cyclotomic.One);
    /// <summary>Eligible finite half-spin images in lattice order, including any marked diagonal orbits.</summary>
    public IReadOnlyList<HalfSpinCharacterKernel> HalfSpin => point.HalfSpin;
    /// <summary>Pullbacks for V₀ and V₁ on a marked unequal return, otherwise null.</summary>
    public IReadOnlyList<IReadOnlyList<int>>? VolumeActions => point.Actions;

    internal SpinCharacterRow(SpinCharacterPoint point, int index) => (this.point, Index) = (point, index);
}

// Specialize once per tuple. Different packet members share the same central character.
internal sealed class SpinCharacterPoint
{
    private static readonly Cyclotomic[] Roots = [Cyclotomic.One, Cyclotomic.RootOfUnity(4),
        -Cyclotomic.One, -Cyclotomic.RootOfUnity(4)];
    internal SpinSpectrum Source { get; }
    internal SpinOrbitRepresentative Starts { get; }
    internal BigInteger Degree { get; }
    internal IReadOnlyList<BigInteger> Exponents { get; } = [];
    internal IReadOnlyList<Rational> Phases { get; } = [];
    internal IReadOnlyList<Cyclotomic> Volumes { get; } = [];
    internal IReadOnlyList<HalfSpinCharacterKernel> HalfSpin { get; } = [];
    internal IReadOnlyList<IReadOnlyList<int>>? Actions { get; }

    internal SpinCharacterPoint(SpinSpectrum s, SpinOrbitRepresentative starts, int? cocycle)
    {
        (Source, Starts) = (s, starts);
        Actions = SpinCharacterAction.Permutations(s, cocycle);
        Degree = JordanDegree.Evaluate(s.Degree, starts.FieldSize);
        if (s.Volume != null)
        {
            var exponent = s.Volume.Exponent(starts.Residues);
            Volumes = Array.AsReadOnly(new[] { Roots[exponent], Roots[(exponent + 1 - s.CoveringSign) & 3] });
            if (s.Catalog.Center.HalfSpin) HalfSpin = Kernels().ToList().AsReadOnly();
        }

        if (s.Kind == SpinCharacterKind.Paired) Phases = starts.Phases;
        else if (s.Kind == SpinCharacterKind.Vector)
            Exponents = Array.AsReadOnly(s.Weights.Select(Exponent).ToArray());
        else
            Phases = Array.AsReadOnly(s.Factors.Zip(s.Weights, (factor, w) =>
                SpinOrbitStarts.Phase(Exponent(w), factor.Modulus.Evaluate(starts.FieldSize).Numerator,
                    starts.Multiplier, factor.Sign, false)).ToArray());
    }

    private BigInteger Exponent(SpinCharacterWeight weight)
    {
        var value = weight.Offset.Evaluate(Starts.FieldSize);
        if (weight.Coordinate is int i) value += weight.Slope.Evaluate(Starts.FieldSize) * Starts.Residues[i];
        if (!value.IsInteger) throw new ArithmeticException("Expected an integral cyclic exponent.");
        return value.Numerator;
    }

    private IEnumerable<HalfSpinCharacterKernel> Kernels()
    {
        var center = Source.Catalog.Center;
        foreach (var image in new[] { SpinImage.HalfSpinImage0, SpinImage.HalfSpinImage1 })
        {
            var rho = center.VolumeIndex(image)!.Value;
            if (Volumes[rho] == Cyclotomic.One)
                yield return new(center.Quotient(image)!.Value, rho, SpinCharacterAction.Orbits(Source, rho, Actions));
        }
    }

    internal IEnumerable<SpinCharacterRow> Rows()
    {
        for (var index = 0; index < Source.RowCount; index++) yield return new(this, index);
    }
}
