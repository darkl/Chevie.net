namespace Chevie;

/// <summary>Elements of the rational Spin center in the ordered vector frame.</summary>
public enum SpinCentralElement
{
    /// <summary>The identity.</summary>
    Identity,
    /// <summary>The covering involution z.</summary>
    Z,
    /// <summary>The first volume, with square zⁿ in dimension 2n.</summary>
    V0,
    /// <summary>The second volume zV₀.</summary>
    V1
}

/// <summary>Finite images of rational Spin. Half-spin indices refer to the weight lattice.</summary>
public enum SpinImage
{
    /// <summary>The rational Spin group itself.</summary>
    Spin,
    /// <summary>The spinor kernel in SO.</summary>
    Omega,
    /// <summary>The quotient by the full rational Spin center.</summary>
    ProjectiveOmega,
    /// <summary>Image in the half-spin quotient for lattice index zero.</summary>
    HalfSpinImage0,
    /// <summary>Image in the half-spin quotient for lattice index one.</summary>
    HalfSpinImage1
}

/// <summary>Independent volume and kernel bits at a half-spin position.</summary>
public readonly record struct HalfSpinObstruction
{
    /// <summary>One for the coset outside the rational Spin image.</summary>
    public int Volume { get; }
    /// <summary>Kernel bit at the selected position, independent of the reference frame.</summary>
    public int Kernel { get; }

    /// <summary>Records the two obstruction bits in volume, kernel order.</summary>
    public HalfSpinObstruction(int volume, int kernel)
    {
        if (volume is not (0 or 1)) throw new ArgumentOutOfRangeException(nameof(volume));
        if (kernel is not (0 or 1)) throw new ArgumentOutOfRangeException(nameof(kernel));
        (Volume, Kernel) = (volume, kernel);
    }
}

/// <summary>Transporter and lift signs relative to the reference or opposite SO frame.</summary>
public readonly record struct SpinFusionMarks
{
    /// <summary>Zero over g, one over −g, even when the two projections are conjugate.</summary>
    public int Side { get; }
    /// <summary>Spinor norm of the transporter.</summary>
    public int Spinor => Signs.Spinor;
    /// <summary>Covering sign relative to the chosen frame.</summary>
    public int Lift => Signs.Lift;
    /// <summary>Optional half-spin position data carried unchanged by central translation.</summary>
    public HalfSpinObstruction? Obstruction { get; }
    internal SpinClassMarks Signs { get; }

    /// <summary>Specifies a binary side, two signs ±1 and optional half-spin obstruction bits.</summary>
    public SpinFusionMarks(int side, int spinor, int lift, HalfSpinObstruction? obstruction = null)
    {
        if (side is not (0 or 1)) throw new ArgumentOutOfRangeException(nameof(side));
        (Side, Signs, Obstruction) = (side, new SpinClassMarks(spinor, lift), obstruction);
    }
}

// SpinCentre.ts (MIT, PROVENANCE.md). Pairing h+ρe₁ with h+ηe₁ gives
// ρ = η + dimension/4 modulo two. Enumerate translations in kernel order.
internal sealed class SpinCenter(int dimension, bool volumes)
{
    private static readonly IReadOnlyList<SpinCentralElement> Identity =
        Array.AsReadOnly(new[] { SpinCentralElement.Identity });
    private static readonly IReadOnlyList<SpinCentralElement> Vector =
        Array.AsReadOnly(new[] { SpinCentralElement.Identity, SpinCentralElement.Z });
    private static readonly IReadOnlyList<SpinCentralElement> Full =
        Array.AsReadOnly(new[] { SpinCentralElement.Identity, SpinCentralElement.Z, SpinCentralElement.V0, SpinCentralElement.V1 });

    internal static bool HasVolumes(int dimension, int determinantSign) => dimension % 2 == 0 && determinantSign == 1;
    internal bool Volumes => volumes;
    internal bool HalfSpin => volumes && dimension >= 8 && dimension % 4 == 0;
    internal int ReturnSign => dimension % 4 == 0 ? 1 : -1;

    internal int? Quotient(SpinImage image) => image switch
    {
        SpinImage.Spin or SpinImage.Omega or SpinImage.ProjectiveOmega => null,
        SpinImage.HalfSpinImage0 or SpinImage.HalfSpinImage1 when !HalfSpin =>
            throw new ArgumentException("A half-spin image needs split dimension divisible by four, at least eight.", nameof(image)),
        SpinImage.HalfSpinImage0 => 0,
        SpinImage.HalfSpinImage1 => 1,
        _ => throw new ArgumentOutOfRangeException(nameof(image))
    };

    internal int? VolumeIndex(SpinImage image) => (Quotient(image) + dimension / 4) % 2;

    internal IReadOnlyList<SpinCentralElement> Kernel(SpinImage image) => image switch
    {
        SpinImage.Spin => Identity,
        SpinImage.Omega => Vector,
        SpinImage.ProjectiveOmega => Volumes ? Full : Vector,
        _ => Array.AsReadOnly(new[] { SpinCentralElement.Identity,
            VolumeIndex(image) == 0 ? SpinCentralElement.V0 : SpinCentralElement.V1 })
    };

    internal void Validate(SpinFusionMarks marks)
    {
        if (marks.Spinor == 0 || marks.Lift == 0)
            throw new ArgumentOutOfRangeException(nameof(marks), "Both marks must be +1 or −1.");
        if (!volumes && marks.Side != 0)
            throw new ArgumentException("An opposite frame requires a rational volume.", nameof(marks));
        if (!HalfSpin && marks.Obstruction.HasValue)
            throw new ArgumentException("Obstruction bits require a half-spin quotient.", nameof(marks));
    }
}
