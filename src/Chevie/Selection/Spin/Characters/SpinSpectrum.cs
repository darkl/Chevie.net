using System.Numerics;

namespace Chevie;

/// <summary>One ordered spectrum before resolving the free starts and listing individual members.</summary>
/// <remarks>Multiplicity on this chart counts all starts, including those that may fail the
/// selected central congruence. Use <see cref="SpinCharacterCatalog.Families"/> for exact
/// family counts after central descent.</remarks>
public sealed class SpinSpectrum
{
    private readonly SpinSpectrumShape shape;

    /// <summary>Field, quadratic space and target finite image.</summary>
    public SpinCharacterCatalog Catalog => shape.Catalog;
    /// <summary>Vector, faithful or paired source of the packet.</summary>
    public SpinCharacterKind Kind => shape.Kind;
    /// <summary>Action of the covering involution z.</summary>
    public int CoveringSign => Orbits.Catalog.CoveringSign;
    /// <summary>Independent proper frame ±1, when present.</summary>
    public int? Orientation { get; }
    /// <summary>First fixed symbol. At negative covering sign it is defined over the quadratic extension.</summary>
    public SpinFixedSymbol First => shape.First;
    /// <summary>Second fixed symbol, present precisely for positive covering sign.</summary>
    public SpinFixedSymbol? Second => shape.Second;
    /// <summary>True when the ordinary centralizer has a component choice.</summary>
    public bool Disconnected => shape.Disconnected;
    /// <summary>Four-set coordinates, primitive supplies and order constraints.</summary>
    public SpinOrbitFamily Orbits { get; }
    /// <summary>Partition on the pair satisfying y² = −μ.</summary>
    public IReadOnlyList<int> Exceptional => shape.Exceptional;
    /// <summary>Return sign on the exceptional pair.</summary>
    public int OppositeSign => shape.OppositeSign;
    /// <summary>Ordered GL/U factors in the Jordan degree product, with the exceptional slot first.</summary>
    public IReadOnlyList<SpCharacterFactor> Factors => shape.Factors;
    /// <summary>Ordinary exponent chart. A paired packet uses the four-set starts directly.</summary>
    public IReadOnlyList<SpinCharacterWeight> Weights => shape.Weights;
    /// <summary>Number of distinct ordered members at each admissible tuple.</summary>
    public int RowCount => shape.Members.Count;
    /// <summary>Native packet order, including the two spinor signs on each pair.</summary>
    public IReadOnlyList<SpinCharacterMark> Members => shape.Members;
    /// <summary>Paired block names k0, k1, … in orbit order, empty for ordinary restrictions.</summary>
    public IReadOnlyList<string> BlockCharacters => shape.BlockCharacters;
    /// <summary>Generic degree of one member.</summary>
    public LaurentPolynomial Degree => shape.Degree.Value;
    /// <summary>Character exponent at V₀ if the volumes are rational.</summary>
    public SpinVolumeCongruence? Volume { get; }
    /// <summary>Remaining central test on this catalog's target. Null when all tuples qualify.</summary>
    public SpinVolumeCongruence? Eligibility { get; }
    /// <summary>Native comparison mark for the unscaled diagonal pullback on an unequal nonsquare D return.</summary>
    public int? OrderedCocycle { get; }
    /// <summary>Diagonal orbits for the selected finite half-spin image, if determined without a
    /// cocycle. For other targets or unmarked unequal returns the result is null.</summary>
    public IReadOnlyList<IReadOnlyList<int>>? DiagonalOrbits =>
        Catalog.Center.VolumeIndex(Catalog.Image) is int rho ? SpinCharacterAction.Orbits(this, rho, null) : null;
    internal int Diagonal { get; }
    internal bool Allowed { get; }

    internal SpinSpectrum(SpinSpectrumShape shape, int? orientation)
    {
        (this.shape, Orientation, Orbits) = (shape, orientation, shape.Orbits);
        if (Catalog.Center.Volumes) Volume = SpinVolumeCongruence.Create(this);
        var descent = Descent(Catalog.Image);
        (Allowed, Eligibility) = (descent.Allowed, descent.Congruence);
        (OrderedCocycle, Diagonal) = SpinCharacterAction.Return(this);
    }

    private SpinSpectrum(SpinSpectrum source, SpinOrbitFamily refined)
    {
        (shape, Orientation, Orbits) = (source.shape, source.Orientation, refined);
        (Volume, Eligibility, Allowed) = (source.Volume, source.Eligibility, source.Allowed);
        (OrderedCocycle, Diagonal) = (source.OrderedCocycle, source.Diagonal);
    }

    /// <summary>Tests the central kernel of a finite image on this same space and field branch.</summary>
    public SpinDescent Descent(SpinImage image)
    {
        if (image == SpinImage.Spin) return new(true, null);
        if (image == SpinImage.Omega) return new(CoveringSign == 1, null);
        if (image == SpinImage.ProjectiveOmega) return new(CoveringSign == 1, Volume);
        var rho = Catalog.Center.VolumeIndex(image)!.Value;
        return new(true, Volume!.Shift((1 - CoveringSign) * rho));
    }

    internal bool IsOppositeFrame(SpinSpectrum other) =>
        ReferenceEquals(shape, other.shape) && Orientation == 1 && other.Orientation == -1;

    internal bool Accepts(IReadOnlyList<BigInteger> residues) =>
        Allowed && (Eligibility == null || Eligibility.Exponent(residues) == 0);

    internal IEnumerable<SpinSpectrum> Refine(SpinOrbitCatalog marked)
    {
        foreach (var family in marked.Families)
        {
            // The class of a separate start gives its exponent parity. A joined
            // return has even slope and makes no variable contribution here.
            if (Eligibility != null && !Accepts(family.Coordinates.Select(c =>
                !c.Pool.Exchanged && c.Pool.QuadraticSign == -1 ? BigInteger.One : BigInteger.Zero).ToArray())) continue;
            yield return new(this, family);
        }
    }

    /// <summary>Resolves all members at one validated tuple, rejecting a nontrivial action of the target kernel.</summary>
    /// <param name="fieldSize">Odd prime power on this branch with characteristic at most 2⁵³ − 1.</param>
    /// <param name="residues">Canonical free starts in coordinate order. Omit for the empty tuple.</param>
    /// <param name="diagonalCocycle">Optional comparison bit for an unequal nonsquare D return.
    /// Leave unset to retain an unmarked diagonal action.</param>
    public IReadOnlyList<SpinCharacterRow> Specialize(BigInteger fieldSize,
        IReadOnlyList<BigInteger>? residues = null, int? diagonalCocycle = null)
    {
        var starts = Orbits.Representative(fieldSize, residues ?? []);
        if (!Accepts(starts.Residues))
            throw new ArgumentException("The chosen tuple acts nontrivially on the central kernel.", nameof(residues));
        return new SpinCharacterPoint(this, starts, diagonalCocycle).Rows().ToList().AsReadOnly();
    }
}
