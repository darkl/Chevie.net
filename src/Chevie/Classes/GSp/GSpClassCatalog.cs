using System.Numerics;

namespace Chevie;

// SymplecticClassCatalog.ts (MIT, see PROVENANCE.md).
/// <summary>Lazy fixed-multiplier rational Jordan profiles for split GSp(2n, q) over odd fields.</summary>
/// <remarks>Counts are per one nonzero multiplier, rather than summed over q−1 multipliers.
/// The square root ρ is chosen once; changing its sign transports all plus/minus labels together.
/// Formal names declare supplied elements and do not recover finite-field coordinates.</remarks>
public sealed class GSpClassCatalog
{
    /// <summary>Even defining dimension, at least two.</summary>
    public int Dimension { get; }
    /// <summary>Square or nonsquare branch of the fixed multiplier.</summary>
    public MultiplierSquareClass MultiplierSquareClass { get; }
    /// <summary>One supplied nonzero base-field multiplier, common to every class.</summary>
    public GSpMultiplier Multiplier { get; }
    /// <summary>Identifier of the chosen root ρ with ρ² = μ; null for the constant root one.</summary>
    public string? SquareRootName { get; }
    /// <summary>Containing degree of ρ, one for square and two for nonsquare multipliers.</summary>
    public int SquareRootFieldDegree => MultiplierSquareClass == MultiplierSquareClass.Square ? 1 : 2;

    /// <summary>Creates a symbolic odd-characteristic catalog without selecting a field or loading class tables.</summary>
    /// <param name="dimension">Even vector dimension 2n.</param>
    /// <param name="multiplierSquareClass">Branch at the intended odd field size.</param>
    /// <param name="multiplier">Formal μ by default; constants ±1 are also supported.</param>
    /// <exception cref="ArgumentOutOfRangeException">The dimension or square class is invalid.</exception>
    /// <exception cref="ArgumentException">Multiplier one is declared nonsquare.</exception>
    public GSpClassCatalog(int dimension, MultiplierSquareClass multiplierSquareClass = MultiplierSquareClass.Square,
        GSpMultiplier? multiplier = null)
    {
        if (dimension < 2 || dimension % 2 != 0) throw new ArgumentOutOfRangeException(nameof(dimension));
        if (!Enum.IsDefined(multiplierSquareClass)) throw new ArgumentOutOfRangeException(nameof(multiplierSquareClass));
        Multiplier = multiplier ?? new("mu");
        if (Multiplier.Constant == 1 && multiplierSquareClass != MultiplierSquareClass.Square)
            throw new ArgumentException("Multiplier one is square.", nameof(multiplierSquareClass));
        Dimension = dimension;
        MultiplierSquareClass = multiplierSquareClass;
        if (Multiplier.Constant != 1)
        {
            var name = "rho";
            while (name == Multiplier.Name) name += "_root";
            SquareRootName = name;
        }
    }

    /// <summary>Reiterable native-order profiles, including types with zero small-field multiplicity.</summary>
    /// <remarks>Only visited prefixes are constructed. Centralizers and class sizes remain lazy.</remarks>
    public IEnumerable<GSpJordanClass> ClassTypes
    {
        get
        {
            foreach (var selection in GSpSelfDualProfiles.Enumerate(Dimension / 2, MultiplierSquareClass))
            foreach (var primary in PrimaryProfiles.Enumerate(Dimension / 2 - selection.Rank, signed: true,
                static (d, s, p) => new SpPrimary(d, s, p)))
                yield return new(this, primary, selection);
        }
    }

    /// <summary>Normalizes a supplied profile and its entire rational-label tuple.</summary>
    /// <param name="primary">One decorated block per distinct non-self-dual trace orbit.</param>
    /// <param name="selfDual">At most one block per allowed root, with rank on each eigenspace.</param>
    /// <exception cref="ArgumentException">The roots, labels or total rank do not fit this catalog.</exception>
    public GSpJordanClass ClassInfo(SpPrimary[] primary, params GSpSelfDualBlock[] selfDual)
    {
        ArgumentNullException.ThrowIfNull(primary);
        ArgumentNullException.ThrowIfNull(selfDual);
        foreach (var b in selfDual) ArgumentNullException.ThrowIfNull(b, nameof(selfDual));
        var selection = GSpSelfDualProfiles.Normalize(selfDual, Dimension / 2, MultiplierSquareClass);
        long rank = selection.Rank;
        foreach (var p in primary)
        {
            ArgumentNullException.ThrowIfNull(p, nameof(primary));
            rank = checked(rank + (long)p.Degree * p.Multiplicity);
        }
        if (rank != Dimension / 2) throw new ArgumentException("The primary spaces must fill the defining rank.");
        var sorted = primary.Order(Comparer<SpPrimary>.Create(SpPrimary.Compare)).ToArray();
        return new(this, sorted, selection);
    }

    /// <summary>Exact primitive trace-orbit pool in Q[q] for y = x + μ/x, excluding x² = μ.</summary>
    /// <param name="degree">Positive exact Frobenius degree of y.</param>
    /// <param name="sign">+1 if X² − yX + μ splits in the trace field, otherwise −1.</param>
    public LaurentPolynomial OrbitCount(int degree, int sign) => ReciprocalCounts.OrbitCount(degree, sign, MultiplierSquareClass);

    /// <summary>Lazily retains realizable profiles and exact multiplicities at an odd prime-power size.</summary>
    /// <remarks>Eigenvalues stay formal. The constant multiplier −1 also checks q modulo four.</remarks>
    /// <exception cref="ArgumentException">The field or constant multiplier conflicts with the branch.</exception>
    public IEnumerable<(GSpJordanClass Class, BigInteger ClassMultiplicity)> Specialize(BigInteger fieldSize)
    {
        ValidateField(fieldSize);
        return Visit();
        IEnumerable<(GSpJordanClass, BigInteger)> Visit()
        {
            foreach (var profile in ClassTypes)
            {
                var count = profile.Count(fieldSize);
                if (count > 0) yield return (profile, count);
            }
        }
    }

    /// <summary>Sums exact family multiplicities at one fixed multiplier.</summary>
    /// <remarks>This visits the catalog without requesting any class sizes or character values.</remarks>
    public BigInteger ClassCount(BigInteger fieldSize) =>
        Specialize(fieldSize).Aggregate(BigInteger.Zero, (sum, c) => sum + c.ClassMultiplicity);

    internal void ValidateField(BigInteger fieldSize)
    {
        ReciprocalFamilySelector.ValidateField(fieldSize);
        if (Multiplier.Constant == -1 && (fieldSize % 4 == 1) != (MultiplierSquareClass == MultiplierSquareClass.Square))
            throw new ArgumentException("The constant multiplier has a different square class at this field.", nameof(fieldSize));
    }
}
