using System.Collections.Concurrent;
using System.Numerics;

namespace Chevie;

/// <summary>Ordered Frobenius orbits of {y, −y, μ/y, −μ/y} for odd-field Spin and GSpin parameters.</summary>
/// <remarks>The rank budget covers the free orbits and the exceptional pair with y² = −μ.
/// Fixed factors with y² = μ, Witt forms, central lifts and character packets are chosen separately.
/// These are orbit profiles, before conjugacy or central descent.</remarks>
public sealed class SpinOrbitCatalog
{
    private readonly FamilyStream<SpinOrbitFamily> families;
    private readonly ConcurrentDictionary<SpinOrbitPool, LaurentPolynomial> supplies = new();
    private readonly string prefix;
    private readonly SpinField branch;

    /// <summary>Rank left after the two fixed factors have been removed.</summary>
    public int Rank { get; }
    /// <summary>Required field size modulo eight.</summary>
    public int QMod8 => branch.QMod8;
    /// <summary>True for vector eigenvalues with intrinsic quadratic marks.</summary>
    public bool IsVector { get; }
    /// <summary>True for vector profiles and for dual starts refined by a central descent test.</summary>
    public bool HasQuadraticMarks { get; }
    /// <summary>+1 for a square multiplier, −1 for a nonsquare multiplier on the dual side.</summary>
    public int CoveringSign { get; }
    /// <summary>Quadratic character of −1 on this field branch.</summary>
    public int MinusOneSign => branch.MinusOneSign;
    /// <summary>Quadratic character of 2 on this field branch.</summary>
    public int TwoSign => branch.TwoSign;

    private SpinOrbitCatalog(int rank, int qMod8, int coveringSign, bool vector, SpinOrbitFamily? source = null)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(rank);
        branch = new SpinField(qMod8);
        if (coveringSign is not (1 or -1)) throw new ArgumentOutOfRangeException(nameof(coveringSign));
        (Rank, CoveringSign, IsVector) = (rank, coveringSign, vector);
        HasQuadraticMarks = vector || source != null;
        var side = vector ? "vector" : "dual";
        prefix = source == null ? FormattableString.Invariant($"spin-orbits/v1/{rank}/{qMod8}/{side}/{coveringSign}/")
            : source.Id + "/quadratic/";
        var profiles = source == null ? SpinOrbitProfiles.Enumerate(this) : SpinOrbitProfiles.Refine(source, this);
        families = new(profiles.Select((p, i) =>
            new SpinOrbitFamily(this, prefix, i, p.OppositeSize, p.Coordinates)));
    }

    // A central quotient refines one square-multiplier profile at a time.
    // The nested orbit IDs remain scoped to that source decoration.
    internal static SpinOrbitCatalog Refine(SpinOrbitFamily source) =>
        new(source.Catalog.Rank, source.Catalog.QMod8, 1, false, source);

    /// <summary>Opens dual profiles after normalization by norm twists.</summary>
    /// <param name="rank">Nonnegative remaining rank, including the exceptional pair.</param>
    /// <param name="qMod8">1, 3, 5 or 7.</param>
    /// <param name="coveringSign">+1 gives multiplier turn zero, −1 gives 1/(q−1).</param>
    public static SpinOrbitCatalog Dual(int rank, int qMod8, int coveringSign = 1) =>
        new(rank, qMod8, coveringSign, false);

    /// <summary>Opens quadratically marked vector profiles with multiplier one.</summary>
    /// <param name="rank">Nonnegative remaining rank, including the exceptional pair.</param>
    /// <param name="qMod8">1, 3, 5 or 7.</param>
    public static SpinOrbitCatalog Vector(int rank, int qMod8) => new(rank, qMod8, 1, true);

    /// <summary>Lazy replay in profile order, including families empty at particular fields.</summary>
    public IEnumerable<SpinOrbitFamily> Families => families.Replay();

    /// <summary>Reads a page from a zero-based offset with a positive limit.</summary>
    public OrdinaryPage<SpinOrbitFamily> Page(int offset = 0, int limit = 32) =>
        families.Page(offset, limit, static f => f);

    /// <summary>Resolves an orbit ID in the same rank, residue, side and covering sign.</summary>
    public SpinOrbitFamily Family(string id) => families.Lookup(id, prefix, static f => f.Id);

    /// <summary>Counts primitive four-element orbits for a return type independently of the rank budget.</summary>
    /// <param name="degree">Positive Frobenius period of the four-element set.</param>
    /// <param name="sign">+1 for direct return, −1 for multiplier reciprocal return.</param>
    /// <param name="exchanged">Whether the return is negated.</param>
    /// <param name="quadraticSign">Supply an admissible sign only when HasQuadraticMarks is true.
    /// Use +1 when negation changes the square class of a separate return.</param>
    public LaurentPolynomial Available(int degree, int sign, bool exchanged, int? quadraticSign = null)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(degree, 1);
        if (sign is not (1 or -1)) throw new ArgumentOutOfRangeException(nameof(sign));
        var pool = new SpinOrbitPool(degree, sign, exchanged, quadraticSign);
        if (!HasQuadraticMarks && quadraticSign.HasValue)
            throw new ArgumentException("This orbit catalog has no quadratic refinement.", nameof(quadraticSign));
        if (HasQuadraticMarks)
        {
            if (quadraticSign is not (1 or -1))
                throw new ArgumentOutOfRangeException(nameof(quadraticSign), "Supply a quadratic mark of +1 or −1.");
            if (pool.RequiredSign(MinusOneSign) is int required && quadraticSign != required)
                throw new ArgumentException("The return type forces the opposite quadratic sign.", nameof(quadraticSign));
        }
        return Supply(pool);
    }

    internal LaurentPolynomial Supply(SpinOrbitPool pool) =>
        supplies.GetOrAdd(pool, static (p, c) => SpinOrbitCounts.Available(p, c), this);

    internal void CheckField(BigInteger fieldSize, bool native) => branch.Check(fieldSize, native);
}
