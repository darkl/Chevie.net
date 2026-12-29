using System.Numerics;

namespace Chevie;

public static partial class OrdinaryCharacterSelector
{
    /// <summary>Opens the finite image SO±(2n,q)/{±I} in odd characteristic.</summary>
    /// <param name="rank">Lie rank n, at least two.</param>
    /// <param name="wittSign">+1 for split or −1 for nonsplit.</param>
    /// <param name="qMod4">Required residue 1 or 3 of q modulo four.</param>
    /// <param name="maximumTerms">Positive budget for each complete SO expansion, independent of page size.</param>
    /// <remarks>This group has index two in the rational adjoint group returned by <see cref="PSOEven"/>.</remarks>
    public static PSOImageCharacterSelector PSOImageEven(int rank, int wittSign = 1, int qMod4 = 1,
        int maximumTerms = 100_000) => new(rank, wittSign, qMod4, maximumTerms);
}

/// <summary>Ordinary families and marked SO traces on the finite image of proper even SO at odd q.</summary>
/// <remarks>The two SO lifts differ by −I. Selection retains the individual SO constituents
/// and only identifies classes related by scalar negation.</remarks>
public sealed partial class PSOImageCharacterSelector
{
    private readonly SOEvenCharacterSelector cover;
    private readonly FamilyStream<PSOImageCharacterFamily> rows;
    private readonly FamilyStream<PSOImageClassFamily> columns;
    private readonly string rowPrefix, columnPrefix;
    private readonly Lazy<LaurentPolynomial> order;

    /// <summary>Lie rank of the underlying SO group.</summary>
    public int Rank => cover.Rank;
    /// <summary>Even dimension of the quadratic space.</summary>
    public int Dimension => cover.Dimension;
    /// <summary>+1 for split or −1 for nonsplit.</summary>
    public int WittSign => cover.WittSign;
    /// <summary>Required odd residue of q modulo four.</summary>
    public int QMod4 => cover.QMod4;
    /// <summary>Order |SO±(2n,q)|/2 of the finite image.</summary>
    public LaurentPolynomial GroupOrder => order.Value;

    internal PSOImageCharacterSelector(int rank, int wittSign, int qMod4, int maximumTerms)
    {
        cover = new(rank, wittSign, qMod4, maximumTerms);
        order = new(() => cover.GroupOrder * new Rational(1, 2));
        var identity = FamilyIdentity.OddOrthogonal("PSO-image", Dimension, wittSign, qMod4);
        rowPrefix = identity.Prefix("character");
        columnPrefix = identity.Prefix("class");
        rows = new(ProjectiveOrthogonalDescent.Enumerate(identity, cover.CharacterCatalog.Families, qMod4,
            static r => r, static r => r.Label).Select(x => new PSOImageCharacterFamily(x.Lift, x.Descent)));
        columns = new(PSOImageClassFamily.Enumerate(identity, cover.ClassFamilies, qMod4));
    }

    /// <summary>Pages the center-trivial SO families in native parity and symbol order.</summary>
    /// <param name="offset">Zero-based offset or preceding NextOffset.</param><param name="limit">Positive page size.</param>
    public OrdinaryPage<PSOImageCharacterFamily> Characters(int offset = 0, int limit = 32) =>
        rows.Page(offset, limit, static r => r);
    /// <summary>Replays a finite-image character ID in this dimension, Witt form and residue.</summary>
    /// <param name="id">ID returned by Characters.</param>
    public PSOImageCharacterFamily Character(string id) => rows.Lookup(id, rowPrefix, static r => r.Id);
    /// <summary>Pages rational classes by canonical SO lift and full scalar order.</summary>
    /// <param name="offset">Zero-based offset or preceding NextOffset.</param><param name="limit">Positive page size.</param>
    public OrdinaryPage<PSOImageClassFamily> Classes(int offset = 0, int limit = 32) =>
        columns.Page(offset, limit, static c => c);
    /// <summary>Replays a finite-image class ID in this dimension, Witt form and residue.</summary>
    /// <param name="id">ID returned by Classes.</param>
    public PSOImageClassFamily Class(string id) => columns.Lookup(id, columnPrefix, static c => c.Id);

    /// <summary>Tests the odd prime-power and residue conditions for counting.</summary>
    /// <param name="fieldSize">Arbitrary-precision field size.</param>
    public bool Admits(BigInteger fieldSize) => cover.Admits(fieldSize);
    /// <summary>Counts a marked family, returning zero when the orbit supply is insufficient.</summary>
    /// <param name="id">Finite-image character or class ID.</param><param name="fieldSize">Compatible odd prime power.</param>
    public BigInteger Multiplicity(string id, BigInteger fieldSize)
    {
        ArgumentNullException.ThrowIfNull(id);
        SelectorFields.OddResidue(fieldSize, QMod4);
        return id.StartsWith(columnPrefix, StringComparison.Ordinal)
            ? Class(id).Count(fieldSize) : Character(id).Descent.Count(fieldSize);
    }

    /// <summary>Counts all irreducibles of the finite image without enumerating determinant starts.</summary>
    /// <param name="fieldSize">Compatible odd prime power of arbitrary precision.</param>
    public BigInteger CharacterCount(BigInteger fieldSize)
    {
        SelectorFields.OddResidue(fieldSize, QMod4);
        return rows.Replay().Aggregate(BigInteger.Zero, (sum, row) => sum + row.Descent.Count(fieldSize));
    }

    /// <summary>Counts all classes of the finite image without enumerating roots.</summary>
    /// <param name="fieldSize">Compatible odd prime power of arbitrary precision.</param>
    public BigInteger ClassCount(BigInteger fieldSize)
    {
        SelectorFields.OddResidue(fieldSize, QMod4);
        return columns.Replay().Aggregate(BigInteger.Zero, (sum, column) => sum + column.Count(fieldSize));
    }

    /// <summary>Checks the parity marks and full, disjoint signed orbits of the free dual starts.</summary>
    /// <param name="characterId">Finite-image character ID.</param>
    /// <param name="fieldSize">Compatible odd prime power with characteristic at most 2⁵³−1.</param>
    /// <param name="exponents">Free SO exponents in character input order.</param>
    public void ValidateParameters(string characterId, BigInteger fieldSize, IReadOnlyList<BigInteger> exponents)
    {
        SelectorFields.OddResidue(fieldSize, QMod4);
        var row = Character(characterId);
        ReciprocalDescent.ValidateParity(row.QuadraticSigns, exponents, nameof(exponents));
        cover.CharacterCatalog.ValidateParameters(row.Lift.Id, fieldSize, exponents);
    }
}
