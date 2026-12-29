using System.Numerics;

namespace Chevie;

public static partial class OrdinaryCharacterSelector
{
    /// <summary>Opens the finite projective isometry group O±(2n,q)/{±I} in odd characteristic.</summary>
    /// <param name="rank">Lie rank n, at least two.</param>
    /// <param name="wittSign">+1 for split or −1 for nonsplit.</param>
    /// <param name="qMod4">Required residue 1 or 3 of q modulo four.</param>
    /// <param name="maximumTerms">Positive budget for complete O expansions, independent of page size.</param>
    /// <remarks>This group contains <see cref="PSOImageEven"/> with index two and has
    /// index two in the rational similitude quotient <see cref="PGOEven"/>.</remarks>
    public static POImageCharacterSelector POImageEven(int rank, int wittSign = 1, int qMod4 = 1,
        int maximumTerms = 100_000) => new(rank, wittSign, qMod4, maximumTerms);
}

/// <summary>Ordinary characters and marked values of the finite image of even O over odd fields.</summary>
/// <remarks>Both determinant components occur. The only scalars in the covering group are ±I.</remarks>
public sealed partial class POImageCharacterSelector
{
    private readonly OEvenCharacterCatalog cover;
    private readonly int maximumTerms;
    private readonly FamilyStream<POImageCharacterFamily> rows;
    private readonly OrthogonalClassView<POImageClassFamily> columns;
    private readonly string rowPrefix;
    private readonly Lazy<LaurentPolynomial> order;

    /// <summary>Rank of the underlying SO group.</summary>
    public int Rank => cover.Rank;
    /// <summary>Dimension of the underlying quadratic space.</summary>
    public int Dimension => cover.Dimension;
    /// <summary>+1 for split or −1 for nonsplit.</summary>
    public int WittSign => cover.WittSign;
    /// <summary>Required odd residue modulo four.</summary>
    public int QMod4 => cover.QMod4;
    /// <summary>Order |O±(2n,q)|/2 of the finite image.</summary>
    public LaurentPolynomial GroupOrder => order.Value;

    internal POImageCharacterSelector(int rank, int wittSign, int qMod4, int maximumTerms)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(maximumTerms, 1);
        this.maximumTerms = maximumTerms;
        cover = OrdinaryCharacterSelector.OEven(rank, wittSign, qMod4);
        order = new(() => cover.GroupOrder * new Rational(1, 2));
        var identity = FamilyIdentity.OddOrthogonal("PO-image", Dimension, wittSign, qMod4);
        rowPrefix = identity.Prefix("character");
        rows = new(ProjectiveOrthogonalDescent.Enumerate(identity, cover.Families, qMod4,
            static r => r.Orthogonal, static r => r.Label).Select(x => new POImageCharacterFamily(x.Lift, x.Descent)));
        columns = new(identity, qMod4, new(POImageClassFamily.Enumerate(identity, cover.ClassCatalog())),
            static c => c.Id, static c => c.Count, includes: null);
    }

    /// <summary>Pages center-trivial O rows in native parity, symbol and extension order.</summary>
    /// <param name="offset">Zero-based offset or preceding NextOffset.</param><param name="limit">Positive page size.</param>
    public OrdinaryPage<POImageCharacterFamily> Characters(int offset = 0, int limit = 32) =>
        rows.Page(offset, limit, static r => r);
    /// <summary>Reopens a character family with its exact Clifford mark.</summary>
    /// <param name="id">Native PO-image character ID.</param>
    public POImageCharacterFamily Character(string id) => rows.Lookup(id, rowPrefix, static r => r.Id);
    /// <summary>Pages scalar orbits of the proper component followed by the reversing component.</summary>
    /// <param name="offset">Zero-based offset or preceding NextOffset.</param><param name="limit">Positive page size.</param>
    public OrdinaryPage<POImageClassFamily> Classes(int offset = 0, int limit = 32) => columns.Page(offset, limit);
    /// <summary>Reopens a class family with its canonical marked lift.</summary>
    /// <param name="id">Native PO-image class ID.</param>
    public POImageClassFamily Class(string id) => columns.Lookup(id);

    /// <summary>Tests the odd prime-power and residue conditions for counting.</summary>
    /// <param name="fieldSize">Arbitrary-precision field size.</param>
    public bool Admits(BigInteger fieldSize) => cover.Admits(fieldSize);
    /// <summary>Counts a selected family, returning zero for insufficient orbit supply.</summary>
    /// <param name="id">Native character or class ID.</param><param name="fieldSize">Compatible odd prime power.</param>
    public BigInteger Multiplicity(string id, BigInteger fieldSize)
    {
        ArgumentNullException.ThrowIfNull(id);
        SelectorFields.OddResidue(fieldSize, QMod4);
        return id.StartsWith(columns.Prefix, StringComparison.Ordinal)
            ? Class(id).Count.Evaluate(fieldSize) : Character(id).Descent.Count(fieldSize);
    }

    /// <summary>Counts irreducibles without enumerating the determinant starts.</summary>
    /// <param name="fieldSize">Compatible odd prime power of arbitrary precision.</param>
    public BigInteger CharacterCount(BigInteger fieldSize)
    {
        SelectorFields.OddResidue(fieldSize, QMod4);
        return rows.Replay().Aggregate(BigInteger.Zero, (sum, r) => sum + r.Descent.Count(fieldSize));
    }

    /// <summary>Counts all scalar orbits of rational O classes on both components.</summary>
    /// <param name="fieldSize">Compatible odd prime power of arbitrary precision.</param>
    public BigInteger ClassCount(BigInteger fieldSize) => columns.Count(fieldSize);

    /// <summary>Checks parity, signed Frobenius periods and mutual disjointness of the dual orbits.</summary>
    /// <param name="characterId">Native PO-image character ID.</param>
    /// <param name="fieldSize">Odd prime power on this branch with characteristic at most 2⁵³−1.</param>
    /// <param name="exponents">One free exponent per dual orbit in input order.</param>
    public void ValidateParameters(string characterId, BigInteger fieldSize, IReadOnlyList<BigInteger> exponents)
    {
        var row = Character(characterId);
        ReciprocalDescent.ValidateParity(row.QuadraticSigns, exponents, nameof(exponents));
        cover.ValidateParameters(row.Lift.Id, fieldSize, exponents);
    }
}
