using System.Numerics;

namespace Chevie;

public static partial class OrdinaryCharacterSelector
{
    /// <summary>Opens full rational PGO±(2n,q) ordinary catalogs and marked values in odd characteristic.</summary>
    /// <param name="rank">SO Lie rank n, at least two.</param><param name="wittSign">+1 split or −1 nonsplit.</param>
    /// <param name="qMod4">Required odd residue one or three.</param>
    /// <remarks>The quotient is GO(q)/F_q^×. The image of O(q) has index two.</remarks>
    public static PGOCharacterCatalog PGOEven(int rank, int wittSign = 1, int qMod4 = 1)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(rank, 2);
        return new(checked(2 * rank), wittSign, qMod4);
    }
}

/// <summary>Lazy ordinary families and exact selected values for full rational PGO±(2n,q) at odd q.</summary>
public sealed partial class PGOCharacterCatalog
{
    private readonly GOCharacterCatalog cover;
    private readonly FamilyStream<PGOCharacterFamily> rows;
    private readonly PGOClassCatalog classes;
    private readonly string rowPrefix;
    /// <summary>Even dimension of the underlying GO vector frame.</summary>
    public int Dimension => cover.Dimension;
    /// <summary>SO Lie rank n.</summary>
    public int Rank => cover.Rank;
    /// <summary>+1 split or −1 nonsplit.</summary>
    public int WittSign => cover.WittSign;
    /// <summary>Required residue one or three modulo four.</summary>
    public int QMod4 => cover.QMod4;
    /// <summary>Order 2|SO±(2n,q)|, including both determinant components.</summary>
    public LaurentPolynomial GroupOrder => classes.GroupOrder;

    /// <summary>Opens the quotient catalogs without constructing any value table.</summary>
    /// <param name="dimension">Even dimension at least four.</param><param name="wittSign">+1 split or −1 nonsplit.</param>
    /// <param name="qMod4">Required odd residue one or three.</param>
    public PGOCharacterCatalog(int dimension, int wittSign = 1, int qMod4 = 1)
    {
        cover = new(dimension, wittSign, qMod4);
        classes = new(cover.ClassSource);
        var identity = FamilyIdentity.OddOrthogonal("PGO", dimension, wittSign, qMod4);
        rowPrefix = identity.Prefix("character");
        rows = new(PGOCharacterFamily.Enumerate(cover, identity));
    }

    /// <summary>Pages center-trivial character families in parity, fixed-symbol and Clifford order.</summary>
    /// <param name="offset">Zero-based native offset or previous NextOffset.</param><param name="limit">Positive page size.</param>
    public OrdinaryPage<PGOCharacterFamily> Characters(int offset = 0, int limit = 32) => rows.Page(offset, limit, static r => r);
    /// <summary>Replays one exact PGO character ID within this form and residue.</summary>
    /// <param name="id">ID returned by Characters.</param>
    public PGOCharacterFamily Character(string id) => rows.Lookup(id, rowPrefix, static r => r.Id);
    /// <summary>Pages all marked projective classes in native GO lift order.</summary>
    /// <param name="offset">Zero-based native offset or previous NextOffset.</param><param name="limit">Positive page size.</param>
    public OrdinaryPage<PGOClassFamily> Classes(int offset = 0, int limit = 32) => classes.Classes(offset, limit);
    /// <summary>Replays one exact PGO class ID in this dimension, form and residue.</summary>
    /// <param name="id">ID returned by Classes.</param>
    public PGOClassFamily Class(string id) => classes.Class(id);
    /// <summary>Opens a filtered view of the same canonical class stream, preserving IDs.</summary>
    /// <param name="multiplierSquareClass">Optional square or nonsquare branch.</param>
    /// <param name="determinantSign">Optional relative determinant +1 or −1.</param>
    /// <param name="semisimpleOnly">Require identity unipotent factors.</param>
    public PGOClassCatalog ClassCatalog(MultiplierSquareClass? multiplierSquareClass = null, int? determinantSign = null,
        bool semisimpleOnly = false) => classes.Filter(multiplierSquareClass, determinantSign, semisimpleOnly);
    /// <summary>Tests odd prime-power size and residue independently of marked-characteristic limits.</summary>
    /// <param name="fieldSize">Arbitrary-precision field size.</param>
    public bool Admits(BigInteger fieldSize) => cover.Admits(fieldSize);
    /// <summary>Counts a selected family using its exact orbit capacities and quotient multiplicity.</summary>
    /// <param name="id">Native character or class ID.</param><param name="fieldSize">Compatible odd prime power.</param>
    public BigInteger Multiplicity(string id, BigInteger fieldSize)
    {
        ArgumentNullException.ThrowIfNull(id);
        SelectorFields.OddResidue(fieldSize, QMod4);
        return id.StartsWith(classes.Prefix, StringComparison.Ordinal) ?
            Class(id).Class.Count(fieldSize) : Count(Character(id), fieldSize);
    }

    /// <summary>Counts all irreducible characters without enumerating determinant starts.</summary>
    /// <param name="fieldSize">Compatible odd prime power of arbitrary precision.</param>
    public BigInteger CharacterCount(BigInteger fieldSize)
    {
        SelectorFields.OddResidue(fieldSize, QMod4);
        return rows.Replay().Aggregate(BigInteger.Zero, (sum, row) => sum + Count(row, fieldSize));
    }
    /// <summary>Counts rational classes in both multiplier and determinant components.</summary>
    /// <param name="fieldSize">Compatible odd prime power of arbitrary precision.</param>
    public BigInteger ClassCount(BigInteger fieldSize) => classes.ClassCount(fieldSize);

    private static BigInteger Count(PGOCharacterFamily r, BigInteger q) =>
        FamilyCount.Evaluate(q, r.Multiplicity, r.Capacities.Select(c => (c.Required, c.Available)));

    /// <summary>Validates all determinant starts and returns the unreduced dependent omega of the selected lift.</summary>
    /// <param name="characterId">Native parity-marked character ID.</param>
    /// <param name="fieldSize">Compatible odd prime power with characteristic at most 2⁵³−1.</param>
    /// <param name="exponents">Free determinant starts in character input order, without omega.</param>
    public BigInteger MultiplierExponent(string characterId, BigInteger fieldSize, IReadOnlyList<BigInteger> exponents)
    {
        SelectorFields.OddResidue(fieldSize, QMod4);
        var row = Character(characterId);
        var (digits, omega) = row.LiftDigits(fieldSize, exponents);
        cover.ValidateParameters(row.Lift.Id, fieldSize, [.. digits, omega]);
        return omega;
    }
}
