using System.Numerics;

namespace Chevie;

public static partial class OrdinaryCharacterSelector
{
    /// <summary>Selects ordinary families and exact marked values of the full isometry group O±(2n,q) at odd q.</summary>
    /// <param name="rank">SO Lie rank n, at least two.</param>
    /// <param name="wittSign">+1 for split or −1 for nonsplit.</param>
    /// <param name="qMod4">Required residue of q modulo four, 1 or 3.</param>
    public static OEvenCharacterCatalog OEven(int rank, int wittSign = 1, int qMod4 = 1)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(rank, 2);
        return new(checked(2 * rank), wittSign, qMod4);
    }
}

/// <summary>Lazy ordinary character and rational class families of O±(2n,q) in odd characteristic.</summary>
/// <remarks>The character stream follows the SO graph orbits. The class stream includes both
/// determinant components and retains the individual discriminants on the two odd fixed spaces.</remarks>
public sealed partial class OEvenCharacterCatalog
{
    private readonly OEvenClassCatalog classes;
    private readonly SOEvenCharacterCatalog orthogonal;
    private readonly FamilyStream<OEvenCharacterFamily> rows;
    private readonly string rowPrefix, columnPrefix;
    private readonly Lazy<LaurentPolynomial> total;
    internal IEnumerable<OEvenCharacterFamily> Families => rows.Replay();

    /// <summary>Dimension of the quadratic space, at least four.</summary>
    public int Dimension => classes.Dimension;
    /// <summary>SO Lie rank n.</summary>
    public int Rank => Dimension / 2;
    /// <summary>+1 for split or −1 for nonsplit.</summary>
    public int WittSign => classes.WittSign;
    /// <summary>Required odd residue of q modulo four.</summary>
    public int QMod4 => classes.QMod4;
    /// <summary>Order 2|SO±(2n,q)| of the full isometry group.</summary>
    public LaurentPolynomial GroupOrder => classes.GroupOrder;
    /// <summary>Sum of the multiplicity polynomials over all ordinary families, including both extension signs.</summary>
    public LaurentPolynomial CharacterCountFormula => total.Value;

    /// <summary>Opens the full isometry catalogs for one Witt form and odd residue.</summary>
    /// <param name="dimension">Even vector dimension 2n, at least four.</param>
    /// <param name="wittSign">+1 for split or −1 for nonsplit.</param>
    /// <param name="qMod4">Required residue 1 or 3.</param>
    public OEvenCharacterCatalog(int dimension, int wittSign = 1, int qMod4 = 1)
    {
        classes = new(dimension, wittSign, qMod4);
        orthogonal = OrdinaryCharacterSelector.SOEven(Rank, wittSign, qMod4).CharacterCatalog;
        var identity = FamilyIdentity.OddOrthogonal("O", dimension, wittSign, qMod4);
        rowPrefix = identity.Prefix("character");
        columnPrefix = identity.Prefix("class");
        rows = new(Enumerate(identity));
        total = new(() => rows.Replay().Aggregate(LaurentPolynomial.Zero, (sum, r) => sum + r.Multiplicity));
    }

    /// <summary>Reads character families in SO order with positive before negative for each extension pair.</summary>
    /// <param name="offset">Zero-based family offset or the preceding page's NextOffset.</param>
    /// <param name="limit">Positive page size.</param>
    public OrdinaryPage<OEvenCharacterFamily> Characters(int offset = 0, int limit = 32) =>
        rows.Page(offset, limit, static r => r);

    /// <summary>Resolves a character ID in this dimension, Witt form and field residue.</summary>
    /// <param name="id">Exact O character ID.</param>
    public OEvenCharacterFamily Character(string id) => rows.Lookup(id, rowPrefix, static r => r.Id);

    /// <summary>Reads marked isometry classes, proper component first.</summary>
    /// <param name="offset">Zero-based class family offset.</param>
    /// <param name="limit">Positive page size.</param>
    public OrdinaryPage<OEvenClassFamily> Classes(int offset = 0, int limit = 32) => classes.Classes(offset, limit);

    /// <summary>Resolves an isometry class ID with its original rational marks.</summary>
    /// <param name="id">Exact O class ID.</param>
    public OEvenClassFamily Class(string id) => classes.Class(id);

    /// <summary>Opens the corresponding class catalog with optional filters preserving the full IDs.</summary>
    /// <param name="determinantSign">+1 proper, −1 reversing, or null for both.</param>
    /// <param name="semisimpleOnly">Require identity unipotence on every primary space.</param>
    public OEvenClassCatalog ClassCatalog(int? determinantSign = null, bool semisimpleOnly = false) =>
        determinantSign == null && !semisimpleOnly ? classes : new(Dimension, WittSign, QMod4, determinantSign, semisimpleOnly);

    /// <summary>Checks whether a prime power lies on the selected odd residue branch.</summary>
    /// <param name="fieldSize">Arbitrary-precision field size. Invalid prime powers raise an exception.</param>
    public bool Admits(BigInteger fieldSize) => SelectorFields.AdmitsOddResidue(fieldSize, QMod4);

    /// <summary>Counts a character or class family, returning zero when an orbit supply is insufficient.</summary>
    /// <param name="id">Exact O character or class ID.</param>
    /// <param name="fieldSize">Arbitrary-precision odd prime power on this branch.</param>
    public BigInteger Multiplicity(string id, BigInteger fieldSize)
    {
        ArgumentNullException.ThrowIfNull(id);
        SelectorFields.OddResidue(fieldSize, QMod4);
        return id.StartsWith(columnPrefix, StringComparison.Ordinal)
            ? Class(id).Class.Count.Evaluate(fieldSize) : Count(Character(id), fieldSize);
    }

    /// <summary>Counts all irreducibles with their exact orbit capacities and Clifford choices.</summary>
    /// <param name="fieldSize">Arbitrary-precision odd prime power on this branch.</param>
    public BigInteger CharacterCount(BigInteger fieldSize)
    {
        SelectorFields.OddResidue(fieldSize, QMod4);
        return rows.Replay().Aggregate(BigInteger.Zero, (sum, row) => sum + Count(row, fieldSize));
    }

    /// <summary>Counts all rational isometry classes across both determinant components.</summary>
    /// <param name="fieldSize">Arbitrary-precision odd prime power on this branch.</param>
    public BigInteger ClassCount(BigInteger fieldSize) => classes.ClassCount(fieldSize);

    /// <summary>Checks the full signed periods and mutual disjointness of the free SO dual orbits.</summary>
    /// <param name="id">Exact O character ID.</param>
    /// <param name="fieldSize">Odd prime power on this branch with characteristic at most 2⁵³−1.</param>
    /// <param name="exponents">One integer per free dual orbit in input order.</param>
    public void ValidateParameters(string id, BigInteger fieldSize, IReadOnlyList<BigInteger> exponents) =>
        Validate(Character(id), fieldSize, exponents);

    /// <summary>Copies and validates a marked irreducible with its original exponents.</summary>
    /// <param name="id">Exact O character ID including the outer choice.</param>
    /// <param name="fieldSize">Odd prime power on this branch with characteristic at most 2⁵³−1.</param>
    /// <param name="exponents">One integer per free dual orbit in input order.</param>
    public OEvenCharacterRepresentative Representative(string id, BigInteger fieldSize, IReadOnlyList<BigInteger> exponents)
    {
        ArgumentNullException.ThrowIfNull(exponents);
        var row = Character(id);
        var copy = exponents.ToArray();
        Validate(row, fieldSize, copy);
        return new(row, fieldSize, copy);
    }

    /// <summary>Replays a marked character in a reopened catalog with the same scope.</summary>
    /// <param name="point">Character with its original SO labels, outer choice and exponent order.</param>
    public OEvenCharacterRepresentative Representative(OEvenCharacterRepresentative point)
    {
        ArgumentNullException.ThrowIfNull(point);
        return Representative(point.Character.Id, point.FieldSize, point.Exponents);
    }

    private void Validate(OEvenCharacterFamily row, BigInteger q, IReadOnlyList<BigInteger> exponents)
    {
        SelectorFields.OddResidue(q, QMod4);
        orthogonal.ValidateParameters(row.Orthogonal.Id, q, exponents);
    }

    private static BigInteger Count(OEvenCharacterFamily row, BigInteger q) => FamilyCount.Evaluate(q,
        row.Multiplicity, row.Capacities.Select(c => (c.Required, c.Available)));

    // Characters.ts and OuterExpression.ts (MIT, PROVENANCE.md). The SO
    // stream labels a two-element graph orbit by its two consecutive frames.
    // An SO constituent mark is fixed by this action, including either sign.
    private IEnumerable<OEvenCharacterFamily> Enumerate(FamilyIdentity identity)
    {
        using var source = orthogonal.Families.GetEnumerator();
        var index = 0;
        while (source.MoveNext())
        {
            var row = source.Current;
            if (row.Orientation == null)
            {
                yield return new(identity, index++, [row], OEvenExtension.Positive);
                yield return new(identity, index++, [row], OEvenExtension.Negative);
                continue;
            }
            if (!source.MoveNext() || !row.IsFramePairWith(source.Current))
                throw new ArithmeticException("An induced O character requires the ordered even and odd SO frames.");
            yield return new(identity, index++, [row, source.Current], OEvenExtension.Induced);
        }
    }
}
