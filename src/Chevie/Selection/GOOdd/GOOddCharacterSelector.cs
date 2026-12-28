using System.Numerics;

namespace Chevie;

public static partial class OrdinaryCharacterSelector
{
    /// <summary>Opens odd-dimensional GO ordinary catalogs and scalar-marked values at odd q.</summary>
    /// <param name="rank">Positive SO rank n, in vector dimension 2n+1.</param><param name="qMod4">Odd residue one or three.</param>
    public static GOOddCharacterSelector GOOdd(int rank, int qMod4 = 1) => new(rank, qMod4, OddOrthogonalSimilitudeKind.General);
    /// <summary>Opens odd-dimensional GSO ordinary catalogs and scalar-marked values at odd q.</summary>
    /// <param name="rank">Positive SO rank n, in vector dimension 2n+1.</param><param name="qMod4">Odd residue one or three.</param>
    public static GOOddCharacterSelector GSOOdd(int rank, int qMod4 = 1) => new(rank, qMod4, OddOrthogonalSimilitudeKind.Special);
}

/// <summary>Lazy native GO/GSO ordinary families in the certified odd-dimensional scalar chart.</summary>
/// <remarks>Each row is an SO irreducible times an independent character of c in g=c h.
/// Rational SO component labels and both nonuniform dual factors remain unchanged.</remarks>
public sealed partial class GOOddCharacterSelector
{
    private readonly FamilyStream<GOOddCharacterFamily> rows;
    private readonly FamilyStream<GOOddClassFamily> columns;
    private readonly string rowPrefix, columnPrefix;
    /// <summary>General GO or special GSO naming convention.</summary>
    public OddOrthogonalSimilitudeKind Kind { get; }
    /// <summary>Native scalar class catalog.</summary>
    public GOOddClassCatalog ClassCatalog { get; }
    /// <summary>SO Lie rank n.</summary>
    public int Rank => ClassCatalog.Rank;
    /// <summary>Odd vector dimension 2n+1.</summary>
    public int Dimension => ClassCatalog.Dimension;
    /// <summary>Required odd field residue modulo four.</summary>
    public int QMod4 => ClassCatalog.QMod4;
    /// <summary>Order (q−1)|SO(2n+1,q)|.</summary>
    public LaurentPolynomial GroupOrder => ClassCatalog.GroupOrder;
    internal GOOddCharacterSelector(int rank, int residue, OddOrthogonalSimilitudeKind kind)
    {
        var so = new ReciprocalFamilySelector(rank, symplectic: false);
        ClassCatalog = new(so, residue); Kind = kind;
        var name = kind == OddOrthogonalSimilitudeKind.General ? "GO" : "GSO";
        var identity = new FamilyIdentity(new Dictionary<string, object>
        {
            ["kind"] = "orthogonal",
            ["group"] = name,
            ["dimension"] = Dimension,
            ["form"] = "split",
            ["characteristic"] = 0,
            ["qMod4"] = residue
        }, name);
        rowPrefix = identity.Prefix("character"); columnPrefix = identity.Prefix("class");
        rows = new(so.Families.Select((r, i) => new GOOddCharacterFamily(identity, i, rank, r)));
        columns = new(so.ClassFamilies.Select((c, i) => new GOOddClassFamily(identity, i, c)));
    }
    /// <summary>Pages ordinary families without localizing values.</summary><param name="offset">Nonnegative family offset.</param><param name="limit">Positive page size.</param>
    public OrdinaryPage<GOOddCharacterFamily> Characters(int offset = 0, int limit = 32) => rows.Page(offset, limit, static r => r);
    /// <summary>Pages scalar-marked rational class families.</summary><param name="offset">Nonnegative family offset.</param><param name="limit">Positive page size.</param>
    public OrdinaryPage<GOOddClassFamily> Classes(int offset = 0, int limit = 32) => columns.Page(offset, limit, static c => c);
    /// <summary>Replays an exact character ID in this group, rank and residue.</summary><param name="id">Native character ID.</param>
    public GOOddCharacterFamily Character(string id) => rows.Lookup(id, rowPrefix, static r => r.Id);
    /// <summary>Replays an exact class ID in this group, rank and residue.</summary><param name="id">Native class ID.</param>
    public GOOddClassFamily Class(string id) => columns.Lookup(id, columnPrefix, static c => c.Id);
    /// <summary>Tests the odd prime-power and residue conditions.</summary><param name="fieldSize">Arbitrary-precision prime power.</param>
    public bool Admits(BigInteger fieldSize) => SelectorFields.AdmitsOddResidue(fieldSize, QMod4);
    /// <summary>Counts one family with all scalar parameters included.</summary><param name="id">Native family ID.</param><param name="fieldSize">Compatible odd prime power.</param>
    public BigInteger Multiplicity(string id, BigInteger fieldSize)
    {
        ArgumentNullException.ThrowIfNull(id); SelectorFields.OddResidue(fieldSize, QMod4);
        if (id.StartsWith(columnPrefix, StringComparison.Ordinal)) { var c = Class(id); return Count(c.Multiplicity, c.Capacities, fieldSize); }
        var r = Character(id); return Count(r.Multiplicity, r.Capacities, fieldSize);
    }
    /// <summary>Counts all irreducibles through compressed native families.</summary><param name="fieldSize">Arbitrary-precision odd prime power on QMod4.</param>
    public BigInteger CharacterCount(BigInteger fieldSize)
    {
        SelectorFields.OddResidue(fieldSize, QMod4);
        return rows.Replay().Aggregate(BigInteger.Zero, (sum, r) => sum + Count(r.Multiplicity, r.Capacities, fieldSize));
    }
    /// <summary>Counts all rational similitude classes.</summary><param name="fieldSize">Arbitrary-precision odd prime power on QMod4.</param>
    public BigInteger ClassCount(BigInteger fieldSize) => ClassCatalog.ClassCount(fieldSize);
    private static BigInteger Count(LaurentPolynomial multiplicity,
        IReadOnlyList<(int Degree, int Sign, int Required, LaurentPolynomial Available)> capacities, BigInteger q) =>
        FamilyCount.Evaluate(q, multiplicity, capacities.Select(c => (c.Required, c.Available)));
}
