using System.Numerics;

namespace Chevie;

public static partial class OrdinaryCharacterSelector
{
    /// <summary>Opens finite-image PSp ordinary values in characteristic two, retaining the native Sp lift chart.</summary>
    /// <param name="rank">Positive symplectic rank n.</param>
    public static ProjectiveSymplecticCharacteristicTwoSelector PSpCharacteristicTwo(int rank) => new(rank, SymplecticQuotientKind.FiniteImage);
    /// <summary>Opens full rational adjoint PGSp ordinary values in characteristic two, with marked GSp lifts.</summary>
    /// <param name="rank">Positive symplectic rank n.</param>
    public static ProjectiveSymplecticCharacteristicTwoSelector PGSpCharacteristicTwo(int rank) => new(rank, SymplecticQuotientKind.Adjoint);
}

/// <summary>Lazy characteristic-two symplectic quotient catalogs and exact marked ordinary values.</summary>
/// <remarks>The rational groups identify with Sp, but native PSp and PGSp IDs and lift inputs stay distinct.</remarks>
public sealed partial class ProjectiveSymplecticCharacteristicTwoSelector
{
    private readonly FamilyStream<ProjectiveSymplecticCharacteristicTwoCharacterFamily> rows;
    private readonly FamilyStream<ProjectiveSymplecticCharacteristicTwoClassFamily> columns;
    private readonly string rowPrefix, columnPrefix;
    /// <summary>Finite-image or full rational adjoint convention.</summary>
    public SymplecticQuotientKind Quotient => ClassCatalog.Quotient;
    /// <summary>Native quotient Jordan class catalog.</summary>
    public ProjectiveSymplecticCharacteristicTwoClassCatalog ClassCatalog { get; }
    /// <summary>Symplectic rank n.</summary>
    public int Rank => ClassCatalog.Rank;
    /// <summary>Covering vector dimension 2n.</summary>
    public int Dimension => ClassCatalog.Dimension;
    /// <summary>Order |Sp(2n,q)| of either rational quotient.</summary>
    public LaurentPolynomial GroupOrder => ClassCatalog.GroupOrder;
    internal ProjectiveSymplecticCharacteristicTwoSelector(int rank, SymplecticQuotientKind quotient)
    {
        var cover = new GSpCharacteristicTwoCharacterSelector(rank);
        ClassCatalog = new(cover.ClassCatalog, quotient);
        var kind = quotient == SymplecticQuotientKind.Adjoint ? "pgsp" : "psp";
        var identity = new FamilyIdentity(new Dictionary<string, object>
        {
            ["kind"] = kind,
            ["rank"] = rank,
            ["characteristic"] = 2
        }, kind);
        rowPrefix = identity.Prefix("character"); columnPrefix = identity.Prefix("class");
        rows = new(cover.Families.Select((r, i) => new ProjectiveSymplecticCharacteristicTwoCharacterFamily(identity, i, r, quotient)));
        columns = new(cover.ClassFamilies.Select((c, i) => new ProjectiveSymplecticCharacteristicTwoClassFamily(identity, i,
            new(quotient, new GSpCharacteristicTwoJordanClass(ClassCatalog.LiftCatalog, c.Class.IsometryClass)),
            quotient == SymplecticQuotientKind.Adjoint ? c.Label : c.Label["square ".Length..])));
    }
    /// <summary>Pages ordinary families without expanding values.</summary>
    /// <param name="offset">Nonnegative family offset.</param><param name="limit">Positive page size.</param>
    public OrdinaryPage<ProjectiveSymplecticCharacteristicTwoCharacterFamily> Characters(int offset = 0, int limit = 32) =>
        rows.Page(offset, limit, static r => r);
    /// <summary>Pages rational class profiles in native order.</summary>
    /// <param name="offset">Nonnegative family offset.</param><param name="limit">Positive page size.</param>
    public OrdinaryPage<ProjectiveSymplecticCharacteristicTwoClassFamily> Classes(int offset = 0, int limit = 32) =>
        columns.Page(offset, limit, static c => c);
    /// <summary>Replays an exact native character ID.</summary><param name="id">Native character ID in this scope.</param>
    public ProjectiveSymplecticCharacteristicTwoCharacterFamily Character(string id) => rows.Lookup(id, rowPrefix, static r => r.Id);
    /// <summary>Replays an exact native class ID.</summary><param name="id">Native class ID in this scope.</param>
    public ProjectiveSymplecticCharacteristicTwoClassFamily Class(string id) => columns.Lookup(id, columnPrefix, static c => c.Id);
    /// <summary>Tests whether a prime-power size belongs to this characteristic.</summary><param name="fieldSize">Prime-power size.</param>
    public bool Admits(BigInteger fieldSize) => PrimePower.Validate(fieldSize).Characteristic == 2;
    /// <summary>Counts one native character or class family.</summary>
    /// <param name="id">Native family ID.</param><param name="fieldSize">Arbitrary-precision power of two.</param>
    public BigInteger Multiplicity(string id, BigInteger fieldSize)
    {
        ArgumentNullException.ThrowIfNull(id); SelectorFields.CharacteristicTwo(fieldSize);
        if (id.StartsWith(columnPrefix, StringComparison.Ordinal)) { var c = Class(id); return Count(c.Multiplicity, c.Capacities, fieldSize); }
        var r = Character(id); return Count(r.Multiplicity, r.Capacities, fieldSize);
    }
    /// <summary>Counts all ordinary irreducibles through compressed families.</summary><param name="fieldSize">Power of two.</param>
    public BigInteger CharacterCount(BigInteger fieldSize)
    {
        SelectorFields.CharacteristicTwo(fieldSize);
        return rows.Replay().Aggregate(BigInteger.Zero, (s, r) => s + Count(r.Multiplicity, r.Capacities, fieldSize));
    }
    /// <summary>Counts all rational classes without constructing a value table.</summary><param name="fieldSize">Power of two.</param>
    public BigInteger ClassCount(BigInteger fieldSize) => ClassCatalog.ClassCount(fieldSize);
    private static BigInteger Count(LaurentPolynomial multiplicity,
        IReadOnlyList<(int Degree, int Sign, int Required, LaurentPolynomial Available)> capacities, BigInteger q) =>
        FamilyCount.Evaluate(q, multiplicity, capacities.Select(c => (c.Required, c.Available)));
}
