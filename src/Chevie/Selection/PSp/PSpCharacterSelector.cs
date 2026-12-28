using System.Numerics;

namespace Chevie;

public static partial class OrdinaryCharacterSelector
{
    /// <summary>Opens ordinary families of finite-image PSp(2n,q) = Sp(2n,q)/{±I} for odd q.</summary>
    /// <param name="rank">Positive symplectic rank n.</param>
    /// <param name="qMod4">Required odd residue one or three.</param>
    /// <remarks>This group has order |Sp|/2 and index two in PGSp.
    /// The legacy GreenTable.PSp and UnipotentValues.PSp factories use the adjoint PGSp convention.</remarks>
    public static PSpCharacterSelector PSp(int rank, int qMod4 = 1) => new(rank, qMod4);
}

/// <summary>Lazy finite-image PSp class and character families with exact marked descent at odd q.</summary>
/// <remarks>Individual Sp marks and ordered symbols are retained. Zero-multiplicity
/// small-field families keep their native positions and replay identifiers.</remarks>
public sealed partial class PSpCharacterSelector
{
    private readonly FamilyStream<PSpCharacterFamily> rows;
    private readonly FamilyStream<PSpClassFamily> columns;
    private readonly string rowPrefix, columnPrefix;
    private readonly Lazy<LaurentPolynomial> groupOrder;
    /// <summary>Symplectic rank n.</summary>
    public int Rank { get; }
    /// <summary>Dimension 2n of the Sp covering representation.</summary>
    public int Dimension => checked(2 * Rank);
    /// <summary>Required field residue one or three modulo four.</summary>
    public int QMod4 { get; }
    /// <summary>Order |Sp(2n,q)|/2 of this finite central quotient.</summary>
    public LaurentPolynomial GroupOrder => groupOrder.Value;

    internal PSpCharacterSelector(int rank, int qMod4)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(rank, 1);
        if (qMod4 is not (1 or 3)) throw new ArgumentOutOfRangeException(nameof(qMod4));
        _ = checked(2 * rank);
        (Rank, QMod4) = (rank, qMod4);
        var identity = new FamilyIdentity(new Dictionary<string, object> {
            ["kind"] = "psp", ["rank"] = rank, ["characteristic"] = 0, ["qMod4"] = qMod4
        }, "psp");
        rowPrefix = identity.Prefix("character");
        columnPrefix = identity.Prefix("class");
        rows = new(PSpFamilies.Rows(rank, qMod4, identity));
        columns = new(PSpFamilies.Columns(rank, qMod4, identity));
        groupOrder = new(() => SpJordanClass.GroupOrder(rank) * new Rational(1, 2));
    }

    /// <summary>Pages center-trivial individual Sp rows in native order, with explicit parity pools.</summary>
    /// <param name="offset">Nonnegative native family offset or the preceding NextOffset.</param>
    /// <param name="limit">Positive page size, 32 by default.</param>
    public OrdinaryPage<PSpCharacterFamily> Characters(int offset = 0, int limit = 32) => rows.Page(offset, limit, static r => r);
    /// <summary>Pages canonical scalar-negation class strata with their individual rational labels.</summary>
    /// <param name="offset">Nonnegative native family offset or the preceding NextOffset.</param>
    /// <param name="limit">Positive page size, 32 by default.</param>
    public OrdinaryPage<PSpClassFamily> Classes(int offset = 0, int limit = 32) => columns.Page(offset, limit, static c => c);
    /// <summary>Replays an exact character ID in this group, rank, residue and side.</summary>
    /// <param name="id">Native identifier from Characters.</param>
    public PSpCharacterFamily Character(string id) => rows.Lookup(id, rowPrefix, static r => r.Id);
    /// <summary>Replays an exact class ID in this group, rank, residue and scalar stratum.</summary>
    /// <param name="id">Native identifier from Classes.</param>
    public PSpClassFamily Class(string id) => columns.Lookup(id, columnPrefix, static c => c.Id);
    /// <summary>Tests the odd prime-power and residue condition without a cyclotomic bound.</summary>
    /// <param name="fieldSize">Arbitrary-precision prime-power size.</param>
    public bool Admits(BigInteger fieldSize) => SelectorFields.AdmitsOddResidue(fieldSize, QMod4);

    /// <summary>Counts members of a native row or column family at a compatible odd prime power.</summary>
    /// <param name="id">Character or class ID in this selector.</param>
    /// <param name="fieldSize">Arbitrary-precision odd prime power on QMod4.</param>
    /// <returns>Zero when a distinct marked orbit pool has insufficient capacity.</returns>
    public BigInteger Multiplicity(string id, BigInteger fieldSize)
    {
        ArgumentNullException.ThrowIfNull(id);
        SelectorFields.OddResidue(fieldSize, QMod4);
        return id.StartsWith(columnPrefix, StringComparison.Ordinal) ? Count(Class(id), fieldSize) : Count(Character(id), fieldSize);
    }
    /// <summary>Counts all individual irreducibles without enumerating their finite-field marks.</summary>
    /// <param name="fieldSize">Arbitrary-precision odd prime power on QMod4.</param>
    public BigInteger CharacterCount(BigInteger fieldSize)
    {
        SelectorFields.OddResidue(fieldSize, QMod4);
        return rows.Replay().Aggregate(BigInteger.Zero, (s, r) => s + Count(r, fieldSize));
    }
    /// <summary>Counts all rational PSp classes without constructing ordinary value tables.</summary>
    /// <param name="fieldSize">Arbitrary-precision odd prime power on QMod4.</param>
    public BigInteger ClassCount(BigInteger fieldSize)
    {
        SelectorFields.OddResidue(fieldSize, QMod4);
        return columns.Replay().Aggregate(BigInteger.Zero, (s, c) => s + Count(c, fieldSize));
    }

    private static BigInteger Count(PSpCharacterFamily row, BigInteger q) =>
        FamilyCount.Evaluate(q, row.Multiplicity, row.Capacities.Select(c => (c.Required, c.Available)));
    private static BigInteger Count(PSpClassFamily column, BigInteger q) =>
        FamilyCount.Evaluate(q, column.Multiplicity, column.Capacities.Select(c => (c.Required, c.Available)));

    /// <summary>Checks free determinant parity, signed returns and full disjoint orbits without expanding a value.</summary>
    /// <param name="characterId">Native center-trivial individual character ID.</param>
    /// <param name="fieldSize">Odd prime power on QMod4, of arbitrary precision.</param>
    /// <param name="exponents">Unreduced free starts in Character.Inputs order.</param>
    public void ValidateParameters(string characterId, BigInteger fieldSize, IReadOnlyList<BigInteger> exponents)
    {
        SelectorFields.OddResidue(fieldSize, QMod4);
        Character(characterId).Validate(fieldSize, exponents);
    }
}
