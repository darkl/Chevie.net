using System.Numerics;

namespace Chevie;

public static partial class OrdinaryCharacterSelector
{
    /// <summary>Opens the full rational adjoint PGSp(2n,q) ordinary selector over odd fields.</summary>
    /// <param name="rank">Positive symplectic rank n.</param>
    /// <param name="qMod4">Required residue one or three of q modulo four.</param>
    /// <remarks>PGSp has order |Sp|. The finite image PSp = Sp/{±I} has index two at odd q.</remarks>
    public static PGSpCharacterSelector PGSp(int rank, int qMod4 = 1) => new(rank, qMod4);
}

/// <summary>Native class and character catalogs and exact marked values for odd-q PGSp.</summary>
/// <remarks>Scalar stabilizers preserve the decorated spectrum and joint rational labels.
/// Character branches impose the full GSp scalar-center equation before descent.</remarks>
public sealed class PGSpCharacterSelector
{
    private readonly GSpCharacterCatalog cover;
    private readonly FamilyStream<PGSpCharacterFamily> rows;
    private readonly FamilyStream<PGSpClassFamily> columns;
    private readonly string rowPrefix, columnPrefix;
    private readonly Lazy<LaurentPolynomial> groupOrder;
    private readonly LastExpression<(string Row, string Column, int Budget), PGSpCharacterExpression> previous = new();
    /// <summary>Symplectic rank n.</summary>
    public int Rank => cover.Rank;
    /// <summary>Covering vector dimension 2n.</summary>
    public int Dimension => cover.Dimension;
    /// <summary>Required odd residue of q modulo four.</summary>
    public int QMod4 => cover.QMod4;
    /// <summary>Order of the full rational adjoint group, equal to |Sp(2n,q)|.</summary>
    public LaurentPolynomial GroupOrder => groupOrder.Value;

    internal PGSpCharacterSelector(int rank, int residue)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(rank, 1);
        cover = new(checked(2 * rank), residue);
        groupOrder = new(() => SpJordanClass.GroupOrder(rank));
        var identity = new FamilyIdentity(new Dictionary<string, object> {
            ["kind"] = "pgsp", ["rank"] = rank, ["characteristic"] = 0, ["qMod4"] = residue
        }, "pgsp");
        rowPrefix = identity.Prefix("character"); columnPrefix = identity.Prefix("class");
        rows = new(PGSpFamilies.Rows(cover, identity));
        columns = new(PGSpFamilies.Columns(cover, identity));
    }

    /// <summary>Pages native parity-marked center-trivial character branches, without computing values.</summary>
    /// <param name="offset">Nonnegative native family offset, or the preceding page's NextOffset.</param>
    /// <param name="limit">Positive page size, 32 by default.</param>
    public OrdinaryPage<PGSpCharacterFamily> Characters(int offset = 0, int limit = 32) => rows.Page(offset, limit, static r => r);
    /// <summary>Pages canonical class profiles with scalar orders one and two and one lookahead entry.</summary>
    /// <param name="offset">Nonnegative native family offset, or the preceding page's NextOffset.</param>
    /// <param name="limit">Positive page size, 32 by default.</param>
    public OrdinaryPage<PGSpClassFamily> Classes(int offset = 0, int limit = 32) => columns.Page(offset, limit, static c => c);
    /// <summary>Replays a native character ID in this rank, residue and side.</summary>
    /// <param name="id">Exact identifier from Characters in this scope.</param>
    public PGSpCharacterFamily Character(string id) => rows.Lookup(id, rowPrefix, static r => r.Id);
    /// <summary>Replays a native class ID, including its scalar and rational-label stratum.</summary>
    /// <param name="id">Exact identifier from Classes in this scope.</param>
    public PGSpClassFamily Class(string id) => columns.Lookup(id, columnPrefix, static c => c.Id);
    /// <summary>Tests the odd prime-power and residue condition, without a cyclotomic bound.</summary>
    /// <param name="fieldSize">Arbitrary-precision prime-power size.</param>
    public bool Admits(BigInteger fieldSize) => cover.Admits(fieldSize);

    /// <summary>Counts a native character or class family at an arbitrary-precision compatible field size.</summary>
    /// <param name="id">A native character or class ID.</param>
    /// <param name="fieldSize">Odd prime power satisfying QMod4.</param>
    /// <returns>Zero when the marked parity or trace pools have insufficient capacity.</returns>
    public BigInteger Multiplicity(string id, BigInteger fieldSize)
    {
        ArgumentNullException.ThrowIfNull(id);
        SelectorFields.OddResidue(fieldSize, QMod4);
        if (id.StartsWith(columnPrefix, StringComparison.Ordinal))
        {
            var c = Class(id);
            return Count(c, fieldSize);
        }
        var r = Character(id);
        return Count(r, fieldSize);
    }
    /// <summary>Counts all irreducible characters without enumerating their finite-field parameters.</summary>
    /// <param name="fieldSize">Arbitrary-precision odd prime power satisfying QMod4.</param>
    public BigInteger CharacterCount(BigInteger fieldSize)
    {
        SelectorFields.OddResidue(fieldSize, QMod4);
        return rows.Replay().Aggregate(BigInteger.Zero, (s, r) => s + Count(r, fieldSize));
    }
    /// <summary>Counts all rational classes in both multiplier branches without constructing value tables.</summary>
    /// <param name="fieldSize">Arbitrary-precision odd prime power satisfying QMod4.</param>
    public BigInteger ClassCount(BigInteger fieldSize)
    {
        SelectorFields.OddResidue(fieldSize, QMod4);
        return columns.Replay().Aggregate(BigInteger.Zero, (s, c) => s + Count(c, fieldSize));
    }

    private static BigInteger Count(PGSpCharacterFamily row, BigInteger q) =>
        FamilyCount.Evaluate(q, row.Multiplicity, row.Capacities.Select(p => (p.Required, p.Available)));
    private static BigInteger Count(PGSpClassFamily column, BigInteger q) =>
        FamilyCount.Evaluate(q, column.Multiplicity, column.Capacities.Select(p => (p.Required, p.Available)));

    /// <summary>Validates the parity/full-orbit marks and computes the unreduced center-trivial omega exponent.</summary>
    /// <param name="characterId">A native center-trivial character branch.</param>
    /// <param name="fieldSize">Odd prime power on QMod4, with arbitrary-precision size.</param>
    /// <param name="exponents">Unreduced free determinant starts in Character.Inputs order.</param>
    public BigInteger MultiplierExponent(string characterId, BigInteger fieldSize, IReadOnlyList<BigInteger> exponents)
    {
        SelectorFields.OddResidue(fieldSize, QMod4);
        var row = Character(characterId);
        ArgumentNullException.ThrowIfNull(exponents);
        var digits = exponents.ToArray();
        var omega = row.Omega(fieldSize, digits);
        cover.ValidateParameters(row.Lift.Id, fieldSize, [.. digits, omega]);
        return omega;
    }

    /// <summary>Prepares the complete scalar-descended expression for two native IDs.</summary>
    /// <param name="characterId">Center-trivial character branch ID.</param>
    /// <param name="classId">Canonical quotient class ID and scalar stratum.</param>
    /// <param name="maximumTerms">Positive budget for the complete GSp expansion.</param>
    public PGSpCharacterExpression Expression(string characterId, string classId, int maximumTerms = 100_000)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(maximumTerms, 1);
        var row = Character(characterId); var column = Class(classId);
        return previous.Get((row.Id, column.Id, maximumTerms), () => new(cover, row, column, maximumTerms));
    }
    /// <summary>Reads an ordered term window, retaining the dependent multiplier, family IDs and field branch.</summary>
    /// <param name="characterId">Native center-trivial character branch.</param>
    /// <param name="classId">Native projective class and scalar stratum.</param>
    /// <param name="offset">Nonnegative term offset or the preceding page's NextOffset.</param>
    /// <param name="limit">Positive page size, 32 by default.</param>
    /// <param name="maximumTerms">Budget for the complete sum, including terms outside this window.</param>
    public PGSpExpressionPage ExpressionPage(string characterId, string classId, int offset = 0, int limit = 32,
        int maximumTerms = 100_000)
    {
        var window = new PageWindow(offset, limit);
        var expression = Expression(characterId, classId, maximumTerms);
        return new(expression.Character, expression.Class, QMod4, window.Read(expression.Terms));
    }
    /// <summary>Copies and validates a marked lift and its scalar stratum without expanding a character sum.</summary>
    /// <param name="characterId">Native character branch and parity marks.</param>
    /// <param name="classId">Native class profile and rational scalar order.</param>
    /// <param name="fieldSize">Odd prime power on QMod4, with characteristic at most 2^53−1.</param>
    /// <param name="eigenvalues">Exactly the class Inputs names, with supplied rational turns.</param>
    /// <param name="exponents">Unreduced free starts in Character.Inputs order; omega is dependent.</param>
    public PGSpRepresentative Representative(string characterId, string classId, BigInteger fieldSize,
        IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents) =>
        new(cover, Character(characterId), Class(classId), fieldSize, eigenvalues, exponents);

    /// <summary>Evaluates every term at a valid marked quotient lift, with exact cyclotomic phases.</summary>
    /// <remarks>The characteristic is at most 2^53−1; extension sizes are arbitrary precision.
    /// Each reduced cyclotomic conductor must fit Int32.</remarks>
    /// <param name="characterId">Native center-trivial character ID.</param>
    /// <param name="classId">Native projective class ID.</param>
    /// <param name="fieldSize">Odd prime power satisfying QMod4.</param>
    /// <param name="eigenvalues">Named rational turns on a supplied lift, including mu and occupied rho.</param>
    /// <param name="exponents">Unreduced free determinant starts.</param>
    /// <param name="maximumTerms">Positive budget for the complete expansion.</param>
    /// <returns>The positive degree, exact cyclotomic value and all ordered term contributions.</returns>
    public (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Specialize(
        string characterId, string classId, BigInteger fieldSize, IReadOnlyDictionary<string, Rational> eigenvalues,
        IReadOnlyList<BigInteger> exponents, int maximumTerms = 100_000) =>
        Expression(characterId, classId, maximumTerms).Specialize(fieldSize, eigenvalues, exponents);
    /// <summary>Replays a validated immutable point in this or an identically scoped reopened selector.</summary>
    /// <param name="point">Validated supplied lift and center-trivial character branch.</param>
    /// <param name="maximumTerms">Positive budget for the complete expansion.</param>
    public (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Specialize(
        PGSpRepresentative point, int maximumTerms = 100_000)
    {
        ArgumentNullException.ThrowIfNull(point);
        var expression = Expression(point.Character.Id, point.Class.Id, maximumTerms);
        return expression.Native.SpecializeValidated(point.Marked);
    }
}
