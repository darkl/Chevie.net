using System.Numerics;

namespace Chevie;

public static partial class OrdinaryCharacterSelector
{
    /// <summary>Opens characteristic-two Sp(2n,q) ordinary catalogs, expressions and exact marked values.</summary>
    /// <param name="rank">Positive symplectic rank n.</param>
    /// <remarks>Native identities, exact metadata, supplied-class ordinary expressions,
    /// term pages and exact marked values share the characteristic-two Jordan inputs.</remarks>
    public static SpCharacteristicTwoCharacterSelector SpCharacteristicTwo(int rank) => new(rank);
}

/// <summary>Lazy characteristic-two ordinary Sp family catalogs with native replay identities.</summary>
/// <remarks>Class and character marks retain their native ordering through symbolic localization and exact specialization.</remarks>
public sealed partial class SpCharacteristicTwoCharacterSelector
{
    private readonly FamilyStream<SpCharacteristicTwoCharacterFamily> rows;
    private readonly FamilyStream<SpCharacteristicTwoClassFamily> columns;
    private readonly string rowPrefix, columnPrefix;
    internal IEnumerable<SpCharacteristicTwoCharacterFamily> Families => rows.Replay();
    internal IEnumerable<SpCharacteristicTwoClassFamily> ClassFamilies => columns.Replay();
    /// <summary>Native characteristic-two Jordan catalog for this dimension.</summary>
    public SpCharacteristicTwoClassCatalog ClassCatalog { get; }
    /// <summary>Symplectic rank n.</summary>
    public int Rank => ClassCatalog.Rank;
    /// <summary>Defining vector dimension 2n.</summary>
    public int Dimension => ClassCatalog.Dimension;
    /// <summary>Order |Sp(2n,q)|, with trivial scalar center in characteristic two.</summary>
    public LaurentPolynomial GroupOrder => ClassCatalog.GroupOrder;

    internal SpCharacteristicTwoCharacterSelector(int rank)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(rank, 1);
        ClassCatalog = new(checked(2 * rank));
        var identity = new FamilyIdentity(new Dictionary<string, object> {
            ["kind"] = "sp", ["rank"] = rank, ["characteristic"] = 2
        }, "sp");
        rowPrefix = identity.Prefix("character");
        columnPrefix = identity.Prefix("class");
        rows = new(ReciprocalSymbols.Profiles(rank, symplectic: true, characteristicTwo: true)
            .Select((r, i) => new SpCharacteristicTwoCharacterFamily(identity, i, rank, r)));
        columns = new(ClassCatalog.ClassTypes.Select((c, i) => new SpCharacteristicTwoClassFamily(identity, i, c)));
    }

    /// <summary>Pages native-order character families without localizing values.</summary>
    /// <param name="offset">Nonnegative family offset or the preceding NextOffset.</param>
    /// <param name="limit">Positive page size, 32 by default.</param>
    public OrdinaryPage<SpCharacteristicTwoCharacterFamily> Characters(int offset = 0, int limit = 32) =>
        rows.Page(offset, limit, static r => r);
    /// <summary>Pages native class families, retaining every epsilon and component label.</summary>
    /// <param name="offset">Nonnegative family offset or the preceding NextOffset.</param>
    /// <param name="limit">Positive page size, 32 by default.</param>
    public OrdinaryPage<SpCharacteristicTwoClassFamily> Classes(int offset = 0, int limit = 32) =>
        columns.Page(offset, limit, static c => c);
    /// <summary>Replays one exact character ID in this rank, characteristic and side.</summary>
    /// <param name="id">Native character identifier.</param>
    public SpCharacteristicTwoCharacterFamily Character(string id) => rows.Lookup(id, rowPrefix, static r => r.Id);
    /// <summary>Replays one exact class ID in this rank, characteristic and side.</summary>
    /// <param name="id">Native class identifier.</param>
    public SpCharacteristicTwoClassFamily Class(string id) => columns.Lookup(id, columnPrefix, static c => c.Id);
    /// <summary>Tests whether a prime-power size has characteristic two.</summary>
    /// <param name="fieldSize">Arbitrary-precision prime power.</param>
    public bool Admits(BigInteger fieldSize) => PrimePower.Validate(fieldSize).Characteristic == 2;

    /// <summary>Counts a character or class family, returning zero for insufficient orbit supply.</summary>
    /// <param name="id">Native character or class identifier.</param>
    /// <param name="fieldSize">Arbitrary-precision power of two.</param>
    public BigInteger Multiplicity(string id, BigInteger fieldSize)
    {
        ArgumentNullException.ThrowIfNull(id);
        SelectorFields.CharacteristicTwo(fieldSize);
        return Count(id.StartsWith(columnPrefix, StringComparison.Ordinal) ? Class(id) : Character(id), fieldSize);
    }

    /// <summary>Counts all ordinary irreducibles without enumerating their finite-field parameters.</summary>
    /// <param name="fieldSize">Power of two, of arbitrary precision.</param>
    public BigInteger CharacterCount(BigInteger fieldSize)
    {
        SelectorFields.CharacteristicTwo(fieldSize);
        return rows.Replay().Aggregate(BigInteger.Zero, (sum, r) => sum + Count(r, fieldSize));
    }

    /// <summary>Counts all rational classes through the compressed class profiles.</summary>
    /// <param name="fieldSize">Power of two, of arbitrary precision.</param>
    public BigInteger ClassCount(BigInteger fieldSize)
    {
        SelectorFields.CharacteristicTwo(fieldSize);
        return columns.Replay().Aggregate(BigInteger.Zero, (sum, c) => sum + Count(c, fieldSize));
    }

    private static BigInteger Count(ReciprocalFamily family, BigInteger q) => FamilyCount.Evaluate(q,
        family.Multiplicity, family.Capacities.Select(c => (c.Required, c.Available)));

    /// <summary>Checks full disjoint reciprocal determinant parameters without ordinary value evaluation.</summary>
    /// <param name="characterId">Native character family ID.</param>
    /// <param name="fieldSize">Power of two, of arbitrary precision.</param>
    /// <param name="exponents">One integer start per free coordinate, in Inputs order.</param>
    public void ValidateParameters(string characterId, BigInteger fieldSize, IReadOnlyList<BigInteger> exponents)
    {
        var row = Character(characterId);
        SelectorFields.CharacteristicTwo(fieldSize);
        ArgumentNullException.ThrowIfNull(exponents);
        if (exponents.Count != row.Orbits.Count) throw new ArgumentException("Supply every determinant start.", nameof(exponents));
        row.ValidateOrbits(fieldSize, row.Orbits.Select((o, i) =>
            new Rational(exponents[i], BigInteger.Pow(fieldSize, o.Degree) - o.Sign)).ToArray());
    }
}
