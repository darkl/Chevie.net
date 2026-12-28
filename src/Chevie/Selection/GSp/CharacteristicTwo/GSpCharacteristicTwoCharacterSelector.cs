using System.Numerics;

namespace Chevie;

public static partial class OrdinaryCharacterSelector
{
    /// <summary>Opens characteristic-two GSp catalogs, marked ordinary values and ordered term pages.</summary>
    /// <param name="rank">Positive symplectic rank n, in defining dimension 2n.</param>
    public static GSpCharacteristicTwoCharacterSelector GSpCharacteristicTwo(int rank) => new(rank);
}

/// <summary>Lazy native ordinary GSp families in characteristic two.</summary>
/// <remarks>The scalar/multiplier identification reuses Sp catalogs without fusing rational labels.</remarks>
public sealed partial class GSpCharacteristicTwoCharacterSelector
{
    private readonly FamilyStream<GSpCharacteristicTwoCharacterFamily> rows;
    private readonly FamilyStream<GSpCharacteristicTwoClassFamily> columns;
    private readonly string rowPrefix, columnPrefix;
    internal IEnumerable<GSpCharacteristicTwoCharacterFamily> Families => rows.Replay();
    internal IEnumerable<GSpCharacteristicTwoClassFamily> ClassFamilies => columns.Replay();
    /// <summary>Fixed-multiplier class catalog; its counts are per one multiplier.</summary>
    public GSpCharacteristicTwoClassCatalog ClassCatalog { get; }
    /// <summary>Symplectic rank n.</summary>
    public int Rank => ClassCatalog.Rank;
    /// <summary>Defining vector dimension 2n.</summary>
    public int Dimension => ClassCatalog.Dimension;
    /// <summary>Order (q−1)|Sp(2n,q)|.</summary>
    public LaurentPolynomial GroupOrder => ClassCatalog.GroupOrder;

    internal GSpCharacteristicTwoCharacterSelector(int rank)
    {
        var sp = new SpCharacteristicTwoCharacterSelector(rank);
        ClassCatalog = new(sp.ClassCatalog);
        var identity = new FamilyIdentity(new Dictionary<string, object>
        {
            ["kind"] = "gsp",
            ["rank"] = rank,
            ["characteristic"] = 2
        }, "gsp");
        rowPrefix = identity.Prefix("character"); columnPrefix = identity.Prefix("class");
        rows = new(sp.Families.Select((r, i) => new GSpCharacteristicTwoCharacterFamily(identity, i, r)));
        columns = new(sp.ClassFamilies.Select((c, i) => new GSpCharacteristicTwoClassFamily(identity, i,
            new(ClassCatalog, c.Class), c.Label)));
    }

    /// <summary>Pages ordinary character families in native order, including zero-capacity families.</summary>
    /// <param name="offset">Nonnegative family offset.</param><param name="limit">Positive page size.</param>
    public OrdinaryPage<GSpCharacteristicTwoCharacterFamily> Characters(int offset = 0, int limit = 32) =>
        rows.Page(offset, limit, static r => r);
    /// <summary>Pages marked classes without constructing a character table.</summary>
    /// <param name="offset">Nonnegative family offset.</param><param name="limit">Positive page size.</param>
    public OrdinaryPage<GSpCharacteristicTwoClassFamily> Classes(int offset = 0, int limit = 32) =>
        columns.Page(offset, limit, static c => c);
    /// <summary>Replays an exact native character ID in this rank and characteristic.</summary>
    /// <param name="id">Native character ID.</param>
    public GSpCharacteristicTwoCharacterFamily Character(string id) => rows.Lookup(id, rowPrefix, static r => r.Id);
    /// <summary>Replays an exact native marked class ID.</summary>
    /// <param name="id">Native class ID.</param>
    public GSpCharacteristicTwoClassFamily Class(string id) => columns.Lookup(id, columnPrefix, static c => c.Id);
    /// <summary>Tests the characteristic of an arbitrary-precision prime-power size.</summary>
    /// <param name="fieldSize">Prime-power size.</param>
    public bool Admits(BigInteger fieldSize) => PrimePower.Validate(fieldSize).Characteristic == 2;

    /// <summary>Counts a character or class family over all multiplier parameters.</summary>
    /// <param name="id">Native character or class ID.</param><param name="fieldSize">Power of two.</param>
    public BigInteger Multiplicity(string id, BigInteger fieldSize)
    {
        ArgumentNullException.ThrowIfNull(id); SelectorFields.CharacteristicTwo(fieldSize);
        if (id.StartsWith(columnPrefix, StringComparison.Ordinal))
        {
            var c = Class(id); return Count(c.Multiplicity, c.Capacities, fieldSize);
        }
        var r = Character(id); return Count(r.Multiplicity, r.Capacities, fieldSize);
    }
    /// <summary>Counts all ordinary irreducibles through compressed families.</summary>
    /// <param name="fieldSize">Arbitrary-precision power of two.</param>
    public BigInteger CharacterCount(BigInteger fieldSize)
    {
        SelectorFields.CharacteristicTwo(fieldSize);
        return rows.Replay().Aggregate(BigInteger.Zero, (s, r) => s + Count(r.Multiplicity, r.Capacities, fieldSize));
    }
    /// <summary>Counts all rational classes over every nonzero multiplier.</summary>
    /// <param name="fieldSize">Arbitrary-precision power of two.</param>
    public BigInteger ClassCount(BigInteger fieldSize)
    {
        SelectorFields.CharacteristicTwo(fieldSize);
        return columns.Replay().Aggregate(BigInteger.Zero, (s, c) => s + Count(c.Multiplicity, c.Capacities, fieldSize));
    }
    private static BigInteger Count(LaurentPolynomial multiplicity,
        IReadOnlyList<(int Degree, int Sign, int Required, LaurentPolynomial Available)> capacities, BigInteger q) =>
        FamilyCount.Evaluate(q, multiplicity, capacities.Select(c => (c.Required, c.Available)));
}
