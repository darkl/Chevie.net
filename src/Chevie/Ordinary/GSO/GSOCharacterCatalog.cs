using System.Numerics;

namespace Chevie;

public static partial class OrdinaryCharacterSelector
{
    /// <summary>Opens ordinary GSO±(2n,q) catalogs and class selection metadata over an odd-field residue.</summary>
    /// <param name="rank">SO rank n, at least two.</param><param name="wittSign">+1 split or −1 nonsplit.</param>
    /// <param name="qMod4">Required odd residue, one or three.</param>
    /// <remarks>This entry point provides catalogs and marked character representatives.
    /// Ordinary value localization is a separate calculation.</remarks>
    public static GSOCharacterCatalog GSOEven(int rank, int wittSign = 1, int qMod4 = 1)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(rank, 2);
        return new(checked(2 * rank), wittSign, qMod4);
    }
}

/// <summary>Lazy odd-field even-dimensional GSO ordinary character catalogs with native selection IDs.</summary>
/// <remarks>Uses the existing SO degree and fixed-symbol providers. A Clifford pair is
/// represented by one induced row with both ordered restriction constituents.</remarks>
public sealed partial class GSOCharacterCatalog
{
    private readonly SOEvenCharacterCatalog orthogonal;
    private readonly FamilyStream<GSOCharacterFamily> rows;
    private readonly FamilyStream<GSOClassFamily> columns;
    private readonly string rowPrefix, columnPrefix;
    private readonly Lazy<LaurentPolynomial> order;
    /// <summary>Even vector dimension, at least four.</summary>
    public int Dimension { get; }
    /// <summary>SO rank n.</summary>
    public int Rank => Dimension / 2;
    /// <summary>+1 for split and −1 for nonsplit.</summary>
    public int WittSign { get; }
    /// <summary>Required odd residue of q modulo four.</summary>
    public int QMod4 { get; }
    /// <summary>Order (q−1)|SO±(2n,q)|.</summary>
    public LaurentPolynomial GroupOrder => order.Value;

    /// <summary>Opens native ordered GSO character and class families without choosing field marks.</summary>
    /// <param name="dimension">Even vector dimension at least four.</param><param name="wittSign">+1 split or −1 nonsplit.</param>
    /// <param name="qMod4">Odd residue one or three.</param>
    public GSOCharacterCatalog(int dimension, int wittSign = 1, int qMod4 = 1)
    {
        SOEvenJordanClass.ValidateGroup(dimension, wittSign);
        if (qMod4 is not (1 or 3)) throw new ArgumentOutOfRangeException(nameof(qMod4));
        (Dimension, WittSign, QMod4) = (dimension, wittSign, qMod4);
        orthogonal = new(dimension, wittSign);
        order = new(() => (LaurentPolynomial.Variable - 1) * orthogonal.GroupOrder);
        var identity = new FamilyIdentity(new Dictionary<string, object>
        {
            ["kind"] = "orthogonal",
            ["group"] = "GSO",
            ["dimension"] = dimension,
            ["form"] = wittSign == 1 ? "split" : "nonsplit",
            ["characteristic"] = 0,
            ["qMod4"] = qMod4
        }, "GSO");
        rowPrefix = identity.Prefix("character");
        columnPrefix = identity.Prefix("class");
        rows = new(Enumerate(identity));
        columns = new(new GSOClassCatalog(dimension, wittSign, qMod4: qMod4).AllFamilies());
    }

    /// <summary>Pages native character families with exact degrees, lift labels and input moduli.</summary>
    /// <param name="offset">Nonnegative offset or preceding NextOffset.</param><param name="limit">Positive page size.</param>
    public OrdinaryPage<GSOCharacterFamily> Characters(int offset = 0, int limit = 32) => rows.Page(offset, limit, static r => r);
    /// <summary>Replays an exact character ID in this dimension, Witt form and residue.</summary>
    /// <param name="id">Native character ID.</param>
    public GSOCharacterFamily Character(string id) => rows.Lookup(id, rowPrefix, static r => r.Id);
    /// <summary>Pages the existing native class sequence across both multiplier square classes.</summary>
    /// <param name="offset">Nonnegative offset or preceding NextOffset.</param><param name="limit">Positive page size.</param>
    public OrdinaryPage<GSOClassFamily> Classes(int offset = 0, int limit = 32) => columns.Page(offset, limit, static c => c);
    /// <summary>Replays an existing class ID across either multiplier square class.</summary>
    /// <param name="id">Native class ID.</param>
    public GSOClassFamily Class(string id) => columns.Lookup(id, columnPrefix, static c => c.Id);
    /// <summary>Opens a fixed-multiplier class catalog retaining the same native IDs.</summary>
    /// <param name="multiplierSquareClass">Square or nonsquare μ.</param><param name="semisimpleOnly">Retain identity unipotence.</param>
    public GSOClassCatalog ClassCatalog(MultiplierSquareClass multiplierSquareClass = MultiplierSquareClass.Square,
        bool semisimpleOnly = false) => new(Dimension, WittSign, multiplierSquareClass, QMod4, semisimpleOnly);
    /// <summary>Tests the odd residue of a prime-power field without a cyclotomic restriction.</summary>
    /// <param name="fieldSize">Arbitrary-precision prime power; invalid sizes are rejected.</param>
    public bool Admits(BigInteger fieldSize) => SelectorFields.AdmitsOddResidue(fieldSize, QMod4);

    /// <summary>Counts a native character or class family with its full compressed multiplier parameter.</summary>
    /// <param name="id">Character or class ID.</param><param name="fieldSize">Compatible odd prime power of arbitrary precision.</param>
    public BigInteger Multiplicity(string id, BigInteger fieldSize)
    {
        ArgumentNullException.ThrowIfNull(id);
        SelectorFields.OddResidue(fieldSize, QMod4);
        if (id.StartsWith(columnPrefix, StringComparison.Ordinal))
        {
            var c = Class(id);
            return FamilyCount.Evaluate(fieldSize, c.Multiplicity, c.Class.OrbitCapacities.Select(p => (p.Required, p.Available)));
        }
        return Count(Character(id), fieldSize);
    }
    /// <summary>Counts all ordinary irreducibles through the compressed families.</summary>
    /// <param name="fieldSize">Compatible odd prime power of arbitrary precision.</param>
    public BigInteger CharacterCount(BigInteger fieldSize)
    {
        SelectorFields.OddResidue(fieldSize, QMod4);
        return rows.Replay().Aggregate(BigInteger.Zero, (sum, row) => sum + Count(row, fieldSize));
    }
    /// <summary>Counts all rational classes using the existing class-side engine and multiplier branches.</summary>
    /// <param name="fieldSize">Compatible odd prime power of arbitrary precision.</param>
    public BigInteger ClassCount(BigInteger fieldSize)
    {
        SelectorFields.OddResidue(fieldSize, QMod4);
        return columns.Replay().Aggregate(BigInteger.Zero, (sum, c) => sum +
            FamilyCount.Evaluate(fieldSize, c.Multiplicity, c.Class.OrbitCapacities.Select(p => (p.Required, p.Available))));
    }
    /// <summary>Validates full disjoint determinant orbits followed by the unreduced multiplier exponent.</summary>
    /// <param name="id">Native character ID.</param><param name="fieldSize">Compatible odd prime power, characteristic at most 2⁵³−1.</param>
    /// <param name="exponents">One original integer per Inputs coordinate, omega last.</param>
    /// <remarks>Validation retains periods and signs. It does not independently reduce coupled generators.</remarks>
    public void ValidateParameters(string id, BigInteger fieldSize, IReadOnlyList<BigInteger> exponents) =>
        Parameters(Character(id), fieldSize, exponents);

    /// <summary>Copies validated unreduced marks for one native character family without preparing a class value.</summary>
    /// <param name="id">Native character ID.</param><param name="fieldSize">Compatible odd prime power, characteristic at most 2⁵³−1.</param>
    /// <param name="exponents">Original determinant and omega exponents in Inputs order.</param>
    public GSOCharacterRepresentative Representative(string id, BigInteger fieldSize, IReadOnlyList<BigInteger> exponents)
    {
        var row = Character(id);
        return new(row, fieldSize, Parameters(row, fieldSize, exponents));
    }
    /// <summary>Replays an immutable character representative in an identical reopened catalog.</summary>
    /// <param name="point">A character-side snapshot in the same dimension, form and residue.</param>
    public GSOCharacterRepresentative Representative(GSOCharacterRepresentative point)
    {
        ArgumentNullException.ThrowIfNull(point);
        return Representative(point.Character.Id, point.FieldSize, point.Exponents);
    }

    private BigInteger[] Parameters(GSOCharacterFamily row, BigInteger q, IReadOnlyList<BigInteger> exponents)
    {
        ArgumentNullException.ThrowIfNull(exponents);
        SelectorFields.OddResidue(q, QMod4);
        var copy = exponents.ToArray();
        if (copy.Length != row.Inputs.Count)
            throw new ArgumentException("Supply every free determinant exponent and omega last.", nameof(exponents));
        orthogonal.ValidateParameters(row.Orthogonal.Id, q, new ArraySegment<BigInteger>(copy, 0, row.Orbits.Count));
        return copy;
    }
    private static BigInteger Count(GSOCharacterFamily row, BigInteger q) => FamilyCount.Evaluate(q, row.Multiplicity,
        row.Capacities.Select(c => (c.Required, c.Available)));

    private IEnumerable<GSOCharacterFamily> Enumerate(FamilyIdentity identity)
    {
        using var source = orthogonal.Families.GetEnumerator();
        var index = 0;
        while (source.MoveNext())
        {
            var row = source.Current;
            if (row.Constituent == 0)
            {
                if (!source.MoveNext() || source.Current.Constituent != 1)
                    throw new ArithmeticException("The native SO Clifford pair must have ordered constituents.");
                yield return new(identity, index++, [row, source.Current], GSOExtension.Induced);
            }
            else
            {
                if (row.Constituent != null) throw new ArithmeticException("A negative SO constituent requires its positive partner.");
                yield return new(identity, index++, [row], GSOExtension.Marked);
                yield return new(identity, index++, [row], GSOExtension.QuadraticTwist);
            }
        }
    }
}
