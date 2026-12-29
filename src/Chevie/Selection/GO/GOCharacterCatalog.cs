using System.Numerics;

namespace Chevie;

public static partial class OrdinaryCharacterSelector
{
    /// <summary>Opens even-dimensional GO ordinary catalogs and exact marked values over an odd-field residue.</summary>
    /// <param name="rank">SO Lie rank n, at least two.</param><param name="wittSign">+1 split or −1 nonsplit.</param>
    /// <param name="qMod4">Required odd residue one or three.</param>
    public static GOCharacterCatalog GOEven(int rank, int wittSign = 1, int qMod4 = 1)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(rank, 2);
        return new(checked(2 * rank), wittSign, qMod4);
    }
}

/// <summary>Lazy GO±(2n,q) ordinary character and class selection metadata in odd characteristic.</summary>
/// <remarks>Graph orbits reuse the native GSO catalog. Connected multiplier lifts and
/// determinant extensions retain separate labels and original coordinate relations.</remarks>
public sealed partial class GOCharacterCatalog
{
    private readonly GSOCharacterCatalog proper;
    private readonly FamilyStream<GOCharacterFamily> rows;
    private readonly FamilyStream<GOClassFamily> columns;
    private readonly string rowPrefix, columnPrefix;
    private readonly Lazy<LaurentPolynomial> order;
    /// <summary>Even vector dimension, at least four.</summary>
    public int Dimension => proper.Dimension;
    /// <summary>SO Lie rank n.</summary>
    public int Rank => proper.Rank;
    /// <summary>+1 split or −1 nonsplit.</summary>
    public int WittSign => proper.WittSign;
    /// <summary>Required odd residue modulo four.</summary>
    public int QMod4 => proper.QMod4;
    /// <summary>Order 2(q−1)|SO±(2n,q)| of full GO.</summary>
    public LaurentPolynomial GroupOrder => order.Value;

    /// <summary>Opens native Clifford families without choosing eigenvalues or expanding values.</summary>
    /// <param name="dimension">Even vector dimension at least four; the source plane ordinary selector is separate.</param>
    /// <param name="wittSign">+1 split or −1 nonsplit.</param><param name="qMod4">Odd residue one or three.</param>
    public GOCharacterCatalog(int dimension, int wittSign = 1, int qMod4 = 1)
    {
        proper = new(dimension, wittSign, qMod4);
        order = new(() => 2 * proper.GroupOrder);
        var identity = FamilyIdentity.OddOrthogonal("GO", dimension, wittSign, qMod4);
        rowPrefix = identity.Prefix("character"); columnPrefix = identity.Prefix("class");
        rows = new(GOCliffordFamilies.Enumerate(proper, identity));
        ClassSource = new(dimension, wittSign, qMod4: qMod4);
        columns = ClassSource.AllFamilies;
    }

    /// <summary>Pages exact native ordinary families in connected-lift and outer-extension order.</summary>
    /// <param name="offset">Nonnegative family offset or preceding NextOffset.</param><param name="limit">Positive page size.</param>
    public OrdinaryPage<GOCharacterFamily> Characters(int offset = 0, int limit = 32) => rows.Page(offset, limit, static r => r);
    /// <summary>Replays a native character ID within this dimension, form and residue.</summary>
    /// <param name="id">Exact GO character ID.</param>
    public GOCharacterFamily Character(string id) => rows.Lookup(id, rowPrefix, static r => r.Id);
    /// <summary>Pages the shared GO class stream across both multipliers and determinant components.</summary>
    /// <param name="offset">Nonnegative class offset.</param><param name="limit">Positive page size.</param>
    public OrdinaryPage<GOClassFamily> Classes(int offset = 0, int limit = 32) => columns.Page(offset, limit, static c => c);
    /// <summary>Replays an exact native class ID in this vector frame and residue.</summary>
    /// <param name="id">Exact GO class ID.</param>
    public GOClassFamily Class(string id) => columns.Lookup(id, columnPrefix, static c => c.Id);
    /// <summary>Opens the existing fixed-multiplier class catalog with optional component and semisimple filters.</summary>
    /// <param name="multiplierSquareClass">Square or nonsquare multiplier.</param>
    /// <param name="determinantSign">+1 proper, −1 improper, or null for both.</param><param name="semisimpleOnly">Retain identity unipotence.</param>
    public GOClassCatalog ClassCatalog(MultiplierSquareClass multiplierSquareClass = MultiplierSquareClass.Square,
        int? determinantSign = null, bool semisimpleOnly = false) =>
        new(Dimension, WittSign, multiplierSquareClass, QMod4, determinantSign, semisimpleOnly);
    /// <summary>Tests the exact prime-power and odd-residue conditions independently of marked characteristic bounds.</summary>
    /// <param name="fieldSize">Arbitrary-precision field-size candidate.</param>
    public bool Admits(BigInteger fieldSize) => SelectorFields.AdmitsOddResidue(fieldSize, QMod4);

    /// <summary>Counts a selected ordinary or class family with its compressed multiplier parameters.</summary>
    /// <param name="id">Native character or class ID.</param><param name="fieldSize">Compatible arbitrary-precision odd prime power.</param>
    public BigInteger Multiplicity(string id, BigInteger fieldSize)
    {
        ArgumentNullException.ThrowIfNull(id);
        SelectorFields.OddResidue(fieldSize, QMod4);
        if (!id.StartsWith(columnPrefix, StringComparison.Ordinal)) return Count(Character(id), fieldSize);
        var c = Class(id);
        return FamilyCount.Evaluate(fieldSize, c.Multiplicity, c.Class.OrbitCapacities.Select(x => (x.Required, x.Available)));
    }
    /// <summary>Counts all GO irreducibles through the native graph families and exact orbit capacities.</summary>
    /// <param name="fieldSize">Compatible arbitrary-precision odd prime power.</param>
    public BigInteger CharacterCount(BigInteger fieldSize)
    {
        SelectorFields.OddResidue(fieldSize, QMod4);
        return rows.Replay().Aggregate(BigInteger.Zero, (sum, r) => sum + Count(r, fieldSize));
    }
    /// <summary>Counts all full GO rational classes across all multiplier and determinant branches.</summary>
    /// <param name="fieldSize">Compatible arbitrary-precision odd prime power.</param>
    public BigInteger ClassCount(BigInteger fieldSize)
    {
        SelectorFields.OddResidue(fieldSize, QMod4);
        return columns.Replay().Aggregate(BigInteger.Zero, (sum, c) => sum +
            FamilyCount.Evaluate(fieldSize, c.Multiplicity, c.Class.OrbitCapacities.Select(x => (x.Required, x.Available))));
    }
    /// <summary>Validates every full, disjoint determinant orbit and the original multiplier start.</summary>
    /// <param name="id">Native GO character ID.</param>
    /// <param name="fieldSize">Compatible odd prime power; marked characteristic at most 2⁵³−1.</param>
    /// <param name="exponents">Unreduced determinant starts and omega in Inputs order.</param>
    public void ValidateParameters(string id, BigInteger fieldSize, IReadOnlyList<BigInteger> exponents) =>
        _ = Parameters(Character(id), fieldSize, exponents);

    /// <summary>Copies and validates original character marks without preparing a class value.</summary>
    /// <param name="id">Native GO character ID.</param>
    /// <param name="fieldSize">Compatible odd prime power; marked characteristic at most 2⁵³−1.</param>
    /// <param name="exponents">Original determinant and omega starts.</param>
    public GOCharacterRepresentative Representative(string id, BigInteger fieldSize, IReadOnlyList<BigInteger> exponents)
    {
        var row = Character(id);
        return new(row, fieldSize, Parameters(row, fieldSize, exponents));
    }
    /// <summary>Replays a copied marked character in an identical reopened catalog.</summary>
    /// <param name="point">Character-side snapshot preserving its original exponents and Clifford choices.</param>
    public GOCharacterRepresentative Representative(GOCharacterRepresentative point)
    {
        ArgumentNullException.ThrowIfNull(point);
        return Representative(point.Character.Id, point.FieldSize, point.Exponents);
    }

    internal BigInteger[] Parameters(GOCharacterFamily row, BigInteger q, IReadOnlyList<BigInteger> exponents) =>
        proper.Parameters(row.Connected, q, exponents);

    internal IEnumerable<GOCharacterFamily> Families => rows.Replay();
    internal GOClassCatalog ClassSource { get; }

    private static BigInteger Count(GOCharacterFamily row, BigInteger q) => FamilyCount.Evaluate(q, row.Multiplicity,
        row.Capacities.Select(c => (c.Required, c.Available)));
}
