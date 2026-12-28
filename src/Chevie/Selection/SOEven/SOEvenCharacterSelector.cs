using System.Numerics;

namespace Chevie;

public static partial class OrdinaryCharacterSelector
{
    /// <summary>Opens ordinary families of the SO±(2n, q) vector group over an odd-field residue branch.</summary>
    /// <param name="rank">Lie rank n, at least two.</param>
    /// <param name="wittSign">+1 for split or −1 for nonsplit.</param>
    /// <param name="qMod4">Required residue 1 or 3 of q modulo four.</param>
    /// <param name="maximumTerms">Positive budget for a complete native expansion, independent of page size.</param>
    public static SOEvenCharacterSelector SOEven(int rank, int wittSign = 1, int qMod4 = 1, int maximumTerms = 100_000) =>
        new(rank, wittSign, qMod4, maximumTerms);
}

/// <summary>Common ordinary selection for proper even SO with intrinsically marked classes.</summary>
/// <remarks>IDs replay within the same version, dimension, Witt form, field residue and side.
/// A complete expression, its pages and specializations share the last prepared pair.</remarks>
public sealed class SOEvenCharacterSelector
{
    private readonly SOEvenCharacterCatalog rows;
    private readonly FamilyStream<SOEvenClassFamily> columns;
    private readonly string columnPrefix;
    private readonly int maximumTerms;
    private readonly LastExpression<(string Row, string Column), SOEvenSelectedExpression> previous = new();
    /// <summary>Lie rank n.</summary>
    public int Rank { get; }
    /// <summary>Defining dimension 2n.</summary>
    public int Dimension => 2 * Rank;
    /// <summary>+1 for split or −1 for nonsplit.</summary>
    public int WittSign { get; }
    /// <summary>Required odd residue of q modulo four.</summary>
    public int QMod4 { get; }
    /// <summary>Order of the rational SO group as a polynomial in q.</summary>
    public LaurentPolynomial GroupOrder => rows.GroupOrder;

    internal SOEvenCharacterSelector(int rank, int wittSign, int qMod4, int maximumTerms)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(rank, 2);
        ArgumentOutOfRangeException.ThrowIfLessThan(maximumTerms, 1);
        if (qMod4 is not (1 or 3)) throw new ArgumentOutOfRangeException(nameof(qMod4));
        (Rank, WittSign, QMod4, this.maximumTerms) = (rank, wittSign, qMod4, maximumTerms);
        var dimension = checked(2 * rank);
        var identity = new FamilyIdentity(new Dictionary<string, object> {
            ["kind"] = "orthogonal", ["group"] = "SO", ["dimension"] = dimension,
            ["form"] = wittSign == 1 ? "split" : "nonsplit", ["characteristic"] = 0, ["qMod4"] = qMod4
        }, "SO");
        rows = new(dimension, wittSign, maximumTerms, identity);
        var classes = new SOEvenClassCatalog(dimension, wittSign);
        columnPrefix = identity.Prefix("class");
        columns = new(classes.Replay().Select((c, i) => new SOEvenClassFamily(identity, i, c)));
    }

    /// <summary>Pages dual families, including exact degrees, component marks and free input moduli.</summary>
    /// <param name="offset">Zero-based family index, or a preceding page's NextOffset.</param>
    /// <param name="limit">Positive page size. The default is 32.</param>
    public OrdinaryPage<SOEvenCharacterFamily> Characters(int offset = 0, int limit = 32) => rows.Characters(offset, limit);
    /// <summary>Pages compressed class families with their intrinsic connected representatives.</summary>
    /// <param name="offset">Zero-based family index, or a preceding page's NextOffset.</param>
    /// <param name="limit">Positive page size. The default is 32.</param>
    public OrdinaryPage<SOEvenClassFamily> Classes(int offset = 0, int limit = 32) => columns.Page(offset, limit, static c => c);
    private SOEvenClassFamily Column(string id) => columns.Lookup(id, columnPrefix, static c => c.Id);

    /// <summary>Tests the odd prime-power and residue condition. Non-prime-powers are rejected.</summary>
    public bool Admits(BigInteger fieldSize)
    {
        var field = PrimePower.Validate(fieldSize);
        return !field.Characteristic.IsEven && fieldSize % 4 == QMod4;
    }

    internal static void CheckField(BigInteger fieldSize, int residue)
    {
        ReciprocalFamilySelector.ValidateField(fieldSize);
        if (fieldSize % 4 != residue)
            throw new ArgumentOutOfRangeException(nameof(fieldSize), "The field is outside the selected residue branch.");
    }

    /// <summary>Counts a selected family at an arbitrary-precision field size on this branch.</summary>
    /// <param name="id">Either a character or a class ID from this selector.</param>
    /// <param name="fieldSize">Odd prime power satisfying QMod4, with no characteristic bound for counting.</param>
    /// <returns>Zero when the required distinct reciprocal orbits are unavailable.</returns>
    /// <exception cref="ArgumentException">An ID belongs to another scope or side.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The field size is outside this branch.</exception>
    public BigInteger Multiplicity(string id, BigInteger fieldSize)
    {
        ArgumentNullException.ThrowIfNull(id);
        ReciprocalFamily family = id.StartsWith(columnPrefix, StringComparison.Ordinal) ? Column(id) : rows.Row(id);
        CheckField(fieldSize, QMod4);
        return FamilyCount.Evaluate(fieldSize, family.Multiplicity,
            family.Capacities.Select(c => (c.Required, c.Available)));
    }

    /// <summary>Prepares a complete exact value from replayable character and class IDs.</summary>
    /// <param name="characterId">A dual-family ID with its component and embedding marks.</param>
    /// <param name="classId">A class-family ID with its intrinsic connected labels and orientation.</param>
    /// <exception cref="ArgumentException">An identifier has a different group, field branch, side or label.</exception>
    /// <exception cref="InvalidOperationException">The complete expansion exceeds maximumTerms.</exception>
    public SOEvenSelectedExpression Expression(string characterId, string classId)
    {
        var row = rows.Row(characterId);
        var column = Column(classId);
        return previous.Get((row.Id, column.Id), () => new(row, column, QMod4, maximumTerms));
    }

    /// <summary>Reads a zero-based term window, retaining both families and the field condition even when empty.</summary>
    /// <param name="characterId">Selected dual-family ID.</param>
    /// <param name="classId">Selected class-family ID.</param>
    /// <param name="offset">Zero-based term offset, or the previous page's NextOffset.</param>
    /// <param name="limit">Positive number of terms to return, default 32.</param>
    /// <remarks>The catalog expansion budget applies to the whole sum, independently of this window.</remarks>
    public SOEvenExpressionPage ExpressionPage(string characterId, string classId, int offset = 0, int limit = 32)
    {
        var window = new PageWindow(offset, limit);
        var expression = Expression(characterId, classId);
        return new(expression.Character, expression.Class, QMod4, window.Read(expression.Terms));
    }

    /// <summary>Copies and validates a compressed marked point without preparing a character sum.</summary>
    /// <param name="characterId">Selected dual-family ID.</param>
    /// <param name="classId">Selected class-family ID.</param>
    /// <param name="fieldSize">Odd prime power on this residue branch, with characteristic at most 2^53 − 1.</param>
    /// <param name="eigenvalues">Exactly the class names x1, x2, … with supplied rational turns.</param>
    /// <param name="exponents">One integer per free dual factor in k1, k2, … order.</param>
    /// <returns>An immutable snapshot retaining the declared orbit order and proper class frame.</returns>
    public SOEvenRepresentative Representative(string characterId, string classId, BigInteger fieldSize,
        IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents)
    {
        CheckField(fieldSize, QMod4);
        return new(rows.Row(characterId), Column(classId), fieldSize, eigenvalues, exponents);
    }

    /// <summary>Checks both marked domains and evaluates the complete selected expression exactly.</summary>
    /// <param name="characterId">Selected dual-family ID.</param>
    /// <param name="classId">Selected class-family ID.</param>
    /// <param name="fieldSize">Odd prime power on this branch, with characteristic at most 2^53 − 1.</param>
    /// <param name="eigenvalues">Named rational turns modulo one for the class's free inputs.</param>
    /// <param name="exponents">Ordered integer exponents of the free dual factors.</param>
    /// <returns>The positive degree, exact cyclotomic value and complete ordered contributions.</returns>
    /// <exception cref="OverflowException">A reduced cyclotomic conductor exceeds Int32.</exception>
    public (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Specialize(
        string characterId, string classId, BigInteger fieldSize,
        IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents) =>
        Expression(characterId, classId).Specialize(fieldSize, eigenvalues, exponents);

    /// <summary>Replays an immutable marked representative and evaluates all terms of its selected pair.</summary>
    /// <param name="point">A validated snapshot from this selector or an identical reopened selector.</param>
    /// <returns>The complete value, independent of any previously requested term window.</returns>
    public (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Specialize(SOEvenRepresentative point)
    {
        ArgumentNullException.ThrowIfNull(point);
        return Specialize(point.Character.Id, point.Class.Id, point.FieldSize, point.Eigenvalues, point.Exponents);
    }
}
