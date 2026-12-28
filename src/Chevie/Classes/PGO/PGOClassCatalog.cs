using System.Numerics;

namespace Chevie;

/// <summary>Lazy full rational PGO±(2n,q) class families for n ≥ 2 in odd characteristic.</summary>
/// <remarks>Both multiplier square classes occur in GO(q)/F_q^×. The finite image O(q)/{±I}
/// occupies the square branch. Filters preserve the IDs of the complete catalog.</remarks>
public sealed class PGOClassCatalog
{
    private readonly GOClassCatalog source;
    private readonly FamilyStream<PGOClassFamily> all, selected;
    private readonly Lazy<LaurentPolynomial> count, order;
    internal string Prefix { get; }
    /// <summary>Dimension of the covering vector space.</summary>
    public int Dimension => source.Dimension;
    /// <summary>+1 split or −1 nonsplit.</summary>
    public int WittSign => source.WittSign;
    /// <summary>Required odd residue modulo four.</summary>
    public int QMod4 => source.QMod4;
    /// <summary>Optional multiplier branch of the lifts.</summary>
    public MultiplierSquareClass? MultiplierSquareClass { get; }
    /// <summary>Optional relative determinant, +1 proper or −1 outer.</summary>
    public int? DeterminantSign { get; }
    /// <summary>Whether the catalog retains only semisimple classes.</summary>
    public bool SemisimpleOnly { get; }
    /// <summary>Order 2|SO±(2n,q)| of the full rational scalar quotient.</summary>
    public LaurentPolynomial GroupOrder => order.Value;
    /// <summary>Reiterable native families in the selected scope.</summary>
    public IEnumerable<PGOClassFamily> ClassTypes => selected.Replay();
    /// <summary>Sum of the selected quotient multiplicities on this residue branch.</summary>
    public LaurentPolynomial ClassCountFormula => count.Value;

    /// <summary>Opens a projective class catalog over the marked GO vector frame.</summary>
    /// <param name="dimension">Even dimension at least four.</param><param name="wittSign">+1 split or −1 nonsplit.</param>
    /// <param name="qMod4">Required odd residue one or three.</param>
    /// <param name="multiplierSquareClass">Optional square or nonsquare branch.</param>
    /// <param name="determinantSign">Optional relative determinant +1 or −1.</param>
    /// <param name="semisimpleOnly">Retain only identity unipotent factors.</param>
    public PGOClassCatalog(int dimension, int wittSign = 1, int qMod4 = 1,
        MultiplierSquareClass? multiplierSquareClass = null, int? determinantSign = null, bool semisimpleOnly = false)
        : this(new GOClassCatalog(dimension, wittSign, qMod4: qMod4), null, multiplierSquareClass, determinantSign, semisimpleOnly) { }

    internal PGOClassCatalog(GOClassCatalog source, FamilyStream<PGOClassFamily>? shared = null,
        MultiplierSquareClass? multiplierSquareClass = null, int? determinantSign = null, bool semisimpleOnly = false)
    {
        SOEvenJordanClass.ValidateGroup(source.Dimension, source.WittSign);
        if (multiplierSquareClass is { } branch && !Enum.IsDefined(branch))
            throw new ArgumentOutOfRangeException(nameof(multiplierSquareClass));
        if (determinantSign is not (null or 1 or -1)) throw new ArgumentOutOfRangeException(nameof(determinantSign));
        this.source = source;
        (MultiplierSquareClass, DeterminantSign, SemisimpleOnly) = (multiplierSquareClass, determinantSign, semisimpleOnly);
        var identity = FamilyIdentity.OddOrthogonal("PGO", Dimension, WittSign, QMod4);
        Prefix = identity.Prefix("class");
        all = shared ?? new(source.AllFamilies().Select((lift, index) => new PGOClassFamily(identity, index, lift)));
        selected = multiplierSquareClass == null && determinantSign == null && !semisimpleOnly ? all :
            new(all.Replay().Where(c => Contains(c.Lift.Class)));
        order = new(() => source.GroupOrder.DivideExact(LaurentPolynomial.Variable - 1));
        count = new(() => ClassTypes.Aggregate(LaurentPolynomial.Zero, (sum, f) => sum + f.Multiplicity));
    }

    internal PGOClassCatalog Filter(MultiplierSquareClass? branch, int? component, bool semisimple) =>
        branch == null && component == null && !semisimple ? this : new(source, all, branch, component, semisimple);

    private bool Contains(GOJordanClass lift) =>
        (MultiplierSquareClass == null || MultiplierSquareClass == lift.Catalog.MultiplierSquareClass) &&
        (DeterminantSign == null || DeterminantSign == lift.DeterminantSign) && (!SemisimpleOnly || lift.IsSemisimple);

    /// <summary>Pages the selected families in the order of their canonical GO lifts.</summary>
    /// <param name="offset">Zero-based filtered offset.</param><param name="limit">Positive page size.</param>
    public OrdinaryPage<PGOClassFamily> Classes(int offset = 0, int limit = 32) => selected.Page(offset, limit, static c => c);

    /// <summary>Replays a projective class ID, checking all frame and filter marks.</summary>
    /// <param name="id">Exact native PGO class ID.</param>
    public PGOClassFamily Class(string id)
    {
        var family = all.Lookup(id, Prefix, static f => f.Id);
        if (!Contains(family.Lift.Class)) throw new ArgumentException("The PGO class is outside the selected scope.", nameof(id));
        return family;
    }

    /// <summary>Projects a supplied canonical GO profile without searching the class stream.</summary>
    /// <param name="lift">GO profile in the same dimension, form, residue and selected scope.</param>
    public PGOJordanClass ClassInfo(GOJordanClass lift)
    {
        ArgumentNullException.ThrowIfNull(lift);
        if (lift.Catalog.Dimension != Dimension || lift.Catalog.WittSign != WittSign ||
            lift.Catalog.QMod4 != QMod4 || !Contains(lift))
            throw new ArgumentException("The GO lift belongs to a different frame or class scope.", nameof(lift));
        return new(lift);
    }

    /// <summary>Streams realized families and their exact quotient multiplicities.</summary>
    /// <param name="fieldSize">Arbitrary-precision compatible odd prime power.</param>
    public IEnumerable<(PGOClassFamily Family, BigInteger ClassMultiplicity)> Specialize(BigInteger fieldSize)
    {
        SelectorFields.OddResidue(fieldSize, QMod4);
        return ClassTypes.Select(f => (Family: f, ClassMultiplicity: f.Class.Count(fieldSize)))
            .Where(x => x.ClassMultiplicity > 0);
    }

    /// <summary>Counts the rational classes in the selected scope.</summary>
    /// <param name="fieldSize">Arbitrary-precision compatible odd prime power.</param>
    public BigInteger ClassCount(BigInteger fieldSize) =>
        Specialize(fieldSize).Aggregate(BigInteger.Zero, (sum, x) => sum + x.ClassMultiplicity);
}
