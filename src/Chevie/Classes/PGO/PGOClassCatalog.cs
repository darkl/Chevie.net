using System.Numerics;

namespace Chevie;

/// <summary>Lazy full rational PGO±(2n,q) class families for n ≥ 2 in odd characteristic.</summary>
/// <remarks>Both multiplier square classes occur in GO(q)/F_q^×. The finite image O(q)/{±I}
/// occupies the square branch. A filter changes page offsets while retaining PGO conjugacy.
/// Class IDs follow the complete catalog and replay only within the selected scope.</remarks>
public sealed class PGOClassCatalog
{
    private readonly GOClassCatalog source;
    private readonly OrthogonalClassView<PGOClassFamily> view;
    private readonly Lazy<LaurentPolynomial> order;
    internal string Prefix => view.Prefix;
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
    public IEnumerable<PGOClassFamily> ClassTypes => view.Families;
    /// <summary>Sum of the selected quotient multiplicities on this residue branch.</summary>
    public LaurentPolynomial ClassCountFormula => view.CountFormula;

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
        var all = shared ?? new(source.AllFamilies.Replay().Select((lift, index) => new PGOClassFamily(identity, index, lift)));
        view = new(identity, QMod4, all, static f => f.Id, static f => f.Lift.Class.Domain.Projective,
            multiplierSquareClass == null && determinantSign == null && !semisimpleOnly ? null : f => Contains(f.Lift.Class));
        order = new(() => source.GroupOrder.DivideExact(LaurentPolynomial.Variable - 1));
    }

    internal PGOClassCatalog Filter(MultiplierSquareClass? branch, int? component, bool semisimple) =>
        branch == null && component == null && !semisimple ? this : new(source, view.All, branch, component, semisimple);

    private bool Contains(GOJordanClass lift) =>
        (MultiplierSquareClass == null || MultiplierSquareClass == lift.Catalog.MultiplierSquareClass) &&
        (DeterminantSign == null || DeterminantSign == lift.DeterminantSign) && (!SemisimpleOnly || lift.IsSemisimple);

    /// <summary>Pages the selected families in the order of their canonical GO lifts.</summary>
    /// <param name="offset">Zero-based filtered offset.</param><param name="limit">Positive page size.</param>
    public OrdinaryPage<PGOClassFamily> Classes(int offset = 0, int limit = 32) => view.Page(offset, limit);

    /// <summary>Replays a projective class ID, checking all frame and filter marks.</summary>
    /// <param name="id">Exact native PGO class ID.</param>
    public PGOClassFamily Class(string id) => view.Lookup(id);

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
    public IEnumerable<(PGOClassFamily Family, BigInteger ClassMultiplicity)> Specialize(BigInteger fieldSize) =>
        view.Specialize(fieldSize);

    /// <summary>Counts the rational classes in the selected scope.</summary>
    /// <param name="fieldSize">Arbitrary-precision compatible odd prime power.</param>
    public BigInteger ClassCount(BigInteger fieldSize) => view.Count(fieldSize);
}
