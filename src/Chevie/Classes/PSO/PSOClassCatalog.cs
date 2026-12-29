using System.Numerics;

namespace Chevie;

/// <summary>Rational adjoint PSO±(2n,q) class families for odd q and n ≥ 2.</summary>
/// <remarks>The group is GSO(q)/F_q^×. Filtering to square multipliers selects
/// classes inside the index-two image SO(q)/{±I}, retaining adjoint conjugacy.
/// Use <see cref="OrdinaryCharacterSelector.PSOImageEven"/> for conjugacy within the image.
/// Page offsets refer to the filtered sequence and IDs refer to the complete catalog.</remarks>
public sealed class PSOClassCatalog
{
    private readonly GSOClassCatalog source;
    private readonly OrthogonalClassView<PSOClassFamily> view;
    private readonly Lazy<LaurentPolynomial> order;
    internal string Prefix => view.Prefix;
    /// <summary>Even dimension of the covering vector space.</summary>
    public int Dimension => source.Dimension;
    /// <summary>+1 split or −1 nonsplit.</summary>
    public int WittSign => source.WittSign;
    /// <summary>Required odd residue modulo four.</summary>
    public int QMod4 => source.QMod4;
    /// <summary>Optional multiplier square class of the lifts.</summary>
    public MultiplierSquareClass? MultiplierSquareClass { get; }
    /// <summary>Whether only semisimple classes are included.</summary>
    public bool SemisimpleOnly { get; }
    /// <summary>Order |SO±(2n,q)| of the rational adjoint group.</summary>
    public LaurentPolynomial GroupOrder => order.Value;
    /// <summary>Native class families in the selected scope, preserving unfiltered IDs.</summary>
    public IEnumerable<PSOClassFamily> ClassTypes => view.Families;
    /// <summary>Total rational class count polynomial in the selected scope.</summary>
    public LaurentPolynomial ClassCountFormula => view.CountFormula;

    /// <summary>Opens an adjoint catalog without enumerating eigenvalues.</summary>
    /// <param name="dimension">Even dimension at least four.</param><param name="wittSign">+1 split or −1 nonsplit.</param>
    /// <param name="qMod4">Required odd residue one or three.</param>
    /// <param name="multiplierSquareClass">Optional square or nonsquare branch.</param>
    /// <param name="semisimpleOnly">Require the identity on every unipotent factor.</param>
    public PSOClassCatalog(int dimension, int wittSign = 1, int qMod4 = 1,
        MultiplierSquareClass? multiplierSquareClass = null, bool semisimpleOnly = false)
        : this(new GSOClassCatalog(dimension, wittSign, qMod4: qMod4), null, multiplierSquareClass, semisimpleOnly) { }

    internal PSOClassCatalog(GSOClassCatalog source, FamilyStream<PSOClassFamily>? shared = null,
        MultiplierSquareClass? branch = null, bool semisimple = false)
    {
        if (branch.HasValue && !Enum.IsDefined(branch.Value)) throw new ArgumentOutOfRangeException(nameof(branch));
        (this.source, MultiplierSquareClass, SemisimpleOnly) = (source, branch, semisimple);
        var identity = FamilyIdentity.OddOrthogonal("PSO", Dimension, WittSign, QMod4);
        var all = shared ?? new(PSOClassFamily.Enumerate(identity, source.AllFamilies.Replay()));
        view = new(identity, QMod4, all, static f => f.Id, static f => f.Lift.Class.Domain.Projective,
            branch == null && !semisimple ? null : f => Contains(f.Lift.Class));
        order = new(() => source.GroupOrder.DivideExact(LaurentPolynomial.Variable - 1));
    }

    internal PSOClassCatalog Filter(MultiplierSquareClass? branch, bool semisimple) =>
        branch == null && !semisimple ? this : new(source, view.All, branch, semisimple);

    private bool Contains(GSOJordanClass c) => (!SemisimpleOnly || c.IsSemisimple) &&
        (MultiplierSquareClass == null || MultiplierSquareClass == c.Catalog.MultiplierSquareClass);

    /// <summary>Pages the selected quotient families in native order.</summary>
    /// <param name="offset">Zero-based filtered offset.</param><param name="limit">Positive page size.</param>
    public OrdinaryPage<PSOClassFamily> Classes(int offset = 0, int limit = 32) => view.Page(offset, limit);

    /// <summary>Replays a native class ID in the selected scope.</summary>
    /// <param name="id">Exact PSO class ID.</param>
    public PSOClassFamily Class(string id) => view.Lookup(id);

    /// <summary>Projects an individual GSO profile while recording its original proper orientation.</summary>
    /// <param name="lift">GSO profile in this dimension, Witt form, field residue and selected scope.</param>
    public PSOJordanClass ClassInfo(GSOJordanClass lift)
    {
        ArgumentNullException.ThrowIfNull(lift);
        if (lift.Catalog.Dimension != Dimension || lift.Catalog.WittSign != WittSign ||
            lift.Catalog.QMod4 != QMod4 || !Contains(lift))
            throw new ArgumentException("The GSO lift belongs to another frame or class scope.", nameof(lift));
        return new(lift);
    }

    /// <summary>Streams the nonempty adjoint families and their exact realized multiplicities.</summary>
    /// <param name="fieldSize">Arbitrary-precision compatible odd prime power.</param>
    public IEnumerable<(PSOClassFamily Family, BigInteger ClassMultiplicity)> Specialize(BigInteger fieldSize) =>
        view.Specialize(fieldSize);

    /// <summary>Counts the rational classes in the selected scope.</summary>
    /// <param name="fieldSize">Compatible odd prime power of arbitrary precision.</param>
    public BigInteger ClassCount(BigInteger fieldSize) => view.Count(fieldSize);
}
