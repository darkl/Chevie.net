using System.Numerics;

namespace Chevie;

/// <summary>Rational adjoint PSO±(2n,q) class families for odd q and n ≥ 2.</summary>
/// <remarks>The group is GSO(q)/F_q^×. Filtering to square multipliers selects
/// classes inside the index-two image SO(q)/{±I}, retaining adjoint conjugacy.</remarks>
public sealed class PSOClassCatalog
{
    private readonly GSOClassCatalog source;
    private readonly FamilyStream<PSOClassFamily> all, selected;
    private readonly Lazy<LaurentPolynomial> count, order;
    internal string Prefix { get; }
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
    public IEnumerable<PSOClassFamily> ClassTypes => selected.Replay();
    /// <summary>Total rational class count polynomial in the selected scope.</summary>
    public LaurentPolynomial ClassCountFormula => count.Value;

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
        Prefix = identity.Prefix("class");
        all = shared ?? new(PSOClassFamily.Enumerate(identity, source.AllFamilies()));
        selected = branch == null && !semisimple ? all : new(all.Replay().Where(f => Contains(f.Class.Lift)));
        order = new(() => source.GroupOrder.DivideExact(LaurentPolynomial.Variable - 1));
        count = new(() => ClassTypes.Aggregate(LaurentPolynomial.Zero, (sum, f) => sum + f.Multiplicity));
    }

    internal PSOClassCatalog Filter(MultiplierSquareClass? branch, bool semisimple) =>
        branch == null && !semisimple ? this : new(source, all, branch, semisimple);

    private bool Contains(GSOJordanClass c) => (!SemisimpleOnly || c.IsSemisimple) &&
        (MultiplierSquareClass == null || MultiplierSquareClass == c.Catalog.MultiplierSquareClass);

    /// <summary>Pages the selected quotient families in native order.</summary>
    /// <param name="offset">Zero-based filtered offset.</param><param name="limit">Positive page size.</param>
    public OrdinaryPage<PSOClassFamily> Classes(int offset = 0, int limit = 32) => selected.Page(offset, limit, static c => c);

    /// <summary>Replays a native class ID in the selected scope.</summary>
    /// <param name="id">Exact PSO class ID.</param>
    public PSOClassFamily Class(string id)
    {
        var family = all.Lookup(id, Prefix, static f => f.Id);
        if (!Contains(family.Class.Lift)) throw new ArgumentException("The PSO class is outside the selected scope.", nameof(id));
        return family;
    }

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
    public IEnumerable<(PSOClassFamily Family, BigInteger ClassMultiplicity)> Specialize(BigInteger fieldSize)
    {
        source.ValidateField(fieldSize);
        return ClassTypes.Select(f => (Family: f, ClassMultiplicity: f.Class.Count(fieldSize)))
            .Where(x => x.ClassMultiplicity > 0);
    }

    /// <summary>Counts the rational classes in the selected scope.</summary>
    /// <param name="fieldSize">Compatible odd prime power of arbitrary precision.</param>
    public BigInteger ClassCount(BigInteger fieldSize) =>
        Specialize(fieldSize).Aggregate(BigInteger.Zero, (sum, x) => sum + x.ClassMultiplicity);
}
