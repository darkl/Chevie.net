using System.Numerics;

namespace Chevie;

/// <summary>Lazy rational GO±(2n,q) class catalogs at one fixed odd-field multiplier.</summary>
/// <remarks>Both determinant components use the full GO group order and centralizers.
/// <see cref="ClassCount"/> counts classes for one multiplier. <see cref="GOClassFamily.Multiplicity"/>
/// sums over the (q−1)/2 multipliers in the chosen square class. Filters retain native IDs.</remarks>
public sealed partial class GOClassCatalog
{
    private readonly OrthogonalClassView<GOClassFamily> view;
    private readonly GOProfiles profiles;
    private readonly Lazy<LaurentPolynomial> order;
    /// <summary>Even vector dimension, at least two.</summary>
    public int Dimension { get; }
    /// <summary>+1 split or −1 nonsplit.</summary>
    public int WittSign { get; }
    /// <summary>Square class of the one fixed multiplier.</summary>
    public MultiplierSquareClass MultiplierSquareClass { get; }
    /// <summary>Required odd field residue modulo four.</summary>
    public int QMod4 { get; }
    /// <summary>Optional relative determinant filter: +1 proper, −1 improper, or null for both.</summary>
    public int? DeterminantSign { get; }
    /// <summary>Whether every local Jordan partition must be the identity.</summary>
    public bool SemisimpleOnly { get; }
    /// <summary>Order 2(q−1)|SO±(2n,q)| of full GO, independently of filters.</summary>
    public LaurentPolynomial GroupOrder => order.Value;
    /// <summary>Reiterable native families in the selected multiplier, determinant and semisimple scope.</summary>
    public IEnumerable<GOClassFamily> ClassTypes => view.Families;
    /// <summary>Exact total number of classes per fixed multiplier on the selected residue.</summary>
    public LaurentPolynomial ClassCountFormula => view.CountFormula;

    /// <summary>Opens a fixed-multiplier class catalog without enumerating eigenvalues or character values.</summary>
    /// <param name="dimension">Even vector dimension at least two; dimension two includes both torus normalizers.</param>
    /// <param name="wittSign">+1 split or −1 nonsplit.</param>
    /// <param name="multiplierSquareClass">Square or nonsquare branch of the base-field multiplier.</param>
    /// <param name="qMod4">Odd residue one or three.</param>
    /// <param name="determinantSign">Optional det(g)/μ^n filter, +1 or −1.</param>
    /// <param name="semisimpleOnly">Retain identity unipotence, preserving IDs in the complete stream.</param>
    public GOClassCatalog(int dimension, int wittSign = 1,
        MultiplierSquareClass multiplierSquareClass = MultiplierSquareClass.Square, int qMod4 = 1,
        int? determinantSign = null, bool semisimpleOnly = false)
    {
        if (dimension < 2 || dimension % 2 != 0) throw new ArgumentOutOfRangeException(nameof(dimension));
        if (wittSign is not (1 or -1)) throw new ArgumentOutOfRangeException(nameof(wittSign));
        if (!Enum.IsDefined(multiplierSquareClass)) throw new ArgumentOutOfRangeException(nameof(multiplierSquareClass));
        if (qMod4 is not (1 or 3)) throw new ArgumentOutOfRangeException(nameof(qMod4));
        if (determinantSign is not (null or 1 or -1)) throw new ArgumentOutOfRangeException(nameof(determinantSign));
        (Dimension, WittSign, MultiplierSquareClass, QMod4, DeterminantSign, SemisimpleOnly) =
            (dimension, wittSign, multiplierSquareClass, qMod4, determinantSign, semisimpleOnly);
        order = new(() => 2 * (LaurentPolynomial.Variable - 1) * OrthogonalBlockChoice.FactorOrder(dimension / 2, wittSign));
        profiles = new(dimension / 2, wittSign);
        var identity = FamilyIdentity.OddOrthogonal("GO", dimension, wittSign, qMod4);
        view = new(identity, QMod4, new(Enumerate(identity)), static f => f.Id,
            static f => f.Class.Domain.FixedMultiplier, f => Contains(f.Class));
    }

    /// <summary>Pages class families in native order, without building group elements.</summary>
    /// <param name="offset">Nonnegative offset in this filtered stream.</param><param name="limit">Positive page size.</param>
    public OrdinaryPage<GOClassFamily> Classes(int offset = 0, int limit = 32) => view.Page(offset, limit);

    /// <summary>Replays a native class ID and checks every selected filter.</summary>
    /// <param name="id">Exact GO class ID in this dimension, Witt form and residue.</param>
    public GOClassFamily Class(string id) => view.Lookup(id);

    /// <summary>Counts the signed non-self-dual trace pool for this multiplier branch.</summary>
    /// <param name="degree">Positive trace degree.</param><param name="sign">+1 split or −1 unitary return.</param>
    public LaurentPolynomial OrbitCount(int degree, int sign) => ReciprocalCounts.OrbitCount(degree, sign, MultiplierSquareClass);

    /// <summary>Streams nonempty families and exact counts at one fixed multiplier.</summary>
    /// <param name="fieldSize">Arbitrary-precision odd prime power on QMod4.</param>
    public IEnumerable<(GOClassFamily Family, BigInteger ClassMultiplicity)> Specialize(BigInteger fieldSize) =>
        view.Specialize(fieldSize);

    /// <summary>Counts classes per fixed multiplier in the selected determinant and unipotent scope.</summary>
    /// <param name="fieldSize">Compatible arbitrary-precision odd prime power.</param>
    public BigInteger ClassCount(BigInteger fieldSize) => view.Count(fieldSize);

    /// <summary>Counts these families over every multiplier in the chosen square class.</summary>
    /// <param name="fieldSize">Compatible arbitrary-precision odd prime power.</param>
    public BigInteger MultiplierBranchClassCount(BigInteger fieldSize) => ClassCount(fieldSize) * (fieldSize - 1) / 2;

    internal FamilyStream<GOClassFamily> AllFamilies => view.All;
    internal void ValidateField(BigInteger fieldSize) => SelectorFields.OddResidue(fieldSize, QMod4);
    private bool Contains(GOJordanClass c) => c.Profile.Branch == MultiplierSquareClass &&
        (DeterminantSign == null || c.DeterminantSign == DeterminantSign) && (!SemisimpleOnly || c.IsSemisimple);

    private IEnumerable<GOClassFamily> Enumerate(FamilyIdentity identity)
    {
        var index = 0;
        GOClassCatalog? other = null;
        foreach (var p in profiles.Enumerate())
        for (var scalarOrder = 1; scalarOrder <= (p.SelfDualFixed ? 2 : 1); scalarOrder++)
        {
            var domain = p.Branch == MultiplierSquareClass ? this :
                other ??= new GOClassCatalog(Dimension, WittSign, p.Branch, QMod4);
            var c = new GOJordanClass(domain, p, scalarOrder);
            if (!c.ClassMultiplicity.IsZero) yield return new(identity, index++, c);
        }
    }
}
