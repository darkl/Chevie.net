using System.Numerics;

namespace Chevie;

/// <summary>Lazy fixed-multiplier GSO±(2n,q) rational Jordan catalogs in odd characteristic.</summary>
/// <remarks>Both Witt forms use one marked square root c of μ. <see cref="ClassCount"/> counts
/// classes for one multiplier. <see cref="GSOClassFamily.Multiplicity"/> includes all (q−1)/2
/// multipliers in the selected square class.
/// Class IDs retain the common GSO selector's full native ordering, including after branch or scope filtering.</remarks>
public sealed class GSOClassCatalog
{
    private readonly OrthogonalClassView<GSOClassFamily> view;
    private readonly GSOProfiles profiles;
    private readonly Lazy<LaurentPolynomial> order;
    /// <summary>Even defining dimension, at least four.</summary>
    public int Dimension { get; }
    /// <summary>+1 for split and −1 for nonsplit.</summary>
    public int WittSign { get; }
    /// <summary>Square class of the one fixed multiplier.</summary>
    public MultiplierSquareClass MultiplierSquareClass { get; }
    /// <summary>Required odd residue modulo four, one or three.</summary>
    public int QMod4 { get; }
    /// <summary>Whether the stream retains only identity unipotence.</summary>
    public bool SemisimpleOnly { get; }
    /// <summary>Order (q−1)|SO±(2n,q)| of the full proper similitude group.</summary>
    public LaurentPolynomial GroupOrder => order.Value;
    /// <summary>Reiterable native class families in this multiplier branch and scope.</summary>
    public IEnumerable<GSOClassFamily> ClassTypes => view.Families;
    /// <summary>Total class-count polynomial per one fixed multiplier, with the residue already selected.</summary>
    public LaurentPolynomial ClassCountFormula => view.CountFormula;

    /// <summary>Opens an odd-field catalog without choosing eigenvalues or enumerating classes.</summary>
    /// <param name="dimension">Even vector dimension at least four.</param><param name="wittSign">+1 split or −1 nonsplit.</param>
    /// <param name="multiplierSquareClass">Square or nonsquare branch of μ.</param><param name="qMod4">Odd residue one or three.</param>
    /// <param name="semisimpleOnly">Retain identity unipotence while preserving original class IDs.</param>
    public GSOClassCatalog(int dimension, int wittSign = 1,
        MultiplierSquareClass multiplierSquareClass = MultiplierSquareClass.Square, int qMod4 = 1,
        bool semisimpleOnly = false)
    {
        SOEvenJordanClass.ValidateGroup(dimension, wittSign);
        if (!Enum.IsDefined(multiplierSquareClass)) throw new ArgumentOutOfRangeException(nameof(multiplierSquareClass));
        if (qMod4 is not (1 or 3)) throw new ArgumentOutOfRangeException(nameof(qMod4));
        (Dimension, WittSign, MultiplierSquareClass, QMod4, SemisimpleOnly) =
            (dimension, wittSign, multiplierSquareClass, qMod4, semisimpleOnly);
        order = new(() => (LaurentPolynomial.Variable - 1) * OrthogonalBlockChoice.FactorOrder(dimension / 2, wittSign));
        profiles = new(dimension / 2, wittSign);
        var identity = FamilyIdentity.OddOrthogonal("GSO", dimension, wittSign, qMod4);
        view = new(identity, QMod4, new(Enumerate(identity)), static f => f.Id,
            static f => f.Class.Domain.FixedMultiplier, f => Contains(f.Class));
    }

    /// <summary>Pages native families without constructing group elements or character values.</summary>
    /// <param name="offset">Nonnegative offset in this filtered stream.</param><param name="limit">Positive page size.</param>
    public OrdinaryPage<GSOClassFamily> Classes(int offset = 0, int limit = 32) => view.Page(offset, limit);

    /// <summary>Replays a native GSO class ID and checks this branch and semisimple scope.</summary>
    /// <param name="id">Exact ID from a compatible GSO dimension, form and odd residue.</param>
    public GSOClassFamily Class(string id) => view.Lookup(id);

    /// <summary>Normalizes a supplied SO isometry profile for a square-multiplier class g=c h.</summary>
    /// <param name="orthogonal">An intrinsically marked SO class in this dimension and Witt form.</param>
    /// <param name="fullScalarOrder">One or two, the declared scalar stabilizer in full GO.</param>
    /// <remarks>No catalog traversal is needed. The simultaneous diagonal orbit and root-label tuple are normalized;
    /// the supplied proper orientation is retained.</remarks>
    public GSOJordanClass ClassInfo(SOEvenJordanClass orthogonal, int fullScalarOrder = 1)
    {
        ArgumentNullException.ThrowIfNull(orthogonal);
        if (MultiplierSquareClass != MultiplierSquareClass.Square || orthogonal.Dimension != Dimension || orthogonal.WittSign != WittSign)
            throw new ArgumentException("A square class requires a compatible SO isometry.", nameof(orthogonal));
        var primary = orthogonal.Primary.Select(p => p.Block).ToArray();
        return Checked(new(this, profiles.Square(primary, orthogonal.Positive?.Choice, orthogonal.Negative?.Choice),
            fullScalarOrder, orthogonal.Orientation));
    }

    /// <summary>Normalizes nonsquare primaries of g and its optional even-dimensional quadratic return.</summary>
    /// <param name="primary">Distinct decorated trace orbits for x↦μ/x.</param>
    /// <param name="exchanged">One SO return over F_(q²), of half the remaining rank.</param>
    /// <param name="fullScalarOrder">One or two, the scalar stabilizer in full GO.</param>
    /// <param name="orientation">Even or odd in the frame with c first on each exchanged pair.</param>
    public GSOJordanClass ClassInfo(SpPrimary[] primary, SOEvenBlock? exchanged = null,
        int fullScalarOrder = 1, SOOrientation orientation = SOOrientation.Even)
    {
        ArgumentNullException.ThrowIfNull(primary);
        if (MultiplierSquareClass != MultiplierSquareClass.Nonsquare)
            throw new ArgumentException("Use an SO isometry profile for a square multiplier.", nameof(primary));
        long rank = 2L * (exchanged?.Rank ?? 0);
        foreach (var p in primary) { ArgumentNullException.ThrowIfNull(p, nameof(primary)); rank = checked(rank + (long)p.Degree * p.Multiplicity); }
        if (rank != Dimension / 2 || ReciprocalSupply.ProfileWittSign(primary, exchanged?.WittSign ?? 1) != WittSign)
            throw new ArgumentException("The primary dimensions and return form must fill this GSO frame.", nameof(primary));
        var sorted = primary.Order(Comparer<SpPrimary>.Create(SpPrimary.Compare)).ToArray();
        return Checked(new(this, GSOProfiles.Nonsquare(sorted, exchanged?.Choice), fullScalarOrder, orientation));
    }

    /// <summary>Exact non-self-dual trace-orbit pool for the selected multiplier square class.</summary>
    /// <param name="degree">Positive trace degree.</param><param name="sign">+1 split or −1 unitary return.</param>
    public LaurentPolynomial OrbitCount(int degree, int sign) => ReciprocalCounts.OrbitCount(degree, sign, MultiplierSquareClass);

    /// <summary>Streams nonempty families and exact counts per one fixed multiplier.</summary>
    /// <param name="fieldSize">Arbitrary-precision odd prime power on QMod4.</param>
    public IEnumerable<(GSOClassFamily Family, BigInteger ClassMultiplicity)> Specialize(BigInteger fieldSize) =>
        view.Specialize(fieldSize);

    /// <summary>Counts classes at one fixed multiplier, retaining small-field existence conditions.</summary>
    /// <param name="fieldSize">Compatible odd prime power, with no machine-size restriction on q.</param>
    public BigInteger ClassCount(BigInteger fieldSize) => view.Count(fieldSize);

    /// <summary>Counts the same families over every multiplier in their square class.</summary>
    /// <param name="fieldSize">Compatible odd prime power.</param>
    public BigInteger MultiplierBranchClassCount(BigInteger fieldSize) => ClassCount(fieldSize) * (fieldSize - 1) / 2;

    internal void ValidateField(BigInteger fieldSize) => SelectorFields.OddResidue(fieldSize, QMod4);
    internal FamilyStream<GSOClassFamily> AllFamilies => view.All;
    private bool Contains(GSOJordanClass c) => c.Catalog.MultiplierSquareClass == MultiplierSquareClass && (!SemisimpleOnly || c.IsSemisimple);
    private GSOJordanClass Checked(GSOJordanClass c)
    {
        if (!Contains(c)) throw new ArgumentException("The class lies outside this catalog scope.");
        return c;
    }

    private IEnumerable<GSOClassFamily> Enumerate(FamilyIdentity identity)
    {
        var index = 0;
        GSOClassCatalog? otherBranch = null;
        foreach (var p in profiles.Enumerate())
            for (var order = 1; order <= (p.SelfDualFixed ? 2 : 1); order++)
            {
                // Both branches share one native ID sequence. Each class owns its actual branch domain.
                var domain = p.Branch == MultiplierSquareClass ? this :
                    otherBranch ??= new GSOClassCatalog(Dimension, WittSign, p.Branch, QMod4);
                var c = new GSOJordanClass(domain, p, order, p.FirstOrientation);
                if (c.ClassMultiplicity.IsZero) continue;
                yield return new(identity, index++, c);
                if (p.FirstOrientation != SOOrientation.Unique)
                    yield return new(identity, index++, new(domain, p, order, SOOrientation.Odd));
            }
    }
}
