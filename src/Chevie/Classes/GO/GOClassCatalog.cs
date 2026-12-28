using System.Numerics;

namespace Chevie;

/// <summary>Lazy rational GO±(2n,q) class catalogs at one fixed odd-field multiplier.</summary>
/// <remarks>Both determinant components use the full GO group order and centralizers.
/// Multiplicities in this catalog are per one multiplier. Family.Multiplicity additionally
/// sums over the (q−1)/2 multipliers in the chosen square class. Filters retain native IDs.</remarks>
public sealed class GOClassCatalog
{
    private readonly FamilyStream<GOClassFamily> all, selected;
    private readonly GOProfiles profiles;
    private readonly string prefix;
    private readonly Lazy<LaurentPolynomial> count, order;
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
    public IEnumerable<GOClassFamily> ClassTypes => selected.Replay();
    /// <summary>Exact total number of classes per fixed multiplier on the selected residue.</summary>
    public LaurentPolynomial ClassCountFormula => count.Value;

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
        var identity = new FamilyIdentity(new Dictionary<string, object>
        {
            ["kind"] = "orthogonal", ["group"] = "GO", ["dimension"] = dimension,
            ["form"] = wittSign == 1 ? "split" : "nonsplit", ["characteristic"] = 0, ["qMod4"] = qMod4
        }, "GO");
        prefix = identity.Prefix("class");
        all = new(Enumerate(identity));
        selected = new(all.Replay().Where(f => Contains(f.Class)));
        count = new(() => ClassTypes.Aggregate(LaurentPolynomial.Zero, (sum, f) => sum + f.Class.ClassMultiplicity));
    }

    /// <summary>Pages class families in native order, without building group elements.</summary>
    /// <param name="offset">Nonnegative offset in this filtered stream.</param><param name="limit">Positive page size.</param>
    public OrdinaryPage<GOClassFamily> Classes(int offset = 0, int limit = 32) => selected.Page(offset, limit, static c => c);

    /// <summary>Replays a native class ID and checks every selected filter.</summary>
    /// <param name="id">Exact GO class ID in this dimension, Witt form and residue.</param>
    public GOClassFamily Class(string id)
    {
        var value = all.Lookup(id, prefix, static c => c.Id);
        if (!Contains(value.Class)) throw new ArgumentException("The GO class is outside this multiplier, component or scope.", nameof(id));
        return value;
    }

    /// <summary>Fuses a supplied proper SO class into its full square-multiplier GO orbit.</summary>
    /// <param name="orthogonal">SO class in the same dimension and Witt form.</param>
    /// <param name="scalarOrder">Declared rational scalar stabilizer, one or two.</param>
    public GOJordanClass ClassInfo(SOEvenJordanClass orthogonal, int scalarOrder = 1)
    {
        ArgumentNullException.ThrowIfNull(orthogonal);
        if (orthogonal.Dimension != Dimension || orthogonal.WittSign != WittSign)
            throw new ArgumentException("The SO class has a different dimension or Witt form.", nameof(orthogonal));
        return ClassInfo(orthogonal.Primary.Select(p => p.Block).ToArray(), orthogonal.Positive, orthogonal.Negative, scalarOrder);
    }

    /// <summary>Normalizes two even fixed spaces and primaries of h=g/c on the proper square chart.</summary>
    /// <param name="primary">Distinct reciprocal primaries of h.</param><param name="positive">Even positive-root space or null.</param>
    /// <param name="negative">Even negative-root space or null.</param><param name="scalarOrder">Rational scalar stabilizer, one or two.</param>
    public GOJordanClass ClassInfo(SpPrimary[] primary, SOEvenBlock? positive, SOEvenBlock? negative, int scalarOrder = 1)
    {
        var parts = Sorted(primary);
        if (Rank(parts) + (long)(positive?.Rank ?? 0) + (negative?.Rank ?? 0) != Dimension / 2 ||
            ReciprocalSupply.ProfileWittSign(parts, (positive?.WittSign ?? 1) * (negative?.WittSign ?? 1)) != WittSign)
            throw new ArgumentException("The even spaces and primaries must fill the GO dimension and Witt form.");
        return Checked(new(this, profiles.Square(parts, positive?.Choice, negative?.Choice), scalarOrder));
    }

    /// <summary>Normalizes the two odd fixed spaces on the determinant-reversing square chart.</summary>
    /// <param name="primary">Primaries of h=g/c.</param><param name="positive">Odd positive-root space, including a line.</param>
    /// <param name="negative">Odd negative-root space, including a line.</param>
    /// <param name="negativeDiscriminantSign">+1 or −1; a common similitude joins the two choices.</param>
    /// <param name="scalarOrder">Declared rational scalar stabilizer, one or two.</param>
    public GOJordanClass ClassInfo(SpPrimary[] primary, SOOddBlock positive, SOOddBlock negative,
        int negativeDiscriminantSign = 1, int scalarOrder = 1)
    {
        ArgumentNullException.ThrowIfNull(positive); ArgumentNullException.ThrowIfNull(negative);
        if (negativeDiscriminantSign is not (1 or -1)) throw new ArgumentOutOfRangeException(nameof(negativeDiscriminantSign));
        var parts = Sorted(primary);
        if (Rank(parts) + (long)positive.Rank + negative.Rank + 1 != Dimension / 2)
            throw new ArgumentException("Two odd fixed spaces and the primaries must fill the GO dimension.");
        return Checked(new(this, profiles.Square(parts, positive.Choice, negative.Choice), scalarOrder));
    }

    /// <summary>Normalizes primaries of g with an optional even quadratic return on the proper nonsquare chart.</summary>
    /// <param name="primary">Distinct μ-reciprocal primaries of g.</param><param name="exchanged">Even SO return over q², consuming twice its rank, or null.</param>
    /// <param name="scalarOrder">Rational scalar stabilizer, one or two.</param>
    public GOJordanClass ClassInfo(SpPrimary[] primary, SOEvenBlock? exchanged = null, int scalarOrder = 1)
    {
        var parts = Sorted(primary);
        if (Rank(parts) + 2L * (exchanged?.Rank ?? 0) != Dimension / 2 ||
            ReciprocalSupply.ProfileWittSign(parts, exchanged?.WittSign ?? 1) != WittSign)
            throw new ArgumentException("The even quadratic return and primaries must fill this GO frame.");
        return Checked(new(this, GOProfiles.Nonsquare(parts, exchanged?.Choice), scalarOrder));
    }

    /// <summary>Normalizes primaries of g with an odd quadratic return on the determinant-reversing nonsquare chart.</summary>
    /// <param name="primary">Distinct μ-reciprocal primaries of g.</param><param name="exchanged">Odd SO return over q², consuming 2 Rank + 1, including a line.</param>
    /// <param name="scalarOrder">Rational scalar stabilizer, one or two.</param>
    public GOJordanClass ClassInfo(SpPrimary[] primary, SOOddBlock exchanged, int scalarOrder = 1)
    {
        ArgumentNullException.ThrowIfNull(exchanged);
        var parts = Sorted(primary);
        if (Rank(parts) + 2L * exchanged.Rank + 1 != Dimension / 2)
            throw new ArgumentException("The odd quadratic return and primaries must fill this GO frame.");
        return Checked(new(this, GOProfiles.Nonsquare(parts, exchanged.Choice), scalarOrder));
    }

    /// <summary>Counts the signed non-self-dual trace pool for this multiplier branch.</summary>
    /// <param name="degree">Positive trace degree.</param><param name="sign">+1 split or −1 unitary return.</param>
    public LaurentPolynomial OrbitCount(int degree, int sign) => ReciprocalCounts.OrbitCount(degree, sign, MultiplierSquareClass);

    /// <summary>Streams nonempty families and exact counts at one fixed multiplier.</summary>
    /// <param name="fieldSize">Arbitrary-precision odd prime power on QMod4.</param>
    public IEnumerable<(GOClassFamily Family, BigInteger ClassMultiplicity)> Specialize(BigInteger fieldSize)
    {
        ValidateField(fieldSize);
        return Visit();
        IEnumerable<(GOClassFamily, BigInteger)> Visit()
        {
            foreach (var f in ClassTypes) { var n = f.Class.Multiplicity(fieldSize); if (n > 0) yield return (f, n); }
        }
    }

    /// <summary>Counts classes per fixed multiplier in the selected determinant and unipotent scope.</summary>
    /// <param name="fieldSize">Compatible arbitrary-precision odd prime power.</param>
    public BigInteger ClassCount(BigInteger fieldSize) => Specialize(fieldSize).Aggregate(BigInteger.Zero, (sum, c) => sum + c.ClassMultiplicity);

    /// <summary>Counts these families over every multiplier in the chosen square class.</summary>
    /// <param name="fieldSize">Compatible arbitrary-precision odd prime power.</param>
    public BigInteger MultiplierBranchClassCount(BigInteger fieldSize) => ClassCount(fieldSize) * (fieldSize - 1) / 2;

    internal void ValidateField(BigInteger fieldSize) => SelectorFields.OddResidue(fieldSize, QMod4);
    private bool Contains(GOJordanClass c) => c.Profile.Branch == MultiplierSquareClass &&
        (DeterminantSign == null || c.DeterminantSign == DeterminantSign) && (!SemisimpleOnly || c.IsSemisimple);
    private GOJordanClass Checked(GOJordanClass c) => Contains(c) ? c :
        throw new ArgumentException("The supplied GO class is outside this multiplier, component or scope.");
    private static SpPrimary[] Sorted(SpPrimary[] primary)
    {
        ArgumentNullException.ThrowIfNull(primary);
        foreach (var p in primary) ArgumentNullException.ThrowIfNull(p, nameof(primary));
        return primary.Order(Comparer<SpPrimary>.Create(SpPrimary.Compare)).ToArray();
    }
    private static long Rank(IEnumerable<SpPrimary> primary) =>
        primary.Aggregate(0L, (sum, p) => checked(sum + (long)p.Degree * p.Multiplicity));

    private IEnumerable<GOClassFamily> Enumerate(FamilyIdentity identity)
    {
        var index = 0;
        GOClassCatalog? other = null;
        foreach (var p in profiles.Enumerate())
        foreach (var scalarOrder in new[] { 1, 2 })
        {
            if (scalarOrder == 2 && !p.SelfDualFixed) continue;
            var domain = p.Branch == MultiplierSquareClass ? this :
                other ??= new GOClassCatalog(Dimension, WittSign, p.Branch, QMod4);
            var c = new GOJordanClass(domain, p, scalarOrder);
            if (!c.ClassMultiplicity.IsZero) yield return new(identity, index++, c);
        }
    }
}
