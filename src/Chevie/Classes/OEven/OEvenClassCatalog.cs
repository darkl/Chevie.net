using System.Numerics;

namespace Chevie;

/// <summary>Ordered rational class families of the full isometry group O±(2n,q) for odd q and n ≥ 2.</summary>
/// <remarks>The catalog starts with the proper component under full isometry conjugacy.
/// On the reversing component the two odd fixed spaces retain their individual discriminants.
/// Filters change page offsets and preserve the IDs of the unfiltered catalog.</remarks>
public sealed partial class OEvenClassCatalog
{
    private readonly OrthogonalClassView<OEvenClassFamily> view;
    private readonly Lazy<LaurentPolynomial> order;
    /// <summary>Even dimension of the quadratic space, at least four.</summary>
    public int Dimension { get; }
    /// <summary>+1 for the split form and −1 for the nonsplit form.</summary>
    public int WittSign { get; }
    /// <summary>Required residue of q modulo four.</summary>
    public int QMod4 { get; }
    /// <summary>Selected determinant sign, or null for both components.</summary>
    public int? DeterminantSign { get; }
    /// <summary>Whether every unipotent part must be the identity.</summary>
    public bool SemisimpleOnly { get; }
    /// <summary>Order 2|SO±(2n,q)|, independent of filters.</summary>
    public LaurentPolynomial GroupOrder => order.Value;
    /// <summary>Lazy, replayable class families in the selected scope.</summary>
    public IEnumerable<OEvenClassFamily> ClassTypes => view.Families;
    /// <summary>Sum of the class multiplicity polynomials in the selected scope.</summary>
    public LaurentPolynomial ClassCountFormula => view.CountFormula;

    /// <summary>Opens the full isometry catalog for one Witt form and field residue.</summary>
    /// <param name="dimension">Even vector dimension at least four.</param>
    /// <param name="wittSign">+1 split or −1 nonsplit.</param>
    /// <param name="qMod4">Odd field residue 1 or 3.</param>
    /// <param name="determinantSign">+1 proper, −1 reversing, or null for both.</param>
    /// <param name="semisimpleOnly">Require identity unipotence on all primary spaces.</param>
    public OEvenClassCatalog(int dimension, int wittSign = 1, int qMod4 = 1,
        int? determinantSign = null, bool semisimpleOnly = false)
    {
        SOEvenJordanClass.ValidateGroup(dimension, wittSign);
        if (qMod4 is not (1 or 3)) throw new ArgumentOutOfRangeException(nameof(qMod4));
        if (determinantSign is not (null or 1 or -1)) throw new ArgumentOutOfRangeException(nameof(determinantSign));
        (Dimension, WittSign, QMod4) = (dimension, wittSign, qMod4);
        (DeterminantSign, SemisimpleOnly) = (determinantSign, semisimpleOnly);
        order = new(() => 2 * OrthogonalBlockChoice.FactorOrder(dimension / 2, wittSign));
        var identity = FamilyIdentity.OddOrthogonal("O", dimension, wittSign, qMod4);
        var all = new FamilyStream<OEvenClassFamily>(Enumerate().Select((c, i) => new OEvenClassFamily(identity, i, c)));
        view = new(identity, qMod4, all, static f => f.Id, static f => f.Class.Count,
            determinantSign == null && !semisimpleOnly ? null : f => Contains(f.Class));
    }

    /// <summary>Reads a page of ordered class families without enumerating field elements.</summary>
    /// <param name="offset">Zero-based offset within the selected scope.</param>
    /// <param name="limit">Positive page size.</param>
    public OrdinaryPage<OEvenClassFamily> Classes(int offset = 0, int limit = 32) => view.Page(offset, limit);

    /// <summary>Resolves a class ID in this form, residue and scope.</summary>
    /// <param name="id">Exact native O class ID.</param>
    public OEvenClassFamily Class(string id) => view.Lookup(id);

    /// <summary>Streams the nonempty families with their realized multiplicities.</summary>
    /// <param name="fieldSize">Arbitrary-precision odd prime power on the selected residue.</param>
    public IEnumerable<(OEvenClassFamily Family, BigInteger ClassMultiplicity)> Specialize(BigInteger fieldSize) =>
        view.Specialize(fieldSize);

    /// <summary>Counts the classes in the selected scope at the supplied field size.</summary>
    /// <param name="fieldSize">Arbitrary-precision odd prime power on the selected residue.</param>
    public BigInteger ClassCount(BigInteger fieldSize) => view.Count(fieldSize);

    private bool Contains(OEvenJordanClass c) => (DeterminantSign == null || DeterminantSign == c.DeterminantSign)
        && (!SemisimpleOnly || c.IsSemisimple);

    // Isometries.ts (MIT, PROVENANCE.md). Read each SO fiber once, then
    // range over ordered odd spaces without the GO diagonal or scalar action.
    private IEnumerable<OEvenJordanClass> Enumerate()
    {
        var so = new SOEvenClassCatalog(Dimension, WittSign);
        using (var classes = so.Replay().GetEnumerator())
        {
            while (classes.MoveNext())
            {
                var first = classes.Current;
                SOEvenJordanClass? second = null;
                if (first.Orientation != SOOrientation.Unique)
                {
                    if (first.Orientation != SOOrientation.Even || !classes.MoveNext() ||
                        classes.Current.Orientation != SOOrientation.Odd || classes.Current.OrthogonalName != first.OrthogonalName)
                        throw new ArithmeticException("An oriented SO orbit requires consecutive even and odd frames.");
                    second = classes.Current;
                }
                yield return new OEvenJordanClass.Proper(this, first, second);
            }
        }

        var cache = new Dictionary<int, SOOddBlock[]>();
        foreach (var (primary, plus, minus) in OrthogonalJordanBlocks.Distribute(Dimension / 2 - 1, Blocks))
        {
            var profile = new ReciprocalProfile(primary, 'x');
            yield return Outer(profile, plus, minus, 1);
            yield return Outer(profile, plus, minus, -1);
        }

        IEnumerable<SOOddBlock> Blocks(int rank)
        {
            if (!cache.TryGetValue(rank, out var result))
                cache[rank] = result = OrthogonalBlockChoice.Enumerate(rank, null).Select(c => new SOOddBlock(c)).ToArray();
            return result;
        }
    }
}

/// <summary>One ordered family in a full even-dimensional isometry catalog.</summary>
public sealed class OEvenClassFamily
{
    /// <summary>Native ID bound to the group, dimension, form, field residue, index and label.</summary>
    public string Id { get; }
    /// <summary>Native class label including component and fixed-space marks.</summary>
    public string Label => Class.Label;
    /// <summary>The proper SO fiber or the marked determinant-reversing class.</summary>
    public OEvenJordanClass Class { get; }
    /// <summary>Exact polynomial counting rational isometry classes within this family.</summary>
    public LaurentPolynomial Multiplicity => Class.ClassMultiplicity;

    internal OEvenClassFamily(FamilyIdentity identity, int index, OEvenJordanClass label) =>
        (Id, Class) = (identity.Id("class", index, label.Label), label);
}
