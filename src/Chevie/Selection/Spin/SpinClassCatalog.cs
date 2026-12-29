using System.Numerics;

namespace Chevie;

/// <summary>Odd-field classes of Spin and the finite images of its rational points.</summary>
/// <remarks>The half-spin targets count the image before diagonal fusion in the full rational
/// group. The projective target is PΩ. Each target has its own ordinary selector IDs.</remarks>
public sealed class SpinClassCatalog
{
    private readonly FamilyStream<SpinClassFamily> families;
    internal FamilyIdentity Identity { get; }
    internal SpinCenter Center { get; }
    internal SpinField Field => projections.Field;
    private readonly SpinProjectionCatalog projections;
    private readonly Lazy<LaurentPolynomial> number;

    /// <summary>Vector dimension, at least three.</summary>
    public int Dimension => projections.Dimension;
    /// <summary>Field size modulo eight.</summary>
    public int QMod8 => projections.QMod8;
    /// <summary>+1 for split or odd dimension, −1 for nonsplit even dimension.</summary>
    public int WittSign => projections.WittSign;
    /// <summary>Selected rational Spin image.</summary>
    public SpinImage Image { get; }
    /// <summary>Rational central kernel of the image map.</summary>
    public IReadOnlyList<SpinCentralElement> Kernel { get; }
    /// <summary>Symbolic order of the selected finite image.</summary>
    public LaurentPolynomial GroupOrder { get; }
    /// <summary>Sum of the family multiplicities. First access visits the complete symbolic catalog.</summary>
    public LaurentPolynomial ClassNumber => number.Value;

    /// <summary>Opens a lazy finite-image catalog for one odd field branch.</summary>
    /// <param name="dimension">Dimension of the vector representation, at least three.</param>
    /// <param name="qMod8">Odd residue 1, 3, 5 or 7.</param>
    /// <param name="wittSign">+1 for split or odd dimension, −1 for nonsplit even dimension.</param>
    /// <param name="image">Use half-spin image 0 or 1 only for split dimension divisible by four, at least eight.</param>
    public SpinClassCatalog(int dimension, int qMod8, int wittSign = 1, SpinImage image = SpinImage.Spin)
    {
        projections = new(dimension, qMod8, wittSign);
        Image = image;
        Center = new SpinCenter(dimension, projections.HasRationalVolume);
        Kernel = Center.Kernel(image);
        var series = image switch
        {
            SpinImage.Spin => "spin", SpinImage.Omega => "omega",
            SpinImage.ProjectiveOmega => "pomega", _ => "half-spin-image"
        };
        var group = new Dictionary<string, object>
        {
            ["kind"] = series, ["dimension"] = dimension, ["qMod8"] = qMod8,
            ["form"] = wittSign == 1 ? "split" : "nonsplit"
        };
        if (Center.Quotient(image) is int index) group.Add("quotient", index);
        Identity = new(group, series);
        GroupOrder = OrthogonalBlockChoice.FactorOrder(dimension / 2, dimension % 2 == 0 ? wittSign : null)
            * new Rational(1, Kernel.Count);
        families = new(Enumerate());
        number = new(() => Families.Aggregate(LaurentPolynomial.Zero, (sum, f) => sum + f.Multiplicity));
    }

    /// <summary>Families in projection and central orbit order, including empty small-field profiles.</summary>
    public IEnumerable<SpinClassFamily> Families => families.Replay();

    /// <summary>Reads a page with a zero-based offset and a positive limit.</summary>
    public OrdinaryPage<SpinClassFamily> Page(int offset = 0, int limit = 32) =>
        families.Page(offset, limit, static f => f);

    /// <summary>Resolves a native class ID within this image, dimension, form and field branch.</summary>
    public SpinClassFamily Family(string id) => families.Lookup(id, Identity.Prefix("class"), static f => f.Id);

    /// <summary>Streams actual classes at an odd prime power, in family and canonical residue order.</summary>
    /// <param name="fieldSize">Field size on this branch, characteristic at most 2⁵³ − 1.</param>
    public IEnumerable<SpinClassRepresentative> Classes(BigInteger fieldSize)
    {
        projections.Field.Check(fieldSize, native: true);
        foreach (var family in Families)
        foreach (var starts in family.Reference.Orbits.Representatives(fieldSize))
            yield return family.Resolve(starts);
    }

    // SpinClassCatalog.ts (MIT, PROVENANCE.md). The four-set decorations
    // already prescribe the proper negation branch for every canonical tuple.
    private IEnumerable<SpinClassFamily> Enumerate()
    {
        var index = 0;
        foreach (var reference in projections.Families)
        {
            var fusion = new SpinClassFusion(reference.Projection, freeParameters: reference.FreeParameters);
            var branch = fusion.Select(reference.ReversalResidue, canonical: true);
            var quotient = branch.Quotient(Image);
            foreach (var orbit in quotient.Orbits)
                yield return new SpinClassFamily(Identity, index++, reference, branch, quotient, orbit, GroupOrder);
        }
    }
}
