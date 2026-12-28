using System.Numerics;
using System.Text.Encodings.Web;
using System.Text.Json;

namespace Chevie;

/// <summary>A native odd-field GO±(2n,q) Jordan family at one fixed multiplier.</summary>
/// <remarks>Square primaries describe h=g/c. Nonsquare primaries describe g and use x↦μ/x.
/// The full group fuses proper orientations and acts on both fixed-space marks together.</remarks>
public sealed class GOJordanClass
{
    private static readonly JsonSerializerOptions Json = new() { Encoder = JavaScriptEncoder.UnsafeRelaxedJsonEscaping };
    private readonly ReciprocalSupply supply;
    private readonly Lazy<LaurentPolynomial> count, centralizer, size;
    internal GOProfile Profile { get; }
    /// <summary>Fixed multiplier, vector form and odd residue for this family.</summary>
    public GOClassCatalog Catalog { get; }
    /// <summary>Canonical profile key, independent of the scalar root and chosen isometry mark.</summary>
    public string TypeName { get; }
    /// <summary>Relative determinant det(g)/μ^n, +1 proper or −1 improper.</summary>
    public int DeterminantSign => Profile.DeterminantSign;
    /// <summary>Native free reciprocal primaries, with case-sensitive names x1, x2, …</summary>
    public IReadOnlyList<GSpTraceOrbit> Primary { get; }
    /// <summary>One or two isometry marks joined by a common similitude, retaining all connected labels.</summary>
    public IReadOnlyList<GOClassMark> RationalMarks { get; }
    /// <summary>Canonical proper orientation, or null on an improper chart.</summary>
    /// <remarks>This full GO class also retains the other proper frame when FusedOrientations is true.</remarks>
    public SOOrientation? Orientation => Profile.Outer ? null : Profile.FirstOrientation;
    /// <summary>Whether this full class fuses both proper SO/GSO frames.</summary>
    public bool FusedOrientations => Orientation == SOOrientation.Even;
    /// <summary>Connected label tuples in native order; improper square tuples end with the negative discriminant.</summary>
    public IReadOnlyList<IReadOnlyList<string>> Representatives { get; }
    /// <summary>Whether exchanging the roots preserves their joint isometry-mark orbit.</summary>
    public bool SelfDualFixed => Profile.SelfDualFixed;
    /// <summary>One or two, the rational scalar stabilizer in full GO.</summary>
    public int ScalarOrder { get; }
    /// <summary>Number (q−1)/ScalarOrder of full GO classes over one rational projective class.</summary>
    public LaurentPolynomial ScalarFiber { get; }
    /// <summary>Whether all local unipotent factors are identities.</summary>
    public bool IsSemisimple { get; }
    /// <summary>Exact input names and containing field degrees: mu, c, then x1, x2, …</summary>
    public IReadOnlyList<(string Name, long FieldDegree)> Inputs { get; }
    /// <summary>Required and available distinct signed trace orbits.</summary>
    public IReadOnlyList<(int Degree, int Sign, int Required, LaurentPolynomial Available)> OrbitCapacities => supply.Capacities;
    /// <summary>Exact number of classes at one fixed multiplier on this odd residue.</summary>
    public LaurentPolynomial ClassMultiplicity => count.Value;
    /// <summary>Full rational GO centralizer, including the component and common multiplier image.</summary>
    public LaurentPolynomial CentralizerOrder => centralizer.Value;
    /// <summary>Exact size of one rational GO conjugacy class.</summary>
    public LaurentPolynomial ClassSize => size.Value;

    internal GOJordanClass(GOClassCatalog catalog, GOProfile profile, int scalarOrder)
    {
        if (scalarOrder is not (1 or 2)) throw new ArgumentOutOfRangeException(nameof(scalarOrder));
        (Catalog, Profile, ScalarOrder) = (catalog, profile, scalarOrder);
        var multiplier = profile.Branch == MultiplierSquareClass.Square ? GSpMultiplier.One : new GSpMultiplier("mu");
        Primary = Array.AsReadOnly(profile.Primary.Select((p, i) =>
            new GSpTraceOrbit(p, OrdinaryCharacterSelector.Name('x', i), multiplier)).ToArray());
        Inputs = Array.AsReadOnly(new[] { ("mu", 1L), ("c", profile.Branch == MultiplierSquareClass.Square ? 1L : 2L) }
            .Concat(Primary.Select(p => (p.Name, p.FieldDegree))).ToArray());
        RationalMarks = Array.AsReadOnly(profile.Marks.Select(Mark).ToArray());
        Representatives = Array.AsReadOnly(RationalMarks.SelectMany(Tuples).ToArray());
        TypeName = Name(profile, scalarOrder);
        ScalarFiber = (LaurentPolynomial.Variable - 1) * new Rational(1, scalarOrder);
        IsSemisimple = new[] { profile.Positive, profile.Negative, profile.Exchanged }.All(b => b?.Identity ?? true) &&
            profile.Primary.All(p => p.Partition[0] == 1);
        supply = new(profile.Primary, catalog.OrbitCount);
        count = new(() => TraceNegationCounts.Projective(profile.Primary, supply.Multiplicity.Value,
            catalog.OrbitCount, profile.Branch, profile.SelfDualFixed, scalarOrder, catalog.QMod4) * new Rational(2, scalarOrder));
        centralizer = new(() => GOProfiles.Centralizer(profile));
        size = new(() => catalog.GroupOrder.DivideExact(CentralizerOrder));

        GOClassMark Mark(GOProfileMark m)
        {
            if (profile.Branch == MultiplierSquareClass.Nonsquare)
                return profile.Outer ? new GOClassMark.NonsquareOuter(new(m.Exchanged!)) :
                    new GOClassMark.Nonsquare(m.Exchanged == null ? null : new(m.Exchanged));
            if (!profile.Outer)
                return new GOClassMark.Square(m.Positive == null ? null : new(m.Positive),
                    m.Negative == null ? null : new(m.Negative), profile.FirstOrientation);
            var beta = m.MinusDiscriminant!.Value;
            var alpha = (2 - catalog.QMod4) * catalog.WittSign * ReciprocalSupply.ProfileWittSign(profile.Primary) * beta;
            return new GOClassMark.SquareOuter(new(m.Positive!), new(m.Negative!), alpha, beta);
        }
    }

    /// <summary>Counts members at a compatible arbitrary-precision odd prime power.</summary>
    /// <param name="fieldSize">Odd prime power on the catalog residue; insufficient orbit pools give zero.</param>
    public BigInteger Multiplicity(BigInteger fieldSize)
    {
        Catalog.ValidateField(fieldSize);
        return FamilyCount.Evaluate(fieldSize, ClassMultiplicity, OrbitCapacities.Select(c => (c.Required, c.Available)));
    }

    /// <summary>Tests field availability without choosing eigenvalues.</summary>
    /// <param name="fieldSize">Compatible arbitrary-precision odd prime power.</param>
    public bool ClassExists(BigInteger fieldSize) => Multiplicity(fieldSize) > 0;

    /// <summary>Checks the original scalar, root, free eigenvalue turns and decorated scalar stabilizer.</summary>
    /// <param name="fieldSize">Compatible odd prime power; marked characteristic is at most 2⁵³−1.</param>
    /// <param name="eigenvalues">Exactly Inputs, as rational multiplicative turns under case-sensitive names.</param>
    public void ValidateRepresentative(BigInteger fieldSize, IReadOnlyDictionary<string, Rational> eigenvalues) =>
        _ = OrthogonalSimilitudeDomain.Marked(fieldSize, Catalog.QMod4, Profile.Branch, Inputs, Primary,
            SelfDualFixed, ScalarOrder, eigenvalues);

    private static IEnumerable<IReadOnlyList<string>> Tuples(GOClassMark mark)
    {
        if (mark is GOClassMark.Square square)
        {
            foreach (var tuple in OrthogonalConnectedTuples.Read(square.Positive, square.Negative, square.Orientations[0])) yield return tuple;
            if (square.Orientations.Count == 2 && (square.Positive != null || square.Negative != null))
                foreach (var tuple in OrthogonalConnectedTuples.Read(square.Positive, square.Negative, SOOrientation.Odd)) yield return tuple;
        }
        else if (mark is GOClassMark.SquareOuter outer)
            yield return Array.AsReadOnly(new[] { outer.Positive.UnipotentLabel, outer.Negative.UnipotentLabel,
                outer.NegativeDiscriminantSign.ToString(System.Globalization.CultureInfo.InvariantCulture) });
        else
        {
            var labels = mark switch
            {
                GOClassMark.Nonsquare n => n.Exchanged?.Labels ?? Array.Empty<string>(),
                GOClassMark.NonsquareOuter n => n.Exchanged.Labels,
                _ => throw new InvalidOperationException("Unknown GO chart.")
            };
            foreach (var label in labels) yield return Array.AsReadOnly(new[] { label });
        }
    }

    private static string Name(GOProfile p, int order)
    {
        var data = new Dictionary<string, object>
        {
            ["kind"] = (p.Branch == MultiplierSquareClass.Square ? "square" : "nonsquare") + (p.Outer ? "-outer" : ""),
            ["primary"] = p.Primary.Select(b => new { degree = b.Degree, sign = b.Sign, partition = b.Partition }).ToArray(),
            ["scalarOrder"] = order
        };
        if (p.Positive != null) data["plusOne"] = Block(p.Positive);
        if (p.Negative != null) data["minusOne"] = Block(p.Negative);
        if (p.Branch == MultiplierSquareClass.Square)
        {
            if (p.Outer) data["minusDiscriminant"] = 1;
            else data["orientation"] = p.FirstOrientation.ToString().ToLowerInvariant();
        }
        else if (p.Exchanged != null) data["returnLabel"] = p.Exchanged.Labels[0];
        return JsonSerializer.Serialize(data, Json);
        static object Block(OrthogonalBlockChoice b) => b.WittSign == null ?
            new { rank = b.Rank, unipotentLabel = b.Labels[0] } :
            (object)new { rank = b.Rank, unipotentLabel = b.Labels[0], form = b.WittSign == 1 ? "split" : "nonsplit" };
    }
}
