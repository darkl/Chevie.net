using System.Numerics;
using System.Text.Encodings.Web;
using System.Text.Json;

namespace Chevie;

/// <summary>One isometry-orbit tuple in the common diagonal orbit of a proper even-dimensional similitude.</summary>
/// <remarks>The connected labels of a very-even block remain ordered in <see cref="SOEvenBlock.Labels"/>.
/// A common diagonal similitude acts on both occupied spaces together.</remarks>
public sealed class GSORationalMark
{
    /// <summary>Full isometry orbit on the positive-root space of h=g/c, when present.</summary>
    public SOEvenBlock? Positive { get; }
    /// <summary>Full isometry orbit on the negative-root space of h=g/c, when present.</summary>
    public SOEvenBlock? Negative { get; }
    /// <summary>One even-dimensional orthogonal return over F_(q²), when present.</summary>
    public SOEvenBlock? Exchanged { get; }
    internal GSORationalMark(SOEvenBlock? positive, SOEvenBlock? negative, SOEvenBlock? exchanged) =>
        (Positive, Negative, Exchanged) = (positive, negative, exchanged);
}

/// <summary>A native rational GSO±(2n,q) Jordan family at one fixed odd-field multiplier.</summary>
/// <remarks>Square primaries describe h=g/c with c²=μ. Nonsquare primaries describe g and use x↦μ/x.
/// The marked rational root c is retained even if neither root is an eigenvalue.</remarks>
public sealed class GSOJordanClass
{
    private static readonly JsonSerializerOptions Json = new() { Encoder = JavaScriptEncoder.UnsafeRelaxedJsonEscaping };
    private readonly ReciprocalSupply supply;
    private readonly Lazy<LaurentPolynomial> centralizer, size, multiplicity;
    /// <summary>Fixed-multiplier domain and native residue convention.</summary>
    public GSOClassCatalog Catalog { get; }
    /// <summary>Free primaries in native order, with the multiplier appropriate to their chart.</summary>
    public IReadOnlyList<GSpTraceOrbit> Primary { get; }
    /// <summary>Canonical connected positive-root label in the selected proper frame.</summary>
    public SOEvenBlock? Positive { get; }
    /// <summary>Canonical connected negative-root label in the selected proper frame.</summary>
    public SOEvenBlock? Negative { get; }
    /// <summary>The single orthogonal return over F_(q²), with its actual Witt form.</summary>
    public SOEvenBlock? Exchanged { get; }
    /// <summary>Unique, even or odd determinant orientation, retaining split proper classes.</summary>
    public SOOrientation Orientation { get; }
    /// <summary>Canonical full-GO profile key from the native source, before choosing the GSO orientation.</summary>
    public string SourceName { get; }
    /// <summary>Canonical profile key with the selected proper orientation in this dimension and form.</summary>
    public string TypeName { get; }
    /// <summary>One or two isometry-orbit tuples joined by the common diagonal similitude action.</summary>
    public IReadOnlyList<GSORationalMark> RationalMarks { get; }
    /// <summary>Equivalent connected tuples in this proper frame, in native order.</summary>
    public IReadOnlyList<IReadOnlyList<string>> Representatives { get; }
    /// <summary>Whether swapping both roots preserves their joint rational-mark orbit.</summary>
    public bool SelfDualFixed { get; }
    /// <summary>Scalar stabilizer order in GSO. Negation can exchange two proper orientations.</summary>
    public int ScalarOrder { get; }
    /// <summary>Scalar stabilizer order in full GO, used by the native decorated-trace stratum.</summary>
    public int FullScalarOrder { get; }
    /// <summary>Whether every local unipotent factor is the identity.</summary>
    public bool IsSemisimple { get; }
    /// <summary>Native eigenvalue input names: μ, c, then x1, x2, … with their containing field degrees.</summary>
    public IReadOnlyList<(string Name, long FieldDegree)> Inputs { get; }
    /// <summary>Required and available distinct trace orbits in each signed degree.</summary>
    public IReadOnlyList<(int Degree, int Sign, int Required, LaurentPolynomial Available)> OrbitCapacities => supply.Capacities;
    /// <summary>Exact family multiplicity per one fixed multiplier, on the catalog's odd residue.</summary>
    public LaurentPolynomial ClassMultiplicity => multiplicity.Value;
    /// <summary>Full rational centralizer order in GSO, including its multiplier image.</summary>
    public LaurentPolynomial CentralizerOrder => centralizer.Value;
    /// <summary>Exact size polynomial of one rational GSO conjugacy class.</summary>
    public LaurentPolynomial ClassSize => size.Value;

    internal GSOJordanClass(GSOClassCatalog catalog, GSOProfile profile, int scalarOrder, SOOrientation orientation)
    {
        Catalog = catalog;
        if (scalarOrder is not (1 or 2)) throw new ArgumentOutOfRangeException(nameof(scalarOrder));
        if (!Enum.IsDefined(orientation) || (profile.FirstOrientation == SOOrientation.Unique) != (orientation == SOOrientation.Unique))
            throw new ArgumentException("The proper orientation must agree with the occupied fixed partitions.", nameof(orientation));
        Orientation = orientation;
        FullScalarOrder = scalarOrder;
        SelfDualFixed = profile.SelfDualFixed;
        RationalMarks = profile.Marks;
        var first = profile.Marks[0];
        var positive = first.Positive; var negative = first.Negative;
        if (orientation == SOOrientation.Odd)
        {
            if (negative != null) negative = negative.At(1);
            else if (positive != null) positive = positive.At(1);
        }
        Positive = positive; Negative = negative; Exchanged = first.Exchanged;
        var branch = catalog.MultiplierSquareClass;
        var primaryMultiplier = branch == MultiplierSquareClass.Square ? GSpMultiplier.One : new GSpMultiplier("mu");
        Primary = Array.AsReadOnly(profile.Primary.Select((p, i) =>
            new GSpTraceOrbit(p, OrdinaryCharacterSelector.Name('x', i), primaryMultiplier)).ToArray());
        Inputs = Array.AsReadOnly(new[] { ("mu", 1L), ("c", branch == MultiplierSquareClass.Square ? 1L : 2L) }
            .Concat(Primary.Select(p => (p.Name, p.FieldDegree))).ToArray());
        Representatives = branch == MultiplierSquareClass.Nonsquare && first.Exchanged == null ?
            Array.Empty<IReadOnlyList<string>>() : Array.AsReadOnly(profile.Marks.SelectMany(m => Tuples(m, orientation)).ToArray());
        var reverses = (profile.Exchanged?.WittSign == -1 ? 1 : 0) + profile.Primary.Sum(p => p.Degree * p.Multiplicity);
        ScalarOrder = orientation != SOOrientation.Unique && scalarOrder == 2 && reverses % 2 != 0 ? 1 : scalarOrder;
        IsSemisimple = new[] { profile.Positive, profile.Negative, profile.Exchanged }.All(b => b?.Identity ?? true) &&
            profile.Primary.All(p => p.Partition[0] == 1);
        SourceName = Name(profile, scalarOrder);
        TypeName = SourceName + "|" + orientation.ToString().ToLowerInvariant();
        supply = new(profile.Primary, catalog.OrbitCount);
        multiplicity = new(() => TraceNegationCounts.Projective(profile.Primary, supply.Multiplicity.Value,
            catalog.OrbitCount, branch, SelfDualFixed, scalarOrder, catalog.QMod4) * new Rational(2, scalarOrder));
        centralizer = new(() =>
        {
            var order = OrthogonalBlockChoice.FixedCentralizer([], profile.Primary);
            foreach (var block in new[] { profile.Positive, profile.Negative, profile.Exchanged }.OfType<OrthogonalBlockChoice>())
            {
                var factor = block.Centralizer.Value;
                if (branch == MultiplierSquareClass.Nonsquare) factor = factor.Substitute(LaurentPolynomial.Variable.Pow(2));
                if (block.Partition.Any(p => p % 2 != 0)) factor *= 2;
                order *= factor;
            }
            return order * (LaurentPolynomial.Variable - 1) *
                new Rational(1, profile.Marks.Count * (orientation == SOOrientation.Unique ? 2 : 1));
        });
        size = new(() => catalog.GroupOrder.DivideExact(CentralizerOrder));
    }

    /// <summary>Counts this family at a compatible odd prime power, or zero if the orbit supply is insufficient.</summary>
    /// <param name="fieldSize">Arbitrary-precision odd prime power on the catalog's residue.</param>
    public BigInteger Multiplicity(BigInteger fieldSize)
    {
        Catalog.ValidateField(fieldSize);
        return FamilyCount.Evaluate(fieldSize, ClassMultiplicity, OrbitCapacities.Select(c => (c.Required, c.Available)));
    }

    /// <summary>Tests whether this family has members at a compatible odd prime power.</summary>
    /// <param name="fieldSize">Arbitrary-precision odd prime power on the catalog residue.</param>
    public bool ClassExists(BigInteger fieldSize) => Multiplicity(fieldSize) > 0;

    /// <summary>Checks μ, c and all free primaries, including exact signed returns and decorated scalar order.</summary>
    /// <param name="fieldSize">Compatible odd prime power; marked validation retains the source characteristic bound 2⁵³−1.</param>
    /// <param name="eigenvalues">Exact multiplicative phases in turns, with precisely the case-sensitive names in Inputs.</param>
    /// <exception cref="ArgumentException">A field, root, orbit, rational scalar order or input name is incompatible.</exception>
    public void ValidateRepresentative(BigInteger fieldSize, IReadOnlyDictionary<string, Rational> eigenvalues) =>
        GSOClassDomain.Validate(this, fieldSize, eigenvalues);

    private static IEnumerable<IReadOnlyList<string>> Tuples(GSORationalMark m, SOOrientation orientation)
    {
        if (m.Exchanged != null)
        {
            foreach (var label in m.Exchanged.Labels) yield return Array.AsReadOnly(new[] { label });
            yield break;
        }
        if (m.Positive == null && m.Negative == null && orientation != SOOrientation.Unique)
        {
            yield return Array.Empty<string>();
            yield break;
        }
        var first = 0; var second = 0;
        if (orientation == SOOrientation.Odd) { if (m.Negative != null) second = 1; else if (m.Positive != null) first = 1; }
        yield return Tuple(first, second);
        if (m.Positive != null && m.Negative != null && (m.Positive.Labels.Count == 2 || m.Negative.Labels.Count == 2))
            yield return Tuple(m.Positive.Labels.Count - 1 - first, m.Negative.Labels.Count - 1 - second);
        IReadOnlyList<string> Tuple(int a, int b) => Array.AsReadOnly(new[] { m.Positive?.Labels[a], m.Negative?.Labels[b] }
            .OfType<string>().ToArray());
    }

    private static string Name(GSOProfile p, int order)
    {
        var data = new Dictionary<string, object>
        {
            ["kind"] = p.Branch == MultiplierSquareClass.Square ? "square" : "nonsquare",
            ["primary"] = p.Primary.Select(b => new { degree = b.Degree, sign = b.Sign, partition = b.Partition }).ToArray(),
            ["scalarOrder"] = order
        };
        if (p.Positive != null) data["plusOne"] = Block(p.Positive);
        if (p.Negative != null) data["minusOne"] = Block(p.Negative);
        if (p.Branch == MultiplierSquareClass.Square) data["orientation"] = p.FirstOrientation.ToString().ToLowerInvariant();
        else if (p.Exchanged != null) data["returnLabel"] = p.Exchanged.Labels[0];
        return JsonSerializer.Serialize(data, Json);
        static object Block(OrthogonalBlockChoice b) => new
        {
            rank = b.Rank,
            unipotentLabel = b.Labels[0],
            form = b.WittSign == 1 ? "split" : "nonsplit"
        };
    }
}
