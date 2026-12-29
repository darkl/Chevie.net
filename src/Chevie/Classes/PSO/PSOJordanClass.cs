using System.Numerics;

namespace Chevie;

/// <summary>A proper adjoint class profile on a marked GSO lift over an odd field.</summary>
/// <remarks>FullScalarOrder determines the decorated trace stratum. ScalarOrder is the
/// stabilizer in the proper group. They differ precisely when negation exchanges orientations.</remarks>
public sealed class PSOJordanClass
{
    private readonly Lazy<LaurentPolynomial> centralizer, size;
    /// <summary>Underlying GSO profile, retaining the supplied orientation and both rooted marks.</summary>
    public GSOJordanClass Lift { get; }
    /// <summary>The square branch consists of the image of SO(q) in the adjoint group.</summary>
    public MultiplierSquareClass MultiplierSquareClass => Lift.Catalog.MultiplierSquareClass;
    /// <summary>Canonical proper frame. An exchanged pair is represented by the even frame.</summary>
    public SOOrientation Orientation => FusedOrientations ? SOOrientation.Even : Lift.Orientation;
    /// <summary>Whether multiplication by −1 joins the two proper GSO orientations.</summary>
    public bool FusedOrientations => ScalarOrder != FullScalarOrder;
    /// <summary>Order of the scalar stabilizer of the full GO class, as recorded in the native label.</summary>
    public int FullScalarOrder => Lift.FullScalarOrder;
    /// <summary>Order of the scalar stabilizer of one GSO lift.</summary>
    public int ScalarOrder => Lift.ScalarOrder;
    /// <summary>Number (q−1)/ScalarOrder of GSO classes above each adjoint class.</summary>
    public LaurentPolynomial ScalarFiber { get; }
    /// <summary>Connected label tuples, in the native order of rational marks and orientations.</summary>
    public IReadOnlyList<IReadOnlyList<string>> Representatives { get; }
    /// <summary>Named multiplier, root and primary turns with their containing field degrees.</summary>
    public IReadOnlyList<(string Name, long FieldDegree)> Inputs => Lift.Inputs;
    /// <summary>Required and available signed primary orbits.</summary>
    public IReadOnlyList<(int Degree, int Sign, int Required, LaurentPolynomial Available)> OrbitCapacities => Lift.OrbitCapacities;
    /// <summary>Exact multiplicity of this projective family on the selected odd residue.</summary>
    public LaurentPolynomial ClassMultiplicity { get; }
    /// <summary>Order of the rational adjoint centralizer.</summary>
    public LaurentPolynomial CentralizerOrder => centralizer.Value;
    /// <summary>Size of one conjugacy class under the proper adjoint group.</summary>
    public LaurentPolynomial ClassSize => size.Value;

    internal PSOJordanClass(GSOJordanClass lift)
    {
        Lift = lift;
        ScalarFiber = (LaurentPolynomial.Variable - 1) * new Rational(1, ScalarOrder);
        // Each orientation covers (q−1)/2 multipliers. An exchanged pair
        // supplies both orientations but has half the full scalar stabilizer.
        ClassMultiplicity = lift.ClassMultiplicity * new Rational(FullScalarOrder, 2);
        centralizer = new(() => lift.CentralizerOrder.DivideExact(ScalarFiber));
        size = new(() => lift.ClassSize * new Rational(1, ScalarOrder));
        Representatives = FusedOrientations && (lift.Positive != null || lift.Negative != null)
            ? Array.AsReadOnly(lift.RationalMarks.SelectMany(m =>
                OrthogonalConnectedTuples.Read(m.Positive, m.Negative, SOOrientation.Even)
                    .Concat(OrthogonalConnectedTuples.Read(m.Positive, m.Negative, SOOrientation.Odd))).ToArray())
            : lift.Representatives;
    }

    /// <summary>Counts realized quotient classes, including the small-field orbit constraints.</summary>
    /// <param name="fieldSize">Arbitrary-precision odd prime power on the catalog residue.</param>
    public BigInteger Multiplicity(BigInteger fieldSize)
    {
        Lift.Catalog.ValidateField(fieldSize);
        return Count(fieldSize);
    }

    internal BigInteger Count(BigInteger q) =>
        FamilyCount.Evaluate(q, ClassMultiplicity, OrbitCapacities.Select(c => (c.Required, c.Available)));

    /// <summary>Checks the lift, including the full decorated scalar order before proper descent.</summary>
    /// <param name="fieldSize">Compatible odd prime power with characteristic at most 2⁵³−1.</param>
    /// <param name="eigenvalues">Named rational turns of the GSO lift.</param>
    public void ValidateRepresentative(BigInteger fieldSize, IReadOnlyDictionary<string, Rational> eigenvalues) =>
        Lift.ValidateRepresentative(fieldSize, eigenvalues);
}

/// <summary>One native PSO class family and the ordered GSO families above it.</summary>
public sealed class PSOClassFamily
{
    /// <summary>Exact adjoint class ID scoped to the dimension, form and field residue.</summary>
    public string Id { get; }
    /// <summary>Native label including the full scalar order and canonical orientation.</summary>
    public string Label => Lift.Label;
    /// <summary>Canonical lift used for the selected ordinary expression.</summary>
    public GSOClassFamily Lift => Lifts[0];
    /// <summary>One lift family, or the even and odd families in order when negation exchanges them.</summary>
    public IReadOnlyList<GSOClassFamily> Lifts { get; }
    /// <summary>Marked adjoint profile with rational centralizer and scalar fiber.</summary>
    public PSOJordanClass Class { get; }
    /// <summary>Exact number of rational adjoint classes in the family.</summary>
    public LaurentPolynomial Multiplicity => Class.ClassMultiplicity;

    private PSOClassFamily(FamilyIdentity identity, int index, GSOClassFamily[] lifts)
    {
        Lifts = Array.AsReadOnly(lifts);
        Id = identity.Id("class", index, Label);
        Class = new(Lift.Class);
    }

    internal static IEnumerable<PSOClassFamily> Enumerate(FamilyIdentity identity, IEnumerable<GSOClassFamily> families)
    {
        var index = 0;
        using var source = families.GetEnumerator();
        while (source.MoveNext())
        {
            var first = source.Current;
            var c = first.Class;
            if (c.ScalarOrder == c.FullScalarOrder)
            {
                yield return new(identity, index++, [first]);
                continue;
            }
            if (c.Orientation != SOOrientation.Even || !source.MoveNext() ||
                source.Current.Class.Orientation != SOOrientation.Odd || source.Current.Class.SourceName != c.SourceName)
                throw new ArithmeticException("Scalar exchange requires consecutive even and odd lifts of one profile.");
            yield return new(identity, index++, [first, source.Current]);
        }
    }
}
