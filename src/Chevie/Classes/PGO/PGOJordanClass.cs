using System.Numerics;

namespace Chevie;

/// <summary>A rational class profile of PGO±(2n,q) on an even-dimensional GO lift at odd q.</summary>
/// <remarks>For scalar stabilizer s the fiber has (q−1)/s GO classes. The stabilizer
/// accounts for all primary partitions and the common action on the two rooted marks.</remarks>
public sealed class PGOJordanClass
{
    private readonly Lazy<LaurentPolynomial> centralizer, size;
    /// <summary>Canonical GO profile, including the full isometry marks and proper orientations.</summary>
    public GOJordanClass Lift { get; }
    /// <summary>Square class of the lift multiplier, invariant under rational scalar multiplication.</summary>
    public MultiplierSquareClass MultiplierSquareClass => Lift.Catalog.MultiplierSquareClass;
    /// <summary>Relative determinant +1 on the proper component and −1 on the outer component.</summary>
    public int DeterminantSign => Lift.DeterminantSign;
    /// <summary>Order one or two of the rational scalar stabilizer of the decorated lift.</summary>
    public int ScalarOrder => Lift.ScalarOrder;
    /// <summary>Number of full GO classes above each projective class.</summary>
    public LaurentPolynomial ScalarFiber => Lift.ScalarFiber;
    /// <summary>Ordered rational label tuples, including fused orientations and discriminant marks.</summary>
    public IReadOnlyList<IReadOnlyList<string>> Representatives => Lift.Representatives;
    /// <summary>GO lift variables mu, c and the free eigenvalues, with their field degrees.</summary>
    public IReadOnlyList<(string Name, long FieldDegree)> Inputs => Lift.Inputs;
    /// <summary>Distinct signed trace orbits required by the primary decorations.</summary>
    public IReadOnlyList<(int Degree, int Sign, int Required, LaurentPolynomial Available)> OrbitCapacities => Lift.OrbitCapacities;
    /// <summary>Exact family multiplicity in the full scalar quotient on this residue branch.</summary>
    public LaurentPolynomial ClassMultiplicity { get; }
    /// <summary>Projective centralizer order, including scalar stabilizers of the lift.</summary>
    public LaurentPolynomial CentralizerOrder => centralizer.Value;
    /// <summary>Size of a single rational PGO conjugacy class.</summary>
    public LaurentPolynomial ClassSize => size.Value;

    internal PGOJordanClass(GOJordanClass lift)
    {
        Lift = lift;
        // GO records the count per fixed multiplier. There are (q−1)/2
        // multipliers on the branch, and each class projects with fiber (q−1)/s.
        ClassMultiplicity = lift.ClassMultiplicity * new Rational(ScalarOrder, 2);
        centralizer = new(() => lift.CentralizerOrder.DivideExact(ScalarFiber));
        size = new(() => lift.ClassSize * new Rational(1, ScalarOrder));
    }

    /// <summary>Counts this family at a compatible odd prime power, including empty orbit pools.</summary>
    /// <param name="fieldSize">Arbitrary-precision field size in the selected residue.</param>
    public BigInteger Multiplicity(BigInteger fieldSize)
    {
        Lift.Catalog.ValidateField(fieldSize);
        return Count(fieldSize);
    }

    internal BigInteger Count(BigInteger q) =>
        FamilyCount.Evaluate(q, ClassMultiplicity, OrbitCapacities.Select(c => (c.Required, c.Available)));

    /// <summary>Checks the marked GO lift, including its root, trace orbits and scalar stabilizer.</summary>
    /// <param name="fieldSize">Compatible odd prime power with characteristic at most 2⁵³−1.</param>
    /// <param name="eigenvalues">Rational multiplicative turns under the exact input names.</param>
    public void ValidateRepresentative(BigInteger fieldSize, IReadOnlyDictionary<string, Rational> eigenvalues) =>
        Lift.ValidateRepresentative(fieldSize, eigenvalues);
}

/// <summary>A native projective family and its corresponding GO selector entry.</summary>
public sealed class PGOClassFamily
{
    /// <summary>Replay ID scoped to PGO, dimension, Witt form and odd residue.</summary>
    public string Id { get; }
    /// <summary>Native label with component, multiplier, rooted marks, primaries and scalar order.</summary>
    public string Label => Lift.Label;
    /// <summary>Underlying GO family with the original GO replay ID.</summary>
    public GOClassFamily Lift { get; }
    /// <summary>Marked class with projective multiplicity, centralizer and size.</summary>
    public PGOJordanClass Class { get; }
    /// <summary>Exact number of PGO classes in this family.</summary>
    public LaurentPolynomial Multiplicity => Class.ClassMultiplicity;

    internal PGOClassFamily(FamilyIdentity identity, int index, GOClassFamily lift)
    {
        Lift = lift;
        Id = identity.Id("class", index, lift.Label);
        Class = new(lift.Class);
    }
}
