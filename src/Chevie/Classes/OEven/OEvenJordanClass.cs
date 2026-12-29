using System.Numerics;

namespace Chevie;

/// <summary>A marked rational Jordan family of O±(2n,q) in odd characteristic.</summary>
/// <remarks>A <see cref="Proper"/> family contains one or two SO classes for each choice of roots.
/// An <see cref="Outer"/> family specifies both discriminants on its odd-dimensional fixed spaces.</remarks>
public abstract class OEvenJordanClass
{
    private readonly ReciprocalProfile profile;
    internal IReadOnlyList<SpPrimary> Primary => profile.Primary;
    private readonly Lazy<LaurentPolynomial> centralizer, size;
    /// <summary>Ambient dimension, Witt form, odd residue and selection scope.</summary>
    public OEvenClassCatalog Catalog { get; }
    /// <summary>Determinant +1 on the proper component and −1 on the reversing component.</summary>
    public int DeterminantSign { get; }
    /// <summary>Native class title with the fixed-space marks followed by the signed primaries.</summary>
    public string Label { get; }
    /// <summary>Whether the unipotent part on every primary space is the identity.</summary>
    public bool IsSemisimple { get; }
    /// <summary>Distinct orbits of roots under Frobenius and inversion, in native order.</summary>
    public IReadOnlyList<ReciprocalOrbit> Orbits => profile.Orbits;
    /// <summary>Free eigenvalue names x1, x2, … and their extension degrees.</summary>
    public IReadOnlyList<(string Name, long FieldDegree)> Inputs { get; }
    /// <summary>Ordered formal summands of the traces x + x⁻¹.</summary>
    public IEnumerable<(SpDeterminantPower Element, SpDeterminantPower Reciprocal)> TracePairs =>
        Orbits.Select(o => o.TracePair());
    /// <summary>Required and available trace orbits in each signed degree.</summary>
    public IReadOnlyList<(int Degree, int Sign, int Required, LaurentPolynomial Available)> OrbitCapacities =>
        profile.Supply.Capacities;
    /// <summary>Exact number of classes in the family as a polynomial in q.</summary>
    public LaurentPolynomial ClassMultiplicity => profile.Supply.Multiplicity.Value;
    /// <summary>Order of the full isometry centralizer of one marked class.</summary>
    public LaurentPolynomial CentralizerOrder => centralizer.Value;
    /// <summary>Size of one conjugacy class under the full isometry group.</summary>
    public LaurentPolynomial ClassSize => size.Value;
    internal OrthogonalClassCount Count => new(ClassMultiplicity, OrbitCapacities);

    private OEvenJordanClass(OEvenClassCatalog catalog, int determinant, ReciprocalProfile profile,
        string label, bool semisimple, Func<LaurentPolynomial> centralizerOrder)
    {
        (Catalog, DeterminantSign, this.profile, Label, IsSemisimple) = (catalog, determinant, profile, label, semisimple);
        Inputs = Array.AsReadOnly(Orbits.Select(o => (o.Name, o.FieldDegree)).ToArray());
        centralizer = new(centralizerOrder);
        size = new(() => catalog.GroupOrder.DivideExact(CentralizerOrder));
    }

    /// <summary>Counts members at an odd prime power on this residue branch, including empty families.</summary>
    /// <param name="fieldSize">Arbitrary-precision field size q.</param>
    public BigInteger Multiplicity(BigInteger fieldSize)
    {
        SelectorFields.OddResidue(fieldSize, Catalog.QMod4);
        return Count.Evaluate(fieldSize);
    }

    /// <summary>Checks the names, signed Frobenius returns, full periods and disjointness of the marked pairs.</summary>
    /// <param name="fieldSize">Odd prime power in the catalog residue branch.</param>
    /// <param name="eigenvalues">Rational multiplicative turns under exactly the names in <see cref="Inputs"/>.</param>
    public void ValidateRepresentative(BigInteger fieldSize, IReadOnlyDictionary<string, Rational> eigenvalues)
        => ValidatePhases(fieldSize, SelectorPhases.Named(eigenvalues, Orbits.Count, i => Orbits[i].Name));

    internal void ValidatePhases(BigInteger fieldSize, IReadOnlyList<Rational> phases)
    {
        SelectorFields.OddResidue(fieldSize, Catalog.QMod4);
        profile.ValidateOrbits(fieldSize, phases);
    }

    /// <summary>A proper isometry family with its complete fiber of rational SO classes.</summary>
    public sealed class Proper : OEvenJordanClass
    {
        /// <summary>Unique SO frame, or the even frame of a fused pair.</summary>
        public SOEvenJordanClass Canonical => ConnectedClasses[0];
        /// <summary>One SO class or both classes in even, odd order.</summary>
        public IReadOnlyList<SOEvenJordanClass> ConnectedClasses { get; }
        /// <summary>Whether determinant reversal exchanges distinct SO classes.</summary>
        public bool FusedOrientations => ConnectedClasses.Count == 2;
        /// <summary>Equivalent connected labels in +1, −1 order, omitting unoccupied spaces.</summary>
        public IReadOnlyList<IReadOnlyList<string>> Representatives { get; }

        internal Proper(OEvenClassCatalog catalog, SOEvenJordanClass first, SOEvenJordanClass? second)
            : base(catalog, 1, first.Profile, SOEvenClassFamily.Title(first, first.Profile.Shape),
                first.IsSemisimple, () => (second == null ? 2 : 1) * first.CentralizerOrder)
        {
            ConnectedClasses = Array.AsReadOnly(second == null ? new[] { first } : new[] { first, second });
            var tuples = FusedOrientations
                ? OrthogonalConnectedTuples.Fused(first.Positive, first.Negative)
                : OrthogonalConnectedTuples.Read(first.Positive, first.Negative, SOOrientation.Unique);
            Representatives = Array.AsReadOnly(tuples.ToArray());
        }
    }

    /// <summary>A determinant-reversing isometry family with both odd fixed spaces marked.</summary>
    /// <remarks>The negative discriminant is a free sign. The ambient form, odd residue and
    /// signed primary factors determine the positive discriminant from it.</remarks>
    public sealed class Outer : OEvenJordanClass
    {
        /// <summary>Rational unipotent label on the +1 space, including a possible line.</summary>
        public SOOddBlock Positive { get; }
        /// <summary>Rational unipotent label on the −1 space, including a possible line.</summary>
        public SOOddBlock Negative { get; }
        /// <summary>Discriminant sign of the +1 space.</summary>
        public int PositiveDiscriminantSign { get; }
        /// <summary>Discriminant sign of the −1 space.</summary>
        public int NegativeDiscriminantSign { get; }

        internal Outer(OEvenClassCatalog catalog, ReciprocalProfile profile, SOOddBlock positive,
            SOOddBlock negative, int alpha, int beta)
            : base(catalog, -1, profile, Title(positive, negative, alpha, beta, profile.Shape),
                positive.Choice.Identity && negative.Choice.Identity && profile.Primary.All(p => p.Partition[0] == 1),
                () => 4 * OrthogonalBlockChoice.FixedCentralizer([positive.Choice, negative.Choice], profile.Primary))
        {
            (Positive, Negative) = (positive, negative);
            (PositiveDiscriminantSign, NegativeDiscriminantSign) = (alpha, beta);
        }

        private static string Title(SOOddBlock plus, SOOddBlock minus, int alpha, int beta, string shape)
        {
            var label = FormattableString.Invariant($"outer + {plus.UnipotentLabel} {alpha} − {minus.UnipotentLabel} {beta}");
            return shape.Length == 0 ? label : label + " " + shape;
        }
    }
}
