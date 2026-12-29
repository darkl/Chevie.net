using System.Numerics;

namespace Chevie;

/// <summary>A scalar orbit of full isometry classes in O±(2n,q)/{±I} for odd q.</summary>
/// <remarks>The two lifts exchange the fixed spaces with their rational marks and
/// translate every free root by half a turn. Determinant reversal already acts in O.</remarks>
public sealed class POImageClassFamily
{
    private readonly Lazy<LaurentPolynomial> centralizer, size;
    /// <summary>Native PO-image class ID, scoped to dimension, Witt form and residue.</summary>
    public string Id { get; }
    /// <summary>Canonical O label followed by the scalar stabilizer order.</summary>
    public string Label { get; }
    /// <summary>Canonical isometry family, retaining the SO fiber or the two odd discriminants.</summary>
    public OEvenClassFamily Lift { get; }
    /// <summary>+1 for the proper component and −1 for the reversing component.</summary>
    public int DeterminantSign => Lift.Class.DeterminantSign;
    /// <summary>Whether the O lift contains both proper SO orientations before scalar descent.</summary>
    public bool FusedOrientations => Lift.Class is OEvenJordanClass.Proper { FusedOrientations: true };
    /// <summary>Whether exchanging the fixed spaces preserves their labels, including discriminants.</summary>
    public bool SelfDualFixed { get; }
    /// <summary>Order two if the O class is conjugate to its negative, and one otherwise.</summary>
    public int ScalarOrder { get; }
    /// <summary>Stabilizer in full isometry conjugacy. Every determinant frame is available in O.</summary>
    public int FullScalarOrder => ScalarOrder;
    /// <summary>Free signed primary orbits of the chosen lift.</summary>
    public IReadOnlyList<ReciprocalOrbit> Orbits => Lift.Class.Orbits;
    /// <summary>Named eigenvalue inputs and their field degrees.</summary>
    public IReadOnlyList<(string Name, long FieldDegree)> Inputs => Lift.Class.Inputs;
    /// <summary>Distinct trace requirements before imposing scalar symmetry.</summary>
    public IReadOnlyList<(int Degree, int Sign, int Required, LaurentPolynomial Available)> Capacities =>
        Lift.Class.OrbitCapacities;
    /// <summary>Number of projective classes in this scalar stratum on the selected residue branch.</summary>
    public LaurentPolynomial Multiplicity { get; }
    /// <summary>Order of the O centralizer multiplied by ScalarOrder/2.</summary>
    public LaurentPolynomial CentralizerOrder => centralizer.Value;
    /// <summary>Size of an O class divided by its scalar stabilizer order.</summary>
    public LaurentPolynomial ClassSize => size.Value;

    internal OrthogonalClassCount Count => new(Multiplicity, Capacities);

    private POImageClassFamily(FamilyIdentity identity, int index, OEvenClassFamily lift,
        bool fixedLabels, int order, LaurentPolynomial count)
    {
        (Lift, SelfDualFixed, ScalarOrder, Multiplicity) = (lift, fixedLabels, order, count);
        Label = lift.Label + " scalar " + order;
        Id = identity.Id("class", index, Label);
        centralizer = new(() => lift.Class.CentralizerOrder * new Rational(order, 2));
        size = new(() => lift.Class.ClassSize * new Rational(1, order));
    }

    internal static IEnumerable<POImageClassFamily> Enumerate(FamilyIdentity identity, OEvenClassCatalog cover)
    {
        var index = 0;
        foreach (var lift in cover.ClassTypes)
        {
            var (canonical, fixedLabels) = OrthogonalScalarAction.Profile(lift.Class);
            if (!canonical) continue;
            foreach (var (order, count) in OrthogonalScalarAction.IsometryOrbits(
                lift.Class.Primary, lift.Multiplicity, fixedLabels, cover.QMod4))
                yield return new(identity, index++, lift, fixedLabels, order, count);
        }
    }

    internal void ValidateStabilizer(BigInteger q, IReadOnlyDictionary<string, Rational> eigenvalues)
    {
        var primary = Lift.Class.Primary.Select((p, i) => (Inputs[i].Name, p));
        var spectrum = ReciprocalScalarAction.Spectrum(primary, q, eigenvalues);
        ReciprocalScalarAction.Validate(spectrum, SelfDualFixed, ScalarOrder, nameof(eigenvalues));
    }
}
