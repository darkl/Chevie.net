namespace Chevie;

/// <summary>A scalar orbit of full isometry classes in O±(2n,q)/{±I} for odd q.</summary>
/// <remarks>The two lifts exchange the fixed spaces with their rational marks and
/// translate every free root by half a turn. Determinant reversal already acts in O.</remarks>
public sealed class POImageClassFamily
{
    private readonly Lazy<LaurentPolynomial> centralizer, size;
    internal IsometryScalarOrbit Orbit { get; }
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
    public bool SelfDualFixed => Orbit.SelfDualFixed;
    /// <summary>Order two if the O class is conjugate to its negative, and one otherwise.</summary>
    public int ScalarOrder => Orbit.Order;
    /// <summary>Stabilizer in full isometry conjugacy. Every determinant frame is available in O.</summary>
    public int FullScalarOrder => Orbit.FullOrder;
    /// <summary>Free signed primary orbits of the chosen lift.</summary>
    public IReadOnlyList<ReciprocalOrbit> Orbits => Lift.Class.Orbits;
    /// <summary>Named eigenvalue inputs and their field degrees.</summary>
    public IReadOnlyList<(string Name, long FieldDegree)> Inputs => Lift.Class.Inputs;
    /// <summary>Distinct trace requirements before imposing scalar symmetry.</summary>
    public IReadOnlyList<(int Degree, int Sign, int Required, LaurentPolynomial Available)> Capacities =>
        Lift.Class.OrbitCapacities;
    /// <summary>Number of projective classes in this scalar stratum on the selected residue branch.</summary>
    public LaurentPolynomial Multiplicity => Orbit.Multiplicity;
    /// <summary>Order of the O centralizer multiplied by ScalarOrder/2.</summary>
    public LaurentPolynomial CentralizerOrder => centralizer.Value;
    /// <summary>Size of an O class divided by its scalar stabilizer order.</summary>
    public LaurentPolynomial ClassSize => size.Value;

    internal OrthogonalClassCount Count => Orbit.Count;

    private POImageClassFamily(FamilyIdentity identity, int index, OEvenClassFamily lift, IsometryScalarOrbit orbit)
    {
        (Lift, Orbit) = (lift, orbit);
        Label = orbit.Label(lift.Label);
        Id = identity.Id("class", index, Label);
        centralizer = new(() => orbit.Centralizer(lift.Class.CentralizerOrder));
        size = new(() => orbit.Size(lift.Class.ClassSize));
    }

    internal static IEnumerable<POImageClassFamily> Enumerate(FamilyIdentity identity, OEvenClassCatalog cover)
    {
        var index = 0;
        foreach (var lift in cover.ClassTypes)
        foreach (var orbit in OrthogonalScalarAction.Orbits(lift.Class))
            yield return new(identity, index++, lift, orbit);
    }
}
