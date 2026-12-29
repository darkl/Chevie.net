namespace Chevie;

/// <summary>Clifford choice for a character of the full even-dimensional isometry group.</summary>
public enum OEvenExtension
{
    /// <summary>The positive marked extension of a graph-invariant SO character.</summary>
    Positive = 1,
    /// <summary>The second extension, obtained by tensoring the positive one with the determinant.</summary>
    Negative = -1,
    /// <summary>The unique irreducible induced from the two exchanged SO frames.</summary>
    Induced = 0
}

/// <summary>An ordinary O±(2n,q) family with its ordered restriction to SO, for odd q.</summary>
/// <remarks>A determinant-reversing isometry exchanges the two frames of a degenerate pair.
/// When the SO label carries a constituent sign, each constituent has its own two extensions.</remarks>
public sealed class OEvenCharacterFamily
{
    private readonly Lazy<LaurentPolynomial> degree;
    /// <summary>Dimension 2n of the quadratic space.</summary>
    public int Dimension => Orthogonal.Dimension;
    /// <summary>+1 for split or −1 for nonsplit.</summary>
    public int WittSign => Orthogonal.WittSign;
    /// <summary>Replay ID bound to O, dimension, Witt form, odd field residue and character side.</summary>
    public string Id { get; }
    /// <summary>Native SO label with its outer extension or induction suffix.</summary>
    public string Label { get; }
    /// <summary>First SO row with its original symbols, spinor twist and constituent or frame mark.</summary>
    public SOEvenCharacterFamily Orthogonal => Restriction[0];
    /// <summary>One invariant SO character or the two exchanged characters in even, odd order.</summary>
    public IReadOnlyList<SOEvenCharacterFamily> Restriction { get; }
    /// <summary>Signed extension or induction from an exchanged pair.</summary>
    public OEvenExtension Extension { get; }
    /// <summary>Action of determinant reversal on the SO row, either invariant or orientation exchange.</summary>
    public OrthogonalGraphAction GraphAction => Extension == OEvenExtension.Induced
        ? OrthogonalGraphAction.Orientation : OrthogonalGraphAction.Invariant;
    /// <summary>Size of the SO graph orbit underlying this family.</summary>
    public int GraphOrbitSize => Restriction.Count;
    /// <summary>Order of the stabilizer under determinant twist, two precisely for induction.</summary>
    public int DeterminantTwistStabilizer => Restriction.Count;
    /// <summary>Free reciprocal dual orbits in the SO input order.</summary>
    public IReadOnlyList<ReciprocalOrbit> Orbits => Orthogonal.Orbits;
    /// <summary>Exponent names k1, k2, … with moduli qᵈ − sign.</summary>
    public IReadOnlyList<(string Name, LaurentPolynomial Modulus)> Inputs { get; }
    /// <summary>Zero-based pairs of matching signed degrees that must have disjoint full orbits.</summary>
    public IReadOnlyList<(int Left, int Right)> DistinctOrbitPairs { get; }
    /// <summary>Required and available distinct orbits for each signed degree.</summary>
    public IReadOnlyList<(int Degree, int Sign, int Required, LaurentPolynomial Available)> Capacities => Orthogonal.Capacities;
    /// <summary>Number of irreducibles with this Clifford choice, counting the common orbit parameters once.</summary>
    public LaurentPolynomial Multiplicity => Orthogonal.Multiplicity;
    /// <summary>Generic irreducible degree, the sum of the degrees in the SO restriction.</summary>
    public LaurentPolynomial Degree => degree.Value;

    internal OEvenCharacterFamily(FamilyIdentity identity, int index, SOEvenCharacterFamily[] restriction,
        OEvenExtension extension)
    {
        Restriction = Array.AsReadOnly(restriction);
        Extension = extension;
        var mark = extension switch { OEvenExtension.Positive => "1", OEvenExtension.Negative => "-1", _ => "induced" };
        Label = Orthogonal.Label + " outer " + mark;
        Id = identity.Id("character", index, Label);
        Inputs = Array.AsReadOnly(Orbits.Select(o => (o.Name, o.Modulus)).ToArray());
        DistinctOrbitPairs = ReciprocalProfile.DistinctPairs(Orbits);
        degree = new(() => GraphOrbitSize == 1 ? Orthogonal.Degree : 2 * Orthogonal.Degree);
    }
}
