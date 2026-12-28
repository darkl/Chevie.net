namespace Chevie;

/// <summary>Clifford choice for extending or inducing a connected GSO character to full GO.</summary>
public enum GOExtension
{
    /// <summary>The positive marked extension of a graph-invariant GSO row.</summary>
    Positive = 1,
    /// <summary>The negative extension, obtained by the relative determinant character.</summary>
    Negative = -1,
    /// <summary>The single irreducible induced from a two-element graph orbit.</summary>
    Induced = 0
}

/// <summary>A native odd-field GO ordinary family with exact connected restriction and extension marks.</summary>
/// <remarks>The connected multiplier lift and the outer determinant extension are distinct choices.
/// OrthogonalRestriction retains multiplicities, including two copies of an SO row for a multiplier graph pair.</remarks>
public sealed class GOCharacterFamily
{
    private readonly Lazy<LaurentPolynomial> degree;
    /// <summary>Even vector dimension, at least four.</summary>
    public int Dimension => Connected.Dimension;
    /// <summary>+1 split or −1 nonsplit.</summary>
    public int WittSign => Connected.WittSign;
    /// <summary>Native GO character ID scoped to dimension, form and odd residue.</summary>
    public string Id { get; }
    /// <summary>Native fixed symbols, determinant shapes, connected lift and outer extension label.</summary>
    public string Label { get; }
    /// <summary>First native GSO row in the ordered restriction.</summary>
    public GSOCharacterFamily Connected => Restriction[0];
    /// <summary>One GSO row for an extension or both distinct GSO rows of an induced graph orbit.</summary>
    public IReadOnlyList<GSOCharacterFamily> Restriction { get; }
    /// <summary>Complete ordered SO restriction, retaining repeated rows and disconnected-series constituents.</summary>
    public IReadOnlyList<SOEvenCharacterFamily> OrthogonalRestriction { get; }
    /// <summary>First marked SO row, retaining physical fixed-factor, constituent and embedding metadata.</summary>
    public SOEvenCharacterFamily Orthogonal => Connected.Orthogonal;
    /// <summary>Positive or negative outer extension, or the unique induced graph label.</summary>
    public GOExtension Extension { get; }
    /// <summary>Action on the connected row: invariant, orientation or multiplier exchange.</summary>
    public OrthogonalGraphAction GraphAction => Connected.GraphAction;
    /// <summary>Size of the graph orbit on GSO, one or two.</summary>
    public int GraphOrbitSize => Restriction.Count;
    /// <summary>Order of the stabilizer under the relative determinant twist, two exactly for induction.</summary>
    public int DeterminantTwistStabilizer => Extension == GOExtension.Induced ? 2 : 1;
    /// <summary>Free dual reciprocal orbits in native input order.</summary>
    public IReadOnlyList<ReciprocalOrbit> Orbits => Connected.Orbits;
    /// <summary>Compressed determinant and omega moduli, with omega last of modulus (q−1)/2.</summary>
    public IReadOnlyList<(string Name, LaurentPolynomial Modulus)> Inputs => Connected.Inputs;
    /// <summary>Full coupled GSO determinant/multiplier relations; these do not independently reduce supplied starts.</summary>
    public IReadOnlyList<GSOCharacterCoordinate> Coordinates => Connected.Coordinates;
    /// <summary>Unitary generator relation powers, null on split factors.</summary>
    public IReadOnlyList<int?> MultiplierPowers => Connected.MultiplierPowers;
    /// <summary>Equal-signed, equal-degree coordinates requiring disjoint full orbits.</summary>
    public IReadOnlyList<(int Left, int Right)> DistinctOrbitPairs => Connected.DistinctOrbitPairs;
    /// <summary>Exact required and available distinct orbit pools.</summary>
    public IReadOnlyList<(int Degree, int Sign, int Required, LaurentPolynomial Available)> Capacities => Connected.Capacities;
    /// <summary>Exact family count, including compressed omega choices and every fixed Clifford label.</summary>
    public LaurentPolynomial Multiplicity => Connected.Multiplicity;
    /// <summary>Positive generic GO degree, equal to the sum of the GSO restriction degrees.</summary>
    public LaurentPolynomial Degree => degree.Value;

    internal GOCharacterFamily(FamilyIdentity identity, int index, GSOCharacterFamily[] restriction, GOExtension extension)
    {
        Restriction = Array.AsReadOnly(restriction);
        OrthogonalRestriction = Array.AsReadOnly(restriction.SelectMany(r => r.Restriction).ToArray());
        Extension = extension;
        var sign = extension switch { GOExtension.Positive => "1", GOExtension.Negative => "-1", _ => "induced" };
        Label = Connected.Label + " outer " + sign;
        Id = identity.Id("character", index, Label);
        degree = new(() => Restriction.Aggregate(LaurentPolynomial.Zero, (sum, r) => sum + r.Degree));
    }
}
