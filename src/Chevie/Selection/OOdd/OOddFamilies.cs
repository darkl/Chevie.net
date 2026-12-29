namespace Chevie;

/// <summary>Odd-dimensional isometries and their finite projective images.</summary>
public enum OddOrthogonalIsometryKind
{
    /// <summary>All isometries, with central scalar ±I.</summary>
    Full,
    /// <summary>The image of O in the projective linear group.</summary>
    ProjectiveImage,
    /// <summary>The image of SO in the projective linear group.</summary>
    ProperProjectiveImage
}

/// <summary>An irreducible of odd O or a finite image, with its normalized SO row.</summary>
public sealed class OOddCharacterFamily
{
    internal OddOrthogonalRow Source { get; }
    /// <summary>Stable identifier scoped to the group, dimension and field residue.</summary>
    public string Id { get; }
    /// <summary>Ordered SO label followed in O by the action of −I.</summary>
    public string Label { get; }
    /// <summary>Value of the central character at −I in O, or null in a projective image.</summary>
    public int? CentralSign { get; }
    /// <summary>Restriction to SO, including its own SO identifier.</summary>
    public ReciprocalCharacterFamily Orthogonal => Source.Family;
    /// <summary>Unipotent symbol on the dual +1 space.</summary>
    public ReciprocalSymbol PositiveSymbol => Orthogonal.Positive;
    /// <summary>Unipotent symbol on the dual −1 space when present.</summary>
    public ReciprocalSymbol? NegativeSymbol => Orthogonal.Negative;
    /// <summary>Signed reciprocal dual orbits in determinant order.</summary>
    public IReadOnlyList<ReciprocalOrbit> Orbits => Orthogonal.Orbits;
    /// <summary>Free character exponents and their cyclic moduli. The central sign is fixed.</summary>
    public IReadOnlyList<(string Name, LaurentPolynomial Modulus)> Inputs { get; }
    /// <summary>Degree of each irreducible in the family.</summary>
    public LaurentPolynomial Degree => Source.Degree;
    /// <summary>Number of characters for this choice of central action.</summary>
    public LaurentPolynomial Multiplicity => Orthogonal.Multiplicity;
    /// <summary>Required and available disjoint dual orbits by signed degree.</summary>
    public IReadOnlyList<(int Degree, int Sign, int Required, LaurentPolynomial Available)> Capacities => Orthogonal.Capacities;

    internal OOddCharacterFamily(FamilyIdentity identity, int index, OddOrthogonalRow source, int? sign)
    {
        (Source, CentralSign) = (source, sign);
        Label = OOddCharacterSelector.Label(Orthogonal.Label, sign);
        Id = identity.Id("character", index, Label);
        Inputs = Array.AsReadOnly(Orbits.Select(o => (o.Name, o.Modulus)).ToArray());
    }
}

/// <summary>A class of odd O or a finite image in the coordinates g = c h with h in SO.</summary>
public sealed class OOddClassFamily
{
    /// <summary>Stable identifier scoped to the group, dimension and field residue.</summary>
    public string Id { get; }
    /// <summary>Ordered SO label followed in O by the scalar c.</summary>
    public string Label { get; }
    /// <summary>Determinant c of the isometry, or null for the image represented by h.</summary>
    public int? ScalarSign { get; }
    /// <summary>Class family of h, including its own SO identifier.</summary>
    public ReciprocalClassFamily Orthogonal { get; }
    /// <summary>Normalized SO Jordan profile shared by g and −g.</summary>
    public SOOddJordanClass OrthogonalClass => Orthogonal.OddClass!.Value;
    /// <summary>Rational fixed-space labels of h, including discriminants and Witt signs.</summary>
    public IReadOnlyList<ReciprocalBlock> Blocks => Orthogonal.Blocks;
    /// <summary>Free reciprocal eigenvalue orbits of h.</summary>
    public IReadOnlyList<ReciprocalOrbit> Orbits => Orthogonal.Orbits;
    /// <summary>Named roots of h and their containing field degrees.</summary>
    public IReadOnlyList<(string Name, long FieldDegree)> Inputs { get; }
    /// <summary>Number of classes for this fixed component.</summary>
    public LaurentPolynomial Multiplicity => Orthogonal.Multiplicity;
    /// <summary>Centralizer order, including both scalar signs in O.</summary>
    public LaurentPolynomial CentralizerOrder => ScalarSign.HasValue ? 2 * Orthogonal.CentralizerOrder : Orthogonal.CentralizerOrder;
    /// <summary>Size of the class of h, unchanged by the direct scalar factor.</summary>
    public LaurentPolynomial ClassSize => OrthogonalClass.ClassSize;
    /// <summary>Required and available disjoint eigenvalue orbits by signed degree.</summary>
    public IReadOnlyList<(int Degree, int Sign, int Required, LaurentPolynomial Available)> Capacities => Orthogonal.Capacities;

    internal OOddClassFamily(FamilyIdentity identity, int index, ReciprocalClassFamily orthogonal, int? sign)
    {
        (Orthogonal, ScalarSign) = (orthogonal, sign);
        Label = OOddCharacterSelector.Label(orthogonal.Label, sign);
        Id = identity.Id("class", index, Label);
        Inputs = Array.AsReadOnly(Orbits.Select(o => (o.Name, o.FieldDegree)).ToArray());
    }
}
