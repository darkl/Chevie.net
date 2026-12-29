namespace Chevie;

/// <summary>A family of irreducibles of O±(2n,q)/{±I} with a specified Clifford choice.</summary>
/// <remarks>The action of −I is determined on either SO constituent. Both extensions of an
/// invariant constituent have the same central character because −I has determinant +1.</remarks>
public sealed class POImageCharacterFamily
{
    /// <summary>Native PO-image character ID, scoped to dimension, form and odd residue.</summary>
    public string Id => Descent.Id;
    /// <summary>Ordered symbols, parities, frame or constituent, and outer choice.</summary>
    public string Label => Descent.Label;
    /// <summary>Original O family with its ordered SO restriction.</summary>
    public OEvenCharacterFamily Lift { get; }
    /// <summary>Positive or negative extension, or induction from the two proper frames.</summary>
    public OEvenExtension Extension => Lift.Extension;
    /// <summary>Free dual orbits in determinant order.</summary>
    public IReadOnlyList<ReciprocalOrbit> Orbits => Lift.Orbits;
    /// <summary>Free exponent names and signed moduli.</summary>
    public IReadOnlyList<(string Name, LaurentPolynomial Modulus)> Inputs => Descent.Inputs;
    /// <summary>+1 prescribes an even exponent and −1 an odd exponent.</summary>
    public IReadOnlyList<int> QuadraticSigns => Descent.Signs;
    /// <summary>Distinct orbit requirements for each signed degree and parity.</summary>
    public IReadOnlyList<(int Degree, int Sign, int Quadratic, int Required, LaurentPolynomial Available)> Capacities =>
        Descent.Capacities;
    /// <summary>Fixed contribution to the exponent of −1 from the symbols and spinor twist.</summary>
    public LaurentPolynomial ScalarOffset => Descent.Offset;
    /// <summary>Free determinant weights. ScalarOffset(q) plus their dot product with the starts is even.</summary>
    public IReadOnlyList<int> ScalarWeights => Descent.Weights;
    /// <summary>Number of characters with these parity marks and this Clifford choice.</summary>
    public LaurentPolynomial Multiplicity => Descent.Multiplicity;
    /// <summary>Degree of the O irreducible, including the index for an induced pair.</summary>
    public LaurentPolynomial Degree => Lift.Degree;

    internal ProjectiveOrthogonalDescent Descent { get; }
    internal POImageCharacterFamily(OEvenCharacterFamily lift, ProjectiveOrthogonalDescent descent) =>
        (Lift, Descent) = (lift, descent);
}
