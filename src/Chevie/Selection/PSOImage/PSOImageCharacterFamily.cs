namespace Chevie;

/// <summary>An ordinary SO family acting trivially on −I, with its individual constituent and frame.</summary>
/// <remarks>The exponent of −1 is ScalarOffset(q) + ScalarWeights·k. Each parity assignment
/// is a separate family. The finite image has no free or dependent multiplier exponent.</remarks>
public sealed class PSOImageCharacterFamily
{
    /// <summary>Native finite-image character ID in the selected dimension, Witt form and residue.</summary>
    public string Id => Descent.Id;
    /// <summary>Ordered symbols, free determinant parities, proper embedding and constituent.</summary>
    public string Label => Descent.Label;
    /// <summary>Original SO family, including its component mark and symbolic Fourier expansion.</summary>
    public SOEvenCharacterFamily Lift { get; }
    /// <summary>Free reciprocal orbits in determinant order.</summary>
    public IReadOnlyList<ReciprocalOrbit> Orbits => Lift.Orbits;
    /// <summary>+1 requires an even exponent and −1 requires an odd exponent.</summary>
    public IReadOnlyList<int> QuadraticSigns => Descent.Signs;
    /// <summary>Names and signed torus moduli of the free exponents.</summary>
    public IReadOnlyList<(string Name, LaurentPolynomial Modulus)> Inputs => Descent.Inputs;
    /// <summary>Distinct-orbit requirements in each degree, sign and parity pool.</summary>
    public IReadOnlyList<(int Degree, int Sign, int Quadratic, int Required, LaurentPolynomial Available)> Capacities => Descent.Capacities;
    /// <summary>Contribution of the fixed spaces and the normalized spinor twist to the scalar exponent.</summary>
    public LaurentPolynomial ScalarOffset => Descent.Offset;
    /// <summary>Sizes of the determinant partitions in free-coordinate order.</summary>
    public IReadOnlyList<int> ScalarWeights => Descent.Weights;
    /// <summary>Exact number of irreducibles in this marked parity family.</summary>
    public LaurentPolynomial Multiplicity => Descent.Multiplicity;
    /// <summary>Generic degree, unchanged by descent.</summary>
    public LaurentPolynomial Degree => Lift.Degree;

    internal ProjectiveOrthogonalDescent Descent { get; }
    internal PSOImageCharacterFamily(SOEvenCharacterFamily lift, ProjectiveOrthogonalDescent descent) =>
        (Lift, Descent) = (lift, descent);
}
