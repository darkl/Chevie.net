namespace Chevie;

/// <summary>A center-trivial GSO ordinary family of the rational adjoint group PSO.</summary>
/// <remarks>The free exponents k retain their original signs and periods. The dependent exponent
/// is (MultiplierConstant − ScalarWeights·k)/2. The connected Clifford lifts already encode
/// the quadratic multiplier twist.</remarks>
public sealed class PSOCharacterFamily
{
    /// <summary>Native PSO ID in this dimension, Witt form and residue branch.</summary>
    public string Id => Descent.Id;
    /// <summary>Ordered symbols, determinant parities, proper embedding and connected Clifford choice.</summary>
    public string Label => Descent.Label;
    /// <summary>Original GSO lift with its native ID, generator relations and ordered SO restriction.</summary>
    public GSOCharacterFamily Lift { get; }
    /// <summary>Free reciprocal orbits in determinant order.</summary>
    public IReadOnlyList<ReciprocalOrbit> Orbits => Lift.Orbits;
    /// <summary>+1 requires an even start and −1 requires an odd start.</summary>
    public IReadOnlyList<int> QuadraticSigns => Descent.Signs;
    /// <summary>Names and signed torus moduli of the free starts, omitting the dependent multiplier.</summary>
    public IReadOnlyList<(string Name, LaurentPolynomial Modulus)> Inputs => Descent.Inputs;
    /// <summary>Exact distinct-orbit requirements in each degree, sign and parity pool.</summary>
    public IReadOnlyList<(int Degree, int Sign, int Quadratic, int Required, LaurentPolynomial Available)> Capacities => Descent.Capacities;
    /// <summary>Scalar contribution from the fixed spaces and the spinor twist in the normalized SO chart.</summary>
    public LaurentPolynomial ScalarOffset => Descent.Offset;
    /// <summary>Sizes of the determinant partitions, in free-coordinate order.</summary>
    public IReadOnlyList<int> ScalarWeights => Descent.Weights;
    /// <summary>Native solution zero. The quadratic twist is included in the connected lift.</summary>
    public int MultiplierSolution => 0;
    /// <summary>The numerator constant −ScalarOffset for the native solution zero.</summary>
    public LaurentPolynomial MultiplierConstant => Descent.Constant;
    /// <summary>Exact count of the parity-decorated family with its Clifford choices fixed.</summary>
    public LaurentPolynomial Multiplicity => Descent.Multiplicity;
    /// <summary>Positive generic degree, unchanged by descent.</summary>
    public LaurentPolynomial Degree => Lift.Degree;

    internal ProjectiveOrthogonalDescent Descent { get; }
    internal PSOCharacterFamily(GSOCharacterFamily lift, ProjectiveOrthogonalDescent descent) =>
        (Lift, Descent) = (lift, descent);
}
