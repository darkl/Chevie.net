using System.Numerics;

namespace Chevie;

/// <summary>A dual coordinate after compression by a divisor of the constituent order.</summary>
/// <param name="Degree">Signed period in the smaller GL or GU row.</param>
/// <param name="SourceCoordinate">Zero-based expanded factor of the full lift supplying the phase β.</param>
/// <param name="FrobeniusPower">Position j in that signed orbit.</param>
/// <param name="Power">Multiplier d in d(εq)^j β + Shift.</param>
/// <param name="Shift">Translation (d−1)/2 in turns.</param>
public readonly record struct DeterminantCoordinate(int Degree, int SourceCoordinate, int FrobeniusPower,
    int Power, Rational Shift)
{
    internal BigInteger Exponent(BigInteger q, Rational[] dual, int step) => step == 1
        ? new SLTraceCoordinate(SourceCoordinate, FrobeniusPower, Power, Shift).Exponent(q, dual, Degree)
        : new SUTraceCoordinate(SourceCoordinate, FrobeniusPower, Power, Shift).Exponent(q, dual, Degree);
}

/// <summary>One signed norm power in a formal character argument.</summary>
/// <param name="Orbit">Class variable x1, x2, … in expanded primary order.</param>
/// <param name="FieldDegree">Containing field degree over the field of order q.</param>
/// <param name="NormDegree">Target degree for the norm. Equal degrees give the identity.</param>
/// <param name="InverseConjugatePower">Zero for the original input, or j for its inverse q^j conjugate before the norm.</param>
/// <param name="FrobeniusPower">Ordinary q-Frobenius power after taking the norm.</param>
/// <param name="Exponent">Signed power of the result.</param>
public readonly record struct DeterminantNormPower(string Orbit, long FieldDegree, long NormDegree,
    int InverseConjugatePower, long FrobeniusPower, int Exponent);

/// <summary>One ordered trace summand before multiplication by the common central phase.</summary>
/// <param name="Order">Divisor d of the constituent order, with ambient term d = 1.</param>
/// <param name="Coefficient">Fourier weight, Green coefficient and normalized Gauss factor.</param>
/// <param name="Coordinates">Compressed character coordinates in argument order.</param>
/// <param name="Arguments">One product of norm powers per coordinate. An empty product equals one.</param>
public sealed record DeterminantTerm(int Order, CyclotomicHalfPolynomial Coefficient,
    IReadOnlyList<DeterminantCoordinate> Coordinates, IReadOnlyList<IReadOnlyList<DeterminantNormPower>> Arguments);

/// <summary>One possible pair of residues for q = p^f on a quadratic Gauss branch.</summary>
/// <param name="Prime">p modulo four.</param>
/// <param name="Exponent">f modulo four.</param>
public readonly record struct GaussResidue(int Prime, int Exponent);

/// <summary>A symbolic sum with one common absolute-trace normalization.</summary>
/// <param name="FieldResidue">q modulo four, or null for an unconditional sum on this determinant branch.</param>
/// <param name="Alternatives">Allowed pairs of residues modulo four. Empty for an unconditional sum.</param>
/// <param name="Terms">Divisor order followed by the full-group term order, retaining zero Fourier weights.</param>
public sealed record DeterminantCase(int? FieldResidue, IReadOnlyList<GaussResidue> Alternatives,
    IReadOnlyList<DeterminantTerm> Terms)
{
    /// <summary>Checks this case's Gauss condition at q = p^f. The field branch is checked separately.</summary>
    public bool Admits(BigInteger fieldSize) => Matches(PrimePower.Validate(fieldSize));

    internal bool Matches(PrimePower field) => Matches(field, FieldResidue, Alternatives);

    internal static bool Matches(PrimePower field, int? residue, IReadOnlyList<GaussResidue> alternatives) =>
        residue == null || (field.Size % 4 == residue.Value &&
            alternatives.Contains(new GaussResidue((int)(field.Characteristic % 4), field.Exponent % 4)));
}

/// <summary>Common phase exp(2πi(w·t + sξ)) on the normalized central lift.</summary>
/// <remarks>The attachment b and Frobenius M are in the branch basis. With scalar weight s,
/// torus weight w and extension i, s = b·w + mi. The correcting scalar ξ and torus point t
/// satisfy (qM−I)t = b(1−εq)ξ modulo integral coordinates.</remarks>
public sealed class DeterminantCentralFactor
{
    /// <summary>Period q−ε of the scalar group.</summary>
    public LaurentPolynomial ScalarModulus { get; }
    /// <summary>Multiplier 1−εq of ξ in the Frobenius discrepancy.</summary>
    public LaurentPolynomial ScalarDiscrepancy { get; }
    /// <summary>Partition sizes in expanded row order. Their dot product with the exponents cancels s modulo q−ε.</summary>
    public IReadOnlyList<int> ScalarCoefficients { get; }
    /// <summary>Partition sizes in expanded class order. Their dot product with the cyclic exponents gives the determinant exponent.</summary>
    public IReadOnlyList<int> ClassCoefficients { get; }

    internal DeterminantCentralFactor(int step, DeterminantCharacterFamily row, DeterminantClassFamily column)
    {
        ScalarModulus = LaurentPolynomial.Variable - step;
        ScalarDiscrepancy = 1 - step * LaurentPolynomial.Variable;
        ScalarCoefficients = Array.AsReadOnly(row.Expanded.Select(s => s.Partition.Sum()).ToArray());
        ClassCoefficients = Array.AsReadOnly(column.Expanded.Select(s => s.Partition.Sum()).ToArray());
    }

    internal static Rational Phase(DeterminantCharacter row, DeterminantClass column)
    {
        var phase = row.ScalarWeight * column.Scalar;
        for (var i = 0; i < row.TorusWeight.Count; i++) phase += row.TorusWeight[i] * column.Torus[i];
        return TypeAClassPhases.ModuloOne(phase);
    }
}
