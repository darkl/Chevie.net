using System.Numerics;

namespace Chevie;

/// <summary>An intrinsically marked characteristic-two PSp or PGSp Jordan profile.</summary>
/// <remarks>The rational scalar kernel of Sp is trivial. In PGSp each GSp lift is normalized
/// by its unique multiplier root; the resulting Sp class retains all epsilon/rational labels.</remarks>
public sealed class ProjectiveSymplecticCharacteristicTwoJordanClass
{
    /// <summary>Finite-image PSp or full adjoint PGSp.</summary>
    public SymplecticQuotientKind Quotient { get; }
    /// <summary>Original lift chart; PSp has multiplier one, PGSp keeps formal mu.</summary>
    public GSpCharacteristicTwoJordanClass Lift { get; }
    /// <summary>Jordan decorations of the uniquely normalized Sp class.</summary>
    public SpCharacteristicTwoJordanClass IsometryClass => Lift.IsometryClass;
    /// <summary>Defining dimension of the cover.</summary>
    public int Dimension => Lift.Dimension;
    /// <summary>Native decorated profile name in the selected quotient convention.</summary>
    public string TypeName { get; }
    /// <summary>Unique-root epsilon and rational label, or null.</summary>
    public SpCharacteristicTwoBlock? SelfDual => Lift.SelfDual;
    /// <summary>Original free eigenvalue orbits of the supplied lift.</summary>
    public IReadOnlyList<GSpTraceOrbit> Primary => Lift.Primary;
    /// <summary>Exactly the original lift input names and containing degrees.</summary>
    public IReadOnlyList<(string Name, long FieldDegree)> Inputs => Lift.Inputs;
    /// <summary>Rational decoration-preserving scalar order, equal to one.</summary>
    public int ScalarOrder => 1;
    /// <summary>Whether every Jordan block has size one.</summary>
    public bool IsSemisimple => Lift.IsSemisimple;
    /// <summary>Exact class multiplicity, equal to that of the normalized Sp profile.</summary>
    public LaurentPolynomial ClassMultiplicity => IsometryClass.ClassMultiplicity;
    /// <summary>Exact full quotient centralizer order, equal to the Sp centralizer.</summary>
    public LaurentPolynomial CentralizerOrder => IsometryClass.CentralizerOrder;
    /// <summary>Cardinality of one rational quotient class.</summary>
    public LaurentPolynomial ClassSize => IsometryClass.ClassSize;
    /// <summary>Required and available trace orbit counts.</summary>
    public IReadOnlyList<(int Degree, int Sign, int Required, LaurentPolynomial Available)> OrbitCapacities => Lift.OrbitCapacities;

    internal ProjectiveSymplecticCharacteristicTwoJordanClass(SymplecticQuotientKind quotient, GSpCharacteristicTwoJordanClass lift)
    {
        (Quotient, Lift) = (quotient, lift);
        TypeName = quotient == SymplecticQuotientKind.FiniteImage ? lift.TypeName :
            lift.TypeName["square|".Length..^1] + ",\"multiplierSquareClass\":\"square\",\"scalarOrder\":1}";
    }
    /// <summary>Counts this rational profile at a power of two.</summary>
    /// <param name="fieldSize">Arbitrary-precision power of two.</param>
    public BigInteger Multiplicity(BigInteger fieldSize) => Lift.Multiplicity(fieldSize);
    /// <summary>Validates original lift turns and returns the canonical Sp turns.</summary>
    /// <param name="fieldSize">Power of two, at least two.</param>
    /// <param name="eigenvalues">Exactly Inputs; PGSp supplies mu, PSp omits it.</param>
    public IReadOnlyDictionary<string, Rational> NormalizeEigenvalues(BigInteger fieldSize,
        IReadOnlyDictionary<string, Rational> eigenvalues) => Lift.NormalizeEigenvalues(fieldSize, eigenvalues);
}
