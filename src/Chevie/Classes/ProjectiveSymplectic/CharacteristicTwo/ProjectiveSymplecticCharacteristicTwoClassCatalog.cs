using System.Numerics;

namespace Chevie;

/// <summary>The finite-image or full rational adjoint symplectic quotient.</summary>
/// <remarks>Their rational groups agree in characteristic two, while their native lift charts and IDs differ.</remarks>
public enum SymplecticQuotientKind
{
    /// <summary>The image of Sp in the adjoint group, denoted PSp.</summary>
    FiniteImage,
    /// <summary>The full rational adjoint group GSp/F_q^×, denoted PGSp.</summary>
    Adjoint
}

/// <summary>Arbitrary-rank characteristic-two quotient Jordan profiles.</summary>
/// <remarks>PSp uses multiplier-one Sp lifts; PGSp retains original GSp multiplier marks.
/// Both have scalar stabilizer one and preserve every epsilon/rational Sp label.</remarks>
public sealed class ProjectiveSymplecticCharacteristicTwoClassCatalog
{
    internal GSpCharacteristicTwoClassCatalog LiftCatalog { get; }
    /// <summary>Finite-image or full rational adjoint convention.</summary>
    public SymplecticQuotientKind Quotient { get; }
    /// <summary>Defining dimension of the covering symplectic representation.</summary>
    public int Dimension => LiftCatalog.Dimension;
    /// <summary>Symplectic rank n.</summary>
    public int Rank => LiftCatalog.Rank;
    /// <summary>Order |Sp(2n,q)| of both rational quotients.</summary>
    public LaurentPolynomial GroupOrder => LiftCatalog.IsometryCatalog.GroupOrder;
    /// <summary>Native ordered decorated profiles, with no rational-label fusion.</summary>
    public IEnumerable<ProjectiveSymplecticCharacteristicTwoJordanClass> ClassTypes =>
        LiftCatalog.ClassTypes.Select(c => new ProjectiveSymplecticCharacteristicTwoJordanClass(Quotient, c));

    /// <summary>Creates a symbolic quotient catalog without selecting a field.</summary>
    /// <param name="dimension">Positive even vector dimension 2n.</param>
    /// <param name="quotient">Finite-image PSp or full rational adjoint PGSp.</param>
    public ProjectiveSymplecticCharacteristicTwoClassCatalog(int dimension, SymplecticQuotientKind quotient)
        : this(new GSpCharacteristicTwoClassCatalog(dimension), quotient) { }

    internal ProjectiveSymplecticCharacteristicTwoClassCatalog(GSpCharacteristicTwoClassCatalog cover, SymplecticQuotientKind quotient)
    {
        if (!Enum.IsDefined(quotient)) throw new ArgumentOutOfRangeException(nameof(quotient));
        Quotient = quotient;
        LiftCatalog = quotient == SymplecticQuotientKind.Adjoint ? cover : new(cover.IsometryCatalog, GSpMultiplier.One);
    }
    /// <summary>Normalizes a supplied Jordan profile in this quotient's lift convention.</summary>
    /// <param name="primary">One decoration per distinct non-self-dual trace orbit.</param>
    /// <param name="selfDual">Optional characteristic-two epsilon/rational decoration.</param>
    public ProjectiveSymplecticCharacteristicTwoJordanClass ClassInfo(SpPrimary[] primary, SpCharacteristicTwoBlock? selfDual = null) =>
        new(Quotient, LiftCatalog.ClassInfo(primary, selfDual));
    /// <summary>Counts primitive trace orbits of one degree and return sign.</summary>
    /// <param name="degree">Positive trace degree.</param><param name="sign">Split +1 or nonsplit −1.</param>
    public LaurentPolynomial OrbitCount(int degree, int sign) => LiftCatalog.OrbitCount(degree, sign);
    /// <summary>Counts rational quotient classes at an arbitrary-precision power of two.</summary>
    /// <param name="fieldSize">Power of two, at least two.</param>
    public BigInteger ClassCount(BigInteger fieldSize) => LiftCatalog.ClassCount(fieldSize);
    /// <summary>Lazily retains realizable profiles and their exact class multiplicities.</summary>
    /// <param name="fieldSize">Arbitrary-precision power of two.</param>
    public IEnumerable<(ProjectiveSymplecticCharacteristicTwoJordanClass Class, BigInteger Multiplicity)> Specialize(BigInteger fieldSize) =>
        LiftCatalog.Specialize(fieldSize).Select(c => (new ProjectiveSymplecticCharacteristicTwoJordanClass(Quotient, c.Class), c.Multiplicity));
}
