using System.Numerics;

namespace Chevie;

/// <summary>Fixed-multiplier Jordan profiles for GSp(2n,q) in characteristic two.</summary>
/// <remarks>Every multiplier has a unique base-field square root. Dividing by that root
/// identifies the classes with Sp classes and preserves every epsilon and rational label.
/// Multiplicities here count one fixed multiplier; the ordinary selector counts all q−1.</remarks>
public sealed class GSpCharacteristicTwoClassCatalog
{
    internal SpCharacteristicTwoClassCatalog IsometryCatalog { get; }
    /// <summary>Even defining vector dimension 2n.</summary>
    public int Dimension => IsometryCatalog.Dimension;
    /// <summary>Symplectic rank n.</summary>
    public int Rank => IsometryCatalog.Rank;
    /// <summary>Formal nonzero base-field multiplier, or the constant one.</summary>
    public GSpMultiplier Multiplier { get; }
    /// <summary>Order (q−1)|Sp(2n,q)|.</summary>
    public LaurentPolynomial GroupOrder => (LaurentPolynomial.Variable - 1) * IsometryCatalog.GroupOrder;
    /// <summary>Reiterable profiles in native order, retaining zero small-field multiplicities.</summary>
    public IEnumerable<GSpCharacteristicTwoJordanClass> ClassTypes =>
        IsometryCatalog.ClassTypes.Select(c => new GSpCharacteristicTwoJordanClass(this, c));

    /// <summary>Creates a symbolic catalog without choosing a field or computing character values.</summary>
    /// <param name="dimension">Positive even vector dimension 2n.</param>
    /// <param name="multiplier">Formal mu by default, or multiplier one. The primitive constant −1 excludes this characteristic.</param>
    public GSpCharacteristicTwoClassCatalog(int dimension, GSpMultiplier? multiplier = null)
        : this(new SpCharacteristicTwoClassCatalog(dimension), multiplier) { }

    internal GSpCharacteristicTwoClassCatalog(SpCharacteristicTwoClassCatalog basis, GSpMultiplier? multiplier = null)
    {
        IsometryCatalog = basis;
        Multiplier = multiplier ?? new("mu");
        if (Multiplier.Constant == -1)
            throw new ArgumentException("The primitive order-two constant excludes characteristic two.", nameof(multiplier));
    }

    /// <summary>Normalizes one Jordan profile at the multiplier's unique self-dual root.</summary>
    /// <param name="primary">One decoration per distinct trace polynomial x+mu/x.</param>
    /// <param name="selfDual">Optional characteristic-two epsilon/rational decoration.</param>
    public GSpCharacteristicTwoJordanClass ClassInfo(SpPrimary[] primary, SpCharacteristicTwoBlock? selfDual = null) =>
        new(this, IsometryCatalog.ClassInfo(primary, selfDual));

    /// <summary>Exact primitive trace-orbit supply, excluding x²=mu.</summary>
    /// <param name="degree">Positive Frobenius degree of the trace.</param>
    /// <param name="sign">Split +1 or nonsplit −1 over the trace field.</param>
    public LaurentPolynomial OrbitCount(int degree, int sign) => IsometryCatalog.OrbitCount(degree, sign);

    /// <summary>Counts classes at one fixed multiplier and an arbitrary-precision power of two.</summary>
    /// <param name="fieldSize">Power of two, at least two.</param>
    public BigInteger ClassCount(BigInteger fieldSize) => IsometryCatalog.ClassCount(fieldSize);

    /// <summary>Lazily retains realizable profiles at one fixed multiplier.</summary>
    /// <param name="fieldSize">Arbitrary-precision power of two.</param>
    public IEnumerable<(GSpCharacteristicTwoJordanClass Class, BigInteger Multiplicity)> Specialize(BigInteger fieldSize)
    {
        SelectorFields.CharacteristicTwo(fieldSize);
        return IsometryCatalog.Specialize(fieldSize).Select(c =>
            (new GSpCharacteristicTwoJordanClass(this, c.Class), c.Multiplicity));
    }
}
