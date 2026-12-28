using System.Numerics;

namespace Chevie;

/// <summary>Native scalar-times-SO Jordan profiles for odd-dimensional GO and GSO at odd q.</summary>
/// <remarks>Counts include all q−1 scalars. The scalar has no action on the SO rational labels.</remarks>
public sealed class GOOddClassCatalog
{
    internal ReciprocalFamilySelector Orthogonal { get; }
    /// <summary>Odd vector dimension, at least three.</summary>
    public int Dimension => checked(2 * Rank + 1);
    /// <summary>SO Lie rank n.</summary>
    public int Rank => Orthogonal.Rank;
    /// <summary>Required residue one or three modulo four.</summary>
    public int QMod4 { get; }
    /// <summary>Order (q−1)|SO(2n+1,q)|, common to both odd-dimensional similitude names.</summary>
    public LaurentPolynomial GroupOrder => (LaurentPolynomial.Variable - 1) * Orthogonal.GroupOrder;
    /// <summary>Reiterable native class profiles, including zero-capacity small-field shapes.</summary>
    public IEnumerable<GOOddJordanClass> ClassTypes => Orthogonal.ClassFamilies.Select(c => new GOOddJordanClass(c.OddClass!.Value));

    /// <summary>Creates a symbolic scalar class catalog without expanding character values.</summary>
    /// <param name="dimension">Odd vector dimension 2n+1, at least three.</param>
    /// <param name="qMod4">Odd residue one or three.</param>
    public GOOddClassCatalog(int dimension, int qMod4 = 1) : this(Create(dimension), qMod4) { }
    private static ReciprocalFamilySelector Create(int dimension)
    {
        if (dimension < 3 || dimension % 2 != 1) throw new ArgumentOutOfRangeException(nameof(dimension));
        return new(dimension / 2, symplectic: false);
    }
    internal GOOddClassCatalog(ReciprocalFamilySelector orthogonal, int qMod4)
    {
        if (qMod4 is not (1 or 3)) throw new ArgumentOutOfRangeException(nameof(qMod4));
        (Orthogonal, QMod4) = (orthogonal, qMod4);
    }
    /// <summary>Checks a supplied SO profile against this defining dimension.</summary>
    /// <param name="orthogonalClass">Complete normalized SO profile of h in g=c h.</param>
    public GOOddJordanClass ClassInfo(SOOddJordanClass orthogonalClass)
    {
        ArgumentNullException.ThrowIfNull(orthogonalClass);
        if (orthogonalClass.Dimension != Dimension) throw new ArgumentException("The SO profile has another vector dimension.", nameof(orthogonalClass));
        return new(orthogonalClass);
    }
    /// <summary>Lazily retains realizable class shapes at a compatible odd prime power.</summary>
    /// <param name="fieldSize">Arbitrary-precision odd prime power on QMod4.</param>
    public IEnumerable<(GOOddJordanClass Class, BigInteger Multiplicity)> Specialize(BigInteger fieldSize)
    {
        SelectorFields.OddResidue(fieldSize, QMod4);
        return Visit();
        IEnumerable<(GOOddJordanClass, BigInteger)> Visit()
        {
            foreach (var c in ClassTypes)
            {
                var count = FamilyCount.Evaluate(fieldSize, c.ClassMultiplicity, c.OrbitCapacities.Select(x => (x.Required, x.Available)));
                if (count > 0) yield return (c, count);
            }
        }
    }
    /// <summary>Counts all rational classes through compressed scalar families.</summary>
    /// <param name="fieldSize">Arbitrary-precision odd prime power on QMod4.</param>
    public BigInteger ClassCount(BigInteger fieldSize) => Specialize(fieldSize).Aggregate(BigInteger.Zero, (sum, c) => sum + c.Multiplicity);
}
