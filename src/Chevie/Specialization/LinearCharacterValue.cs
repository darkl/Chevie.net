using System.Numerics;

namespace Chevie;

/// <summary>One GL or GU character summand, in the order of the symbolic expansion.</summary>
/// <param name="Coefficient">The signed polynomial coefficient at the selected field size.</param>
/// <param name="Theta">The product of the marked determinant characters, as one exact root of unity.</param>
public sealed record LinearCharacterContribution(Rational Coefficient, Cyclotomic Theta)
{
    /// <summary>Product of the coefficient and the character phase.</summary>
    public Cyclotomic Contribution => Coefficient * Theta;
}

/// <summary>An exact ordinary GL or GU character value on a marked Jordan class.</summary>
public sealed class LinearCharacterValue
{
    /// <summary>Field size q. For GU the Hermitian space is defined over the field of order q².</summary>
    public BigInteger FieldSize { get; }

    /// <summary>Degree of the selected irreducible character at q.</summary>
    public BigInteger Degree { get; }

    /// <summary>Exact sum of the contributions, including zero for an empty expansion.</summary>
    public Cyclotomic Value { get; }

    /// <summary>Contributions in symbolic order, retaining terms that cancel after specialization.</summary>
    public IReadOnlyList<LinearCharacterContribution> Terms { get; }

    internal LinearCharacterValue(CharacterPhases pairing, LaurentPolynomial degree,
        IEnumerable<(LaurentPolynomial Coefficient, Rational Phase)> terms)
    {
        FieldSize = pairing.FieldSize;
        (Degree, Value, Terms) = pairing.Sum(degree, terms,
            static (coefficient, theta) => new LinearCharacterContribution(coefficient, theta));
    }
}
