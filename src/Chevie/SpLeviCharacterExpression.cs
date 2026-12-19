using System.Numerics;

namespace Chevie;

/// <summary>One reciprocal dual orbit and the partition of its GL or GU unipotent row.</summary>
public sealed class SpCharacterFactor
{
    private readonly TypeADualFactor data;

    /// <summary>Formal determinant character identifier.</summary>
    public string Character => data.Character;

    /// <summary>Number d of Frobenius steps before return up to inversion.</summary>
    public int Degree => data.Degree;

    /// <summary>Return sign ε, +1 for GL and −1 for GU over q^d.</summary>
    public int Sign { get; }

    /// <summary>Modulus q^d − ε of the marked character exponent.</summary>
    public LaurentPolynomial Modulus => LaurentPolynomial.Variable.Pow(Degree) - Sign;

    /// <summary>Dual row partition in nonincreasing order.</summary>
    public IReadOnlyList<int> Partition => data.Partition;

    /// <summary>Sum m of the parts. The orbit contributes dm to the symplectic rank.</summary>
    public int Multiplicity => data.Multiplicity;

    /// <summary>Copies and sorts the positive row parts for one named dual orbit.</summary>
    /// <param name="character">A letter or underscore followed by letters, numbers or underscores.</param>
    /// <param name="degree">Positive return degree d.</param>
    /// <param name="sign">The return sign +1 or −1.</param>
    /// <param name="partition">Nonempty partition of the orbit multiplicity.</param>
    public SpCharacterFactor(string character, int degree, int sign, params int[] partition)
    {
        ArgumentNullException.ThrowIfNull(partition);
        if (sign is not (1 or -1)) throw new ArgumentOutOfRangeException(nameof(sign));
        Sign = sign;
        data = new(character, degree, partition.OrderDescending().ToArray());
    }
}

/// <summary>An ordinary Sp character in odd characteristic with only GL and GU factors in its dual centralizer.</summary>
/// <remarks>
/// The dual orbits must be full and disjoint up to inversion. A repeated eigenvalue pair
/// contributes one factor with a partition of its multiplicity. The residual symplectic
/// rank is zero. The class may have independent rational labels at +1 and −1.
/// </remarks>
public sealed class SpLeviCharacterExpression
{
    /// <summary>The supplied rational Jordan class.</summary>
    public SpJordanClass Class { get; }

    /// <summary>Dual orbit labels in the order of the determinant arguments.</summary>
    public IReadOnlyList<SpCharacterFactor> Factors { get; }

    /// <summary>Sign of Lusztig induction from the rational Levi, before local unitary row signs.</summary>
    public int Sign { get; }

    /// <summary>The positive degree polynomial in q, independent of the class.</summary>
    public LaurentPolynomial Degree { get; }

    /// <summary>Ordered terms after collecting identical determinant tuples and removing zero coefficients.</summary>
    public IReadOnlyList<SpCharacterTerm> Terms { get; }

    /// <summary>Expands the GL and GU rows in signed torus cycles, keeping all character and class marks formal.</summary>
    /// <param name="label">A Jordan class in Sp(2n, q) for odd q.</param>
    /// <param name="factors">One named factor per dual orbit, with total weighted size n.</param>
    /// <param name="maximumTerms">Positive limit on torus choices, points in each choice and distinct argument tuples.</param>
    /// <exception cref="ArgumentNullException">The class, factors or a factor is null.</exception>
    /// <exception cref="ArgumentException">A name repeats or the factors do not fill the rank.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The term limit is nonpositive.</exception>
    /// <exception cref="InvalidOperationException">An expansion or matching limit is exceeded.</exception>
    public SpLeviCharacterExpression(SpJordanClass label, IReadOnlyList<SpCharacterFactor> factors,
        int maximumTerms = 100_000)
    {
        ArgumentNullException.ThrowIfNull(label);
        ArgumentNullException.ThrowIfNull(factors);
        ArgumentOutOfRangeException.ThrowIfLessThan(maximumTerms, 1);
        Class = label;
        var rank = label.Dimension / 2;
        Factors = GLOrbitLabels.Snapshot(factors, rank, f => (f.Character, f.Degree, f.Multiplicity),
            nameof(factors), "Dual character names must be distinct.", "The dual factors must fill the symplectic rank.");
        var split = Factors.Sum(f => f.Sign == 1 ? f.Multiplicity : f.Multiplicity / 2);
        Sign = (rank - split) % 2 == 0 ? 1 : -1;
        (Degree, Terms) = SpLeviExpansion.Compute(label, Factors, Sign, maximumTerms);
    }

    /// <summary>Checks full, disjoint reciprocal orbits separately on the class and dual sides.</summary>
    /// <param name="fieldSize">An odd prime power q at most 2^53 − 1.</param>
    /// <param name="phases">One rational phase modulo one per orbit in <see cref="SpJordanClass.Primary"/> order.</param>
    /// <param name="exponents">One integer modulo q^d − ε per entry of <see cref="Factors"/>, regardless of multiplicity.</param>
    /// <exception cref="ArgumentNullException">Either list is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The field size is outside the stated domain.</exception>
    /// <exception cref="ArgumentException">A count, signed return, period or orbit separation condition fails.</exception>
    public void ValidateParameters(BigInteger fieldSize, IReadOnlyList<Rational> phases,
        IReadOnlyList<BigInteger> exponents) =>
        SpCharacterDomain.Validate(Class, Factors.Select(f => (f.Degree, f.Sign)).ToArray(), fieldSize, phases, exponents);
}
