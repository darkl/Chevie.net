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

/// <summary>An ordinary Sp character in odd characteristic with GL, GU and optional residual factors.</summary>
/// <remarks>
/// The dual orbits must be full and disjoint up to inversion. A repeated eigenvalue pair
/// contributes one factor with a partition of its multiplicity. A positive-rank
/// residual factor at dual +1 uses <see cref="SpResidualCharacter"/>. For an orthogonal
/// factor at dual −1 use <see cref="SpOrthogonalCharacterExpression"/>.
/// The class may have independent rational labels at both roots.
/// <para>
/// The default limit of 100,000 applies separately to combined cycle choices
/// (including residual cycles), matched points per choice and distinct determinant
/// tuples before cancellation. Exceeding any limit throws <see cref="InvalidOperationException"/>.
/// </para>
/// </remarks>
public sealed class SpLeviCharacterExpression
{
    /// <summary>The supplied rational Jordan class.</summary>
    public SpJordanClass Class { get; }

    /// <summary>The supplied <see cref="SpUniformResidual"/> selector, if used.</summary>
    public SpUniformResidual? Residual => ResidualCharacter as SpUniformResidual;

    /// <summary>The selected residual row of either kind, or null for residual rank zero.</summary>
    public SpResidualCharacter? ResidualCharacter { get; }

    /// <summary>Named dual orbits in input order. Factor i uses exponent i and determinant argument i.</summary>
    public IReadOnlyList<SpCharacterFactor> Factors { get; }

    /// <summary>Sign of Lusztig induction from the rational Levi, before local unitary row signs.</summary>
    public int Sign { get; }

    /// <summary>The positive degree polynomial in q, independent of the class.</summary>
    public LaurentPolynomial Degree { get; }

    /// <summary>Terms in formal argument order after collecting equal tuples and removing zero coefficients.</summary>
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
        int maximumTerms = 100_000) : this(label, null, factors, maximumTerms) { }

    /// <summary>Induces a uniform residual character together with the marked GL and GU factors.</summary>
    /// <param name="label">A Jordan class in Sp(2n, q) for odd q.</param>
    /// <param name="residual">A uniform row of rank r, or null for rank zero.</param>
    /// <param name="factors">Named factors of total weighted size n − r, in determinant order.</param>
    /// <param name="maximumTerms">Positive limit on combined torus choices, points per choice and distinct argument tuples.</param>
    /// <remarks>
    /// The residual character contributes trivial torus coordinates and no determinant argument.
    /// If r equals n, supply an empty factor list. A nonzero value then has one term with no arguments.
    /// </remarks>
    /// <exception cref="ArgumentNullException">The class, factors or a factor is null.</exception>
    /// <exception cref="ArgumentException">A name repeats or the factors do not fill the remaining rank.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The residual rank exceeds n or the term limit is nonpositive.</exception>
    /// <exception cref="InvalidOperationException">An expansion or matching limit is exceeded.</exception>
    public SpLeviCharacterExpression(SpJordanClass label, SpUniformResidual? residual,
        IReadOnlyList<SpCharacterFactor> factors, int maximumTerms = 100_000)
        : this(label, (SpResidualCharacter?)residual, factors, maximumTerms) { }

    /// <summary>Induces any residual unipotent row with the marked GL and GU factors.</summary>
    /// <param name="label">A Jordan class in Sp(2n, q) for odd q.</param>
    /// <param name="residual">The dual +1 row of rank r, or null for rank zero.</param>
    /// <param name="factors">Named factors of total weighted size n − r, in determinant order.</param>
    /// <param name="maximumTerms">Positive limit on combined cycle choices, points per choice and distinct argument tuples.</param>
    /// <remarks>
    /// The residual factor adds no determinant argument. Higher-defect terms
    /// pair the local systems on the class spaces at +1 and −1 before collection.
    /// </remarks>
    /// <exception cref="ArgumentNullException">The class, factors or a factor is null.</exception>
    /// <exception cref="ArgumentException">A name repeats or the factors do not fill the remaining rank.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The residual rank exceeds n or the term limit is nonpositive.</exception>
    /// <exception cref="InvalidOperationException">An expansion or matching limit is exceeded.</exception>
    public SpLeviCharacterExpression(SpJordanClass label, SpResidualCharacter? residual,
        IReadOnlyList<SpCharacterFactor> factors, int maximumTerms = 100_000)
    {
        ArgumentNullException.ThrowIfNull(label);
        ArgumentNullException.ThrowIfNull(factors);
        ArgumentOutOfRangeException.ThrowIfLessThan(maximumTerms, 1);
        Class = label;
        ResidualCharacter = residual;
        // The residual split rank cancels in the sign of Levi induction.
        var linearRank = label.Dimension / 2 - (residual?.Rank ?? 0);
        if (linearRank < 0) throw new ArgumentOutOfRangeException(nameof(residual));
        (Factors, Sign) = SpCharacterDomain.LinearFactors(factors, linearRank);
        (Degree, Terms) = SpLeviExpansion.Compute(label, Factors, residual, Sign, maximumTerms);
    }

    /// <summary>Checks full, disjoint reciprocal orbits separately on the class and dual sides.</summary>
    /// <param name="fieldSize">An odd prime power q at most 2^53 − 1.</param>
    /// <param name="phases">One rational phase modulo one per orbit in <see cref="SpJordanClass.Primary"/> order.</param>
    /// <param name="exponents">One integer modulo q^d − ε per entry of <see cref="Factors"/>, in supplied order.</param>
    /// <remarks>
    /// Repeated pairs in a partition share one exponent. The residual row and self-dual
    /// class labels take no marks. Each list must consist of disjoint orbits of size 2d
    /// under Frobenius and inversion. Validation keeps the expression symbolic.
    /// </remarks>
    /// <exception cref="ArgumentNullException">Either list is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The field size is outside the stated domain.</exception>
    /// <exception cref="ArgumentException">A count, signed return, period or orbit separation condition fails.</exception>
    public void ValidateParameters(BigInteger fieldSize, IReadOnlyList<Rational> phases,
        IReadOnlyList<BigInteger> exponents) =>
        SpCharacterDomain.Validate(Class, Factors.Select(f => (f.Degree, f.Sign)).ToArray(), fieldSize, phases, exponents);

    /// <summary>Evaluates this Levi character at the supplied field size and marks.</summary>
    /// <param name="fieldSize">An odd prime power q at most 2^53 − 1.</param>
    /// <param name="phases">One rational phase modulo one per orbit in <see cref="SpJordanClass.Primary"/> order.</param>
    /// <param name="exponents">One integer per named dual factor in supplied order.</param>
    /// <returns>Integral degree, cyclotomic value and contributions in symbolic order.</returns>
    /// <exception cref="ArgumentNullException">A mark list is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The field size is outside the supported domain.</exception>
    /// <exception cref="ArgumentException">A mark count, orbit size, signed return or separation check fails.</exception>
    /// <exception cref="OverflowException">A required cyclotomic conductor exceeds the supported integer range.</exception>
    public (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Specialize(
        BigInteger fieldSize, IReadOnlyList<Rational> phases, IReadOnlyList<BigInteger> exponents)
    {
        ValidateParameters(fieldSize, phases, exponents);
        var marks = new SpSpecialization(Class, fieldSize, phases, exponents);
        return marks.Sum(Degree, Terms.Select(t => (t.Coefficient, marks.DeterminantPhase(t.Arguments))));
    }
}
