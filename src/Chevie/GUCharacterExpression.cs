using System.Numerics;

namespace Chevie;

/// <summary>A symbolic ordinary irreducible character of GU(n, q) evaluated on one rational Jordan class.</summary>
/// <remarks>
/// Supply one factor per distinct dual orbit under multiplication by −q. The constructor
/// checks names and dimensions. Exact periods and orbit separation are assumptions on
/// the representatives, independent of the signed periods on the class.
/// Both class and dual labels are formal. The value is the sum of <see cref="Terms"/> in
/// order of first appearance of each argument tuple, with zero coefficients omitted.
/// </remarks>
public sealed class GUCharacterExpression
{
    internal TypeACharacterExpansion Expansion { get; }

    /// <summary>The class being evaluated, including its separate orbit conditions.</summary>
    public GUJordanClass Class { get; }

    /// <summary>Dual character labels in the supplied order, parallel to each term's arguments.</summary>
    public IReadOnlyList<GUCharacterFactor> Factors { get; }

    /// <summary>Pairs of zero-based indices whose equal-length dual orbits must be disjoint.</summary>
    public IEnumerable<(int Left, int Right)> DistinctOrbitPairs => Expansion.DistinctOrbitPairs;

    /// <summary>The character degree as a polynomial in q, independent of the supplied class.</summary>
    public LaurentPolynomial Degree { get; }

    /// <summary>Exact signed coefficients and formal character arguments. The empty sum is zero.</summary>
    public IReadOnlyList<GUCharacterTerm> Terms { get; }

    /// <summary>Evaluates the dual partition label by a signed symmetric-group average of torus sums.</summary>
    /// <param name="label">A rational Jordan class in GU(n, q).</param>
    /// <param name="factors">Distinct dual orbit labels of total weighted dimension n.</param>
    /// <param name="maximumTerms">Positive bound on both torus choices and matched points before collection.</param>
    /// <remarks>
    /// The unitary Weyl sign converts the torus average to an irreducible character.
    /// Argument j in each term belongs to factor j. The dual names must be distinct within
    /// this row. Their disjointness conditions are separate from the class orbit conditions.
    /// See <see cref="DistinctOrbitPairs"/> and <see cref="GUJordanClass.OrbitConditions"/>.
    /// </remarks>
    /// <exception cref="ArgumentNullException">The class, factor list or a factor is null.</exception>
    /// <exception cref="ArgumentException">Dual names repeat or the total dimension differs from n.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The term limit is nonpositive.</exception>
    /// <exception cref="InvalidOperationException">A term limit is exceeded.</exception>
    public GUCharacterExpression(GUJordanClass label, IReadOnlyList<GUCharacterFactor> factors,
        int maximumTerms = 100_000)
    {
        ArgumentNullException.ThrowIfNull(label);
        ArgumentNullException.ThrowIfNull(factors);
        ArgumentOutOfRangeException.ThrowIfLessThan(maximumTerms, 1);
        Class = label;
        Factors = GLOrbitLabels.Snapshot(factors, label.Dimension, f => (f.Character, f.Degree, f.Multiplicity),
            nameof(factors), "Dual character names must be distinct.", "The dual row must fill the class dimension.");

        Expansion = new(label.Dimension, label.Data, Factors.Select(f => f.Data).ToArray());
        Terms = Expansion.Expand<GUNormPower, GUCharacterTerm>(maximumTerms, GUCharacterTerm.Normalize,
            static (coefficient, arguments) => new(coefficient, arguments));
        Degree = Expansion.CharacterDegree();
    }

    /// <summary>Evaluates the ordinary character on the supplied class and dual marks.</summary>
    /// <param name="fieldSize">A prime power q with characteristic at most 2^53 − 1.</param>
    /// <param name="phases">One rational turn modulo one per entry of <see cref="GUJordanClass.Primary"/> in order.</param>
    /// <param name="exponents">One integer per entry of <see cref="Factors"/>, modulo q^d − (−1)^d for period d.</param>
    /// <remarks>Both spectra must have their declared periods under multiplication by −q. Orbits on
    /// each side must be disjoint. These conditions apply even when the symbolic sum is empty.</remarks>
    /// <returns>Degree, exact cyclotomic value and ordered contributions at q.</returns>
    /// <exception cref="ArgumentNullException">A list of marks is null.</exception>
    /// <exception cref="ArgumentException">A mark count, orbit length or disjointness condition fails.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The field size is outside the supported domain.</exception>
    /// <exception cref="OverflowException">A required cyclotomic conductor exceeds the supported integer range.</exception>
    public LinearCharacterValue Specialize(BigInteger fieldSize, IReadOnlyList<Rational> phases,
        IReadOnlyList<BigInteger> exponents)
    {
        var marks = new LinearSpecialization(Class.Data, Expansion, fieldSize, phases, exponents);
        return new(marks.Pairing, Degree, Terms.Select(t => (t.Coefficient, marks.Phase(t.Arguments))));
    }
}
