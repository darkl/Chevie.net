using System.Globalization;
using System.Numerics;

namespace Chevie;

// Multiplicity-one factors in TsChevie SymplecticCharacterExpression.ts,
// DualCharacterDomain.ts and EvenCharacterSpecialization.ts (MIT, see PROVENANCE.md).
/// <summary>A symbolic ordinary character of Sp(2n, q) in a regular toral series for odd q.</summary>
/// <remarks>
/// The character names denote distinct full reciprocal Frobenius orbits. Each torus
/// coordinate has multiplicity one. The expression is conditional on regularity and
/// on the class marks realizing the profile. Use <see cref="ValidateParameters"/>
/// to check both conditions at a specified q.
/// </remarks>
public sealed class SpRegularCharacterExpression
{
    /// <summary>The original torus induction with the ordered character names, signed cycles and moduli.</summary>
    public SpDeligneLusztigExpression DeligneLusztig { get; }

    /// <summary>The supplied class with its canonical trace marks and independent rational labels at ±1.</summary>
    public SpJordanClass Class => DeligneLusztig.Class;

    /// <summary>The sign (−1)^(n − s) of the induction, where s counts positive cycles.</summary>
    public int Sign { get; }

    /// <summary>The positive character degree, the prime-to-characteristic order of Sp divided by the torus order.</summary>
    public LaurentPolynomial Degree { get; }

    /// <summary>
    /// Signed terms in lexicographic order of the formal argument tuples. The atom at
    /// index i belongs to character i of <see cref="DeligneLusztig"/>. An empty sum is zero.
    /// </summary>
    public IReadOnlyList<SpDeligneLusztigTerm> Terms { get; }

    /// <summary>Forms the positive-degree character from a torus induction with formal regular parameters.</summary>
    /// <param name="label">An odd-characteristic symplectic Jordan profile.</param>
    /// <param name="word">A type C Weyl word in the convention of <see cref="SpDeligneLusztigExpression"/>.</param>
    /// <param name="characters">Distinct torus character identifiers in cycle order, starting with an ASCII
    /// letter and continuing with ASCII letters, digits or underscores.</param>
    /// <param name="maximumTerms">Positive bound on matched torus points before zero coefficients are removed.</param>
    /// <exception cref="ArgumentNullException">The label, word, names or an individual name is null.</exception>
    /// <exception cref="ArgumentException">Character identifiers are invalid, repeated or of the wrong count.</exception>
    /// <exception cref="ArgumentOutOfRangeException">A generator is invalid or the limit is nonpositive.</exception>
    /// <exception cref="InvalidOperationException">The matching budget is exceeded.</exception>
    public SpRegularCharacterExpression(SpJordanClass label, IReadOnlyList<int> word,
        IReadOnlyList<string> characters, int maximumTerms = 100_000)
    {
        DeligneLusztig = new(label, word, characters, maximumTerms);
        var cycles = DeligneLusztig.TorusDegrees.Select((d, i) => d * DeligneLusztig.TorusSigns[i]).ToArray();
        (Sign, Degree) = SpTorusGreen.SpDegree(label.Dimension / 2, cycles);

        // Every cycle occupies its own dual factor, so distinct points have distinct
        // argument tuples. The ordinary basis orders these independently of matching.
        var terms = DeligneLusztig.Terms.Where(t => !t.Coefficient.IsZero)
            .Order(Comparer<SpDeligneLusztigTerm>.Create(CompareArguments))
            .Select(t => Sign == 1 ? t : t.Negated()).ToArray();
        Terms = Array.AsReadOnly(terms);
    }

    /// <summary>Checks the class and regular character marks exactly, including when the torus misses the class.</summary>
    /// <param name="fieldSize">An odd prime power q at most 2^53 − 1.</param>
    /// <param name="phases">One rational phase modulo one per eigenvalue xᵢ in <see cref="SpJordanClass.Primary"/> order.</param>
    /// <param name="exponents">One integer k per torus character in cycle order, taken modulo q^d − ε.</param>
    /// <remarks>
    /// For a signed cycle (d, ε), the dual phase k/(q^d − ε) must have 2d distinct
    /// images under Frobenius and inversion. The same condition applies separately
    /// to each trace orbit on the class side, with the declared signed return.
    /// Within each list the orbits must be pairwise disjoint. The result remains symbolic.
    /// </remarks>
    /// <exception cref="ArgumentNullException">Either list is null.</exception>
    /// <exception cref="ArgumentOutOfRangeException">The field size is outside the stated domain.</exception>
    /// <exception cref="ArgumentException">A mark count, signed return, orbit size or separation condition fails.</exception>
    public void ValidateParameters(BigInteger fieldSize, IReadOnlyList<Rational> phases, IReadOnlyList<BigInteger> exponents) =>
        SpCharacterDomain.Validate(Class, DeligneLusztig.TorusDegrees.Zip(DeligneLusztig.TorusSigns).ToArray(),
            fieldSize, phases, exponents);

    // The expressionKey order for a single marked coordinate is constant,
    // eigenvalue, Frobenius, then reciprocal (ordered by its inner expression).
    // All occurrences of a given eigenvalue have the same field degree.
    private static int CompareArguments(SpDeligneLusztigTerm left, SpDeligneLusztigTerm right)
    {
        for (var i = 0; i < left.Atoms.Count; i++)
        {
            var a = left.Atoms[i];
            var b = right.Atoms[i];
            var order = a.Root.GetValueOrDefault(2).CompareTo(b.Root.GetValueOrDefault(2));
            if (order == 0) order = a.Inverted.CompareTo(b.Inverted);
            if (order == 0) order = (a.FrobeniusPower > 0).CompareTo(b.FrobeniusPower > 0);
            if (order == 0) order = string.CompareOrdinal(a.Orbit, b.Orbit);
            if (order == 0 && a.FrobeniusPower != b.FrobeniusPower)
                order = string.CompareOrdinal(a.FrobeniusPower.ToString(CultureInfo.InvariantCulture),
                    b.FrobeniusPower.ToString(CultureInfo.InvariantCulture));
            if (order != 0) return order;
        }
        return 0;
    }
}
