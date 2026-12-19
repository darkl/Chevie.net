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
    /// <param name="maximumTerms">Limit on matched points before zero coefficients are removed. The default is 100,000.</param>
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
            .OrderBy(ArgumentKey, StringComparer.Ordinal)
            .Select(t => Sign == 1 ? t : t.Negated()).ToArray();
        Terms = Array.AsReadOnly(terms);
    }

    /// <summary>Checks the class and regular character marks exactly, including when the torus misses the class.</summary>
    /// <param name="fieldSize">An odd prime power q at most 2^53 − 1.</param>
    /// <param name="phases">One rational phase modulo one per eigenvalue xᵢ in <see cref="SpJordanClass.Primary"/> order.</param>
    /// <param name="exponents">One integer k modulo q^d − ε per character in <see cref="SpDeligneLusztigExpression.Characters"/>
    /// order, with cycles ordered by their least weight index.</param>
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

    /// <summary>Evaluates this regular toral character at the supplied field size and marks.</summary>
    /// <param name="fieldSize">An odd prime power q at most 2^53 − 1.</param>
    /// <param name="phases">One rational phase modulo one per orbit in <see cref="SpJordanClass.Primary"/> order.</param>
    /// <param name="exponents">One integer per signed cycle in the order of DeligneLusztig.Characters.</param>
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
        return marks.Sum(Degree, Terms.Select(t => (t.Coefficient, marks.TorusPhase(t))));
    }

    // A regular coordinate is one determinant power with no norm.
    // Use the same formal ordering as a multiplicity-one Levi factor.
    private static string ArgumentKey(SpDeligneLusztigTerm term) =>
        string.Join('|', term.Atoms.Select(a => SpDeterminantPower.FromAtom(a).Key()));
}
