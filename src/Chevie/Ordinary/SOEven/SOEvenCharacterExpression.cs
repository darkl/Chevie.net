using System.Numerics;

namespace Chevie;

/// <summary>Exact ordinary even-SO values on an intrinsically marked Jordan class over odd fields.</summary>
/// <remarks>The character retains its ordered fixed symbols, component constituent and embedding.
/// Principal determinant transports and all localized nonuniform Fourier columns contribute.</remarks>
public sealed class SOEvenCharacterExpression
{
    /// <summary>Supplied rational class, including native connected labels and orientation.</summary>
    public SOEvenJordanClass Class { get; }
    /// <summary>Selected ordinary dual family with free character inputs in Factors order.</summary>
    public SOEvenCharacterFamily Character { get; }
    /// <summary>Positive generic degree in q.</summary>
    public LaurentPolynomial Degree => Character.Degree;
    /// <summary>Collected nonzero terms in native encounter order before choosing q modulo four.</summary>
    public IReadOnlyList<SOEvenCharacterTerm> Terms { get; }
    /// <summary>Both residue cases when a quadratic sign of −1 occurs, otherwise empty.</summary>
    public IReadOnlyList<SOEvenCharacterBranch> Branches { get; }

    /// <summary>Localizes a catalog row without choosing a field or recovering any finite-field coordinates.</summary>
    /// <param name="label">A complete Jordan profile in the chosen SO vector group.</param>
    /// <param name="character">A dual catalog row of the same dimension and Witt form.</param>
    /// <param name="maximumTerms">Positive bound on the Fourier expansion, matched points and collected tuples.</param>
    /// <exception cref="ArgumentException">Class and character belong to different vector groups.</exception>
    /// <exception cref="InvalidOperationException">The symbolic expansion exceeds the term budget.</exception>
    public SOEvenCharacterExpression(SOEvenJordanClass label, SOEvenCharacterFamily character, int maximumTerms = 100_000)
    {
        ArgumentNullException.ThrowIfNull(label);
        ArgumentNullException.ThrowIfNull(character);
        ArgumentOutOfRangeException.ThrowIfLessThan(maximumTerms, 1);
        if (label.Dimension != character.Dimension || label.WittSign != character.WittSign)
            throw new ArgumentException("The class and character must have the same dimension and Witt form.");
        (Class, Character) = (label, character);
        Terms = SOEvenLocalization.Compute(label, character, maximumTerms);
        Branches = Terms.Any(t => t.QuadraticMinusOne) ? Array.AsReadOnly(new[] {
            new SOEvenCharacterBranch(1, Terms), new SOEvenCharacterBranch(3, Terms) }) : [];
    }

    /// <summary>Checks the full signed Frobenius periods and separation of both marked domains, including for zero values.</summary>
    /// <param name="fieldSize">Odd prime power of arbitrary size, with characteristic at most 2^53 − 1.</param>
    /// <param name="eigenvalues">Exactly the canonical class names x1, x2, … with rational turns modulo one.</param>
    /// <param name="exponents">One integer per free dual factor in Character.Factors order.</param>
    public void ValidateParameters(BigInteger fieldSize, IReadOnlyDictionary<string, Rational> eigenvalues,
        IReadOnlyList<BigInteger> exponents) => _ = ValidatedPhases(fieldSize, eigenvalues, exponents);

    private Rational[] ValidatedPhases(BigInteger fieldSize, IReadOnlyDictionary<string, Rational> eigenvalues,
        IReadOnlyList<BigInteger> exponents)
    {
        var phases = SelectorPhases.Named(eigenvalues, Class.Primary.Count, i => Class.Primary[i].Orbit);
        SpCharacterDomain.ValidateOrbits(Class.Primary, Character.Factors.Select(f => (f.Degree, f.Sign)).ToArray(),
            fieldSize, phases, exponents);
        return phases;
    }

    /// <summary>Evaluates every determinant, spinor and residue phase with exact cyclotomic arithmetic.</summary>
    /// <param name="fieldSize">Odd prime power of arbitrary size, with characteristic at most 2^53 − 1.</param>
    /// <param name="eigenvalues">Named rational turns in the class's canonical marking.</param>
    /// <param name="exponents">Integer dual exponents in Character.Factors order.</param>
    /// <returns>The positive degree, exact value and contributions in symbolic term order.</returns>
    /// <exception cref="ArgumentException">The marks violate a field, period, signed-return or separation condition.</exception>
    /// <exception cref="OverflowException">A reduced cyclotomic conductor exceeds Int32.</exception>
    public (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Specialize(
        BigInteger fieldSize, IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents) =>
        SpecializeValidated(fieldSize, ValidatedPhases(fieldSize, eigenvalues, exponents), exponents);

    internal (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) SpecializeValidated(
        BigInteger fieldSize, IReadOnlyList<Rational> phases, IReadOnlyList<BigInteger> exponents)
    {
        var pairing = new SpSpecialization(Class.Primary.Select(p => p.Orbit), fieldSize, phases, exponents);
        return pairing.Sum(Degree, Terms.Select(t => (
            t.QuadraticMinusOne && fieldSize % 4 == 3 ? -t.Coefficient : t.Coefficient,
            pairing.DeterminantPhase(t.Arguments) + pairing.QuadraticPhase(t.QuadraticPowers))));
    }
}
