using System.Numerics;

namespace Chevie;

/// <summary>Exact ordinary GSp values on one supplied marked Jordan family over odd fields.</summary>
/// <remarks>The source residue, fixed multiplier square class, rational labels and coupled
/// determinant generators remain explicit. Nonuniform dual negative symbols use the full
/// simultaneous Sp constituent pair on the square coset and vanish on the nonsquare coset.
/// The pair cancels the odd Gauss-root terms; coefficients are rational polynomials in q.</remarks>
public sealed class GSpCharacterExpression
{
    private readonly GSpCharacterCatalog catalog;
    /// <summary>The selected native ordinary character family.</summary>
    public GSpCharacterFamily Character { get; }
    /// <summary>The supplied class, including its multiplier and rational components.</summary>
    public GSpJordanClass Class { get; }
    /// <summary>Positive generic degree in q.</summary>
    public LaurentPolynomial Degree => Character.Degree;
    /// <summary>Complete ordered terms in the selected residue branch.</summary>
    public IReadOnlyList<GSpCharacterTerm> Terms { get; }
    /// <summary>Case-sensitive eigenvalue inputs: multiplier, free marks, then the occupied root.</summary>
    /// <remarks>Constants are omitted. Containing fields do not replace the signed-return and class checks.</remarks>
    public IReadOnlyList<(string Name, long FieldDegree)> Variables { get; }

    internal GSpCharacterExpression(GSpCharacterCatalog catalog, GSpCharacterFamily row, GSpJordanClass label, int budget)
    {
        ArgumentNullException.ThrowIfNull(label);
        ArgumentOutOfRangeException.ThrowIfLessThan(budget, 1);
        if (catalog.Dimension != label.Dimension) throw new ArgumentException("Character and class dimensions must agree.", nameof(label));
        (this.catalog, Character, Class) = (catalog, row, label);
        Variables = GSpValueDomain.Variables(label);
        Terms = GSpLocalization.Expand(row, label, catalog.QMod4, budget);
    }

    /// <summary>Checks the class and character marks without evaluating a root of unity.</summary>
    /// <param name="fieldSize">Odd prime power on the selected residue branch.</param>
    /// <param name="eigenvalues">Exactly the names in Variables, with rational turns modulo one.</param>
    /// <param name="exponents">Unreduced integer exponents in Character.Inputs order.</param>
    public void ValidateParameters(BigInteger fieldSize, IReadOnlyDictionary<string, Rational> eigenvalues,
        IReadOnlyList<BigInteger> exponents) => _ = Validated(fieldSize, eigenvalues, exponents);

    private (IReadOnlyDictionary<string, Rational> Values, BigInteger[] Digits) Validated(BigInteger q,
        IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents)
    {
        ArgumentNullException.ThrowIfNull(exponents);
        PrimePower.Validate(q, native: true);
        var digits = exponents.ToArray();
        catalog.ValidateParameters(Character.Id, q, digits);
        var phases = SelectorPhases.Named(eigenvalues, Variables.Count, i => Variables[i].Name);
        var values = Variables.Select((v, i) => (v.Name, Phase: phases[i])).ToDictionary(p => p.Name, p => p.Phase, StringComparer.Ordinal);
        GSpValueDomain.Validate(Class, q, values);
        return (values, digits);
    }

    /// <summary>Specializes exact coefficients and all coupled torus phases at supplied marks.</summary>
    /// <param name="fieldSize">Odd prime power with characteristic at most 2^53−1; extension sizes are arbitrary precision.</param>
    /// <param name="eigenvalues">Exactly the case-sensitive class names in Variables, with rational turns.</param>
    /// <param name="exponents">Free determinant exponents followed by omega, preserving their generator relations.</param>
    /// <returns>Integral degree, exact cyclotomic value and contributions in symbolic term order.</returns>
    /// <exception cref="ArgumentException">A field, name, period, norm, root or disjointness condition fails.</exception>
    /// <exception cref="OverflowException">A reduced phase conductor exceeds Int32.</exception>
    public (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Specialize(
        BigInteger fieldSize, IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents)
    {
        var (values, digits) = Validated(fieldSize, eigenvalues, exponents);
        var pairing = new CharacterPhases(fieldSize, Variables.Select(v => v.Name), Variables.Select(v => values[v.Name]).ToArray(), digits);
        Rational Phase(GSpCharacterTerm term)
        {
            var result = Rational.Zero;
            for (var i = 0; i < term.Arguments.Count; i++)
                result += GSpValueDomain.Phase(term.Arguments[i], values, fieldSize) * digits[i];
            foreach (var power in term.Powers)
                result += GSpValueDomain.Phase(power.Argument, values, fieldSize) * power.Exponent.Evaluate(fieldSize);
            return result;
        }
        return pairing.Sum(Degree, Terms.Select(t => (t.Coefficient, Phase(t))),
            static (coefficient, theta) => new SpCharacterContribution(coefficient, theta));
    }
}
