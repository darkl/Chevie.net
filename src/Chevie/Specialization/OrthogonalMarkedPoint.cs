using System.Numerics;

namespace Chevie;

// The profile key includes the proper orientation in GSO. The character
// ID also scopes a point to its original series and ordered Clifford lift.
internal readonly record struct OrthogonalLiftKey(string TypeName, int Dimension, int WittSign,
    int QMod4, MultiplierSquareClass Branch);

// GO and GSO localize different terms but evaluate them on the same marked
// arguments. Keep the original exponents through specialization, including omega.
internal sealed class OrthogonalMarkedPoint
{
    private readonly string characterId;
    private readonly OrthogonalLiftKey key;
    internal BigInteger FieldSize { get; }
    internal IReadOnlyDictionary<string, Rational> Values { get; }
    internal IReadOnlyList<BigInteger> Digits { get; }

    private OrthogonalMarkedPoint(string characterId, OrthogonalLiftKey key, BigInteger q,
        BigInteger[] digits, IReadOnlyDictionary<string, Rational> values)
    {
        (this.characterId, this.key, FieldSize, Values) = (characterId, key, q, values);
        Digits = Array.AsReadOnly(digits);
    }

    internal static OrthogonalMarkedPoint Create(GOCharacterCatalog catalog, GOCharacterFamily row, GOJordanClass label,
        BigInteger q, IReadOnlyDictionary<string, Rational> values, IReadOnlyList<BigInteger> digits) =>
        new(row.Id, label.Key, q, catalog.Parameters(row, q, digits), label.Domain.Marked(q, values));

    internal static OrthogonalMarkedPoint Create(GSOCharacterCatalog catalog, GSOCharacterFamily row, GSOJordanClass label,
        BigInteger q, IReadOnlyDictionary<string, Rational> values, IReadOnlyList<BigInteger> digits) =>
        new(row.Id, label.Key, q, catalog.Parameters(row, q, digits), label.Domain.Marked(q, values));

    internal (BigInteger Degree, Cyclotomic Value, IReadOnlyList<SpCharacterContribution> Terms) Evaluate(
        string rowId, OrthogonalLiftKey column, LaurentPolynomial degree,
        IEnumerable<(LaurentPolynomial Coefficient, IReadOnlyList<CharacterArgument> Arguments,
            IReadOnlyList<GSpCharacterPower> Powers)> terms)
    {
        if (characterId != rowId || key != column)
            throw new ArgumentException("The validated marks belong to another orthogonal character or class frame.");
        var pairing = new CharacterPhases(FieldSize);
        return pairing.Sum(degree, terms.Select(t => (t.Coefficient, Phase(t.Arguments, t.Powers))),
            static (coefficient, theta) => new SpCharacterContribution(coefficient, theta));
    }

    private Rational Phase(IReadOnlyList<CharacterArgument> arguments, IReadOnlyList<GSpCharacterPower> powers)
    {
        var phase = Rational.Zero;
        for (var i = 0; i < arguments.Count; i++)
            phase += CharacterArguments.Phase(arguments[i], Values, FieldSize) * Digits[i];
        foreach (var power in powers)
            phase += CharacterArguments.Phase(power.Argument, Values, FieldSize) * power.Exponent.Evaluate(FieldSize);
        return phase;
    }
}
