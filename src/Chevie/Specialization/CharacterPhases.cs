using System.Numerics;

namespace Chevie;

// CharacterPhases.ts and EigenvalueSpecialization.ts (MIT, see PROVENANCE.md).
// Keep every power in Q/Z until all arguments of one character term are paired.
internal sealed class CharacterPhases(BigInteger q, IEnumerable<string> names,
    IReadOnlyList<Rational> phases, IReadOnlyList<BigInteger> exponents)
{
    // Already-paired argument trees use only the exact cyclotomic sum.
    internal CharacterPhases(BigInteger q) : this(q, [], [], []) { }

    private readonly Dictionary<Rational, Cyclotomic> roots = [];

    private readonly Dictionary<string, Rational> byOrbit = names.Select((name, i) =>
        (Name: name, Phase: TypeAClassPhases.ModuloOne(phases[i]))).ToDictionary(p => p.Name, p => p.Phase);

    internal BigInteger FieldSize => q;
    internal Rational this[string name] => byOrbit[name];

    internal Rational Pair<T>(IReadOnlyList<IReadOnlyList<T>> arguments, Func<T, Rational> power)
    {
        var phase = Rational.Zero;
        for (var i = 0; i < arguments.Count; i++)
            foreach (var p in arguments[i]) phase += power(p) * exponents[i];
        return phase;
    }

    internal Rational Power(Rational phase, long frobenius, int exponent, long from, long to, bool inverse)
    {
        var multiplier = BigInteger.Pow(q, checked((int)frobenius)) * exponent;
        if (inverse) multiplier = -multiplier;
        if (from != to)
            multiplier *= (BigInteger.Pow(q, checked((int)from)) - 1) / (BigInteger.Pow(q, checked((int)to)) - 1);
        return phase * multiplier;
    }

    internal Cyclotomic Theta(Rational phase)
    {
        phase = TypeAClassPhases.ModuloOne(phase);
        if (phase.IsZero) return Cyclotomic.One;
        if (roots.TryGetValue(phase, out var value)) return value;
        return roots[phase] = Cyclotomic.RootOfUnity((int)phase.Denominator).Pow((int)phase.Numerator);
    }

    internal BigInteger Degree(LaurentPolynomial polynomial)
    {
        var degree = polynomial.Evaluate(q);
        if (!degree.IsInteger) throw new ArithmeticException("The specialized character degree must be integral.");
        return degree.Numerator;
    }

    internal (BigInteger Degree, Cyclotomic Value, IReadOnlyList<T> Terms) Sum<T>(
        LaurentPolynomial degree, IEnumerable<(LaurentPolynomial Coefficient, Rational Phase)> terms,
        Func<Rational, Cyclotomic, T> contribution)
    {
        var (value, result) = SumTerms(terms, contribution);
        return (Degree(degree), value, result);
    }

    internal (Cyclotomic Value, IReadOnlyList<T> Terms) SumTerms<T>(
        IEnumerable<(LaurentPolynomial Coefficient, Rational Phase)> terms, Func<Rational, Cyclotomic, T> contribution)
    {
        var result = new List<T>();
        var value = Cyclotomic.Zero;
        foreach (var (polynomial, phase) in terms)
        {
            var coefficient = polynomial.Evaluate(q);
            var theta = Theta(phase);
            result.Add(contribution(coefficient, theta));
            value += theta * coefficient;
        }
        return (value, result.AsReadOnly());
    }
}
