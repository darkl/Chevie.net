using System.Globalization;

namespace Chevie;

/// <summary>An immutable rational Laurent polynomial in one indeterminate.</summary>
public sealed class LaurentPolynomial : IEquatable<LaurentPolynomial>
{
    private readonly Polynomial polynomial;
    public int Valuation { get; }
    /// <summary>The greatest exponent; zero has degree zero by convention.</summary>
    public int Degree => IsZero ? 0 : checked(Valuation + polynomial.Degree);
    public bool IsZero => polynomial.IsZero;
    public Rational this[int exponent] => (long)exponent - Valuation is var offset && offset >= 0 && offset <= polynomial.Degree
        ? polynomial[(int)offset] : Rational.Zero;
    public static LaurentPolynomial Zero { get; } = new([]);
    public static LaurentPolynomial One { get; } = new([1]);
    public static LaurentPolynomial Variable { get; } = new([1], 1);

    public LaurentPolynomial(IEnumerable<Rational> coefficients, int valuation = 0)
    {
        ArgumentNullException.ThrowIfNull(coefficients);
        var values = coefficients.ToArray();
        var start = 0;
        while (start < values.Length && values[start].IsZero) start++;
        polynomial = new(values[start..]);
        Valuation = polynomial.IsZero ? 0 : checked(valuation + start);
        if (!IsZero) _ = Degree;
    }

    public Rational Evaluate(Rational value) => IsZero ? Rational.Zero : polynomial.Evaluate(value) * value.Pow(Valuation);

    public LaurentPolynomial Pow(int exponent)
    {
        if (exponent == 0) return One;
        if (exponent < 0 && (IsZero || polynomial.Degree != 0))
        {
            if (IsZero) throw new DivideByZeroException();
            throw new NotSupportedException("Only nonzero monomials have Laurent polynomial inverses.");
        }
        if (polynomial.Degree == 0)
            return new([polynomial[0].Pow(exponent)], checked(Valuation * exponent));
        return FromPolynomial(polynomial.Pow(exponent), checked(Valuation * exponent));
    }

    public LaurentPolynomial DivideExact(LaurentPolynomial divisor)
    {
        ArgumentNullException.ThrowIfNull(divisor);
        return FromPolynomial(polynomial.DivideExact(divisor.polynomial), checked(Valuation - divisor.Valuation));
    }

    public LaurentPolynomial Substitute(LaurentPolynomial value)
    {
        ArgumentNullException.ThrowIfNull(value);
        if (IsZero) return Zero;
        var result = Zero;
        for (var i = polynomial.Degree; i >= 0; i--) result = result * value + polynomial[i];
        return result * value.Pow(Valuation);
    }

    private static LaurentPolynomial FromPolynomial(Polynomial value, int valuation) => new(value.Coefficients, valuation);
    public bool Equals(LaurentPolynomial? other) => other is not null && Valuation == other.Valuation && polynomial == other.polynomial;
    public override bool Equals(object? obj) => obj is LaurentPolynomial other && Equals(other);
    public override int GetHashCode() => HashCode.Combine(Valuation, polynomial);
    public override string ToString() => ToString("q");
    public string ToString(string variable)
    {
        ArgumentException.ThrowIfNullOrWhiteSpace(variable);
        if (IsZero) return "0";
        var terms = new List<string>();
        for (var i = polynomial.Degree; i >= 0; i--)
        {
            var c = polynomial[i];
            if (c.IsZero) continue;
            var exponent = checked(Valuation + i);
            var abs = c.Sign < 0 ? -c : c;
            var power = exponent == 0 ? "" : exponent == 1 ? variable : variable + "^" + exponent.ToString(CultureInfo.InvariantCulture);
            var term = exponent == 0 ? abs.ToString() : (abs == 1 ? "" : abs + "*") + power;
            terms.Add(terms.Count == 0 ? (c.Sign < 0 ? "-" : "") + term : (c.Sign < 0 ? " - " : " + ") + term);
        }
        return string.Concat(terms);
    }
    public static implicit operator LaurentPolynomial(int value) => new([(Rational)value]);
    public static implicit operator LaurentPolynomial(Rational value) => new([value]);
    public static LaurentPolynomial operator +(LaurentPolynomial a, LaurentPolynomial b)
    {
        if (a.IsZero) return b;
        if (b.IsZero) return a;
        var valuation = Math.Min(a.Valuation, b.Valuation);
        return FromPolynomial(a.polynomial.Shift(checked(a.Valuation - valuation)) + b.polynomial.Shift(checked(b.Valuation - valuation)), valuation);
    }
    public static LaurentPolynomial operator -(LaurentPolynomial a) => FromPolynomial(-a.polynomial, a.Valuation);
    public static LaurentPolynomial operator -(LaurentPolynomial a, LaurentPolynomial b) => a + -b;
    public static LaurentPolynomial operator *(LaurentPolynomial a, LaurentPolynomial b) => a.IsZero || b.IsZero
        ? Zero : FromPolynomial(a.polynomial * b.polynomial, checked(a.Valuation + b.Valuation));
    public static bool operator ==(LaurentPolynomial? a, LaurentPolynomial? b) => ReferenceEquals(a, b) || (a?.Equals(b) ?? false);
    public static bool operator !=(LaurentPolynomial? a, LaurentPolynomial? b) => !(a == b);
}
