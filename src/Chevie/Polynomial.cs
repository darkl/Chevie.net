namespace Chevie;

/// <summary>An immutable dense polynomial over the rationals, with coefficients in ascending degree order.</summary>
public sealed class Polynomial : IEquatable<Polynomial>
{
    private readonly Rational[] coefficients;
    public int Degree => coefficients.Length - 1;
    public bool IsZero => coefficients.Length == 0;
    public Rational this[int degree] => degree < 0 ? throw new ArgumentOutOfRangeException(nameof(degree))
        : degree < coefficients.Length ? coefficients[degree] : Rational.Zero;
    public IReadOnlyList<Rational> Coefficients => Array.AsReadOnly(coefficients);
    public static Polynomial Zero { get; } = new();
    public static Polynomial One { get; } = new(1);
    public static Polynomial Variable { get; } = new(0, 1);

    public Polynomial(params Rational[] coefficients)
    {
        ArgumentNullException.ThrowIfNull(coefficients);
        var count = coefficients.Length;
        while (count > 0 && coefficients[count - 1].IsZero) count--;
        this.coefficients = coefficients[..count];
    }

    public Rational Evaluate(Rational value)
    {
        var result = Rational.Zero;
        for (var i = Degree; i >= 0; i--) result = result * value + coefficients[i];
        return result;
    }

    public Polynomial Pow(int exponent)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(exponent);
        var result = One;
        var factor = this;
        while (exponent > 0)
        {
            if ((exponent & 1) != 0) result *= factor;
            exponent >>= 1;
            if (exponent > 0) factor *= factor;
        }
        return result;
    }

    public (Polynomial Quotient, Polynomial Remainder) DivRem(Polynomial divisor)
    {
        ArgumentNullException.ThrowIfNull(divisor);
        if (divisor.IsZero) throw new DivideByZeroException();
        if (Degree < divisor.Degree) return (Zero, this);
        var remainder = coefficients.ToArray();
        var quotient = new Rational[Degree - divisor.Degree + 1];
        for (var i = Degree; i >= divisor.Degree; i--)
        {
            var c = remainder[i] / divisor[divisor.Degree];
            var shift = i - divisor.Degree;
            quotient[shift] = c;
            for (var j = 0; j <= divisor.Degree; j++) remainder[shift + j] -= c * divisor[j];
        }
        return (new(quotient), new(remainder));
    }

    public Polynomial DivideExact(Polynomial divisor)
    {
        var (quotient, remainder) = DivRem(divisor);
        return remainder.IsZero ? quotient : throw new ArithmeticException("Polynomial division has a nonzero remainder.");
    }

    internal Polynomial Shift(int count)
    {
        ArgumentOutOfRangeException.ThrowIfNegative(count);
        if (IsZero) return this;
        var result = new Rational[checked(coefficients.Length + count)];
        coefficients.CopyTo(result, count);
        return new(result);
    }

    public bool Equals(Polynomial? other) => other is not null && coefficients.SequenceEqual(other.coefficients);
    public override bool Equals(object? obj) => obj is Polynomial other && Equals(other);
    public override int GetHashCode()
    {
        var hash = new HashCode();
        foreach (var coefficient in coefficients) hash.Add(coefficient);
        return hash.ToHashCode();
    }
    public override string ToString() => new LaurentPolynomial(coefficients).ToString("x");
    public static implicit operator Polynomial(int value) => new(value);
    public static implicit operator Polynomial(Rational value) => new(value);
    public static Polynomial operator +(Polynomial a, Polynomial b) => new(Enumerable.Range(0, Math.Max(a.Degree, b.Degree) + 1).Select(i => a[i] + b[i]).ToArray());
    public static Polynomial operator -(Polynomial a) => new(a.coefficients.Select(c => -c).ToArray());
    public static Polynomial operator -(Polynomial a, Polynomial b) => a + -b;
    public static Polynomial operator *(Polynomial a, Polynomial b)
    {
        if (a.IsZero || b.IsZero) return Zero;
        var result = new Rational[checked(a.Degree + b.Degree + 1)];
        for (var i = 0; i <= a.Degree; i++)
            for (var j = 0; j <= b.Degree; j++) result[i + j] += a[i] * b[j];
        return new(result);
    }
    public static bool operator ==(Polynomial? a, Polynomial? b) => ReferenceEquals(a, b) || (a?.Equals(b) ?? false);
    public static bool operator !=(Polynomial? a, Polynomial? b) => !(a == b);
}
