using System.Globalization;
using System.Numerics;

namespace Chevie;

/// <summary>An arbitrary precision fraction in lowest terms with positive denominator.</summary>
public readonly struct Rational : IEquatable<Rational>, IComparable<Rational>
{
    // This representation makes default(Rational) the valid number zero.
    private readonly BigInteger denominatorMinusOne;
    public BigInteger Numerator { get; }
    public BigInteger Denominator => denominatorMinusOne + BigInteger.One;
    public bool IsZero => Numerator.IsZero;
    public bool IsInteger => denominatorMinusOne.IsZero;
    public int Sign => Numerator.Sign;
    public static Rational Zero => default;
    public static Rational One => new(1);

    public Rational(BigInteger numerator) : this(numerator, BigInteger.One) { }

    public Rational(BigInteger numerator, BigInteger denominator)
    {
        if (denominator.IsZero) throw new DivideByZeroException();
        var gcd = BigInteger.GreatestCommonDivisor(numerator, denominator);
        if (denominator.Sign < 0) gcd = -gcd;
        Numerator = numerator / gcd;
        denominatorMinusOne = denominator / gcd - BigInteger.One;
    }

    public Rational Pow(int exponent)
    {
        var n = (long)exponent;
        var factor = n < 0 ? new Rational(Denominator, Numerator) : this;
        n = Math.Abs(n);
        var result = One;
        while (n > 0)
        {
            if ((n & 1) != 0) result *= factor;
            n >>= 1;
            if (n > 0) factor *= factor;
        }
        return result;
    }

    public static Rational Parse(string text) => TryParse(text, out var value)
        ? value : throw new FormatException("Expected an integer or a fraction with nonzero denominator.");

    public static bool TryParse(string? text, out Rational value)
    {
        value = Zero;
        if (text is null) return false;
        var parts = text.Split('/');
        if (parts.Length is < 1 or > 2 ||
            !BigInteger.TryParse(parts[0], NumberStyles.Integer, CultureInfo.InvariantCulture, out var numerator))
            return false;
        var denominator = BigInteger.One;
        if (parts.Length == 2 &&
            (!BigInteger.TryParse(parts[1], NumberStyles.Integer, CultureInfo.InvariantCulture, out denominator) ||
             denominator.IsZero)) return false;
        value = new(numerator, denominator);
        return true;
    }

    public int CompareTo(Rational other) => (Numerator * other.Denominator).CompareTo(other.Numerator * Denominator);
    public bool Equals(Rational other) => Numerator == other.Numerator && Denominator == other.Denominator;
    public override bool Equals(object? obj) => obj is Rational other && Equals(other);
    public override int GetHashCode() => HashCode.Combine(Numerator, Denominator);
    public override string ToString() => IsInteger
        ? Numerator.ToString(CultureInfo.InvariantCulture)
        : string.Create(CultureInfo.InvariantCulture, $"{Numerator}/{Denominator}");

    public static implicit operator Rational(int value) => new(value);
    public static implicit operator Rational(long value) => new(value);
    public static implicit operator Rational(BigInteger value) => new(value);
    public static Rational operator +(Rational a, Rational b) => new(a.Numerator * b.Denominator + b.Numerator * a.Denominator, a.Denominator * b.Denominator);
    public static Rational operator -(Rational a, Rational b) => a + -b;
    public static Rational operator -(Rational a) => new(-a.Numerator, a.Denominator);
    public static Rational operator *(Rational a, Rational b) => new(a.Numerator * b.Numerator, a.Denominator * b.Denominator);
    public static Rational operator /(Rational a, Rational b) => new(a.Numerator * b.Denominator, a.Denominator * b.Numerator);
    public static bool operator ==(Rational a, Rational b) => a.Equals(b);
    public static bool operator !=(Rational a, Rational b) => !a.Equals(b);
    public static bool operator <(Rational a, Rational b) => a.CompareTo(b) < 0;
    public static bool operator >(Rational a, Rational b) => a.CompareTo(b) > 0;
    public static bool operator <=(Rational a, Rational b) => a.CompareTo(b) <= 0;
    public static bool operator >=(Rational a, Rational b) => a.CompareTo(b) >= 0;
}
