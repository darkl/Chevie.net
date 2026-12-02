using System.Collections.Concurrent;
using RationalPolynomial = Chevie.Polynomial;

namespace Chevie;

/// <summary>An exact element of a cyclotomic field, using the embedding E(n) = exp(2*pi*i/n).</summary>
public sealed class Cyclotomic : IEquatable<Cyclotomic>
{
    private static readonly ConcurrentDictionary<int, RationalPolynomial> polynomials = new();
    private readonly RationalPolynomial value;
    /// <summary>The least conductor among divisors of the construction field containing this value.</summary>
    public int Conductor { get; }
    public IReadOnlyList<Rational> Coefficients => value.Coefficients;
    public bool IsZero => value.IsZero;
    public bool IsRational => Conductor == 1;
    public Rational RationalValue => IsRational ? value[0] : throw new InvalidOperationException("The value is not rational.");
    public static Cyclotomic Zero { get; } = new(1, RationalPolynomial.Zero);
    public static Cyclotomic One { get; } = new(1, RationalPolynomial.One);

    public Cyclotomic(int conductor, IEnumerable<Rational> coefficients)
        : this(conductor, new RationalPolynomial(coefficients.ToArray())) { }

    private Cyclotomic(int conductor, RationalPolynomial value)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(conductor, 1);
        value = value.DivRem(Polynomial(conductor)).Remainder;
        if (value.Degree <= 0)
        {
            Conductor = 1;
            this.value = value;
            return;
        }
        // Exact field membership gives one canonical representation, including E(6)=1+E(3).
        // No floating point approximation participates in equality or hashing.
        for (var divisor = 2; divisor < conductor; divisor++)
        {
            if (conductor % divisor == 0 && TryDescend(value, conductor, divisor, out var smaller))
            {
                conductor = divisor;
                value = smaller;
                break;
            }
        }
        Conductor = conductor;
        this.value = value;
    }

    public static Cyclotomic RootOfUnity(int order)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(order, 1);
        return new(order, RationalPolynomial.Variable);
    }

    /// <summary>Computes the monic cyclotomic polynomial Phi_order from x^order-1.</summary>
    public static RationalPolynomial Polynomial(int order)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(order, 1);
        return polynomials.GetOrAdd(order, n =>
        {
            var result = RationalPolynomial.Variable.Pow(n) - 1;
            for (var d = 1; d < n; d++)
                if (n % d == 0) result = result.DivideExact(Polynomial(d));
            return result;
        });
    }

    private RationalPolynomial Embed(int conductor)
    {
        if (conductor == Conductor || IsRational) return value;
        var step = conductor / Conductor;
        var coefficients = new Rational[checked(value.Degree * step + 1)];
        for (var k = 0; k <= value.Degree; k++) coefficients[k * step] = value[k];
        return new RationalPolynomial(coefficients).DivRem(Polynomial(conductor)).Remainder;
    }

    private static bool TryDescend(RationalPolynomial value, int conductor, int divisor, out RationalPolynomial smaller)
    {
        var modulus = Polynomial(conductor);
        var rows = modulus.Degree;
        var columns = Polynomial(divisor).Degree;
        var system = new Rational[rows, columns + 1];
        for (var col = 0; col < columns; col++)
        {
            var basis = RationalPolynomial.Variable.Pow(checked(col * (conductor / divisor))).DivRem(modulus).Remainder;
            for (var row = 0; row < rows; row++) system[row, col] = basis[row];
        }
        for (var row = 0; row < rows; row++) system[row, columns] = value[row];
        for (var col = 0; col < columns; col++)
        {
            var pivot = col;
            while (pivot < rows && system[pivot, col].IsZero) pivot++;
            if (pivot == rows) throw new InvalidOperationException("A cyclotomic field embedding must be injective.");
            for (var k = col; k <= columns; k++)
                (system[col, k], system[pivot, k]) = (system[pivot, k], system[col, k]);
            var scale = system[col, col];
            for (var k = col; k <= columns; k++) system[col, k] /= scale;
            for (var row = 0; row < rows; row++)
            {
                if (row == col || system[row, col].IsZero) continue;
                var factor = system[row, col];
                for (var k = col; k <= columns; k++) system[row, k] -= factor * system[col, k];
            }
        }
        smaller = RationalPolynomial.Zero;
        for (var row = columns; row < rows; row++)
            if (!system[row, columns].IsZero) return false;
        smaller = new(Enumerable.Range(0, columns).Select(row => system[row, columns]).ToArray());
        return true;
    }

    public Cyclotomic Conjugate()
    {
        if (IsRational) return this;
        var modulus = Polynomial(Conductor);
        var inverseRoot = RationalPolynomial.Variable.Pow(Conductor - 1).DivRem(modulus).Remainder;
        var result = RationalPolynomial.Zero;
        for (var k = value.Degree; k >= 0; k--) result = (result * inverseRoot + value[k]).DivRem(modulus).Remainder;
        return new(Conductor, result);
    }

    public Cyclotomic Inverse()
    {
        if (IsZero) throw new DivideByZeroException();
        var r0 = Polynomial(Conductor);
        var r1 = value;
        var s0 = RationalPolynomial.Zero;
        var s1 = RationalPolynomial.One;
        while (!r1.IsZero)
        {
            var (quotient, remainder) = r0.DivRem(r1);
            (r0, r1) = (r1, remainder);
            (s0, s1) = (s1, s0 - quotient * s1);
        }
        return new(Conductor, s0 * (Rational.One / r0[0]));
    }

    public Cyclotomic Pow(int exponent)
    {
        var n = (long)exponent;
        var factor = n < 0 ? Inverse() : this;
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

    private static int CommonConductor(Cyclotomic a, Cyclotomic b)
    {
        var x = a.Conductor;
        var y = b.Conductor;
        while (y != 0) (x, y) = (y, x % y);
        return checked(a.Conductor / x * b.Conductor);
    }
    public bool Equals(Cyclotomic? other) => other is not null && Conductor == other.Conductor && value == other.value;
    public override bool Equals(object? obj) => obj is Cyclotomic other && Equals(other);
    public override int GetHashCode() => HashCode.Combine(Conductor, value);
    public override string ToString() => IsRational ? RationalValue.ToString() : new LaurentPolynomial(value.Coefficients).ToString($"E({Conductor})");
    public static implicit operator Cyclotomic(int value) => new(1, new RationalPolynomial(value));
    public static implicit operator Cyclotomic(Rational value) => new(1, new RationalPolynomial(value));
    public static Cyclotomic operator +(Cyclotomic a, Cyclotomic b)
    {
        var conductor = CommonConductor(a, b);
        return new(conductor, a.Embed(conductor) + b.Embed(conductor));
    }
    public static Cyclotomic operator -(Cyclotomic a) => new(a.Conductor, -a.value);
    public static Cyclotomic operator -(Cyclotomic a, Cyclotomic b) => a + -b;
    public static Cyclotomic operator *(Cyclotomic a, Cyclotomic b)
    {
        var conductor = CommonConductor(a, b);
        return new(conductor, a.Embed(conductor) * b.Embed(conductor));
    }
    public static Cyclotomic operator /(Cyclotomic a, Cyclotomic b) => a * b.Inverse();
    public static bool operator ==(Cyclotomic? a, Cyclotomic? b) => ReferenceEquals(a, b) || (a?.Equals(b) ?? false);
    public static bool operator !=(Cyclotomic? a, Cyclotomic? b) => !(a == b);
}
