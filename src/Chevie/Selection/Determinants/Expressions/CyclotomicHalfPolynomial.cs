using System.Collections.ObjectModel;
using System.Numerics;

namespace Chevie;

/// <summary>An exact polynomial in the positive square root of q with cyclotomic coefficients.</summary>
public sealed class CyclotomicHalfPolynomial
{
    /// <summary>Nonzero coefficients in ascending order. The key k denotes the term in q^(k/2).</summary>
    public IReadOnlyDictionary<int, Cyclotomic> Coefficients { get; }

    /// <summary>Coefficient of q^(twicePower/2), or zero for a missing power.</summary>
    public Cyclotomic this[int twicePower] => Coefficients.GetValueOrDefault(twicePower, Cyclotomic.Zero);

    internal CyclotomicHalfPolynomial(SortedDictionary<int, Cyclotomic> terms) =>
        Coefficients = new ReadOnlyDictionary<int, Cyclotomic>(terms);

    internal CyclotomicHalfPolynomial(LaurentPolynomial polynomial, int shift, Cyclotomic unit)
    {
        var terms = new SortedDictionary<int, Cyclotomic>();
        for (var k = polynomial.Valuation; k <= polynomial.Degree; k++)
            if (!polynomial[k].IsZero) terms.Add(checked(2 * k + shift), unit * polynomial[k]);
        Coefficients = new ReadOnlyDictionary<int, Cyclotomic>(terms);
    }

    internal void AddTo(SortedDictionary<int, Cyclotomic> sum, Cyclotomic factor)
    {
        foreach (var (power, coefficient) in Coefficients)
        {
            var value = sum.GetValueOrDefault(power, Cyclotomic.Zero) + coefficient * factor;
            if (value.IsZero) sum.Remove(power);
            else sum[power] = value;
        }
    }

    // Extract all square factors from q = p^f. The Gauss unit already
    // belongs to the cyclotomic coefficient of the positive real root.
    internal DeterminantValue Evaluate(PrimePower field, BigInteger degree)
    {
        var a = Cyclotomic.Zero;
        var b = Cyclotomic.Zero;
        foreach (var (power, coefficient) in Coefficients)
        {
            var term = coefficient * new Rational(BigInteger.Pow(field.Size, power / 2));
            if (power % 2 == 0) a += term;
            else b += term;
        }
        if (!b.IsZero)
        {
            b *= new Rational(BigInteger.Pow(field.Characteristic, field.Exponent / 2));
            if (field.Exponent % 2 == 0)
            {
                a += b;
                b = Cyclotomic.Zero;
            }
        }
        return new(degree, a, b, b.IsZero ? BigInteger.One : field.Characteristic);
    }
}

/// <summary>Degree and exact value A + B√d of an individual determinant character.</summary>
/// <param name="Degree">Degree after restriction to the selected group.</param>
/// <param name="Constant">Cyclotomic coordinate A.</param>
/// <param name="RadicalCoefficient">Coefficient B of the positive real square root.</param>
/// <param name="Radicand">Prime characteristic d for a remaining square root, otherwise one.</param>
public sealed record DeterminantValue(BigInteger Degree, Cyclotomic Constant,
    Cyclotomic RadicalCoefficient, BigInteger Radicand);
