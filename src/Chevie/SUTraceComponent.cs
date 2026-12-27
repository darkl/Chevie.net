using System.Numerics;

namespace Chevie;

/// <summary>One compressed signed dual phase d (−q)^j β + (d − 1)/2 modulo one.</summary>
/// <param name="SourceCoordinate">Zero-based original GU factor supplying the signed phase β.</param>
/// <param name="FrobeniusPower">Position j in that signed Frobenius orbit.</param>
/// <param name="Power">Compression divisor d.</param>
/// <param name="Shift">The rational shift (d − 1)/2 before reduction modulo one.</param>
public readonly record struct SUTraceCoordinate(int SourceCoordinate, int FrobeniusPower, int Power, Rational Shift)
{
    internal BigInteger Exponent(BigInteger q, Rational[] dualPhases, int degree)
    {
        var phase = Power * BigInteger.Pow(-q, FrobeniusPower) * dualPhases[SourceCoordinate] + Shift;
        // The original phases already include the even-period sign. Convert the
        // product back to the cyclic exponent of the new orbit, using its period.
        var even = degree % 2 == 0;
        var modulus = BigInteger.Pow(q, degree) - (even ? 1 : -1);
        var exponent = TypeAClassPhases.ModuloOne(phase) * (even ? -modulus : modulus);
        if (!exponent.IsInteger) throw new InvalidOperationException("Nonintegral compressed GU exponent.");
        return exponent.Numerator;
    }
}

/// <summary>Finite-field factors left after extracting the polynomial part of a unitary regular trace.</summary>
/// <param name="Order">Order d of the determinant character α.</param>
/// <param name="MinusOnePower">Exponent of α(−1), reduced modulo two.</param>
/// <param name="QuadraticGauss">Whether the middle simple root contributes a quadratic Gauss sum.</param>
public readonly record struct SURegularScalar(int Order, int MinusOnePower, bool QuadraticGauss)
{
    internal int DeterminantSign(BigInteger period) =>
        Order % 2 == 0 && MinusOnePower == 1 && !(period / Order).IsEven ? -1 : 1;

    internal Cyclotomic Evaluate(BigInteger q, (long Prime, int Exponent) field, int squareClass, int maximumTerms)
    {
        // The order divides q + 1 by the validated self-twist certificate.
        var scalar = QuadraticGauss
            ? new SLGaussProduct(2, 1).Evaluate(q, field, squareClass, maximumTerms)
            : Cyclotomic.One;
        return DeterminantSign(q + 1) * scalar;
    }
}

/// <summary>One divisor component of the ordered SU Fourier sum.</summary>
/// <param name="Order">Divisor d of the self-twist order h.</param>
/// <param name="Coefficient">Signed rational polynomial including the Fourier weight and division by h.</param>
/// <param name="RegularScalar">Formal regular scalar, absent for the ambient component.</param>
/// <param name="Source">The ordinary GU character expression in dimension n/d.</param>
/// <param name="Coordinates">Signed dual coordinates in the smaller GU factor order.</param>
public sealed record SUTraceComponent(int Order, LaurentPolynomial Coefficient, SURegularScalar? RegularScalar,
    GUCharacterExpression Source, IReadOnlyList<SUTraceCoordinate> Coordinates)
{
    // TsChevie, UnitaryTraceComponents.ts and unitary-clifford-traces.md (MIT, see PROVENANCE.md).
    internal static IEnumerable<SUTraceComponent> Build(OrderedSUCharacterExpression row,
        TypeATraceDomain domain, int maximumTerms)
    {
        var lift = row.Source.Lift;
        var h = row.Order;
        var n = lift.Class.Dimension;
        var identity = lift.Factors.Select((_, i) => new SUTraceCoordinate(i, 0, 1, Rational.Zero)).ToArray();
        yield return new(1, new Rational(1, h), null, lift, Array.AsReadOnly(identity));

        var offset = (long)row.Source.LabelPower + row.OriginPower - row.Index;
        for (var d = 2; d <= h; d++)
        {
            if (h % d != 0 || lift.Class.Primary.Any(p => p.Partition.Any(k => k % d != 0))) continue;
            var orbits = domain.Compress(d);
            var factors = orbits.Select(o => new GUCharacterFactor(o.Name, o.Degree, o.Partition)).ToArray();
            var coordinates = orbits.Select(o =>
                new SUTraceCoordinate(o.Factor, o.FrobeniusPower, d, new Rational(d - 1, 2))).ToArray();

            // Only the original class must have determinant one.
            var primary = lift.Class.Primary.Select(p =>
                new GUPrimary(p.Orbit, p.Degree, p.Partition.Select(k => k / d).ToArray())).ToArray();
            var smaller = new GUCharacterExpression(new GUJordanClass(n / d, primary), factors, maximumTerms);
            var (coefficient, scalar) = Weight(lift, smaller, d, h, offset);
            yield return new(d, coefficient, scalar, smaller, Array.AsReadOnly(coordinates));
        }
    }

    // Equations (2), (3) and (5). The two Weyl signs convert the respective
    // torus averages, and b records reversal of the Hermitian flags.
    private static (LaurentPolynomial, SURegularScalar) Weight(GUCharacterExpression lift,
        GUCharacterExpression smaller, int d, int h, long offset)
    {
        var n = lift.Class.Dimension;
        var m = smaller.Class.Dimension;
        var primary = smaller.Class.Primary;
        var k = primary.Sum(p => p.Degree * p.Partition.Select((part, i) => (long)i * part).Sum());
        var b = (long)m * (m - 1) / 2 + primary.Sum(p => (long)(p.Degree - 1) * p.Multiplicity
            + p.Degree * TypeACharacterExpansion.PartitionPairs(p.Partition));

        var half = (n - 1) / 2;
        var multiples = half / d;
        var quadratic = n % 2 == 0 && (n / 2) % d != 0;
        var pairedPower = (long)half * (half + 1) / 2 - (long)d * multiples * (multiples + 1) / 2;
        var scalar = new SURegularScalar(d, (int)(pairedPower % 2), quadratic);
        var sign = lift.Expansion.WeylSign() * smaller.Expansion.WeylSign();
        if ((n / 2 + multiples) % 2 != 0) sign = -sign;
        if (n % 2 == 0 && !quadratic) sign = -sign;
        if (d % 2 == 0 && (b + k) % 2 != 0) sign = -sign;

        var weight = new Rational(sign * TypeATraceDomain.FourierWeight(d, offset), h);
        var power = checked((int)((d - 1) * k + half - multiples));
        return (new LaurentPolynomial([weight], power), scalar);
    }
}

/// <summary>One symbolic summand in divisor order and then GU term order.</summary>
/// <param name="Order">Order of the trace component.</param>
/// <param name="Coefficient">Component weight times the GU coefficient.</param>
/// <param name="RegularScalar">Formal regular scalar for this component, absent for order one.</param>
/// <param name="Arguments">Signed norm powers in the component's dual coordinate order.</param>
public sealed record SUTraceTerm(int Order, LaurentPolynomial Coefficient, SURegularScalar? RegularScalar,
    IReadOnlyList<IReadOnlyList<GUNormPower>> Arguments);

/// <summary>One exact summand of a specialized ordered SU value.</summary>
/// <param name="Order">Order of the trace component.</param>
/// <param name="Coefficient">Rational coefficient at the supplied field size.</param>
/// <param name="Theta">Product of compressed GU character evaluations.</param>
/// <param name="RegularScalar">Exact regular scalar, equal to one for order one.</param>
public sealed record SUTraceContribution(int Order, Rational Coefficient, Cyclotomic Theta, Cyclotomic RegularScalar)
{
    /// <summary>Product of the coefficient, character factor and regular scalar.</summary>
    public Cyclotomic Contribution => Theta * Coefficient * RegularScalar;
}
