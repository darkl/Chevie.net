using System.Numerics;

namespace Chevie;

/// <summary>One compressed dual phase Power × q^FrobeniusPower × β + Shift modulo one.</summary>
/// <param name="SourceCoordinate">Zero-based factor supplying β in the original GL row.</param>
/// <param name="FrobeniusPower">Frobenius position of the representative inside that orbit.</param>
/// <param name="Power">Compression divisor d.</param>
/// <param name="Shift">The rational shift (d − 1)/2 before reduction modulo one.</param>
public readonly record struct SLTraceCoordinate(int SourceCoordinate, int FrobeniusPower, int Power, Rational Shift)
{
    internal BigInteger Exponent(BigInteger q, Rational[] dualPhases, int degree)
    {
        var phase = Power * BigInteger.Pow(q, FrobeniusPower) * dualPhases[SourceCoordinate] + Shift;
        var modulus = BigInteger.Pow(q, degree) - 1;
        var exponent = phase * modulus;
        if (!exponent.IsInteger) throw new InvalidOperationException("Nonintegral compressed exponent.");
        var residue = exponent.Numerator % modulus;
        return residue.Sign < 0 ? residue + modulus : residue;
    }
}

/// <summary>One divisor component of the ordered cyclic Fourier sum.</summary>
/// <param name="Order">The divisor d of the self-twist order.</param>
/// <param name="Coefficient">Rational polynomial weight, including the Fourier normalization.</param>
/// <param name="Gauss">The formal Gauss product, absent for d = 1.</param>
/// <param name="Source">The GL expression in dimension n/d.</param>
/// <param name="Coordinates">Dual coordinates in the factor order of the smaller GL expression.</param>
public sealed record SLTraceComponent(int Order, LaurentPolynomial Coefficient, SLGaussProduct? Gauss,
    GLCharacterExpression Source, IReadOnlyList<SLTraceCoordinate> Coordinates)
{
    // TsChevie, LinearTraceComponents.ts (MIT, see PROVENANCE.md).
    internal static IEnumerable<SLTraceComponent> Build(OrderedSLCharacterExpression row,
        SLTraceDomain domain, int maximumTerms)
    {
        var lift = row.Source.Lift;
        var h = row.Order;
        var identity = lift.Factors.Select((_, i) => new SLTraceCoordinate(i, 0, 1, Rational.Zero)).ToArray();
        yield return new(1, new Rational(1, h), null, lift, Array.AsReadOnly(identity));

        var offset = (long)row.Source.LabelPower + row.OriginPower - row.Index;
        for (var d = 2; d <= h; d++)
        {
            if (h % d != 0 || lift.Class.Primary.Any(p => p.Partition.Any(k => k % d != 0))) continue;
            var m = lift.Class.Dimension / d;
            var primary = lift.Class.Primary.Select(p =>
                new GLPrimary(p.Orbit, p.Degree, p.Partition.Select(k => k / d).ToArray())).ToArray();
            var (factors, coordinates) = domain.Compress(d);
            var source = new GLCharacterExpression(new GLJordanClass(m, primary), factors, maximumTerms);

            // Half the codimension in the compressed class contributes to the q power.
            var halfCodimension = primary.Sum(p => p.Degree * p.Partition.Select((k, i) => (long)i * k).Sum());
            var parity = primary.Sum(p => (p.Degree - 1) * p.Multiplicity);
            var sign = d % 2 == 0 && parity % 2 != 0 ? -1 : 1;
            var weight = new Rational(sign * FourierWeight(d, offset), h);
            var coefficient = new LaurentPolynomial([weight], checked((int)((d - 1) * halfCodimension)));
            yield return new(d, coefficient, new SLGaussProduct(d, m), source, Array.AsReadOnly(coordinates));
        }
    }

    // Ramanujan sum over generators of order d, including zero weights.
    private static long FourierWeight(int d, long offset)
    {
        long sum = 0;
        for (var e = 1; e <= d; e++)
            if (d % e == 0 && offset % e == 0)
                sum += e * TypeAJordanData.Mobius(d / e);
        return sum;
    }
}

/// <summary>One symbolic summand in divisor order and then GL term order.</summary>
/// <param name="Order">Order of the corresponding trace component.</param>
/// <param name="Coefficient">Component weight times the GL coefficient.</param>
/// <param name="Gauss">Formal Gauss product, absent for the ambient term.</param>
/// <param name="Arguments">Norm powers in the component's dual coordinate order.</param>
public sealed record SLTraceTerm(int Order, LaurentPolynomial Coefficient, SLGaussProduct? Gauss,
    IReadOnlyList<IReadOnlyList<GLNormPower>> Arguments);

/// <summary>One exact summand of a specialized ordered SL character value.</summary>
/// <param name="Order">Order of the corresponding trace component.</param>
/// <param name="Coefficient">Rational coefficient at the supplied field size.</param>
/// <param name="Theta">Product of the compressed character evaluations.</param>
/// <param name="Gauss">Exact Gauss product, equal to one on the ambient component.</param>
public sealed record SLTraceContribution(int Order, Rational Coefficient, Cyclotomic Theta, Cyclotomic Gauss)
{
    /// <summary>Product of the coefficient, character factor and Gauss product.</summary>
    public Cyclotomic Contribution => Theta * Coefficient * Gauss;
}
