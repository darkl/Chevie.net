namespace Chevie;

// TraceOrbitCounts.ts (MIT, see PROVENANCE.md).
internal static class ReciprocalCounts
{
    internal static LaurentPolynomial OrbitCount(int degree, int sign, MultiplierSquareClass branch, bool characteristicTwo = false)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(degree, 1);
        if (sign is not (1 or -1)) throw new ArgumentOutOfRangeException(nameof(sign));
        var sum = LaurentPolynomial.Zero;
        foreach (var e in TypeAJordanData.Divisors(degree))
        {
            var index = degree / e;
            var coefficient = TypeAJordanData.Mobius(index);
            if (coefficient == 0 || index % 2 == 0 && sign == -1) continue;
            // In characteristic two y=0 is the unique self-dual trace.
            // Otherwise a nonsquare multiplier acquires its two roots in even extensions.
            var zeros = characteristicTwo ? 1 : branch == MultiplierSquareClass.Square || e % 2 == 0 ? 2 : 0;
            var traces = LaurentPolynomial.Variable.Pow(e) - zeros;
            sum += coefficient * (index % 2 == 0 ? 2 * traces : traces - sign);
        }
        return sum * new Rational(1, 2L * degree);
    }
}
