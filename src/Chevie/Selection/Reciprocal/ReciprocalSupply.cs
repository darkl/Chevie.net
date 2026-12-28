namespace Chevie;

// TraceOrbitCounts.ts and TraceOrbits.ts (MIT, see PROVENANCE.md).
// Each trace y = x + 1/x counts the reciprocal pair only once.
internal sealed class ReciprocalSupply
{
    internal IReadOnlyList<(int Degree, int Sign, int Required, LaurentPolynomial Available)> Capacities { get; }
    internal Lazy<LaurentPolynomial> Multiplicity { get; }

    internal static int ProfileWittSign(IEnumerable<SpPrimary> primary, int fixedSign = 1)
    {
        foreach (var p in primary) if (p.Sign == -1 && p.Multiplicity % 2 != 0) fixedSign *= -1;
        return fixedSign;
    }

    internal ReciprocalSupply(SpPrimary[] sorted)
    {
        var pools = sorted.GroupBy(p => (p.Degree, p.Sign)).ToArray();
        Capacities = Array.AsReadOnly(pools.Select(g => (g.Key.Degree, g.Key.Sign, g.Count(),
            ReciprocalFamilySelector.OrbitCount(g.Key.Degree, g.Key.Sign))).ToArray());
        Multiplicity = new(() =>
        {
            var count = LaurentPolynomial.One;
            for (var i = 0; i < pools.Length; i++)
                count *= TypeAJordanData.CountAssignments(pools[i], Capacities[i].Available,
                    (a, b) => SpPrimary.Compare(a, b) == 0);
            return count;
        });
    }
}

public partial class ReciprocalFamilySelector
{
    /// <summary>Counts irreducible trace polynomials of degree d at odd q, excluding the roots ±2.</summary>
    /// <param name="degree">Positive Frobenius period d of y = x + x⁻¹.</param>
    /// <param name="sign">+1 if X² − yX + 1 splits over the trace field, −1 if Frobenius to the d exchanges the roots.</param>
    // For traces in a proper subfield of even index, every nonzero
    // discriminant becomes a square. Exclude the two traces ±2 throughout.
    public static LaurentPolynomial OrbitCount(int degree, int sign)
    {
        ArgumentOutOfRangeException.ThrowIfLessThan(degree, 1);
        if (sign is not (1 or -1)) throw new ArgumentOutOfRangeException(nameof(sign));
        var sum = LaurentPolynomial.Zero;
        foreach (var e in TypeAJordanData.Divisors(degree))
        {
            var index = degree / e;
            var coefficient = TypeAJordanData.Mobius(index);
            if (coefficient == 0 || index % 2 == 0 && sign == -1) continue;
            var traces = LaurentPolynomial.Variable.Pow(e) - 2;
            sum += coefficient * (index % 2 == 0 ? 2 * traces : traces - sign);
        }
        return sum * new Rational(1, 2L * degree);
    }
}
