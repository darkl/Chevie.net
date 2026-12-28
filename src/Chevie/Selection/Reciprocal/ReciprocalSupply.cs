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

    internal ReciprocalSupply(SpPrimary[] sorted, Func<int, int, LaurentPolynomial>? orbitCount = null)
    {
        var pools = sorted.GroupBy(p => (p.Degree, p.Sign)).ToArray();
        Capacities = Array.AsReadOnly(pools.Select(g => (g.Key.Degree, g.Key.Sign, g.Count(),
            (orbitCount ?? ReciprocalFamilySelector.OrbitCount)(g.Key.Degree, g.Key.Sign))).ToArray());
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
    public static LaurentPolynomial OrbitCount(int degree, int sign) =>
        ReciprocalCounts.OrbitCount(degree, sign, MultiplierSquareClass.Square);
}
