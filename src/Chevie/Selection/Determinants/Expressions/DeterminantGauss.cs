using System.Numerics;

namespace Chevie;

// selection/type-a/Gauss.ts and ordered/LinearTraceGauss.ts (MIT, see PROVENANCE.md).
internal static class DeterminantGauss
{
    internal sealed record Normalization(Cyclotomic Unit, int? FieldResidue, GaussResidue[] Alternatives);

    internal static Normalization[] Cases(TypeAFieldBranch branch, DeterminantTrace[] traces, int square)
    {
        var relevant = traces.Where(c => c.Order % 2 == 0 && !c.Weight.IsZero).ToArray();
        if (relevant.Length == 0) return [new(Cyclotomic.One, null, [])];

        // For even d, gcd(2n,q−ε)/d has the parity of (q−ε)/d.
        var residue = (int)((branch.FieldIndex + branch.Step) % 4);
        var imaginary = Cyclotomic.RootOfUnity(4);
        if (relevant.All(c => c.QuadraticPower % 2 == 0))
            return [new(imaginary.Pow((residue - 1) / 2), null, [])];

        // Hasse–Davenport for the absolute-trace additive character.
        // The unit is square · (−1)^(f−1) times i^f for p ≡ 3, or just
        // square · (−1)^(f−1) for p ≡ 1. The root √q stays positive.
        Cyclotomic Unit(GaussResidue pair)
        {
            var sign = pair.Exponent % 2 == 0 ? -square : square;
            return pair.Prime == 3 ? imaginary.Pow(pair.Exponent) * sign : sign;
        }

        var groups = Residues(branch).Distinct().GroupBy(Unit).ToArray();
        if (groups.Length == 0) throw new InvalidOperationException("No admissible quadratic Gauss normalization.");
        if (groups.Length == 1) return [new(groups[0].Key, null, [])];
        return groups.Select(g => new Normalization(g.Key, residue, g.ToArray())).ToArray();
    }

    // Visit all possible prime residue classes modulo 2n. Nonunits must
    // themselves be prime divisors. Include f mod 4 in the cycle state.
    private static IEnumerable<GaussResidue> Residues(TypeAFieldBranch branch)
    {
        var modulus = branch.Modulus;
        if (branch.Characteristic is int p)
        {
            foreach (var pair in Orbit(p)) yield return pair;
            yield break;
        }
        for (long a = 1; a < modulus; a += 2)
        {
            if (BigInteger.GreatestCommonDivisor(a, modulus) != 1 &&
                (modulus % a != 0 || !IsPrimeDivisor(a))) continue;
            foreach (var pair in Orbit(a)) yield return pair;
        }

        IEnumerable<GaussResidue> Orbit(long prime)
        {
            var seen = new HashSet<(long, int)>();
            var power = prime % modulus;
            var exponent = 1;
            while (seen.Add((power, exponent)))
            {
                if (BigInteger.GreatestCommonDivisor(modulus, power - branch.Step) == branch.FieldIndex)
                    yield return new((int)(prime % 4), exponent);
                power = (long)((BigInteger)power * prime % modulus);
                exponent = (exponent + 1) % 4;
            }
        }

        static bool IsPrimeDivisor(long candidate)
        {
            for (long divisor = 3; divisor * divisor <= candidate; divisor += 2)
                if (candidate % divisor == 0) return false;
            return candidate > 1;
        }
    }
}
