using System.Numerics;

namespace Chevie;

// selection/ReciprocalDescent.ts (MIT, PROVENANCE.md).
internal static class ReciprocalDescent
{
    internal sealed record Assignment(int[] Signs, LaurentPolynomial Multiplicity,
        (int Degree, int Sign, int Quadratic, int Required, LaurentPolynomial Available)[] Capacities);

    // The parity assignment precedes the local symbols and Clifford choices
    // in native order. Buffer only one consecutive decorated profile.
    internal static IEnumerable<(T Lift, Assignment Parity)> AssignedLifts<T>(IEnumerable<T> source,
        Func<T, IReadOnlyList<ReciprocalOrbit>> orbits, int residue)
    {
        using var reader = source.GetEnumerator();
        var more = reader.MoveNext();
        while (more)
        {
            var profile = orbits(reader.Current);
            var group = new List<T>();
            do
            {
                group.Add(reader.Current);
                more = reader.MoveNext();
            } while (more && SameProfile(profile, orbits(reader.Current)));
            foreach (var parity in Assignments(profile, residue))
                foreach (var lift in group) yield return (lift, parity);
        }
    }

    private static bool SameProfile(IReadOnlyList<ReciprocalOrbit> a, IReadOnlyList<ReciprocalOrbit> b) =>
        a.Count == b.Count && a.Zip(b).All(p => Same(p.First, p.Second));

    private static bool Same(ReciprocalOrbit a, ReciprocalOrbit b) =>
        a.Degree == b.Degree && a.Sign == b.Sign && a.Partition.SequenceEqual(b.Partition);

    internal static IEnumerable<Assignment> Assignments(IReadOnlyList<ReciprocalOrbit> orbits, int residue)
    {
        var signs = new int[orbits.Count];
        return Visit(0);
        IEnumerable<Assignment> Visit(int index)
        {
            if (index < signs.Length)
            {
                for (var sign = 1; sign >= -1; sign -= 2)
                {
                    if (index > 0 && sign == 1 && signs[index - 1] == -1 && Same(orbits[index], orbits[index - 1])) continue;
                    signs[index] = sign;
                    foreach (var assignment in Visit(index + 1)) yield return assignment;
                }
                yield break;
            }
            var capacities = new List<(int, int, int, int, LaurentPolynomial)>();
            var count = LaurentPolynomial.One;
            foreach (var quadratic in new[] { 1, -1 })
            {
                var primary = orbits.Where((_, i) => signs[i] == quadratic)
                    .Select(o => new SpPrimary(o.Degree, o.Sign, o.Partition.ToArray())).ToArray();
                var supply = new ReciprocalSupply(primary, (d, s) => TraceNegationCounts.ParityPool(d, s, residue, quadratic));
                count *= supply.Multiplicity.Value;
                capacities.AddRange(supply.Capacities.Select(c => (c.Degree, c.Sign, quadratic, c.Required, c.Available)));
            }
            yield return new(signs.ToArray(), count, capacities.ToArray());
        }
    }

    internal static LaurentPolynomial ScalarOffset(ReciprocalSymbol? negative)
    {
        if (negative == null) return LaurentPolynomial.Zero;
        var sign = (negative.Upper.Count - negative.Lower.Count) % 4 == 0 ? 1 : -1;
        return new Rational(1, 2) * (negative.Rank * (LaurentPolynomial.Variable - 1) + 1 - sign);
    }

    internal static bool CenterTrivial(LaurentPolynomial offset, IReadOnlyList<int> weights,
        IReadOnlyList<int> signs, int residue)
    {
        var parity = offset.Evaluate(residue).Numerator;
        for (var i = 0; i < signs.Count; i++)
            if (signs[i] == -1) parity += weights[i];
        return parity.IsEven;
    }

    internal static BigInteger MultiplierExponent(BigInteger q, IReadOnlyList<BigInteger> digits,
        IReadOnlyList<int> signs, IReadOnlyList<int> weights, LaurentPolynomial constant)
    {
        ValidateParity(signs, digits, nameof(digits));
        var numerator = constant.Evaluate(q);
        for (var i = 0; i < digits.Count; i++) numerator -= new Rational(weights[i] * digits[i]);
        if (!numerator.IsInteger || !numerator.Numerator.IsEven)
            throw new ArgumentException("No center-trivial multiplier on the supplied starts.", nameof(digits));
        return numerator.Numerator / 2;
    }

    internal static void ValidateParity(IReadOnlyList<int> signs, IReadOnlyList<BigInteger> digits,
        string parameter)
    {
        ArgumentNullException.ThrowIfNull(digits, parameter);
        if (digits.Count != signs.Count)
            throw new ArgumentException("Supply every free determinant start.", parameter);
        for (var i = 0; i < digits.Count; i++)
            if (digits[i].IsEven != (signs[i] == 1))
                throw new ArgumentException("A determinant start has a different parity mark.", parameter);
    }
}
