using System.Numerics;

namespace Chevie;

// Characters.ts and ProjectiveOrthogonalDescent.ts (MIT). The SO weight
// determines the sign on −I. On GSO and GO the connected extension also
// records the quadratic twist and omega supplies the remaining weight.
internal sealed class ProjectiveOrthogonalDescent
{
    internal string Id { get; }
    internal string Label { get; }
    internal IReadOnlyList<int> Signs { get; }
    internal IReadOnlyList<(string Name, LaurentPolynomial Modulus)> Inputs { get; }
    internal IReadOnlyList<(int Degree, int Sign, int Quadratic, int Required, LaurentPolynomial Available)> Capacities { get; }
    internal LaurentPolynomial Offset { get; }
    internal IReadOnlyList<int> Weights { get; }
    internal LaurentPolynomial Constant { get; }
    internal LaurentPolynomial Multiplicity { get; }

    private ProjectiveOrthogonalDescent(FamilyIdentity identity, int index, string label, SOEvenCharacterFamily lift,
        ReciprocalDescent.Assignment parity, LaurentPolynomial offset, int[] weights)
    {
        (Offset, Constant, Multiplicity) = (offset, -offset, parity.Multiplicity);
        Weights = Array.AsReadOnly(weights);
        Signs = Array.AsReadOnly(parity.Signs);
        Capacities = Array.AsReadOnly(parity.Capacities);
        Inputs = Array.AsReadOnly(lift.Orbits.Select(o => (o.Name, o.Modulus)).ToArray());
        Label = label;
        if (Signs.Count != 0)
        {
            var marks = string.Join(',', Signs.Select(s => s == 1 ? "even" : "odd"));
            Label = label.Insert(lift.PrimaryLabelLength, " " + marks);
        }
        Id = identity.Id("character", index, Label);
    }

    internal static IEnumerable<(T Lift, ProjectiveOrthogonalDescent Descent)> Enumerate<T>(FamilyIdentity identity,
        IEnumerable<T> families, int residue, Func<T, SOEvenCharacterFamily> orthogonal, Func<T, string> label)
    {
        var index = 0;
        foreach (var (lift, parity) in ReciprocalDescent.AssignedLifts(families, r => orthogonal(r).Orbits, residue))
        {
            var row = orthogonal(lift);
            var offset = GSOArguments.ScalarOffset(row);
            var weights = row.Factors.Select(f => f.Multiplicity).ToArray();
            if (ReciprocalDescent.CenterTrivial(offset, weights, parity.Signs, residue))
                yield return (lift, new(identity, index++, label(lift), row, parity, offset, weights));
        }
    }

    internal BigInteger Count(BigInteger q) =>
        FamilyCount.Evaluate(q, Multiplicity, Capacities.Select(c => (c.Required, c.Available)));

    // Only similitude quotients append the dependent multiplier character.
    // Solve on the original starts before any reduction by torus periods.
    internal (BigInteger[] Free, BigInteger[] Full) LiftDigits(BigInteger fieldSize, IReadOnlyList<BigInteger> exponents)
    {
        ArgumentNullException.ThrowIfNull(exponents);
        var digits = exponents.ToArray();
        var omega = ReciprocalDescent.MultiplierExponent(fieldSize, digits, Signs, Weights, Constant);
        return (digits, [.. digits, omega]);
    }

    private static BigInteger ScalarWeight(SOEvenCharacterFamily row, BigInteger q, IReadOnlyList<BigInteger> digits)
    {
        var weight = GSOArguments.ScalarOffset(row).Evaluate(q).Numerator;
        for (var i = 0; i < row.Factors.Count; i++)
            weight += row.Factors[i].Multiplicity * digits[i];
        return weight;
    }

    internal static void RequireTrivialOnNegation(SOEvenCharacterFamily lift, BigInteger q, IReadOnlyList<BigInteger> digits)
    {
        if (!ScalarWeight(lift, q, digits).IsEven)
            throw new ArgumentException("The SO character acts nontrivially on −I.", nameof(lift));
    }

    // Supplied lifts can use either solution of the congruence. Evaluate
    // their original Clifford choice and omega together, even on zero traces.
    internal static void RequireTrivialCenter(GSOCharacterFamily lift, BigInteger q, IReadOnlyList<BigInteger> digits)
    {
        var weight = ScalarWeight(lift.Orthogonal, q, digits) + 2 * digits[^1];
        if (weight % (q - 1) != 0)
            throw new ArgumentException("The character acts nontrivially on rational scalars.", nameof(lift));
    }
}
