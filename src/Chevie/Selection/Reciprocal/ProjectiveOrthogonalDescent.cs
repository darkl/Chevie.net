using System.Numerics;

namespace Chevie;

// Characters.ts and ProjectiveOrthogonalDescent.ts (MIT). The connected
// extension already records the quadratic twist. The same scalar equation
// applies before and after taking the outer graph orbits.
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

    private ProjectiveOrthogonalDescent(FamilyIdentity identity, int index, string label, GSOCharacterFamily lift,
        ReciprocalDescent.Assignment parity, LaurentPolynomial offset, int[] weights)
    {
        (Offset, Constant, Multiplicity) = (offset, -offset, parity.Multiplicity);
        Weights = Array.AsReadOnly(weights);
        Signs = Array.AsReadOnly(parity.Signs);
        Capacities = Array.AsReadOnly(parity.Capacities);
        Inputs = Array.AsReadOnly(lift.Inputs.Take(lift.Orbits.Count).ToArray());
        Label = label;
        if (Signs.Count != 0)
        {
            var marks = string.Join(',', Signs.Select(s => s == 1 ? "even" : "odd"));
            Label = label.Insert(lift.Orthogonal.PrimaryLabelLength, " " + marks);
        }
        Id = identity.Id("character", index, Label);
    }

    internal static IEnumerable<(T Lift, ProjectiveOrthogonalDescent Descent)> Enumerate<T>(FamilyIdentity identity,
        IEnumerable<T> families, int residue, Func<T, GSOCharacterFamily> connected, Func<T, string> label)
    {
        var index = 0;
        foreach (var (lift, parity) in ReciprocalDescent.AssignedLifts(families, r => connected(r).Orbits, residue))
        {
            var row = connected(lift);
            var offset = GSOArguments.ScalarOffset(row.Orthogonal);
            var weights = row.Orthogonal.Factors.Select(f => f.Multiplicity).ToArray();
            if (ReciprocalDescent.CenterTrivial(offset, weights, parity.Signs, residue))
                yield return (lift, new(identity, index++, label(lift), row, parity, offset, weights));
        }
    }

    internal BigInteger Count(BigInteger q) =>
        FamilyCount.Evaluate(q, Multiplicity, Capacities.Select(c => (c.Required, c.Available)));

    internal (BigInteger[] Free, BigInteger Omega) LiftDigits(BigInteger fieldSize, IReadOnlyList<BigInteger> exponents)
    {
        ArgumentNullException.ThrowIfNull(exponents);
        var digits = exponents.ToArray();
        var omega = ReciprocalDescent.MultiplierExponent(fieldSize, digits, Signs, Weights, Constant);
        return (digits, omega);
    }

    // Supplied lifts can use either solution of the congruence. Evaluate
    // their original Clifford choice and omega together, even on zero traces.
    internal static void RequireTrivialCenter(GSOCharacterFamily lift, BigInteger q, IReadOnlyList<BigInteger> digits)
    {
        var weight = GSOArguments.ScalarOffset(lift.Orthogonal).Evaluate(q).Numerator + 2 * digits[^1];
        for (var i = 0; i < lift.Orthogonal.Factors.Count; i++)
            weight += lift.Orthogonal.Factors[i].Multiplicity * digits[i];
        if (weight % (q - 1) != 0)
            throw new ArgumentException("The character acts nontrivially on rational scalars.", nameof(lift));
    }
}
