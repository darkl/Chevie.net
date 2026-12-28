using System.Numerics;

namespace Chevie;

// SymplecticClassRelations.ts and EigenvalueSpecialization.ts (MIT, PROVENANCE.md).
internal static class GSpValueDomain
{
    internal static IReadOnlyList<(string Name, long FieldDegree)> Variables(GSpJordanClass label)
    {
        var variables = new List<(string, long)>();
        if (label.Catalog.Multiplier.Name is string mu) variables.Add((mu, 1));
        variables.AddRange(label.Primary.Select(p => (p.Name, p.FieldDegree)));
        if (label.SelfDual.Count != 0 && label.Catalog.SquareRootName is string root)
            variables.Add((root, label.Catalog.SquareRootFieldDegree));
        return variables.AsReadOnly();
    }

    // Both public routes retain the same ordinal snapshot that passed name checks.
    internal static (IReadOnlyDictionary<string, Rational> Values, BigInteger[] Digits) Marked(
        GSpCharacterCatalog catalog, GSpCharacterFamily row, GSpJordanClass label, BigInteger fieldSize,
        IReadOnlyDictionary<string, Rational> eigenvalues, IReadOnlyList<BigInteger> exponents,
        IReadOnlyList<(string Name, long FieldDegree)> inputs)
    {
        ArgumentNullException.ThrowIfNull(exponents);
        PrimePower.Validate(fieldSize, native: true);
        var digits = exponents.ToArray();
        catalog.ValidateParameters(row.Id, fieldSize, digits);
        var (values, _) = SelectorPhases.Snapshot(eigenvalues, inputs.Count, i => inputs[i].Name);
        Validate(label, fieldSize, values);
        return (values, digits);
    }

    internal static void Validate(GSpJordanClass label, BigInteger q, IReadOnlyDictionary<string, Rational> values)
    {
        label.Catalog.ValidateField(q);
        var mu = label.Catalog.Multiplier.Constant switch {
            1 => Rational.Zero, -1 => new Rational(1, 2), _ => values[label.Catalog.Multiplier.Name!]
        };
        if (!Modulo((q - 1) * mu).IsZero) throw Invalid("The multiplier must lie in the base field.");
        var square = Modulo((q - 1) * mu * new Rational(1, 2)).IsZero;
        if (square != (label.Catalog.MultiplierSquareClass == MultiplierSquareClass.Square))
            throw Invalid("The marked multiplier lies in a different square class.");
        if (label.SelfDual.Count != 0 && label.Catalog.SquareRootName is string root)
        {
            var rho = values[root];
            if (!Modulo(2 * rho - mu).IsZero ||
                !Modulo((BigInteger.Pow(q, label.Catalog.SquareRootFieldDegree) - 1) * rho).IsZero)
                throw Invalid("The marked root must have the declared return field and square to the multiplier.");
        }
        var seen = new HashSet<Rational>();
        foreach (var orbit in label.Primary)
        {
            var first = Modulo(values[orbit.Name]);
            var current = first;
            for (var i = 0; i < orbit.Degree; i++)
            {
                if (!seen.Add(current) || !seen.Add(Modulo(mu - current)))
                    throw Invalid("Class trace orbits must have full degree and be disjoint away from the self-dual roots.");
                current = Modulo(q * current);
            }
            if (current != Modulo(orbit.Sign == 1 ? first : mu - first))
                throw Invalid("The class mark violates its signed Frobenius return.");
        }

        static ArgumentException Invalid(string message) => new(message, "eigenvalues");
    }

    private static Rational Modulo(Rational value) => TypeAClassPhases.ModuloOne(value);

    internal static Rational Phase(CharacterArgument argument, IReadOnlyDictionary<string, Rational> values, BigInteger q) => argument switch {
        CharacterArgument.Constant c => c.Value == 1 ? Rational.Zero : new Rational(1, 2),
        CharacterArgument.Eigenvalue x => values[x.Name],
        CharacterArgument.IntegerPower p => p.Exponent * Phase(p.Value, values, q),
        CharacterArgument.Frobenius f => BigInteger.Pow(q, f.Power) * Phase(f.Value, values, q),
        CharacterArgument.Norm n => ((BigInteger.Pow(q, n.FromDegree) - 1) / (BigInteger.Pow(q, n.ToDegree) - 1)) * Phase(n.Value, values, q),
        CharacterArgument.Product p => p.Factors.Aggregate(Rational.Zero, (s, f) => s + Phase(f, values, q)),
        _ => throw new InvalidOperationException("Unknown argument node.")
    };
}
