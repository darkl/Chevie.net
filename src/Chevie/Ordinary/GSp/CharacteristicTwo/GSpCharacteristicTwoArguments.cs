namespace Chevie;

// Preserve the actual multiplier/root chart before taking GL/U determinants.
// Fourier and Green coefficients still come from the single shared Sp kernel.
internal static class GSpCharacteristicTwoArguments
{
    internal static (LaurentPolynomial Degree, IReadOnlyList<GSpCharacterTerm> Terms) Expand(
        GSpCharacteristicTwoCharacterFamily row, GSpCharacteristicTwoJordanClass label, int budget) =>
        Expand(row.Isometry, label, budget, includeMultiplier: true);

    internal static (LaurentPolynomial Degree, IReadOnlyList<GSpCharacterTerm> Terms) Expand(
        SpCharacteristicTwoCharacterFamily row, GSpCharacteristicTwoJordanClass label, int budget, bool includeMultiplier)
    {
        var (factors, residual, sign) = SpCharacteristicTwoCharacterExpression.Domain(row, label.IsometryClass, budget);
        var names = label.IsometryClass.Primary.Select((p, i) => (p.Orbit, Block: label.Primary[i]))
            .ToDictionary(p => p.Orbit, p => p.Block, StringComparer.Ordinal);
        var collector = new GSpTermCollector(budget, sort: true);
        var degree = SpLeviExpansion.Expand(label.IsometryClass, factors, residual, sign, budget, (weight, term) =>
        {
            var cycles = term.Atoms.Select(a => new SpTorusPoints.Cycle(a.TorusDegree, a.TorusSign, a.Character)).ToArray();
            var point = term.Atoms.Select(Argument).ToArray();
            var arguments = GSpArguments.Determinants(factors, cycles, point, CharacterArguments.One, label.Multiplier,
                (value, power) => CharacterArguments.Frobenius(value, power,
                    name => label.Primary.FirstOrDefault(p => p.Name == name), label.Multiplier));
            if (!includeMultiplier) Array.Resize(ref arguments, arguments.Length - 1);
            collector.Add(term.Coefficient * weight, arguments, []);
        });
        return (degree, collector.Terms());

        CharacterArgument Argument(SpTorusCharacterAtom atom)
        {
            if (atom.Root == 1) return CharacterArguments.One;
            if (atom.Root == -1) throw new ArithmeticException("The unique characteristic-two root normalizes to one.");
            var block = names[atom.Orbit!];
            CharacterArgument value = new CharacterArgument.Eigenvalue(block.Name, atom.FieldDegree);
            if (atom.FrobeniusPower != 0) value = new CharacterArgument.Frobenius(value, atom.FrobeniusPower);
            value = CharacterArguments.Product(value, CharacterArguments.Power(label.SquareRoot, -1));
            return atom.Inverted ? CharacterArguments.Power(value, -1) : value;
        }
    }
}
