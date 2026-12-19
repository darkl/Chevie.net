namespace Chevie;

// Trivial torus character specialization of TsChevie's LinearCharacterExpansion.ts
// (MIT, see PROVENANCE.md). Both forms use the same symmetric-group transform.
internal static class TypeAUnipotentColumn
{
    internal static (IReadOnlyList<IReadOnlyList<int>> Partitions, IReadOnlyList<string> Names,
        LaurentPolynomial[] Values) Compute(int dimension, TypeAJordanData label)
    {
        var unitary = label.Unitary;
        var symmetric = new SymmetricCharacters();
        var shapes = symmetric.Partitions(dimension);
        var terms = TorusTerms(label);
        var values = new LaurentPolynomial[shapes.Length];
        for (var i = 0; i < shapes.Length; i++)
        {
            var sum = LaurentPolynomial.Zero;
            foreach (var (cycles, coefficient) in terms)
            {
                var trace = symmetric.Character(shapes[i], cycles);
                if (!trace.IsZero) sum += new Rational(trace) * coefficient;
            }
            values[i] = unitary && NegativeUnitaryRow(dimension, shapes[i]) ? -sum : sum;
        }

        // The rank-zero Weyl group uses the empty partition as its display label.
        if (dimension == 1)
            return (Array.AsReadOnly<IReadOnlyList<int>>([Array.Empty<int>()]), Array.AsReadOnly(["Id"]), values);

        Func<int[], string> name = unitary && dimension >= 3
            ? UnitaryTypeA.CharacterName : PartitionLabels.Compact;
        return (Array.AsReadOnly(shapes.Select(Array.AsReadOnly).ToArray()),
            Array.AsReadOnly(shapes.Select(name).ToArray()), values);
    }

    // Lusztig–Srinivasan sign for a single degree-one dual orbit (Thiem–Vinroot).
    internal static bool NegativeUnitaryRow(int n, int[] partition) =>
        (n / 2 + TypeACharacterExpansion.PartitionPairs(partition)) % 2 != 0;

    // For trivial theta, assigning cycles to the marked components cancels the permutation
    // factors for equal cycles in the Weyl average. Each length d*r has d phases, cancelling
    // the factor d. The remaining denominator is the product of the local centralizers z_rho.
    private static SortedDictionary<int[], LaurentPolynomial> TorusTerms(TypeAJordanData label)
    {
        var order = TypeAPrimaryGreen.CycleOrder;
        var terms = new SortedDictionary<int[], LaurentPolynomial>(order) { [Array.Empty<int>()] = 1 };
        var green = new TypeAPrimaryGreen();
        foreach (var p in label.Primary)
        {
            var next = new SortedDictionary<int[], LaurentPolynomial>(order);
            foreach (var (local, weight) in PrimaryTerms(p.Degree, green.Column(label, p)))
                foreach (var (previous, coefficient) in terms)
                {
                    var cycles = previous.Concat(local).OrderDescending().ToArray();
                    next[cycles] = next.GetValueOrDefault(cycles, LaurentPolynomial.Zero) + coefficient * weight;
                }
            terms = next;
        }
        return terms;
    }

    // A partition rho of the multiplicity contributes the local Green value divided by z_rho at cycle type d*rho.
    private static IEnumerable<(int[] Cycles, LaurentPolynomial Weight)> PrimaryTerms(
        int degree, IReadOnlyDictionary<int[], LaurentPolynomial> column)
    {
        foreach (var (relative, value) in column)
        {
            if (value.IsZero) continue;
            var weight = new Rational(1, SymmetricCharacters.Centralizer(relative));
            yield return (relative.Select(r => degree * r).ToArray(), value * weight);
        }
    }
}
