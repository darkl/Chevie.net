namespace Chevie;

// Levi series in TsChevie SymplecticCharacterExpression.ts and
// EvenCharacterExpansion.ts (MIT, see PROVENANCE.md).
internal static class SpLeviExpansion
{
    private sealed record Choice(SpTorusPoints.Cycle[] Cycles, Rational Weight, SpTraceSeries Series = default);

    internal static (LaurentPolynomial Degree, IReadOnlyList<SpCharacterTerm> Terms) Compute(
        SpJordanClass label, IReadOnlyList<SpCharacterFactor> factors, SpResidualCharacter? residual,
        int sign, int maximumTerms)
    {
        var choices = TorusChoices(factors, residual, SpTraceSeries.Limit(label), maximumTerms);
        var degree = LaurentPolynomial.Zero;
        var sums = new SortedDictionary<string, (SpDeterminantPower[][] Arguments, LaurentPolynomial Value)>(
            StringComparer.Ordinal);
        var green = new SpTorusGreen();
        var traceDegrees = label.Primary.ToDictionary(p => p.Orbit, p => p.Block.Degree);
        var cycles = new List<SpTorusPoints.Cycle>();
        Visit(0, sign, default);
        return (degree, Array.AsReadOnly(sums.Values.Where(t => !t.Value.IsZero)
            .Select(t => new SpCharacterTerm(t.Value, t.Arguments)).ToArray()));

        void Visit(int index, Rational weight, SpTraceSeries series)
        {
            if (index < choices.Length)
            {
                foreach (var choice in choices[index])
                {
                    var start = cycles.Count;
                    cycles.AddRange(choice.Cycles);
                    // Only the last (residual) choice can have positive local rank.
                    Visit(index + 1, weight * choice.Weight, choice.Series);
                    cycles.RemoveRange(start, choice.Cycles.Length);
                }
                return;
            }

            // At the identity there is no −1 space, so only defect one
            // contributes to the degree, irrespective of the supplied class.
            if (series.LocalRank == 0)
            {
                var signed = cycles.Select(c => c.Length * c.Sign).ToArray();
                var (torusSign, torusDegree) = SpTorusGreen.SpDegree(label.Dimension / 2, signed);
                degree += weight * torusSign * torusDegree;
            }
            foreach (var term in SpTorusPoints.Match(label, green, cycles, maximumTerms, series))
            {
                if (term.Coefficient.IsZero) continue;
                var (key, arguments) = Determinants(term, factors, traceDegrees);
                var value = weight * term.Coefficient;
                if (sums.TryGetValue(key, out var prior)) value += prior.Value;
                else if (sums.Count >= maximumTerms)
                    throw new InvalidOperationException("The number of determinant tuples exceeds maximumTerms.");
                sums[key] = (arguments, value);
            }
        }
    }

    // A relative part k gives length dk with sign ε^k. For GU the preferred
    // row sign is independent of d because the return field already has size q^d.
    private static List<Choice>[] TorusChoices(IReadOnlyList<SpCharacterFactor> factors,
        SpResidualCharacter? residual, int localLimit, int maximumTerms)
    {
        var symmetric = new SymmetricCharacters();
        var choices = new List<Choice>[factors.Count + (residual is null ? 0 : 1)];
        var count = 1;
        for (var i = 0; i < factors.Count; i++)
        {
            var f = factors[i];
            var shape = f.Partition.ToArray();
            var negate = f.Sign == -1 && TypeAUnipotentColumn.NegativeUnitaryRow(f.Multiplicity, shape);
            choices[i] = [];
            foreach (var parts in symmetric.Partitions(f.Multiplicity))
            {
                var trace = symmetric.Character(shape, parts);
                if (trace.IsZero) continue;
                if (choices[i].Count >= maximumTerms / count)
                    throw new InvalidOperationException("The Levi torus expansion exceeds maximumTerms.");
                var weight = new Rational(negate ? -trace : trace, SymmetricCharacters.Centralizer(parts));
                var slots = parts.Select(k => new SpTorusPoints.Cycle(f.Degree * k,
                    k % 2 == 0 ? 1 : f.Sign, f.Character)).ToArray();
                choices[i].Add(new(slots, weight));
            }
            count *= choices[i].Count;
        }
        if (residual is not null)
        {
            // Append the trivial-character cycles last. Their points contribute
            // Green factors, while only the named prefix enters Determinants.
            choices[^1] = [];
            foreach (var (cycles, weight, series) in residual.Expansion(localLimit))
            {
                if (choices[^1].Count >= maximumTerms / count)
                    throw new InvalidOperationException("The combined torus expansion exceeds maximumTerms.");
                var slots = cycles.Select(k => new SpTorusPoints.Cycle(Math.Abs(k), Math.Sign(k), string.Empty));
                choices[^1].Add(new(slots.ToArray(), weight, series));
            }
        }
        return choices;
    }

    private static (string Key, SpDeterminantPower[][] Arguments) Determinants(SpDeligneLusztigTerm term,
        IReadOnlyList<SpCharacterFactor> factors, IReadOnlyDictionary<string, int> traceDegrees)
    {
        var keys = new string[factors.Count];
        var arguments = new SpDeterminantPower[factors.Count][];
        var position = 0;
        for (var i = 0; i < factors.Count; i++)
        {
            var product = new SpDeterminant();
            while (position < term.Atoms.Count && term.Atoms[position].Character == factors[i].Character)
            {
                var atom = term.Atoms[position++];
                product.Add(factors[i], atom, atom.Orbit is null ? 1 : traceDegrees[atom.Orbit]);
            }
            (keys[i], arguments[i]) = product.Product();
        }
        return (string.Join('|', keys), arguments);
    }
}
