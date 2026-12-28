namespace Chevie;

// Levi series in TsChevie SymplecticCharacterExpression.ts and
// EvenCharacterExpansion.ts (MIT, see PROVENANCE.md).
internal static class SpLeviExpansion
{
    internal sealed record Choice(SpTorusPoints.Cycle[] Cycles, Rational Weight, SpTraceSeries Series = default);

    internal static (LaurentPolynomial Degree, IReadOnlyList<SpCharacterTerm> Terms) Compute(
        SpJordanClass label, IReadOnlyList<SpCharacterFactor> factors, SpResidualCharacter? residual,
        int sign, int maximumTerms)
    {
        var green = new SpTorusGreen();
        return Compute(label.Dimension, label.Primary, factors, residual, sign, maximumTerms, SpTraceSeries.Limit(label),
            (cycles, series) => SpTorusPoints.Match(label, green, cycles, maximumTerms, series));
    }

    internal static (LaurentPolynomial Degree, IReadOnlyList<SpCharacterTerm> Terms) Compute(
        SpCharacteristicTwoJordanClass label, IReadOnlyList<SpCharacterFactor> factors, SpResidualCharacter? residual,
        int sign, int maximumTerms)
    {
        var green = new SpTorusGreen();
        return Compute(label.Dimension, label.Primary, factors, residual, sign, maximumTerms,
            (label.SelfDual?.Rank ?? 0) / 2,
            (cycles, series) => SpTorusPoints.Match(label, green, cycles, maximumTerms, series));
    }

    private static (LaurentPolynomial Degree, IReadOnlyList<SpCharacterTerm> Terms) Compute(
        int dimension, IReadOnlyList<(string Orbit, SpPrimary Block)> primary, IReadOnlyList<SpCharacterFactor> factors,
        SpResidualCharacter? residual, int sign, int maximumTerms, int localLimit,
        Func<IReadOnlyList<SpTorusPoints.Cycle>, SpTraceSeries, IReadOnlyList<SpDeligneLusztigTerm>> match)
    {
        var sums = new SortedDictionary<string, (SpDeterminantPower[][] Arguments, LaurentPolynomial Value)>(StringComparer.Ordinal);
        var traceDegrees = primary.ToDictionary(p => p.Orbit, p => p.Block.Degree);
        var degree = Expand(dimension, factors, residual, sign, maximumTerms, localLimit, match, (weight, term) =>
        {
            var (key, arguments) = Determinants(term, factors, traceDegrees);
            var value = weight * term.Coefficient;
            if (sums.TryGetValue(key, out var prior)) value += prior.Value;
            else if (sums.Count >= maximumTerms)
                throw new InvalidOperationException("The number of determinant tuples exceeds maximumTerms.");
            sums[key] = (arguments, value);
        });
        return (degree, Array.AsReadOnly(sums.Values.Where(t => !t.Value.IsZero)
            .Select(t => new SpCharacterTerm(t.Value, t.Arguments)).ToArray()));
    }

    // Collect before determinant normalization when a similitude chart retains
    // formal multiplier/root nodes that are absent in the isometry chart.
    internal static LaurentPolynomial Expand(SpCharacteristicTwoJordanClass label,
        IReadOnlyList<SpCharacterFactor> factors, SpResidualCharacter? residual, int sign, int maximumTerms,
        Action<Rational, SpDeligneLusztigTerm> collect)
    {
        var green = new SpTorusGreen();
        return Expand(label.Dimension, factors, residual, sign, maximumTerms, (label.SelfDual?.Rank ?? 0) / 2,
            (cycles, series) => SpTorusPoints.Match(label, green, cycles, maximumTerms, series), collect);
    }

    private static LaurentPolynomial Expand(int dimension, IReadOnlyList<SpCharacterFactor> factors,
        SpResidualCharacter? residual, int sign, int maximumTerms, int localLimit,
        Func<IReadOnlyList<SpTorusPoints.Cycle>, SpTraceSeries, IReadOnlyList<SpDeligneLusztigTerm>> match,
        Action<Rational, SpDeligneLusztigTerm> collect)
    {
        var choices = TorusChoices(factors, residual, localLimit, maximumTerms);
        var degree = LaurentPolynomial.Zero;
        var cycles = new List<SpTorusPoints.Cycle>();
        Visit(0, sign, default);
        return degree;

        void Visit(int index, Rational weight, SpTraceSeries series)
        {
            if (index < choices.Length)
            {
                foreach (var choice in choices[index])
                {
                    var start = cycles.Count;
                    cycles.AddRange(choice.Cycles);
                    Visit(index + 1, weight * choice.Weight, choice.Series);
                    cycles.RemoveRange(start, choice.Cycles.Length);
                }
                return;
            }
            // Only the principal Springer series contributes at the identity.
            if (series.LocalRank == 0)
            {
                var signed = cycles.Select(c => c.Length * c.Sign).ToArray();
                var (torusSign, torusDegree) = SpTorusGreen.SpDegree(dimension / 2, signed);
                degree += weight * torusSign * torusDegree;
            }
            foreach (var term in match(cycles, series))
                if (!term.Coefficient.IsZero) collect(weight, term);
        }
    }

    internal static List<Choice>[] TorusChoices(IReadOnlyList<SpCharacterFactor> factors,
        SpResidualCharacter? residual, int localLimit, int maximumTerms)
    {
        var symmetric = new SymmetricCharacters();
        var choices = new List<Choice>[factors.Count + (residual is null ? 0 : 1)];
        // Bound the Cartesian product without multiplying potentially large counts.
        var remaining = maximumTerms;
        for (var i = 0; i < factors.Count; i++)
        {
            choices[i] = Collect(LinearChoices(factors[i], symmetric), remaining);
            remaining /= choices[i].Count;
        }
        if (residual is not null)
        {
            // Keep the residual cycles after all named determinant coordinates.
            var expansion = residual.Expansion(localLimit).Select(term =>
                new Choice(term.Cycles.Select(SpTorusPoints.Cycle.Residual).ToArray(), term.Weight, term.Series));
            choices[^1] = Collect(expansion, remaining);
        }
        return choices;

        static List<Choice> Collect(IEnumerable<Choice> expansion, int limit)
        {
            var result = new List<Choice>();
            foreach (var choice in expansion)
            {
                if (result.Count >= limit)
                    throw new InvalidOperationException("The combined torus expansion exceeds maximumTerms.");
                result.Add(choice);
            }
            return result;
        }
    }

    internal static Choice[] LinearExpansion(IReadOnlyList<SpCharacterFactor> factors, int maximumTerms)
    {
        Choice[] expansion = [new([], Rational.One)];
        foreach (var choices in TorusChoices(factors, null, 0, maximumTerms))
            expansion = (from before in expansion
                         from after in choices
                         select new Choice([.. before.Cycles, .. after.Cycles], before.Weight * after.Weight)).ToArray();
        return expansion;
    }

    // A relative part k gives length dk with sign ε^k. For GU the preferred
    // row sign is independent of d because the return field already has size q^d.
    private static IEnumerable<Choice> LinearChoices(SpCharacterFactor factor, SymmetricCharacters symmetric)
    {
        var shape = factor.Partition.ToArray();
        var negate = factor.Sign == -1 && TypeAUnipotentColumn.NegativeUnitaryRow(factor.Multiplicity, shape);
        foreach (var parts in symmetric.Partitions(factor.Multiplicity))
        {
            var trace = symmetric.Character(shape, parts);
            if (trace.IsZero) continue;
            var weight = new Rational(negate ? -trace : trace, SymmetricCharacters.Centralizer(parts));
            var slots = parts.Select(k => new SpTorusPoints.Cycle(factor.Degree * k,
                SpTorusPoints.ReturnSign(factor.Sign, k), factor.Character)).ToArray();
            yield return new(slots, weight);
        }
    }

    internal static (string Key, SpDeterminantPower[][] Arguments) Determinants(SpDeligneLusztigTerm term,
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
