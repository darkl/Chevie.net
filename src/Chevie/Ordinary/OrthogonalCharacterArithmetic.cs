namespace Chevie;

// OrthogonalCharacterArguments.ts and OrthogonalSpinorPhase.ts (MIT, see PROVENANCE.md).
internal static class OrthogonalCharacterArithmetic
{
    internal static (SpDeterminantPower[][] Arguments, string Key) Arguments(
        IReadOnlyList<SpTorusCharacterAtom> atoms, IReadOnlyList<SpCharacterFactor> factors,
        IReadOnlyDictionary<string, int> degrees)
    {
        var arguments = new SpDeterminantPower[factors.Count][];
        var keys = new string[factors.Count];
        for (var i = 0; i < factors.Count; i++)
        {
            var product = new SpDeterminant();
            foreach (var atom in atoms.Where(a => a.Character == factors[i].Character))
                product.Add(factors[i], atom, atom.Orbit == null ? 1 : degrees[atom.Orbit], foldNorms: true);
            (keys[i], arguments[i]) = product.Product();
        }
        return (arguments, string.Join("|", keys));
    }

    internal static (int Sign, bool MinusOne, SpQuadraticPower[] Powers) Spinor(
        IReadOnlyList<(string Orbit, SpPrimary Block)> primary, int negativeRank, int? negativeWitt,
        IReadOnlyList<SpTorusCharacterAtom> atoms, bool paired, bool selected)
    {
        var rank = selected ? negativeRank : 0;
        var nonsplit = selected && negativeWitt == -1;
        var odd = new HashSet<string>();
        if (paired)
        {
            var degrees = primary.ToDictionary(p => p.Orbit, p => p.Block.Degree);
            foreach (var atom in atoms.Where(a => a.Character == "@negative"))
            {
                if (atom.Root == -1)
                {
                    rank += atom.TorusDegree;
                    if (atom.TorusSign == -1) nonsplit = !nonsplit;
                }
                else if (atom.Orbit is string orbit && atom.TorusDegree / degrees[orbit] % 2 == 1)
                    if (!odd.Add(orbit)) odd.Remove(orbit);
            }
        }
        var powers = primary.Where(p => odd.Contains(p.Orbit) != (selected && p.Block.Multiplicity % 2 == 1))
            .Select(p => new SpQuadraticPower(p.Orbit,
                (LaurentPolynomial.Variable.Pow(p.Block.Degree) - p.Block.Sign) * new Rational(1, 2))).ToArray();
        return (nonsplit ? -1 : 1, rank % 2 == 1, powers);
    }
}

// Preserve encounter order even when later additions cancel a marked tuple.
internal sealed class OrthogonalCharacterSums(int limit)
{
    internal readonly record struct Entry(LaurentPolynomial Coefficient, SpDeterminantPower[][] Arguments,
        SpQuadraticPower[] Powers, bool MinusOne);
    private int sourceTerms;
    private readonly Dictionary<string, Entry> sums = new(StringComparer.Ordinal);

    internal void Add(string argumentKey, LaurentPolynomial coefficient, SpDeterminantPower[][] arguments,
        SpQuadraticPower[] powers, bool minusOne)
    {
        var key = argumentKey + "|" + minusOne + "|" + string.Join(",", powers.Select(p => p.Orbit));
        Add(key, new(coefficient, arguments, powers, minusOne));
    }

    // Collect each SO restriction first. Cancelled tuples in the first
    // frame must not reserve positions in the full isometry sum.
    internal void AddSource(OrthogonalCharacterSums source)
    {
        foreach (var (key, term) in source.sums)
        {
            if (term.Coefficient.IsZero) continue;
            if (++sourceTerms > limit)
                throw new InvalidOperationException("The combined orthogonal expression exceeds maximumTerms.");
            Add(key, term);
        }
    }

    private void Add(string key, Entry term)
    {
        if (sums.TryGetValue(key, out var prior))
            term = term with { Coefficient = prior.Coefficient + term.Coefficient };
        else if (sums.Count >= limit)
            throw new InvalidOperationException("The number of marked argument tuples exceeds maximumTerms.");
        sums[key] = term;
    }

    // The sign of −1 distinguishes tuples during collection, even when
    // the eventual field residue gives both tuples the same sign.
    internal IReadOnlyList<SOEvenCharacterTerm> EvenTerms(int? residue = null) => Finish(t =>
        new SOEvenCharacterTerm(residue == 3 && t.MinusOne ? -t.Coefficient : t.Coefficient,
            t.Arguments, t.Powers, residue == null && t.MinusOne));

    internal IReadOnlyList<T> Finish<T>(Func<Entry, T> create) =>
        Array.AsReadOnly(sums.Values.Where(t => !t.Coefficient.IsZero).Select(create).ToArray());
}
