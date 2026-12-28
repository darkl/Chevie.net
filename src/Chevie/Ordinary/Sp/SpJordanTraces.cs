namespace Chevie;

// TsChevie SymplecticJordanPolynomials.ts, LocalTraces.ts and ClassicalLusztig.ts
// (MIT, see PROVENANCE.md).
// A defect 2h+1 column reserves t = h(h+1)/2 at each self-dual root.
// Waldspurger's two local shifts (t−e)/2 and global shift e add to t.
// The two quadratic phases cancel.
internal readonly record struct SpTraceSeries(int H)
{
    internal int LocalRank => H * (H + 1) / 2;
    internal LaurentPolynomial Shift => LaurentPolynomial.Variable.Pow(LocalRank);
    internal bool Twist => H % 2 != 0;

    internal static int Limit(SpJordanClass label) =>
        label.SelfDual.Count == 2 ? label.SelfDual.Min(b => b.Rank) : 0;
}

// Work in signed power sums so that Levi induction multiplies cycle
// monomials and the relative Weyl character recovers each Schur coefficient.
internal static class SpJordanTraces
{
    private sealed class Terms() : SortedDictionary<int[], LaurentPolynomial>(TypeAPrimaryGreen.CycleOrder)
    {
        internal Terms Multiply(IEnumerable<(int[] Cycles, LaurentPolynomial Weight)> factor)
        {
            var result = new Terms();
            foreach (var (local, weight) in factor)
            {
                if (weight.IsZero) continue;
                foreach (var (previous, coefficient) in this)
                {
                    var cycles = previous.Concat(local).Order().ToArray();
                    result[cycles] = result.GetValueOrDefault(cycles, LaurentPolynomial.Zero) + coefficient * weight;
                }
            }
            return result;
        }
    }

    internal static LaurentPolynomial[][] Compute(SpJordanClass label, SignedCharacters weyl)
    {
        var rank = label.Dimension / 2;
        var green = new SpTorusGreen();
        var symmetric = new SymmetricCharacters();
        var primary = new Terms { [Array.Empty<int>()] = LaurentPolynomial.One };
        foreach (var (_, block) in label.Primary)
            primary = primary.Multiply(LinearTerms(block, symmetric, green));

        var rows = new List<LaurentPolynomial[]>();
        var limit = SpTraceSeries.Limit(label);
        for (var h = 0; ; h++)
        {
            var series = new SpTraceSeries(h);
            var t = series.LocalRank;
            if (t > limit) break;
            var terms = series.Twist ? PreferredExtension(primary) : primary;
            foreach (var block in label.SelfDual)
                terms = terms.Multiply(LocalTerms(block, t, weyl, green));

            var shift = series.Shift;
            var cycles = terms.Select(term => (Pair: Split(term.Key), term.Value)).ToArray();
            foreach (var shape in weyl.Bipartitions(rank - 2 * t))
            {
                var sum = LaurentPolynomial.Zero;
                foreach (var (pair, value) in cycles)
                {
                    var trace = weyl.Character(shape, pair);
                    if (!trace.IsZero) sum += new Rational(trace) * value;
                }
                rows.Add([shift * sum]);
            }
        }
        return rows.ToArray();
    }

    // For defect 3 modulo 4 the preferred extension exchanges the two
    // alphabets on both the residual and target symbols. Only the added
    // negative cycles acquire a minus sign under this exchange.
    private static Terms PreferredExtension(Terms primary)
    {
        var twisted = new Terms();
        foreach (var (cycles, weight) in primary)
            twisted.Add(cycles, cycles.Count(c => c < 0) % 2 == 0 ? weight : -weight);
        return twisted;
    }

    // The GL/GU character transform cancels the Schur-to-power-sum transform
    // in the Levi coefficient. A part k contributes length dk and sign ε^k.
    // Its centralizer weight uses k before the degree substitution.
    private static IEnumerable<(int[] Cycles, LaurentPolynomial Weight)> LinearTerms(
        SpPrimary block, SymmetricCharacters symmetric, SpTorusGreen green)
    {
        var value = green.Linear(block);
        foreach (var parts in symmetric.Partitions(block.Multiplicity))
        {
            var relative = parts.Select(k => k * SpTorusPoints.ReturnSign(block.Sign, k)).ToArray();
            var weight = new Rational(1, SymmetricCharacters.Centralizer(parts));
            yield return (relative.Select(k => block.Degree * k).ToArray(), value(relative) * weight);
        }
    }

    // Green rows already include the signed character transform of the local
    // intersection-cohomology traces and the rational component character.
    private static IEnumerable<(int[] Cycles, LaurentPolynomial Weight)> LocalTerms(
        SpSelfDualBlock block, int t, SignedCharacters weyl, SpTorusGreen green)
    {
        var value = green.SelfDual(block, t);
        foreach (var pair in weyl.Bipartitions(block.Rank - t))
        {
            var cycles = pair.SignedLengths();
            yield return (cycles, value(cycles) * new Rational(1, pair.Centralizer()));
        }
    }

    // Signed lengths are sorted in increasing order. Both partitions decrease.
    private static Bipartition Split(int[] cycles) =>
        new(cycles.Where(k => k > 0).Reverse().ToArray(), cycles.Where(k => k < 0).Select(k => -k).ToArray());
}
