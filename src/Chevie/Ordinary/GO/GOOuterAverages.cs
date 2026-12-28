using System.Numerics;

namespace Chevie;

// GOOuterUnipotent.ts: average remaining signed cycles after assigning the marked slots (MIT).
internal static class GOOuterAverages
{
    private sealed record Local(Bipartition Cycles, LaurentPolynomial Coefficient, BigInteger Denominator);
    internal sealed class Average
    {
        internal IReadOnlyList<SpTorusPoints.Block> Blocks { get; }
        private readonly Func<int[], LaurentPolynomial>[] green;
        private readonly (Bipartition Pair, Rational Weight)[] columns;
        private readonly int budget;
        private readonly IReadOnlyList<GSpTraceOrbit> primary;
        private readonly Dictionary<string, LaurentPolynomial> cache = new(StringComparer.Ordinal);
        private readonly SignedCharacters weyl = new();
        private readonly SymmetricCharacters symmetric = new();
        private readonly Action tick;

        internal Average(GOJordanClass label, SOOddBlock exchanged, int height,
            (Bipartition, Rational)[] columns, int budget, OrthogonalGreen orthogonal, SpTorusGreen linear, Action tick)
        {
            (this.columns, this.budget, primary, this.tick) = (columns, budget, label.Primary, tick);
            var functions = new List<Func<int[], LaurentPolynomial>> {
                parts => orthogonal.Value(exchanged.Choice, height, parts).Substitute(LaurentPolynomial.Variable.Pow(2)) };
            var blocks = new List<SpTorusPoints.Block> {
                new(exchanged.Rank - height * height / 2, 2, null, null, 1, functions[0], phases: 2) };
            foreach (var p in label.Primary)
            {
                var f = linear.Linear(p.Block);
                functions.Add(f);
                blocks.Add(new(p.Block.Multiplicity, p.Degree, p.Sign, p.Name, null, f));
            }
            (Blocks, green) = (blocks.AsReadOnly(), functions.ToArray());
        }

        internal LaurentPolynomial Trace()
        {
            var key = string.Join('|', Blocks.Select(b => string.Join(',', b.Assigned.Order())));
            if (cache.TryGetValue(key, out var value)) return value;
            var local = new List<Local>();
            foreach (var pair in weyl.Bipartitions(Blocks[0].Remaining))
            {
                local.Add(new(new(pair.Positive.Select(p => 2 * p).ToArray(), pair.Negative.Select(p => 2 * p).ToArray()),
                    Evaluate(0, pair.SignedLengths()), pair.Centralizer()));
                if (local.Count > budget) throw new InvalidOperationException("The outer local expansion exceeds maximumTerms.");
            }
            for (var i = 1; i < Blocks.Count; i++)
            {
                var block = Blocks[i];
                var factors = new List<Local>();
                var p = primary[i - 1];
                foreach (var parts in symmetric.Partitions(block.Remaining))
                {
                    var cycles = parts.Select(k => k * SpTorusPoints.ReturnSign(p.Sign, k)).ToArray();
                    factors.Add(new(new(cycles.Where(c => c > 0).Select(c => p.Degree * c).ToArray(),
                            cycles.Where(c => c < 0).Select(c => -p.Degree * c).ToArray()),
                        Evaluate(i, cycles), SymmetricCharacters.Centralizer(parts)));
                }
                if ((long)local.Count * factors.Count > budget)
                    throw new InvalidOperationException("The outer product expansion exceeds maximumTerms.");
                local = (from before in local
                         from after in factors
                         select new Local(new([.. before.Cycles.Positive, .. after.Cycles.Positive],
                                 [.. before.Cycles.Negative, .. after.Cycles.Negative]),
                             before.Coefficient * after.Coefficient, before.Denominator * after.Denominator)).ToList();
            }
            return cache[key] = Sum(local);
        }

        private LaurentPolynomial Evaluate(int index, int[] extra) =>
            green[index](Blocks[index].Assigned.Concat(extra).Order().ToArray());

        private LaurentPolynomial Sum(IEnumerable<Local> terms)
        {
            var result = LaurentPolynomial.Zero;
            foreach (var (pair, weight) in columns)
                foreach (var t in terms)
                {
                    tick();
                    var trace = weyl.Character(pair, t.Cycles);
                    if (!trace.IsZero && !t.Coefficient.IsZero)
                        result += t.Coefficient * weight * new Rational(trace, t.Denominator);
                }
            return result;
        }
    }

    internal static IReadOnlyList<Average> Create(SOEvenFixedCharacter? core, int witt, GOJordanClass label, int budget)
    {
        var exchanged = ((GOClassMark.NonsquareOuter)label.RationalMarks[0]).Exchanged;
        var groups = new Dictionary<int, List<(Bipartition, Rational)>>();
        var epsilon = witt * ReciprocalSupply.ProfileWittSign(label.Profile.Primary);
        var fourier = core?.Fourier ?? new SpSymbolFourier([], []);
        foreach (var (pair, h, weight) in fourier.Columns(budget))
        {
            if (h < 1 || h % 2 == 0 || h * h > exchanged.Dimension || h > 1 && exchanged.Choice.Identity) continue;
            if (!groups.TryGetValue(h, out var columns)) groups[h] = columns = [];
            columns.Add((pair, 2 * weight * ((h - 1) / 2 % 2 == 0 ? 1 : epsilon)));
        }
        var green = new OrthogonalGreen(); var linear = new SpTorusGreen();
        var count = 0;
        void Tick()
        {
            if (++count > budget) throw new InvalidOperationException("The outer Fourier evaluation exceeds maximumTerms.");
        }
        return groups.Select(p => new Average(label, exchanged, p.Key, p.Value.ToArray(), budget, green, linear, Tick)).ToArray();
    }
}
