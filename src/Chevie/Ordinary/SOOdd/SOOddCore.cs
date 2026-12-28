namespace Chevie;

// OrthogonalCoreExpansion.ts and oddPair in OrthogonalPairedExpansion.ts
// (MIT, see PROVENANCE.md). B dual factors use odd symbols, independently of the class type.
internal static class SOOddCore
{
    internal sealed record Piece(SpTorusPoints.Cycle[] Cycles, Rational Weight,
        int Height = 0, int? PositiveDefect = null, int NegativeDefect = 0);

    internal static IEnumerable<Piece> Expand(SpResidualCharacter? positive, SpResidualCharacter? negative, int limit)
    {
        var count = 0;
        foreach (var left in Single(positive, limit))
        {
            if (negative == null)
            {
                yield return left;
                continue;
            }
            foreach (var right in Single(negative, limit))
            {
                if (++count > limit) throw new InvalidOperationException("The paired Fourier expansion exceeds maximumTerms.");
                var h = left.Height;
                var k = right.Height;
                var sum = h + k + 1;
                var gap = Math.Abs(h - k);
                var d = sum;
                var e = gap;
                var weight = left.Weight * right.Weight;
                if (gap % 2 == 1)
                {
                    (d, e) = (gap, sum);
                    var lower = h < k ? left : right;
                    foreach (var cycle in lower.Cycles) weight *= cycle.Sign;
                }
                if (h < k) e = -e;
                var cycles = left.Cycles.Select(c => c with { Character = "@positive" })
                    .Concat(right.Cycles.Select(c => c with { Character = "@negative" })).ToArray();
                yield return h == 0 && k == 0 ? new(cycles, weight) : new(cycles, weight, Math.Max(h, k), d, e);
            }
        }
    }

    private static IEnumerable<Piece> Single(SpResidualCharacter? row, int limit)
    {
        if (row == null) { yield return new([], Rational.One); yield break; }
        var count = 0;
        // The principal projection uses the actual row and signed Weyl class order.
        foreach (var (pair, weight, _) in row.RelativeExpansion(0))
        {
            if (++count > limit) throw Budget();
            yield return new(Cycles(pair), weight);
        }
        // Keep nonuniform Fourier columns in encounter order for the localized trace.
        var weyl = new SignedCharacters();
        foreach (var (shape, h, fourier) in row.Family.Columns(limit))
        {
            if (h <= 0) continue;
            foreach (var pair in weyl.Bipartitions(shape.Positive.Sum() + shape.Negative.Sum()))
            {
                var trace = weyl.Character(shape, pair);
                if (trace.IsZero) continue;
                if (++count > limit) throw Budget();
                yield return new(Cycles(pair), fourier * new Rational(trace, pair.Centralizer()), h);
            }
        }

        static InvalidOperationException Budget() => new("The core Fourier expansion exceeds maximumTerms.");
    }

    private static SpTorusPoints.Cycle[] Cycles(Bipartition pair) =>
        pair.Positive.Select(k => new SpTorusPoints.Cycle(k, 1, "@core"))
            .Concat(pair.Negative.Select(k => new SpTorusPoints.Cycle(k, -1, "@core"))).ToArray();
}
