namespace Chevie;

// OrthogonalCoreExpansion.ts and OrthogonalPairedExpansion.ts (MIT, see PROVENANCE.md).
internal static class SOEvenJordanExpansion
{
    internal static IReadOnlyList<SOEvenFourierTerm> Expand(SOEvenCharacterFamily row, int limit)
    {
        var first = row.Positive ?? row.Negative;
        var second = row.Positive == null ? null : row.Negative;
        var core = second == null ? Single(first, limit) : Paired(first!, second, row.Constituent, limit);
        var free = Linear(row.Factors, limit);
        var result = new List<SOEvenFourierTerm>();
        foreach (var c in core)
        foreach (var f in free)
        {
            if (result.Count >= limit) throw new InvalidOperationException("The combined Fourier/Jordan expansion exceeds maximumTerms.");
            result.Add(new(c.Coefficient * f.Coefficient * row.InductionSign, c.Cycles.Concat(f.Cycles),
                c.Height, c.Defects, c.ReverseOrthogonalFrame ^ f.ReverseOrthogonalFrame));
        }
        return Array.AsReadOnly(result.ToArray());
    }

    internal static SOEvenFourierTerm[] Linear(IReadOnlyList<SpCharacterFactor> factors, int limit) =>
        SpLeviExpansion.LinearExpansion(factors, limit).Select(piece =>
        {
            var cycles = piece.Cycles.Select(c =>
            {
                var i = Enumerable.Range(0, factors.Count).Single(i => factors[i].Character == c.Character);
                return new SOEvenExpansionCycle(c.Length, c.Sign, i, c.Length / factors[i].Degree);
            }).ToArray();
            var reverse = cycles.Aggregate(false, (odd, c) => odd ^
                (factors[c.Factor].Sign == -1 && factors[c.Factor].Degree % 2 == 1 && c.RelativeLength / 2 % 2 == 1));
            return new SOEvenFourierTerm(piece.Weight, cycles, reverse: reverse);
        }).ToArray();

    internal static IEnumerable<SOEvenFourierTerm> Single(SOEvenFixedCharacter? row, int limit)
    {
        if (row == null) { yield return new(Rational.One, []); yield break; }
        var count = 0;
        foreach (var t in row.TorusProjection(limit)) { count++; yield return t; }
        var norm = row.TorusProjectionNorm;
        if (norm == Rational.One) yield break;
        var weyl = new SignedCharacters();
        foreach (var (pair, h, weight) in row.Fourier.Columns(limit))
        {
            if (h <= 0 || h % 2 != 0) continue;
            var a = 2 * weight;
            norm += a * a;
            foreach (var (cycles, w) in SignedCharacterExpansion.Terms(weyl, pair))
            {
                if (++count > limit) throw new InvalidOperationException("The fixed Fourier expansion exceeds maximumTerms.");
                yield return new(a * w, SOEvenExpansionCycle.From(cycles, -1), height: h);
            }
        }
        if (norm != Rational.One) throw new ArithmeticException("The localized fixed Fourier norm must be one.");
    }

    private static IEnumerable<SOEvenFourierTerm> Paired(SOEvenFixedCharacter first, SOEvenFixedCharacter second,
        int? constituent, int limit)
    {
        var divided = !first.IsDegenerate && !second.IsDegenerate;
        if (divided != (constituent != null)) throw new ArgumentException("Specify a constituent exactly when both fixed symbols are nondegenerate.");
        var left = Single(first, limit).Where(t => !t.IsNonuniform).ToArray();
        var right = Single(second, limit).Where(t => !t.IsNonuniform).ToArray();
        var count = 0;
        foreach (var a in left)
        foreach (var b in right)
        {
            if (++count > limit) throw Budget();
            yield return new(a.Coefficient * b.Coefficient * new Rational(1, divided ? 2 : 1),
                a.Cycles.Select(c => c with { Factor = -2 }).Concat(b.Cycles),
                reverse: a.ReverseOrthogonalFrame ^ b.ReverseOrthogonalFrame);
        }
        if (first.IsDegenerate && second.IsDegenerate) yield break;
        foreach (var term in OrderedColumns(first, second, constituent, outer: false, limit))
        {
            if (++count > limit) throw Budget();
            yield return term;
        }
        static InvalidOperationException Budget() => new("The paired Fourier expansion exceeds maximumTerms.");
    }

    // OrthogonalPairedExpansion.ts. Simultaneous transposition gives the
    // same weighted trace. On SO the torus projection already covers h=k=0.
    // On the reversing component choose the representative with h+k positive.
    internal static IEnumerable<SOEvenFourierTerm> OrderedColumns(SOEvenFixedCharacter? first,
        SOEvenFixedCharacter? second, int? constituent, bool outer, int limit)
    {
        var firstFourier = first?.Fourier ?? new SpSymbolFourier([], []);
        var secondFourier = constituent == 1 && second != null
            ? new SpSymbolFourier(second.Symbol.Lower, second.Symbol.Upper) : second?.Fourier ?? new([], []);
        var weyl = new SignedCharacters();
        foreach (var (x, h, a) in firstFourier.Columns(limit))
        foreach (var (y, k, b) in secondFourier.Columns(limit))
        {
            if (outer)
            {
                if ((h + k) % 2 == 0 || h + k < 0) continue;
            }
            else if ((h + k) % 2 != 0 || h < 0 || h == 0 && k <= 0) continue;
            foreach (var (cx, wx) in SignedCharacterExpansion.Terms(weyl, x, h < 0))
            foreach (var (cy, wy) in SignedCharacterExpansion.Terms(weyl, y, k < 0))
            {
                yield return new(2 * a * b * wx * wy,
                    SOEvenExpansionCycle.From(cx, -2).Concat(SOEvenExpansionCycle.From(cy, -1)),
                    defects: [h + k, h - k]);
            }
        }
    }
}
